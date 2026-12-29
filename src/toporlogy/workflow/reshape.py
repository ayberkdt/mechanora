"""What a rebuilt part does under load, and its free surface moved by that
(``docs/foundations/prereg/GP_G10d_judged_by_mechanics.md``).

    duty = Duty(held=("clamp plate -x",), cases={"tip": (("load pad +x", (0.0, 0.0, -500.0)),)},
                material=Elastic(E=70e3, nu=0.33, rho=2.7e-9))
    before = mechanics_of_field(result, duty, size=2.5)        # the finished density, on triangles
    m = mechanics_of(made, duty, size=2.5)                     # the CAD solid: compliance, stress, frequency, buckling
    better = corrected(result, duty, size=3.0, cells=2.5)      # rebuilt again and again with the surface moved
    better.best.part, better.history

**The correction.** Moving a free surface outwards by v changes the compliance by −∫ σ:ε v dS (no load acts there).
So material goes to places with more than the mean of σ:ε and comes from places with less, at the same volume. The
motion is σ:ε over its mean minus one, cut off at ±1, spread over ``reach`` along the surface, times a step. It is
added to the field, and the solid is built and calculated again. A step that does not lower the compliance is taken
back and halved. This is shape optimization by the oldest rule there is; what it is good for here is to give back what
smooth patches, the kernel and the rounding of corners took from the design. Exact faces do not move.

The judge of the loop is the mesh and the solver of this library. Whether the gain is one has to be calculated by
others; the measurements of the record do so with Netgen and NGSolve.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from toporlogy.cad.model import CadPart
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelSolution
from toporlogy.fem.mesh.planar import MeshingError
from toporlogy.fem.mesh.quality import cell_quality
from toporlogy.fem.mesh.recovery import von_mises_of
from toporlogy.fem.mesh.stability import buckling
from toporlogy.workflow.meshing import mesh_part
from toporlogy.workflow.rebuild import Rebuilt, rebuild, tools_of_roles

__all__ = ["Corrected", "Duty", "Mechanics", "corrected", "mechanics_of", "mechanics_of_field"]

ALL = ("stress", "frequency", "buckling")


@dataclass(frozen=True)
class Duty:
    """What a part has to do. ``held``: regions (:class:`~toporlogy.workflow.rebuild.Rebuilt`) that do not move;
    ``cases``: {name: ((region, total force), …)}; ``weights`` of the cases in the sum of the compliances, 1 for those
    that are not given."""

    held: tuple[str, ...]
    cases: Mapping[str, Sequence[tuple[str, tuple[float, float, float]]]]
    material: Any = field(default_factory=lambda: Elastic(E=1.0, nu=0.3, rho=1.0))
    weights: Mapping[str, float] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.held or not self.cases:
            raise ValueError("a held region and a load case are needed")
        if set(self.weights) - set(self.cases):
            raise ValueError(f"weights of cases that are not there: {sorted(set(self.weights) - set(self.cases))}")

    @property
    def regions(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys([*self.held, *(r for c in self.cases.values() for r, _ in c)]))


@dataclass(frozen=True, eq=False)
class Mechanics:
    """``compliance`` per case, force times displacement; ``stress`` per case, the von Mises stress that a thousandth of
    the volume exceeds; the first natural ``frequency``; ``buckling`` factor per case; None where it was not asked for.
    ``volume``, ``cells``, ``unknowns`` of the mesh. ``places`` (n, 3), ``density`` (n,) and ``area`` (n,): the weighted
    sum of σ:ε on the cells of the free surface."""

    compliance: dict[str, float]
    total: float
    stress: dict[str, float] | None
    frequency: float | None
    buckling: dict[str, float] | None
    volume: float
    cells: int
    unknowns: int
    places: np.ndarray
    density: np.ndarray
    area: np.ndarray
    solution: ModelSolution

    def summary(self) -> dict[str, Any]:
        return {"compliance": self.compliance, "total": self.total, "stress": self.stress, "frequency": self.frequency,
                "buckling": self.buckling, "volume": self.volume, "cells": self.cells, "unknowns": self.unknowns}


def mechanics_of(made: Rebuilt, duty: Duty, size: float, ask: Sequence[str] = ALL, arc: float | None = 30.0
                 ) -> Mechanics:
    """The CAD solid, meshed from its exact shape with T10 cells of ``size``."""
    lost = [r for r in duty.regions if r not in made.regions or not made.regions[r].there]
    if lost:
        raise ValueError(f"{made.part.name}: no such region of the part: {', '.join(lost)}; there are "
                         f"{', '.join(k for k, v in made.regions.items() if v.there)}")
    mesh = _meshed(made.part, size, arc)
    where = {r: np.concatenate([mesh.facet_sets[f"face {f}"] for f in made.regions[r].faces]) for r in duty.regions}
    free = [mesh.facet_sets[f"face {f}"] for f in made.free_faces]
    return _calculated(mesh, where, np.concatenate(free) if free else np.zeros((0, 2), int), duty, ask)


def _meshed(part: CadPart, size: float, arc: float | None) -> Mesh:
    """With cells of ``size``, or smaller ones where these do not follow a face."""
    for k in (1.0, 0.8, 0.64):
        try:
            return mesh_part(part, k * size, arc=arc).mesh
        except MeshingError:
            if k < 0.7:
                raise
    raise AssertionError


def mechanics_of_field(result: Any, duty: Duty, size: float, ask: Sequence[str] = ALL) -> Mechanics:
    """The finished density (:class:`~toporlogy.post.pipeline.PostResult`) as it is before any CAD: T10 cells in the
    triangles of its surface, with all nodes of the surface moved onto the zero of the field, since chords of thin
    members lose some per cent of the volume. A region is the cells of the surface whose middle lies on it."""
    from toporlogy.post.pipeline import remesh
    from toporlogy.post.verify import tet_mesh
    V, F, _ = remesh(result, edge=0.5 * size)
    t = tet_mesh(V, F, size)
    mesh = _onto_the_field(Mesh(t.X, t.T, "T10"), result.implicit, 0.25 * size)
    f = mesh.boundary_facets()
    corners = mesh.points[mesh.facet_nodes(f)][:, :3]
    middle = corners.mean(axis=1)
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    where, taken = {}, np.zeros(len(f), bool)
    for _, tool in tools_of_roles(result.roles, 2.0 * float(np.linalg.norm(np.ptp(V, axis=0)))):
        for side, form in tool.sides.items():
            if form.origin is None or form.axis is None:
                continue
            d, a = middle - np.asarray(form.origin), np.asarray(form.axis)
            if form.kind == "plane":
                on = (np.abs(d @ a) < 0.05 * size) & (np.abs(normal @ a) > 0.95)
            elif form.kind == "cylinder":
                r = d - (d @ a)[:, None] * a
                rho = np.linalg.norm(r, axis=1)
                on = (np.abs(rho - (form.radius or 0.0)) < 0.15 * size) & (
                    np.abs(np.einsum("ij,ij->i", normal, r)) > 0.9 * rho)
            else:
                on = np.abs(np.linalg.norm(d, axis=1) - (form.radius or 0.0)) < 0.15 * size
            on &= tool.outside(middle) < 0.15 * size if form.kind != "plane" else tool.outside(middle) < 0.05 * size
            where[tool.named(side)] = f[on]
            taken |= on
    lost = [r for r in duty.regions if not len(where.get(r, ()))]
    if lost:
        raise ValueError(f"no such region of the surface: {', '.join(lost)}")
    return _calculated(mesh, {r: where[r] for r in duty.regions}, f[~taken], duty, ask)


def _onto_the_field(mesh: Mesh, phi: Callable[[np.ndarray], np.ndarray], most: float) -> Mesh:
    """Nodes of the boundary on φ = 0, but for those of cells that this would turn inside out."""
    X = mesh.points.copy()
    on = mesh.boundary_nodes()
    step = 1e-3 * most
    for _ in range(4):
        P = X[on]
        G = np.stack([phi(P + step * e) - phi(P - step * e) for e in np.eye(3)], axis=1) / (2.0 * step)
        d = phi(P) / np.maximum((G * G).sum(axis=1), 0.25)
        move = X[on] - d[:, None] * G - mesh.points[on]
        far = np.linalg.norm(move, axis=1)
        X[on] = mesh.points[on] + move * np.minimum(1.0, most / np.maximum(far, 1e-300))[:, None]
    new = replace(mesh, points=X)
    for _ in range(10):
        bad = np.flatnonzero(cell_quality(new).scaled_jacobian_min <= 0.05)
        if not len(bad):
            break
        back = np.unique(new.cells[bad])
        X[back] = 0.5 * (X[back] + mesh.points[back])
        new = replace(mesh, points=X.copy())
    return new


def _calculated(mesh: Mesh, where: Mapping[str, np.ndarray], free: np.ndarray, duty: Duty, ask: Sequence[str]
                ) -> Mechanics:
    if set(ask) - set(ALL):
        raise ValueError(f"ask for {', '.join(ALL)}")
    m = ElasticModel(mesh, duty.material)
    for r in duty.held:
        m.fix(where[r])
    for case, loads in duty.cases.items():
        for r, force in loads:
            m.force(where[r], force, case=case)
    # one factorisation at a time: they take most of the memory
    first = float(m.modes(1)[0][0]) if "frequency" in ask else None
    s = m.solve()
    compliance = {c: float(s.F[:, s._c(c)] @ s.U[:, s._c(c)]) for c in duty.cases}
    weight = {c: float(duty.weights.get(c, 1.0)) for c in duty.cases}
    g = m.problem.geom
    stress: dict[str, float] = {}
    energy = np.zeros(g.dV.shape)
    for c in duty.cases:
        t = s.full_stress(c, geometry=g)
        if "stress" in ask:
            stress[c] = _exceeded(von_mises_of(t).ravel(), g.dV.ravel(), 1e-3)
        nu, E = duty.material.nu, duty.material.E
        trace = t[..., :3].sum(axis=-1)
        energy += weight[c] * ((1.0 + nu) * ((t[..., :3] ** 2).sum(axis=-1) + 2.0 * (t[..., 3:] ** 2).sum(axis=-1))
                               - nu * trace * trace) / E
    at = (energy * g.dV).sum(axis=1) / g.dV.sum(axis=1)
    fg, _ = m.problem.facet_geometry(free) if len(free) else (None, None)
    factors = {c: float(buckling(s, c, 1, count=False).factors[0]) for c in duty.cases} if "buckling" in ask else None
    m.forget()
    return Mechanics(
        compliance, sum(weight[c] * v for c, v in compliance.items()), stress if "stress" in ask else None,
        first, factors,
        float(g.dV.sum()), mesh.n_cells, m.n,
        np.zeros((0, 3)) if fg is None else np.einsum("fqi,fq->fi", fg.x, fg.dS) / fg.dS.sum(axis=1)[:, None],
        at[free[:, 0]], np.zeros(0) if fg is None else fg.dS.sum(axis=1), s)


def _exceeded(values: np.ndarray, weights: np.ndarray, share: float) -> float:
    order = np.argsort(values)[::-1]
    w = np.cumsum(weights[order])
    return float(values[order[min(int(np.searchsorted(w, share * w[-1])), len(w) - 1)]])


class _Motion:
    """How far the surface moves in its normal, as a change of the field on its grid."""

    def __init__(self, grid: Any, near: np.ndarray, values: np.ndarray | None = None) -> None:
        self.grid, self.near = grid, near
        self.values = np.zeros(grid.shape) if values is None else values
        self._c = ndimage.spline_filter(self.values, order=3)

    def and_(self, places: np.ndarray, area: np.ndarray, motion: np.ndarray, reach: float) -> _Motion:
        """With a motion given at places of the surface, spread around them."""
        tree = cKDTree(places)
        d, i = tree.query(self.grid.points()[self.near], k=min(48, tree.n))
        w = area[i] * np.exp(-(d * d - d[:, :1] ** 2) / reach ** 2)
        new = self.values.copy().ravel()
        new[self.near] -= (w * motion[i]).sum(axis=1) / w.sum(axis=1)
        return _Motion(self.grid, self.near, new.reshape(self.grid.shape))

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return np.asarray(ndimage.map_coordinates(self._c, self.grid.index_coords(X), order=3, mode="nearest",
                                                  prefilter=False))


@dataclass(frozen=True, eq=False)
class Corrected:
    """``first``: rebuilt as it is; ``best``: the one with the lowest compliance; ``mechanics`` of both; ``history``:
    step, compliance and volume of every trial and whether it was taken."""

    first: Rebuilt
    best: Rebuilt
    mechanics: tuple[Mechanics, Mechanics]
    history: list[dict[str, Any]]


def corrected(result: Any, duty: Duty, size: float, cells: float, rounds: int = 5, step: float | None = None,
              reach: float | None = None, enough: float = 1e-3, ask: Sequence[str] = ALL,
              tell: Callable[[dict[str, Any]], None] | None = None, **how: Any) -> Corrected:
    """Rebuild, calculate, move the free surface, and again, ``rounds`` times at the most.

    ``size`` of the patches and ``cells`` of the mesh; ``step``: the largest motion of a round, a tenth of ``size``
    times two if nothing is given; ``reach``: over which a motion is spread, half of ``size``. Ends when a round gains
    less than ``enough`` of the compliance or two steps in a row gain nothing. ``how`` goes to
    :func:`~toporlogy.workflow.rebuild.rebuild`."""
    s = 0.2 * size if step is None else float(step)
    spread = 0.5 * size if reach is None else float(reach)
    band = np.flatnonzero(np.abs(np.asarray(result.phi_free)).ravel() < 1.5 * size + 2.0 * result.grid.h)
    motion = _Motion(result.grid, band)
    first = rebuild(result, size, **how)
    m0 = mechanics_of(first, duty, cells, ())
    history: list[dict[str, Any]] = [{"round": 0, "step": 0.0, "compliance": m0.total, "volume": m0.volume,
                                      "taken": True, "faces": len(first.part.faces)}]
    if tell:
        tell(history[-1])
    best, m, failed = first, m0, 0
    volume = how.pop("volume", first.volume)
    for k in range(1, rounds + 1):
        mean = float((m.density * m.area).sum() / m.area.sum())
        trial = motion.and_(m.places, m.area, s * np.clip(m.density / mean - 1.0, -1.0, 1.0), spread)
        try:
            made = rebuild(result, size, change=trial, volume=volume, **how)
            now = mechanics_of(made, duty, cells, ())
            value, text = now.total * now.volume / m0.volume, ""
        except (RuntimeError, ValueError) as e:                       # a step that the kernel or the mesher cannot take
            made, now, value, text = None, None, np.inf, str(e)[:200]
        gain = 1.0 - value / (m.total * m.volume / m0.volume)
        history.append({"round": k, "step": s, "compliance": None if now is None else now.total,
                        "volume": None if now is None else now.volume, "taken": gain > 0.0, "refused": text,
                        "faces": None if made is None else len(made.part.faces)})
        if tell:
            tell(history[-1])
        if gain > 0.0 and made is not None and now is not None:
            best, m, motion, failed = made, now, trial, 0
            if gain < enough:
                break
        else:
            s *= 0.5
            failed += 1
            if failed == 2:
                break
    whole = (mechanics_of(first, duty, cells, ask), mechanics_of(best, duty, cells, ask)) if ask else (m0, m)
    return Corrected(first, best, whole, history)
