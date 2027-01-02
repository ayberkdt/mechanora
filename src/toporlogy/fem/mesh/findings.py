"""What could be wrong with a model, before and after it is solved, in words a user can act on.

Nothing here stops a calculation; the model itself refuses what has no solution (free motions, inverted cells, missing
materials). A :class:`Finding` has a level: ``"error"`` (the result cannot be used), ``"warning"`` (look at it) or
``"note"``. The thresholds are experience and not standards; every text names the number it is about."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.fem.mesh.kernels import NEARLY_CONSTANT_VOLUME
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quality import quality_from_nodes

if TYPE_CHECKING:
    from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
    from toporlogy.fem.mesh.part_history import HistorySolution, Path
    from toporlogy.fem.mesh.second_order import SecondOrder

__all__ = ["SMALL", "Finding", "check_history", "check_mesh", "check_model", "check_solution", "one_cell_walls"]

SMALL = 0.05
"""An effect that is left out and changes an answer by this part of it or less is called small."""

_LINEAR = {"T3": "T6", "T4": "T10"}
_FLAT = 5.0                                             # an ordinary H8 cell this much wider than thick bends badly
_LEAN = 35.0                                            # degrees; a mitred right angle has 22.5 in the mean
_UNEVEN = 2.0                                           # a strip of one such row of thin cells is a tenth too stiff


@dataclass(frozen=True)
class Finding:
    level: str
    code: str
    text: str
    place: tuple[float, ...] | None = None

    def told(self) -> dict[str, Any]:
        """As it stands in results.json."""
        return {"level": self.level, "code": self.code, "text": self.text,
                "at": None if self.place is None else list(self.place)}

    def __str__(self) -> str:
        at = "" if self.place is None else " at (" + ", ".join(f"{v:.4g}" for v in self.place) + ")"
        return f"{self.level}: {self.text}{at}"


def _tuple(x: Any) -> tuple[float, ...]:
    return tuple(float(v) for v in np.asarray(x).ravel())


def check_mesh(mesh: Mesh, most: int = 60_000, thin: np.ndarray | None = None) -> list[Finding]:
    """Shape of the cells, nodes that lie on each other, nodes of no cell. Of very large meshes every n-th cell is
    looked at, at most ``most`` in all. ``thin`` (cells,): cells that are made to be flat."""
    out: list[Finding] = []
    pick = np.arange(0, mesh.n_cells, max(1, -(-mesh.n_cells // most)))
    if thin is not None:
        pick = pick[~thin[pick]]
    q = quality_from_nodes(mesh.ref, mesh.points[mesh.cells[pick]])
    bad = q.mean_ratio_min < 0.1
    if bad.any():
        k = int(np.argmin(q.mean_ratio_min))
        out.append(Finding("warning", "shape", f"{int(bad.sum())} of {len(pick)} cells looked at are nearly flat (mean "
                           f"ratio below 0.1, the worst {q.mean_ratio_min[k]:.2g}); stresses there are poor",
                           _tuple(mesh.points[mesh.cells[pick[k]]].mean(axis=0))))
    used = mesh.used_nodes()
    if len(used) < mesh.n_nodes:
        out.append(Finding("note", "unused_nodes", f"{mesh.n_nodes - len(used)} node(s) belong to no cell"))
    X = mesh.points[used]
    size = float(np.ptp(X, axis=0).max())
    pairs = cKDTree(X).query_pairs(1e-7 * size, output_type="ndarray")
    for name in [k[:-2] for k in mesh.node_sets if k.endswith("_a") and f"{k[:-2]}_b" in mesh.node_sets]:
        cut = np.union1d(mesh.node_sets[f"{name}_a"], mesh.node_sets[f"{name}_b"])                # a crack or a bolt
        pairs = pairs[~np.isin(used[pairs], cut).all(axis=1)]
    if len(pairs):
        out.append(Finding("warning", "gap", f"{len(pairs)} pair(s) of nodes lie on each other without being one: "
                           "the body is open there, unless a connection closes it", _tuple(X[pairs[0, 0]])))
    if mesh.element in ("T4", "T10", "T11"):
        share, thinnest, place = one_cell_walls(mesh)
        if share > 0.05:
            stiff = mesh.element == "T4"
            out.append(Finding("warning" if stiff else "note", "one_cell_wall", f"{100 * share:.0f} % of the surface "
                               f"lies over a wall that is one cell thick, the thinnest {thinnest:.4g}; "
                               + ("such a wall is much too stiff in bending" if stiff else
                                  "stresses across it are rough values"), place))
    return out


def one_cell_walls(mesh: Mesh) -> tuple[float, float, tuple[float, ...] | None]:
    """(share of the surface, smallest thickness, its place) of the walls of a tetrahedral mesh that are one cell thick:
    facets whose cell reaches with its fourth corner to a facet that looks the other way."""
    facets = mesh.boundary_facets()
    tri = mesh.facet_nodes(facets)[:, :3]
    X = mesh.points
    n = np.cross(X[tri[:, 1]] - X[tri[:, 0]], X[tri[:, 2]] - X[tri[:, 0]])
    corners = mesh.cells[facets[:, 0], :4]
    tip = corners[(corners[:, :, None] != tri[:, None, :]).all(axis=2)]
    high = np.einsum("ij,ij->i", X[tip] - X[tri[:, 0]], n)
    n = np.where(high[:, None] > 0.0, -1.0, 1.0) * n                                                     # outwards
    area = np.linalg.norm(n, axis=1)
    n = n / area[:, None]
    order = np.argsort(tri.ravel(), kind="stable")
    at, of = tri.ravel()[order], order // 3
    first = np.searchsorted(at, tip)
    many = np.searchsorted(at, tip, side="right") - first                                     # facets that meet there
    here = np.repeat(np.arange(len(tip)), many)
    there = of[np.repeat(first - np.cumsum(many) + many, many) + np.arange(int(many.sum()))]
    thin = np.zeros(len(tip), bool)
    thin[here[np.einsum("ij,ij->i", n[here], n[there]) < -0.5]] = True
    if not thin.any():
        return 0.0, float("inf"), None
    t = np.where(thin, np.abs(high) / area, np.inf)
    k = int(np.argmin(t))
    return float(area[thin].sum() / area.sum()), float(t[k]), _tuple(X[tri[k]].mean(axis=0))


def _leaning(X: np.ndarray, axis: np.ndarray) -> np.ndarray:
    """How far the edges of H8 cells ``X`` (cells, 8, 3) through the wall, along the direction ``axis`` of the reference
    cell, are from being square to its middle, degrees; the mean of the four."""
    low = np.array([[0, 3, 7, 4], [0, 1, 5, 4], [0, 1, 2, 3]])[axis]
    high = np.array([[1, 2, 6, 5], [3, 2, 6, 7], [4, 5, 6, 7]])[axis]
    a, b = np.take_along_axis(X, low[:, :, None], axis=1), np.take_along_axis(X, high[:, :, None], axis=1)
    mid, d = 0.5 * (a + b), b - a
    n = np.cross(mid[:, 2] - mid[:, 0], mid[:, 3] - mid[:, 1])[:, None]
    cos = np.abs((d * n).sum(axis=2)) / (np.linalg.norm(d, axis=2) * np.linalg.norm(n, axis=2))
    return np.asarray(np.degrees(np.arccos(np.clip(cos, 0.0, 1.0))).mean(axis=1))


def _uneven(X: np.ndarray, axis: np.ndarray) -> np.ndarray:
    """The longer over the shorter of two opposite sides in the plane of the wall, of H8 cells ``X`` (cells, 8, 3) whose
    direction ``axis`` of the reference cell leads through it."""
    low = np.array([[0, 3, 7, 4], [0, 1, 5, 4], [0, 1, 2, 3]])[axis]
    high = np.array([[1, 2, 6, 5], [3, 2, 6, 7], [4, 5, 6, 7]])[axis]
    mid = 0.5 * (np.take_along_axis(X, low[:, :, None], axis=1) + np.take_along_axis(X, high[:, :, None], axis=1))
    side = np.linalg.norm(np.roll(mid, -1, axis=1) - mid, axis=2)
    pair = np.sort(np.stack([side[:, [0, 2]], side[:, [1, 3]]], axis=1), axis=2)
    return np.asarray((pair[:, :, 1] / np.maximum(pair[:, :, 0], 1e-12 * side.max(axis=1, keepdims=True))).max(axis=1))


def check_model(model: ElasticModel) -> list[Finding]:
    """The mesh, the kind of cells for the material, pieces without a connection, what the model itself remarked."""
    m, thin = model.mesh, model.problem.thin
    out = check_mesh(m, thin=None if thin is None else thin >= 0)
    out += [Finding("warning", "model", t) for t in model.warnings] + [Finding("note", "model", t) for t in model.notes]
    if m.element in _LINEAR:
        out.append(Finding("warning", "linear_cells", f"{m.element} cells are much too stiff in bending and in nearly "
                           f"incompressible material; use {_LINEAR[m.element]}"))
    if m.element == "H8":
        X = m.cell_points()
        sides = np.sort(np.stack([np.linalg.norm(X[:, list(b)].mean(axis=1) - X[:, list(a)].mean(axis=1), axis=1)
                                  for a, b in (((0, 3, 4, 7), (1, 2, 5, 6)), ((0, 1, 4, 5), (2, 3, 6, 7)),
                                               ((0, 1, 2, 3), (4, 5, 6, 7)))], axis=1), axis=1)
        plain = np.ones(m.n_cells, bool) if thin is None else thin < 0
        ratio = sides[:, 1] / sides[:, 0]
        if (flat := plain & (ratio > _FLAT)).any():
            out.append(Finding("warning", "flat_cells", f"{int(flat.sum())} H8 cells are up to {ratio[flat].max():.3g} "
                               "times as wide as thick and far too stiff when they are bent; with thin: true "
                               "(mesh.thin in a file) they bend like shells"))
    if thin is not None:
        on = np.flatnonzero(thin >= 0)
        lean = _leaning(m.cell_points(on), thin[on])
        if (bad := lean > _LEAN).any():
            k = int(lean.argmax())
            out.append(Finding("warning", "crooked_thin_cells", f"{int(bad.sum())} thin cells have sides that are not "
                               f"square to the wall ({lean[k]:.0f} degrees off) and may be too stiff: they need rows "
                               "of cells through the wall, as the parts wall and box have them and a drawing of the "
                               "wall that is pushed through its thickness",
                               _tuple(m.cell_points(on[[k]])[0].mean(axis=0))))
        uneven = _uneven(m.cell_points(on), thin[on])
        if (bad := uneven > _UNEVEN).any():
            k = int(uneven.argmax())
            out.append(Finding("note", "uneven_thin_cells", f"{int(bad.sum())} thin cells have opposite sides, one up "
                               f"to {uneven[k]:.3g} times as long as the other. Where the wall is bent in its plane "
                               "such cells are too stiff, one row of them by a quarter with sides of four to one; "
                               "several rows across it make up for that",
                               _tuple(m.cell_points(on[[k]])[0].mean(axis=0))))
    nu, kept = float(model.poisson().max()), model.problem.volume
    if nu >= NEARLY_CONSTANT_VOLUME:
        if kept is not None:
            out.append(Finding("note", "incompressible", f"Poisson's ratio {nu:g}: {int((kept >= 0).sum())} of the "
                               f"{m.n_cells} cells change their volume together ("
                               + ("a linear function in each" if kept.max() > 0 else "one number for each")
                               + "); asked for it at every point they would be far too stiff"))
        elif m.element in ("T3", "T4"):
            out.append(Finding("warning", "incompressible", f"Poisson's ratio {nu:g}: {m.element} cells that keep "
                               "their volume can hardly deform, and the estimated error does not show it: with ν = "
                               "0.4999 nearly three quarters of a displacement were missing where it said 16 to 18 %; "
                               f"use {_LINEAR[m.element]}"))
        else:
            more = "T7" if m.element == "T6" else "T11"
            out.append(Finding("warning", "incompressible", f"Poisson's ratio {nu:g}: these {m.element} cells ask "
                               "for a constant volume at more points than they can serve, are too stiff, and their "
                               "mean stress jumps up and down; " + (
                                   f"{more} cells do not (toporlogy.fem.mesh.mesh.bubbled; an analysis file takes "
                                   "them)" if m.element in ("T6", "T10") else "they need not") + ", unless dilatation "
                               "is full"))
    for a in model.materials:
        E = a.E if a.D is None else float(np.diag(np.asarray(a.D, float)).max())
        c = float(np.sqrt(E / a.rho)) if a.rho > 0.0 else 1e3
        if not 20.0 < c < 3e7:                          # rubber in m/s: 30, diamond in mm/s: 2e7
            out.append(Finding("warning", "density", f"E = {E:.4g} and rho = {a.rho:.4g} do not seem to fit: the "
                               f"speed of sound √(E/rho) would be {c:.2g} lengths per second (steel: 5 200 m/s, 5.2e6 "
                               "mm/s). With N and mm a density is in t/mm³: 7.85e-9 for steel"))
    ties = [r for r in model.rows if not r.support]
    if any(f.code == "gap" for f in out) and ties:
        text = "the body is open there, unless a connection closes it"
        out = [Finding("note", f.code, f.text.replace(text, "there are connections in the model"), f.place)
               if f.code == "gap" else f for f in out]
    return out


def _large(case: str, u: float, size: float, q: SecondOrder | None) -> Finding | None:
    """A case that small displacements do not describe: by the next terms ``q`` of large ones, or by a rule of thumb."""
    if q is None:
        return None if u <= 0.05 * size else Finding(
            "warning", "large_displacement", f"case {case!r}: the largest displacement is {100 * u / size:.0f} % of "
            "the size of the body; the theory of small displacements may not hold")
    if q.size > SMALL:
        way = f"move their points about {100 * abs(q.softer):.2g} % {'further' if q.softer > 0 else 'less far'}"
        return Finding("warning", "large_displacement", f"case {case!r}: small displacements do not hold. With the "
                       f"next terms of large ones the loads {way}, and the largest stress changes by about "
                       f"{100 * q.stress:.2g} %; a history with large displacements gives the answer")
    if q.pressure is not None and abs(q.pressure) > SMALL:
        return Finding("warning", "large_displacement", f"case {case!r}: a pressure that turns with its face would "
                       f"change the way of the loads by about {100 * q.pressure:.2g} %; this solution keeps its "
                       "direction. A history with large displacements turns it")
    return None


def check_solution(solution: ModelSolution, yield_stress: Sequence[float | None] | None = None,
                   largest: dict[str, tuple[float, Any]] | None = None,
                   second: Mapping[str, SecondOrder] | None = None) -> list[Finding]:
    """Balance of the forces, size of the displacements and strains, stress against the yield stress of the material
    (``yield_stress``: one per material, ``largest``: case → largest von Mises stress and its place, from the recovered
    stress, ``second``: case → :func:`~toporlogy.fem.mesh.second_order.second_order`; all optional)."""
    m, out = solution.model, []
    size = float(np.ptp(m.mesh.points[m.mesh.used_nodes()], axis=0).max())
    for case in solution.names:
        b = solution.balance(case)
        rest = max(b["force error"], b["moment error"])
        if rest > 1e-6:
            out.append(Finding("error" if rest > 1e-3 else "warning", "balance",
                               f"case {case!r}: loads and reactions differ by {rest:.1e} of the loads"))
        moved = solution.displacement(case)
        if any(p.at is not None for p in m.contacts):                    # a part that slides far is moved, not turned
            _, piece = m.mesh.components()
            part = np.zeros(m.mesh.n_nodes, int)
            part[m.mesh.cells.ravel()] = np.repeat(piece, m.mesh.cells.shape[1])
            count = np.maximum(np.bincount(part), 1)
            moved = moved - np.stack([np.bincount(part, v) / count for v in moved.T], axis=1)[part]
        u = float(np.linalg.norm(moved, axis=1).max())
        far = None if solution.large else _large(case, u, size, (second or {}).get(case))
        out += [far] if far is not None else []
        if largest and yield_stress and case in largest:
            s, x = largest[case]
            limit = min((v for v in yield_stress if v), default=None)
            if limit is not None and s > limit:
                out.append(Finding("warning", "yield", f"case {case!r}: the largest von Mises stress {s:.4g} is above "
                                   f"the yield stress {limit:.4g}; this calculation knows no yielding", _tuple(x)))
    if "fallback" in solution.info:
        out.append(Finding("note", "solver", f"the iterative solver gave up ({solution.info['fallback']}); the direct "
                           "one was used"))
    return out


def _given(s: HistorySolution) -> list[dict[str, Any]]:
    """The steps of a history under the loads that were given over time."""
    b = s.beyond
    return s.log if b is None else [q for q in s.log if q["t"] <= b.start]


def _beyond(b: Path) -> list[Finding]:
    """What the path after the last time of the loads has shown."""
    if b.limit is not None:
        text = (f"the part carries {b.limit:.5g} times {b.case!r}, its limit load; after that the load falls, to "
                f"{b.lowest:.5g} times at the least, and the path ends at {b.last:.5g} times")
    elif b.still:
        text = (f"the part carries {b.last:.5g} times {b.case!r}: from there on the displacements grow and the load "
                "does not")
    elif b.names:
        text = (f"the load grows up to the end of the path, to {b.last:.5g} times {b.case!r}: no limit load before "
                "that")
    else:
        text = f"the path beyond the last time was not followed: {b.why}"
    if b.why and b.names:
        text += f". The path ends early: {b.why}"
    out = [Finding("warning" if b.why else "note", "limit_load", text)]
    if b.branch is not None:
        assert b.branch_at is not None
        where = f"between {b.branch[0]:.5g} and {b.branch[1]:.5g} times {b.case!r} another path begins"
        if b.at is not None and b.branch_at > b.at:
            out.append(Finding("note", "branch", f"behind the limit load, {where}, which is not followed"))
        else:
            out.append(Finding("warning", "branch", f"{where}: the tangent has more negative eigenvalues than the "
                               "turns of the load explain. A real part gives way along it, before the load at which "
                               "this path does. An imperfection in the shape in which the part buckles leads there"))
    return out


def _end_of(s: HistorySolution) -> str:
    """What the end of a history that stopped looks like: a limit load, or steps that are too large."""
    log = _given(s)
    t, u = np.array([0.0, *(q["t"] for q in log)]), np.array([0.0, *(q["displacement"] for q in log)])
    if len(t) < 4:
        return "A load that the part cannot carry ends like this, and steps that are too large, too"
    speed = np.abs(np.diff(u)) / np.diff(t)
    grows = float(speed[-1] / speed[0]) if speed[0] > 0.0 else math.inf
    if grows > 10.0:
        return (f"At the end the displacements grow {grows:.3g} times as fast as at the start: the part gives way, "
                "this is its limit load for these steps")
    return (f"At the end the displacements grow only {grows:.3g} times as fast as at the start, which does not look "
            "like a limit load; smaller steps may go on")


def _late(law: Any, steps: np.ndarray) -> float:
    """How far a stress can be off because the backstresses of ``law`` (C, gamma) follow in implicit steps, for the
    growth of the plastic strain in every step: after n equal steps dp a backstress has (1 + gamma dp)^-n of its way
    before it and not exp(-n gamma dp), and that way is 2 C/gamma at most."""
    C, g = np.asarray(getattr(law, "C", ())), np.asarray(getattr(law, "gamma", ()))
    if C.shape != g.shape or C.ndim != 1 or not len(C) or not len(steps):
        return 0.0
    most = 0.0
    for c, z in zip(C[g > 0.0] / g[g > 0.0], g[g > 0.0] * float(steps.max()), strict=True):
        if z > 0.0:
            n = np.arange(1, 4 + int(4.0 / z)) if z > 1e-3 else np.array([1.0 / z])
            most += 2.0 * float(c) * float(((1.0 + z) ** -n - np.exp(-z * n)).max())
    return most


def check_history(s: HistorySolution) -> list[Finding]:
    """Whether the history reached its end, what left the range of small strains, the balance of work and energy,
    steps that are too large for a backstress, unstable states, a stress that was larger between the times of the
    report, cells that lock in plastic flow."""
    m, out = s.model, []
    if s.stopped:
        out.append(Finding("error", "history", f"the history ends at t = {_given(s)[-1]['t']:.6g}, before its last "
                           f"time: {s.stopped}. Nothing is known about later times. " + _end_of(s)))
    if s.beyond is not None:
        out += _beyond(s.beyond)
    for quantity, (t, x) in s.left().items():
        if x.of:
            out.append(Finding("warning", "beyond_tests", f"from t = {t:.4g} on, {x}: the tests behind the numbers of "
                                                          "this material do not go so far, there the law is a guess"))
            continue
        why = "small strains and rotations; history.large: true is for larger ones" if quantity in (
            "rotation", "strain") else "the range of the law"
        out.append(Finding("warning", "range", f"from t = {t:.4g} on the part leaves the range of {why}: {x}"))
    for name in s.names:
        w, state = s.imbalance(name), s.state(name)
        if w > 0.05:
            out.append(Finding("warning", "energy", f"{name!r}: the work of the loads and the energies of the material "
                               f"differ by {100 * w:.0f} % of the work, an error of the time steps; smaller steps make "
                               "it smaller"))
        if state.negative and (s.beyond is None or name not in s.beyond.names):
            out.append(Finding("warning", "unstable", f"{name!r}: the equilibrium is unstable under these loads "
                               f"({state.negative} negative eigenvalue(s) of the tangent); a real part would have "
                               "left it already"))
    seen = {s.states[name].t: q["von Mises"] for name in s.names for q in s.log if q["t"] == s.states[name].t}
    top = max(_given(s), key=lambda q: q["von Mises"])
    grown = np.diff([0.0, *(q["plastic strain"] or 0.0 for q in s.log)])
    off = max((_late(law, grown) for law in s.part.laws), default=0.0)
    if off > 0.03 * top["von Mises"]:
        out.append(Finding("warning", "steps", f"the plastic strain grows by up to {float(grown.max()):.2g} in one "
                           f"step, much for the backstress of this material: stresses can be off by up to {off:.3g}. "
                           "A smaller history.step makes that smaller in proportion"))
    if seen and top["von Mises"] > 1.02 * max(seen.values()):
        out.append(Finding("note", "between", f"the stress was largest at t = {top['t']:.4g} (von Mises "
                           f"{top['von Mises']:.4g} in a point of a cell), which is not a time of the report; limits "
                           "do not look at it"))
    dim, hp = m.dim, s.part.hp
    crept = hp.store.committed.get("p_cr")
    flowed = max([*(q["plastic strain"] or 0.0 for q in s.log), 0.0 if crept is None else float(crept.max())])
    if flowed > 5e-3 and (m.dim == 3 or m.plane != "stress"):
        if m.mesh.element in ("T3", "T4"):
            out.append(Finding("warning", "cells_that_cannot_flow", f"{m.mesh.element} cells are too stiff when a "
                               "material flows and keeps its volume; use second-order cells"))
        elif hp.soft is None and hp.nq > math.comb(m.mesh.ref.degree - 1 + dim, dim) and (
                hp.thin is None or len(hp.thin.cells) < hp.ne):                   # thin cells get thinner by themselves
            out.append(Finding("warning", "cells_that_cannot_flow", f"{m.mesh.element} cells with {hp.nq} points hold "
                               "their volume at too many places to flow; without solve.dilatation: full they can"))
    return out
