"""From a finished density to a CAD solid with exact faces (``docs/foundations/prereg/GP_G10c_solid_of_patches.md``).

    res = finalize(domain, x, preserve=[Keep(...), Cut(...)])            # toporlogy.post: a field and exact roles
    made = rebuild(res, size=3.0)                                        # spline faces, planes and bores, one solid
    made.part, made.regions["bolt 1"].faces, made.report

The free field of the finished density goes on through the envelope and over the bores
(:mod:`toporlogy.post.pipeline`). Its surface is taken a little beyond the envelope, rounded off there, and covered by
quadrilaterals (:mod:`toporlogy.post.dual_surface`) whose grid has the planes of the envelope between its points, so
that the envelope cuts the patches in halves and not into splinters. Smooth patches are fitted to it
(:mod:`toporlogy.cad.patches`), sewn into a solid, and the kernel adds, cuts to size and drills the roles
(:mod:`toporlogy.cad.reconstruct`). The level of the field is chosen so that the solid has the volume of the design.

Every side of a role has a name, such as "load pad +x", "bolt 1", "envelope -z". Where loads and supports act, that
is a face of its own with the area of the drawing. The part is nowhere better than the field: what the field lost of
the design is lost, and what the part does under load has to be calculated (:mod:`toporlogy.workflow.returned_shape`).
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from functools import partial
from typing import Any

import numpy as np

from toporlogy.cad.model import CadPart
from toporlogy.cad.patches import FittedNet, fitted_net, patch_points
from toporlogy.cad.reconstruct import (ExactFace, ToolSolid, exact_faces_there, solid_of_patches, tool_solid,
                                       with_exact_faces)
from toporlogy.post.dual_surface import DualSurface, dual_surface, evened, surface_topology
from toporlogy.post.primitives import (Bound, BoxPrimitive, Cut, CylinderPrimitive, Keep, PlanePrimitive, Role,
                                       SpherePrimitive, assemble)
from toporlogy.post.sdf import solid_volume

__all__ = ["Rebuilt", "free_patches", "rebuild", "tools_of_roles"]

Change = Callable[[np.ndarray], np.ndarray]
SPECK = 0.1
"""An island of an exact face, or an opening in one, that is narrower than this part of a patch is smoothed away."""


@dataclass(frozen=True, eq=False)
class Rebuilt:
    """``part``; ``regions``: what became of every side of every role; ``tools``: the roles as solids; ``net`` and
    ``surface`` before the kernel; ``phi(X)``: the field whose zero the patches follow; ``size`` of the quadrilaterals;
    ``volume``: the one that was asked for; ``report``."""

    part: CadPart
    regions: dict[str, ExactFace]
    tools: tuple[ToolSolid, ...]
    net: FittedNet
    surface: DualSurface
    phi: Change
    size: float
    volume: float
    report: dict[str, Any] = field(default_factory=dict)

    @property
    def free_faces(self) -> tuple[int, ...]:
        """The faces that no role gave."""
        exact = {f for r in self.regions.values() for f in r.faces}
        return tuple(f.id for f in self.part.faces if f.id not in exact)


def tools_of_roles(roles: Sequence[Role], long: float) -> list[tuple[Role, ToolSolid]]:
    """The roles of :mod:`toporlogy.post.primitives` as solids. ``long``: how far things without an end go. A role
    without a formula (an envelope on a grid) raises :class:`ValueError`."""
    out = []
    for i, r in enumerate(roles):
        p, name = r.shape, r.name or f"{r.role} {i + 1}"
        if isinstance(p, BoxPrimitive):
            t = tool_solid("box", name, lo=p.lo, hi=p.hi)
        elif isinstance(p, CylinderPrimitive):
            a = np.asarray(p.axis, float) / np.linalg.norm(p.axis)
            h = float(p.length) if p.length is not None else 2.0 * long
            t = tool_solid("cylinder", name, origin=np.asarray(p.center, float) - 0.5 * h * a, axis=a, radius=p.radius,
                           height=h)
        elif isinstance(p, SpherePrimitive):
            t = tool_solid("ball", name, centre=p.center, radius=p.radius)
        elif isinstance(p, PlanePrimitive):
            t = tool_solid("beyond", name, origin=p.point, normal=p.normal, size=long)
        else:
            raise ValueError(f"{r.role} {name!r}: a {p.kind} has no solid by formula; give the envelope as a box, a "
                             "plane, a cylinder or a ball")
        out.append((r, t))
    return out


class _FreeField:
    """The free field with a change and a level, rounded off beyond the envelope."""

    def __init__(self, free: Change, change: Change | None, lo: np.ndarray, hi: np.ndarray, beyond: float,
                 round_: float) -> None:
        self.free, self.change, self.level = free, change, 0.0
        self.middle, self.half, self.round = 0.5 * (lo + hi), 0.5 * (hi - lo) + beyond, round_

    def __call__(self, X: np.ndarray) -> np.ndarray:
        X = np.atleast_2d(X)
        p = np.asarray(self.free(X)) - self.level
        if self.change is not None:
            p = p + self.change(X)
        z = np.abs(X - self.middle) - (self.half - self.round)
        box = np.linalg.norm(np.maximum(z, 0.0), axis=1) + np.minimum(z.max(axis=1), 0.0) - self.round
        m = np.maximum(self.round - np.abs(p - box), 0.0) / self.round            # no sharp edge where the box cuts
        return np.asarray(np.maximum(p, box) + 0.25 * self.round * m * m)


def rebuild(result: Any, size: float, change: Change | None = None, volume: float | None = None, fair: float = 1e-2,
            even: int = 4, rounds: int = 5, least: float = 1e-3, accuracy: float = 1e-3, tries: int = 4,
            name: str = "design") -> Rebuilt:
    """The CAD solid of a :class:`~toporlogy.post.pipeline.PostResult`.

    ``size`` of the patches; the finished field has details of about the size of a voxel, and patches of one and a
    half voxels follow it. ``change(X)`` is added to the free field: negative values add material. ``volume``: that of
    the solid to ``accuracy``, the one of the finished field if nothing is given. ``fair`` and ``rounds`` as in
    :func:`~toporlogy.cad.patches.fitted_net`; ``even``: rounds that even out the quadrilaterals. Pieces with less than
    ``least`` of the volume are dropped, and ``report`` says so.

    **Specks.** Where the free surface only just reaches an exact face it leaves an island there, or an opening, of any
    small size, and no mesher follows a gap of a thousandth of a cell. An island or opening smaller than
    (:data:`SPECK` · size)² is smoothed away: the free surface is moved by a fiftieth of the size there, to the side on
    which it closes. ``report["specks"]`` says how many were, ``report["specks left"]`` how many three rounds left.

    The solid has to have as many bodies and handles as the finished surface. If it has not, if the surface does not
    close or the kernel fails, the size is made a tenth smaller, ``tries`` times altogether; ``report["refused"]`` says
    what happened. If the topology is never right, the last solid comes back with ``same topology`` False; if there is
    no solid at all, :class:`RuntimeError` is raised."""
    t = surface_topology(np.asarray(result.F), len(result.V))
    asked = solid_volume(result.phi, result.grid.h) if volume is None else float(volume)
    refused: list[str] = []
    made: Rebuilt | None = None
    for k in range(tries):
        s = size * 0.9 ** k
        try:
            made = _without_specks(partial(_rebuilt, result, s, asked=asked, fair=fair, even=even, rounds=rounds,
                                           least=least, accuracy=accuracy, name=name), change, list(result.roles))
        except RuntimeError as e:
            refused.append(f"{s:.4g}: {e}")
            continue
        try:
            handles = made.part.handles() if made.part.closed else None
        except ValueError:                                         # shells that touch at an edge or a corner
            handles = None
        got = len(made.part.solids), handles
        made.report.update({"handles": got[1], "same topology": got == (t["pieces"], t["handles"]), "refused": refused})
        if made.report["same topology"]:
            return made
        refused.append(f"{s:.4g}: {got[0]} bodies and {got[1]} handles instead of {t['pieces']} and {t['handles']}")
    if made is None:
        raise RuntimeError("; ".join(refused))
    return made


def _without_specks(make: Callable[[Change | None], Rebuilt], change: Change | None, roles: Sequence[Role]
                    ) -> Rebuilt:
    """Made again, up to three times, with the free surface moved a little where it left specks."""
    made, away, there = make(change), 0, []
    for _ in range(3):
        there = _specks(made, roles)
        if not there:
            break
        away += len(there)
        s = made.size
        P, sign = np.array([p for p, _ in there]), np.array([q for _, q in there])

        def nudged(X: np.ndarray, before: Change | None = change, P: np.ndarray = P, sign: np.ndarray = sign,
                   s: float = s) -> np.ndarray:
            d = ((np.atleast_2d(X)[:, None] - P[None]) ** 2).sum(axis=2) / (s * s)
            own = 0.02 * s * np.clip((sign * np.exp(-d)).sum(axis=1), -1.0, 1.0)
            return np.asarray(own if before is None else own + before(X))
        change = nudged
        made = make(change)
        there = _specks(made, roles)
    made.report.update({"specks": away, "specks left": len(there)})
    return made


def _specks(made: Rebuilt, roles: Sequence[Role]) -> list[tuple[np.ndarray, float]]:
    """Places of specks, with +1 where material has to go and -1 where it has to come."""
    p, small, out = made.part, SPECK * made.size, []
    kept = {t.named(side) for r, t in tools_of_roles(roles, 1.0) if isinstance(r, Keep) for side in t.sides}
    # an island on the envelope or in a bore is free material; one on a kept part is where free material leaves it bare
    sign: dict[int, float] = {}
    of: dict[int, float] = {}
    for name in sorted(made.regions, key=lambda k: k not in kept):
        for i in made.regions[name].faces:
            sign[i] = -1.0 if name in kept else 1.0
            of[i] = max(of.get(i, 0.0), made.regions[name].area)
    for i, body in sign.items():
        f = p.faces[i]
        if f.area < small * small and of[i] > 10.0 * f.area:
            out.append((np.asarray(f.centre), body))
        for w in f.wires[1:]:
            rim = [p.edges[e] for e, _ in p.wires[w].edges]
            if sum(e.length for e in rim) < 4.0 * small:
                at = [p.vertices[v].point for e in rim for v in (e.start, e.end) if v is not None]
                out.append((np.mean(at, axis=0), -body))
    return out


class _Setting:
    """The field, the grid of the patches with the planes of the envelope between its points, and the roles."""

    def __init__(self, result: Any, size: float, change: Change | None) -> None:
        self.roles, grid = list(result.roles), result.grid
        boxes = [r.shape for r in self.roles if isinstance(r, Bound) and isinstance(r.shape, BoxPrimitive)]
        if not boxes:
            raise ValueError("an envelope that is a box is needed (Bound with a BoxPrimitive)")
        self.lo = lo = np.max([np.asarray(b.lo, float) for b in boxes], axis=0)
        self.hi = hi = np.min([np.asarray(b.hi, float) for b in boxes], axis=0)
        room = float(min((lo - (grid.origin - 0.5 * grid.h)).min(),
                         (grid.origin + grid.h * (np.asarray(grid.shape) - 0.5) - hi).min()))
        beyond = 0.8 * room
        if beyond < 0.4 * size:
            raise ValueError(f"the field ends {room:.4g} beyond the envelope; patches of {size:.4g} need more")
        self.phi = _FreeField(result.implicit.free, change, lo, hi, beyond, 0.75 * beyond)
        self.h = (hi - lo) / np.maximum(np.round((hi - lo) / size), 1.0)
        self.more = np.ceil(beyond / self.h + 0.51)
        self.step = 1e-4 * float(self.h.max())

    def within(self, X: np.ndarray) -> np.ndarray:
        return np.asarray(np.minimum(X - self.lo, self.hi - X).min(axis=1) > 0.0)

    def visible(self, X: np.ndarray) -> np.ndarray:
        """Points of the free surface that stay on the part."""
        on = np.ones(len(X), bool)
        for r in self.roles:
            s = r.shape.sdf(X)
            on &= s > 0.0 if isinstance(r, Keep | Cut) else s < 0.0
        return on

    def patches(self, fair: float, even: int, rounds: int) -> tuple[DualSurface, FittedNet]:
        phi, h = self.phi, float(self.h.max())
        s = dual_surface(phi, self.lo - self.more * self.h, self.hi + self.more * self.h, h * (1 + 1e-12), sharp=1.0)
        if not s.closed:
            raise RuntimeError(f"the surface does not close with quadrilaterals of {h:.4g}")
        s = evened(s, phi, even)
        return s, fitted_net(s.V, s.Q, lambda X: _on_zero(phi, X, self.step, h), lambda X: _slope(phi, X, self.step)[1],
                             rounds=rounds, fair=fair, counts=self.within)


def free_patches(result: Any, size: float, change: Change | None = None, fair: float = 1e-2, even: int = 4,
                 rounds: int = 5) -> tuple[DualSurface, FittedNet]:
    """The patches of the free surface alone, as they are before the kernel adds the roles; they go on a little beyond
    the envelope. The distances of the net are those inside of it."""
    return _Setting(result, size, change).patches(fair, even, rounds)


def _rebuilt(result: Any, size: float, change: Change | None, asked: float, fair: float, even: int, rounds: int,
             least: float, accuracy: float, name: str) -> Rebuilt:
    q = _Setting(result, size, change)
    phi = q.phi
    phi.level = _level_for(result, change, asked)
    tools = tools_of_roles(q.roles, 2.0 * float(np.linalg.norm(q.hi - q.lo)))
    keep, bound, cut = ([t for r, t in tools if isinstance(r, kind)] for kind in (Keep, Bound, Cut))
    given = beside = 0.0     # volume taken off by the level; what the kernel measures beyond the estimate
    passes = 0
    while True:
        for _ in range(3):                                   # the patches round corners off: give the volume back
            surface, net = q.patches(fair, even, rounds)
            extra, area = _more_than(phi, net.poles, q.visible, q.step)
            move = extra + beside - given
            if abs(move) < 2e-4 * asked:
                break
            phi.level -= move / max(area, 1e-300)
            given += move
        raw = solid_of_patches(net.poles, name)
        made = with_exact_faces(raw, keep, bound, cut, least)
        passes += 1
        off = made.volume - asked
        if abs(off) <= accuracy * asked or passes == 3:
            break
        beside = off - (extra - given)
    dropped = made.name != raw.name
    regions = exact_faces_there(made, [t for _, t in tools])
    names: dict[int, str] = {}
    for g in regions.values():
        for k, f in enumerate(g.faces):
            names.setdefault(f, g.name if len(g.faces) == 1 else f"{g.name} ({k + 1})")
    made = made.named(names)
    return Rebuilt(made, regions, tuple(t for _, t in tools), net, surface, phi, float(size), asked, {
        "size": float(size), "volume": made.volume, "volume error": made.volume / asked - 1.0,
        "patches": len(surface.Q), "faces": len(made.faces), "bodies": len(made.solids), "pieces dropped": dropped,
        "distance rms": net.rms, "distance worst": net.worst, "tangent jump": net.jump, "level": phi.level,
        "volume of the corners": given, "kernel passes": passes, "surface": dict(surface.report)})


def _level_for(result: Any, change: Change | None, asked: float) -> float:
    """The level of the free field for which the whole shape has a volume, on the grid of the field."""
    grid, roles = result.grid, list(result.roles)
    X = grid.points()
    free = np.asarray(result.phi_free, float).ravel()
    if change is not None:
        near = np.abs(free) < 10.0 * grid.h
        free = free.copy()
        free[near] += change(X[near])
    cache = {id(r): r.shape.sdf(X) for r in roles}

    def off(c: float) -> float:
        return solid_volume(assemble(free - c, roles, None, cache), grid.h) - asked
    a, b = -6.0 * grid.h, 6.0 * grid.h
    fa, fb = off(a), off(b)
    if fa > 0.0 or fb < 0.0:
        raise ValueError(f"the volume {asked:.6g} is out of reach of the free surface")
    c = 0.0
    for _ in range(40):                                                                    # regula falsi, Illinois
        c = b - fb * (b - a) / (fb - fa)
        f = off(c)
        if abs(f) <= 1e-6 * asked:
            break
        if f * fb < 0.0:
            a, fa = b, fb
        else:
            fa *= 0.5
        b, fb = c, f
    return float(c)


def _slope(phi: Change, X: np.ndarray, step: float) -> tuple[np.ndarray, np.ndarray]:
    """Length and direction of the gradient."""
    G = np.stack([phi(X + step * e) - phi(X - step * e) for e in np.eye(3)], axis=1) / (2.0 * step)
    g = np.linalg.norm(G, axis=1)
    return g, G / np.maximum(g, 1e-300)[:, None]


def _on_zero(phi: Change, X: np.ndarray, step: float, most: float, rounds: int = 3) -> np.ndarray:
    for _ in range(rounds):
        g, n = _slope(phi, X, step)
        d = np.clip(phi(X) / np.maximum(g, 1e-6), -most, most)
        X = X - d[:, None] * n
    return np.asarray(X)


def _more_than(phi: Change, poles: np.ndarray, visible: Change, step: float) -> tuple[float, float]:
    """The volume between the patches and the zero of the field, and the area, where the patches stay on the part."""
    x, w = np.polynomial.legendre.leggauss(4)
    x, w = 0.5 * (x + 1.0), 0.5 * w
    u, v = (a.ravel() for a in np.meshgrid(x, x, indexing="ij"))
    X = patch_points(poles, u, v)[0]
    e = 1e-4
    du = (patch_points(poles, u + e, v)[0] - patch_points(poles, u - e, v)[0]) / (2 * e)
    dv = (patch_points(poles, u, v + e)[0] - patch_points(poles, u, v - e)[0]) / (2 * e)
    dA = (np.linalg.norm(np.cross(du, dv), axis=-1) * np.outer(w, w).ravel()).ravel()
    X = X.reshape(-1, 3)
    on = np.asarray(visible(X), bool)
    g, _ = _slope(phi, X[on], step)
    return float((phi(X[on]) / np.maximum(g, 0.2) * dA[on]).sum()), float(math.fsum(dA[on].tolist()))
