"""Plane parts drawn with lines and arcs.

An :class:`Outline` is an outer boundary, holes, inner boundaries between materials, and named points. A boundary is a
closed chain of :class:`Side` (line or arc) with names; :func:`polygon` (with rounded corners), :func:`circle`,
:func:`slot` and :func:`path` make them.

The drawing knows its area and its signed distance exactly (arcs are arcs, not polygons).
:mod:`toporlogy.fem.mesh.planar` meshes it, :class:`~toporlogy.solids.Extruded` and
:class:`~toporlogy.solids.Revolved` make solids of it.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

__all__ = ["DrawingError", "Outline", "Side", "circle", "enclosed_area", "inside_polygon", "path", "polygon",
           "polyline", "side_distance", "slot"]

Point = Sequence[float] | np.ndarray


class DrawingError(ValueError):
    """The drawing is not a plane part; the message says where."""

    code = "drawing"


@dataclass(frozen=True)
class Side:
    """The line from ``a`` to ``b``; with ``centre`` the arc from ``a`` to ``b`` that sweeps ``turn`` radians (positive:
    counter-clockwise)."""

    a: tuple[float, float]
    b: tuple[float, float]
    name: str = ""
    centre: tuple[float, float] | None = None
    turn: float = 0.0

    @property
    def radius(self) -> float:
        c = self.centre
        return np.inf if c is None else float(np.hypot(self.a[0] - c[0], self.a[1] - c[1]))

    @property
    def length(self) -> float:
        if self.centre is None:
            return float(np.hypot(self.b[0] - self.a[0], self.b[1] - self.a[1]))
        return self.radius * abs(self.turn)

    def at(self, t: Any) -> np.ndarray:
        """Points (n, 2) at the parts ``t`` in [0, 1] of the length."""
        t = np.atleast_1d(np.asarray(t, float))[:, None]
        a, b = np.asarray(self.a, float), np.asarray(self.b, float)
        if self.centre is None:
            return np.asarray(a + t * (b - a))
        c, w = np.asarray(self.centre, float), self.turn * t[:, 0]
        r = a - c
        X = c + np.stack([np.cos(w) * r[0] - np.sin(w) * r[1], np.sin(w) * r[0] + np.cos(w) * r[1]], axis=1)
        X[t[:, 0] == 0.0], X[t[:, 0] == 1.0] = a, b
        return np.asarray(X)

    def reversed(self) -> Side:
        return replace(self, a=self.b, b=self.a, turn=-self.turn)


def _pair(p: Point) -> tuple[float, float]:
    x, y = (float(v) for v in p)
    if not (np.isfinite(x) and np.isfinite(y)):
        raise DrawingError(f"a point is not finite: {list(p)}")
    return x, y


def _names(names: str | Sequence[str] | None, n: int, what: str) -> list[str]:
    if names is None:
        return [""] * n
    out = [names] * n if isinstance(names, str) else [str(v) for v in names]
    if len(out) != n:
        raise DrawingError(f"{what}: {n} sides but {len(out)} names")
    return out


def polygon(points: Sequence[Point], names: str | Sequence[str] | None = None, radii: float | Sequence[float] = 0.0,
            corners: str | Sequence[str] | None = None) -> list[Side]:
    """Closed polygon; ``names[i]`` is the side from point i to point i + 1, ``radii[i]`` rounds the corner i and
    ``corners[i]`` names that arc (default: no name)."""
    P = np.array([_pair(p) for p in points])
    n = len(P)
    if n < 3:
        raise DrawingError("a polygon needs three points")
    side_names, arc_names = _names(names, n, "polygon"), _names(corners, n, "corners")
    r = np.broadcast_to(np.asarray(radii, float), (n,))
    enter, leave, arcs = P.copy(), P.copy(), {}
    for i in np.flatnonzero(r).tolist():
        u, v = P[i - 1] - P[i], P[(i + 1) % n] - P[i]
        u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
        half = np.arccos(np.clip(u @ v, -1.0, 1.0)) / 2.0
        if r[i] < 0.0 or half < 1e-9 or half > np.pi / 2 - 1e-9:
            raise DrawingError(f"corner {i} cannot be rounded with radius {r[i]:g}")
        d = r[i] / np.tan(half)
        enter[i], leave[i] = P[i] + d * u, P[i] + d * v
        w = (u + v) / np.linalg.norm(u + v)
        turn = np.pi - 2.0 * half
        arcs[i] = (P[i] + r[i] / np.sin(half) * w, turn if u[0] * v[1] - u[1] * v[0] < 0.0 else -turn)
    out: list[Side] = []
    for i in range(n):
        j = (i + 1) % n
        if (enter[j] - leave[i]) @ (P[j] - P[i]) < -1e-12 * np.sum((P[j] - P[i]) ** 2):
            raise DrawingError(f"the radii at the corners {i} and {j} do not fit on the side between them")
        if i in arcs:
            out.append(Side(_pair(enter[i]), _pair(leave[i]), arc_names[i], _pair(arcs[i][0]), arcs[i][1]))
        if np.linalg.norm(enter[j] - leave[i]) > 1e-12 * np.linalg.norm(P[j] - P[i]):
            out.append(Side(_pair(leave[i]), _pair(enter[j]), side_names[i]))
        else:
            enter[j] = leave[i]
    return out


def circle(centre: Point, radius: float, name: str = "") -> list[Side]:
    """A full circle, in four arcs of one name."""
    c, r = _pair(centre), float(radius)
    if not (np.isfinite(r) and r > 0.0):
        raise DrawingError(f"radius {radius!r}")
    P = [(c[0] + r, c[1]), (c[0], c[1] + r), (c[0] - r, c[1]), (c[0], c[1] - r)]
    return [Side(P[i], P[(i + 1) % 4], name, c, np.pi / 2) for i in range(4)]


def slot(a: Point, b: Point, radius: float, name: str = "") -> list[Side]:
    """A slot with round ends about ``a`` and ``b``."""
    p, q = np.array(_pair(a)), np.array(_pair(b))
    u = q - p
    if not (radius > 0.0 and np.linalg.norm(u) > 0.0):
        raise DrawingError("a slot needs two different points and a positive radius")
    n = radius * np.array([-u[1], u[0]]) / np.linalg.norm(u)
    c = [_pair(v) for v in (p - n, q - n, q + n, p + n)]
    m = [_pair(q + radius * u / np.linalg.norm(u)), _pair(p - radius * u / np.linalg.norm(u))]
    return [Side(c[0], c[1], name), Side(c[1], m[0], name, _pair(q), np.pi / 2),
            Side(m[0], c[2], name, _pair(q), np.pi / 2), Side(c[2], c[3], name),
            Side(c[3], m[1], name, _pair(p), np.pi / 2), Side(m[1], c[0], name, _pair(p), np.pi / 2)]


def path(start: Point, *moves: Mapping[str, Any]) -> list[Side]:
    """A closed boundary from ``start``: every move is ``{"to": point, "name": str}`` and for an arc one of ``"centre"``
    (with ``"clockwise": True`` for that way round), ``"through"`` (a point between) or ``"radius"`` (the shorter arc;
    positive: centre on the left). The last move must come back to ``start``; ``{"to": "start"}`` does."""
    out: list[Side] = []
    first = at = _pair(start)
    for k, m in enumerate(moves):
        extra = set(m) - {"to", "name", "centre", "clockwise", "through", "radius"}
        if extra or "to" not in m or len({"centre", "through", "radius"} & set(m)) > 1:
            raise DrawingError(f"move {k}: 'to', 'name' and one of 'centre', 'through', 'radius'; got {sorted(m)}")
        to = first if isinstance(m["to"], str) and m["to"] == "start" else _pair(m["to"])
        a, b, name = np.array(at), np.array(to), str(m.get("name", ""))
        c = None
        ccw = not m.get("clockwise", False)
        if "centre" in m:
            c = np.array(_pair(m["centre"]))
        elif "through" in m:
            q = np.array(_pair(m["through"]))
            A = 2.0 * np.array([q - a, b - a])
            if abs(np.linalg.det(A)) < 1e-12 * np.linalg.norm(A) ** 2:
                raise DrawingError(f"move {k}: the three points of the arc lie on a line")
            c = np.linalg.solve(A, [q @ q - a @ a, b @ b - a @ a])
            ccw = (q - a)[0] * (b - a)[1] - (q - a)[1] * (b - a)[0] > 0.0
        elif "radius" in m:
            r, d = float(m["radius"]), b - a
            h2 = r * r - d @ d / 4.0
            if h2 < -1e-12 * r * r or not d.any():
                raise DrawingError(f"move {k}: no arc of radius {abs(r):g} joins points {np.linalg.norm(d):g} apart")
            ccw = r > 0.0
            c = (a + b) / 2.0 + np.sign(r) * np.sqrt(max(h2, 0.0)) * np.array([-d[1], d[0]]) / np.linalg.norm(d)
        if c is None:
            out.append(Side(at, to, name))
        else:
            ra, rb = np.linalg.norm(a - c), np.linalg.norm(b - c)
            if abs(ra - rb) > 1e-9 * max(ra, rb):
                raise DrawingError(f"move {k}: the ends of the arc are {ra:g} and {rb:g} away from its centre")
            turn = float(np.arctan2(b[1] - c[1], b[0] - c[0]) - np.arctan2(a[1] - c[1], a[0] - c[0]))
            turn = turn % (2 * np.pi) or 2 * np.pi if ccw else -((-turn) % (2 * np.pi) or 2 * np.pi)
            if to == at:
                raise DrawingError(f"move {k}: a full circle in one move; use circle()")
            out.append(Side(at, to, name, _pair(c), turn))
        at = to
    if at != first:
        raise DrawingError(f"the boundary is not closed: it ends at {at} and began at {first}")
    return out


def polyline(sides: Sequence[Side], per_turn: int = 72) -> np.ndarray:
    """Corner points of a polyline along the sides (arcs in short pieces)."""
    return np.concatenate([s.at(np.linspace(0.0, 1.0, 1 + (1 if s.centre is None else max(
        2, int(np.ceil(abs(s.turn) / (2 * np.pi) * per_turn)))))[:-1]) for s in sides])


def enclosed_area(sides: Sequence[Side]) -> float:
    """Area to the left of the chain, exact for arcs."""
    out = 0.0
    for s in sides:
        out += 0.5 * (s.a[0] * s.b[1] - s.a[1] * s.b[0])
        if s.centre is not None:
            out += 0.5 * s.radius ** 2 * (s.turn - np.sin(s.turn))                # the piece between arc and chord
    return out


def side_distance(side: Any, P: np.ndarray) -> np.ndarray:
    """Distance of the points ``P`` (n, 2) to a :class:`Side`."""
    P, a, b = np.asarray(P, float), np.asarray(side.a, float), np.asarray(side.b, float)
    if side.centre is None:
        e = b - a
        t = np.clip((P - a) @ e / (e @ e), 0.0, 1.0)
        return np.asarray(np.linalg.norm(P - a - t[:, None] * e, axis=1))
    c = np.asarray(side.centre, float)
    q, r = P - c, a - c
    rho = np.linalg.norm(q, axis=1)
    w = np.arctan2(r[0] * q[:, 1] - r[1] * q[:, 0], q @ r)                            # angle from the start of the arc
    w = np.where(side.turn > 0.0, w % (2 * np.pi), (-w) % (2 * np.pi))
    ends = np.minimum(np.linalg.norm(P - a, axis=1), np.linalg.norm(P - b, axis=1))
    return np.where(w <= abs(side.turn), np.minimum(np.abs(rho - np.linalg.norm(r)), ends), ends)


def _halves(s: Side) -> list[Side]:
    """Arcs of more than a quarter turn cut in pieces, so that each lies on one side of its chord."""
    k = 1 if s.centre is None else int(np.ceil(abs(s.turn) / (np.pi / 2) - 1e-9))
    if k == 1:
        return [s]
    X = [_pair(p) for p in s.at(np.linspace(0.0, 1.0, k + 1))]
    return [replace(s, a=X[i], b=X[i + 1], turn=s.turn / k) for i in range(k)]


@dataclass
class _Loop:
    sides: list[Side]
    kind: str                                               # "part", "hole", "region"
    name: str


class Outline:
    """A plane part: ``Outline(polygon(...))``, then :meth:`hole`, :meth:`inside` (another material), :meth:`point`.

    ``region`` names the material of the part. Boundaries do not cross or touch each other."""

    def __init__(self, sides: Sequence[Side], region: str = "part") -> None:
        self.loops: list[_Loop] = []
        self.points: dict[str, tuple[float, float]] = {}
        self._add(sides, "part", region)

    def _add(self, sides: Sequence[Side], kind: str, name: str) -> None:
        sides = list(sides)
        for s, n in zip(sides, [*sides[1:], *sides[:1]], strict=True):
            if s.b != n.a:
                raise DrawingError(f"the sides are no closed chain: one ends at {s.b}, the next begins at {n.a}")
            if s.length <= 0.0:
                raise DrawingError(f"a side of length zero at {s.a}")
        area = enclosed_area(sides)
        if len(sides) < 2 or abs(area) <= 1e-14 * sum(s.length for s in sides) ** 2:
            raise DrawingError("a boundary that encloses nothing")
        if area < 0.0:
            sides = [s.reversed() for s in reversed(sides)]
        self.loops.append(_Loop(sides, kind, name))

    def hole(self, sides: Sequence[Side]) -> Outline:
        """Cut a hole."""
        self._add(sides, "hole", "")
        return self

    def inside(self, sides: Sequence[Side], region: str) -> Outline:
        """A named region inside the part (another material); the mesh follows its boundary."""
        self._add(sides, "region", region)
        return self

    def point(self, at: Point, name: str) -> Outline:
        """A named point that becomes a node (for a point load or a reading)."""
        self.points[str(name)] = _pair(at)
        return self

    @property
    def sides(self) -> list[Side]:
        return [s for loop in self.loops for s in loop.sides]

    @property
    def area(self) -> float:
        """Area of the material, exact."""
        return sum(enclosed_area(p.sides) * {"part": 1.0, "hole": -1.0, "region": 0.0}[p.kind] for p in self.loops)

    def label(self, X: np.ndarray) -> np.ndarray:
        """Number of the innermost boundary around each point of ``X`` (n, 2); −1 outside."""
        out, best = np.full(len(X), -1), np.full(len(X), np.inf)
        for k, loop in enumerate(self.loops):
            size = enclosed_area(loop.sides)
            on = inside_polygon(polyline(loop.sides), X) & (size < best)
            out[on], best[on] = k, size
        return out

    # ------------------------------------------------------------------ as a shape in the plane
    dim = 2

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        X = polyline(self.loops[0].sides, 720)
        far = [X]
        for s in self.loops[0].sides:                                              # where an arc is farthest out
            if s.centre is not None:
                E = np.asarray(s.centre) + s.radius * np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
                far.append(E[side_distance(s, E) <= 1e-12 * s.radius])
        X = np.concatenate(far)
        return X.min(axis=0), X.max(axis=0)

    def contains(self, P: np.ndarray) -> np.ndarray:
        """Points in the material, exact at arcs: in the polygon of the chords, turned over between a chord and its
        arc."""
        P = np.asarray(P, float)
        out = np.zeros(len(P), bool)
        for loop in self.loops:
            if loop.kind == "region":
                continue
            half = [h for s in loop.sides for h in _halves(s)]
            here = inside_polygon(np.array([h.a for h in half]), P)
            for h in half:
                if h.centre is not None:
                    c, a, b = np.asarray(h.centre), np.asarray(h.a), np.asarray(h.b)
                    e = b - a
                    cross = e[0] * (P[:, 1] - a[1]) - e[1] * (P[:, 0] - a[0])
                    left = (cross > 0.0) | ((cross == 0.0) & (e[1] < 0.0 or (e[1] == 0.0 and e[0] > 0.0)))   # as above
                    beyond = ~left if h.turn > 0.0 else left
                    here ^= beyond & (((P - c) ** 2).sum(axis=1) < h.radius ** 2)
            out = here if loop.kind == "part" else out & ~here
        return out

    def sdf(self, P: np.ndarray) -> np.ndarray:
        """Signed distance to the boundary of the material, negative inside (inner boundaries between materials do not
        count)."""
        P = np.asarray(P, float)
        d = np.full(len(P), np.inf)
        for loop in self.loops:
            if loop.kind != "region":
                for s in loop.sides:
                    d = np.minimum(d, side_distance(s, P))
        return np.where(self.contains(P), -d, d)

    def check(self) -> None:
        """Raise when boundaries cross or touch, or when a hole or a region does not lie in the part."""
        chains = [polyline(p.sides) for p in self.loops]
        A = np.concatenate(chains)
        B = np.concatenate([np.roll(c, -1, axis=0) for c in chains])
        loop = np.repeat(np.arange(len(chains)), [len(c) for c in chains])
        pos = np.concatenate([np.arange(len(c)) for c in chains])
        n = np.array([len(c) for c in chains])[loop]
        scale = float(np.ptp(A, axis=0).max())
        for i in range(0, len(A), 256):
            k = np.arange(i, min(i + 256, len(A)))
            d = _segment_distance(A[k][:, None], B[k][:, None], A[None], B[None])
            near = (loop[k][:, None] == loop[None]) & np.isin(
                (pos[None] - pos[k][:, None]) % n[k][:, None], [0, 1, -1]) | (
                (loop[k][:, None] == loop[None]) & ((pos[k][:, None] - pos[None]) % n[k][:, None] == 1))
            bad = np.argwhere((d <= 1e-9 * scale) & ~near)
            if len(bad):
                p = A[k[bad[0][0]]]
                raise DrawingError(f"the drawing crosses or touches itself near ({p[0]:.4g}, {p[1]:.4g})")
        for j, p in enumerate(self.loops[1:], 1):
            if not inside_polygon(chains[0], chains[j][:1])[0]:
                raise DrawingError(f"a {p.kind} at ({chains[j][0][0]:.4g}, {chains[j][0][1]:.4g}) is outside the part")
        for name, x in self.points.items():
            at = self.label(np.array([x]))[0]
            corner = (np.abs(A - np.array(x)).max(axis=1) <= 1e-12 * scale).any()
            if not corner and (at < 0 or self.loops[at].kind == "hole"):
                raise DrawingError(f"the point {name!r} is not in the part")


def inside_polygon(P: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Even–odd test of points against a closed polygon. A point on an edge counts as a little to the right of and
    above where it is."""
    A = P
    e = np.roll(P, -1, axis=0) - A
    B = np.roll(P, -1, axis=0)
    out = np.zeros(len(X), bool)
    for i in range(0, len(X), 20000):
        x, y = X[i:i + 20000, None, 0], X[i:i + 20000, None, 1]
        cross = e[:, 0] * (y - A[:, 1]) - e[:, 1] * (x - A[:, 0])
        up, down = (A[:, 1] <= y) & (y < B[:, 1]) & (cross > 0.0), (B[:, 1] <= y) & (y < A[:, 1]) & (cross < 0.0)
        out[i:i + 20000] = (up | down).sum(axis=1) % 2 == 1
    return out


def _segment_distance(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Distance of the segments a–b and c–d (broadcast)."""
    def to(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> np.ndarray:
        """p to the segment q–r"""
        e = r - q
        t = np.clip(((p - q) * e).sum(-1) / np.maximum((e * e).sum(-1), 1e-300), 0.0, 1.0)
        return np.linalg.norm(p - q - t[..., None] * e, axis=-1)

    def side(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> np.ndarray:
        return (q[..., 0] - p[..., 0]) * (r[..., 1] - p[..., 1]) - (q[..., 1] - p[..., 1]) * (r[..., 0] - p[..., 0])
    cross = (side(a, b, c) * side(a, b, d) < 0.0) & (side(c, d, a) * side(c, d, b) < 0.0)
    out = np.minimum(np.minimum(to(a, c, d), to(b, c, d)), np.minimum(to(c, a, b), to(d, a, b)))
    return np.where(cross, 0.0, out)
