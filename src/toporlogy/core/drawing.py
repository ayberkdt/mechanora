"""Plane parts drawn with lines, arcs and smooth curves.

An :class:`Outline` is an outer boundary, holes, inner boundaries between materials, and named points. A boundary is a
closed chain of :class:`Side` (line, arc or :class:`Curve`) with names; :func:`polygon` (with rounded corners),
:func:`circle`, :func:`slot`, :func:`ellipse`, :func:`spline` and :func:`path` make them.

The drawing knows its area and its signed distance exactly (arcs are arcs, not polygons). A curve is a chain of arcs
with common tangents (:mod:`toporlogy.core.curves`) within 1e-6 of its size of the ellipse or spline that was asked
for; it is one side, with one name, and the mesh does not see where its arcs meet.
:mod:`toporlogy.fem.mesh.planar` meshes it, :class:`~toporlogy.solids.Extruded` and
:class:`~toporlogy.solids.Revolved` make solids of it.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import copy
from dataclasses import dataclass, replace
from functools import cached_property
from typing import Any

import numpy as np

from toporlogy.core.curves import ArcChain, biarcs, ellipse_curve, spline_curve

__all__ = ["Curve", "DrawingError", "Outline", "Side", "circle", "ellipse", "enclosed_area", "inside_polygon", "path",
           "polygon", "polyline", "side_distance", "slot", "spline"]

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
    def pieces(self) -> tuple[Side, ...]:
        """The lines and arcs of the side."""
        return (self,)

    @property
    def curved(self) -> bool:
        return self.centre is not None

    @property
    def radius(self) -> float:
        """The smallest one along the side."""
        c = self.centre
        return np.inf if c is None else float(np.hypot(self.a[0] - c[0], self.a[1] - c[1]))

    @property
    def sweep(self) -> float:
        """How far the direction turns along the side, radians; turns to the left and to the right add up."""
        return abs(self.turn)

    @property
    def length(self) -> float:
        if self.centre is None:
            return float(np.hypot(self.b[0] - self.a[0], self.b[1] - self.a[1]))
        return self.radius * abs(self.turn)

    @cached_property
    def _numbers(self) -> tuple[np.ndarray, ...]:
        """Start, end, centre (NaN: a line) and turn of the pieces, arcs in parts of at most a quarter turn: these lie
        on one side of their chords."""
        k = 1 if self.centre is None else max(1, int(np.ceil(abs(self.turn) / (np.pi / 2) - 1e-9)))
        X = self.at(np.linspace(0.0, 1.0, k + 1))
        c = np.full((k, 2), np.nan) if self.centre is None else np.tile(np.array(self.centre, float), (k, 1))
        return X[:-1], X[1:], c, np.full(k, self.turn / k)

    @cached_property
    def _reach(self) -> tuple[np.ndarray, np.ndarray]:
        """Middle points of the pieces of ``_numbers`` and the distance of their ends from there."""
        a, b, c, turn = self._numbers
        r, w = a - c, turn / 2.0
        co, si = np.cos(w), np.sin(w)
        turned = np.stack([co * r[:, 0] - si * r[:, 1], si * r[:, 0] + co * r[:, 1]], axis=1)
        middle = np.where(np.isnan(c), (a + b) / 2.0, c + turned)
        return middle, np.maximum(np.linalg.norm(a - middle, axis=1), np.linalg.norm(b - middle, axis=1))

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

    def cut(self, x: Point) -> tuple[Side, Side]:
        """The two parts before and after the point ``x`` of the side."""
        p = _pair(x)
        a, q = np.asarray(self.a), np.asarray(p)
        if self.centre is None:
            return replace(self, b=p), replace(self, a=p)
        c, way = np.asarray(self.centre), 1.0 if self.turn > 0.0 else -1.0
        w = way * (np.arctan2(*(q - c)[::-1]) - np.arctan2(*(a - c)[::-1])) % (2 * np.pi)
        return replace(self, b=p, turn=float(way * w)), replace(self, a=p, turn=float(self.turn - way * w))


@dataclass(frozen=True)
class Curve(Side):
    """A smooth curve: the tangent ``arcs`` (arcs and lines) from ``a`` to ``b``, one side of the drawing."""

    arcs: tuple[Side, ...] = ()

    @property
    def pieces(self) -> tuple[Side, ...]:
        return self.arcs

    @property
    def curved(self) -> bool:
        return True

    @property
    def radius(self) -> float:
        return min(s.radius for s in self.arcs)

    @property
    def sweep(self) -> float:
        return sum(abs(s.turn) for s in self.arcs)

    @cached_property
    def _ends(self) -> np.ndarray:
        """Length from the start to the ends of the arcs."""
        return np.concatenate([[0.0], np.cumsum([s.length for s in self.arcs])])

    @property
    def length(self) -> float:
        return float(self._ends[-1])

    @cached_property
    def _numbers(self) -> tuple[np.ndarray, ...]:
        return (np.array([s.a for s in self.arcs]), np.array([s.b for s in self.arcs]),
                np.array([(np.nan, np.nan) if s.centre is None else s.centre for s in self.arcs]),
                np.array([s.turn for s in self.arcs]))

    def at(self, t: Any) -> np.ndarray:
        t = np.atleast_1d(np.asarray(t, float))
        x = t * self.length
        k = np.clip(np.searchsorted(self._ends, x, side="right") - 1, 0, len(self.arcs) - 1)
        part = (x - self._ends[k]) / np.diff(self._ends)[k]
        a, b, c, turn = (v[k] for v in self._numbers)
        r, w = a - c, turn * part
        X = np.where(np.isnan(c), a + part[:, None] * (b - a),
                     c + np.stack([np.cos(w) * r[:, 0] - np.sin(w) * r[:, 1],
                                   np.sin(w) * r[:, 0] + np.cos(w) * r[:, 1]], axis=1))
        X[t == 0.0], X[t == 1.0] = self.a, self.b
        return np.asarray(X)

    def reversed(self) -> Curve:
        return replace(self, a=self.b, b=self.a, arcs=tuple(s.reversed() for s in reversed(self.arcs)))

    def cut(self, x: Point) -> tuple[Side, Side]:
        p = _pair(x)
        far = [float(side_distance(s, np.array([p]))[0]) for s in self.arcs]
        k = int(np.argmin(far))
        small = 1e-9 * self.length
        ends = [float(np.hypot(p[0] - v[0], p[1] - v[1])) for v in (self.arcs[k].a, self.arcs[k].b)]
        if min(ends) <= small:                                                       # where two arcs meet
            k += int(ends[1] <= small)
            first, last = self.arcs[:k], self.arcs[k:]
        else:
            u, v = self.arcs[k].cut(p)
            first, last = (*self.arcs[:k], u), (v, *self.arcs[k + 1:])
        return replace(self, b=p, arcs=(*first[:-1], replace(first[-1], b=p))), \
            replace(self, a=p, arcs=(replace(last[0], a=p), *last[1:]))


def _curve(chain: ArcChain, name: str, a: Point | None = None, b: Point | None = None) -> Side:
    """One side of a chain of arcs, from exactly ``a`` to exactly ``b``."""
    P, T, k = chain
    X = [_pair(p) for p in P]
    X[0], X[-1] = X[0] if a is None else _pair(a), X[-1] if b is None else _pair(b)
    arcs = []
    for i in range(len(k)):
        w = np.subtract(X[i + 1], X[i])
        if k[i] == 0.0:
            arcs.append(Side(X[i], X[i + 1], name))
            continue
        turn = 2.0 * float(np.arctan2(T[i, 0] * w[1] - T[i, 1] * w[0], T[i] @ w))
        # the centre from the end points and the turn: the same distance from both to round-off
        half = 0.5 / np.tan(turn / 2.0)
        centre = _pair((X[i][0] + w[0] / 2 - half * w[1], X[i][1] + w[1] / 2 + half * w[0]))
        arcs.append(Side(X[i], X[i + 1], name, centre, turn))
    if len(arcs) == 1:
        return arcs[0]
    return Curve(X[0], X[-1], name, None, 0.0, tuple(arcs))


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
            corners: str | Sequence[str] | None = None, closed: bool = True) -> list[Side]:
    """Closed polygon; ``names[i]`` is the side from point i to point i + 1, ``radii[i]`` rounds the corner i and
    ``corners[i]`` names that arc (default: no name). Not ``closed``: the line from the first point to the last one."""
    P = np.array([_pair(p) for p in points])
    n = len(P)
    if n < (3 if closed else 2):
        raise DrawingError("a polygon needs three points" if closed else "a line needs two points")
    if not closed and names is not None and not isinstance(names, str) and len(names) == n - 1:
        names = [*names, ""]
    side_names, arc_names = _names(names, n, "polygon"), _names(corners, n, "corners")
    r = np.array(np.broadcast_to(np.asarray(radii, float), (n,)))
    if not closed:
        r[[0, -1]] = 0.0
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
    for i in range(n if closed else n - 1):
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


def ellipse(centre: Point, a: float, b: float, angle: float = 0.0, name: str = "", tol: float = 1e-6) -> list[Side]:
    """A full ellipse with the semi-axes ``a`` and ``b``, the first one ``angle`` degrees from x; four sides of one
    name. ``tol``: distance of the arcs to the ellipse in parts of the larger semi-axis."""
    c, size = _pair(centre), max(float(a), float(b))
    if not (np.isfinite([a, b]).all() and min(a, b) > 0.0):
        raise DrawingError(f"semi-axes {a!r} and {b!r}")
    curve = ellipse_curve(c, float(a), float(b), np.radians(angle))
    P = [_pair(p) for p in curve[0](np.arange(4) * np.pi / 2)]
    return [_curve(biarcs(curve, np.arange(i, i + 2) * np.pi / 2, tol * size), name, P[i], P[(i + 1) % 4])
            for i in range(4)]


def spline(points: Sequence[Point], name: str = "", start: Point | None = None, end: Point | None = None,
           closed: bool = False, tol: float = 1e-6) -> list[Side]:
    """A smooth curve through ``points`` (cubic spline over the sums of the chords), as one side; ``closed``: back to
    the first point without a corner, as several sides of one name. ``start`` and ``end``: directions there."""
    P = [_pair(p) for p in points]
    if closed and (len(P) < 3 or start is not None or end is not None):
        raise DrawingError("a closed spline needs three points and no directions")
    if closed:
        P = P + P[:1] if P[0] != P[-1] else P
    try:
        curve, u = spline_curve(np.array(P), start, end, closed)
        size = tol * float(np.ptp(P, axis=0).max())
        if not closed:
            return [_curve(biarcs(curve, u, size), name, P[0], P[-1])]
        cut = np.unique(np.linspace(0, len(P) - 1, 5).astype(int))
        return [_curve(biarcs(curve, u[i:j + 1], size), name, P[i], P[j])
                for i, j in zip(cut[:-1], cut[1:], strict=True)]
    except ValueError as e:
        raise DrawingError(str(e)) from e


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


def path(start: Point, *moves: Mapping[str, Any], closed: bool = True) -> list[Side]:
    """A closed boundary from ``start``: every move is ``{"to": point, "name": str}`` and for an arc one of ``"centre"``
    (with ``"clockwise": True`` for that way round), ``"through"`` (a point between) or ``"radius"`` (the shorter arc;
    positive: centre on the left). A piece of an ellipse has ``"centre"`` and ``"axes"``, the semi-axes along x and y
    (``"angle"``: degrees from there). A smooth curve has ``"spline"``, the points between, and if wanted the directions
    ``"leave"`` and ``"arrive"`` at its ends. The last move must come back to ``start``; ``{"to": "start"}`` does. Not
    ``closed``: it may end anywhere."""
    out: list[Side] = []
    first = at = _pair(start)
    for k, m in enumerate(moves):
        kinds = {"centre", "through", "radius", "spline"} & set(m)
        extra = set(m) - {"to", "name"} - kinds - (
            {"clockwise", "axes"} if "centre" in kinds else {"leave", "arrive"} if "spline" in kinds else set()) - (
            {"angle"} if "axes" in m else set())
        if extra or "to" not in m or len(kinds) > 1:
            raise DrawingError(f"move {k}: 'to', 'name' and one of 'centre' (with 'clockwise', 'axes', 'angle'), "
                               f"'through', 'radius', 'spline' (with 'leave', 'arrive'); got {sorted(m)}")
        to = first if isinstance(m["to"], str) and m["to"] == "start" else _pair(m["to"])
        a, b, name = np.array(at), np.array(to), str(m.get("name", ""))
        if "spline" in m or "axes" in m:
            try:
                out.append(spline([at, *m["spline"], to], name, m.get("leave"), m.get("arrive"))[0] if "spline" in m
                           else _part_of_ellipse(m, at, to, name))
            except DrawingError as e:
                raise DrawingError(f"move {k}: {e}") from e
            at = to
            continue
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
    if closed and at != first:
        raise DrawingError(f"the boundary is not closed: it ends at {at} and began at {first}")
    return out


def _part_of_ellipse(m: Mapping[str, Any], at: tuple[float, float], to: tuple[float, float], name: str) -> Side:
    c, axes, w = np.array(_pair(m["centre"])), np.asarray(m["axes"], float), np.radians(float(m.get("angle", 0.0)))
    if axes.shape != (2,) or not (np.isfinite(axes).all() and (axes > 0.0).all()):
        raise DrawingError(f"axes: two positive semi-axes, got {m['axes']!r}")
    R = np.array([[np.cos(w), -np.sin(w)], [np.sin(w), np.cos(w)]])
    q = (np.array([at, to]) - c) @ R / axes
    away = np.abs(np.linalg.norm(q, axis=1) - 1.0)
    if away.max() > 1e-9:
        raise DrawingError(f"the point {[at, to][int(np.argmax(away))]} is not on the ellipse")
    u, v = np.arctan2(q[:, 1], q[:, 0])
    v = u + ((v - u) % (2 * np.pi) or 2 * np.pi) if not m.get("clockwise") else u - ((u - v) % (2 * np.pi) or 2 * np.pi)
    f, df = ellipse_curve(c, axes[0], axes[1], w)
    way = 1.0 if v > u else -1.0
    turns = way * np.linspace(u, v, 1 + int(np.ceil(abs(v - u) / (np.pi / 2) - 1e-9)))
    chain = biarcs((lambda x: f(way * x), lambda x: way * df(way * x)), turns, 1e-6 * float(axes.max()))
    return _curve(chain, name, at, to)


def polyline(sides: Sequence[Side], per_turn: int = 72) -> np.ndarray:
    """Corner points of a polyline along the sides (arcs in short pieces)."""
    out = []
    for s in sides:
        for p in s.pieces:
            n = 1 if p.centre is None else int(np.ceil(abs(p.turn) / (2 * np.pi) * per_turn))
            out.append(p.at(np.linspace(0.0, 1.0, 1 + (n if isinstance(s, Curve) or p.centre is None else max(2, n))
                                        )[:-1]))
    return np.concatenate(out)


def enclosed_area(sides: Sequence[Side]) -> float:
    """Area to the left of the chain, exact for arcs."""
    out = 0.0
    for s in (p for x in sides for p in x.pieces):
        out += 0.5 * (s.a[0] * s.b[1] - s.a[1] * s.b[0])
        if s.centre is not None:
            out += 0.5 * s.radius ** 2 * (s.turn - np.sin(s.turn))                # the piece between arc and chord
    return out


def side_distance(side: Side, P: np.ndarray) -> np.ndarray:
    """Distance of the points ``P`` (n, 2) to a side."""
    P = np.asarray(P, float)
    a, b, c, turn = side._numbers
    if len(a) == 1:
        return _piece_distance(P, a, b, c, turn)
    out = np.full(len(P), np.inf)
    middle, reach = side._reach
    for i in range(0, len(P), 4096):
        x = P[i:i + 4096]
        d = np.sqrt((x[:, :1] - middle[:, 0]) ** 2 + (x[:, 1:] - middle[:, 1]) ** 2)  # at most this, at least d − reach
        n, k = np.nonzero(d - reach <= d.min(axis=1)[:, None] * (1.0 + 1e-12))
        first = np.flatnonzero(np.diff(n, prepend=-1))
        out[i:i + 4096] = np.minimum.reduceat(_piece_distance(x[n], a[k], b[k], c[k], turn[k]), first)
    return out


def _piece_distance(P: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray, turn: np.ndarray) -> np.ndarray:
    """Distance of P[i] to the line or the arc (at most a quarter turn) i, or of all points to one."""
    e = b - a
    t = np.clip(((P - a) * e).sum(axis=1) / (e * e).sum(axis=1), 0.0, 1.0)
    d = np.linalg.norm(P - a - t[:, None] * e, axis=1)
    if np.isnan(c[:, 0]).all():
        return np.asarray(d)
    r, s, y, way = a - c, b - c, P - c, np.where(turn > 0.0, 1.0, -1.0)
    on = ((r[:, 0] * y[:, 1] - r[:, 1] * y[:, 0]) * way >= 0.0) & (
        (y[:, 0] * s[:, 1] - y[:, 1] * s[:, 0]) * way >= 0.0) & ((y * (r + s)).sum(axis=1) > 0.0)
    ends = np.minimum(np.linalg.norm(P - a, axis=1), np.linalg.norm(P - b, axis=1))
    arc = np.where(on, np.abs(np.linalg.norm(y, axis=1) - np.linalg.norm(r, axis=1)), ends)
    return np.where(np.isnan(c[:, 0]), d, arc)


@dataclass
class _Loop:
    sides: list[Side]
    kind: str                                               # "part", "hole", "region"
    name: str


class Outline:
    """A plane part: ``Outline(polygon(...))``, then :meth:`hole`, :meth:`inside` (another material), :meth:`line`,
    :meth:`point`.

    ``region`` names the material of the part. Boundaries do not cross or touch each other."""

    def __init__(self, sides: Sequence[Side], region: str = "part") -> None:
        self.loops: list[_Loop] = []
        self.lines: list[_Loop] = []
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
            raise DrawingError("a boundary that encloses nothing; do its sides cross?")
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

    def line(self, sides: Sequence[Side], name: str) -> Outline:
        """A line in the material that the edges of the cells follow, such as a crack: from anywhere to anywhere, also
        from or to a boundary, which it may not cross. It cuts nothing by itself."""
        sides = [replace(s, name=str(name)) for s in sides]
        if not sides or any(a.b != b.a for a, b in zip(sides[:-1], sides[1:], strict=True)):
            raise DrawingError(f"the pieces of the line {name!r} do not meet")
        self.lines.append(_Loop(sides, "line", str(name)))
        return self

    def point(self, at: Point, name: str) -> Outline:
        """A named point, inside or on a side, that becomes a node (for a point load or a reading)."""
        self.points[str(name)] = _pair(at)
        return self

    def cut_at_points(self) -> Outline:
        """The same drawing, its sides cut where a named point or the end of a line lies on them. Both parts keep the
        name."""
        out = copy(self)
        out.loops, out.lines = ([replace(p, sides=list(p.sides)) for p in v] for v in (self.loops, self.lines))
        for x in [*self.points.values(), *(q for p in self.lines for q in (p.sides[0].a, p.sides[-1].b))]:
            for loop in [*out.loops, *out.lines]:
                size = float(np.ptp([s.a for s in loop.sides], axis=0).max())
                for k, s in enumerate(loop.sides):
                    if side_distance(s, np.array([x]))[0] <= 1e-9 * size:
                        if min(np.hypot(x[0] - v[0], x[1] - v[1]) for v in (s.a, s.b)) > 1e-9 * size:
                            loop.sides[k:k + 1] = s.cut(x)
                        break
        return out

    @property
    def sides(self) -> list[Side]:
        return [s for loop in [*self.loops, *self.lines] for s in loop.sides]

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
    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        X = polyline(self.loops[0].sides, 720)
        far = [X]
        for s in (p for x in self.loops[0].sides for p in x.pieces):               # where an arc is farthest out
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
            a, b, c, turn = (np.concatenate(v) for v in zip(*(s._numbers for s in loop.sides), strict=True))
            middle, reach = (np.concatenate(v) for v in zip(*(s._reach for s in loop.sides), strict=True))
            here = inside_polygon(a, P)
            arc = np.flatnonzero(~np.isnan(c[:, 0]))
            for i in range(0, len(P) if len(arc) else 0, 4096):
                x = P[i:i + 4096]
                n, k = np.nonzero((x[:, :1] - middle[arc, 0]) ** 2 + (x[:, 1:] - middle[arc, 1]) ** 2
                                  <= reach[arc] ** 2 * (1.0 + 1e-12))
                k, y = arc[k], x[n]                                                  # only these can be between the two
                e = b[k] - a[k]
                cross = e[:, 0] * (y[:, 1] - a[k, 1]) - e[:, 1] * (y[:, 0] - a[k, 0])
                left = (cross > 0.0) | ((cross == 0.0) & ((e[:, 1] < 0.0) | ((e[:, 1] == 0.0) & (e[:, 0] > 0.0))))
                beyond = np.where(turn[k] > 0.0, ~left, left)                             # left: as in inside_polygon
                between = beyond & (((y - c[k]) ** 2).sum(axis=1) < ((a[k] - c[k]) ** 2).sum(axis=1))
                here[i:i + 4096] ^= np.bincount(n, between, len(x)).astype(np.int64) % 2 == 1
            out = here if loop.kind == "part" else out & ~here
        return out

    def signed_distance(self, P: np.ndarray) -> np.ndarray:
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
                one, other = k[bad[0][0]], bad[0][1]
                m = _meeting(A[one], B[one], A[other], B[other])
                raise DrawingError(f"the drawing crosses or touches itself near ({m[0]:.4g}, {m[1]:.4g})")
        for j, p in enumerate(self.loops[1:], 1):
            which = f"a {p.kind} at ({chains[j][0][0]:.4g}, {chains[j][0][1]:.4g})"
            if not inside_polygon(chains[0], chains[j][:1])[0]:
                raise DrawingError(f"{which} is outside the part")
            for i, q in enumerate(self.loops[1:], 1):
                if q.kind == "hole" and i != j and inside_polygon(chains[i], chains[j][:1])[0]:
                    raise DrawingError(f"{which} lies in another hole")
        for k, line in enumerate(self.lines):
            P = np.vstack([s.at(np.linspace(0.0, 1.0, 1 + (24 if s.curved else 1)))[:-1] for s in line.sides]
                          + [np.array([line.sides[-1].b])])
            others = [np.vstack([np.vstack([s.at(np.linspace(0.0, 1.0, 1 + (24 if s.curved else 1)))[:-1]
                                            for s in p.sides]), np.array([p.sides[-1].b])]) for p in self.lines[:k]]
            c = np.concatenate([A, *(p[:-1] for p in others)])
            d = np.concatenate([B, *(p[1:] for p in others)])
            for a, b in zip(P[:-1], P[1:], strict=True):
                hit = _segment_distance(a, b, c, d) <= 1e-9 * scale
                for other in np.flatnonzero(hit).tolist():
                    m = _meeting(a, b, c[other], d[other])
                    if min(np.linalg.norm(m - P[0]), np.linalg.norm(m - P[-1])) > 1e-8 * scale:
                        raise DrawingError(f"the line {line.name!r} crosses another one near ({m[0]:.4g}, {m[1]:.4g})")
            middle = self.label((P[:-1] + P[1:]) / 2.0)
            if any(j < 0 or self.loops[j].kind == "hole" for j in middle.tolist()):
                raise DrawingError(f"the line {line.name!r} is not in the part")
        for name, x in self.points.items():
            at = self.label(np.array([x]))[0]
            on_side = min(side_distance(s, np.array([x]))[0] for s in self.sides) <= 1e-9 * scale
            if not on_side and (at < 0 or self.loops[at].kind == "hole"):
                raise DrawingError(f"the point {name!r} is not in the part")


def inside_polygon(P: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Even–odd test of points against a closed polygon. A point on an edge counts as a little to the right of and
    above where it is."""
    e, out = np.roll(P, -1, axis=0) - P, np.zeros(len(X), bool)
    step = max(1, 4_000_000 // len(P))
    for i in range(0, len(X), step):
        x, y = X[i:i + step, 0], X[i:i + step, 1]
        low = P[:, 1] <= y[:, None]                                        # corners not above the point
        n, k = np.nonzero(low != np.roll(low, -1, axis=1))                 # edges that cross its horizontal line
        cross = e[k, 0] * (y[n] - P[k, 1]) - e[k, 1] * (x[n] - P[k, 0])
        hit = np.where(low[n, k], cross > 0.0, cross < 0.0)                # upwards on its right, downwards on its left
        out[i:i + step] = np.bincount(n, hit, len(x)) % 2 == 1
    return out


def _meeting(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Where the segments a–b and c–d cross or touch."""
    u, v, w = b - a, d - c, c - a
    det = u[0] * v[1] - u[1] * v[0]
    if abs(det) > 1e-12 * np.linalg.norm(u) * np.linalg.norm(v):
        return np.asarray(a + np.clip((w[0] * v[1] - w[1] * v[0]) / det, 0.0, 1.0) * u)
    ends = np.array([a, b, c, d])                                                      # they lie on one line
    away = [_segment_distance(x, x, *((c, d) if i < 2 else (a, b))) for i, x in enumerate(ends)]
    return np.asarray(ends[int(np.argmin(away))])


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
