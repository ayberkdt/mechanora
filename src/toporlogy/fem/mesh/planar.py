"""Plane parts drawn with lines and arcs, and their meshes: triangles with a smallest angle that is kept,
quadrilaterals.

**Drawing.** An :class:`Outline` is an outer boundary, holes, inner boundaries between materials, and named points. A
boundary is a closed chain of :class:`Side` (line or arc) with names; :func:`polygon` (with rounded corners),
:func:`circle`, :func:`slot` and :func:`path` make them. The names become the facet and node sets of the mesh.

**Element size.** :class:`SizeField`: h(x) = min(h_max, min_j (h_j + g |x − x_j|)). Each source x_j asks for its size
and lets it grow with the slope g; the field has no jumps. Sources come from sides and points with a size of their
own, from arcs (at most ``arc`` degrees per element), from sides shorter than the size, from the thickness of walls
(``layers`` elements across), and in an adaptive analysis from the nodes of the mesh before.

**Meshing** (:func:`mesh_outline`). The sides are divided by the size field. A triangular lattice is laid where the
field is constant, and Delaunay refinement does the rest: a side that has a point in its diametral circle is halved, a
triangle that is too large or too thin gets its circumcentre, unless that would come too near to a side, which is then
halved instead (Ruppert). Many points are put in at once if they do not disturb each other (after Spielman, Teng and
Üngör), and the triangulation is Qhull's. In between, the points are moved to the weighted centres of their patches
(Chen and Holst). Refinement ends the work, so that no angle is below ``min_angle``, except where the drawing itself
has a smaller one: there the sides are cut on common circles about the corner, which keeps the refinement from going
round forever.

Ruppert's proof holds up to 20.7° and corners of at least 60°; above that the end is an experience and not a theorem,
and a drawing that does not come to an end is refused after ``rounds``. T6 and Q9 put the midside nodes on the arcs.
Arcs whose cells would fold over are divided further.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, cKDTree

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.reference import get
from toporlogy.references import cite

__all__ = ["MeshingError", "Outline", "Side", "SizeField", "circle", "mesh_outline", "path", "polygon", "quadratic",
           "quadrilaterals", "slot"]

Point = Sequence[float] | np.ndarray


class MeshingError(ValueError):
    """The drawing cannot be meshed; the message says where."""

    code = "meshing"


# ------------------------------------------------------------------------------------------------ drawing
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
        raise MeshingError(f"a point is not finite: {list(p)}")
    return x, y


def _names(names: str | Sequence[str] | None, n: int, what: str) -> list[str]:
    if names is None:
        return [""] * n
    out = [names] * n if isinstance(names, str) else [str(v) for v in names]
    if len(out) != n:
        raise MeshingError(f"{what}: {n} sides but {len(out)} names")
    return out


def polygon(points: Sequence[Point], names: str | Sequence[str] | None = None, radii: float | Sequence[float] = 0.0,
            corners: str | Sequence[str] | None = None) -> list[Side]:
    """Closed polygon; ``names[i]`` is the side from point i to point i + 1, ``radii[i]`` rounds the corner i and
    ``corners[i]`` names that arc (default: no name)."""
    P = np.array([_pair(p) for p in points])
    n = len(P)
    if n < 3:
        raise MeshingError("a polygon needs three points")
    side_names, arc_names = _names(names, n, "polygon"), _names(corners, n, "corners")
    r = np.broadcast_to(np.asarray(radii, float), (n,))
    enter, leave, arcs = P.copy(), P.copy(), {}
    for i in np.flatnonzero(r).tolist():
        u, v = P[i - 1] - P[i], P[(i + 1) % n] - P[i]
        u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
        half = np.arccos(np.clip(u @ v, -1.0, 1.0)) / 2.0
        if r[i] < 0.0 or half < 1e-9 or half > np.pi / 2 - 1e-9:
            raise MeshingError(f"corner {i} cannot be rounded with radius {r[i]:g}")
        d = r[i] / np.tan(half)
        enter[i], leave[i] = P[i] + d * u, P[i] + d * v
        w = (u + v) / np.linalg.norm(u + v)
        turn = np.pi - 2.0 * half
        arcs[i] = (P[i] + r[i] / np.sin(half) * w, turn if u[0] * v[1] - u[1] * v[0] < 0.0 else -turn)
    out: list[Side] = []
    for i in range(n):
        j = (i + 1) % n
        if (enter[j] - leave[i]) @ (P[j] - P[i]) < -1e-12 * np.sum((P[j] - P[i]) ** 2):
            raise MeshingError(f"the radii at the corners {i} and {j} do not fit on the side between them")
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
        raise MeshingError(f"radius {radius!r}")
    P = [(c[0] + r, c[1]), (c[0], c[1] + r), (c[0] - r, c[1]), (c[0], c[1] - r)]
    return [Side(P[i], P[(i + 1) % 4], name, c, np.pi / 2) for i in range(4)]


def slot(a: Point, b: Point, radius: float, name: str = "") -> list[Side]:
    """A slot with round ends about ``a`` and ``b``."""
    p, q = np.array(_pair(a)), np.array(_pair(b))
    u = q - p
    if not (radius > 0.0 and np.linalg.norm(u) > 0.0):
        raise MeshingError("a slot needs two different points and a positive radius")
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
            raise MeshingError(f"move {k}: 'to', 'name' and one of 'centre', 'through', 'radius'; got {sorted(m)}")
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
                raise MeshingError(f"move {k}: the three points of the arc lie on a line")
            c = np.linalg.solve(A, [q @ q - a @ a, b @ b - a @ a])
            ccw = (q - a)[0] * (b - a)[1] - (q - a)[1] * (b - a)[0] > 0.0
        elif "radius" in m:
            r, d = float(m["radius"]), b - a
            h2 = r * r - d @ d / 4.0
            if h2 < -1e-12 * r * r or not d.any():
                raise MeshingError(f"move {k}: no arc of radius {abs(r):g} joins points {np.linalg.norm(d):g} apart")
            ccw = r > 0.0
            c = (a + b) / 2.0 + np.sign(r) * np.sqrt(max(h2, 0.0)) * np.array([-d[1], d[0]]) / np.linalg.norm(d)
        if c is None:
            out.append(Side(at, to, name))
        else:
            ra, rb = np.linalg.norm(a - c), np.linalg.norm(b - c)
            if abs(ra - rb) > 1e-9 * max(ra, rb):
                raise MeshingError(f"move {k}: the ends of the arc are {ra:g} and {rb:g} away from its centre")
            turn = float(np.arctan2(b[1] - c[1], b[0] - c[0]) - np.arctan2(a[1] - c[1], a[0] - c[0]))
            turn = turn % (2 * np.pi) or 2 * np.pi if ccw else -((-turn) % (2 * np.pi) or 2 * np.pi)
            if to == at:
                raise MeshingError(f"move {k}: a full circle in one move; use circle()")
            out.append(Side(at, to, name, _pair(c), turn))
        at = to
    if at != first:
        raise MeshingError(f"the boundary is not closed: it ends at {at} and began at {first}")
    return out


def _chain(sides: Sequence[Side], per_turn: int = 72) -> np.ndarray:
    """Corner points of a polyline along the sides (arcs in short pieces)."""
    return np.concatenate([s.at(np.linspace(0.0, 1.0, 1 + (1 if s.centre is None else max(
        2, int(np.ceil(abs(s.turn) / (2 * np.pi) * per_turn)))))[:-1]) for s in sides])


def _signed_area(sides: Sequence[Side]) -> float:
    """Area to the left of the chain, exact for arcs."""
    out = 0.0
    for s in sides:
        out += 0.5 * (s.a[0] * s.b[1] - s.a[1] * s.b[0])
        if s.centre is not None:
            out += 0.5 * s.radius ** 2 * (s.turn - np.sin(s.turn))                # the piece between arc and chord
    return out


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
                raise MeshingError(f"the sides are no closed chain: one ends at {s.b}, the next begins at {n.a}")
            if s.length <= 0.0:
                raise MeshingError(f"a side of length zero at {s.a}")
        area = _signed_area(sides)
        if len(sides) < 2 or abs(area) <= 1e-14 * sum(s.length for s in sides) ** 2:
            raise MeshingError("a boundary that encloses nothing")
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
        return sum(_signed_area(p.sides) * {"part": 1.0, "hole": -1.0, "region": 0.0}[p.kind] for p in self.loops)

    def label(self, X: np.ndarray) -> np.ndarray:
        """Number of the innermost boundary around each point of ``X`` (n, 2); −1 outside."""
        out, best = np.full(len(X), -1), np.full(len(X), np.inf)
        for k, loop in enumerate(self.loops):
            size = _signed_area(loop.sides)
            on = _inside(_chain(loop.sides), X) & (size < best)
            out[on], best[on] = k, size
        return out

    def check(self) -> None:
        """Raise when boundaries cross or touch, or when a hole or a region does not lie in the part."""
        chains = [_chain(p.sides) for p in self.loops]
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
                raise MeshingError(f"the drawing crosses or touches itself near ({p[0]:.4g}, {p[1]:.4g})")
        for j, p in enumerate(self.loops[1:], 1):
            if not _inside(chains[0], chains[j][:1])[0]:
                raise MeshingError(f"a {p.kind} at ({chains[j][0][0]:.4g}, {chains[j][0][1]:.4g}) is outside the part")
        for name, x in self.points.items():
            at = self.label(np.array([x]))[0]
            corner = (np.abs(A - np.array(x)).max(axis=1) <= 1e-12 * scale).any()
            if not corner and (at < 0 or self.loops[at].kind == "hole"):
                raise MeshingError(f"the point {name!r} is not in the part")


def _inside(P: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Even–odd test of points against a closed polygon."""
    A, B = P, np.roll(P, -1, axis=0)
    out = np.zeros(len(X), bool)
    for i in range(0, len(X), 20000):
        x = X[i:i + 20000]
        up = (A[None, :, 1] > x[:, None, 1]) != (B[None, :, 1] > x[:, None, 1])
        with np.errstate(divide="ignore", invalid="ignore"):
            cut = (B[:, 0] - A[:, 0]) * (x[:, None, 1] - A[:, 1]) / (B[:, 1] - A[:, 1]) + A[:, 0]
        out[i:i + 20000] = (up & (x[:, None, 0] < cut)).sum(axis=1) % 2 == 1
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


# ------------------------------------------------------------------------------------------------ element size
class SizeField:
    """h(x) = min(h_max, min_j (h_j + growth · |x − x_j|)) for the sources ``points`` (m, dim) with ``sizes`` (m,).

    ``hmax`` is a number or a function of (n, dim) points. The minimum is taken over the nearest source in each class of
    similar sizes (factor 1.15), so that a value can be too large by at most 15 %."""

    def __init__(self, hmax: float | Callable[[np.ndarray], np.ndarray], growth: float = 0.3,
                 points: Any = None, sizes: Any = None) -> None:
        if not callable(hmax) and not (np.isfinite(hmax) and hmax > 0.0):
            raise ValueError(f"the element size must be positive, got {hmax!r}")
        if not growth > 0.0:
            raise ValueError(f"growth must be positive, got {growth!r}")
        self.hmax, self.growth = hmax, float(growth)
        self.groups: list[tuple[cKDTree, np.ndarray, float]] = []
        if points is not None and len(points):
            P, h = np.asarray(points, float), np.broadcast_to(np.asarray(sizes, float), (len(points),))
            if not (np.isfinite(h).all() and (h > 0.0).all()):
                raise ValueError("the sizes of the sources must be positive")
            k = np.floor(np.log(h / h.min()) / np.log(1.15) + 1e-9).astype(int)
            for v in np.unique(k):
                on = k == v
                self.groups.append((cKDTree(P[on]), h[on], float(h[on].min())))

    def __call__(self, X: np.ndarray) -> np.ndarray:
        X = np.atleast_2d(np.asarray(X, float))
        h = np.asarray(self.hmax(X), float).copy() if callable(self.hmax) else np.full(len(X), float(self.hmax))
        for tree, size, low in self.groups:
            on = np.flatnonzero(h > low)
            if not len(on):
                continue
            reach = (h[on].max() - low) / self.growth
            d, j = tree.query(X[on], distance_upper_bound=reach * (1 + 1e-12))
            hit = np.isfinite(d)
            h[on[hit]] = np.minimum(h[on[hit]], size[j[hit]] + self.growth * d[hit])
        return h


def _outline_field(o: Outline, size: Any, growth: float, near: Mapping[str, float], arc: float, layers: float
                   ) -> SizeField:
    known = {s.name for s in o.sides} | set(o.points)
    for name in near:
        if name not in known:
            raise MeshingError(f"near: no side or point {name!r}; the drawing has "
                               + (", ".join(sorted(k for k in known if k)) or "no names"))
    top = SizeField(size, growth)
    P, h = [], []
    for s in o.sides:
        own = top(s.at(np.linspace(0.0, 1.0, 9))).min()
        want = min(own, s.length, near.get(s.name, np.inf))
        if s.centre is not None:
            want = min(want, s.radius * min(arc, abs(s.turn)))
        if want < own * (1 - 1e-12):
            X = s.at(np.linspace(0.0, 1.0, 1 + max(1, int(np.ceil(2.0 * s.length / want)))))
            P.append(X)
            h.append(np.full(len(X), want))
    for name, x in o.points.items():
        if name in near:
            P.append(np.array([x]))
            h.append(np.array([near[name]]))
    if layers > 0.0:
        X, t = _walls(o)
        own = SizeField(size, growth, np.concatenate(P) if P else None, np.concatenate(h) if h else None)(X)
        on = t / layers < own
        P.append(X[on])
        h.append(t[on] / layers)
    if not P or not sum(map(len, P)):
        return top
    return SizeField(size, growth, np.concatenate(P), np.concatenate(h))


def _walls(o: Outline) -> tuple[np.ndarray, np.ndarray]:
    """Points along the sides and the thickness of the material there: the distance to the next side straight across.
    The points lie on the polyline that is searched, not on the arcs, so that no arc hits its own chord."""
    chains = [_chain(p.sides) for p in o.loops]
    A = np.concatenate(chains)
    B = np.concatenate([np.roll(c, -1, axis=0) for c in chains])
    e = B - A
    L = np.linalg.norm(e, axis=1)
    kind = np.repeat([p.kind for p in o.loops], [len(c) for c in chains])
    n = np.clip(np.ceil(400 * L / L.sum()), 1, 200).astype(int)
    seg = np.repeat(np.arange(len(A)), n)
    t = np.concatenate([(np.arange(k) + 0.5) / k for k in n])
    x = A[seg] + t[:, None] * e[seg]
    u = np.stack([-e[seg, 1], e[seg, 0]], axis=1) / L[seg][:, None]                  # to the left: into the loop
    u[kind[seg] == "hole"] *= -1.0
    both = kind[seg] == "region"                                                     # material on both sides
    x, u = np.vstack([x, x[both]]), np.vstack([u, -u[both]])
    scale, out = float(np.ptp(A, axis=0).max()), np.full(len(x), np.inf)
    for i in range(0, len(x), 512):
        q, v = x[i:i + 512, None], u[i:i + 512, None]
        det = v[..., 0] * -e[None, :, 1] + v[..., 1] * e[None, :, 0]
        r = A[None] - q
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (r[..., 0] * -e[None, :, 1] + r[..., 1] * e[None, :, 0]) / det
            w = (v[..., 0] * r[..., 1] - v[..., 1] * r[..., 0]) / det
        t = np.where((w >= -1e-9) & (w <= 1 + 1e-9) & (t > 1e-9 * scale), t, np.inf)
        out[i:i + 512] = np.nanmin(t, axis=1)
    on = np.isfinite(out)
    return x[on], out[on]


# ------------------------------------------------------------------------------------------------ meshing
@dataclass
class _State:
    """Points (the first ``fixed`` never move), and the pieces of the sides: end points, side, part of its length."""

    X: np.ndarray
    fixed: np.ndarray
    ends: np.ndarray
    side: np.ndarray
    t: np.ndarray                                           # (m, 2)
    sides: list[Side]
    apex: np.ndarray = field(default_factory=lambda: np.zeros(0, bool))       # corner sharper than 60°


@cite("ruppert_1995", "shewchuk_2002", "spielman_teng_ungor_2007", "chen_holst_2011",
      note="Delaunay refinement in rounds of independent points; patch-centre smoothing")
def mesh_outline(outline: Outline, size: float | Callable[[np.ndarray], np.ndarray], element: str = "T3",
                 near: Mapping[str, float] | None = None, growth: float = 0.3, arc: float | None = None,
                 layers: float = 2.0, min_angle: float = 28.0, smooth: int = 5, rounds: int = 80) -> Mesh:
    """Mesh of ``outline`` (module notes) with cells ``T3``, ``T6``, ``Q4`` or ``Q9``.

    Parameters
    ----------
    size : float or callable
        Largest edge; a function of (n, 2) points for a field of your own (:class:`SizeField` is one).
    near : mapping, optional
        Edge length at named sides or points; it grows from there with the slope ``growth``.
    arc : float, optional
        Largest angle of an arc in one element, degrees (default 15 for straight edges, 30 for curved ones).
    layers : float
        Edges across the thickness of a wall, at least about this many (0: the size alone decides).
    min_angle : float
        Smallest angle of the triangles in degrees, at most 33.
    """
    if element not in ("T3", "T6", "Q4", "Q9"):
        raise ValueError(f"element T3, T6, Q4 or Q9, got {element!r}")
    if not 0.0 <= min_angle <= 33.0:
        raise ValueError(f"min_angle between 0 and 33 degrees, got {min_angle!r}")
    outline.check()
    quads = element in ("Q4", "Q9")
    curved = element != "T3"                                # Q4 takes the middles of the arcs for its corners
    arc_rad = np.radians(arc if arc is not None else 15.0 if element in ("T3", "Q4") else 30.0)
    arc_rad = arc_rad * (2.0 if quads else 1.0)
    k = 1.9 if quads else 1.0                         # a triangle gives three quadrilaterals of half its size
    top: Any = (lambda X: k * np.asarray(size(X))) if callable(size) else k * size
    h = _outline_field(outline, top, growth, {n: k * v for n, v in (near or {}).items()}, arc_rad, layers / k)
    s = _divide(outline, h, arc_rad)
    s.X = np.vstack([s.X, _lattice(outline, s, h, top)])
    s.fixed = np.concatenate([s.fixed, np.zeros(len(s.X) - len(s.fixed), bool)])
    _refine(outline, s, h, min(min_angle, 20.0), rounds)
    for _ in range(int(smooth)):
        tri, _ = _triangulate(outline, s)
        if _patch_centres(s, tri, h) < 0.05:
            break
    for _ in range(6):
        tri, lab = _refine(outline, s, h, min_angle, rounds)
        mesh, ends, on_arc = _to_mesh(outline, s, tri, lab, "T6" if curved else "T3")
        folded = _folded(mesh) if curved else np.zeros(0, np.int64)
        if not len(folded):
            break
        seg = np.flatnonzero(np.isin(s.ends, mesh.cells[folded][:, :3]).all(axis=1)
                             & np.array([s.sides[i].centre is not None for i in s.side]))
        if not len(seg):
            raise MeshingError("cells at an arc fold over; a smaller arc angle or size is needed")
        _halve(s, seg)
    else:
        raise MeshingError("cells at an arc fold over; a smaller arc angle or size is needed")
    return quadrilaterals(mesh, element, ends, on_arc) if quads else mesh


def _divide(o: Outline, h: SizeField, arc: float) -> _State:
    """The sides cut to the size field; corners and named points first."""
    X: list[np.ndarray] = []
    ends: list[np.ndarray] = []
    side: list[np.ndarray] = []
    ts: list[np.ndarray] = []
    count = 0
    for loop in o.loops:
        first = count
        for i, s in enumerate(loop.sides):
            m = int(np.clip(np.ceil(6 * s.length / h(s.at(np.linspace(0, 1, 33))).min()), 32, 200000))
            q = np.linspace(0.0, 1.0, m + 1)
            rate = s.length / h(s.at(q))
            total = np.concatenate([[0.0], np.cumsum((rate[1:] + rate[:-1]) / 2.0 / m)])
            n = max(1, int(np.ceil(total[-1] - 1e-6)))
            if s.centre is not None:
                n = max(n, int(np.ceil(abs(s.turn) / arc - 1e-9)))
            t = np.interp(np.linspace(0.0, total[-1], n + 1), total, q)
            t[0], t[-1] = 0.0, 1.0
            X.append(s.at(t[:-1]))
            a = np.arange(count, count + n)
            b = a + 1
            if i == len(loop.sides) - 1:
                b[-1] = first
            count += n
            ends.append(np.stack([a, b], axis=1))
            side.append(np.full(n, len(side)))
            ts.append(np.stack([t[:-1], t[1:]], axis=1))
    P = np.concatenate(X)
    extra = [x for x in o.points.values() if (np.abs(P - np.array(x)).max(axis=1) > 1e-12 * np.ptp(P)).all()]
    P = np.vstack([P, np.array(extra).reshape(-1, 2)])
    st = _State(P, np.ones(len(P), bool), np.concatenate(ends), np.concatenate(side), np.concatenate(ts), o.sides)
    sharp = []
    at = {tuple(p): i for i, p in enumerate(P.tolist())}
    for loop in o.loops:
        for before, after in zip([loop.sides[-1], *loop.sides[:-1]], loop.sides, strict=True):
            u, v = before.at(1.0 - 1e-6)[0] - np.array(before.b), after.at(1e-6)[0] - np.array(after.a)
            if u @ v > (0.5 + 1e-9) * np.linalg.norm(u) * np.linalg.norm(v):
                sharp.append(at[after.a])
    st.apex = np.zeros(len(P), bool)
    st.apex[sharp] = True
    return st


def _lattice(o: Outline, s: _State, h: SizeField, top: Any) -> np.ndarray:
    """Points of a triangular lattice where the size field is (nearly) constant at its largest value."""
    if callable(top):
        return np.zeros((0, 2))
    lo, hi = s.X.min(axis=0), s.X.max(axis=0)
    d = float(top)
    nx, ny = int((hi[0] - lo[0]) / d) + 2, int((hi[1] - lo[1]) / (d * np.sqrt(0.75))) + 2
    if nx * ny > 40_000_000:
        raise MeshingError(f"the size {d:g} asks for about {nx * ny} points; the part is {np.ptp(s.X):g} long")
    j, i = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    pad = np.array([(hi[0] - lo[0]) - (nx - 2) * d, (hi[1] - lo[1]) - (ny - 2) * d * np.sqrt(0.75)]) / 2.0
    P = lo + pad + np.stack([(i + 0.5 * (j % 2)) * d, j * d * np.sqrt(0.75)], axis=-1).reshape(-1, 2)
    P = P[_labelled(o, P)]
    P = P[h(P) > 0.9 * d]
    if not len(P):
        return P
    away, _ = cKDTree(s.X).query(P)
    return P[away > 0.75 * d]


def _labelled(o: Outline, X: np.ndarray) -> np.ndarray:
    lab = o.label(X)
    solid = np.array([p.kind != "hole" for p in o.loops] + [False])
    return np.asarray(solid[lab])


def _triangulate(o: Outline, s: _State) -> tuple[np.ndarray, np.ndarray]:
    """Triangles in the part (counter-clockwise) and the number of the boundary around them; sides that Qhull does not
    show as edges are halved until all of them are there."""
    for _ in range(60):
        tri = Delaunay(s.X)
        T = tri.simplices.astype(np.int64)
        n = len(s.X)
        edges = np.sort(T[:, [[1, 2], [2, 0], [0, 1]]], axis=2)                       # opposite to vertex 0, 1, 2
        code = edges[..., 0] * n + edges[..., 1]
        wall = np.sort(s.ends, axis=1)
        wall_code = wall[:, 0] * n + wall[:, 1]
        missing = ~np.isin(wall_code, code)
        if missing.any():
            _halve(s, np.flatnonzero(missing))
            continue
        nb = tri.neighbors
        t, f = np.nonzero((nb >= 0) & ~np.isin(code, wall_code))
        _, comp = connected_components(coo_matrix((np.ones(len(t)), (t, nb[t, f])), shape=(len(T), len(T))),
                                       directed=False)
        V = s.X[T]
        a, b = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
        area = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
        order = np.argsort(np.abs(area), kind="stable")
        big = np.zeros(comp.max() + 1, np.int64)
        big[comp[order]] = order                                                     # largest triangle of each patch
        lab = _polygon_label(o, s, V[big].mean(axis=1))[comp]
        solid = np.array([p.kind != "hole" for p in o.loops] + [False])
        long = ((V[:, [1, 2, 0]] - V) ** 2).sum(axis=2).max(axis=1)
        keep = solid[lab] & (np.abs(area) > 1e-12 * long)        # three points of one side: nothing, outside the part
        T, area, lab = T[keep], area[keep], lab[keep]
        T[area < 0.0] = T[area < 0.0][:, [0, 2, 1]]
        return T, lab
    raise MeshingError("the sides cannot be made edges of the triangulation; the drawing is nearly degenerate")


def _polygon_label(o: Outline, s: _State, X: np.ndarray) -> np.ndarray:
    """As :meth:`Outline.label` with the polygons of the present pieces."""
    out, best = np.full(len(X), -1), np.full(len(X), np.inf)
    start = 0
    for k, loop in enumerate(o.loops):
        on = (s.side >= start) & (s.side < start + len(loop.sides))
        order = np.lexsort((s.t[on, 0], s.side[on]))
        start += len(loop.sides)
        inside = _inside(s.X[s.ends[on][order][:, 0]], X) & (_signed_area(loop.sides) < best)
        out[inside], best[inside] = k, _signed_area(loop.sides)
    return out


def _halve(s: _State, seg: np.ndarray) -> None:
    """Cut pieces of sides in two; at a sharp corner on circles with radii 2^k about it."""
    seg = np.unique(seg)
    new, t_new = [], []
    for k in seg.tolist():
        side, (a, b), (ta, tb) = s.sides[s.side[k]], s.ends[k], s.t[k]
        t = (ta + tb) / 2.0
        sharp = [s.apex[a] if a < len(s.apex) else False, s.apex[b] if b < len(s.apex) else False]
        if sharp[0] != sharp[1]:
            length = float(np.linalg.norm(s.X[a] - s.X[b]))
            r = 2.0 ** np.round(np.log2(length / 2.0))
            r = r / 2.0 if r > 0.75 * length else r * 2.0 if r < 0.25 * length else r
            part = r / length
            if side.centre is not None:                                              # chord r of an arc
                part = 2.0 * np.arcsin(min(1.0, r / (2.0 * side.radius))) / (abs(side.turn) * (tb - ta))
            if 0.05 < part < 0.95:
                t = ta + part * (tb - ta) if sharp[0] else tb - part * (tb - ta)
        new.append(side.at(t)[0])
        t_new.append(t)
    m, n = len(seg), len(s.X)
    tn = np.array(t_new)
    s.X = np.vstack([s.X, np.array(new).reshape(-1, 2)])
    s.fixed = np.concatenate([s.fixed, np.ones(m, bool)])
    ids = np.arange(n, n + m)
    s.ends = np.vstack([s.ends, np.stack([ids, s.ends[seg][:, 1]], axis=1)])
    s.t = np.vstack([s.t, np.stack([tn, s.t[seg][:, 1]], axis=1)])
    s.side = np.concatenate([s.side, s.side[seg]])
    s.ends[seg, 1], s.t[seg, 1] = ids, tn


def _encroached(s: _State, P: np.ndarray, own: bool) -> np.ndarray:
    """Pairs (piece, point) with the point of ``P`` inside the diametral circle of the piece."""
    A, B = s.X[s.ends[:, 0]], s.X[s.ends[:, 1]]
    mid, r = (A + B) / 2.0, np.linalg.norm(B - A, axis=1) / 2.0
    tree = cKDTree(P)
    if own:                                                                          # all points: the nearest is enough
        d, j = tree.query(mid, k=min(3, len(P)))
        d, j = d.reshape(len(mid), -1), j.reshape(len(mid), -1)
        d = np.where((j == s.ends[:, :1]) | (j == s.ends[:, 1:]), np.inf, d)
        on = np.flatnonzero(d.min(axis=1) < r * (1 - 1e-9))
        return np.stack([on, j[on, d[on].argmin(axis=1)]], axis=1)
    hits = tree.query_ball_point(mid, r * (1 - 1e-9))
    n = np.fromiter((len(v) for v in hits), int, len(hits))
    return np.stack([np.repeat(np.arange(len(mid)), n),
                     np.fromiter((i for v in hits for i in v), int, int(n.sum()))], axis=1)


def _refine(o: Outline, s: _State, h: SizeField, min_angle: float, rounds: int) -> tuple[np.ndarray, np.ndarray]:
    """Rounds of Delaunay refinement until no side is encroached and no triangle is too large or too thin."""
    sin_min = np.sin(np.radians(min_angle))
    for _ in range(rounds):
        for _ in range(100):
            bad = _encroached(s, s.X, own=True)
            if not len(bad):
                break
            _halve(s, bad[:, 0])
        T, lab = _triangulate(o, s)
        V = s.X[T]
        e = np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2)                 # opposite to vertex 0, 1, 2
        a, b = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
        det = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
        R = e.prod(axis=1) / (2.0 * np.maximum(np.abs(det), 1e-300))
        want = h(V.mean(axis=1))
        thin = e.min(axis=1) / (2.0 * R) < sin_min
        large = 0.95 * want < R
        if thin.any():
            thin &= ~_sharp_corner(s, T, e)
        todo = np.flatnonzero(thin | large)
        if not len(todo):
            return T, lab
        cc = V[todo, 0] + _circumcentre(a[todo], b[todo], det[todo])
        order = np.argsort(-R[todo] / want[todo], kind="stable")
        cc, rad = cc[order], R[todo][order]
        pick = _independent(cc, 0.75 * np.minimum(rad, want[todo][order]))
        cc = cc[pick]
        hit = _encroached(s, cc, own=False)
        if len(hit):
            _halve(s, hit[:, 0])
            cc = np.delete(cc, np.unique(hit[:, 1]), axis=0)
        if len(cc):
            lo, hi = s.X[s.fixed].min(axis=0), s.X[s.fixed].max(axis=0)
            cc = cc[((cc > lo) & (cc < hi)).all(axis=1)]
            s.X = np.vstack([s.X, cc])
            s.fixed = np.concatenate([s.fixed, np.zeros(len(cc), bool)])
    x = V[todo[0]].mean(axis=0)
    raise MeshingError(f"{len(todo)} triangle(s) are still too thin or too large after {rounds} rounds, the first at "
                       f"({x[0]:.4g}, {x[1]:.4g}); a smaller min_angle than {min_angle:g} may help")


def _circumcentre(a: np.ndarray, b: np.ndarray, det: np.ndarray) -> np.ndarray:
    """From the first vertex, for the edges a and b from it."""
    aa, bb = (a * a).sum(axis=1), (b * b).sum(axis=1)
    return np.stack([b[:, 1] * aa - a[:, 1] * bb, a[:, 0] * bb - b[:, 0] * aa], axis=1) / (2.0 * det[:, None])


def _independent(X: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Greedy subset in the given order: no chosen point within its own ``r`` or that of an earlier one."""
    if len(X) < 2:
        return np.arange(len(X))
    blocked, out = np.zeros(len(X), bool), []
    for i, near in enumerate(cKDTree(X).query_ball_point(X, r)):
        if not blocked[i]:
            out.append(i)
            blocked[near] = True
    return np.array(out)


def _sharp_corner(s: _State, T: np.ndarray, e: np.ndarray) -> np.ndarray:
    """Thin triangles that the drawing itself forces: at a corner below 60°, or with the shortest edge between two
    sides that leave the same sharp corner, at equal distance from it."""
    out = np.zeros(len(T), bool)
    if not s.apex.any():
        return out
    n = len(s.X)
    index = {tuple(s.X[i].tolist()): int(i) for i in np.flatnonzero(s.apex)}
    partner: dict[int, set[int]] = {}                                    # point on a side → its sharp corners
    for k, i in enumerate(s.side.tolist()):
        for corner in (s.sides[i].a, s.sides[i].b):
            if corner in index:
                for v in s.ends[k].tolist():
                    partner.setdefault(v, set()).add(index[corner])
    short = e.argmin(axis=1)
    rows = np.arange(len(T))
    p, q = T[rows, (short + 1) % 3], T[rows, (short + 2) % 3]
    cand = np.flatnonzero(np.isin(p, list(partner)) & np.isin(q, list(partner)))
    for k in cand.tolist():
        i, j = int(p[k]), int(q[k])
        for a in partner[i] & partner[j]:
            if a in (i, j):
                continue
            di, dj = np.linalg.norm(s.X[i] - s.X[a]), np.linalg.norm(s.X[j] - s.X[a])
            if abs(di - dj) <= 1e-3 * max(di, dj):
                out[k] = True
    # the triangle in the tip itself
    tip = np.isin(T, np.flatnonzero(s.apex))
    walls = set((np.sort(s.ends, axis=1) @ np.array([n, 1])).tolist())
    for k in np.flatnonzero(tip.any(axis=1)).tolist():
        for v in np.flatnonzero(tip[k]):
            a, b, c = int(T[k, v]), int(T[k, (v + 1) % 3]), int(T[k, (v + 2) % 3])
            if min(a, b) * n + max(a, b) in walls and min(a, c) * n + max(a, c) in walls:
                out[k] = True
    return out


def _patch_centres(s: _State, T: np.ndarray, h: SizeField, sweeps: int = 3) -> float:
    """Move the free points to the centres of their patches; a triangle weighs its area over h², the wanted one. (The
    density h⁻⁴ of the theory for one energy gave more cells and thinner ones on 60 random drawings.) Returns the
    largest move in parts of the wanted size."""
    n = len(s.X)
    want, start = h(s.X), s.X.copy()
    rho = h(s.X[T].mean(axis=1)) ** -2.0
    for _ in range(sweeps):
        V = s.X[T]
        a, b = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
        c = V.mean(axis=1)
        w = np.maximum(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], 0.0) * rho
        W = np.bincount(T.ravel(), np.repeat(w, 3), n)
        G = np.stack([np.bincount(T.ravel(), np.repeat(w * c[:, i], 3), n) for i in range(2)], axis=1)
        free = ~s.fixed & (W > 0.0)
        s.X[free] = G[free] / W[free][:, None]
    move = float((np.linalg.norm(s.X - start, axis=1) / want).max())
    lost = ~s.fixed & (np.bincount(T.ravel(), minlength=n) == 0)                      # a point that left the part
    if lost.any():
        new = np.cumsum(~lost) - 1
        s.X, s.fixed, s.ends = s.X[~lost], s.fixed[~lost], new[s.ends]
        s.apex = s.apex[~lost[:len(s.apex)]]
    return move


def _to_mesh(o: Outline, s: _State, T: np.ndarray, lab: np.ndarray, element: str
             ) -> tuple[Mesh, np.ndarray, np.ndarray]:
    """The mesh, the edges on arcs (m, 2) and the points at 1/4, 1/2 and 3/4 of them (m, 3, 2)."""
    names = list(dict.fromkeys(p.name for p in o.loops if p.kind != "hole"))
    tag = np.array([names.index(p.name) + 1 if p.kind != "hole" else 0 for p in o.loops])
    used = np.unique(T)
    new = np.full(len(s.X), -1, np.int64)
    new[used] = np.arange(len(used))
    m = Mesh(s.X[used], new[T], "T3", cell_tags=tag[lab], regions={n: i + 1 for i, n in enumerate(names)})
    pairs, keys = m._all_facets()
    n = m.n_nodes
    code = keys[:, 0] * n + keys[:, 1]
    order = np.argsort(code, kind="stable")
    ends = np.sort(new[s.ends], axis=1)
    at = order[np.searchsorted(code[order], ends[:, 0] * n + ends[:, 1])]             # first cell at the piece
    for name in dict.fromkeys(x.name for x in s.sides):
        if name:
            on = np.array([s.sides[i].name == name for i in s.side])
            m.facet_sets[name] = pairs[np.sort(at[on])]
    curved = np.array([s.sides[i].centre is not None for i in s.side])
    ends, part = new[s.ends[curved]], np.array([0.25, 0.5, 0.75])
    on_arc = np.array([s.sides[i].at(a + part * (b - a)) for i, (a, b) in zip(s.side[curved], s.t[curved], strict=True)]
                      ).reshape(-1, 3, 2)
    if element == "T6":
        m = quadratic(m, ends, on_arc[:, 1])
    for name, f in m.facet_sets.items():
        m.node_sets[name] = np.unique(m.facet_nodes(f))
    for name, x in o.points.items():
        m.node_sets[name] = np.array([np.argmin(np.linalg.norm(m.points - np.array(x), axis=1))])
    return m, ends, on_arc


def _folded(m: Mesh) -> np.ndarray:
    """Cells whose Jacobian is not clearly positive at the nodes and at a rule of degree 4."""
    from toporlogy.fem.mesh.quadrature import rule
    dN = np.concatenate([m.ref.grad(m.ref.nodes), m.ref.grad(rule(m.ref.cell, 4).points)])
    J = np.einsum("cni,qnj->cqij", m.cell_points(), dN)
    det = np.linalg.det(J)
    return np.flatnonzero(det.min(axis=1) < 0.05 * det.max(axis=1))


def quadratic(mesh: Mesh, ends: np.ndarray | None = None, middle: np.ndarray | None = None) -> Mesh:
    """The mesh of ``T3`` / ``T4`` cells as ``T6`` / ``T10``: a node in the middle of every edge. Edges with the node
    pairs ``ends`` (m, 2) get ``middle`` (m, dim) instead (points on a curved boundary). Sets and regions stay."""
    to = {"T3": "T6", "T4": "T10"}
    if mesh.element not in to:
        raise ValueError(f"quadratic takes T3 or T4 cells, not {mesh.element}")
    ref = get(to[mesh.element])
    E = np.sort(mesh.cells[:, np.array(ref._edges)], axis=2)
    n = mesh.n_nodes
    code, back = np.unique(E[..., 0] * n + E[..., 1], return_inverse=True)
    pair = np.stack([code // n, code % n], axis=1)
    X = (mesh.points[pair[:, 0]] + mesh.points[pair[:, 1]]) / 2.0
    if ends is not None and len(ends):
        want = np.sort(np.asarray(ends, np.int64), axis=1)
        k = want[:, 0] * n + want[:, 1]
        at = np.minimum(np.searchsorted(code, k), len(code) - 1)
        if (code[at] != k).any():
            raise ValueError("a pair of nodes that is no edge of the mesh")
        X[at] = np.asarray(middle, float)
    cells = np.hstack([mesh.cells, n + back.reshape(E.shape[:2])])
    out = Mesh(np.vstack([mesh.points, X]), cells, ref.name, cell_tags=mesh.cell_tags.copy(),
               facet_sets={k: v.copy() for k, v in mesh.facet_sets.items()}, regions=dict(mesh.regions))
    for name, v in mesh.node_sets.items():
        f = mesh.facet_sets.get(name)
        on_facets = f is not None and np.array_equal(np.unique(v), np.unique(mesh.facet_nodes(f)))
        out.node_sets[name] = np.unique(out.facet_nodes(out.facet_sets[name])) if on_facets else v.copy()
    return out


def quadrilaterals(mesh: Mesh, element: str | None = None, ends: np.ndarray | None = None,
                   on_arc: np.ndarray | None = None) -> Mesh:
    """Every triangle cut into three quadrilaterals at its centre and the middles of its edges, ``Q4`` (default for
    ``T3``) or ``Q9`` (default for ``T6``). New points lie on the triangle's own curved edge; edges with the node pairs
    ``ends`` (m, 2) take the points ``on_arc`` (m, 3, 2) at 1/4, 1/2 and 3/4 of the way instead."""
    if mesh.element not in ("T3", "T6"):
        raise ValueError(f"quadrilaterals takes T3 or T6 cells, not {mesh.element}")
    ref, quad = get(mesh.element), get(element or ("Q4" if mesh.element == "T3" else "Q9"))
    V = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    middle, centre = (V + np.roll(V, -1, axis=0)) / 2.0, V.mean(axis=0)
    N4 = get("Q4").shape(quad.nodes)
    xi = np.concatenate([N4 @ np.array([V[i], middle[i], centre, middle[i - 1]]) for i in range(3)])
    local, back = np.unique(np.round(xi, 12), axis=0, return_inverse=True)
    X = np.einsum("qn,cni->cqi", ref.shape(local), mesh.cell_points())
    # a node is known by the vertices of the edge it lies on and its place there (in twelfths, from the smaller number),
    # so that both cells find the same one; a node inside by its cell
    nc, base = mesh.n_cells, max(mesh.n_nodes, mesh.n_cells) + 1

    def number(a: np.ndarray, b: np.ndarray, place: Any) -> np.ndarray:
        return np.asarray(((np.minimum(a, b) + 1) * base + np.maximum(a, b) + 1) * 128 + place)
    code = np.zeros((nc, len(local)), np.int64)
    for q, w in enumerate(np.column_stack([1.0 - local.sum(axis=1), local])):
        on = np.flatnonzero(w > 1e-9)
        a, b = mesh.cells[:, on[0]], mesh.cells[:, on[-1]]
        if len(on) == 3:
            code[:, q] = number(np.full(nc, -1), np.arange(nc), q)
        elif len(on) == 1:
            code[:, q] = number(a, a, 0)
        else:
            code[:, q] = number(a, b, np.where(a < b, round(12 * w[on[1]]), round(12 * w[on[0]])))
    uniq, first, num = np.unique(code.ravel(), return_index=True, return_inverse=True)
    P = X.reshape(-1, 2)[first]
    if ends is not None and on_arc is not None and len(ends):
        a, b = np.asarray(ends, np.int64).T
        for q in range(3):
            want = number(a, b, np.where(a < b, 3 * (q + 1), 9 - 3 * q))
            at = np.minimum(np.searchsorted(uniq, want), len(uniq) - 1)
            hit = uniq[at] == want
            P[at[hit]] = np.asarray(on_arc)[hit, q]
    cells = num.reshape(nc, -1)[:, back.reshape(3, -1)].reshape(-1, quad.n_nodes)
    out = Mesh(P, cells, quad.name, cell_tags=np.repeat(mesh.cell_tags, 3), regions=dict(mesh.regions))
    for name, f in mesh.facet_sets.items():                                      # edge i of the triangle: two pieces
        c, i = f[:, 0], f[:, 1]
        out.facet_sets[name] = np.concatenate([np.stack([3 * c + i, np.zeros_like(c)], axis=1),
                                               np.stack([3 * c + (i + 1) % 3, np.full_like(c, 3)], axis=1)])
    corner = number(mesh.cells[:, :3], mesh.cells[:, :3], 0)
    vertex = np.full(mesh.n_nodes, -1, np.int64)
    vertex[mesh.cells[:, :3]] = np.searchsorted(uniq, corner)
    for name, v in mesh.node_sets.items():
        if name in out.facet_sets:
            out.node_sets[name] = np.unique(out.facet_nodes(out.facet_sets[name]))
        else:
            out.node_sets[name] = vertex[v][vertex[v] >= 0]
    return out
