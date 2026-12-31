"""What a plane cuts out of a part, and the axis of a part that is long and thin.

    c = cut_through(part, (50, 0, 0), (1, 0, 0), up=(0, 0, 1))
    c.outlines[0]                                    # lines, arcs and curves in (y, z), for a mesh of the section
    line = part_axis(part, stations=9)
    line.points, line.tangents, line.cuts           # where the axis runs, and the section at every station

**A cut** has the drawing of each of its pieces in the coordinates y (the part of ``up`` in the plane) and z = x × y
with x the normal, from ``origin``. Lines and circles stay what they are; other curves become arcs with common tangents,
within 1e-6 of the size of the section.

**An axis** joins the centroids of the sections square to it. It starts at an end cap, a flat face that is a whole
section, and goes on in steps. The next section is looked for along the tangent; its normal is the direction between
the centroids of the sections just before and just behind it, which is exact on a circle. Where the curvature jumps the
steps become smaller. It ends at the other cap. A part that branches has no single axis and is refused, and so is one
whose sections come in several pieces.

**Round struts** of a truss or a lattice (:func:`struts_of`) are found by their cylinders. Axes that pass each other
closer than a radius meet in a node."""
from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import pairwise
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.queries import at_edge
from toporlogy.cad.sheets import Surfaces
from toporlogy.core.drawing import Outline, Side, circle, spline

__all__ = ["NoAxis", "PartAxis", "PlaneCut", "RoundStruts", "part_axis", "cut_through", "end_caps", "struts_of"]


class NoAxis(ValueError):
    """The part has no single axis; the message says why."""


@dataclass(frozen=True, eq=False)
class PlaneCut:
    """``outlines``: one for each piece, the largest first; ``areas`` and ``centres`` (k, 2) of the pieces; ``axes``
    (3, 3): x (the normal), y and z as rows. ``origin``: of the coordinates (y, z)."""

    outlines: tuple[Outline, ...]
    areas: tuple[float, ...]
    centres: np.ndarray
    origin: np.ndarray
    axes: np.ndarray

    def place(self, i: int = 0) -> np.ndarray:
        """The centroid of a piece in space."""
        return np.asarray(self.origin + self.centres[i] @ self.axes[1:])

    def only(self, i: int) -> PlaneCut:
        return PlaneCut((self.outlines[i],), (self.areas[i],), self.centres[[i]], self.origin, self.axes)


def _axes(normal: Any, up: Any) -> np.ndarray:
    n = np.asarray(normal, float)
    if n.shape != (3,) or not np.linalg.norm(n) > 0.0:
        raise ValueError(f"a normal of three numbers is needed, got {normal!r}")
    x = n / np.linalg.norm(n)
    if up is None:
        u = np.eye(3)[2] if abs(x[2]) < 0.9 else np.eye(3)[0]
    else:
        u = np.asarray(up, float)
    y = u - (u @ x) * x
    if not np.linalg.norm(y) > 1e-9 * np.linalg.norm(u):
        raise ValueError("up is parallel to the normal")
    y = y / np.linalg.norm(y)
    return np.stack([x, y, np.cross(x, y)])


def cut_through(part: CadPart, origin: Any, normal: Any, up: Any = None) -> PlaneCut:
    """The section of a part by a plane (notes of the module). A plane that misses the part, or lies in one of its
    faces, gives no piece."""
    o, A = np.asarray(origin, float), _axes(normal, up)
    got = _section(part, o, A)
    if not got.outlines and _on_both_sides(part, o, A[0]):
        # a plane parallel to the axis of a cylinder but for 1e-9 is one that the kernel does not cut with
        for k in range(4):
            tilted = A + 1e-5 * (math.cos(k * math.pi / 2 + 0.3) * np.outer([1.0, 0, 0], A[1])
                                 + math.sin(k * math.pi / 2 + 0.3) * np.outer([1.0, 0, 0], A[2]))
            got = _section(part, o, _axes(tilted[0], A[1]))
            if got.outlines:
                return got
        raise RuntimeError(f"{part.name}: the kernel finds no section at {np.round(o, 6).tolist()}, where the part has "
                           "corners on both sides of the plane")
    return got


def _on_both_sides(part: CadPart, o: np.ndarray, n: np.ndarray) -> bool:
    """A solid has corners on both sides of the plane: then it has a section."""
    tol = 1e-6 * float(np.linalg.norm(part.box[1] - part.box[0]))
    for s in part.solids:
        ends = {v for f in part.solid_faces(s.id) for loop in part.loops(f) for e, _ in loop
                for v in (part.edges[e].start, part.edges[e].end) if v is not None}
        w = [float((np.asarray(part.vertices[v].point) - o) @ n) for v in ends]
        if w and min(w) < -tol and max(w) > tol:
            return True
    return False


def _section(part: CadPart, o: np.ndarray, A: np.ndarray) -> PlaneCut:
    K = occ()
    lo, hi = part.box
    R = 2.0 * float(np.linalg.norm(np.maximum(np.abs(hi - o), np.abs(lo - o)))) + 1.0
    plane = K.gp_Pln(K.gp_Ax3(K.gp_Pnt(*o.tolist()), K.gp_Dir(*A[0].tolist()), K.gp_Dir(*A[1].tolist())))
    face = K.BRepBuilderAPI_MakeFace(plane, -R, R, -R, R).Face()
    got = K.BRepAlgoAPI_Common(part.shape, face)
    whole = cad_part(got.Shape(), "section") if got.IsDone() and not got.Shape().IsNull() else None
    pieces = []
    if whole is not None:
        at = {v.id: _pair((np.asarray(v.point) - o) @ A[1:].T) for v in whole.vertices}
        for f in whole.faces:
            loops = [_sides(whole, loop, at, o, A) for loop in whole.loops(f.id)]
            drawing = Outline(loops[0])
            for inner in loops[1:]:
                drawing.hole(inner)
            pieces.append((f.area, (np.asarray(f.centre) - o) @ A[1:].T, drawing))
    pieces.sort(key=lambda q: -q[0])
    return PlaneCut(tuple(q[2] for q in pieces), tuple(q[0] for q in pieces),
                    np.array([q[1] for q in pieces]).reshape(-1, 2), o, A)


def _pair(v: np.ndarray) -> tuple[float, float]:
    return float(v[0]), float(v[1])


def _sides(part: CadPart, loop: tuple[tuple[int, int], ...], at: dict[int, tuple[float, float]], o: np.ndarray,
           A: np.ndarray) -> list[Side]:
    """The edges of a closed border as sides of a drawing, end to end."""
    out: list[Side] = []
    for e, sense in loop:
        edge = part.edges[e]
        if edge.degenerate:
            continue
        ends = [edge.start, edge.end] if sense > 0 else [edge.end, edge.start]
        if edge.closed or None in ends:
            if edge.form.kind == "circle":
                return circle(_pair((np.asarray(edge.form.origin) - o) @ A[1:].T), float(edge.form.radius or 0.0))
            P = (at_edge(part, e, np.linspace(0.0, 1.0, 49)[:-1]).point - o) @ A[1:].T
            return spline(P[::1 if sense > 0 else -1], closed=True)
        a, b = (at[int(v)] for v in ends if v is not None)
        if edge.form.kind == "line":
            out.append(Side(a, b))
            continue
        if edge.form.kind == "circle":
            c = (np.asarray(edge.form.origin) - o) @ A[1:].T
            m = (at_edge(part, e, 0.5).point[0] - o) @ A[1:].T - c
            r = np.asarray(a) - c
            out.append(Side(a, b, "", _pair(c), 2.0 * math.atan2(r[0] * m[1] - r[1] * m[0], float(r @ m))))
            continue
        q = at_edge(part, e, np.linspace(0.0, 1.0, 33)[::1 if sense > 0 else -1])
        P, t = (q.point - o) @ A[1:].T, sense * (q.tangent @ A[1:].T)
        P[0], P[-1] = a, b
        out += spline(P, start=_pair(t[0]), end=_pair(t[-1]))
    return out


@dataclass(frozen=True, eq=False)
class PartAxis:
    """``points`` (n, 3) and ``tangents`` (n, 3) of the axis at the stations, ``way`` (n,) the length along it;
    ``cuts``: the sections there, their y the direction ``up`` carried along without turning; ``caps``: the faces at the
    ends."""

    part: CadPart
    points: np.ndarray
    tangents: np.ndarray
    way: np.ndarray
    cuts: tuple[PlaneCut, ...]
    caps: tuple[int, int]

    @property
    def length(self) -> float:
        return float(self.way[-1])

    @property
    def slenderness(self) -> float:
        """Length over the largest size of the sections."""
        size = max(float(np.linalg.norm(np.ptp(_corners(c.outlines[0]), axis=0))) for c in self.cuts)
        return self.length / size

    @property
    def even(self) -> float:
        """How much the area changes along the axis: (largest − smallest)/largest."""
        a = [c.areas[0] for c in self.cuts]
        return (max(a) - min(a)) / max(a)


def _corners(o: Outline) -> np.ndarray:
    return np.concatenate([s.at(np.linspace(0.0, 1.0, 9)) for s in o.loops[0].sides])


def end_caps(part: CadPart) -> tuple[int, ...]:
    """Flat faces that are a whole section of an arm of the part: just behind them it has a piece of the same area."""
    out = []
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    for f in part.faces:
        if f.kind == "plane" and f.form.axis is not None:
            n = f.sense * np.asarray(f.form.axis)
            c = cut_through(part, np.asarray(f.centre) - 1e-3 * min(size, math.sqrt(f.area)) * n, n)
            if c.outlines and abs(c.areas[_nearest(c, np.asarray(f.centre))] - f.area) < 0.02 * f.area:
                out.append(f.id)
    return tuple(out)


def part_axis(part: CadPart, stations: int = 9, caps: tuple[int | str, int | str] | None = None, up: Any = None,
            step: float = 0.5) -> PartAxis:
    """The axis of a long part (notes of the module). ``caps``: the faces at its ends; otherwise the two caps that are
    farthest apart, measured by the size of their sections. ``step``: of the search, over the square root of the
    area."""
    if stations < 2:
        raise ValueError("an axis needs two stations")
    if caps is None:
        own = end_caps(part)
        if len(own) < 2:
            raise NoAxis(f"{part.name}: {len(own)} flat faces are whole sections; name the two ends")
        pairs = [(math.dist(part.faces[a].centre, part.faces[b].centre)
                  / math.sqrt(math.sqrt(part.faces[a].area * part.faces[b].area)), a, b)
                 for i, a in enumerate(own) for b in own[i + 1:]]
        _, first, last = max(pairs)
    else:
        first, last = (part.face(c).id for c in caps)

    def cap(k: int) -> tuple[np.ndarray, np.ndarray]:
        f = part.faces[k]
        if f.kind != "plane" or f.form.axis is None:
            raise NoAxis(f"{part.name}: face {k} is not flat")
        return np.asarray(f.centre), f.sense * np.asarray(f.form.axis)
    (x, n0), (end, n1) = cap(first), cap(last)
    small = min(part.faces[first].area, part.faces[last].area)
    h, reach = step * math.sqrt(small), 4.0 * part.volume / small                  # no axis is much longer than V/A

    def along(x: np.ndarray, n: np.ndarray) -> np.ndarray:
        """The way of the axis at a cap: square to it, or where it is cut at an angle, towards the middles of sections
        parallel to it, seen from the cap."""
        near = [_centre(part, x + w * h * n, n) - x for w in (0.1, 0.2)]
        d = 2.0 * near[0] / np.linalg.norm(near[0]) - near[1] / np.linalg.norm(near[1])
        d /= np.linalg.norm(d)
        return n if float(d @ n) > math.cos(math.radians(0.5)) else np.asarray(d)
    caps_ = (-n0, n1)
    t, n1 = along(x, -n0), -along(end, -n1)
    X, D, short, bent = [x], [t], h, None
    while (left := float((end - X[-1]) @ n1)) > 1.05 * h or float(D[-1] @ n1) < 0.5:
        x, t = _next(part, X[-1], D[-1], short)
        bend = np.cross(D[-1], t) / short                                     # the same vector all along a circle
        # where the curvature jumps the arc over a step is wrong in its length by about this
        if bent is not None and short > h / 64 and short ** 3 * float((bend - bent) @ (bend - bent)) > 1e-6 * h:
            short *= 0.5
            continue
        X.append(x)
        D.append(t)
        bent, short = bend, min(h, 2.0 * short)
        if sum(math.dist(a, b) for a, b in pairwise(X)) > reach or (left < -h and float(D[-1] @ n1) > 0.5):
            raise NoAxis(f"{part.name}: the axis from face {first} does not lead to face {last}")
    if len(X) > 1 and left < 0.3 * h:                                                 # no short piece at the end
        X, D = X[:-1], D[:-1]
    X, D = [*X, end], [*D, n1]
    # stations at even lengths on the arcs between the found points
    P, T = np.array(X), np.array(D)
    d = np.linalg.norm(np.diff(P, axis=0), axis=1)
    half = 0.5 * np.arccos(np.clip(np.einsum("ni,ni->n", T[:-1], T[1:]), -1.0, 1.0))
    arc = d * np.where(half > 1e-6, half / np.maximum(np.sin(half), 1e-300), 1.0)
    s = np.concatenate([[0.0], np.cumsum(arc)])
    way = np.linspace(0.0, s[-1], stations)
    points, tangents, cuts = [], [], []
    y = up
    for k, w in enumerate(way):
        i = min(int(np.searchsorted(s, w, side="right")) - 1, len(d) - 1)
        u = (w - s[i]) / arc[i]
        p, t = _hermite(P[i], P[i + 1], T[i], T[i + 1], arc[i], u)
        if 0 < k < stations - 1:
            p = _centre(part, p, t)
            c = cut_through(part, p, t, y)
        else:                                                        # the plane of a cap gives no piece: just behind it
            n, way_in = (caps_[0], 1.0) if k == 0 else (caps_[1], -1.0)
            c = cut_through(part, p + way_in * 1e-4 * h * n, n, y)
        c = c.only(_nearest(c, p)) if c.outlines else c
        points.append(p)
        tangents.append(t)
        cuts.append(c)
        y = c.axes[1]
    return PartAxis(part, np.array(points), np.array(tangents), way, tuple(cuts), (first, last))


def _nearest(c: PlaneCut, p: np.ndarray) -> int:
    return int(np.argmin([np.linalg.norm(c.place(i) - p) for i in range(len(c.outlines))]))


def _next(part: CadPart, x: np.ndarray, t: np.ndarray, h: float) -> tuple[np.ndarray, np.ndarray]:
    """The centroid and the tangent one step farther: first the chord makes the same angle with the tangents at both
    ends, which is exact on a circle; then the direction between the sections just before and behind, so that no error
    is carried on."""
    p, n = x + h * t, t
    for _ in range(6):
        q = _centre(part, p, n)
        d = (q - x) / np.linalg.norm(q - x)
        turned = 2.0 * float(d @ t) * d - t
        done = float(np.linalg.norm(turned - n)) < 1e-4
        p, n = q, turned / np.linalg.norm(turned)
        if done:
            break
    for _ in range(6):
        d = _centre(part, p + 0.05 * h * n, n) - _centre(part, p - 0.05 * h * n, n)
        d /= np.linalg.norm(d)
        done = float(np.linalg.norm(d - n)) < 1e-6
        p, n = _centre(part, p, d), d
        if done:
            break
    return p, n


def _centre(part: CadPart, p: np.ndarray, n: np.ndarray) -> np.ndarray:
    """The centroid of the section at p."""
    c = cut_through(part, p, n)
    if not c.outlines:
        raise NoAxis(f"{part.name}: the part ends at {np.round(p, 6).tolist()}")
    return c.place(_nearest(c, p))


def _hermite(a: np.ndarray, b: np.ndarray, ta: np.ndarray, tb: np.ndarray, L: float, u: float
             ) -> tuple[np.ndarray, np.ndarray]:
    """Place and direction on the cubic between two points with tangents, near the circle through them."""
    p = (2 * u ** 3 - 3 * u ** 2 + 1) * a + (u ** 3 - 2 * u ** 2 + u) * L * ta + (3 * u ** 2 - 2 * u ** 3) * b + (
        u ** 3 - u ** 2) * L * tb
    d = (6 * u ** 2 - 6 * u) * a + (3 * u ** 2 - 4 * u + 1) * L * ta + (6 * u - 6 * u ** 2) * b + (
        3 * u ** 2 - 2 * u) * L * tb
    return p, d / np.linalg.norm(d)


@dataclass(frozen=True, eq=False)
class RoundStruts:
    """``nodes`` (n, 3), ``members`` (m, 2) and their ``radius`` (m,) and ``hole`` (m,), the radius inside a tube (0 for
    a rod); ``faces``: the outer face of every member; ``rest``: volume of the part that the members do not explain, as
    a share: overlaps at the nodes count twice, balls and plates not at all."""

    nodes: np.ndarray
    members: np.ndarray
    radius: np.ndarray
    hole: np.ndarray
    faces: tuple[int, ...]
    rest: float


def struts_of(part: CadPart, least: float = 2.0) -> RoundStruts:
    """The round bars of a truss (notes of the module). ``least``: a cylinder shorter than this many radii is none."""
    s = Surfaces(part)
    rows, holes = [], []
    for sheet in s.sheets:
        if sheet.kind != "cylinder" or not len(sheet.points):
            continue
        f = part.faces[sheet.faces[0]]
        if f.form.axis is None or f.form.origin is None or f.form.radius is None:
            continue
        a, o = np.asarray(f.form.axis), np.asarray(f.form.origin)
        x = (sheet.points - o) @ a
        row = (o + x.min() * a, o + x.max() * a, float(f.form.radius), sheet.faces[0])
        if f.inside is False:
            holes.append(row)
        elif x.max() - x.min() >= least * f.form.radius:
            rows.append(row)
    if not rows:
        raise NoAxis(f"{part.name}: there is no round bar")
    A, B = np.array([r[0] for r in rows]), np.array([r[1] for r in rows])
    R = np.array([r[2] for r in rows])
    L = np.linalg.norm(B - A, axis=1)
    D = (B - A) / L[:, None]
    inner = np.zeros(len(rows))
    for a, b, r, _ in holes:
        for i in range(len(rows)):
            d = (b - a) / np.linalg.norm(b - a)
            off = (a - A[i]) - ((a - A[i]) @ D[i]) * D[i]
            if abs(abs(d @ D[i]) - 1.0) < 1e-9 and np.linalg.norm(off) < 1e-6 * R[i] and r < R[i]:
                inner[i] = max(inner[i], r)
    # where two axes pass each other: the middle of the shortest way between them
    marks: list[list[tuple[float, int]]] = [[] for _ in rows]
    P: list[np.ndarray] = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            w, c = A[j] - A[i], float(D[i] @ D[j])
            near = R[i] + R[j]
            if 1.0 - c * c < 1e-9:                                                     # one behind the other
                if np.linalg.norm(w - (w @ D[i]) * D[i]) > 1e-6 * near:
                    continue
                ends = [(abs((q - A[i]) @ D[i] - e), q, 0.0 if e == 0.0 else L[i], t)
                        for e in (0.0, L[i]) for q, t in ((A[j], 0.0), (B[j], L[j]))]
                gap, _, si, sj = min(ends, key=lambda q: q[0])
                if gap > 3.0 * near:
                    continue
            else:
                si = float((w @ D[i] - c * (w @ D[j])) / (1.0 - c * c))
                sj = float((c * (w @ D[i]) - w @ D[j]) / (1.0 - c * c))
                if np.linalg.norm(A[i] + si * D[i] - A[j] - sj * D[j]) > min(R[i], R[j]) or not (
                        -4.0 * near <= si <= L[i] + 4.0 * near and -4.0 * near <= sj <= L[j] + 4.0 * near):
                    continue
            P.append(0.5 * (A[i] + si * D[i] + A[j] + sj * D[j]))
            marks[i].append((si, len(P) - 1))
            marks[j].append((sj, len(P) - 1))
    # joints that are the same place, then the free ends
    node = list(range(len(P)))
    small = float(R.min())
    for i in range(len(P)):
        for j in range(i):
            if np.linalg.norm(P[i] - P[j]) < small:
                node[i] = node[j]
                break
    members, radius, hole, faces = [], [], [], []
    for i, q in enumerate(marks):
        at = {node[k]: x for x, k in q}
        for e, p in ((0.0, A[i]), (float(L[i]), B[i])):
            if not any(abs(e - v) < 8.0 * R[i] for v in at.values()):
                P.append(p)
                node.append(len(P) - 1)
                at[len(P) - 1] = e
        order = sorted(at, key=lambda k: at[k])
        for one, other in zip(order[:-1], order[1:], strict=True):
            members.append((one, other))
            radius.append(R[i])
            hole.append(inner[i])
            faces.append(rows[i][3])
    used = sorted({k for m in members for k in m})
    number = {k: n for n, k in enumerate(used)}
    X = np.array([np.mean([P[j] for j in range(len(P)) if node[j] == k], axis=0) for k in used])
    M = np.array([(number[a], number[b]) for a, b in members])
    thick, bored = np.array(radius), np.array(hole)
    own = float((np.linalg.norm(X[M[:, 1]] - X[M[:, 0]], axis=1) * math.pi * (thick ** 2 - bored ** 2)).sum())
    return RoundStruts(X, M, thick, bored, tuple(faces), (part.volume - own) / part.volume)
