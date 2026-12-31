"""Faces put together to whole surfaces, their borders, and what lies across each border.

A cylinder often comes as two halves, a plane as several pieces. A :class:`Sheet` is all of it: faces on one and the
same surface that run into each other. Its borders are :class:`Rim` s, closed ways with the sheet on the left as seen
from outside. Three questions about a rim are answered exactly, by counting and not by looking: whether it goes round an
axis (:meth:`Rim.turns`), whether it is the outer border of its sheet or that of an opening (the sign of the area that
it encloses), and what lies across it.

Roundings and chamfers stand between the surfaces that they join. :attr:`Surfaces.blends` says which sheets are one and
between which two, and :meth:`Surfaces.links` steps over them: a wall that runs into a floor through a fillet is linked
with it as if they met in a corner. The features of :mod:`toporlogy.cad.features` are read from these links."""
from __future__ import annotations

import math
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np

from toporlogy.cad.adjacency import FaceGraph, true_form
from toporlogy.cad.identity import _same_surface
from toporlogy.cad.model import ANALYTIC, CadPart, SurfaceForm
from toporlogy.cad.queries import at_edge, at_face

__all__ = ["Blend", "SheetLink", "Rim", "Sheet", "Surfaces"]

ROUND = ("cylinder", "cone", "sphere", "torus")
CHAMFER = 1.0 / 3.0
"""A plane between two others is called a chamfer when it is narrower than this part of both."""


@dataclass(frozen=True, eq=False)
class Rim:
    """``uses``: edges with their sense, the sheet on the left; ``points``: along it, the first one not repeated;
    ``beyond``: the sheet across each edge; ``kinds``: how the material turns at each edge."""

    uses: tuple[tuple[int, int], ...]
    points: np.ndarray
    beyond: tuple[int, ...]
    kinds: tuple[str, ...]

    @cached_property
    def edges(self) -> frozenset[int]:
        return frozenset(e for e, _ in self.uses)

    def turns(self, origin: np.ndarray, axis: np.ndarray) -> int:
        """How often it goes round the axis, counted against the clock when the axis points at the reader."""
        P = self.points - origin
        x, y = _frame(axis)
        a = np.arctan2(P @ y, P @ x)
        d = np.diff(np.append(a, a[0]))
        return round(float((d - 2 * math.pi * np.round(d / (2 * math.pi))).sum()) / (2 * math.pi))

    def along(self, origin: np.ndarray, axis: np.ndarray) -> tuple[float, float]:
        """Lowest and highest place on the axis."""
        z = (self.points - origin) @ axis
        return float(z.min()), float(z.max())

    def radius(self, origin: np.ndarray, axis: np.ndarray) -> float:
        """Mean distance from the axis."""
        P = self.points - origin
        return float(np.linalg.norm(P - np.outer(P @ axis, axis), axis=1).mean())


@dataclass(frozen=True, eq=False)
class Sheet:
    """``side``: True when the material is on the side of the axis, the centre or the tube (a shaft), False when it is
    outside (a hole), None for planes and free surfaces; ``normal``: of a plane, out of the material; ``outer``: the
    number of the outer rim of a plane."""

    id: int
    faces: tuple[int, ...]
    form: SurfaceForm
    side: bool | None
    normal: np.ndarray | None
    rims: tuple[Rim, ...]
    outer: int | None
    area: float

    @cached_property
    def origin(self) -> np.ndarray:
        return np.asarray(self.form.origin, float)

    @cached_property
    def axis(self) -> np.ndarray:
        return np.asarray(self.form.axis if self.form.axis is not None else (0.0, 0.0, 1.0), float)

    @cached_property
    def points(self) -> np.ndarray:
        """All points of the rims."""
        return np.concatenate([r.points for r in self.rims]) if self.rims else np.empty((0, 3))

    @property
    def kind(self) -> str:
        return self.form.kind


@dataclass(frozen=True)
class Blend:
    """A sheet between two others. ``kind``: "fillet" (in an inner corner), "round" (at an outer edge), "chamfer",
    "corner" (where blends meet); ``size``: the radius, or the width of a chamfer; ``between``: the two sheets;
    ``legs``: how far the corner that it replaces lies beyond its two borders; ``ratio``: of a rounding, the longer leg
    over the narrower neighbour as it would be without the rounding, of a chamfer, its width over that neighbour."""

    kind: str
    size: float
    between: tuple[int, int]
    ratio: float
    legs: tuple[float, float]


@dataclass(frozen=True)
class SheetLink:
    """``to``: the sheet that lies across an edge, blends stepped over; ``kind``: "convex", "concave", "smooth" or
    "mixed"; ``over``: the blend between."""

    to: int
    kind: str
    edge: int
    over: int | None = None


def _frame(a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x = np.cross(a, np.eye(3)[np.abs(a).argmin()])
    x = x / np.linalg.norm(x)
    return x, np.cross(a, x)


class Surfaces:
    """The surfaces of a part. ``sheets``; ``of[face]``: the number of its sheet; ``size``: diagonal of its box;
    ``tolerance``: two places nearer than this are one, mm."""

    def __init__(self, part: CadPart) -> None:
        self.part, self.graph = part, FaceGraph(part)
        lo, hi = part.box
        self.size = float(np.linalg.norm(hi - lo))
        self.tolerance = 1e-6 * self.size
        self.forms = [true_form(part, f.id) for f in part.faces]
        self.of = self._groups()
        self._lines: dict[int, np.ndarray] = {}
        members: dict[int, list[int]] = {}
        for f, s in enumerate(self.of):
            members.setdefault(s, []).append(f)
        self.sheets = tuple(self._sheet(s, tuple(members[s])) for s in range(len(members)))

    # ------------------------------------------------------------------------------------------ building
    def _side(self, face: int) -> bool | None:
        f, form = self.part.faces[face], self.forms[face]
        if f.kind in ANALYTIC or form.kind not in ROUND:
            return f.inside
        at = at_face(self.part, face, np.array([f.centre]))                       # a spline that is a cylinder
        p, n, o = at.point[0], at.normal[0], np.asarray(form.origin, float)
        if form.kind == "sphere":
            return bool(n @ (p - o) > 0)
        a = np.asarray(form.axis, float)
        e = (p - o) - ((p - o) @ a) * a
        if form.kind == "torus":
            return bool(n @ (p - o - (form.radius or 0.0) * e / np.linalg.norm(e)) > 0)
        return bool(n @ e > 0)

    def _groups(self) -> list[int]:
        faces = self.part.faces
        root = list(range(len(faces)))
        sides = [self._side(f.id) for f in faces]

        def find(i: int) -> int:
            while root[i] != i:
                root[i] = root[root[i]]
                i = root[i]
            return i
        for e in self.graph.edges.values():
            a, b = e.faces
            if e.kind == "smooth" and sides[a] is sides[b] and _same_surface(self.forms[a], self.forms[b],
                                                                             self.tolerance):
                root[find(a)] = find(b)
        order: dict[int, int] = {}
        return [order.setdefault(find(i), len(order)) for i in range(len(faces))]

    def line(self, edge: int) -> np.ndarray:
        """Points of an edge from its start to its end; two of a straight one."""
        if edge not in self._lines:
            n = 2 if self.part.edges[edge].form.kind == "line" else 33
            self._lines[edge] = at_edge(self.part, edge, np.linspace(0.0, 1.0, n)).point
        return self._lines[edge]

    def _sheet(self, s: int, faces: tuple[int, ...]) -> Sheet:
        part = self.part
        first = part.faces[faces[0]]
        form = self.forms[faces[0]]
        normal = at_face(part, first.id, np.array([first.centre])).normal[0] if form.kind == "plane" else None
        uses = []
        for f in faces:
            for loop in part.loops(f):
                for e, sense in loop:
                    ends = part.edge_faces[e]
                    if part.edges[e].degenerate or (len(ends) == 2 and self.of[ends[0]] == self.of[ends[1]]):
                        continue
                    uses.append((e, sense, f))
        rims = tuple(self._rim(s, r) for r in self._closed(uses))
        outer = None
        if normal is not None and rims:
            areas = [_area(r.points, normal) for r in rims]
            outer = int(np.argmax(areas))
        return Sheet(s, faces, form, self._side(faces[0]), normal, rims, outer,
                     math.fsum(part.faces[f].area for f in faces))

    def _closed(self, uses: Sequence[tuple[int, int, int]]) -> Iterator[list[tuple[int, int, int]]]:
        """The uses put in order, one closed way after the other."""
        edges = self.part.edges
        start: dict[int | None, list[int]] = {}
        for i, (e, sense, _) in enumerate(uses):
            start.setdefault(edges[e].start if sense > 0 else edges[e].end, []).append(i)
        left = set(range(len(uses)))
        while left:
            i = min(left)
            way: list[tuple[int, int, int]] = []
            while True:
                left.discard(i)
                way.append(uses[i])
                e, sense, _ = uses[i]
                end = edges[e].end if sense > 0 else edges[e].start
                more = [j for j in start.get(end, ()) if j in left]
                if not more:
                    break
                i = more[0]
            yield way

    def _rim(self, s: int, way: Sequence[tuple[int, int, int]]) -> Rim:
        points, beyond, kinds = [], [], []
        for e, sense, f in way:
            P = self.line(e)
            points.append(P[:-1] if sense > 0 else P[:0:-1])
            others = [g for g in self.part.edge_faces[e] if g != f]
            beyond.append(self.of[others[0]] if others else -1)
            got = self.graph.edges.get(e)
            kinds.append(got.kind if got is not None else "open")
        return Rim(tuple((e, sense) for e, sense, _ in way), np.concatenate(points), tuple(beyond), tuple(kinds))

    # ------------------------------------------------------------------------------------------ blends
    @cached_property
    def blends(self) -> dict[int, Blend]:
        """Sheet to what it is, for roundings, chamfers and the corners between them."""
        out: dict[int, Blend] = {}
        for s in self.sheets:
            got = self._rounding(s) if s.kind != "plane" else self._chamfer(s)
            if got is not None:
                out[s.id] = got
        for s in self.sheets:
            if s.id in out or s.kind == "plane":
                continue
            beside = [(k, b) for r in s.rims for k, b in zip(r.kinds, r.beyond, strict=True)]
            if beside and all(k == "smooth" for k, _ in beside) and sum(b in out for _, b in beside) >= 2:
                r = s.form.radius if s.kind == "sphere" else s.form.minor if s.kind == "torus" else None
                near = [out[b] for _, b in beside if b in out]
                out[s.id] = Blend("corner", r if r is not None else near[0].size, (beside[0][1], beside[1][1]), 0.0,
                                  (0.0, 0.0))
        return out

    def _width(self, s: int, edges: Sequence[int]) -> float:
        """How far a sheet reaches from some of its edges."""
        P, Q = self.sheets[s].points, np.concatenate([self._fine(e) for e in edges])
        if not len(P):
            return 0.0
        return float(np.linalg.norm(P[:, None] - Q[None], axis=2).min(axis=1).max())

    def _fine(self, edge: int) -> np.ndarray:
        P = self.line(edge)
        return P if len(P) > 2 else P[0] + np.linspace(0.0, 1.0, 33)[:, None] * (P[1] - P[0])

    def _rounding(self, s: Sheet) -> Blend | None:
        """A surface that runs smoothly into two others on its two long sides."""
        smooth: dict[int, list[int]] = {}
        for r in s.rims:
            for (e, _), b, k in zip(r.uses, r.beyond, r.kinds, strict=True):
                if k == "smooth" and b >= 0:
                    smooth.setdefault(b, []).append(e)
        if len(smooth) < 2 or s.side is None and s.kind in ROUND:
            return None
        radius, convex, across = self._bend(s)
        if radius is None:
            return None
        # the two sides are the smooth neighbours whose edges run along the rounding, not across it
        sides = []
        for b, edges in smooth.items():
            e = max(edges, key=lambda i: self.part.edges[i].length)
            at = at_edge(self.part, e, 0.5)
            if abs(float(at.tangent[0] @ across(at.point[0]))) < 0.1:
                sides.append((b, edges, at.point[0]))
        if len(sides) < 2:
            return None
        sides.sort(key=lambda t: -math.fsum(self.part.edges[e].length for e in t[1]))
        (a, ea, pa), (b, eb, pb) = sides[:2]
        n1 = at_face(self.part, self._face_at(s, ea[0]), pa[None]).normal[0]
        n2 = at_face(self.part, self._face_at(s, eb[0]), pb[None]).normal[0]
        turn = math.atan2(float(np.linalg.norm(np.cross(n1, n2))), float(n1 @ n2))
        if turn > math.pi - 1e-3 or turn < 1e-3:                                   # the round end of a slot or of a bar
            return None
        leg = radius * math.tan(turn / 2)
        ratio = leg / (min(self._width(a, ea), self._width(b, eb)) + leg)
        return Blend("round" if convex else "fillet", radius, (a, b), ratio, (leg, leg))

    def _face_at(self, s: Sheet, edge: int) -> int:
        return next(f for f in self.part.edge_faces[edge] if f in s.faces)

    def _bend(self, s: Sheet) -> tuple[float | None, bool, Any]:
        """Radius of a rounding, whether it is at an outer edge, and its direction across at a point."""
        o, a = s.origin if s.form.origin is not None else np.zeros(3), s.axis
        if s.kind == "cylinder":
            return s.form.radius, bool(s.side), lambda p: _unit(np.cross(a, p - o))
        if s.kind == "torus":
            def tube(p: np.ndarray) -> np.ndarray:
                e = _unit((p - o) - ((p - o) @ a) * a)
                return _unit(np.cross(np.cross(a, e), p - o - (s.form.radius or 0.0) * e))
            return s.form.minor, bool(s.side), tube
        if s.kind in ANALYTIC:
            return None, False, None
        # a free surface: a ball that rolls along two others leaves one curvature that is the same everywhere
        P = np.concatenate([self._fine(e) for r in s.rims for e in r.edges])[::7]
        try:
            at = at_face(self.part, s.faces[0], P[:40])
        except ValueError:                                                         # it runs into a point without normal
            return None, False, None
        big = np.where(np.abs(at.bends[:, 0]) > np.abs(at.bends[:, 1]), at.bends[:, 0], at.bends[:, 1])
        k = float(np.median(big))
        if abs(k) < 1e-12 or float(np.ptp(big)) > 0.02 * abs(k):
            return None, False, None
        which = (np.abs(at.bends[:, 0]) > np.abs(at.bends[:, 1])).astype(int)
        ways = at.ways[np.arange(len(P[:40])), 1 - which]

        def across(p: np.ndarray) -> np.ndarray:
            return np.asarray(ways[int(np.linalg.norm(at.point - p, axis=1).argmin())])
        return 1.0 / abs(k), k > 0, across

    def _chamfer(self, s: Sheet) -> Blend | None:
        """A narrow plane between two others that meet it in blunt outer edges."""
        if s.outer is None or s.normal is None:
            return None
        r = s.rims[s.outer]
        ends: dict[int, list[int]] = {}
        for (e, _), b, k in zip(r.uses, r.beyond, r.kinds, strict=True):
            if k == "convex" and b >= 0 and self.sheets[b].normal is not None and self._straight(e):
                ends.setdefault(b, []).append(e)
        names = sorted(ends)
        best = None
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                na, nb = self.sheets[a].normal, self.sheets[b].normal
                assert na is not None and nb is not None
                fa, fb = _angle(na, s.normal), _angle(nb, s.normal)
                # between the two: the turning adds up, and neither edge is a right angle or sharper
                if abs(fa + fb - _angle(na, nb)) > 1e-6 or max(fa, fb) > math.radians(89.0) or min(fa, fb) < 1e-2:
                    continue
                pa, pb = self.line(ends[a][0]), self.line(ends[b][0])
                t = _unit(pa[-1] - pa[0])
                if float(np.linalg.norm(np.cross(t, _unit(pb[-1] - pb[0])))) > 1e-6:
                    continue
                w = float(np.linalg.norm(np.cross(pb[0] - pa[0], t)))
                ratio = w / max(min(self._width(a, ends[a]), self._width(b, ends[b])), 1e-300)
                whole = math.sin(fa + fb)
                legs = (w * math.sin(fb) / whole, w * math.sin(fa) / whole)
                if ratio < CHAMFER and (best is None or ratio < best.ratio):
                    best = Blend("chamfer", w, (a, b), ratio, legs)
        return best

    def _straight(self, edge: int) -> bool:
        """A line, also one that is written as a spline."""
        if self.part.edges[edge].form.kind == "line":
            return True
        P = self.line(edge)
        t = P[-1] - P[0]
        long = float(np.linalg.norm(t))
        return long > 0.0 and float(np.linalg.norm(np.cross(P - P[0], t / long), axis=1).max()) < 1e-2 * self.tolerance

    # ------------------------------------------------------------------------------------------ links
    def links(self, s: int, rim: int | None = None) -> list[SheetLink]:
        """What lies across the edges of a sheet, or of one of its rims, with blends stepped over."""
        out = []
        rims = self.sheets[s].rims if rim is None else (self.sheets[s].rims[rim],)
        for r in rims:
            for (e, _), b, k in zip(r.uses, r.beyond, r.kinds, strict=True):
                if b < 0:
                    out.append(SheetLink(-1, "open", e))
                    continue
                w = self.blends.get(b)
                if w is None or s in self.blends:
                    out.append(SheetLink(b, k, e))
                elif w.kind != "corner" and s in w.between:
                    far = w.between[0] if w.between[1] == s else w.between[1]
                    out.append(SheetLink(far, "concave" if w.kind == "fillet" else "convex", e, b))
        return out

    def across(self, s: int, rim: int) -> tuple[int, int] | None:
        """The one sheet that lies across a whole rim, and the number of that rim there; None when there are several."""
        r = self.sheets[s].rims[rim]
        beyond = set(r.beyond)
        if len(beyond) != 1 or -1 in beyond:
            return None
        t = beyond.pop()
        return next(((t, k) for k, q in enumerate(self.sheets[t].rims) if q.edges == r.edges), None)

    def about(self, s: int, origin: np.ndarray, axis: np.ndarray) -> str | None:
        """ "turned": the sheet goes round this axis; "flat": a plane across it; None: neither."""
        q = self.sheets[s]
        if q.kind == "plane" and q.normal is not None:
            return "flat" if float(np.linalg.norm(np.cross(q.normal, axis))) < 1e-6 else None
        if q.kind not in ROUND:
            return None
        d = q.origin - origin
        off = float(np.linalg.norm(d - (d @ axis) * axis))
        if off > self.tolerance:
            return None
        return "turned" if q.kind == "sphere" or float(np.linalg.norm(np.cross(q.axis, axis))) < 1e-6 else None

    def round_rims(self, s: int, origin: np.ndarray, axis: np.ndarray) -> list[int]:
        return [k for k, r in enumerate(self.sheets[s].rims) if abs(r.turns(origin, axis)) == 1]


def _unit(v: np.ndarray) -> np.ndarray:
    return np.asarray(v / max(float(np.linalg.norm(v)), 1e-300))


def _angle(a: np.ndarray, b: np.ndarray) -> float:
    return math.atan2(float(np.linalg.norm(np.cross(a, b))), float(a @ b))


def _area(P: np.ndarray, n: np.ndarray) -> float:
    """Of a closed way, positive when it goes round n against the clock."""
    Q = P - P[0]
    return 0.5 * float(np.cross(Q, np.roll(Q, -1, axis=0)).sum(axis=0) @ n)
