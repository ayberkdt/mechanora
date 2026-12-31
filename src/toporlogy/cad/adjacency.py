"""How the faces of a part meet: the angle at every edge, and what each face really is.

:class:`FaceGraph` holds for every edge between two faces the angle of the material there: 90° at the edge of a box,
270° in an inner corner, 180° where a rounding runs into a plane. ``convex`` (below 180°), ``concave`` (above) and
``smooth`` edges are the words from which features are read (:mod:`toporlogy.cad.features`), and what stays the same
when a dimension changes (:mod:`toporlogy.cad.identity`).

**The angle.** n₁ and n₂ are the normals out of the material and t runs along the edge with the first face on its left
as seen from outside. The normals turn by φ = atan2((n₁ × n₂)·t, n₁·n₂) from one face to the other, positive at an outer
edge, and the material fills π - φ. It is taken at three places of the edge; ``low`` and ``high`` are the extremes.

**Hidden forms.** Files often hold a cylinder as a spline. :func:`true_form` fits the five analytic surfaces to points
of such a face and gives the one that is right to ``tolerance``."""
from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass
from functools import cached_property

import numpy as np

from toporlogy.cad.fitting import recognised
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import ANALYTIC, CadPart, SurfaceForm
from toporlogy.cad.queries import _by_kernel, at_edge, at_face
from toporlogy.core.digest import digest

__all__ = ["EdgeAngle", "FaceGraph", "true_form"]

SMOOTH = math.radians(0.5)
"""Normals that differ by less than this at an edge belong to faces that run into each other."""


@dataclass(frozen=True)
class EdgeAngle:
    """``faces``: the two that meet; ``angle``: of the material in the middle of the edge, radians; ``low`` and
    ``high``: the extremes along it; ``kind``: "convex", "concave", "smooth", or "mixed" when it changes on the way."""

    edge: int
    faces: tuple[int, int]
    angle: float
    low: float
    high: float
    kind: str


def _kind(low: float, high: float) -> str:
    if abs(low - math.pi) < SMOOTH and abs(high - math.pi) < SMOOTH:
        return "smooth"
    if high < math.pi + SMOOTH and low < math.pi:
        return "convex"
    if low > math.pi - SMOOTH and high > math.pi:
        return "concave"
    return "mixed"


class FaceGraph:
    """The faces of a part as nodes, the edges between them with their angles."""

    def __init__(self, part: CadPart) -> None:
        self.part = part
        self.edges: dict[int, EdgeAngle] = {}
        where = np.array([0.5, 0.15, 0.85])
        side = {}                                                                 # sense of each edge in each face
        for f in part.faces:
            for loop in part.loops(f.id):
                for e, s in loop:
                    side[f.id, e] = s
        for k, ends in enumerate(part.edge_faces):
            if part.edges[k].degenerate or len(ends) != 2 or ends[0] == ends[1]:
                continue
            a, b = ends
            at = at_edge(part, k, where)
            n1, n2 = at_face(part, a, at.point).normal, at_face(part, b, at.point).normal
            t = at.tangent * side[a, k]
            turn = np.arctan2(np.einsum("ij,ij->i", np.cross(n1, n2), t), np.einsum("ij,ij->i", n1, n2))
            m = math.pi - turn
            self.edges[k] = EdgeAngle(k, (a, b), float(m[0]), float(m.min()), float(m.max()),
                                      _kind(float(m.min()), float(m.max())))

    @cached_property
    def at(self) -> tuple[tuple[EdgeAngle, ...], ...]:
        """The edges of each face."""
        out: list[list[EdgeAngle]] = [[] for _ in self.part.faces]
        for e in self.edges.values():
            for f in e.faces:
                out[f].append(e)
        return tuple(tuple(x) for x in out)

    def between(self, a: int, b: int) -> tuple[EdgeAngle, ...]:
        return tuple(e for e in self.at[a] if b in e.faces and a != b)

    def beside(self, face: int, kind: str | None = None) -> tuple[int, ...]:
        """Neighbours of a face, all or those across edges of one kind."""
        return tuple(sorted({f for e in self.at[face] if kind is None or e.kind == kind for f in e.faces if f != face}))

    def words(self, face: int) -> Counter[tuple[str, str]]:
        """What a face borders on: (kind of the edge, kind of the neighbour) with their numbers."""
        return Counter((e.kind, self.part.faces[e.faces[0] if e.faces[1] == face else e.faces[1]].kind)
                       for e in self.at[face])


def true_form(part: CadPart, face: int, tolerance: float | None = None, points: int = 200) -> SurfaceForm:
    """The analytic surface of a face, also of a spline that is one to ``tolerance`` (mm; a millionth of the root of the
    face's area when nothing is given); the form as it stands in the file when there is none."""
    f = part.faces[face]
    if f.kind in ANALYTIC:
        return f.form
    P = _places(part, face, points)
    if len(P) < 12:
        return f.form
    got = _seen_before(P, _by_kernel(part, face, P).normal, tolerance or 1e-6 * math.sqrt(f.area))
    return f.form if got is None else got


_SEEN: dict[str, SurfaceForm | None] = {}


def _seen_before(P: np.ndarray, N: np.ndarray, tolerance: float) -> SurfaceForm | None:
    """The answer for the same points again without a second fit: the features, the walls and the repair of a part ask
    for the same faces."""
    key = digest(P, N, tolerance, length=32)
    if key not in _SEEN:
        if len(_SEEN) > 20_000:
            _SEEN.clear()
        got = recognised(P, N, tolerance)
        _SEEN[key] = None if got is None else got.form
    return _SEEN[key]


def _places(part: CadPart, face: int, n: int) -> np.ndarray:
    """Points on a face, spread over its coordinates; those outside its borders are left out."""
    K, f = occ(), part.faces[face]
    raw = K.as_face(part.parts_of_shape["faces"][face])
    s, inside = K.BRepAdaptor_Surface(raw, True), K.BRepClass_FaceClassifier()
    k = max(4, round(math.sqrt(1.5 * n)))
    u0, u1, v0, v1 = f.uv
    out = []
    for i in range(k):
        for j in range(k):
            u, v = u0 + (i + 0.5) / k * (u1 - u0), v0 + (j + 0.5) / k * (v1 - v0)
            inside.Perform(raw, K.gp_Pnt2d(u, v), 1e-9)
            if inside.State() == K.TopAbs_State.TopAbs_IN:
                p = s.Value(u, v)
                out.append((p.X(), p.Y(), p.Z()))
    return np.array(out).reshape(-1, 3)
