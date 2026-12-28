"""Questions to an exact part: is a point in it, what is nearest, which way does a face look, how far apart are two
parts.

Every answer says how it was found (``how``) and how wrong it can be (``error``):

==============  ============================================================================================
``closed_form`` from the formula of a plane, cylinder, cone, ball or ring; the error is rounding
``kernel``      by the kernel's iteration on its surfaces; the error is the tolerance to which they meet
``triangles``   on triangles; the error is their largest distance from the surface
==============  ============================================================================================

**Curvatures** are positive where the material bulges: 1/R on a ball of radius R, 1/R and 0 on a shaft, -1/R and 0 in a
hole. ``normal`` points out of the material."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import ANALYTIC, CadPart, _xyz, cad_part

__all__ = ["AtEdge", "AtFace", "Between", "NearestPoints", "at_edge", "at_face", "between", "common_part",
           "inside_part", "nearest_on"]


def _points(P: Any) -> np.ndarray:
    P = np.atleast_2d(np.asarray(P, float))
    if P.ndim != 2 or P.shape[1] != 3 or not np.isfinite(P).all():
        raise ValueError("points: an (n, 3) array of finite numbers")
    return P


def _tolerance(part: CadPart) -> float:
    """How far the faces of a part may miss each other at their edges."""
    return max([e.tolerance for e in part.edges] + [v.tolerance for v in part.vertices]
               + [f.tolerance for f in part.faces], default=1e-7)


def inside_part(part: CadPart, points: Any, tolerance: float | None = None) -> np.ndarray:
    """1 for points inside a solid of the part, 0 on its surface (within ``tolerance``, that of the part when nothing is
    given), -1 outside."""
    K, P = occ(), _points(points)
    if not part.solids:
        raise ValueError(f"{part.name}: a part without a solid has no inside")
    tol = _tolerance(part) if tolerance is None else float(tolerance)
    lo, hi = part.box
    out = np.full(len(P), -1, np.int8)
    near = np.flatnonzero((np.abs(P - 0.5 * (lo + hi)) <= 0.5 * (hi - lo) + tol).all(axis=1))
    state, on = K.TopAbs_State.TopAbs_IN, K.TopAbs_State.TopAbs_ON
    for solid in part.parts_of_shape["solids"]:
        c = K.BRepClass3d_SolidClassifier(solid)
        for i in near:
            if out[i] < 1:
                c.Perform(K.gp_Pnt(*P[i].tolist()), tol)
                s = c.State()
                out[i] = 1 if s == state else 0 if s == on else out[i]
    return out


@dataclass(frozen=True)
class NearestPoints:
    """``point``: the nearest one of the part; ``distance``: negative inside; ``face``: the number of the face that it
    lies on, -1 when it lies on an edge or in a corner; ``normal``: out of the material there, or from an edge towards
    the asked point."""

    point: np.ndarray
    distance: np.ndarray
    face: np.ndarray
    normal: np.ndarray
    how: str
    error: float


def nearest_on(part: CadPart, points: Any, signed: bool = True) -> NearestPoints:
    """The nearest point of the surface for each of ``points``."""
    K, P = occ(), _points(points)
    support, n = K.BRepExtrema_SupportType.BRepExtrema_IsInFace, len(P)
    Q, d, f, N = np.empty((n, 3)), np.empty(n), np.full(n, -1), np.zeros((n, 3))
    surface = part.shape if not part.solids else _shells(part)
    numbers = {hash(s): i for i, s in enumerate(part.parts_of_shape["faces"])}
    ex = K.BRepExtrema_DistShapeShape()
    ex.LoadS2(surface)
    for i, p in enumerate(P):
        ex.LoadS1(K.BRepBuilderAPI_MakeVertex(K.gp_Pnt(*p.tolist())).Vertex())
        if not ex.Perform() or ex.NbSolution() < 1:
            raise RuntimeError(f"{part.name}: the kernel found no nearest point to {p.tolist()}")
        d[i], Q[i] = ex.Value(), _xyz(ex.PointOnShape2(1))
        k = next((j for j in range(1, ex.NbSolution() + 1) if ex.SupportTypeShape2(j) == support), None)
        if k is not None:
            Q[i] = _xyz(ex.PointOnShape2(k))
            f[i] = numbers.get(hash(ex.SupportOnShape2(k)), -1)
    side = inside_part(part, P) if signed and part.solids else np.full(n, -1)
    for k in np.unique(f[f >= 0]):
        at = f == k
        N[at] = at_face(part, int(k), Q[at]).normal
    edge = f < 0
    N[edge] = (P[edge] - Q[edge]) / np.maximum(d[edge], 1e-300)[:, None] * np.where(side[edge] > 0, -1.0, 1.0)[:, None]
    exact = all(x.kind in ANALYTIC for x in part.faces)
    return NearestPoints(Q, np.where(side > 0, -d, d), f, N, "closed_form" if exact else "kernel", _tolerance(part))


def _shells(part: CadPart) -> Any:
    """The surface of the solids without their inside: the kernel gives the distance 0 for a point in a solid."""
    K = occ()
    out, b = K.TopoDS_Compound(), K.TopoDS_Builder()
    b.MakeCompound(out)
    for s in part.parts_of_shape["shells"]:
        b.Add(out, s)
    return out


@dataclass(frozen=True)
class AtFace:
    """``bends``: the two principal curvatures, the larger first; ``ways``: their directions, (n, 2, 3)."""

    point: np.ndarray
    normal: np.ndarray
    bends: np.ndarray
    ways: np.ndarray
    how: str


def at_face(part: CadPart, face: int | str, points: Any) -> AtFace:
    """Normal and curvatures of the face's surface at the places nearest to ``points``."""
    f = part.face(face)
    P = _points(points)
    return _analytic(f.form, f.sense, f.inside, P) if f.kind in ANALYTIC else _by_kernel(part, f.id, P)


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-300)


def _analytic(form: Any, sense: int, inside: bool | None, P: np.ndarray) -> AtFace:
    o, n = np.asarray(form.origin, float), len(P)
    a = np.asarray(form.axis if form.axis is not None else (0.0, 0.0, 1.0), float)
    bends, ways = np.zeros((n, 2)), np.zeros((n, 2, 3))
    if form.kind == "plane":
        N = np.tile(a * sense, (n, 1))
        x = _unit(np.cross(a, np.eye(3)[np.abs(a).argmin()]))
        ways[:, 0], ways[:, 1] = x, np.cross(a, x)
        return AtFace(P - ((P - o) @ a)[:, None] * a, N, bends, ways, "closed_form")
    s = 1.0 if inside else -1.0
    along = (P - o) @ a
    e = _unit((P - o) - along[:, None] * a)
    ring = np.cross(a, e)
    if form.kind == "cylinder":
        Q, N = o + along[:, None] * a + form.radius * e, e
        k = (1.0 / form.radius, 0.0)
        bends[:], ways[:, 0], ways[:, 1] = k, ring, a
    elif form.kind == "cone":
        c, w = math.cos(form.angle), math.sin(form.angle)
        line = c * a + w * e
        t = np.einsum("ij,ij->i", P - o, line)
        Q, N = o + t[:, None] * line, c * e - w * a
        bends[:, 0], ways[:, 0], ways[:, 1] = c / np.maximum(t * w, 1e-300), ring, line
    elif form.kind == "sphere":
        N = _unit(P - o)
        Q = o + form.radius * N
        x = _unit(np.cross(N, np.eye(3)[np.abs(N).argmin(axis=1)]))
        bends[:], ways[:, 0], ways[:, 1] = 1.0 / form.radius, x, np.cross(N, x)
    else:
        middle = o + form.radius * e
        N = _unit(P - middle)
        Q = middle + form.minor * N
        flat = np.einsum("ij,ij->i", N, e)                          # 1 on the outer rim, -1 on the inner one
        big, small = np.full(n, 1.0 / form.minor), flat / (form.radius + form.minor * flat)
        bends[:, 0], bends[:, 1], ways[:, 0], ways[:, 1] = big, small, _unit(np.cross(ring, N)), ring
    if s < 0.0:
        bends, ways = -bends[:, ::-1], ways[:, ::-1]
    return AtFace(Q, s * N, bends, ways, "closed_form")


def _by_kernel(part: CadPart, face: int, P: np.ndarray) -> AtFace:
    K = occ()
    f = K.as_face(part.parts_of_shape["faces"][face])
    s = K.BRepAdaptor_Surface(f, True)
    find = K.ShapeAnalysis_Surface(K.BRep_Tool.Surface_s(f))
    sense, n = part.faces[face].sense, len(P)
    Q, N, bends, ways = np.empty((n, 3)), np.empty((n, 3)), np.empty((n, 2)), np.empty((n, 2, 3))
    for i, p in enumerate(P):
        uv = find.ValueOfUV(K.gp_Pnt(*p.tolist()), 1e-9)
        g = K.BRepLProp_SLProps(s, uv.X(), uv.Y(), 2, 1e-9)
        if not g.IsNormalDefined() or not g.IsCurvatureDefined():
            raise ValueError(f"{part.name}: face {face} has no normal at {p.tolist()}")
        Q[i], N[i] = _xyz(g.Value()), np.array(_xyz(g.Normal())) * sense
        a, b = K.gp_Dir(0, 0, 1), K.gp_Dir(0, 0, 1)
        g.CurvatureDirections(a, b)
        # the kernel counts a curvature positive when the surface bends towards its own normal
        k = np.array([-g.MaxCurvature(), -g.MinCurvature()]) * sense
        w = np.array([_xyz(a), _xyz(b)])
        order = np.argsort(-k)
        bends[i], ways[i] = k[order], w[order]
    return AtFace(Q, N, bends, ways, "kernel")


@dataclass(frozen=True)
class AtEdge:
    """``tangent``: along the edge from its start to its end; ``bend``: 1/radius."""

    point: np.ndarray
    tangent: np.ndarray
    bend: np.ndarray


def at_edge(part: CadPart, edge: int, share: Any) -> AtEdge:
    """Points of an edge at parts 0 to 1 of its parameter range, with tangents and curvatures."""
    K, e, t = occ(), part.edges[edge], np.atleast_1d(np.asarray(share, float))
    if e.degenerate:
        raise ValueError(f"{part.name}: edge {edge} is a point")
    if ((t < 0.0) | (t > 1.0)).any():
        raise ValueError("share: from 0 (start) to 1 (end)")
    forward = part.parts_of_shape["edges"][edge].Oriented(K.TopAbs_Orientation.TopAbs_FORWARD)
    c = K.BRepAdaptor_Curve(K.as_edge(forward))
    X, T, k = np.empty((len(t), 3)), np.empty((len(t), 3)), np.empty(len(t))
    for i, u in enumerate(e.range[0] + t * (e.range[1] - e.range[0])):
        p, d1, d2 = K.gp_Pnt(), K.gp_Vec(), K.gp_Vec()
        c.D2(float(u), p, d1, d2)
        a, b = np.array(_xyz(d1)), np.array(_xyz(d2))
        X[i], T[i], k[i] = _xyz(p), a / np.linalg.norm(a), np.linalg.norm(np.cross(a, b)) / np.linalg.norm(a) ** 3
    return AtEdge(X, T, k)


@dataclass(frozen=True)
class Between:
    """Two parts beside each other. ``state``: "apart", "touching" (nearer than ``tolerance``, nothing in common) or
    "overlapping"; ``distance``: the smallest one; ``points``: where; ``volume``: what they have in common (mm³)."""

    state: str
    distance: float
    points: tuple[np.ndarray, np.ndarray] | None
    volume: float
    tolerance: float


def between(a: CadPart, b: CadPart, tolerance: float = 1e-6) -> Between:
    """The smallest distance of two parts, or the volume that they have in common."""
    K = occ()
    ex = K.BRepExtrema_DistShapeShape(a.shape, b.shape)
    if not ex.IsDone():
        raise RuntimeError(f"no distance between {a.name} and {b.name}")
    d = ex.Value()
    where = (np.array(_xyz(ex.PointOnShape1(1))), np.array(_xyz(ex.PointOnShape2(1)))) if ex.NbSolution() else None
    if d > tolerance:
        return Between("apart", d, where, 0.0, tolerance)
    common = common_part(a, b) if a.solids and b.solids else None
    volume = common.volume if common is not None else 0.0
    # a film as thick as the tolerance on the smaller surface is no overlap
    if volume > tolerance * min(a.area, b.area):
        return Between("overlapping", 0.0, where, volume, tolerance)
    return Between("touching", d, where, volume, tolerance)


def common_part(a: CadPart, b: CadPart) -> CadPart | None:
    """What two parts have in common; ``None`` when there is no solid in it."""
    op = occ().BRepAlgoAPI_Common(a.shape, b.shape)
    if not op.IsDone():
        raise RuntimeError(f"the kernel could not intersect {a.name} and {b.name}")
    shape = op.Shape()
    out = cad_part(shape, f"{a.name} & {b.name}") if shape is not None and not shape.IsNull() else None
    return out if out is not None and out.solids else None
