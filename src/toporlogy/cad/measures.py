"""Area, volume, centre and second moments of faces and solids by an integration of our own, with an error that is
measured.

The kernel integrates over a face by a plain Gauss rule or by an adaptive one that also returns an error. On planes,
cylinders, cones, balls and rings that are bordered by lines and circles the plain rule is right to 2e-14. Elsewhere it
is not: a ball of rational splines is wrong by 3.7e-3, cylinders with free edges in files of others by up to 2e-3; the
adaptive rule is wrong by 1.5e-3 on an extruded ellipse while it reports 1.7e-16 (measured, GP_G1). Nothing in the
result shows it. So the plain rule is used where it is right (:func:`plain`), the two are used on splines where they
agree to 1e-9, and every other face is integrated here.

**Method.** With the tangents S_u, S_v the area element with its direction is N = S_u × S_v du dv, turned out of the
material. By the theorem of Gauss, with x from any fixed point,

    V = 1/3 ∮ x·N,   ∫ x_i dV = 1/4 ∮ x_i (x·N),   ∫ x_i x_j dV = 1/5 ∮ x_i x_j (x·N) .

An integral over the region that the edges of a face cut out of the (u, v) plane becomes one along the edges by the
theorem of Green: ∬ f du dv = ∮ F dv with F(u, v) = ∫ f(s, v) ds from a fixed u. Both integrals use the pair of rules of
Gauss with 7 and Kronrod with 15 points on pieces that end at the knots. The difference of the two is the error, which
is far larger than that of the better rule; pieces with too large a difference are halved, along the edges one by one,
across them all together.

**Where an edge lies on its face.** The kernel keeps a curve in (u, v) for it. For a circle in a general position on a
ball, or an ellipse on a cylinder, that is a spline which it has fitted, right to 1e-7 mm, while the curve in space is
exact. Then the line, circle or ellipse in space is put into (u, v) by the formula of the surface
(:class:`_InSpace`); what two balls have in common was 4.4e-9 off with the spline and is right to 1e-15 now (GM5)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.splines import SplineSurface

__all__ = ["FaceIntegrals", "agreed", "face_integrals", "plain", "solid_moments", "splines_on", "spline_surface"]

SIMPLE = ("plane", "cylinder", "cone", "sphere", "torus")

_X, _W = np.polynomial.legendre.leggauss(12)
_X, _W = 0.5 * (_X + 1.0), 0.5 * _W                                       # for toporlogy.cad.step_measures
_HALF = np.array([0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                  0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                  0.586087235467691130294144691258390, 0.405845151377397166906606412076961,
                  0.207784955007898467600689403773245, 0.0])
_WK = np.array([0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                0.204432940075298892414161999234649, 0.209482141084727828012999174891714])
_WG = np.array([0.0, 0.129484966168869693270611432679082, 0.0, 0.279705391489276667901467771423780, 0.0,
                0.381830050505118944950369775488975, 0.0, 0.417959183673469387755102040816327])
_K = 0.5 * (np.r_[-_HALF, _HALF[-2::-1]] + 1.0)                            # the 15 places in 0 to 1, rising
_K15, _G7 = 0.5 * np.r_[_WK, _WK[-2::-1]], 0.5 * np.r_[_WG, _WG[-2::-1]]
MOST_POINTS = 100_000                                                # places of a surface that are evaluated at once
MOST_WORK = 4_000_000
"""Places of a surface that one face may take in all; a tenth of it where the kernel is asked for each one. A face that
is not right by then is given back with the error that it has."""
_PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


@dataclass(frozen=True)
class FaceIntegrals:
    """Integrals over a face with x from ``origin`` and N with the normal of the surface (not yet of the part):
    ``area``, ``area_first`` = ∫ x dA, ``volume`` = 1/3 ∫ x·N, ``first`` = 1/4 ∫ x (x·N), ``second`` = 1/5 ∫ x xᵀ (x·N).
    ``error``: of ``area`` and of ``volume``, from halving the pieces once more."""

    origin: np.ndarray
    area: float
    area_first: np.ndarray
    volume: float
    first: np.ndarray
    second: np.ndarray
    error: tuple[float, float]


def spline_surface(face: Any) -> SplineSurface | None:
    """The B-spline of a face as arrays, in the coordinates of the part; ``None`` when it is none. A periodic one is cut
    open at its first knots."""
    K = occ()
    a = K.BRepAdaptor_Surface(face, False)
    if a.GetType() != K.GeomAbs_SurfaceType.GeomAbs_BSplineSurface:
        return None
    s, T = a.BSpline(), a.Trsf()
    if s.IsUPeriodic() or s.IsVPeriodic():
        s = s.Copy()
        if s.IsUPeriodic():
            s.SetUNotPeriodic()
        if s.IsVPeriodic():
            s.SetVNotPeriodic()
    nu, nv = s.NbUPoles(), s.NbVPoles()
    P = np.empty((nu, nv, 3))
    for i in range(nu):
        for j in range(nv):
            p = s.Pole(i + 1, j + 1).Transformed(T)
            P[i, j] = p.X(), p.Y(), p.Z()
    w = None
    if s.IsURational() or s.IsVRational():
        w = np.array([[s.Weight(i + 1, j + 1) for j in range(nv)] for i in range(nu)])
    ku = np.repeat([s.UKnot(i + 1) for i in range(s.NbUKnots())], [s.UMultiplicity(i + 1) for i in range(s.NbUKnots())])
    kv = np.repeat([s.VKnot(i + 1) for i in range(s.NbVKnots())], [s.VMultiplicity(i + 1) for i in range(s.NbVKnots())])
    return SplineSurface((s.UDegree(), s.VDegree()), ku, kv, P, w)


class _Surface:
    """Points and tangents of any face, by arrays for splines and by the kernel for the rest."""

    def __init__(self, face: Any) -> None:
        K = occ()
        self.spline, self.work = spline_surface(face), 0
        self.kernel = a = K.BRepAdaptor_Surface(face, False)
        self.period = (a.UPeriod() if a.IsUPeriodic() else None, a.VPeriod() if a.IsVPeriodic() else None)
        self.box = tuple(float(v) for v in K.BRepTools.UVBounds_s(face))
        self.kind = str(a.GetType()).rsplit("_", 1)[-1].lower()
        self.frame = _frame(a, self.kind) if self.kind in SIMPLE else None
        smooth = K.GeomAbs_Shape.GeomAbs_CN
        n = a.NbUIntervals(smooth)
        breaks = _reals(n + 1)
        a.UIntervals(breaks, smooth)
        cuts = np.array([breaks.Value(i) for i in range(1, n + 2)])
        lo, hi = self.box[0], self.box[1]
        if self.period[0]:                                      # the knots of every turn, and eight pieces of a turn
            turns = np.arange(np.floor((lo - cuts[-1]) / self.period[0]), np.ceil((hi - cuts[0]) / self.period[0]) + 1)
            cuts = np.concatenate([(cuts[None] + turns[:, None] * self.period[0]).ravel(),
                                   np.arange(lo, hi, self.period[0] / 8.0)])
        elif self.spline is None and self.kind != "plane":
            cuts = np.concatenate([cuts, np.linspace(lo, hi, 5)])
        cuts = np.unique(cuts[(cuts > lo) & (cuts < hi)])
        cuts = cuts[np.diff(cuts, prepend=lo) > 1e-9 * (hi - lo)]
        self.pieces = np.concatenate([[lo], cuts, [hi]])

    @property
    def tired(self) -> bool:
        return self.work > MOST_WORK * (1.0 if self.spline is not None or self.frame is not None else 0.1)

    def halve(self) -> None:
        self.pieces = np.unique(np.concatenate([self.pieces, 0.5 * (self.pieces[1:] + self.pieces[:-1])]))

    @staticmethod
    def _once_round(x: np.ndarray, period: float | None, start: float) -> np.ndarray:
        return x if period is None else start + np.mod(x - start, period)

    def at(self, u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if self.frame is not None:
            return _by_formula(self.kind, self.frame, u, v)
        if self.spline is not None:
            g = self.spline
            return g.at(self._once_round(u, self.period[0], g.knots_u[g.degrees[0]]),
                        self._once_round(v, self.period[1], g.knots_v[g.degrees[1]]))
        K = occ()
        p, a, b = K.gp_Pnt(), K.gp_Vec(), K.gp_Vec()
        out = np.empty((len(u), 9))
        for i, (s, t) in enumerate(zip(u.tolist(), v.tolist(), strict=True)):
            self.kernel.D1(s, t, p, a, b)
            out[i] = p.X(), p.Y(), p.Z(), a.X(), a.Y(), a.Z(), b.X(), b.Y(), b.Z()
        return out[:, :3], out[:, 3:6], out[:, 6:]

    def along(self, u: np.ndarray, v: np.ndarray, origin: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(n, 14): the integrals of the fourteen integrands over s from the lower end of u to ``u`` at ``v``, by the
        better rule, and their difference to those by the other one."""
        lo, hi = self.pieces[:-1], self.pieces[1:].copy()
        hi[-1] = max(hi[-1], float(u.max()))
        a = np.minimum(lo[None], u[:, None])
        b = np.minimum(hi[None], u[:, None])
        a[:, 0] = np.minimum(self.pieces[0], u)                                    # below the first piece: turned back
        sign = np.where(u < self.pieces[0], -1.0, 1.0)
        b[:, 0] = np.where(u < self.pieces[0], self.pieces[0], b[:, 0])
        row, piece = np.nonzero(b - a > 0.0)
        start, width = a[row, piece], (b - a)[row, piece]
        good, other = np.zeros((len(u), 14)), np.zeros((len(u), 14))
        self.work += len(row) * len(_K)
        step = max(1, MOST_POINTS // len(_K))
        for k in range(0, len(row), step):
            r, w = row[k:k + step], width[k:k + step]
            s = (start[k:k + step, None] + w[:, None] * _K).ravel()
            f = _integrands(*self.at(s, np.repeat(v[r], len(_K))), origin).reshape(-1, len(_K), 14)
            np.add.at(good, r, np.einsum("pqk,q,p->pk", f, _K15, w))
            np.add.at(other, r, np.einsum("pqk,q,p->pk", f, _G7, w))
        return good * sign[:, None], (good - other) * sign[:, None]


def _frame(a: Any, kind: str) -> tuple[np.ndarray, tuple[float, ...]]:
    """Origin and three axes (4, 3) of an analytic surface, and its sizes."""
    g = {"plane": a.Plane, "cylinder": a.Cylinder, "cone": a.Cone, "sphere": a.Sphere, "torus": a.Torus}[kind]()
    P = g.Position()
    axes = np.array([[d.X(), d.Y(), d.Z()] for d in (P.Location(), P.XDirection(), P.YDirection(), P.Direction())])
    sizes = {"plane": lambda: (), "cylinder": lambda: (g.Radius(),), "cone": lambda: (g.RefRadius(), g.SemiAngle()),
             "sphere": lambda: (g.Radius(),), "torus": lambda: (g.MajorRadius(), g.MinorRadius())}[kind]()
    return axes, tuple(float(x) for x in sizes)


def _by_formula(kind: str, frame: tuple[np.ndarray, tuple[float, ...]], u: np.ndarray, v: np.ndarray
                ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Points and tangents of the five analytic surfaces in the kernel's coordinates (u, v)."""
    (o, X, Y, Z), size = frame[0], frame[1]
    u, v = u[:, None], v[:, None]
    if kind == "plane":
        return o + u * X + v * Y, np.broadcast_to(X, (len(u), 3)), np.broadcast_to(Y, (len(u), 3))
    e, ring = np.cos(u) * X + np.sin(u) * Y, np.cos(u) * Y - np.sin(u) * X
    if kind == "cylinder":
        return o + size[0] * e + v * Z, size[0] * ring, np.broadcast_to(Z, (len(u), 3))
    if kind == "cone":
        (R, w) = size
        r = R + v * np.sin(w)
        return o + r * e + v * np.cos(w) * Z, r * ring, np.broadcast_to(np.sin(w) * e + np.cos(w) * Z, (len(u), 3))
    R, r = (0.0, size[0]) if kind == "sphere" else size
    c, s = np.cos(v), np.sin(v)
    return o + (R + r * c) * e + r * s * Z, (R + r * c) * ring, r * (c * Z - s * e)


def _places(kind: str, frame: tuple[np.ndarray, tuple[float, ...]], p: np.ndarray, d: np.ndarray
            ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The other way round: (u, v) of points p on an analytic surface, their derivatives for the tangents d, and the
    distance from the axis over the size of the surface; u is not known on the axis."""
    (o, *axes), size = frame
    x, y, z = ((p - o) @ a for a in axes)
    dx, dy, dz = (d @ a for a in axes)
    if kind == "plane":
        return np.stack([x, y], axis=1), np.stack([dx, dy], axis=1), np.ones(len(p))
    r = np.hypot(x, y)
    with np.errstate(divide="ignore", invalid="ignore"):
        u, du, dr = np.arctan2(y, x), (x * dy - y * dx) / r ** 2, (x * dx + y * dy) / r
        if kind == "cylinder":
            v, dv, far = z, dz, np.ones(len(p))
        elif kind == "cone":
            v, dv, far = z / np.cos(size[1]), dz / np.cos(size[1]), r / max(float(r.max(initial=0.0)), 1e-300)
            u = np.where(size[0] + v * np.sin(size[1]) < 0.0, u + np.pi, u)
        else:
            q = r - (size[0] if kind == "torus" else 0.0)
            v, dv, far = np.arctan2(z, q), (q * dz - z * dr) / (q ** 2 + z ** 2), r / size[-1]
    return np.stack([u, v], axis=1), np.stack([du, dv], axis=1), far


class _InSpace:
    """An edge by its line, circle or ellipse in space, p = o + A cos t + B sin t or o + A t, on an analytic surface.
    ``near``: places (t, u, v) of the kernel's spline, which say how many turns u and v have made."""

    def __init__(self, edge: Any, spline: Any, a: float, b: float, kind: str, frame: Any) -> None:
        K = occ()
        c = K.BRepAdaptor_Curve(edge)
        name = str(c.GetType()).rsplit("_", 1)[-1].lower()
        self.kind, self.frame, self.round, self.right = kind, frame, name != "line", False
        if name not in ("line", "circle", "ellipse") or not K.BRep_Tool.SameParameter_s(edge):
            return
        g = {"line": c.Line, "circle": c.Circle, "ellipse": c.Ellipse}[name]()
        P = g.Position()
        ways, sizes = [P.Direction()], [1.0]
        if self.round:
            ways = [P.XDirection(), P.YDirection()]
            sizes = [g.Radius(), g.Radius()] if name == "circle" else [g.MajorRadius(), g.MinorRadius()]
        self.o = np.array([g.Location().X(), g.Location().Y(), g.Location().Z()])
        self.ways = np.array([[w.X() * s, w.Y() * s, w.Z() * s] for w, s in zip(ways, sizes, strict=True)])
        t = np.linspace(a, b, 65)
        q = [spline.Value(x) for x in t.tolist()]
        self.near = np.column_stack([t, [x.X() for x in q], [x.Y() for x in q]])
        p, d = self.space(t)
        off = np.linalg.norm(_by_formula(kind, frame, self.near[:, 1], self.near[:, 2])[0] - p, axis=1).max()
        far = _places(kind, frame, p, d)[2]
        self.right = bool(off <= max(1e-6, 10.0 * K.BRep_Tool.Tolerance_s(edge)) and far.min() > 0.01)

    def space(self, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if not self.round:
            return self.o + t[:, None] * self.ways[0], np.broadcast_to(self.ways[0], (len(t), 3))
        c, s = np.cos(t)[:, None], np.sin(t)[:, None]
        return self.o + c * self.ways[0] + s * self.ways[1], c * self.ways[1] - s * self.ways[0]

    def at(self, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        X, D, _ = _places(self.kind, self.frame, *self.space(t))
        for i in {"plane": (), "torus": (0, 1)}.get(self.kind, (0,)):
            turns = np.interp(t, self.near[:, 0], self.near[:, i + 1]) - X[:, i]
            X[:, i] += 2.0 * np.pi * np.round(turns / (2.0 * np.pi))
        return X, D


def _is_spline(curve: Any) -> bool:
    name = str(curve.GetType()).rsplit("_", 1)[-1].lower()
    return name in ("bsplinecurve", "beziercurve", "offsetcurve", "othercurve")


def splines_on(face: Any) -> bool:
    """Whether the place of an edge on this face is a spline in the plane of its coordinates (module notes)."""
    K = occ()
    face = K.as_face(face)
    walk = K.TopExp_Explorer(face, K.TopAbs_ShapeEnum.TopAbs_EDGE)
    while walk.More():
        if _is_spline(K.BRepAdaptor_Curve2d(K.as_edge(walk.Current()), face)):
            return True
        walk.Next()
    return False


def plain(kind: str, edges: Any) -> bool:
    """Whether the kernel's plain rule can be believed on a face of this kind with edges of these kinds; "fitted" stands
    among them for an edge whose place on the face is a spline (:func:`splines_on`)."""
    return kind in SIMPLE and set(edges) <= {"line", "circle"}


def agreed(kind: str) -> bool:
    """Whether the kernel's two rules can be believed where they agree: they are different rules on splines, while on
    extruded and turned curves both miss the same break in the curve."""
    return kind in ("bspline", "bezier")


def solid_moments(faces: Any, senses: Any, origin: Any, rtol: float = 1e-9
                  ) -> tuple[float, np.ndarray, np.ndarray, float]:
    """Volume, first and second moments about ``origin`` of a closed solid from its faces, and the error of the volume.
    ``senses``: whether the normal of each surface points out of the material (1) or into it (-1)."""
    V, first, second, error = 0.0, np.zeros(3), np.zeros((3, 3)), 0.0
    for f, s in zip(faces, senses, strict=True):
        m = face_integrals(f, origin, rtol)
        V, first, second, error = V + s * m.volume, first + s * m.first, second + s * m.second, error + m.error[1]
    return V, first, second, error


def _reals(n: int) -> Any:
    import importlib
    try:
        return importlib.import_module("OCP.collections").Array1_double(1, n)
    except (ImportError, AttributeError):
        return importlib.import_module("OCP.TColStd").TColStd_Array1OfReal(1, n)


def _integrands(S: np.ndarray, Su: np.ndarray, Sv: np.ndarray, origin: np.ndarray) -> np.ndarray:
    x, N = S - origin, np.cross(Su, Sv)
    dA, h = np.linalg.norm(N, axis=1), np.einsum("ni,ni->n", x, N)
    return np.concatenate([dA[:, None], x * dA[:, None], h[:, None] / 3.0, x * h[:, None] / 4.0,
                           np.stack([x[:, i] * x[:, j] for i, j in _PAIRS], axis=1) * h[:, None] / 5.0], axis=1)


class _Edges:
    """The edges of a face as curves in the (u, v) plane, each with its sense: material on the left."""

    def __init__(self, face: Any, kind: str = "", frame: Any = None) -> None:
        K = occ()
        forward, back = K.TopAbs_Orientation.TopAbs_FORWARD, K.TopAbs_Orientation.TopAbs_REVERSED
        self.curves: list[tuple[Any, bool | _InSpace]] = []
        self.pieces: list[tuple[int, float, float, float]] = []
        f = K.as_face(face.Oriented(forward))
        walk = K.TopExp_Explorer(f, K.TopAbs_ShapeEnum.TopAbs_EDGE)
        while walk.More():
            e = K.as_edge(walk.Current())
            walk.Next()
            if e.Orientation() not in (forward, back):
                continue
            c = K.BRepAdaptor_Curve2d(e, f)
            n = c.NbIntervals(K.GeomAbs_Shape.GeomAbs_CN)
            T = _reals(n + 1)
            c.Intervals(T, K.GeomAbs_Shape.GeomAbs_CN)
            t = [T.Value(i) for i in range(1, n + 2)]
            line: bool | _InSpace = str(c.GetType()).endswith("Line")
            sign = -1.0 if e.Orientation() == back else 1.0
            if frame is not None and _is_spline(c):
                space = _InSpace(e, c, t[0], t[-1], kind, frame)
                if space.right:
                    line, t = space, np.linspace(t[0], t[-1], 5).tolist()
            self.pieces += [(len(self.curves), a, b, sign) for a, b in zip(t, t[1:], strict=False) if b > a]
            self.curves.append((c, line))

    def at(self, k: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(u, v) and their derivatives by t on the curves k."""
        K = occ()
        X, D = np.empty((len(t), 2)), np.empty((len(t), 2))
        p, d = K.gp_Pnt2d(), K.gp_Vec2d()
        for c in np.unique(k):
            at = np.flatnonzero(k == c)
            curve, line = self.curves[c]
            if isinstance(line, _InSpace):
                X[at], D[at] = line.at(t[at])
                continue
            if line:
                curve.D1(float(t[at[0]]), p, d)
                step = np.array([d.X(), d.Y()])
                X[at], D[at] = np.array([p.X(), p.Y()]) + (t[at] - t[at[0]])[:, None] * step, step
                continue
            for i in at.tolist():
                curve.D1(float(t[i]), p, d)
                X[i], D[i] = (p.X(), p.Y()), (d.X(), d.Y())
        return X, D


def face_integrals(face: Any, origin: Any = None, rtol: float = 1e-9, rounds: int = 14) -> FaceIntegrals:
    """The integrals of :class:`FaceIntegrals` over a face of the kernel. Pieces are halved until the two rules differ
    by less than ``rtol`` of the face's area (of the area times its distance from ``origin`` for the volume); the result
    is then right to far more digits. After :data:`MOST_WORK` places it stops wherever it is; ``error`` tells."""
    K = occ()
    face = K.as_face(face)
    s = _Surface(face)
    edges = _Edges(face, s.kind, s.frame)
    if not edges.pieces:
        raise ValueError("a face without edges has no integral")
    if origin is None:
        c = s.kernel.Value(0.5 * (s.box[0] + s.box[1]), 0.5 * (s.box[2] + s.box[3]))
        origin = (c.X(), c.Y(), c.Z())
    o = np.asarray(origin, float)
    reach = max(float(np.abs(np.array(_corners(face)) - o).max()), 1e-300)
    for _ in range(6):
        total, along, across, limit = _round(s, edges, o, rtol, reach, rounds)
        if (across <= limit).all() or s.tired:
            break
        s.halve()
    error = along + across
    second = np.zeros((3, 3))
    for q, (i, j) in enumerate(_PAIRS):
        second[i, j] = second[j, i] = total[8 + q]
    least = 1e-16 * abs(float(total[0]))
    return FaceIntegrals(o, float(total[0]), total[1:4], float(total[4]), total[5:8], second,
                         (float(error[0]) + least, float(error[4]) + least * reach))


def _round(s: _Surface, edges: _Edges, o: np.ndarray, rtol: float, reach: float, rounds: int
           ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The fourteen integrals; the differences of the rules along the edges and across them; what is allowed."""
    n = len(_K)

    def rule(k: np.ndarray, a: np.ndarray, b: np.ndarray, sign: np.ndarray
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        X, D = edges.at(np.repeat(k, n), (a[:, None] + (b - a)[:, None] * _K).ravel())
        F, E = np.zeros((len(X), 14)), np.zeros((len(X), 14))
        use = D[:, 1] != 0.0                                              # along lines of constant v nothing is added
        if use.any():
            F[use], E[use] = (x * D[use, 1:] for x in s.along(X[use, 0], X[use, 1], o))
        P, Q, w = F.reshape(len(k), n, 14), E.reshape(len(k), n, 14), (b - a) * sign
        good = np.einsum("pqk,q,p->pk", P, _K15, w)
        return good, np.abs(good - np.einsum("pqk,q,p->pk", P, _G7, w)), np.abs(np.einsum("pqk,q,p->pk", Q, _K15, w))
    k, a, b, sign = (np.array(v) for v in zip(*edges.pieces, strict=True))
    value, along, across = rule(k, a, b, sign)
    scale = max(abs(float(value[:, 0].sum())), 1e-300)
    limit = rtol * scale * np.array([1.0, *[reach] * 3, reach, *[reach ** 2] * 3, *[reach ** 3] * 6])
    limit = np.maximum(limit, 1e-13 * np.abs(value).sum(axis=0))             # a sliver is a difference of large numbers
    done, error, inner = np.zeros(14), np.zeros(14), np.zeros(14)
    for r in range(rounds + 1):
        good = (along <= limit / 8.0).all(axis=1) | (r == rounds) | s.tired
        done, error, inner = done + value[good].sum(0), error + along[good].sum(0), inner + across[good].sum(0)
        if good.all():
            break
        bad, m = ~good, 0.5 * (a + b)
        k, sign = np.concatenate([k[bad], k[bad]]), np.concatenate([sign[bad], sign[bad]])
        a, b = np.concatenate([a[bad], m[bad]]), np.concatenate([m[bad], b[bad]])
        value, along, across = rule(k, a, b, sign)
    return done, error, inner, limit


def _corners(face: Any) -> list[tuple[float, float, float]]:
    K = occ()
    b = K.Bnd_Box()
    K.BRepBndLib.Add_s(face, b, False)
    if b.IsVoid():
        return [(0.0, 0.0, 0.0)]
    lo, hi = b.CornerMin(), b.CornerMax()
    return [(lo.X(), lo.Y(), lo.Z()), (hi.X(), hi.Y(), hi.Z())]

