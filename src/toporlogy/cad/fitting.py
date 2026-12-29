"""Planes, cylinders, cones, balls and rings through given points with normals, and which of them it is.

:func:`fitted` fits one kind, :func:`recognised` finds the simplest one that all points lie on. Used for spline faces
that are really one of the five (:mod:`toporlogy.cad.adjacency`) and for surfaces of triangles
(:mod:`toporlogy.cad.reconstruct`).

**Start.** The normals give it without a guess. A plane: the mean and the direction of least spread. A ball: the point
nearest to all lines along the normals. A cylinder: the direction across all normals. A cone: its tip lies in every
tangent plane, n·(p - v) = 0, and its axis makes one angle with every normal. A ring, as any surface of revolution: the
normals meet the axis; a line with the direction a and the moment m meets the line through p along n when
a·(p × n) + m·n = 0, which is linear in (a, m) [pottmann_randrup_1998].

**End.** Gauss and Newton on the distances of the points from the surface, by Levenberg's and Marquardt's method, with
the derivatives of the distances by the parameters in closed form (``docs/foundations/prereg/GP_G15b_faster.md``)."""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from toporlogy.cad.model import SurfaceForm
from toporlogy.references import cite

__all__ = ["FittedForm", "distance_to", "fitted", "recognised"]

ORDER = ("plane", "sphere", "cylinder", "cone", "torus")


@dataclass(frozen=True)
class FittedForm:
    """``form``: the surface; ``worst`` and ``rms``: distances of the points from it."""

    form: SurfaceForm
    worst: float
    rms: float


def _unit(v: Any) -> np.ndarray:
    a = np.asarray(v, float)
    return np.asarray(a / max(float(np.linalg.norm(a)), 1e-300))


def _across(a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x = _unit(np.cross(a, np.eye(3)[np.abs(a).argmin()]))
    return x, np.cross(a, x)


def distance_to(form: SurfaceForm, points: Any) -> np.ndarray:
    """Signed distances of points from an analytic surface: positive away from the axis, the centre or the tube, and on
    the side of a plane's normal."""
    P = np.asarray(points, float) - np.asarray(form.origin, float)
    if form.kind == "sphere":
        return np.asarray(np.linalg.norm(P, axis=1) - (form.radius or 0.0))
    a = np.asarray(form.axis, float)
    along = P @ a
    if form.kind == "plane":
        return np.asarray(along)
    rho = np.linalg.norm(P - along[:, None] * a, axis=1)
    if form.kind == "cylinder":
        return np.asarray(rho - (form.radius or 0.0))
    if form.kind == "cone":
        w = form.angle or 0.0
        d = rho * math.cos(w) - along * math.sin(w)
        behind = rho * math.sin(w) + along * math.cos(w) < 0.0                        # nearest point is the tip
        return np.asarray(np.where(behind, np.hypot(rho, along), d))
    if form.kind == "torus":
        return np.asarray(np.hypot(rho - (form.radius or 0.0), along) - (form.minor or 0.0))
    raise ValueError(f"{form.kind} has no formula")


def _tuple(v: np.ndarray) -> tuple[float, float, float]:
    return (float(v[0]), float(v[1]), float(v[2]))


# ------------------------------------------------------------------------------- distances and their derivatives
def _around(X: np.ndarray, o: np.ndarray, a: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """From the point ``o`` of an axis with the direction ``a``: the ways q to the points, how far they go along it
    and away from it, and the direction away."""
    q = X - o
    along = q @ a
    out = q - along[:, None] * a
    rho = np.sqrt((out * out).sum(axis=1))
    return q, along, rho, out / np.maximum(rho, 1e-300)[:, None]


class _Tilt:
    """The direction a + u x + v y at unit length, and its derivatives by u and v."""

    def __init__(self, a: np.ndarray) -> None:
        self.a, (self.x, self.y) = a, _across(a)

    def __call__(self, u: float, v: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        t = self.a + u * self.x + v * self.y
        n = math.sqrt(float(t @ t))
        t = t / n
        return t, (self.x - t * float(t @ self.x)) / n, (self.y - t * float(t @ self.y)) / n


_Distances = Callable[[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]


def _of_ball(p: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    q = X - p[:3]
    n = np.sqrt((q * q).sum(axis=1))
    return n - abs(p[3]), np.c_[-q / np.maximum(n, 1e-300)[:, None], np.full(len(X), -1.0 if p[3] >= 0.0 else 1.0)]


def _of_cylinder(t: _Tilt) -> _Distances:
    def distances(p: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        a, au, av = t(p[0], p[1])
        _, along, rho, e = _around(X, p[2] * t.x + p[3] * t.y, a)
        return rho - abs(p[4]), np.c_[-along * (e @ au), -along * (e @ av), -(e @ t.x), -(e @ t.y),
                                      np.full(len(X), -1.0 if p[4] >= 0.0 else 1.0)]
    return distances


def _of_cone(t: _Tilt) -> _Distances:
    def distances(p: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        a, au, av = t(p[3], p[4])
        q, along, rho, e = _around(X, p[:3], a)
        c, s = math.cos(p[5]), math.sin(p[5])
        turn = -(along * c + rho * s)
        d, J = rho * c - along * s, np.c_[s * a - c * e, turn * (e @ au), turn * (e @ av), turn]
        tip = turn > 0.0                                                                  # nearest point is the tip
        if tip.any():
            d[tip] = np.sqrt((q[tip] * q[tip]).sum(axis=1))
            J[tip] = np.c_[-q[tip] / np.maximum(d[tip], 1e-300)[:, None], np.zeros((int(tip.sum()), 3))]
        return d, J
    return distances


def _of_ring(t: _Tilt) -> _Distances:
    def distances(p: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        a, au, av = t(p[3], p[4])
        _, along, rho, e = _around(X, p[:3], a)
        w = rho - abs(p[5])
        n = np.maximum(np.sqrt(w * w + along * along), 1e-300)
        turn = along * (rho - w) / n
        return n - abs(p[6]), np.c_[-(w[:, None] * e + along[:, None] * a) / n[:, None], turn * (e @ au),
                                    turn * (e @ av), (-1.0 if p[5] >= 0.0 else 1.0) * w / n,
                                    np.full(len(X), -1.0 if p[6] >= 0.0 else 1.0)]
    return distances


def _least(distances: _Distances, start: np.ndarray, X: np.ndarray, scale: float, end: float) -> np.ndarray:
    """The parameters with the least sum of squares; ``end``: the relative change at which it stops."""
    last: list[Any] = [None, None, None]

    def both(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if last[0] is None or not np.array_equal(last[0], p):
            d, J = distances(p, X)
            last[:] = p.copy(), d / scale, J / scale
        return last[1], last[2]
    r = least_squares(lambda p: both(p)[0], start, lambda p: both(p)[1], method="lm" if len(X) >= len(start) else "trf",
                      xtol=end, ftol=end, gtol=end, max_nfev=400 if end < 1e-9 else 60)
    return np.asarray(r.x)


@cite("pottmann_randrup_1998", note="the axis of a surface of revolution from the lines along its normals")
def _axis_of_revolution(P: np.ndarray, N: np.ndarray, scale: float) -> tuple[np.ndarray, np.ndarray]:
    """A point and the direction of the line that all normals meet. ``P`` about its mean."""
    M = np.c_[np.cross(P / scale, N), N]
    _, s, V = np.linalg.svd(M, full_matrices=False)
    # several small values: a cylinder, a ball or a plane, where the axis is not the only line; take the best real one
    best, value = V[-1], math.inf
    for c in np.eye(len(V))[-3:] if s[-2] < 1e-6 * s[0] else np.eye(len(V))[-1:]:
        x = c @ V
        n = float(np.linalg.norm(x[:3]))
        if n > 1e-6 and abs(float(x[:3] @ x[3:])) / n ** 2 < value:
            best, value = x, abs(float(x[:3] @ x[3:])) / n ** 2
    n = float(np.linalg.norm(best[:3]))
    if n < 1e-9:
        raise ValueError("no axis")
    a, m = best[:3] / n, best[3:] / n
    return np.cross(a, m) * scale, a


def _circle(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    A = np.c_[2.0 * x, 2.0 * y, np.ones(len(x))]
    c = np.linalg.lstsq(A, x * x + y * y, rcond=None)[0]
    return float(c[0]), float(c[1]), math.sqrt(max(float(c[2] + c[0] ** 2 + c[1] ** 2), 0.0))


def fitted(kind: str, points: Any, normals: Any, look: bool = False) -> FittedForm:
    """The surface of a kind that is nearest to the points; ``normals``: directions across the surface there, either way
    round. :class:`ValueError` when the points do not fix one (a cylinder through points on a line). ``look``: a few
    digits are enough, for less time."""
    P, N = np.asarray(points, float), np.asarray(normals, float)
    if kind not in ORDER:
        raise ValueError(f"kind: one of {', '.join(ORDER)}")
    if P.ndim != 2 or P.shape[1] != 3 or P.shape != N.shape or len(P) < 6:
        raise ValueError("points and normals: two (n, 3) arrays with n >= 6")
    N = N / np.maximum(np.linalg.norm(N, axis=1, keepdims=True), 1e-300)
    mid = P.mean(axis=0)
    X = P - mid
    scale = max(float(np.abs(X).max()), 1e-300)
    try:
        form = _FIT[kind](X, N, scale, 1e-6 if look else 1e-15)
    except np.linalg.LinAlgError as e:
        raise ValueError(f"these points fix no {kind}") from e
    d = distance_to(form, X)
    o = np.asarray(form.origin, float) + mid
    if form.kind == "cylinder":                                                 # the point of the axis beside the mean
        a = np.asarray(form.axis, float)
        o = o - ((o - mid) @ a) * a
    out = SurfaceForm(kind, _tuple(o), form.axis, form.radius, form.minor, form.angle)
    return FittedForm(out, float(np.abs(d).max()), float(np.sqrt((d * d).mean())))


def _plane(X: np.ndarray, N: np.ndarray, scale: float, end: float) -> SurfaceForm:
    a = np.linalg.svd(X, full_matrices=False)[2][-1]
    return SurfaceForm("plane", (0.0, 0.0, 0.0), _tuple(a * (1.0 if float((N @ a).sum()) >= 0.0 else -1.0)))


def _ball(X: np.ndarray, N: np.ndarray, scale: float, end: float) -> SurfaceForm:
    c = np.linalg.lstsq(np.c_[2.0 * X, np.ones(len(X))], (X * X).sum(1), rcond=None)[0]
    r = math.sqrt(max(float(c[3] + c[:3] @ c[:3]), 0.0))
    if not 0.0 < r < 1e6 * scale:
        raise ValueError("these points fix no sphere")
    p = _least(_of_ball, np.r_[c[:3], r], X, scale, end)
    return SurfaceForm("sphere", _tuple(p[:3]), radius=abs(float(p[3])))


def _cylinder(X: np.ndarray, N: np.ndarray, scale: float, end: float) -> SurfaceForm:
    w, V = np.linalg.eigh(N.T @ N)
    a = V[:, 0]
    if w[1] < 1e-12 * w[2]:
        raise ValueError("these normals fix no cylinder")
    t = _Tilt(a)
    cx, cy, r = _circle(X @ t.x, X @ t.y)
    if not 0.0 < r < 1e6 * scale:
        raise ValueError("these points fix no cylinder")
    p = _least(_of_cylinder(t), np.array([0.0, 0.0, cx, cy, r]), X, scale, end)
    return SurfaceForm("cylinder", _tuple(p[2] * t.x + p[3] * t.y), _tuple(t(p[0], p[1])[0]), abs(float(p[4])))


def _cone(X: np.ndarray, N: np.ndarray, scale: float, end: float) -> SurfaceForm:
    """From two starts, the better one: the tip where the tangent planes meet, and for a narrow strip, whose tangent
    planes say little about it, the cylinder through the points with the slope that their distances have along it."""
    out: list[tuple[float, SurfaceForm]] = []
    for start in (_tip_of_planes, _tapered):
        try:
            tip, a, w = start(X, N, scale)
        except (ValueError, np.linalg.LinAlgError):
            continue
        t = _Tilt(a)
        p = _least(_of_cone(t), np.array([*tip, 0.0, 0.0, w]), X, scale, end)
        form = SurfaceForm("cone", _tuple(p[:3]), _tuple(t(p[3], p[4])[0]), angle=float(p[5]))
        out.append((float(np.abs(distance_to(form, X)).max()), form))
        if out[-1][0] < 1e-9 * scale:
            break
    if not out:
        raise ValueError("these points fix no cone")
    return min(out, key=lambda q: q[0])[1]


def _tip_of_planes(X: np.ndarray, N: np.ndarray, scale: float) -> tuple[np.ndarray, np.ndarray, float]:
    tip = np.linalg.lstsq(N, np.einsum("ij,ij->i", N, X), rcond=None)[0]
    lines = X - tip
    e = lines / np.maximum(np.linalg.norm(lines, axis=1, keepdims=True), 1e-300)
    m = e.mean(axis=0)
    # the lines of the cone make one angle with the axis: their ends lie in a plane
    a = np.linalg.svd(e - m, full_matrices=False)[2][-1]
    a = a if float(m @ a) >= 0.0 else -a
    w = math.acos(min(1.0, max(-1.0, float((e @ a).mean()))))
    if not 1e-6 < w < 0.5 * math.pi - 1e-6 or float(np.linalg.norm(tip)) > 1e5 * scale:
        raise ValueError("these planes meet in no tip")
    return tip, a, w


def _tapered(X: np.ndarray, N: np.ndarray, scale: float) -> tuple[np.ndarray, np.ndarray, float]:
    c = _cylinder(X, N, scale, 1e-6)
    a, r = np.asarray(c.axis, float), float(c.radius or 0.0)
    z = (X - np.asarray(c.origin, float)) @ a
    z0 = float(z.mean())
    slope = float(np.linalg.lstsq(np.c_[z - z0, np.ones(len(z))], distance_to(c, X), rcond=None)[0][0])
    slope = slope if abs(slope) > 1e-3 else 1e-3
    a = a if slope > 0.0 else -a                                                         # from the tip to the wide end
    return np.asarray(c.origin, float) + z0 * np.asarray(c.axis, float) - a * r / abs(slope), a, math.atan(abs(slope))


def _ring(X: np.ndarray, N: np.ndarray, scale: float, end: float) -> SurfaceForm:
    o, a = _axis_of_revolution(X, N, scale)
    along = (X - o) @ a
    rho = np.linalg.norm(X - o - along[:, None] * a, axis=1)
    R, z, r = _circle(rho, along)
    if not (0.0 < r < 1e4 * scale and 0.0 < R < 1e4 * scale):
        raise ValueError("these points fix no ring")
    t = _Tilt(a)
    p = _least(_of_ring(t), np.array([*(o + z * a), 0.0, 0.0, R, r]), X, scale, end)
    return SurfaceForm("torus", _tuple(p[:3]), _tuple(t(p[3], p[4])[0]), abs(float(p[5])), abs(float(p[6])))


_FIT: dict[str, Callable[[np.ndarray, np.ndarray, float, float], SurfaceForm]] = {
    "plane": _plane, "sphere": _ball, "cylinder": _cylinder, "cone": _cone, "torus": _ring}


def recognised(points: Any, normals: Any, tolerance: float) -> FittedForm | None:
    """The first of plane, ball, cylinder, cone and ring that no point is farther from than ``tolerance``; ``None`` when
    there is none. Points on a small piece of a surface fit several; the simplest one is given."""
    if not tolerance > 0.0:
        raise ValueError("tolerance: a positive length")
    P = np.asarray(points, float)
    far = max(1e3 * tolerance, 1e-3 * float(np.abs(P - P.mean(axis=0)).max()))
    for kind in ORDER:
        try:
            if kind != "plane" and fitted(kind, P, normals, look=True).worst > far:
                continue                                          # no last digits for what is far from every point
            f = fitted(kind, P, normals)
        except ValueError:
            continue
        if f.worst <= tolerance:
            return f
    return None
