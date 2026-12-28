"""Rotation of a rigid body: the free motion in closed form, integrators that keep the angular momentum, and the
stability of a spin alone, with internal losses and in a gravity field.

R turns body axes into space axes, Ṙ = R ω̂ with ω in body axes; Π = J ω is the angular momentum about the centre of
mass in body axes and Π̇ = Π × ω + τ. Without a torque R Π and the energy T = ½ ω·J ω do not change. Principal axes are
used inside; inertia tensors of any orientation are accepted.

**Free motion** (:class:`FreeRotation`). The tip of ω runs around the principal axis that is called 3 here: the one of
the largest moment when H² > 2TJ₂, the one of the smallest otherwise. With Jacobi functions of the parameter m, of which
1 − m is carried because it vanishes on the separatrix between the two,

    ω₁ = w₁ cn u,   ω₂ = ± w₂ sn u,   ω₃ = ± w₃ dn u,   u = λt + u₀ ,

and the turn about the angular momentum is a linear part and an elliptic integral of the third kind,

    φ(t) = H t/J₃ + (H/λ)(1/J₁ − 1/J₃) Π(n; am u | m),   n = −J₃(J₂ − J₁)/(J₁(J₃ − J₂)) .

The attitude is therefore known at any time without stepping, which makes it the reference of the integrators.

**Integrators** (:func:`integrate_rotation`). ``"splitting"``: the kinetic energy is the sum of three terms Π_i²/2J_i,
and each of them alone turns the body about one axis at a constant rate. Their symmetric composition is explicit, keeps
R Π to rounding and lets the energy only oscillate; orders 2, 4 and 6. Torques may depend on time and attitude.
``"rkmk"``: a Runge–Kutta method of order 4 on the rotation group for torques that depend on ω too; it keeps R a
rotation, but energy and momentum drift.

**Stability of a spin** about the principal axis i with the rate Ω: small deviations follow s² = −Ω² (J_i − J_j)(J_i −
J_k)/(J_jJ_k). They oscillate about the axes of the largest and the smallest moment and grow about the middle one. A
body that loses energy inside keeps H and moves to the least energy H²/2J₃, so that only the axis of the largest
moment is left [likins_1966].

Limits: rigid; internal losses enter as a verdict and not as a time constant; one gravity centre, circular orbit for the
librations.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.special import elliprf, elliprj

from toporlogy.core.mass_properties import EQUAL, principal_axes
from toporlogy.core.tensor import check_rotation, rotation_from_rotvec
from toporlogy.references import cite

__all__ = ["FreeRotation", "RotationHistory", "SpinVerdict", "integrate_rotation", "spin_verdict",
           "gravity_gradient_torque", "libration_eigenvalues"]

_W6 = (0.784513610477560, 0.235573213359357, -1.17767998417887)
#: weights of the symmetric compositions of the second order step (Suzuki 5 stages, Yoshida 7 stages)
COMPOSITION = {2: (1.0,), 4: (1.0 / (4.0 - 4.0 ** (1.0 / 3.0)),) * 2 + (1.0 - 4.0 / (4.0 - 4.0 ** (1.0 / 3.0)),)
               + (1.0 / (4.0 - 4.0 ** (1.0 / 3.0)),) * 2,
               6: (*_W6, 1.0 - 2.0 * sum(_W6), *_W6[::-1])}


def _jacobi(u: np.ndarray, m1: float) -> np.ndarray:
    """Amplitude am(u | 1 − m1) by the arithmetic–geometric mean. The complementary parameter m1 is the argument: near
    the separatrix it is tiny, and 1 − m would not hold its digits."""
    if m1 <= 0.0:
        return np.asarray(2.0 * np.arctan(np.tanh(0.5 * u)))                  # Gudermannian: sn = tanh, cn = 1/cosh
    a, b = 1.0, math.sqrt(m1)
    ratios: list[float] = []
    while len(ratios) < 12 and (not ratios or abs(ratios[-1]) > 1e-17):
        a, b, c = 0.5 * (a + b), math.sqrt(a * b), 0.5 * (a - b)
        ratios.append(c / a)
    am = 2.0 ** len(ratios) * a * u
    for r in reversed(ratios):
        am = 0.5 * (am + np.arcsin(r * np.sin(am)))
    return np.asarray(am)


def _incomplete(am: np.ndarray, m1: float, n: float | None = None) -> np.ndarray:
    """Incomplete elliptic integral of the first kind, F(am | m) = ∫ dθ/√(1 − m sin²θ), or with ``n`` of the third kind,
    ∫ dθ/((1 − n sin²θ) √(1 − m sin²θ)), for any amplitude; m = 1 − ``m1``."""
    k = np.round(am / math.pi)
    s, c = np.sin(am - k * math.pi), np.cos(am - k * math.pi)
    d = c * c + m1 * s * s                                                  # 1 − m s² without cancellation
    part = s * elliprf(c * c, d, 1.0)
    if n is not None:
        part = part + n / 3.0 * s ** 3 * elliprj(c * c, d, 1.0, 1.0 - n * s * s)
    if m1 <= 0.0:                                                           # half a turn takes for ever
        return np.asarray(part)
    whole = elliprf(0.0, m1, 1.0) + (0.0 if n is None else n / 3.0 * elliprj(0.0, m1, 1.0, 1.0 - n))
    return np.asarray(part + 2.0 * k * whole)


@cite("landau_lifshitz_1976", note="Jacobi functions of the free motion; the attitude is derived in the module notes")
class FreeRotation:
    """Motion of a body with the inertia tensor ``J`` about its centre of mass, without a torque, from the rate ``w0``
    (body axes) and the attitude ``R0`` (default: body axes along space axes) at t = 0."""

    def __init__(self, J: Any, w0: Any, R0: Any = None) -> None:
        p = principal_axes(J)
        if not p.moments[0] > 0.0:
            raise ValueError("a positive definite inertia tensor is required")
        self.R0 = np.eye(3) if R0 is None else check_rotation(R0)
        self.J = np.asarray(J, float)
        w = np.asarray(w0, float).reshape(3)
        self.energy = float(0.5 * w @ self.J @ w)
        self.momentum = float(np.linalg.norm(self.J @ w))
        # axis 3 is the one that ω runs around; half a turn about the middle axis swaps 1 and 3. The differences
        # 2TJ₃ − H² and H² − 2TJ₁ are written as sums of positive terms, so that nothing cancels next to a steady spin.
        A, (a1, a2, a3), v = p.axes, p.moments, p.axes.T @ w
        if a3 * (a3 - a2) * v[2] ** 2 < a1 * (a2 - a1) * v[0] ** 2 or p.groups == ((0,), (1, 2)):
            A = np.column_stack([A[:, 2], A[:, 1], -A[:, 0]])
            a1, a2, a3, v = a3, a2, a1, A.T @ w
        j1, j2, j3 = self._j = (float(a1), float(a2), float(a3))
        self._A, self._w = A, w
        size = self.momentum * float(np.linalg.norm(w))
        self.steady = bool(float(np.linalg.norm(np.cross(self.J @ w, w))) <= 4e-16 * size or p.kind == "spherical")
        if self.steady:
            return
        num = j1 * (j3 - j1) * v[0] ** 2 + j2 * (j3 - j2) * v[1] ** 2
        den = j2 * (j2 - j1) * v[1] ** 2 + j3 * (j3 - j1) * v[2] ** 2
        self._amplitude = (math.sqrt(num / (j1 * (j3 - j1))), math.sqrt(num / (j2 * (j3 - j2))),
                           math.sqrt(den / (j3 * (j3 - j1))))
        self.rate = math.sqrt((j3 - j2) * den / (j1 * j2 * j3))
        # 1 − m, zero on the separatrix between the motions about axis 1 and those about axis 3
        near = j3 * (j3 - j2) * v[2] ** 2 - j1 * (j2 - j1) * v[0] ** 2
        self.m1 = min(max((j3 - j1) * near / ((j3 - j2) * den), 0.0), 1.0)
        s3 = 1.0 if v[2] >= 0.0 else -1.0
        self._sign = (1.0, s3 * math.copysign(1.0, j3 - j2), s3)
        self._am0 = math.atan2(self._sign[1] * v[1] / self._amplitude[1], v[0] / self._amplitude[0])
        self._u0 = float(_incomplete(np.array(self._am0), self.m1))
        self._Q = self.R0 @ A @ self._euler(np.zeros(1))[0].T

    @property
    def period(self) -> float:
        """Time after which ω returns in body axes, 4K(m)/λ; 0 for a steady spin, inf on the separatrix."""
        return 0.0 if self.steady else math.inf if self.m1 == 0.0 else float(4.0 * elliprf(0.0, self.m1, 1.0)
                                                                              / self.rate)

    def _principal_rates(self, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        am = _jacobi(self.rate * t + self._u0, self.m1)
        sn, cn = np.sin(am), np.cos(am)
        dn = np.sqrt(cn * cn + self.m1 * sn * sn)
        a, s = self._amplitude, self._sign
        return np.stack([s[0] * a[0] * cn, s[1] * a[1] * sn, s[2] * a[2] * dn], axis=-1), am

    def _euler(self, t: np.ndarray) -> np.ndarray:
        """(nt, 3, 3) attitude of the axes 1, 2, 3 against axes whose third one lies along the angular momentum."""
        v, am = self._principal_rates(t)
        j1, j2, j3 = self._j
        h, H = v * np.array([j1, j2, j3]) / self.momentum, self.momentum      # the angular momentum in body axes
        n = -j3 * (j2 - j1) / (j1 * (j3 - j2))
        phi = H * t / j3 + H / self.rate * (1.0 / j1 - 1.0 / j3) * (_incomplete(am, self.m1, n)
                                                                    - _incomplete(np.array(self._am0), self.m1, n))
        across = np.hypot(h[..., 0], h[..., 1])
        sp, cp = h[..., 0] / across, h[..., 1] / across                      # R = Rz(φ) Rx(θ) Rz(ψ)
        cf, sf, ct, st, z = np.cos(phi), np.sin(phi), h[..., 2], across, np.zeros_like(phi)
        Z = np.stack([np.stack([cp, -sp, z], -1), np.stack([sp, cp, z], -1), np.stack([z, z, z + 1.0], -1)], -2)
        X = np.stack([np.stack([z + 1.0, z, z], -1), np.stack([z, ct, -st], -1), np.stack([z, st, ct], -1)], -2)
        F = np.stack([np.stack([cf, -sf, z], -1), np.stack([sf, cf, z], -1), np.stack([z, z, z + 1.0], -1)], -2)
        return np.asarray(F @ X @ Z)

    def rates(self, t: Any) -> np.ndarray:
        """ω (nt, 3) in body axes at the times ``t``."""
        s = np.atleast_1d(np.asarray(t, float))
        return np.tile(self._w, (s.size, 1)) if self.steady else np.asarray(self._principal_rates(s)[0] @ self._A.T)

    def attitude(self, t: Any) -> np.ndarray:
        """R (nt, 3, 3) from body to space axes at the times ``t``."""
        s = np.atleast_1d(np.asarray(t, float))
        if self.steady:
            return np.asarray(self.R0 @ rotation_from_rotvec(s[:, None] * self._w))
        return np.asarray(self._Q @ self._euler(s) @ self._A.T)


# ------------------------------------------------------------------------------------------------ integrators
@dataclass(frozen=True)
class RotationHistory:
    """Times ``t`` (nt,), attitudes ``R`` (nt, 3, 3), angular momenta ``momentum`` (nt, 3) in body axes, ``J``."""

    t: np.ndarray
    R: np.ndarray
    momentum: np.ndarray
    J: np.ndarray

    @property
    def rates(self) -> np.ndarray:
        return np.asarray(np.linalg.solve(self.J, self.momentum.T).T)

    @property
    def energy(self) -> np.ndarray:
        return np.asarray(0.5 * np.einsum("ti,ti->t", self.momentum, self.rates))

    @property
    def momentum_in_space(self) -> np.ndarray:
        return np.asarray(np.einsum("tij,tj->ti", self.R, self.momentum))


def _drift(Y: np.ndarray, j: np.ndarray, h: float) -> None:
    """One symmetric step of the three single-axis rotations. ``Y`` (4, 3): the rows of R and Π in principal axes; every
    flow turns two of its columns."""
    for i, s in ((0, 0.5 * h), (1, 0.5 * h), (2, h), (1, 0.5 * h), (0, 0.5 * h)):
        b, k = (i + 1) % 3, (i + 2) % 3
        angle = s * Y[3, i] / j[i]
        c, d = math.cos(angle), math.sin(angle)
        yb, yk = c * Y[:, b] + d * Y[:, k], c * Y[:, k] - d * Y[:, b]
        Y[:, b], Y[:, k] = yb, yk


@cite("yoshida_1990", note="symmetric compositions of the second order step")
def integrate_rotation(J: Any, w0: Any, dt: float, steps: int, R0: Any = None,
                       torque: Callable[..., Any] | None = None, method: str = "splitting", order: int = 4,
                       keep: int = 1) -> RotationHistory:
    """Rotation of a body from ``w0`` (body axes) and ``R0`` with ``steps`` steps of ``dt``; every ``keep``-th state is
    returned. ``torque(t, R)`` in body axes for ``"splitting"`` (``order`` 2, 4 or 6), ``torque(t, R, w)`` for
    ``"rkmk"`` (order 4); module notes."""
    p = principal_axes(J)
    if not p.moments[0] > 0.0:
        raise ValueError("a positive definite inertia tensor is required")
    if method not in ("splitting", "rkmk") or not dt > 0.0 or steps < 1 or keep < 1:
        raise ValueError("method splitting | rkmk, dt > 0, steps >= 1 and keep >= 1 are required")
    if method == "splitting" and order not in COMPOSITION:
        raise ValueError(f"order: one of {sorted(COMPOSITION)}, got {order}")
    Jt = np.asarray(J, float)
    R = np.eye(3) if R0 is None else check_rotation(R0).copy()
    H = Jt @ np.asarray(w0, float).reshape(3)
    out_t, out_R, out_H, A = [0.0], [R], [H], p.axes
    if method == "splitting":
        Y = np.vstack([R @ A, H @ A])
        weights = COMPOSITION[order]
        t = 0.0
        for k in range(1, steps + 1):
            for w in weights:
                h = w * dt
                if torque is None:
                    _drift(Y, p.moments, h)
                else:
                    Y[3] += 0.5 * h * (np.asarray(torque(t, Y[:3] @ A.T), float) @ A)
                    _drift(Y, p.moments, h)
                    Y[3] += 0.5 * h * (np.asarray(torque(t + h, Y[:3] @ A.T), float) @ A)
                t += h
            t = k * dt
            if k % keep == 0:
                out_t.append(t)
                out_R.append(Y[:3] @ A.T)
                out_H.append(A @ Y[3])
    else:
        inv = np.linalg.inv(Jt)

        def slope(t: float, u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            w = inv @ v
            load = np.cross(v, w)
            if torque is not None:
                load = load + np.asarray(torque(t, R @ rotation_from_rotvec(u), w), float)
            c = np.cross(u, w)
            return w + 0.5 * c + np.cross(u, c) / 12.0, load                  # u̇ for R exp(û), to fourth order
        for k in range(1, steps + 1):
            t, zero = (k - 1) * dt, np.zeros(3)
            a1, b1 = slope(t, zero, H)
            a2, b2 = slope(t + 0.5 * dt, 0.5 * dt * a1, H + 0.5 * dt * b1)
            a3, b3 = slope(t + 0.5 * dt, 0.5 * dt * a2, H + 0.5 * dt * b2)
            a4, b4 = slope(t + dt, dt * a3, H + dt * b3)
            H = H + dt / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4)
            R = R @ rotation_from_rotvec(dt / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4))
            if k % keep == 0:
                out_t.append(k * dt)
                out_R.append(R)
                out_H.append(H)
    return RotationHistory(np.array(out_t), np.array(out_R), np.array(out_H), Jt)


# ------------------------------------------------------------------------------------------------ stability
@dataclass(frozen=True)
class SpinVerdict:
    """Spin about a principal axis with the rate 1: ``growth`` > 0 is the rate at which a deviation grows, ``nutation``
    > 0 the frequency (rad per rad of spin) at which it oscillates; both 0 for a neutral spin. ``survives_losses``: the
    spin also stays when the body loses energy inside."""

    growth: float
    nutation: float
    survives_losses: bool

    @property
    def stable(self) -> bool:
        return self.growth == 0.0


def spin_verdict(J: Any, axis: int, rtol: float = EQUAL) -> SpinVerdict:
    """:class:`SpinVerdict` for the principal axis ``axis`` (0 smallest moment, 2 largest). About an axis whose moment
    is repeated the spin is neutral: it drifts to its neighbours without growing exponentially."""
    p = principal_axes(J, rtol)
    if axis not in (0, 1, 2) or not p.moments[0] > 0.0:
        raise ValueError("axis 0, 1 or 2 and a positive definite inertia tensor are required")
    if not any(g == (axis,) for g in p.groups):
        return SpinVerdict(0.0, 0.0, False)
    i = float(p.moments[axis])
    j, k = (float(v) for v in np.delete(p.moments, axis))
    s2 = -(i - j) * (i - k) / (j * k)
    return SpinVerdict(math.sqrt(max(s2, 0.0)), math.sqrt(max(-s2, 0.0)), axis == 2)


@cite("hughes_1986", note="first term of the expansion in body size over distance")
def gravity_gradient_torque(J: Any, position: Any, mu: float) -> np.ndarray:
    """Torque (3,) of a point mass with the gravity parameter ``mu`` at −``position`` from the centre of mass, all in
    body axes: 3 mu/r³ (e × J e) with e = position/r."""
    r = np.asarray(position, float).reshape(3)
    d = float(np.linalg.norm(r))
    if not d > 0.0:
        raise ValueError("position must not be zero")
    e = r / d
    return np.asarray(3.0 * mu / d ** 3 * np.cross(e, np.asarray(J, float) @ e))


@cite("hughes_1986", note="small rotations of a body that keeps one side towards the centre")
def libration_eigenvalues(roll: float, pitch: float, yaw: float) -> np.ndarray:
    """Eigenvalues s (6,) per orbital rate of the small rotations of a rigid body on a circular orbit that turns once
    per orbit: ``roll`` moment about the flight direction, ``pitch`` about the normal of the orbit, ``yaw`` about the
    vertical. The attitude is stable when all are imaginary."""
    if min(roll, pitch, yaw) <= 0.0:
        raise ValueError("positive moments are required")
    g = roll - pitch + yaw                                                  # gyroscopic coupling of roll and yaw
    A = np.zeros((6, 6))
    A[:3, 3:] = np.eye(3)
    A[3, 0], A[3, 5] = -4.0 * (pitch - yaw) / roll, g / roll
    A[4, 1] = -3.0 * (roll - yaw) / pitch
    A[5, 2], A[5, 3] = -(pitch - roll) / yaw, -g / yaw
    return np.asarray(np.linalg.eigvals(A))
