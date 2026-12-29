"""Structures that give way in a stream of air: divergence, flutter, and what a gust does.

**Equations.** For a few motions q of a structure (the plunge and the turn of an airfoil, the natural modes of a wing)

    M q̈ + C q̇ + K q = ½ρU² A(s) q ,        s = p b/U ,   q ~ e^{pt} ,

A(s): forces of the air on the motions per dynamic pressure, b: the length (half the chord) by which the reduced
variable is made. In a harmonic motion s = ik with the reduced frequency k = ωb/U. The air lags behind, so A is no
polynomial, and the eigenvalue p stands in it as well.

**Divergence** (:meth:`Aeroelastic.divergence`): the lowest dynamic pressure with K x = q̂ A(0) x. The structure turns
and is not brought back.

**Flutter.** A sum of decays (:class:`RationalAir`) turns the equations into ẋ = 𝒜 x with one more state for each decay.
Its eigenvalues are all motions at once, none is missed; each is then improved on the equation with the exact A until
its residual is at rounding (:meth:`Aeroelastic.roots`). How many of them grow holds for the exact A too, when on the
whole imaginary axis

    |det(Z(iω) Z_N(iω)⁻¹) − 1| < 1 ,        Z = p² M + p C + K − ½ρU² A ,   Z_N: with the decays

(Rouché: the two have the same number of zeros on the right of the axis). ``margin`` is the largest value found on a
grid that is fine where a motion is weakly damped; from 1 on the count is not claimed. :meth:`Aeroelastic.flutter` looks
at given speeds, halves the interval where the number changes, and solves for speed and frequency at the edge with the
exact A. It says at which speeds it looked. A hump that rises and falls between two of them is not seen.

**Branches** (:meth:`Aeroelastic.follow`): a motion is followed from speed to speed by Newton's method from its last
eigenvalue and shape, with smaller steps where the shape changes, so its name stays with it. The one that begins to
grow is known by its frequency at the lowest speed, not by a place in a sorted list.

**What a change of the structure does** (:meth:`Aeroelastic.change`). At the edge Z(iω) x = 0 and yᴴ Z(iω) = 0. For
small changes yᴴ (∂Z/∂U dU + ∂Z/∂ω dω + dK + iω dC − ω² dM) x = 0, one complex equation for the two real numbers dU and
dω; so dU = Re κ yᴴ (dK + iω dC − ω² dM) x with one κ for all changes. Where two motions meet without damping there is
no κ, and it is refused.

**Gusts** (:meth:`Aeroelastic.response`): a vertical speed w(t) that all of the airfoil meets one after the other, and
forces of any course. The states are carried over each step by the exponential of the matrix, exact for inputs that are
straight between the times given. :meth:`Aeroelastic.gain` is the answer to a gust that varies as a sine with the exact
functions, :meth:`Aeroelastic.rms` the one to turbulence with a given spectrum.

**An airfoil on two springs** (:class:`TypicalSection`): h positive down, θ positive nose up about the elastic axis,
which lies a·b behind the middle of the chord; S > 0 when the centre of mass lies behind the axis. All per length of
span. The forces are Theodorsen's for a flat plate in a stream that cannot be compressed, with a lift curve slope of
choice in the part that comes from circulation, or the steady ones, which know no lag and no damping.

Small motions, flow that follows the airfoil. No stall, no shock waves, no wind-tunnel test is compared. Checks:
``docs/foundations/prereg/FD_E01_section.md``, changes of the edge ``FD_E07_wings_as_a_design.md``.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np
import scipy.linalg as sla

from toporlogy.core.unsteady_airfoil import LagTerms, kussner_lags, sears, theodorsen, wagner_lags
from toporlogy.references import cite

__all__ = ["Aeroelastic", "Critical", "EdgeChange", "FlutterReport", "FollowedMotions", "GustResponse", "Motions",
           "PlateAir", "RationalAir", "TypicalSection"]

_GROWS = 1e-7                                  # a motion grows when Re p > this |p|: below, rounding of a double root


@dataclass(frozen=True, eq=False)
class RationalAir:
    """A(s) ≈ ``A0`` + s ``A1`` + s² ``A2`` + Σ_j ``E``[:, j] (``F0``[j] + s ``F1``[j]) / (s + ``rates``[j]) with
    (n, n) matrices, ``E`` (n, N), ``F0`` and ``F1`` (N, n)."""

    A0: np.ndarray
    A1: np.ndarray
    A2: np.ndarray
    E: np.ndarray
    F0: np.ndarray
    F1: np.ndarray
    rates: np.ndarray

    def __call__(self, s: complex) -> np.ndarray:
        return np.asarray(self.A0 + s * self.A1 + s * s * self.A2 + (self.E / (s + self.rates)) @ (
            self.F0 + s * self.F1))

    @staticmethod
    @cite("roger_1977", note="the form with one lag of every motion for each rate; the fit is written here")
    def fit(k: Sequence[float] | np.ndarray, A: np.ndarray, rates: Sequence[float] | np.ndarray) -> RationalAir:
        """Least squares through the matrices ``A`` (len(k), n, n) at the reduced frequencies ``k``; k = 0 has to be
        among them and is met exactly. ``rates`` > 0: the decays. Of many decays some do nearly the same between the
        given frequencies; their factors are held down by a hundredth of the size of the terms, or they would grow
        against each other and swing between the points. :meth:`off` tells how good it is."""
        kk, B, x = np.asarray(k, float), np.asarray(A, complex), np.asarray(rates, float)
        n = B.shape[1]
        if B.shape != (len(kk), n, n) or not (x > 0.0).all():
            raise ValueError("fit: one (n, n) matrix for each reduced frequency, and rates > 0, are required")
        zero = np.flatnonzero(kk == 0.0)
        if len(zero) != 1:
            raise ValueError("fit: the reduced frequency 0 is required once")
        A0, s = B[zero[0]].real, 1j * kk[kk > 0.0]
        basis = np.column_stack([s, s * s, *(s / (s + r) for r in x)])                             # all vanish at s = 0
        right = (B[kk > 0.0] - A0).reshape(len(s), -1)
        size = np.sqrt(np.mean(np.abs(basis) ** 2, axis=0))
        rows = np.vstack([basis.real, basis.imag]) / size
        hold = 0.01 * math.sqrt(len(rows)) * np.eye(len(size))
        c, *_ = np.linalg.lstsq(np.vstack([rows, hold]),
                                np.vstack([right.real, right.imag, np.zeros((len(size), n * n))]), rcond=None)
        D = (c / size[:, None]).reshape(len(x) + 2, n, n)
        N = len(x)
        return RationalAir(A0, D[0], D[1], np.concatenate([d for d in D[2:]], axis=1) if N else np.zeros((n, 0)),
                           np.zeros((N * n, n)), np.tile(np.eye(n), (N, 1)), np.repeat(x, n))


    def off(self, k: Sequence[float] | np.ndarray, A: np.ndarray) -> float:
        """Largest difference to the matrices ``A`` at the reduced frequencies ``k`` over the largest number in them."""
        B = np.asarray(A)
        return max(float(np.abs(self(1j * float(q)) - a).max()) for q, a in zip(np.asarray(k, float), B, strict=True)
                   ) / float(np.abs(B).max())


@dataclass(frozen=True, eq=False)
class Motions:
    """All motions e^{pt} at one ``speed``: ``p`` (k,) with Im p ≥ 0, growing ones first in each frequency, ``shapes``
    (n, k), the scaled ``residual`` of the exact equation, how many of all eigenvalues ``grow`` (a pair counts twice),
    and the ``margin`` of this count (module notes): it holds below 1. Infinite: the sum of decays has another
    number."""

    speed: float
    p: np.ndarray
    shapes: np.ndarray
    residual: np.ndarray
    grow: int
    margin: float

    @property
    def certain(self) -> bool:
        return self.margin < 1.0

    @property
    def damping(self) -> np.ndarray:
        """−Re p/|p|: a positive one falls."""
        return np.asarray(-self.p.real / np.maximum(np.abs(self.p), 1e-300))


@dataclass(frozen=True, eq=False)
class Critical:
    """A speed at which a motion neither grows nor falls: ``kind`` flutter or divergence, ``omega`` [rad/time],
    ``shape`` (n,), whether it ``begins`` or ends there, the ``bracket`` of speeds with the number of growing
    eigenvalues in ``counts``, and the scaled ``residual`` of the exact equation (nan: from the bracket alone)."""

    speed: float
    omega: float
    k: float
    kind: str
    shape: np.ndarray
    begins: bool
    bracket: tuple[float, float]
    counts: tuple[int, int]
    residual: float


@dataclass(frozen=True, eq=False)
class EdgeChange:
    """An edge at ``speed`` and ``omega`` with its vectors ``right`` (n,) and ``left`` (n,), and the ``factor`` κ of the
    module notes; ``residual``: ‖Z x‖ over the size of its terms; ``stiff``: what K stands there with, 1 + ig in a
    structure with the loss factor g."""

    speed: float
    omega: float
    right: np.ndarray
    left: np.ndarray
    factor: complex
    residual: float
    stiff: complex = 1.0

    def change(self, dK: Any = None, dM: Any = None, dC: Any = None) -> float:
        """The change of the speed for small changes of the stiffness, the mass and the damping."""
        out = 0.0 + 0.0j
        for c, d in ((self.stiff, dK), (-self.omega ** 2, dM), (1j * self.omega, dC)):
            if d is not None:
                out += c * complex(self.left.conj() @ (d @ self.right))
        return float(np.real(self.factor * out))


def edge_factor(by_speed: complex, by_omega: complex, omega: float) -> complex:
    """κ from yᴴ ∂Z/∂U x and yᴴ ∂Z/∂ω x (module notes); without a frequency only the first one counts."""
    if omega == 0.0:
        return complex(-1.0 / by_speed)
    D = (by_speed * np.conj(by_omega)).imag
    if abs(D) <= 1e-9 * abs(by_speed) * abs(by_omega):
        raise ValueError("two motions meet here without damping: the speed has no derivative")
    return complex(1j * np.conj(by_omega) / D)


@dataclass(frozen=True, eq=False)
class FlutterReport:
    """The ``points`` where the number of growing motions changes between the ``speeds`` looked at, ``counts`` there,
    and ``unsure``: the speeds whose count is not claimed."""

    points: list[Critical]
    speeds: np.ndarray
    counts: np.ndarray
    unsure: np.ndarray

    @property
    def first(self) -> Critical | None:
        """The lowest one found."""
        return self.points[0] if self.points else None

    def text(self) -> str:
        """In words, with the speeds that were looked at."""
        at = (f"{len(self.speeds)} speeds from {self.speeds[0]:g} to {self.speeds[-1]:g} were looked at, at most "
              f"{np.diff(self.speeds).max():g} apart")
        out = [at + ("; no motion grows at any of them" if not self.points and not self.counts.any() else "")]
        for c in self.points:
            out.append(f"{c.kind} {'begins' if c.begins else 'ends'} at {c.speed:.6g}" + (
                f" with {c.omega:.6g} rad per time (reduced frequency {c.k:.4g})" if c.kind == "flutter" else ""))
        if len(self.unsure):
            out.append(f"the count is not sure at {', '.join(f'{u:g}' for u in self.unsure)}")
        return "; ".join(out)


@dataclass(frozen=True, eq=False)
class FollowedMotions:
    """``p`` (speeds, branches) of motions that were followed from the lowest of the ``speeds``, where they are sorted
    by frequency; nan behind a place where one could not be followed further, ``ends`` says why."""

    speeds: np.ndarray
    p: np.ndarray
    ends: list[str]


@dataclass(frozen=True, eq=False)
class GustResponse:
    """``q``, ``velocity``, ``acceleration`` and ``air``, the forces of the air (times, n), at the times ``t``;
    ``energy`` (times, 3): in the structure, work of the air and of other forces, taken by the dampers."""

    t: np.ndarray
    q: np.ndarray
    velocity: np.ndarray
    acceleration: np.ndarray
    air: np.ndarray
    energy: np.ndarray


class Aeroelastic:
    """A structure with ``M``, ``K``, ``C`` (n, n) in a stream; ``air`` gives A(s), ``lags`` its sum of decays, ``b``
    the length of the reduced frequency (module notes). ``gust``: (vector (n,), lags): forces ½ρU² · vector · w/U behind
    the front of a gust, and ``gust_exact(s)`` the exact function for the lags."""

    def __init__(self, M: Any, K: Any, air: Callable[[complex], np.ndarray], lags: RationalAir, b: float,
                 C: Any = None, gust: tuple[np.ndarray, LagTerms] | None = None,
                 gust_exact: Callable[[Any], np.ndarray] | None = None) -> None:
        self.M, self.K = np.atleast_2d(np.asarray(M, float)), np.atleast_2d(np.asarray(K, float))
        self.n = len(self.M)
        self.C = np.zeros((self.n, self.n)) if C is None else np.atleast_2d(np.asarray(C, float))
        for name, A in (("M", self.M), ("K", self.K), ("C", self.C)):
            if A.shape != (self.n, self.n) or not np.isfinite(A).all():
                raise ValueError(f"{name}: a finite ({self.n}, {self.n}) matrix is required")
        if np.linalg.eigvalsh(0.5 * (self.M + self.M.T))[0] <= 0.0:
            raise ValueError("the mass matrix is not positive: the centre of mass and the inertia do not fit together")
        if not b > 0.0:
            raise ValueError("b > 0 is required")
        self.air, self.lags, self.b, self.gust, self.gust_exact = air, lags, float(b), gust, gust_exact
        self.shapes: np.ndarray | None = None                       # of the motions on the unknowns of a structure
        self.fit_error = 0.0                                        # of ``lags`` at the given reduced frequencies

    # ------------------------------------------------------------------ the equation
    def matrix(self, p: complex, U: float, rho: float) -> np.ndarray:
        """Z(p) = p² M + p C + K − ½ρU² A(p b/U)."""
        return np.asarray(p * p * self.M + p * self.C + self.K - 0.5 * rho * U * U * self.air(p * self.b / U))

    def _scale(self, p: complex, U: float, rho: float) -> float:
        return float(abs(p) ** 2 * np.linalg.norm(self.M) + abs(p) * np.linalg.norm(self.C) + np.linalg.norm(self.K)
                     + 0.5 * rho * U * U * np.linalg.norm(self.air(p * self.b / U)))

    def states(self, U: float, rho: float) -> np.ndarray:
        """𝒜 of ẋ = 𝒜 x for x = (q, q̇, one state for every decay)."""
        L, n, q = self.lags, self.n, 0.5 * rho * U * U
        N, r = len(L.rates), U / self.b
        mass = np.linalg.inv(self.M - q / r ** 2 * L.A2)
        A = np.zeros((2 * n + N, 2 * n + N))
        A[:n, n:2 * n] = np.eye(n)
        A[n:2 * n, :n] = -mass @ (self.K - q * L.A0)
        A[n:2 * n, n:2 * n] = -mass @ (self.C - q / r * L.A1)
        A[n:2 * n, 2 * n:] = q * mass @ L.E
        A[2 * n:, :n], A[2 * n:, n:2 * n], A[2 * n:, 2 * n:] = r * L.F0, L.F1, -r * np.diag(L.rates)
        return A

    # ------------------------------------------------------------------ divergence
    def divergence(self, rho: float) -> tuple[np.ndarray, np.ndarray]:
        """Speeds of static divergence, ascending, and the shapes (n, k); none: empty."""
        mu, X = sla.eig(np.real(self.air(0.0)), self.K)
        on = (np.abs(mu.imag) <= 1e-9 * np.abs(mu).max(initial=0.0)) & (mu.real > 1e-14 * np.abs(mu).max(initial=0.0))
        q = 1.0 / mu.real[on]
        i = np.argsort(q)
        return np.sqrt(2.0 * q[i] / rho), np.real(X[:, on][:, i])

    # ------------------------------------------------------------------ motions at one speed
    def _improve(self, p: complex, x: np.ndarray, U: float, rho: float) -> tuple[complex, np.ndarray, float]:
        """Newton's method for Z(p) x = 0 with the exact A."""
        x = np.asarray(x / np.linalg.norm(x), complex)
        c = x.conj()
        best = (p, x, math.inf)
        for _ in range(12):
            Z = self.matrix(p, U, rho)
            rest = float(np.linalg.norm(Z @ x) / (self._scale(p, U, rho) * np.linalg.norm(x)))
            if rest < best[2]:
                best = (p, x, rest)
            if rest < 1e-16 or not np.isfinite(rest):
                break
            h = 1e-6 * max(abs(p), 1e-3 * U / self.b)
            try:
                dZ = (self.matrix(p + 1j * h, U, rho) - self.matrix(p - 1j * h, U, rho)) / (2j * h)
                J = np.block([[Z, (dZ @ x)[:, None]], [c[None, :], np.zeros((1, 1))]])
                d = np.linalg.solve(J, -np.append(Z @ x, c @ x - 1.0))
            except (np.linalg.LinAlgError, ValueError):                                # a double root, or on the cut
                break
            x, p = x + d[:-1], p + complex(d[-1])
        return best

    def roots(self, U: float, rho: float) -> Motions:
        """All motions at the speed ``U`` that swing or grow, and how many grow (module notes)."""
        if not (U > 0.0 and rho >= 0.0):
            raise ValueError("a speed > 0 and a density >= 0 are required")
        lam, X = np.linalg.eig(self.states(U, rho))
        size = float(np.abs(lam).max())

        def growing(p: np.ndarray) -> np.ndarray:
            return np.asarray(p.real > _GROWS * np.maximum(np.abs(p), 1e-9 * size))
        keep = (lam.imag > 1e-9 * np.maximum(np.abs(lam), 1e-9 * size)) | (
            (np.abs(lam.imag) <= 1e-9 * np.maximum(np.abs(lam), 1e-9 * size)) & (lam.real > 1e-9 * size))
        out = []
        for p, x in zip(lam[keep], X[:self.n, keep].T, strict=True):
            r = self._improve(complex(p), x, U, rho)
            near = abs(r[0] - p) <= 0.05 * abs(p) + 1e-9 * size                   # else Newton went to another motion
            out.append(r if near else (complex(p), x / np.linalg.norm(x), self._rest(complex(p), x, U, rho)))
        out.sort(key=lambda r: (r[0].imag, -r[0].real))
        p = np.array([r[0] for r in out], complex)
        S = np.array([r[1] for r in out], complex).reshape(len(out), self.n).T
        grow = int((growing(p) * np.where(p.imag > 1e-9 * np.maximum(np.abs(p), 1e-9 * size), 2, 1)).sum())
        margin = self._margin(lam, U, rho) if grow == int(growing(lam).sum()) else math.inf
        return Motions(float(U), p, S, np.array([r[2] for r in out]), grow, margin)

    def _rest(self, p: complex, x: np.ndarray, U: float, rho: float) -> float:
        return float(np.linalg.norm(self.matrix(p, U, rho) @ x) / (self._scale(p, U, rho) * np.linalg.norm(x)))

    def _margin(self, lam: np.ndarray, U: float, rho: float) -> float:
        """Largest |det(Z Z_N⁻¹) − 1| on the imaginary axis."""
        if self.air is self.lags:
            return 0.0
        r = U / self.b
        top = 30.0 * max(float(np.abs(lam[lam.imag != 0.0]).max(initial=0.0)), r)
        w = [np.array([0.0]), np.geomspace(1e-4 * r, top, 160)]
        for p in lam[lam.imag > 0.0]:
            w.append(p.imag + max(abs(p.real), 1e-6 * abs(p)) * np.array([-10, -3, -1, -0.3, 0, 0.3, 1, 3, 10]))
        q, worst = 0.5 * rho * U * U, 0.0
        for x in np.unique(np.maximum(np.concatenate(w), 0.0)):
            s = 1j * x / r
            base = -x * x * self.M + 1j * x * self.C + self.K
            Z, ZN = base - q * self.air(s), base - q * self.lags(s)
            try:
                worst = max(worst, float(abs(np.linalg.det(np.linalg.solve(ZN, Z)) - 1.0)))
            except np.linalg.LinAlgError:
                return math.inf
        return worst

    # ------------------------------------------------------------------ over the speed
    def flutter(self, rho: float, speeds: Sequence[float] | np.ndarray) -> FlutterReport:
        """Where motions begin or cease to grow between the ``speeds`` (module notes)."""
        U = np.unique(np.asarray(speeds, float))
        if len(U) < 2 or U[0] <= 0.0:
            raise ValueError("flutter: at least two speeds > 0 are required")
        seen = [self.roots(float(u), rho) for u in U]
        points: list[Critical] = []
        for lo, hi in zip(seen[:-1], seen[1:], strict=True):
            stack = [(lo, hi)]
            while stack:                                          # every change in the interval, one after the other
                a, b = stack.pop()
                if a.grow == b.grow:
                    continue
                while b.speed / a.speed - 1.0 > 1e-3:
                    m = self.roots(0.5 * (a.speed + b.speed), rho)
                    if m.grow != a.grow and m.grow != b.grow:
                        stack.append((m, b))
                    a, b = (a, m) if m.grow != a.grow else (m, b)
                points.append(self._edge(a, b, rho))
        points.sort(key=lambda c: c.speed)
        return FlutterReport(points, U, np.array([m.grow for m in seen]), np.array([m.speed for m in seen
                                                                                    if not m.certain]))

    def _edge(self, a: Motions, b: Motions, rho: float) -> Critical:
        """Speed and frequency at which the motion between ``a`` and ``b`` neither grows nor falls."""
        begins = b.grow > a.grow
        at = b if begins else a
        g = at.p.real / np.maximum(np.abs(at.p), 1e-300)
        on = np.flatnonzero(g > _GROWS)
        i = on[np.argmin(g[on])] if len(on) else int(np.argmax(g))
        p, x = at.p[i], at.shapes[:, i]
        bracket, counts = (a.speed, b.speed), (a.grow, b.grow)
        if abs(p.imag) <= 1e-9 * abs(p) or abs(b.grow - a.grow) % 2 == 1:                 # one real root through zero
            at_rest, X = self.divergence(rho)
            j = int(np.argmin(np.abs(at_rest - 0.5 * sum(bracket)))) if len(at_rest) else -1
            if j >= 0 and bracket[0] * (1 - 1e-6) <= at_rest[j] <= bracket[1] * (1 + 1e-6):
                return Critical(float(at_rest[j]), 0.0, 0.0, "divergence", X[:, j], begins, bracket, counts,
                                self._rest(0.0, X[:, j].astype(complex), float(at_rest[j]), rho))
            return Critical(0.5 * sum(bracket), 0.0, 0.0, "divergence", np.real(x), begins, bracket, counts, math.nan)
        U, w = 0.5 * sum(bracket), p.imag
        v, c = x / np.linalg.norm(x), x.conj() / np.linalg.norm(x)

        def f(U: float, w: float) -> tuple[complex, np.ndarray]:
            """The number that vanishes with det Z, from the bordered matrix, and the shape."""
            Z = self.matrix(1j * w, U, rho) / self._scale(1j * w, U, rho)
            y = np.linalg.solve(np.block([[Z, c.conj()[:, None]], [c[None, :], np.zeros((1, 1))]]),
                                np.append(np.zeros(self.n), 1.0))
            return complex(y[-1]), y[:-1]
        best: tuple[float, float, np.ndarray, float] | None = None
        for _ in range(20):
            z, v = f(U, w)
            if best is None or abs(z) < best[3]:
                best = (U, w, v, abs(z))
            if abs(z) < 1e-15:
                break
            hu, hw = 1e-6 * U, 1e-6 * w
            du = (f(U + hu, w)[0] - f(U - hu, w)[0]) / (2 * hu)
            dw = (f(U, w + hw)[0] - f(U, w - hw)[0]) / (2 * hw)
            J = np.array([[du.real, dw.real], [du.imag, dw.imag]])
            if abs(np.linalg.det(J)) <= 1e-9 * np.linalg.norm(J[:, 0]) * np.linalg.norm(J[:, 1]):
                break                                              # two motions that meet without damping: no such edge
            step = np.linalg.solve(J, [-z.real, -z.imag])
            U, w = U + float(step[0]), w + float(step[1])
            if not (0.5 * bracket[0] < U < 2.0 * bracket[1] and w > 0.0):
                break
        assert best is not None
        if best[3] < 1e-9 and bracket[0] * (1 - 1e-3) <= best[0] <= bracket[1] * (1 + 1e-3):
            return Critical(best[0], best[1], best[1] * self.b / best[0], "flutter", best[2], begins, bracket, counts,
                            self._rest(1j * best[1], best[2], best[0], rho))
        lo, hi = bracket                                                                   # nothing but the count then
        while hi / lo - 1.0 > 1e-12:
            m = 0.5 * (lo + hi)
            if m in (lo, hi):
                break
            r = self.roots(m, rho)
            lo, hi = (lo, m) if r.grow != counts[0] else (m, hi)
        r = self.roots(hi if begins else lo, rho)
        j = int(np.argmin(np.abs(r.p - 1j * p.imag)))
        return Critical(0.5 * (lo + hi), float(r.p[j].imag), float(r.p[j].imag) * self.b / lo, "flutter",
                        r.shapes[:, j], begins, (lo, hi), counts, math.nan)

    def change(self, edge: Critical, rho: float) -> EdgeChange:
        """What small changes of the structure do to the speed of an ``edge`` that :meth:`flutter` has found (module
        notes)."""
        U, w = edge.speed, edge.omega
        if edge.kind == "flutter" and not math.isfinite(edge.residual):
            raise ValueError("this edge is known from the count of growing motions alone: it has no derivative")
        size = self._scale(1j * w, U, rho)
        left, _, right = np.linalg.svd(self.matrix(1j * w, U, rho) / size)
        x, y = right[-1].conj(), left[:, -1]
        hu, hw = 1e-5 * U, 1e-5 * w

        def by(du: float, dw: float) -> complex:
            d = self.matrix(1j * (w + dw), U + du, rho) - self.matrix(1j * (w - dw), U - du, rho)
            return complex(y.conj() @ (d @ x)) / (2.0 * (du + dw))
        return EdgeChange(U, w, x, y, edge_factor(by(hu, 0.0), by(0.0, hw) if w > 0.0 else 0.0, w),
                          self._rest(1j * w, x, U, rho))

    def follow(self, rho: float, speeds: Sequence[float] | np.ndarray) -> FollowedMotions:
        """The motions that swing at the lowest speed, followed to the others (module notes). Motions of the wake that
        die out without swinging, |ω| < 0.05 |p|, are left out: they lie on the cut of the exact function."""
        U = np.unique(np.asarray(speeds, float))
        first = self.roots(float(U[0]), rho)
        i = np.flatnonzero(first.p.imag > 0.05 * np.abs(first.p))
        P, ends = np.full((len(U), len(i)), np.nan + 0j), [""] * len(i)
        for j, m in enumerate(i):
            p, x = complex(first.p[m]), first.shapes[:, m]
            P[0, j] = p
            for t in range(1, len(U)):
                at, step = float(U[t - 1]), float(U[t] - U[t - 1])
                while at < U[t] and not ends[j]:
                    to = min(at + step, float(U[t]))
                    q, y, rest = self._improve(p, x, to, rho)
                    same = abs(np.vdot(y, x)) / (np.linalg.norm(y) * np.linalg.norm(x))
                    if rest < 1e-10 and same > 0.95 and abs(q - p) <= 0.2 * abs(p):
                        p, x, at, step = q, y, to, 1.5 * step
                    else:
                        step *= 0.5
                        if step < 1e-6 * to:
                            why = "the motion no longer swings" if abs(p.imag) < 0.05 * abs(p) else "two motions meet"
                            ends[j] = f"lost at {at:.6g}: {why}"
                if ends[j]:
                    break
                P[t, j] = p
        return FollowedMotions(U, P, ends)

    # ------------------------------------------------------------------ gusts and forces
    def gain(self, omega: Any, U: float, rho: float) -> np.ndarray:
        """q (len(omega), n) in a gust w = e^{iωt}, counted from the leading edge, with the exact functions."""
        G, f = self._gust()
        out = []
        for w in np.atleast_1d(np.asarray(omega, float)):
            s = 1j * w * self.b / U
            out.append(np.linalg.solve(self.matrix(1j * w, U, rho), 0.5 * rho * U * G * complex(f(s))))
        return np.array(out)

    def _gust(self) -> tuple[np.ndarray, Callable[[Any], np.ndarray]]:
        if self.gust is None or self.gust_exact is None:
            raise ValueError("this model has no forces of a gust")
        return self.gust[0], self.gust_exact

    def rms(self, spectrum: Callable[[np.ndarray], np.ndarray], U: float, rho: float, omega: np.ndarray,
            order: int = 0) -> np.ndarray:
        """Root mean square of q (``order`` 0), its velocity (1) or acceleration (2) in turbulence with the one-sided
        ``spectrum`` over ω [rad/time], by the trapezoidal rule over ``omega``."""
        w = np.asarray(omega, float)
        S = np.abs(self.gain(w, U, rho)) ** 2 * (w ** (2 * order) * spectrum(w))[:, None]
        return np.asarray(np.sqrt(np.sum(0.5 * np.diff(w)[:, None] * (S[1:] + S[:-1]), axis=0)))

    def response(self, U: float, rho: float, t: np.ndarray, gust: Callable[[Any], Any] | None = None,
                 force: Callable[[Any], Any] | None = None, start: tuple[Any, Any] | None = None) -> GustResponse:
        """From ``start`` = (q, q̇), or rest, over the even times ``t``: ``gust`` w(t) where the leading edge is,
        ``force`` (times, n) on the motions. Exact for inputs that are straight between the times."""
        t = np.asarray(t, float)
        dt = np.diff(t)
        if len(t) < 2 or np.ptp(dt) > 1e-9 * dt[0] or dt[0] <= 0.0:
            raise ValueError("response: even, growing times are required")
        n, q, A = self.n, 0.5 * rho * U * U, self.states(U, rho)
        N, m = len(A), 0
        mass = np.linalg.inv(self.M - q * (self.b / U) ** 2 * self.lags.A2)
        w = np.zeros(len(t)) if gust is None else np.asarray(gust(t), float) * np.ones(len(t))
        if gust is not None:
            G, lag = self.gust if self.gust is not None else (None, None)
            if G is None or lag is None:
                raise ValueError("this model has no forces of a gust")
            m = len(lag.rates)
            A = np.block([[A, np.zeros((N, m))], [np.zeros((m, N)), -U / self.b * np.diag(lag.rates)]])
            A[n:2 * n, N:] = q / U * np.outer(mass @ G, lag.weights * lag.rates)
        F = np.zeros((len(t), n)) if force is None else np.asarray(force(t), float).reshape(len(t), n)
        B = np.zeros((N + m, 1 + n))
        B[N:, 0] = U / self.b
        B[n:2 * n, 1:] = mass
        inputs = np.column_stack([w, F])
        # exp of [[A, B, 0], [0, 0, I], [0, 0, 0]] dt gives the step for inputs that are straight in it
        k = 1 + n
        S = np.zeros((N + m + 2 * k, N + m + 2 * k))
        S[:N + m, :N + m], S[:N + m, N + m:N + m + k] = A * dt[0], B * dt[0]
        S[N + m:N + m + k, N + m + k:] = np.eye(k)
        E = sla.expm(S)
        Phi, G0, G1 = E[:N + m, :N + m], E[:N + m, N + m:N + m + k], E[:N + m, N + m + k:]
        x = np.zeros((len(t), N + m))
        if start is not None:
            x[0, :n], x[0, n:2 * n] = start
        for i in range(len(t) - 1):
            x[i + 1] = Phi @ x[i] + G0 @ inputs[i] + G1 @ (inputs[i + 1] - inputs[i])
        acc = x @ A[n:2 * n].T + inputs @ B[n:2 * n].T
        pos, vel = x[:, :n], x[:, n:2 * n]
        air = acc @ self.M.T + vel @ self.C.T + pos @ self.K.T - F
        E0 = 0.5 * np.einsum("ti,ij,tj->t", vel, self.M, vel) + 0.5 * np.einsum("ti,ij,tj->t", pos, self.K, pos)

        def over(rate: np.ndarray) -> np.ndarray:
            return np.concatenate([[0.0], np.cumsum(0.5 * dt * (rate[1:] + rate[:-1]))])
        work = over(np.einsum("ti,ti->t", vel, air + F))
        lost = over(np.einsum("ti,ij,tj->t", vel, self.C, vel))
        return GustResponse(t, pos, vel, acc, air, np.column_stack([E0, work, lost]))


# ---------------------------------------------------------------------------------------------- airfoil on two springs
@cite("theodorsen_1935", note="lift and moment of a moving flat plate; compared with the integral equation of its "
      "vorticity")
@dataclass(frozen=True)
class PlateAir:
    """Forces of the air on a flat plate with half the chord ``b`` per length of span and dynamic pressure, for (h, θ)
    about an axis ``a`` · b behind the middle of the chord; a function of s, exact."""

    b: float
    a: float = 0.0
    slope: float = 2.0 * math.pi

    @cached_property
    def parts(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """P1 and P2 of the mass of the air around, and e, f0, f1 with C(s) e (f0 + s f1) from circulation."""
        b, a, pi2 = self.b, self.a, 2.0 * math.pi
        P1 = np.array([[0.0, -pi2 * b], [0.0, -pi2 * (0.5 - a) * b * b]])
        P2 = np.array([[-pi2, pi2 * a * b], [pi2 * a * b, -pi2 * (0.125 + a * a) * b * b]])
        e = 2.0 * self.slope * np.array([-1.0, (a + 0.5) * b])
        return P1, P2, e, np.array([0.0, b]), np.array([1.0, (0.5 - a) * b])

    def __call__(self, s: complex) -> np.ndarray:
        P1, P2, e, f0, f1 = self.parts
        return np.asarray(s * P1 + s * s * P2 + complex(theodorsen(s)) * np.outer(e, f0 + s * f1))

    def lags(self, terms: int = 8) -> RationalAir:
        """The same with ``terms`` decays."""
        P1, P2, e, f0, f1 = self.parts
        w = wagner_lags(terms)
        end = 1.0 - w.weights.sum()
        return RationalAir(end * np.outer(e, f0), P1 + end * np.outer(e, f1), P2, np.outer(e, w.weights * w.rates),
                           np.tile(f0, (len(w.rates), 1)), np.tile(f1, (len(w.rates), 1)), w.rates)


@dataclass(frozen=True)
class TypicalSection:
    """An airfoil of the chord 2 ``b`` on springs, per length of span (module notes for signs): elastic axis ``a`` · b
    behind the middle of the chord, mass ``m``, static moment ``S`` and inertia ``I`` about the elastic axis, stiffness
    ``K_h`` against plunge and ``K_theta`` against turning, dampers ``C_h`` and ``C_theta``, ``slope`` of the lift
    curve per rad."""

    b: float
    a: float
    m: float
    S: float
    I: float
    K_h: float
    K_theta: float
    C_h: float = 0.0
    C_theta: float = 0.0
    slope: float = 2.0 * math.pi

    def __post_init__(self) -> None:
        if not (self.b > 0.0 and self.m > 0.0 and self.I > 0.0 and self.slope > 0.0):
            raise ValueError("b, m, I and slope must be > 0")
        if not self.m * self.I > self.S ** 2:
            raise ValueError(f"no body has the mass {self.m:g}, the static moment {self.S:g} and the inertia "
                             f"{self.I:g} about one axis: m I > S² is required")
        if min(self.K_h, self.K_theta, self.C_h, self.C_theta) < 0.0:
            raise ValueError("stiffnesses and dampers must be >= 0")

    @staticmethod
    def of(mass_ratio: float, x: float, r2: float, a: float, omega_h: float, omega_theta: float, b: float = 1.0,
           rho: float = 1.0) -> TypicalSection:
        """From the usual numbers: m/(πρb²), distance ``x`` of the centre of mass behind the axis over b, r² = I/(mb²),
        and the frequencies √(K_h/m), √(K_θ/I) of each motion alone."""
        m = mass_ratio * math.pi * rho * b * b
        inertia = r2 * m * b * b
        return TypicalSection(b, a, m, x * m * b, inertia, m * omega_h ** 2, inertia * omega_theta ** 2)

    @property
    def arm(self) -> float:
        """Distance of the elastic axis behind the quarter of the chord, where the lift of a steady flow acts."""
        return self.b * (0.5 + self.a)

    def divergence_speed(self, rho: float) -> float:
        """√(2 K_θ / (ρ · 2b · slope · arm)); infinite when the axis does not lie behind the quarter of the chord."""
        return math.sqrt(2.0 * self.K_theta / (rho * 2.0 * self.b * self.slope * self.arm)) if self.arm > 0.0 else \
            math.inf

    @property
    def air(self) -> PlateAir:
        """The forces of the unsteady flow for (h, θ)."""
        return PlateAir(self.b, self.a, self.slope)

    def in_stream(self, flow: str = "unsteady", terms: int = 8, gust_terms: int = 12) -> Aeroelastic:
        """The equations with the ``flow`` unsteady (Theodorsen) or steady (no lag, no damping, no mass of the air)."""
        M = np.array([[self.m, self.S], [self.S, self.I]])
        K, C = np.diag([self.K_h, self.K_theta]), np.diag([self.C_h, self.C_theta])
        _, _, e, f0, _ = self.air.parts
        if flow == "steady":
            A0, zero = np.outer(e, f0), np.zeros((2, 2))
            still = RationalAir(A0, zero, zero, np.zeros((2, 0)), np.zeros((0, 2)), np.zeros((0, 2)), np.zeros(0))
            return Aeroelastic(M, K, still, still, self.b, C)
        if flow != "unsteady":
            raise ValueError(f"flow: steady or unsteady, got {flow!r}")
        return Aeroelastic(M, K, self.air, self.air.lags(terms), self.b, C, (self.b * e, kussner_lags(gust_terms)),
                           lambda s: np.exp(-np.asarray(s)) * sears(s))
