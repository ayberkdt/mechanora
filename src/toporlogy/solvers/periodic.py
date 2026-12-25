"""Vibrations whose frequency depends on their size: periodic motions of a nonlinear system, the branches they lie on,
and their stability.

    M q̈ + C q̇ + K q + f(q, q̇, τ) = Σ_k (F_ck cos kτ + F_sk sin kτ),        τ = ωt

for a few unknowns: a mechanism, or a structure on a few shapes (:mod:`toporlogy.fem.cubic_model`).

**Harmonic balance** (:class:`HarmonicBalance`). q = a₀ + Σ_{k≤H} (a_k cos kτ + b_k sin kτ) is put into the equation and
the harmonics up to H of what remains are made zero. f is evaluated at N instants of a period and transformed back;
for a polynomial of degree p nothing is folded into the first H harmonics when N > (p + 1)H, so that the only error is
what the harmonics above H of f would do. That part is known after the solution and is given with it
(:attr:`PeriodicMotion.beyond`, relative to the largest force); for smooth f it falls exponentially with H.

**Branches.** The unknowns are the coefficients and ω together. Steps go along the tangent of the branch, with a length
measured relative to the present size, and are corrected at right angles to it, so that a branch is followed around a
fold, where two motions meet and the amplitude jumps. Without load and damping the motions form families that begin at
a mode of the linear system (nonlinear normal modes); written with cosines only, which a conservative system allows,
their equations have one unknown more than equations, and the same method follows them: this is the backbone.

**Stability.** A small deviation obeys δq̈ M + (C + f_v)δq̇ + (K + f_q)δq = 0 with coefficients of period T. Its state
after one period is multiplied by the monodromy matrix, whose eigenvalues are the multipliers: all inside the unit
circle, the motion is stable. One that leaves at +1 is a fold (or a symmetry that breaks), at −1 a motion of twice the
period, a pair elsewhere a second frequency. The matrix is computed by Gauss collocation of order six, which keeps
undamped motions on the circle exactly, whatever the step.

**Shooting** (:func:`shoot`): initial state and period such that the motion comes back, integrated by an explicit method
of order eight. It shares nothing with the harmonic balance but the equation, and is its reference.

Limits: a small number of unknowns (dense algebra); f as smooth as the accuracy that is wanted; one frequency of the
load. Motions that never repeat are not found, only the loss of stability that leads to them.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
import scipy.integrate as sint
import scipy.linalg as sla

from toporlogy.references import cite

__all__ = ["Branch", "HarmonicBalance", "NonlinearSystem", "PeriodicMotion", "multipliers", "shoot"]

Force = Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]
Tangent = Callable[[np.ndarray, np.ndarray, np.ndarray], tuple[np.ndarray, Any]]


@dataclass(frozen=True)
class NonlinearSystem:
    """Matrices (n, n) and the nonlinear ``force`` f(Q, V, τ) (n, N) at N instants with its ``tangent`` (f_q, f_v),
    each (n, n, N), the second None for zero; no ``force``: linear. ``energy(Q)`` (N,): potential of f, where it has
    one. ``degree``: degree of f as a polynomial, or 0 when it is none."""

    M: np.ndarray
    C: np.ndarray
    K: np.ndarray
    force: Force | None = None
    tangent: Tangent | None = None
    energy: Callable[[np.ndarray], np.ndarray] | None = None
    degree: int = 3

    @property
    def n(self) -> int:
        return int(np.shape(self.M)[0])


@dataclass(frozen=True)
class PeriodicMotion:
    """q(t) = a₀ + Σ (a_k cos kωt + b_k sin kωt): ``omega``, ``a`` (n, H + 1), ``b`` (n, H + 1) with b₀ = 0;
    ``beyond``: what the harmonics above H of the force miss, relative to the largest force; ``multipliers`` or None;
    ``turn``: dω/ds along the branch, zero at a fold."""

    omega: float
    a: np.ndarray
    b: np.ndarray
    beyond: float
    multipliers: np.ndarray | None = None
    turn: float = math.nan

    @property
    def period(self) -> float:
        return 2.0 * math.pi / self.omega

    @property
    def stable(self) -> bool | None:
        """All multipliers inside the unit circle, to 1e-7; None when they were not computed."""
        return None if self.multipliers is None else bool((np.abs(self.multipliers) <= 1.0 + 1e-7).all())

    def __call__(self, t: Any) -> np.ndarray:
        """q (n, len(t))."""
        x = self.omega * np.multiply.outer(np.arange(self.a.shape[1]), np.atleast_1d(np.asarray(t, float)))
        return np.asarray(self.a @ np.cos(x) + self.b @ np.sin(x))

    def velocity(self, t: Any) -> np.ndarray:
        k = np.arange(self.a.shape[1])
        x = self.omega * np.multiply.outer(k, np.atleast_1d(np.asarray(t, float)))
        w = self.omega * k
        return np.asarray((self.b * w) @ np.cos(x) - (self.a * w) @ np.sin(x))

    def largest(self, row: Any = None, n: int = 720) -> float | np.ndarray:
        """Largest \\|q_i\\| over a period of every unknown (n,), or of the combination ``row`` · q."""
        q = self(np.arange(n) * self.period / n)
        return np.abs(q).max(axis=1) if row is None else float(np.abs(np.asarray(row, float) @ q).max())


@dataclass
class Branch:
    """Motions along a branch, in order; ``events``: (index i, kind) of changes between the points i and i + 1:
    ``fold``, ``period doubling``, ``second frequency``, ``symmetry or branch point``; ``why`` it ended."""

    motions: list[PeriodicMotion] = field(default_factory=list)
    events: list[tuple[int, str]] = field(default_factory=list)
    why: str = ""

    @property
    def omega(self) -> np.ndarray:
        return np.array([m.omega for m in self.motions])

    def largest(self, row: Any) -> np.ndarray:
        return np.array([m.largest(row) for m in self.motions])


# ------------------------------------------------------------------------------------------------------- stability
def _gauss3() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r = math.sqrt(15.0)
    c = np.array([0.5 - r / 10.0, 0.5, 0.5 + r / 10.0])
    A = np.array([[5 / 36, 2 / 9 - r / 15, 5 / 36 - r / 30], [5 / 36 + r / 24, 2 / 9, 5 / 36 - r / 24],
                  [5 / 36 + r / 30, 2 / 9 + r / 15, 5 / 36]])
    return A, np.array([5 / 18, 4 / 9, 5 / 18]), c


_A6, _B6, _C6 = _gauss3()


def multipliers(system: NonlinearSystem, motion: PeriodicMotion, steps: int = 128) -> np.ndarray:
    """(2n,) Floquet multipliers of ``motion``, largest first (module notes). ``steps`` of order six in a period."""
    n, T = system.n, motion.period
    h = T / steps
    t = (np.arange(steps)[:, None] + _C6).ravel() * h
    K = np.repeat(np.asarray(system.K, float)[None], t.size, axis=0)
    D = np.repeat(np.asarray(system.C, float)[None], t.size, axis=0)
    if system.tangent is not None:
        kq, kv = system.tangent(motion(t), motion.velocity(t), motion.omega * t)
        K = K + np.moveaxis(kq, 2, 0)
        D = D if kv is None else D + np.moveaxis(kv, 2, 0)
    Mi = np.linalg.inv(system.M)
    J = np.zeros((t.size, 2 * n, 2 * n))
    J[:, :n, n:], J[:, n:, :n], J[:, n:, n:] = np.eye(n), -Mi @ K, -Mi @ D
    J = J.reshape(steps, 3, 2 * n, 2 * n)
    big = np.eye(6 * n)[None] - h * np.einsum("ij,siab->siajb", _A6, J).reshape(steps, 6 * n, 6 * n)
    k = np.linalg.solve(big, J.reshape(steps, 6 * n, 2 * n))                       # slopes k_i = J_i(y + hΣ_j A_ij k_j)
    P = np.eye(2 * n)
    for F in np.eye(2 * n)[None] + h * np.einsum("i,siab->sab", _B6, k.reshape(steps, 3, 2 * n, 2 * n)):
        P = F @ P
    mu = np.linalg.eigvals(P)
    return np.asarray(mu[np.argsort(-np.abs(mu))])


# ------------------------------------------------------------------------------------------------ harmonic balance
class HarmonicBalance:
    """See the module notes. ``drive``: {k: (F_ck, F_sk)} loads of the harmonics k of the drive, k = 0 a steady one;
    ``harmonics`` H; ``samples`` N (None: what the degree of the force needs, at least 64). ``even``: cosines only, for
    families of free motions."""

    def __init__(self, system: NonlinearSystem, drive: dict[int, tuple[Any, Any]] | None = None, harmonics: int = 7,
                 samples: int | None = None, even: bool = False) -> None:
        self.system, self.H, self.even = system, int(harmonics), bool(even)
        n, H = system.n, self.H
        if H < 1:
            raise ValueError("harmonics >= 1 is required")
        need = (system.degree + 1) * H + 1 if system.degree else 16 * H
        self.N = max(64, 2 * need) if samples is None else int(samples)
        if self.N <= 2 * H:
            raise ValueError(f"{H} harmonics need more than {2 * H} samples")
        self.tau = 2.0 * math.pi * np.arange(self.N) / self.N
        k = np.arange(H + 1)
        x = np.multiply.outer(k, self.tau)
        self._cos, self._sin = np.cos(x), np.sin(x)
        # coefficients in the order a₀, a₁ … a_H, b₁ … b_H (without the b for ``even``)
        self._base = self._cos if even else np.vstack([self._cos, self._sin[1:]])
        self._rate = -k[:, None] * self._sin if even else np.vstack([-k[:, None] * self._sin,
                                                                     k[1:, None] * self._cos[1:]])
        w = np.full(self._base.shape[0], 2.0 / self.N)
        w[0] = 1.0 / self.N
        self._back = self._base * w[:, None]
        self._k = k if even else np.concatenate([k, k[1:]])
        self.m = self._base.shape[0]
        F = np.zeros((n, self.m))
        for j, (c, s) in (drive or {}).items():
            if not 0 <= j <= H:
                raise ValueError(f"the drive has the harmonic {j}, the motion {H}")
            F[:, j] += np.asarray(c, float)
            s = np.zeros(n) if s is None else np.asarray(s, float)
            if j and not even:
                F[:, H + j] += s
            elif s.any():
                raise ValueError("a sine has no place here")
        self.F = F

    # ----------------------------------------------------------------------------------------------- the equation
    def _linear(self, w: float) -> tuple[np.ndarray, np.ndarray]:
        """(matrix (nm, nm) of the linear part for coefficients in rows of unknowns, its derivative with ω)."""
        s, m, H = self.system, self.m, self.H
        k = self._k.astype(float)
        P, Q = np.zeros((m, m)), np.zeros((m, m))
        if not self.even:                                    # q̇: a_k cos → −k a_k sin, b_k sin → k b_k cos
            j = np.arange(1, H + 1)
            Q[j, H + j], Q[H + j, j] = j, -j                                                      # rows: cos, sin
        P[np.arange(m), np.arange(m)] = k * k
        I = np.eye(m)
        A = np.kron(s.K, I) - w * w * np.kron(s.M, P) + w * np.kron(s.C, Q)
        return A, -2.0 * w * np.kron(s.M, P) + np.kron(s.C, Q)

    def residual(self, z: np.ndarray, w: float, jacobian: bool = True) -> tuple[np.ndarray, Any, Any]:
        """(R (nm,), dR/dz, dR/dω) for the coefficients ``z`` (nm,)."""
        s, n, m = self.system, self.system.n, self.m
        A, dA = self._linear(w)
        Z = z.reshape(n, m)
        R = A @ z - self.F.ravel()
        J, Jw = A, dA @ z
        if s.force is not None:
            q, v = Z @ self._base, w * (Z @ self._rate)
            f = s.force(q, v, self.tau)
            R = R + (f @ self._back.T).ravel()
            if jacobian:
                assert s.tangent is not None
                kq, kv = s.tangent(q, v, self.tau)
                X = np.einsum("abt,it,jt->aibj", kq, self._back, self._base, optimize=True)
                if kv is not None:
                    X = X + w * np.einsum("abt,it,jt->aibj", kv, self._back, self._rate, optimize=True)
                    Jw = Jw + (np.einsum("abt,bt->at", kv, Z @ self._rate) @ self._back.T).ravel()
                J = J + X.reshape(n * m, n * m)
        return R, J, Jw

    def _size(self, z: np.ndarray, w: float) -> float:
        """Largest single term of the equation: what a residual is compared with."""
        s, Z = self.system, z.reshape(self.system.n, self.m)
        return float(max(np.abs(s.K @ Z).max(), w * w * np.abs(s.M @ (Z * self._k ** 2)).max(), np.abs(self.F).max(),
                         1e-300))

    def motion(self, z: np.ndarray, w: float, turn: float = math.nan) -> PeriodicMotion:
        """The motion with the coefficients ``z``, and what the harmonics above H miss."""
        s, n, H = self.system, self.system.n, self.H
        Z = z.reshape(n, self.m)
        a, b = Z[:, :H + 1].copy(), np.zeros((n, H + 1))
        if not self.even:
            b[:, 1:] = Z[:, H + 1:]
        out = 0.0
        if s.force is not None:
            N = max(4 * self.N, 256)
            tau = 2.0 * math.pi * np.arange(N) / N
            x = np.multiply.outer(np.arange(H + 1), tau)
            q = a @ np.cos(x) + b @ np.sin(x)
            v = w * ((b * np.arange(H + 1)) @ np.cos(x) - (a * np.arange(H + 1)) @ np.sin(x))
            c = np.fft.rfft(s.force(q, v, tau), axis=1) * 2.0 / N
            out = float(np.sqrt((np.abs(c[:, H + 1:]) ** 2).sum()) / self._size(z, w))
        return PeriodicMotion(float(w), a, b, out, None, turn)

    # ------------------------------------------------------------------------------------------------- one motion
    def _newton(self, z: np.ndarray, w: float, row: np.ndarray | None, value: float, tol: float, most: int
                ) -> tuple[np.ndarray, float, int] | None:
        """Newton's method for (z, ω) with ``row`` · (z, ω) = ``value``, or for z alone; None when it fails."""
        last = math.inf
        for it in range(1, most + 1):
            R, J, Jw = self.residual(z, w)
            e = float(np.abs(R).max()) / self._size(z, w)
            g = 0.0 if row is None else float(row[:-1] @ z + row[-1] * w - value)
            if e <= tol and abs(g) <= 1e-9 * max(abs(value), 1e-12):
                return z, w, it
            if not math.isfinite(e) or (it > 4 and e > 1e3 * last):
                return None
            last = min(last, e)
            try:
                if row is None:
                    z = z - np.linalg.solve(J, R)
                else:
                    d = np.linalg.solve(np.block([[J, Jw[:, None]], [row[None, :]]]), np.append(R, g))
                    z, w = z - d[:-1], w - float(d[-1])
            except np.linalg.LinAlgError:
                return None
            if not w > 0.0:
                return None
        R, *_ = self.residual(z, w, False)
        return (z, w, most) if float(np.abs(R).max()) <= 1e3 * tol * self._size(z, w) else None

    def solve(self, omega: float, start: PeriodicMotion | None = None, tol: float = 1e-12,
              stability: bool = True) -> PeriodicMotion:
        """A motion with the frequency ``omega`` near ``start`` (None: from the answer of the linear system)."""
        z = np.linalg.solve(self._linear(omega)[0], self.F.ravel()) if start is None else self._coefficients(start)
        out = self._newton(z, float(omega), None, 0.0, tol, 60)
        if out is None:
            raise RuntimeError(f"no motion found at ω = {omega:.6g} from this start: follow the branch from one that "
                               "is known")
        m = self.motion(out[0], out[1])
        return replace(m, multipliers=multipliers(self.system, m)) if stability else m

    def _coefficients(self, m: PeriodicMotion) -> np.ndarray:
        n, H = self.system.n, self.H
        a, b = np.zeros((n, H + 1)), np.zeros((n, H + 1))
        h = min(H + 1, m.a.shape[1])
        a[:, :h], b[:, :h] = m.a[:, :h], m.b[:, :h]
        return (a if self.even else np.hstack([a, b[:, 1:]])).ravel()

    # ------------------------------------------------------------------------------------------------- a branch
    def follow(self, start: PeriodicMotion, lo: float, hi: float, up: bool = True, step: float = 0.05,
               largest: Callable[[PeriodicMotion], bool] | None = None, most: int = 2000, tol: float = 1e-11,
               stability: bool = True) -> Branch:
        """The branch through ``start`` while lo ≤ ω ≤ hi. ``up``: first towards higher frequencies (for a family of
        free motions: towards larger ones). ``step``: length relative to the size of the motion; ``largest(motion)``:
        true ends the branch."""
        z, w = self._coefficients(start), float(start.omega)
        out = Branch()
        s, before = float(step), None
        while len(out.motions) < most:
            _, J, Jw = self.residual(z, w)
            scale = np.append(np.full(z.size, 1.0 / max(float(np.linalg.norm(z)), 1e-300)), 1.0 / w)
            t = _null_vector(np.hstack([J, Jw[:, None]]) / scale, before)
            if before is None:
                grow = float(t[:-1] @ (z * scale[:-1]))
                t = t if ((grow if self.even else float(t[-1])) > 0.0) == up else -t
            m = self.motion(z, w, float(t[-1]))
            out.motions.append(replace(m, multipliers=multipliers(self.system, m)) if stability else m)
            if len(out.motions) > 1:
                self._event(out)
                if largest is not None and largest(m):
                    out.why = "the size that was asked for"
                    break
                if not lo <= w <= hi:
                    out.why = "end of the band"
                    break
            before = t
            while True:
                y = np.append(z, w) + s * t / scale
                row = t * scale
                got = self._newton(y[:-1].copy(), float(y[-1]), row, float(row @ y), tol, 12) if y[-1] > 0.0 else None
                if got is not None:
                    break
                s *= 0.5
                if s < 1e-7:
                    out.why = "no further motion was found"
                    return out
            z, w, it = got
            s = min(s * (1.5 if it <= 4 else 1.0 if it <= 6 else 0.7), step)
        out.why = out.why or "number of points"
        return out

    def _event(self, b: Branch) -> None:
        i = len(b.motions) - 2
        p, q = b.motions[i], b.motions[i + 1]
        fold = p.turn * q.turn < 0.0
        if fold:
            b.events.append((i, "fold"))
        if p.multipliers is None or q.multipliers is None:
            return
        a, c = (int((np.abs(mu) > 1.0 + 1e-7).sum()) for mu in (p.multipliers, q.multipliers))
        if a == c:
            return
        far = p.multipliers if a > c else q.multipliers
        crossing = far[np.argmin(np.where(np.abs(far) > 1.0 + 1e-7, np.abs(far), np.inf))]
        if abs(crossing.imag) > 1e-6 * abs(crossing):
            b.events.append((i, "second frequency"))
        elif crossing.real < 0.0:
            b.events.append((i, "period doubling"))
        elif not fold:
            b.events.append((i, "symmetry or branch point"))

    # ---------------------------------------------------------------------------------------------- free motions
    def family(self, shape: Any, omega: float, size: float, start: PeriodicMotion | None = None, tol: float = 1e-12
               ) -> PeriodicMotion:
        """A free motion near the linear mode ``shape`` (n,) of the frequency ``omega`` (or near ``start``), with the
        share ``size`` of this shape in its first harmonic: the start of a backbone for :meth:`follow`."""
        if not self.even or self.F.any() or np.abs(self.system.C).max() > 0.0:
            raise ValueError("families of free motions need even=True, no drive and no damping")
        n, v = self.system.n, np.asarray(shape, float)
        v = v / math.sqrt(float(v @ self.system.M @ v))
        z = np.zeros((n, self.m))
        z[:, 1] = size * v
        x, w = (z.ravel(), float(omega)) if start is None else (self._coefficients(start), start.omega)
        row = np.zeros((n, self.m))
        row[:, 1] = self.system.M @ v
        got = self._newton(x, w, np.append(row.ravel(), 0.0), float(size), tol, 60)
        if got is None:
            raise RuntimeError("no free motion of this size was found: begin with a smaller one")
        return self.motion(got[0], got[1])


def _null_vector(A: np.ndarray, before: np.ndarray | None) -> np.ndarray:
    """Unit vector with A t = 0 for A (m, m + 1); in the direction of ``before``."""
    if before is not None:
        try:
            t = np.linalg.solve(np.vstack([A, before[None, :]]), np.append(np.zeros(A.shape[0]), 1.0))
            size = float(np.linalg.norm(t))
            if math.isfinite(size) and size < 1e8:
                return np.asarray(t / size)
        except np.linalg.LinAlgError:
            pass
    t = np.linalg.qr(A.T, mode="complete")[0][:, -1]
    return np.asarray(t if before is None or float(t @ before) >= 0.0 else -t)


# -------------------------------------------------------------------------------------------------------- shooting
@cite("nayfeh_balachandran_1995", note="shooting and the monodromy matrix; from memory, textbook method")
def shoot(system: NonlinearSystem, load: Callable[[float], np.ndarray], period: float, state: Any,
          tol: float = 1e-11, rounds: int = 20, method: str = "DOP853") -> tuple[np.ndarray, np.ndarray]:
    """(initial state (2n,), monodromy matrix) of a motion with the given ``period`` near ``state`` = (q, q̇), for the
    load ``load(t)`` (n,)."""
    n, Mi = system.n, np.linalg.inv(system.M)
    w = 2.0 * math.pi / period

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        q, v, X = y[:n], y[n:2 * n], y[2 * n:].reshape(2 * n, 2 * n)
        f, kq, kv = np.zeros(n), np.zeros((n, n)), np.zeros((n, n))
        if system.force is not None and system.tangent is not None:
            tau = np.array([w * t])
            f = system.force(q[:, None], v[:, None], tau)[:, 0]
            a, b = system.tangent(q[:, None], v[:, None], tau)
            kq, kv = a[:, :, 0], kv if b is None else b[:, :, 0]
        acc = Mi @ (load(t) - system.C @ v - system.K @ q - f)
        dX = np.vstack([X[n:], -Mi @ ((system.K + kq) @ X[:n] + (system.C + kv) @ X[n:])])
        return np.concatenate([v, acc, dX.ravel()])
    y = np.asarray(state, float).copy()
    for _ in range(rounds):
        s = sint.solve_ivp(rhs, (0.0, period), np.concatenate([y, np.eye(2 * n).ravel()]), method=method, rtol=1e-12,
                           atol=1e-13 * max(1.0, float(np.abs(y).max())))
        end, X = s.y[:2 * n, -1], s.y[2 * n:, -1].reshape(2 * n, 2 * n)
        gap = end - y
        if np.abs(gap).max() <= tol * max(float(np.abs(y).max()), 1e-12):
            return y, X
        y = y - sla.solve(X - np.eye(2 * n), gap)
    raise RuntimeError("the motion did not close")
