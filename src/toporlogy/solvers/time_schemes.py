"""Schemes for M a + C v + K u = f(t): the generalised-α family, central differences, and what they do to an oscillator.

**One family.** The equation of motion is written between the ends of a step,

    M[(1 − α_m) a₁ + α_m a₀] + C[(1 − α_f) v₁ + α_f v₀] + K[(1 − α_f) u₁ + α_f u₀] = f(t₁ − α_f Δt),
    u₁ = u₀ + Δt v₀ + Δt²[(½ − β) a₀ + β a₁],      v₁ = v₀ + Δt[(1 − γ) a₀ + γ a₁].

Newmark's method has α_m = α_f = 0, that of Hilber, Hughes and Taylor α_m = 0, that of Wood, Bossak and Zienkiewicz
α_f = 0. Chung and Hulbert choose both from one number, the share ρ of a very fast vibration that is left after a step:
α_m = (2ρ − 1)/(ρ + 1), α_f = ρ/(ρ + 1). All are of second order when γ = ½ − α_m + α_f, and stable for every step when
α_m ≤ α_f ≤ ½ and β ≥ ¼ + ½(α_f − α_m). ρ = 1 is the average acceleration in effect: nothing is lost, and nothing that
the mesh cannot carry is removed either.

**What a scheme does to a vibration** (:meth:`Scheme.oscillator`): one step multiplies (u, Δt v, Δt² a) by a matrix of
three. Its eigenvalues tell the numerical damping ratio and the error of the period for any ω Δt, and their largest
modulus whether errors grow. For a period in 20 steps the average acceleration makes the period 0.8 % longer.

**Explicit.** Central differences need no factor when M is diagonal and are stable for Δt < 2/ω_max only.
:func:`largest_eigenvalue` gives a number that ω²_max does not exceed (a bound over the rows of the scaled stiffness,
or over the elements) and one that it reaches (Lanczos), so that a step can be called safe and not only likely.

**Relaxing materials.** With g(t) = g∞ + Σ g_i e^{−t/τ_i} each branch has a vector q_i of its own. For a displacement
that is a straight line within the step q_i¹ = e^{−Δt/τ_i} q_i⁰ + g_i φ_i (u₁ − u₀), φ = (1 − e^{−x})/x, x = Δt/τ,
exactly (:class:`Branches`). The branches stay on the vectors of the structure, one for each material and relaxation
time; no state at the integration points is needed as long as the material is linear.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.references import cite
from toporlogy.solvers.supernodal import SupernodalCholesky

__all__ = ["Branches", "OscillatorErrors", "Scheme", "TimeStepper", "largest_eigenvalue"]


@dataclass(frozen=True)
class OscillatorErrors:
    """For the values ω Δt that were asked for: spectral ``radius``, numerical damping ``ratio`` (with the physical one
    taken off) and relative error of the ``period`` (positive: too long; nan where the scheme does not oscillate)."""

    radius: np.ndarray
    ratio: np.ndarray
    period: np.ndarray


@dataclass(frozen=True)
class Scheme:
    """Coefficients of the family (module notes)."""

    alpha_m: float
    alpha_f: float
    beta: float
    gamma: float

    def __post_init__(self) -> None:
        if not all(math.isfinite(v) for v in (self.alpha_m, self.alpha_f, self.beta, self.gamma)):
            raise ValueError("the coefficients must be finite")
        if not (self.alpha_m < 1.0 and self.alpha_f < 1.0 and self.beta >= 0.0):
            raise ValueError("alpha_m < 1, alpha_f < 1 and beta >= 0 are required")

    @classmethod
    @cite("newmark_1959", note="β and γ; from memory")
    def newmark(cls, beta: float = 0.25, gamma: float = 0.5) -> Scheme:
        return cls(0.0, 0.0, float(beta), float(gamma))

    @classmethod
    @cite("hilber_hughes_taylor_1977", note="α in [−1/3, 0]; from memory, order and stability are measured")
    def hht(cls, alpha: float = -0.1) -> Scheme:
        if not -1.0 / 3.0 <= alpha <= 0.0:
            raise ValueError("-1/3 <= alpha <= 0 is required")
        return cls(0.0, -float(alpha), 0.25 * (1.0 - alpha) ** 2, 0.5 - alpha)

    @classmethod
    @cite("chung_hulbert_1993", note="both α from the spectral radius at high frequency; from memory, measured")
    def generalized_alpha(cls, rho: float = 0.8) -> Scheme:
        """``rho`` in [0, 1]: what is left of a very fast vibration after one step."""
        if not 0.0 <= rho <= 1.0:
            raise ValueError("0 <= rho <= 1 is required")
        am, af = (2.0 * rho - 1.0) / (rho + 1.0), rho / (rho + 1.0)
        return cls(am, af, 0.25 * (1.0 - am + af) ** 2, 0.5 - am + af)

    @property
    def second_order(self) -> bool:
        return abs(self.gamma - (0.5 - self.alpha_m + self.alpha_f)) <= 1e-12

    @property
    def unconditional(self) -> bool:
        """Stable for every step (undamped oscillator)."""
        return self.alpha_m <= self.alpha_f <= 0.5 and self.beta >= 0.25 + 0.5 * (self.alpha_f - self.alpha_m) - 1e-15

    def step_matrix(self, x: float, zeta: float = 0.0) -> np.ndarray:
        """(3, 3) for (u, Δt v, Δt² a) of a free oscillator with ω Δt = ``x`` and the damping ratio ``zeta``."""
        am, af, b, g = self.alpha_m, self.alpha_f, self.beta, self.gamma
        k, c = x * x, 2.0 * zeta * x
        # rows: equation of motion, displacement, velocity; unknowns (u₁, v₁, a₁)
        A = np.array([[(1 - af) * k, (1 - af) * c, 1 - am], [1.0, 0.0, -b], [0.0, 1.0, -g]])
        B = np.array([[-af * k, -af * c, -am], [1.0, 1.0, 0.5 - b], [0.0, 1.0, 1.0 - g]])
        return np.asarray(np.linalg.solve(A, B))

    def oscillator(self, x: Any, zeta: float = 0.0) -> OscillatorErrors:
        """Errors for the values ω Δt in ``x`` (module notes)."""
        w = np.atleast_1d(np.asarray(x, float))
        if not (w > 0.0).all() or not 0.0 <= zeta < 1.0:
            raise ValueError("omega dt > 0 and 0 <= zeta < 1 are required")
        radius, ratio, period = np.zeros(w.size), np.full(w.size, np.nan), np.full(w.size, np.nan)
        for i, v in enumerate(w):
            lam = np.linalg.eigvals(self.step_matrix(float(v), zeta))
            radius[i] = float(np.abs(lam).max())
            pair = lam[lam.imag > 1e-12]
            if pair.size:
                p = np.log(pair[np.argmax(np.abs(pair))])                                  # (−ζ̄ + i) ω̄ Δt
                size = abs(p)
                ratio[i] = -p.real / size - zeta
                period[i] = v * math.sqrt(1.0 - zeta * zeta) / p.imag - 1.0
        return OscillatorErrors(radius, ratio, period)


# ------------------------------------------------------------------------------------------------- relaxation
class Branches:
    """The relaxing part of several materials (module notes). ``parts``: (K_m, (g∞, g_i, τ_i)); an elastic part has no
    τ. Gives the matrix that belongs to the new displacement, and the forces of the old state."""

    def __init__(self, parts: Sequence[tuple[Any, tuple[float, np.ndarray, np.ndarray]]]) -> None:
        self.K = [sp.csr_matrix(K) for K, _ in parts]
        self.terms = [(float(a), np.asarray(g, float), np.asarray(t, float)) for _, (a, g, t) in parts]
        n = self.K[0].shape[0]
        self.q = [np.zeros((n, t.size)) for _, _, t in self.terms]

    def copy(self) -> list[np.ndarray]:
        return [q.copy() for q in self.q]

    def factors(self, dt: float) -> list[tuple[float, np.ndarray, np.ndarray]]:
        """(g∞ + Σ g_iφ_i, g_iφ_i, e^{−Δt/τ_i}) of every material."""
        out = []
        for a, g, t in self.terms:
            x = dt / t
            gp = g * (-np.expm1(-x) / x)
            out.append((a + float(gp.sum()), gp, np.exp(-x)))
        return out

    def stiffness(self, dt: float) -> sp.csr_matrix:
        return sp.csr_matrix(sum((f[0] * K for f, K in zip(self.factors(dt), self.K, strict=True)),
                                 sp.csr_matrix(self.K[0].shape)))

    def force(self, u: np.ndarray) -> np.ndarray:
        """Σ_m K_m(g∞u + Σ q_i) in the present state."""
        return np.asarray(sum((K @ (a * u + q.sum(axis=1)) for K, (a, _, _), q in zip(
            self.K, self.terms, self.q, strict=True)), np.zeros(u.size)))

    def known(self, u: np.ndarray, dt: float) -> np.ndarray:
        """The force of the new state less ``stiffness(dt)`` times the new displacement; ``u``: the old one."""
        out = np.zeros(u.size)
        for K, q, (_, gp, e) in zip(self.K, self.q, self.factors(dt), strict=True):
            if e.size:
                out += K @ (q @ e - float(gp.sum()) * u)
        return out

    def advance(self, du: np.ndarray, dt: float) -> None:
        for i, (_, gp, e) in enumerate(self.factors(dt)):
            if e.size:
                self.q[i] = self.q[i] * e + np.outer(du, gp)

    def energy(self, u: np.ndarray) -> float:
        """Stored energy: ½g∞uᵀKu + Σ qᵢᵀKqᵢ/(2g_i)."""
        out = 0.0
        for K, (a, g, _), q in zip(self.K, self.terms, self.q, strict=True):
            out += 0.5 * a * float(u @ (K @ u))
            for i, gi in enumerate(g):
                if gi > 0.0:
                    out += 0.5 * float(q[:, i] @ (K @ q[:, i])) / gi
        return out


# --------------------------------------------------------------------------------------------------- stepping
class TimeStepper:
    """The family for matrices: ``M``, ``C`` (None: none) and ``branches``; ``order`` and ``blocks``: elimination order.
    One factor for each step length, the last ``keep`` are kept; ``n_factor`` counts them. M may be singular
    (unknowns without a mass follow the others without delay)."""

    def __init__(self, scheme: Scheme, M: Any, C: Any, branches: Branches, order: np.ndarray, blocks: np.ndarray,
                 keep: int = 6) -> None:
        self.s, self.M, self.branches = scheme, sp.csr_matrix(M), branches
        self.C = None if C is None else sp.csr_matrix(C)
        self.order, self.blocks, self.keep = order, blocks, int(keep)
        self._solvers: dict[float, Callable[[np.ndarray], np.ndarray]] = {}
        self._stiff: dict[float, sp.csr_matrix] = {}
        self._share: SupernodalCholesky | None = None
        self.symmetric = self.C is None or not self.C.nnz or float(abs(self.C - self.C.T).max()) <= 1e-12 * float(
            abs(self.C).max())
        self.n_factor = 0

    def _solver(self, A: sp.csr_matrix) -> Callable[[np.ndarray], np.ndarray]:
        self.n_factor += 1
        if not self.symmetric:
            return spla.splu(sp.csc_matrix(A)).solve
        A = sp.csr_matrix(A)
        A.sort_indices()
        f = SupernodalCholesky(self.order, self.blocks)
        if self._share is not None:
            f.share(self._share)
        f.factor(sp.triu(A, format="csr"))
        self._share = f if self._share is None else self._share

        def solve(b: np.ndarray) -> np.ndarray:
            x = np.asarray(f.solve(b)).reshape(-1)
            return np.asarray(x + np.asarray(f.solve(b - A @ x)).reshape(-1))
        return solve

    def effective(self, dt: float) -> Callable[[np.ndarray], np.ndarray]:
        if dt not in self._solvers:
            s = self.s
            A = (1.0 - s.alpha_m) * self.M + (1.0 - s.alpha_f) * s.beta * dt * dt * self._stiffness(dt)
            if self.C is not None:
                A = A + (1.0 - s.alpha_f) * s.gamma * dt * self.C
            while len(self._solvers) >= self.keep:
                self._solvers.pop(next(iter(self._solvers)))
            self._solvers[dt] = self._solver(sp.csr_matrix(A))
        return self._solvers[dt]

    def begin(self, u: np.ndarray, v: np.ndarray, f: np.ndarray, dt: float) -> np.ndarray:
        """The acceleration that starts the motion. Where M is singular it is that of (M + βΔt²K)a = f − Cv − Ku, which
        is right to second order for the others and does not excite unknowns without a mass."""
        r = f - self.branches.force(u) - (0.0 if self.C is None else self.C @ v)
        d = self.M.diagonal()
        if d.min() > 1e-12 * d.max():
            return np.asarray(self._solver(self.M)(r))
        return np.asarray(self._solver(sp.csr_matrix(self.M + 0.25 * dt * dt * self.branches.stiffness(dt)))(r))

    def step(self, u: np.ndarray, v: np.ndarray, a: np.ndarray, f: np.ndarray, dt: float
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(u₁, v₁, a₁) for the force ``f`` at t₁ − α_fΔt; the branches are not advanced (:meth:`accept`)."""
        s, af = self.s, self.s.alpha_f
        up = u + dt * v + dt * dt * (0.5 - s.beta) * a
        vp = v + dt * (1.0 - s.gamma) * a
        solve, S = self.effective(dt), self._stiffness(dt)
        r = f - s.alpha_m * (self.M @ a) - (1.0 - af) * (S @ up + self.branches.known(u, dt)) - (
            af * self.branches.force(u) if af else 0.0)
        if self.C is not None:
            r = r - self.C @ ((1.0 - af) * vp + af * v)
        a1 = solve(r)
        return up + s.beta * dt * dt * a1, vp + s.gamma * dt * a1, a1

    def _stiffness(self, dt: float) -> sp.csr_matrix:
        if dt not in self._stiff:
            while len(self._stiff) >= self.keep:
                self._stiff.pop(next(iter(self._stiff)))
            self._stiff[dt] = self.branches.stiffness(dt)
        return self._stiff[dt]

    def accept(self, u0: np.ndarray, u1: np.ndarray, dt: float) -> None:
        self.branches.advance(u1 - u0, dt)


# --------------------------------------------------------------------------------------------------- explicit
@cite("irons_treharne_1971", note="the largest eigenvalue of the elements bounds that of the mesh; from memory, tested")
def largest_eigenvalue(K: Any, m: np.ndarray, elements: tuple[np.ndarray, np.ndarray] | None = None
                       ) -> tuple[float, float]:
    """(reached, bound) of the largest λ of K φ = λ diag(``m``) φ: a Ritz value of Lanczos' method, and the smaller one
    of the largest row sum of |D^{−½}KD^{−½}| and, when ``elements`` (stiffnesses (ne, nl, nl), diagonal masses
    (ne, nl)) are given, of the largest eigenvalue of a single element."""
    K, d = sp.csr_matrix(K), np.asarray(m, float)
    if not (d > 0.0).all():
        raise ValueError("every unknown needs a mass for an explicit scheme")
    s = 1.0 / np.sqrt(d)
    A = sp.csr_matrix(sp.diags(s) @ K @ sp.diags(s))
    bound = float(np.asarray(abs(A).sum(axis=1)).max())
    if elements is not None:
        ke, me = elements
        on = me.min(axis=1) > 0.0
        q = 1.0 / np.sqrt(me[on])
        bound = min(bound, float(np.linalg.eigvalsh(ke[on] * q[:, :, None] * q[:, None, :])[:, -1].max()))
    n = A.shape[0]
    if n < 12:
        reached = float(np.linalg.eigvalsh(A.toarray())[-1])
    else:
        reached = float(spla.eigsh(A, k=1, which="LA", tol=1e-6, return_eigenvectors=False,
                                   v0=np.random.default_rng(0).standard_normal(n))[0])
    return reached, bound
