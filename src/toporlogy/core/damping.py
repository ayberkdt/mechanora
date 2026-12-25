"""Damping: one modulus function g(s) for harmonic motion, for poles and for time.

A linear material answers a strain e^{st} with the stress E g(s) e^{st}, E a reference modulus; on the imaginary axis
g(iω) = (E′ + iE″)/E. The models:

* :class:`Relaxation`: g(s) = (M∞ + Σ M_i sτ_i/(1 + sτ_i))/E, the Laplace transform of the relaxation test that a
  :class:`~toporlogy.core.viscoelastic.PronySeries` describes. Frequency and time cannot contradict each other then.
* :class:`FractionalZener`: g = (G∞ + G₁(sτ)^α/(1 + (sτ)^α))/E, few numbers for a wide range of frequencies.
* :class:`ConstantLoss`: g = (s/ω₀)^{2γ}/cos πγ, γ = atan(η)/π. The loss factor is η at every frequency; the stiffness
  grows by 200 γ percent per e-fold, because it has to.
* :class:`KelvinVoigt`: g = 1 + τs, the stiffness part of Rayleigh's damping.
* :class:`StructuralLoss`: g = 1 + iη for harmonic motion. No material does this: a structure with it moves before it is
  hit (:func:`structural_precursor`: η/4 of the amplitude that follows). It is a good number for one resonance and no
  model for time. Next to the axis it is continued as a constant, so that a harmonic response has poles s² = −λ(1 + iη);
  they describe the response, not a free vibration.

Every model gives its value, its ``rate`` dg/ds, and ``curvature(lo, hi)``, a number that |d²g/ds²| does not exceed on
the axis between the two frequencies; with it a maximum over a band can be enclosed
(:mod:`toporlogy.solvers.enclosure`).

**Passive** means that no history of strain gets back more work than it put in. The impedance g(s)/s has to be positive
real; on the axis Im g(iω) ≥ 0. A series with M_i ≥ 0 is passive. A fit with a negative term may still be, or may feed
vibrations in a band of frequencies: :func:`active_bands` finds these bands without a grid. The function
F(u) = Σ M_iτ_i/(1 + e^{2u}τ_i²), u = ln ω, changes by less than L Δu in an interval, so that an interval with
|F(a)| + |F(b)| > L Δu has no zero; the others are halved.

**Time.** With K_m = L_mL_mᵀ the branches become unknowns of their own, z = displacement of the dashpot in L-coordinates
(:func:`internal_variables`)::

    M ü + C u̇ + Σ (M∞ + Σ_i M_i)/E L Lᵀ u − Σ_i M_i/E L z_i = f,      (M_i/E)(τ_i ż_i + z_i − Lᵀu) = 0.

The three matrices are symmetric and positive semidefinite, so every pole lies in the left half plane, and the poles are
those of a quadratic eigenvalue problem (:mod:`toporlogy.solvers.polynomial_eigen`).

**One mode.** A body of one material keeps its undamped modes; each pole solves s² + λ g(s) = 0
(:func:`oscillator_poles`). For several materials the loss factor of a mode is about Σ η_m U_m/U, with the shares of the
strain energy of the undamped mode (:func:`energy_loss`); the error grows with the square of the loss factors.

**Prescribed ratios.** Caughey's series C = Σ a_b M(M⁻¹K)^b gives ζ(ω) = ½ Σ a_b ω^{2b−1} (:func:`caughey`). Elsewhere
ζ is what the powers make of it. Three equal ratios at the frequencies 1, 2 and 3 give a negative one above 5.13, and a
vibration there grows; :meth:`Caughey.negative` finds these bands.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, ClassVar

import numpy as np
import scipy.optimize as sopt
import scipy.sparse as sp

from toporlogy.core.least_squares import nonnegative_least_squares
from toporlogy.core.viscoelastic import PronySeries
from toporlogy.references import cite

__all__ = ["Caughey", "ConstantLoss", "FractionalZener", "KelvinVoigt", "Relaxation", "RelaxationSpread",
           "StructuralLoss", "Together", "active_bands", "caughey", "energy_loss", "internal_variables", "loss_factor",
           "oscillator_poles", "relaxation_fit", "relaxation_spread", "structural_precursor"]


# ------------------------------------------------------------------------------------------------------ models
@dataclass(frozen=True)
class KelvinVoigt:
    """g(s) = 1 + τs."""

    tau: float
    causal: ClassVar[bool] = True

    def __post_init__(self) -> None:
        _at_least_zero(tau=self.tau)

    def __call__(self, s: Any) -> np.ndarray:
        return 1.0 + self.tau * np.asarray(s, complex)

    def rate(self, s: Any) -> np.ndarray:
        return np.full(np.shape(s), complex(self.tau))

    def curvature(self, lo: Any, hi: Any) -> np.ndarray:
        return np.zeros(np.shape(lo))


@dataclass(frozen=True)
class StructuralLoss:
    """g(iω) = 1 + iη sign ω, for harmonic motion only (|Re s| < |Im s|)."""

    eta: float
    causal: ClassVar[bool] = False

    def __post_init__(self) -> None:
        _at_least_zero(eta=self.eta)

    def __call__(self, s: Any) -> np.ndarray:
        z = np.asarray(s, complex)
        if np.any((np.abs(z.real) >= np.abs(z.imag)) & (z != 0.0)):
            raise ValueError("structural damping is defined for harmonic motion only (s = iω); for poles and for time "
                             "use ConstantLoss or Relaxation")
        return 1.0 + 1j * self.eta * np.sign(z.imag)

    def rate(self, s: Any) -> np.ndarray:
        self(s)
        return np.zeros(np.shape(s), complex)

    def curvature(self, lo: Any, hi: Any) -> np.ndarray:
        return np.zeros(np.shape(lo))


@dataclass(frozen=True)
class ConstantLoss:
    """g(s) = (s/ω₀)^{2γ}/cos πγ with γ = atan(η)/π: loss factor η at every frequency, Re g = 1 at ``omega_ref``."""

    eta: float
    omega_ref: float
    causal: ClassVar[bool] = True

    def __post_init__(self) -> None:
        _at_least_zero(eta=self.eta)
        if not 0.0 < self.omega_ref < math.inf:
            raise ValueError("omega_ref must be > 0")

    @property
    def exponent(self) -> float:
        """2γ = d ln E′/d ln ω."""
        return 2.0 * math.atan(self.eta) / math.pi

    @cite("kjartansson_1979")
    def __call__(self, s: Any) -> np.ndarray:
        z = np.asarray(s, complex) / self.omega_ref
        with np.errstate(divide="ignore", invalid="ignore"):
            out = np.where(z == 0.0, 0.0 if self.eta > 0.0 else 1.0, np.exp(self.exponent * np.log(z)))
        return np.asarray(out / math.cos(0.5 * math.pi * self.exponent))

    def rate(self, s: Any) -> np.ndarray:
        return np.asarray(self.exponent * self(s) / np.asarray(s, complex))

    def curvature(self, lo: Any, hi: Any) -> np.ndarray:                              # p(1 − p)|g|/ω² falls with ω
        a, p = np.asarray(lo, float), self.exponent
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(a > 0.0, p * (1.0 - p) * np.abs(self(1j * a)) / a ** 2, np.inf if p > 0.0 else 0.0)

    def shifted(self, aT: float) -> ConstantLoss:
        """The model at a temperature with the shift factor ``aT``: g(s a_T)."""
        return ConstantLoss(self.eta, self.omega_ref / _positive(aT))


@dataclass(frozen=True)
class Relaxation:
    """g(s) = M(s)/``reference`` of a relaxation series; the reference is the modulus the stiffness matrix is built
    with (default: the equilibrium modulus, or the instantaneous one of a fluid)."""

    series: PronySeries
    reference: float | None = None
    causal: ClassVar[bool] = True

    def __post_init__(self) -> None:
        r = (self.series.inf or self.series.instantaneous) if self.reference is None else float(self.reference)
        object.__setattr__(self, "reference", _positive(r))

    @property
    def terms(self) -> tuple[float, np.ndarray, np.ndarray]:
        """(g∞, g_i, τ_i)."""
        r = float(self.reference or 1.0)
        return self.series.inf / r, self.series.amplitudes / r, self.series.taus

    def __call__(self, s: Any) -> np.ndarray:
        z = np.asarray(s, complex)
        g0, g, tau = self.terms
        x = z[..., None] * tau
        return np.asarray(g0 + (g * (x / (1.0 + x))).sum(-1))

    def rate(self, s: Any) -> np.ndarray:
        z = np.asarray(s, complex)
        _, g, tau = self.terms
        return np.asarray((g * tau / (1.0 + z[..., None] * tau) ** 2).sum(-1))

    def curvature(self, lo: Any, hi: Any) -> np.ndarray:                              # 2 Σ g_iτ_i²/|1 + iωτ_i|³ falls
        _, g, tau = self.terms
        a = np.asarray(lo, float)[..., None] * tau
        return np.asarray((2.0 * g * tau ** 2 / (1.0 + a * a) ** 1.5).sum(-1))

    def shifted(self, aT: float) -> Relaxation:
        """The model at a temperature with the shift factor ``aT``: all relaxation times times a_T."""
        a = _positive(aT)
        return Relaxation(PronySeries(self.series.inf, self.series.amplitudes, self.series.taus * a), self.reference)


@dataclass(frozen=True)
class FractionalZener:
    """g(s) = (G∞ + G₁ z/(1 + z))/``reference``, z = (sτ)^α, 0 < α ≤ 1, cut along the negative real axis."""

    G_inf: float
    G1: float
    tau: float
    alpha: float
    reference: float | None = None
    causal: ClassVar[bool] = True

    def __post_init__(self) -> None:
        _at_least_zero(G_inf=self.G_inf)
        if not 0.0 < self.alpha <= 1.0:
            raise ValueError("0 < alpha <= 1 is required")
        for v in (self.G1, self.tau):
            _positive(v)
        r = (self.G_inf or self.G1) if self.reference is None else float(self.reference)
        object.__setattr__(self, "reference", _positive(r))

    def __call__(self, s: Any) -> np.ndarray:
        z = self._power(s)
        return np.asarray((self.G_inf + self.G1 * z / (1.0 + z)) / float(self.reference or 1.0))

    def _power(self, s: Any) -> np.ndarray:
        x = np.asarray(s, complex) * self.tau
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.asarray(np.where(x == 0.0, 0.0, np.exp(self.alpha * np.log(x))))

    def rate(self, s: Any) -> np.ndarray:
        z = self._power(s)
        return np.asarray(self.G1 * self.alpha * z / (np.asarray(s, complex) * (1.0 + z) ** 2)
                          / float(self.reference or 1.0))

    def curvature(self, lo: Any, hi: Any) -> np.ndarray:                              # |1 + z|² ≥ 1 + |z|², as Re z ≥ 0
        a, b, p = np.asarray(lo, float), np.asarray(hi, float), self.alpha
        x, y = (a * self.tau) ** p, (b * self.tau) ** p
        with np.errstate(divide="ignore", invalid="ignore"):
            top = self.G1 * p * y * (1.0 - p + (1.0 + p) * y) / (a ** 2 * (1.0 + x * x) ** 1.5)
        return np.asarray(np.where(a > 0.0, top, np.inf) / float(self.reference or 1.0))

    def shifted(self, aT: float) -> FractionalZener:
        return FractionalZener(self.G_inf, self.G1, self.tau * _positive(aT), self.alpha, self.reference)


@dataclass(frozen=True)
class Together:
    """g = 1 + Σ (g_m − 1): several mechanisms in one material, such as a loss factor and a viscous part."""

    models: tuple[Any, ...]

    @property
    def causal(self) -> bool:
        return all(m.causal for m in self.models)

    def __call__(self, s: Any) -> np.ndarray:
        return np.asarray(1.0 + sum((m(s) - 1.0 for m in self.models), np.zeros(np.shape(s), complex)))

    def rate(self, s: Any) -> np.ndarray:
        return np.asarray(sum((m.rate(s) for m in self.models), np.zeros(np.shape(s), complex)))

    def curvature(self, lo: Any, hi: Any) -> np.ndarray:
        return np.asarray(sum((m.curvature(lo, hi) for m in self.models), np.zeros(np.shape(lo))))


def _positive(x: float) -> float:
    if not (math.isfinite(x) and x > 0.0):
        raise ValueError(f"a finite value > 0 is required, got {x!r}")
    return float(x)


def _at_least_zero(**values: float) -> None:
    for name, v in values.items():
        if not (math.isfinite(v) and v >= 0.0):
            raise ValueError(f"{name} must be finite and >= 0, got {v!r}")


def loss_factor(model: Any, omega: Any) -> np.ndarray:
    """E″/E′ at the circular frequencies ``omega``."""
    g = model(1j * np.asarray(omega, float))
    return np.asarray(g.imag / g.real)


# --------------------------------------------------------------------------------------------- passive, causal
def active_bands(amplitudes: Any, taus: Any) -> list[tuple[float, float]]:
    """Intervals of ω in which the series Σ M_i sτ_i/(1 + sτ_i) feeds a vibration instead of damping it (Im < 0), for
    amplitudes of either sign. Empty: passive. Zeros are enclosed, not searched on a grid (module notes); bands that are
    narrower than 1e-9 of their frequency are not reported."""
    A, tau = np.asarray(amplitudes, float).reshape(-1), np.asarray(taus, float).reshape(-1)
    if A.shape != tau.shape or not (np.isfinite(A).all() and np.isfinite(tau).all() and (tau > 0.0).all()):
        raise ValueError("amplitudes and relaxation times: finite, one each, times > 0")
    if (A >= 0.0).all():
        return []
    c, v = A * tau, 2.0 * np.log(tau)

    def value(u: float) -> float:
        return float((c / (1.0 + np.exp(np.clip(2.0 * u + v, -700.0, 700.0)))).sum())

    def steepest(a: float, b: float) -> float:                             # bound of |dF/du| in [a, b]
        x = np.clip(np.array([2.0 * a + v, 2.0 * b + v]), -700.0, 700.0)
        near = np.where(x[0] * x[1] <= 0.0, 0.0, np.minimum(np.abs(x[0]), np.abs(x[1])))
        return float((2.0 * np.abs(c) / (2.0 + 2.0 * np.cosh(near))).sum())
    lo, hi = -0.5 * float(v.max()) - 20.0, -0.5 * float(v.min()) + 20.0
    grid = np.linspace(lo, hi, 2 + int((hi - lo) / 0.5))
    F = [value(u) for u in grid]
    stack = [(a, b, fa, fb) for a, b, fa, fb in zip(grid[:-1], grid[1:], F[:-1], F[1:], strict=True)][::-1]
    zeros: list[float] = []
    while stack:
        a, b, fa, fb = stack.pop()
        if abs(fa) + abs(fb) > steepest(a, b) * (b - a) and fa * fb > 0.0:
            continue
        m = 0.5 * (a + b)
        if b - a <= 1e-9 or not a < m < b:
            if fa * fb <= 0.0 and (fa != 0.0 or not zeros or zeros[-1] < a):
                zeros.append(a if fa == 0.0 else b if fb == 0.0 else float(sopt.brentq(value, a, b, xtol=1e-15)))
            continue
        fm = value(m)
        stack += [(m, b, fm, fb), (a, m, fa, fm)]
    edges = [lo, *zeros, hi]
    out: list[tuple[float, float]] = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        if value(0.5 * (a + b)) < 0.0:
            p, q = 0.0 if a == lo else math.exp(a), math.inf if b == hi else math.exp(b)
            out = out[:-1] + [(out[-1][0], q)] if out and out[-1][1] == p else [*out, (p, q)]
    return out


@cite("crandall_1970", note="structural damping answers before the impulse; the closed form is derived here")
def structural_precursor(eta: float) -> float:
    """Displacement of an oscillator with structural damping at the instant before an impulse I, in units of I/(mω_n),
    the amplitude that the undamped oscillator has after it: −½ Im (1 − iη)^{−½} ≈ −η/4. A causal oscillator has 0."""
    _at_least_zero(eta=eta)
    return float(-0.5 * ((1.0 - 1j * eta) ** -0.5).imag)


# ------------------------------------------------------------------------------------------------------- poles
def oscillator_poles(model: Any, lam: float) -> np.ndarray:
    """Roots of s² + λ g(s) = 0 for an undamped eigenvalue λ > 0: all of them for :class:`Relaxation` and
    :class:`KelvinVoigt` (the oscillating pair first, then the ones that only creep back), the oscillating pair for the
    others. They are the poles of the damped mode of a body of one material."""
    lam = _positive(lam)
    if isinstance(model, StructuralLoss):
        model(1.0)
    if isinstance(model, KelvinVoigt):
        r = np.roots([1.0, lam * model.tau, lam])
    elif isinstance(model, Relaxation):
        # eigenvalues of the oscillator with its branches as unknowns, scaled by √λ; Newton makes them exact
        g0, g, tau = model.terms
        g, tau = g[g > 0.0], tau[g > 0.0]
        w, n = math.sqrt(lam), len(g)
        A = np.zeros((n + 2, n + 2))
        A[0, 1], A[1, 0], A[1, 2:] = 1.0, -(g0 + g.sum()), g
        A[2:, 0], A[range(2, n + 2), range(2, n + 2)] = 1.0 / (w * tau), -1.0 / (w * tau)
        r = np.linalg.eigvals(A) * w
    else:
        r = np.array([1j, -1j]) * math.sqrt(lam)
    s = np.asarray(r, complex)
    for _ in range(60):
        f, d = s * s + lam * model(s), 2.0 * s + lam * model.rate(s)
        step = np.where(np.abs(d) > 0.0, f / np.where(d == 0.0, 1.0, d), 0.0)
        better = np.abs(s - step - s) <= 0.5 * np.abs(s)
        s = np.where(better, s - step, s)
        if (np.abs(step) <= 4e-16 * np.abs(s)).all():
            break
    s = np.where(np.abs(s.imag) <= 1e-12 * np.abs(s), s.real + 0.0j, s)
    order = np.lexsort((np.abs(s), -s.imag, s.imag == 0.0))
    return np.asarray(s[order])


@cite("johnson_kienholz_1982")
def energy_loss(energies: Sequence[float] | np.ndarray, models: Sequence[Any], omega: float) -> tuple[float, float]:
    """(loss factor, stiffness factor) of a mode at ``omega`` from the strain energies of its parts in the undamped
    structure: Σ g″_m U_m/Σ g′_m U_m and Σ g′_m U_m/Σ U_m. First order: the error grows with the square of the loss."""
    U = np.asarray(energies, float)
    if U.ndim != 1 or len(models) != U.size or not (U >= 0.0).all() or not U.sum() > 0.0:
        raise ValueError("one energy >= 0 for each model, not all zero")
    g = np.array([complex(m(1j * float(omega))) for m in models])
    return float((U * g.imag).sum() / (U * g.real).sum()), float((U * g.real).sum() / U.sum())


# -------------------------------------------------------------------------------------------- internal variables
@cite("golla_hughes_1985", note="internal coordinates that make a viscoelastic structure a second order system; the "
                                "branches used here are Maxwell elements, not their oscillators")
def internal_variables(M: Any, C: Any, parts: Sequence[tuple[Any, Any]]) -> tuple[Any, Any, Any]:
    """(M̂, Ĉ, K̂) of the second order system with the branches of :class:`Relaxation` as unknowns (module notes);
    ``parts``: (L, model) with the stiffness L Lᵀ of the part at its reference modulus. ``C`` may be None. The first
    unknowns are the displacements. The poles −1/τ_i of branches that do not couple are absent as long as L has full
    column rank."""
    M = sp.csr_matrix(M)
    n = M.shape[0]
    K = sp.csr_matrix((n, n))
    links, g_all, t_all = [], [], []
    for L, model in parts:
        F = sp.csr_matrix(L)
        if F.shape[0] != n:
            raise ValueError("the factor of a part needs one row for each unknown")
        if isinstance(model, Relaxation):
            g0, g, tau = model.terms
        elif model is None:
            g0, g, tau = 1.0, np.zeros(0), np.zeros(0)
        else:
            raise ValueError("internal variables exist for relaxation series only; fit one with relaxation_fit")
        K = K + (g0 + float(g.sum())) * (F @ F.T)
        for a, t in zip(g, tau, strict=True):
            if a > 0.0:
                links.append(-a * F)
                g_all.append(np.full(F.shape[1], a))
                t_all.append(np.full(F.shape[1], a * t))
    if not links:
        return M, sp.csr_matrix((n, n)) if C is None else sp.csr_matrix(C), sp.csr_matrix(K)
    B, k, c = sp.hstack(links), np.concatenate(g_all), np.concatenate(t_all)
    z = sp.csr_matrix((k.size, k.size))
    return (sp.block_diag([M, z], format="csr"),
            sp.block_diag([sp.csr_matrix((n, n)) if C is None else C, sp.diags(c)], format="csr"),
            sp.csr_matrix(sp.bmat([[K, B], [B.T, sp.diags(k)]])))


# --------------------------------------------------------------------------------------------------------- data
def relaxation_fit(omega: Any, modulus: Any, taus: Any) -> tuple[PronySeries, np.ndarray]:
    """(series, relative misfit at every frequency) of the relaxation series with the given ``taus`` and terms ≥ 0 that
    fits the complex ``modulus`` best, each value relative to its magnitude. The fit is passive and causal by
    construction; a misfit that stays when the times are taken denser says that the data are not of a relaxing solid."""
    w, G = np.asarray(omega, float).reshape(-1), np.asarray(modulus, complex).reshape(-1)
    tau = np.asarray(taus, float).reshape(-1)
    if w.shape != G.shape or not (w > 0.0).all() or not (np.abs(G) > 0.0).all():
        raise ValueError("one modulus, not zero, for each frequency > 0")
    x = 1j * w[:, None] * tau
    A = np.hstack([np.ones((w.size, 1), complex), x / (1.0 + x)]) / np.abs(G)[:, None]
    b = G / np.abs(G)
    m = nonnegative_least_squares(np.vstack([A.real, A.imag]), np.concatenate([b.real, b.imag]))
    return PronySeries(m[0], m[1:], tau), np.abs(A @ m - b)


@dataclass(frozen=True)
class RelaxationSpread:
    """Relative standard deviations of M∞ (``inf``, nan when it is zero), of the ``amplitudes`` and of the ``taus``;
    ``known``: number of independent combinations of ln M∞, ln M_i, ln τ_i with a standard deviation below 0.1;
    ``condition`` of the scaled problem."""

    inf: float
    amplitudes: np.ndarray
    taus: np.ndarray
    known: int
    condition: float


def relaxation_spread(series: PronySeries, omega: Any, noise: float) -> RelaxationSpread:
    """What dynamic tests at ``omega`` with the relative error ``noise`` (one standard deviation of E′ and of E″ in
    units of |E*|) can say about the terms of ``series``: the Cramér–Rao bound, below which no unbiased fit gets. Two
    relaxation times within a factor of two, or one outside of the tested band, are not identified by such data, however
    well the curve is fitted."""
    w, noise = np.asarray(omega, float).reshape(-1), _positive(noise)
    x = 1j * w[:, None] * series.taus
    G = series.complex_modulus(w)
    J = np.hstack([np.full((w.size, 1), series.inf, complex), series.amplitudes * x / (1.0 + x),
                   series.amplitudes * x / (1.0 + x) ** 2]) / (np.abs(G)[:, None] * noise)
    A = np.vstack([J.real, J.imag])
    use = np.linalg.norm(A, axis=0) > 0.0
    _, sv, Vt = np.linalg.svd(A[:, use], full_matrices=False)
    std = np.full(A.shape[1], np.nan)
    with np.errstate(divide="ignore"):
        std[use] = np.sqrt(((Vt / np.maximum(sv, 1e-300)[:, None]) ** 2).sum(0))
    k = series.taus.size
    return RelaxationSpread(float(std[0]), std[1:k + 1], std[k + 1:], int((sv > 10.0).sum()),
                            float(sv[0] / max(sv[-1], 1e-300)))


# ------------------------------------------------------------------------------------------- prescribed ratios
@dataclass(frozen=True)
class Caughey:
    """ζ(ω) = ½ Σ a_b ω^{2b−1}, b = 0, 1, …; two terms are Rayleigh's damping with α = a₀ and β = a₁."""

    coefficients: np.ndarray
    scale: float
    condition: float
    """Of the equations for the coefficients: 10^d loses d digits of the prescribed ratios."""

    def ratio(self, omega: Any) -> np.ndarray:
        w = np.asarray(omega, float) / self.scale
        return np.asarray(0.5 * np.polynomial.polynomial.polyval(w * w, self._scaled) / w)

    @property
    def _scaled(self) -> np.ndarray:                                                     # a_b s^{2b−1}
        b = np.arange(self.coefficients.size)
        return np.asarray(self.coefficients * self.scale ** (2.0 * b - 1.0))

    def negative(self) -> list[tuple[float, float]]:
        """Intervals of ω in which the ratio is negative: vibrations there would grow."""
        r = np.polynomial.polynomial.polyroots(np.trim_zeros(self._scaled, "b"))
        x = np.sort(r.real[(np.abs(r.imag) <= 1e-9 * np.abs(r)) & (r.real > 0.0)])
        edges = np.sqrt(np.concatenate([[0.0], x, [np.inf]])) * self.scale
        out = []
        for a, b in zip(edges[:-1], edges[1:], strict=True):
            mid = 0.5 * (a + b) if np.isfinite(b) else max(2.0 * a, self.scale)
            if a < b and self.ratio(mid) < 0.0:
                out.append((float(a), float(b)))
        return out


@cite("caughey_1960")
def caughey(omega: Any, zeta: Any) -> Caughey:
    """The series with the damping ratios ``zeta`` at as many frequencies ``omega``. See :meth:`Caughey.negative` for
    what it does elsewhere."""
    w, z = np.asarray(omega, float).reshape(-1), np.asarray(zeta, float).reshape(-1)
    if w.shape != z.shape or not (w > 0.0).all() or not (z >= 0.0).all() or np.unique(w).size != w.size:
        raise ValueError("as many damping ratios >= 0 as different frequencies > 0")
    s = float(np.exp(np.log(w).mean()))
    x = w / s
    V = 0.5 * np.vander(x * x, w.size, increasing=True) / x[:, None]
    a = np.linalg.solve(V, z)
    return Caughey(a / s ** (2.0 * np.arange(w.size) - 1.0), s, float(np.linalg.cond(V)))
