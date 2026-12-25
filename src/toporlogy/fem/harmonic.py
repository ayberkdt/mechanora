"""Steady harmonic response of linear elasticity, directly or by modal superposition, for forces and for a moving base.

    [ (1 + iη) K + iω (α M + β K) − ω² M ] u = f          (time factor e^{iωt})

η is the loss factor (structural damping, independent of frequency; Q = 1/η at a resonance), α and β the Rayleigh
coefficients. **Moving base**: with the base acceleration a e^{iωt} along the unit vector r, the displacement relative
to the base solves the same system with f = −M r a; the absolute acceleration is a r − ω² u.

K and M are those of :class:`toporlogy.fem.modal.Modal` (consistent mass). The direct solution factorises one complex
symmetric matrix per frequency (sparse LU, nested dissection order) and checks its residual. The modal solution

    u ≈ Σ_i φ_i (φ_iᵀ f) h_i(ω)  +  [ K⁻¹ f − Σ_i φ_i (φ_iᵀ f)/λ_i ],     h_i = 1 / (λ_i (1 + iη_i) − ω²)

adds the static answer of the modes that were left out (the mode-acceleration idea), so that few modes suffice below
the last computed frequency.

Design derivative: with A symmetric and A λ = conj(g), g = ∂J/∂Re u + i ∂J/∂Im u, dJ = −Re λᵀ (dA u − df). A moving
base makes the load depend on the design (df = −dM r a); that part is included.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import torch

from toporlogy.core.damping import KelvinVoigt, StructuralLoss, Together
from toporlogy.core.domain import Domain
from toporlogy.fem.modal import Modal
from toporlogy.references import cite

__all__ = ["Damping", "HarmonicElasticity", "modal_response"]


@dataclass(frozen=True)
class Damping:
    """Loss factor η and Rayleigh coefficients α (1/time), β (time)."""

    eta: float = 0.0
    alpha: float = 0.0
    beta: float = 0.0

    def __post_init__(self) -> None:
        if min(self.eta, self.alpha, self.beta) < 0:
            raise ValueError("damping coefficients must be >= 0")

    def factors(self, omega: float) -> tuple[complex, complex]:
        """(k, m): the system matrix is k K + m M."""
        return 1.0 + 1j * (self.eta + omega * self.beta), -omega ** 2 + 1j * omega * self.alpha

    @property
    def modulus(self) -> Together:
        """The stiffness part as a modulus function (:mod:`toporlogy.core.damping`)."""
        return Together((StructuralLoss(self.eta), KelvinVoigt(self.beta)))


class HarmonicElasticity:
    """Harmonic response on the grid of ``domain`` with fixed DOFs ``fixed`` (module notes)."""

    def __init__(self, domain: Domain, fixed: Sequence[int] | np.ndarray, nu: float = 0.3,
                 damping: Damping | None = None, mass: Any = None, element: str | None = None) -> None:
        self.modal = Modal(domain, [int(i) for i in fixed], nu=nu, element=element, mass=mass, n_modes=1)
        self.damping = Damping() if damping is None else damping
        self.domain, self.free = domain, self.modal.free
        self._order: np.ndarray | None = None
        self.n_factor = 0

    def base_load(self, rho: np.ndarray, direction: np.ndarray) -> np.ndarray:
        """−M r on all box DOFs (unit base acceleration along ``direction``), fixed DOFs left at zero."""
        d = self.domain
        out = np.zeros(d.ndof)
        out[self.free] = -self.modal.whole_mass(rho).matvec(np.tile(np.asarray(direction, float), d.nn))[self.free]
        return out

    def _solve(self, K: sp.csr_matrix, M: sp.csr_matrix, omega: float, B: np.ndarray) -> tuple[Any, np.ndarray]:
        """(factor, X) of the reduced system for right sides ``B`` (n_free, nc)."""
        k, m = self.damping.factors(omega)
        A = (k * K + m * M).tocsc()
        if self._order is None:
            self._order = np.asarray(self.modal.elastic.elimination_order())
        p = self._order
        lu = spla.splu(A[p][:, p].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.01,
                       options={"SymmetricMode": True})
        self.n_factor += 1

        def apply(b: np.ndarray) -> np.ndarray:
            x = np.empty(b.shape, complex)
            x[p] = lu.solve(np.asarray(b, complex)[p])
            r = b - A @ x
            d = np.empty(b.shape, complex)
            d[p] = lu.solve(r[p])                                       # one step of iterative refinement
            x += d
            r = np.linalg.norm(b - A @ x)
            if not r <= 1e-8 * np.linalg.norm(b):
                raise RuntimeError(f"harmonic solve at omega = {omega:.6g}: relative residual "
                                   f"{r / max(np.linalg.norm(b), 1e-300):.1e} (an undamped resonance?)")
            return x
        return apply, apply(B)

    def solve_numpy(self, E: np.ndarray, rho: np.ndarray, F: np.ndarray, omega: Sequence[float] | np.ndarray
                    ) -> np.ndarray:
        """Complex amplitudes (ndof, n_cases, n_omega) for forces ``F`` (ndof, n_cases)."""
        F2 = np.asarray(F)[:, None] if np.ndim(F) == 1 else np.asarray(F)
        K, M = self.modal.stiffness(E), self.modal.mass_matrix(rho)
        U = np.zeros((self.domain.ndof, F2.shape[1], len(omega)), complex)
        for j, w in enumerate(omega):
            U[self.free, :, j] = self._solve(K, M, float(w), F2[self.free].astype(complex))[1]
        return U

    def solve(self, E: torch.Tensor, rho: torch.Tensor, F: np.ndarray | None, omega: Sequence[float] | np.ndarray,
              base: np.ndarray | None = None) -> torch.Tensor:
        """Differentiable amplitudes in the active-element moduli and densities. ``base``: unit vector of a unit base
        acceleration (relative displacement; one case) instead of ``F``."""
        if (F is None) == (base is None):
            raise ValueError("give either forces F or a base direction")
        return _Harmonic.apply(E, rho, self, F, tuple(float(w) for w in omega), base)


class _Harmonic(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, rho: torch.Tensor, model: HarmonicElasticity, F: np.ndarray | None,
                omega: tuple[float, ...], base: np.ndarray | None) -> torch.Tensor:
        e, r = E.detach().cpu().numpy(), rho.detach().cpu().numpy()
        f = model.base_load(r, np.asarray(base))[:, None] if F is None else (F[:, None] if F.ndim == 1 else F)
        m = model.modal
        K, M, fr = m.stiffness(e), m.mass_matrix(r), model.free
        U = np.zeros((model.domain.ndof, f.shape[1], len(omega)), complex)
        ctx.solvers = []
        for j, w in enumerate(omega):
            s, x = model._solve(K, M, w, f[fr].astype(complex))
            U[fr, :, j] = x
            ctx.solvers.append(s)
        ctx.model, ctx.omega, ctx.U, ctx.base, ctx.like = model, omega, U, base, (E.device, E.dtype)
        return torch.from_numpy(U).to(E.device)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[Any, ...]:
        model: HarmonicElasticity = ctx.model
        m, U, fr = model.modal, ctx.U, model.free
        G = np.conj(g.detach().cpu().numpy())
        dE, dr = np.zeros(m.n_elements), np.zeros(m.n_elements)
        for j, w in enumerate(ctx.omega):
            if not np.any(G[:, :, j]):
                continue
            lam = np.zeros(U.shape[:2], complex)
            lam[fr] = ctx.solvers[j](G[fr, :, j])
            k, c = model.damping.factors(w)
            le, ue = lam[m.edof], U[:, :, j][m.edof]
            dE -= m.geom * np.real(k * np.einsum("eac,ab,ebc->e", le, m.KE, ue, optimize=True))
            dr -= m.mgeom * np.real(c * np.einsum("eac,ab,ebc->e", le, m.ME, ue, optimize=True))
            if ctx.base is not None:
                r = np.tile(np.asarray(ctx.base, float), model.domain.nn)
                dr -= m.mgeom * np.real(np.einsum("eac,ab,eb->e", le, m.ME, r[m.edof], optimize=True))
        dev, dt = ctx.like
        return (torch.from_numpy(dE).to(device=dev, dtype=dt), torch.from_numpy(dr).to(device=dev, dtype=dt),
                None, None, None, None)


@cite("craig_kurdila_2006", note="mode superposition with a static correction (mode-acceleration idea); textbook, "
                                 "from memory")
def modal_response(lam: np.ndarray, modes: np.ndarray, F: np.ndarray, omega: Any, eta: Any = 0.0, zeta: Any = 0.0,
                   static: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(q, correction): modal coordinates (n_modes, n_omega) for one load vector ``F`` (ndof,), and the static
    correction (ndof,) of the modes left out when the static answer ``static`` = K⁻¹F is given (else zeros); the
    response is ``modes @ q + correction[:, None]``. ``eta``: loss factor, ``zeta``: viscous damping ratio, per mode or
    one value."""
    lam, w = np.asarray(lam, float), np.atleast_1d(np.asarray(omega, float))
    p = modes.T @ np.asarray(F, float)
    e, z = np.broadcast_to(np.asarray(eta, float), lam.shape), np.broadcast_to(np.asarray(zeta, float), lam.shape)
    den = lam[:, None] * (1.0 + 1j * e[:, None]) - w[None, :] ** 2 + 2j * (z * np.sqrt(np.maximum(lam, 0)))[:, None] * w
    rest = np.zeros(len(F)) if static is None else np.asarray(static, float) - modes @ (p / lam)
    return p[:, None] / den, rest
