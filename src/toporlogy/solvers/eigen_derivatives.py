"""Derivatives of eigenvalues and eigenvectors, single and repeated, without another factorisation.

K φ = λ M φ, symmetric, ΦᵀMΦ = 1, with matrices that depend on a parameter (′).

**One eigenvalue.** λ′ = φᵀ(K′ − λM′)φ. The vector changes by

    φ′ = −½ φ (φᵀM′φ) + x ,   (K − λM) x = −(K′ − λ′M − λM′) φ ,   φᵀMx = 0 .

**A group of equal or close eigenvalues.** Single vectors of a group are not functions of the parameter, their span is.
With the m × m matrix B = Φᵀ(K′Φ − M′ΦΛ):

* the eigenvalues of B at a repeated λ are the one-sided derivatives of the m eigenvalues, its eigenvectors turn Φ into
  the vectors that the eigenvalues belong to after the step (:func:`group_rates`);
* Φ′ = −½ Φ (ΦᵀM′Φ) + X with KX − MXΛ = −(1 − MΦΦᵀ)(K′Φ − M′ΦΛ) and ΦᵀMX = 0 is the derivative of the span: any function
  that does not change when Φ is turned inside the group has its derivative from it. The gap that counts is the one
  between the group and the rest, and not the ones inside.

**The singular system.** K − λM is singular, and indefinite above the first mode. On the complement of all modes up to
λ it is positive definite, and the statics have factorised K already: conjugate gradients preconditioned with that
factor converge like √((λ_r − σ)/(λ_r − λ)), λ_r the first eigenvalue that is not among the vectors
(:func:`complement_solve`). The part in the span of the known vectors is a sum.

**Adjoint** (:func:`mode_adjoint`). For J(λ, Φ) with the derivatives h = ∂J/∂λ and G = ∂J/∂Φ, one such solution ψ
for each vector of the group gives

    dJ = Σ_i a_iᵀ(dK − λ_i dM)φ_i − ½ (g_iᵀφ_i) φ_iᵀdMφ_i ,   a_i = h_i φ_i − ψ_i ,

for any number of parameters. **Second derivatives** (:func:`eigenvalue_hessian`) need the first derivative of the
vector and nothing more.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["GroupRates", "ModeAdjoint", "complement_solve", "eigenvalue_hessian", "group_rates", "mode_adjoint",
           "mode_derivatives", "quadratic_rates"]

Solve = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class GroupRates:
    """``rates`` (m,) ascending: one-sided derivatives of the eigenvalues of a group; ``turn`` (m, m): Φ @ turn are the
    vectors that belong to them; ``matrix`` B."""

    rates: np.ndarray
    turn: np.ndarray
    matrix: np.ndarray


def group_rates(lam: np.ndarray, Phi: np.ndarray, dK: Any, dM: Any) -> GroupRates:
    """Rates of the eigenvalues ``lam`` (m,) with the vectors ``Phi`` (n, m) of a repeated eigenvalue (module notes).
    For a group of values that are only close, B is made symmetric and its trace is the rate of their sum."""
    B = Phi.T @ np.asarray(dK @ Phi - (dM @ Phi) * np.asarray(lam, float))
    B = 0.5 * (B + B.T)
    r, Q = np.linalg.eigh(B)
    return GroupRates(r, Q, B)


def complement_solve(K: Any, M: Any, solve: Solve, lam: np.ndarray, Phi: np.ndarray, mu: float, R: np.ndarray,
                     group: Any = (), rtol: float = 1e-13, maxit: int = 500) -> tuple[np.ndarray, int]:
    """(X, iterations): (K − μM)X = R with X M-orthogonal to the vectors ``group`` of ``Phi``, whose part of R is left
    out. ``lam`` (k,) and ``Phi`` (n, k): M-orthonormal modes, among them all with λ ≤ μ. ``solve(b)`` applies K⁻¹ or
    (K − σM)⁻¹, σ below the spectrum, to one vector."""
    lam, R = np.asarray(lam, float), np.asarray(R, float)
    one = R.ndim == 1
    R = R[:, None] if one else R
    MP = np.asarray(M @ Phi)
    rest = np.setdiff1d(np.arange(lam.size), np.asarray(group, int))
    known = Phi[:, rest] @ ((Phi[:, rest].T @ R) / (lam[rest] - mu)[:, None])
    X, most = np.zeros_like(R), 0
    for j in range(R.shape[1]):
        r = R[:, j] - MP @ (Phi.T @ R[:, j])
        r = r - MP @ (Phi.T @ r)
        stop = rtol * float(np.linalg.norm(R[:, j]))
        x, p, rz = np.zeros(len(r)), np.zeros(len(r)), 1.0
        for i in range(maxit + 1):
            if np.linalg.norm(r) <= stop:
                break
            if i == maxit:
                raise RuntimeError(f"the solution in the complement does not converge in {maxit} iterations: an "
                                   "eigenvalue that is not among the vectors lies next to the group: compute more")
            z = solve(r)
            z = z - Phi @ (MP.T @ z)
            new = float(r @ z)
            p = z + (new / rz if i else 0.0) * p
            q = np.asarray(K @ p - mu * (M @ p))
            curve = float(p @ q)
            if not curve > 0.0:
                raise ValueError("an eigenvalue below the group is not among the vectors: compute all modes up to it")
            x, r, rz = x + new / curve * p, r - new / curve * q, new
            r = r - MP @ (Phi.T @ r)
            most = max(most, i + 1)
        X[:, j] = x - Phi @ (MP.T @ x)
    X = X + known
    return (X[:, 0] if one else X), most


def _check_group(lam: np.ndarray, group: np.ndarray, rtol: float = 1e-6) -> None:
    out = np.setdiff1d(np.arange(lam.size), group)
    if not group.size or np.any(np.diff(np.sort(group)) != 1):
        raise ValueError("a group is a set of consecutive modes")
    size = max(abs(float(lam[group].max())), 1e-300)
    if out.size and np.abs(lam[out][:, None] - lam[group][None, :]).min() <= rtol * size:
        raise ValueError(f"mode {int(out[np.abs(lam[out][:, None] - lam[group][None, :]).min(1).argmin()])} has the "
                         "eigenvalue of the group: a group must be complete to have a derivative")


@cite("nelson_1976", "dailey_1989", note="derivative of an eigenvector, and of those of a repeated eigenvalue; from "
                                         "memory, tested")
def mode_derivatives(K: Any, M: Any, solve: Solve, lam: np.ndarray, Phi: np.ndarray, group: Any, dK: Any,
                     dM: Any, rtol: float = 1e-13) -> tuple[np.ndarray, np.ndarray]:
    """(B, Φ′) of the modes ``group`` among ``lam`` (k,), ``Phi`` (n, k), which hold all modes up to the group: B (m, m)
    is the derivative of ΦᵀKΦ in the moving basis, for one mode its λ′, and Φ′ (n, m) the derivative of the vectors with
    ΦᵀMΦ′ = −½ ΦᵀM′Φ (module notes)."""
    lam, g = np.asarray(lam, float), np.asarray(group, int)
    _check_group(lam, g)
    P = Phi[:, g]
    F = np.asarray(dK @ P - (dM @ P) * lam[g])
    out = np.empty_like(P)
    for c, i in enumerate(g):
        out[:, c] = complement_solve(K, M, solve, lam, Phi, float(lam[i]), -F[:, c], g, rtol)[0]
    return P.T @ F, out - 0.5 * P @ (P.T @ np.asarray(dM @ P))


@dataclass(frozen=True)
class ModeAdjoint:
    """``left`` (n, m) a_i, ``right`` (n, m) φ_i, ``lam`` (m,) and ``share`` (m,) g_iᵀφ_i:
    dJ = Σ_i a_iᵀ(dK − λ_i dM)φ_i − ½ share_i φ_iᵀdMφ_i. ``iterations``: of the longest solution."""

    left: np.ndarray
    right: np.ndarray
    lam: np.ndarray
    share: np.ndarray
    iterations: int

    def rate(self, dK: Any, dM: Any) -> float:
        """dJ for one change of the matrices."""
        a, p = self.left, self.right
        return float(np.einsum("ij,ij->", a, dK @ p - (dM @ p) * self.lam) - 0.5 * np.einsum("ij,ij,j->", p, dM @ p,
                                                                                           self.share))


def mode_adjoint(K: Any, M: Any, solve: Solve, lam: np.ndarray, Phi: np.ndarray, group: Any, h: Any,
                 G: np.ndarray, rtol: float = 1e-13) -> ModeAdjoint:
    """Adjoint of a function J of the modes ``group`` with ``h`` = ∂J/∂λ (m,) and ``G`` = ∂J/∂Φ (n, m) (module notes).
    For more than one mode J must not change when Φ is turned inside the group; ΦᵀG is then symmetric, which is checked,
    and with values that are only close h must be equal."""
    lam, g = np.asarray(lam, float), np.asarray(group, int)
    _check_group(lam, g)
    P, G = Phi[:, g], np.asarray(G, float).reshape(len(Phi), g.size)
    S = P.T @ G
    size = max(float(np.linalg.norm(G, axis=0).max() * np.linalg.norm(P, axis=0).max()), 1e-300)
    h = np.broadcast_to(np.asarray(h, float), (g.size,))
    if np.abs(S - S.T).max() > 1e-8 * size or np.ptp(h) > 1e-8 * max(float(np.abs(h).max()), 1e-300):
        raise ValueError("the function changes when the vectors of the group are turned, or treats its eigenvalues "
                         "differently: it has no derivative there")
    psi, most = np.empty_like(P), 0
    for c, i in enumerate(g):
        psi[:, c], n = complement_solve(K, M, solve, lam, Phi, float(lam[i]), G[:, c], g, rtol)
        most = max(most, n)
    left = P * h - psi
    if g.size == 1:
        return ModeAdjoint(left, P, lam[g], np.diag(S).copy(), most)
    w, Q = np.linalg.eigh(0.5 * (S + S.T))                                     # −½ tr(S ΦᵀdMΦ) in the basis of S
    if np.ptp(lam[g]) <= 1e-9 * max(float(np.abs(lam[g]).max()), 1e-300):
        return ModeAdjoint(left @ Q, P @ Q, np.full(g.size, lam[g].mean()), w, most)
    if np.abs(S - np.diag(np.diag(S))).max() > 1e-8 * size:
        raise ValueError("values that are only close need a function of each vector alone, or treat them as equal")
    return ModeAdjoint(left, P, lam[g], np.diag(S).copy(), most)


def eigenvalue_hessian(K: Any, M: Any, solve: Solve, lam: np.ndarray, Phi: np.ndarray, i: int,
                       first: Sequence[tuple[Any, Any]],
                       second: Callable[[int, int], tuple[Any, Any] | None] | None = None
                       ) -> tuple[np.ndarray, np.ndarray]:
    """(gradient (p,), Hessian (p, p)) of the single eigenvalue ``i`` in p parameters: ``first``: (∂K, ∂M) of each;
    ``second(a, b)``: second derivatives of the two matrices, None where they vanish (linear in the parameters)."""
    lam = np.asarray(lam, float)
    phi, s, p = Phi[:, i], float(lam[i]), len(first)
    rate, turn, F = np.empty(p), np.empty((p, len(phi))), np.empty((p, len(phi)))
    mass = np.empty(p)
    for a, (dK, dM) in enumerate(first):
        B, d = mode_derivatives(K, M, solve, lam, Phi, [i], dK, dM)
        rate[a], turn[a] = float(B[0, 0]), d[:, 0]
        F[a] = np.asarray(dK @ phi - s * (dM @ phi))
        mass[a] = float(phi @ (dM @ phi))
    H = 2.0 * turn @ F.T - np.outer(rate, mass)                                 # d/db of φᵀ(K_a − λM_a)φ, row b
    if second is not None:
        for a in range(p):
            for b in range(p):
                m = second(a, b)
                if m is not None:
                    H[b, a] += float(phi @ (m[0] @ phi) - s * (phi @ (m[1] @ phi)))
    return rate, 0.5 * (H + H.T)


def quadratic_rates(M: Any, C: Any, lam: np.ndarray, X: np.ndarray, Y: np.ndarray, dM: Any, dC: Any, dK: Any
                    ) -> np.ndarray:
    """dλ (k,) of single eigenvalues of (λ²M + λC + K)x = 0 with the right and left vectors ``X`` and ``Y``."""
    num = np.einsum("ij,ij->j", Y.conj(), lam ** 2 * (dM @ X) + lam * (dC @ X) + dK @ X)
    return np.asarray(-num / np.einsum("ij,ij->j", Y.conj(), 2.0 * lam * (M @ X) + C @ X))
