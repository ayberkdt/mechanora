"""A small model of a frequency response with a bound of its error, for any passive damping.

    H̃(ω) = CᵀV (VᵀT(iω)V)⁻¹ VᵀB,        V: a few hundred real vectors at most, often a few dozen.

**Error.** T is symmetric, and V serves forces and places alike. With the residuals r_b = b − TVy_b and
r_c = c − TVy_c the error is exactly r_cᵀT⁻¹r_b, a product of two small things. For passive damping the dissipation
D(ω) = Im T(iω) is positive definite, |uᴴT(iω)u| ≥ uᴴD(ω)u, and D(ω) ≥ β(ω)D(ω_c) with
β = min_m Im g_m(iω)/Im g_m(iω_c), so that ::

    |H − H̃| ≤ ‖r_c‖ ‖r_b‖ / β(ω),      ‖r‖² = rᴴD(ω_c)⁻¹r.

The bound is pessimistic by about the sharpness Q between resonances. That is harmless, because both residuals fall
exponentially with the number of vectors: a few more vectors pay for it. Every part of the structure must lose some
energy, or the mass must (α > 0). Where a part loses none, D is singular and there is **no bound**; the difference to
the model before the last vectors is given then and called an estimate (:attr:`ReducedResponse.proven`).

**Which vectors.** The undamped modes of the band and the static answers if they are given, then T(iω)⁻¹[B, C] at the
frequency where the bound is largest, until it is small enough on a grid that is dense next to every resonance of the
small model. Each such step costs one complex factorisation; a frequency of the small model costs microseconds.

For one damping function D is K up to a factor, and D⁻¹[B, C], D⁻¹MD⁻¹[B, C], … add the static answer and its
corrections for the price of a real solution each (``krylov``); every one gains a factor (ω/ω_{k+1})² beyond the k modes
given.

**Derivatives.** The value has the product of both residuals as its error. A derivative −y_cᵀVᵀ(dT)Vy_b has the sum of
both: ask for the square of the accuracy that the derivative shall have.

**Norm of a residual without the residual.** r = [b, K₁V, …, MV]z(ω) with a short vector z; the Gram matrix of these
columns in D⁻¹ is formed once. It loses half of the digits, but the bound is a product of two such norms.

The bound is known at the frequencies where it is asked for. The largest response over a band
(:meth:`ReducedResponse.largest`) is enclosed for the small model on the whole band, and the largest bound found on the
grid is added; next to every resonance the points of that grid are a tenth of the half width apart.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.references import cite
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness
from toporlogy.solvers.enclosure import Arc, BandMaximum, largest_over
from toporlogy.solvers.supernodal import PivotError, SupernodalCholesky

__all__ = ["ReducedResponse", "reduce_response"]


class ReducedResponse:
    """See the module notes. ``solutions``: frequencies of the full solutions that were made; ``accuracy``: bound over
    the largest response that was reached, larger than asked for when rounding stands in the way."""

    def __init__(self, T: DynamicStiffness, B: np.ndarray, C: np.ndarray, lo: float, hi: float,
                 order: np.ndarray, blocks: np.ndarray) -> None:
        if not T.symmetric:
            raise ValueError("the reduced model needs symmetric matrices")
        if not 0.0 < lo < hi:
            raise ValueError("0 < lo < hi is required")
        self.T, self.lo, self.hi, self.centre = T, float(lo), float(hi), math.sqrt(lo * hi)
        self.B, self.C = (np.asarray(X, float).reshape(T.n, -1) for X in (B, C))
        self.same = self.B.shape == self.C.shape and np.array_equal(self.B, self.C)
        self.matrices = [K for K, _ in T.parts] + ([] if T.C is None else [T.C]) + [T.M]
        g = np.array(T.moduli(1j * self.centre))
        if (g.imag < 0.0).any():
            raise ValueError("a part feeds the vibration (Im g < 0): no passive structure")
        self._loss = g.imag
        D = sum((a * K for a, (K, _) in zip(g.imag, T.parts, strict=True)), sp.csr_matrix((T.n, T.n)))
        D = D if T.C is None else D + self.centre * T.C
        self.proven = True
        self.factor = SupernodalCholesky(order, blocks)
        X = sp.csr_matrix(D)
        try:
            self._set(X)
        except (PivotError, ValueError, FloatingPointError):
            self.proven = False
            X = sp.csr_matrix(sum((abs(a) * K for a, (K, _) in zip(g, T.parts, strict=True)), sp.csr_matrix(T.M.shape))
                              + self.centre ** 2 * T.M)
            self.factor = SupernodalCholesky(order, blocks)
            self._set(X)
        self.X = X
        self.V = np.zeros((T.n, 0))
        self.small = [np.zeros((0, 0)) for _ in self.matrices]
        self._fixed = self.B if self.same else np.hstack([self.B, self.C])
        self.riesz = np.asarray(self.factor.solve(self._fixed)).reshape(self._fixed.shape)
        self._G00 = self._fixed.T @ self.riesz
        self._G0 = np.zeros((self._fixed.shape[1], len(self.matrices), 0))                   # fixed × (matrix, vector)
        self._G = np.zeros((len(self.matrices), 0, len(self.matrices), 0))
        self.solutions: list[float] = []
        self.accuracy = math.inf
        self._before: int | None = None

    def _set(self, X: sp.csr_matrix) -> None:
        X.sort_indices()
        self.factor.factor(sp.triu(X, format="csr"))
        d = X.diagonal()
        if not (d > 0.0).all():
            raise ValueError("not positive definite")
        x = np.random.default_rng(0).standard_normal((X.shape[0], 2))
        r = X @ np.asarray(self.factor.solve(x)) - x
        if not np.linalg.norm(r) <= 1e-6 * np.linalg.norm(x):                                   # singular to rounding
            raise ValueError("not positive definite")

    # ------------------------------------------------------------------------------------------------- the basis
    def add(self, A: np.ndarray) -> int:
        """Widen the basis by the real columns ``A``; the number that brought something new."""
        new: list[np.ndarray] = []
        XV = self.X @ self.V
        for a in np.asarray(A, float).T:
            size = math.sqrt(max(float(a @ (self.X @ a)), 0.0))
            if not (math.isfinite(size) and size > 0.0):
                continue
            r = a / size
            for _ in range(3):
                r = r - self.V @ (XV.T @ r)
                for q in new:
                    r = r - q * float(q @ (self.X @ r))
            d = math.sqrt(max(float(r @ (self.X @ r)), 0.0))
            if d > 1e-11:
                new.append(r / d)
        if not new:
            return 0
        N = np.stack(new, axis=1)
        k, r, q = len(self.matrices), self.V.shape[1], N.shape[1]
        AN = [np.asarray(A_ @ N) for A_ in self.matrices]
        W = [np.asarray(self.factor.solve(Z)).reshape(Z.shape) for Z in AN]                       # D⁻¹AN
        G0 = np.zeros((self._fixed.shape[1], k, r + q))
        G = np.zeros((k, r + q, k, r + q))
        G0[:, :, :r], G[:, :r, :, :r] = self._G0, self._G
        for i in range(k):
            G0[:, i, r:] = self.riesz.T @ AN[i]
            for j in range(k):
                G[i, r:, j, r:] = AN[i].T @ W[j]
                if r:
                    G[i, r:, j, :r] = (self.matrices[j] @ W[i]).T @ self.V
                    G[j, :r, i, r:] = G[i, r:, j, :r].T
        self._G0, self._G = G0, G
        for i, Z in enumerate(AN):
            off, own = self.V.T @ Z, 0.5 * (N.T @ Z + Z.T @ N)
            self.small[i] = np.block([[self.small[i], off], [off.T, own]]) if r else own
        self.V = np.hstack([self.V, N])
        return q

    # ---------------------------------------------------------------------------------------------- the response
    def _weights(self, w: np.ndarray) -> np.ndarray:
        """(matrices, frequencies): T(iω) = Σ_a θ_a A_a."""
        rows = [np.ones(w.size, complex) if g is None else np.asarray(g(1j * w), complex) for _, g in self.T.parts]
        return np.stack([*rows, *([] if self.T.C is None else [1j * w]), -w ** 2 + 0.0j])

    def coordinates(self, w: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """(θ (matrices, ω), y_b (ω, r, m), y_c (ω, r, p), H̃ (ω, p, m)): Vy_b and Vy_c are the answers to the forces and
        to the places, T = Σ_a θ_a A_a."""
        th = self._weights(w)
        A = np.einsum("aw,aij->wij", th, np.stack(self.small), optimize=True)
        b, c = self.V.T @ self.B, self.V.T @ self.C
        Y = np.linalg.solve(A, np.broadcast_to(np.hstack([b, c]), (w.size, b.shape[0], b.shape[1] + c.shape[1])))
        yb, yc = Y[:, :, :b.shape[1]], Y[:, :, b.shape[1]:]
        return th, yb, yc, np.einsum("ip,wim->wpm", c, yb)

    def value(self, omega: Any) -> np.ndarray:
        """H̃ (places, forces, frequencies)."""
        w = np.atleast_1d(np.asarray(omega, float))
        return np.concatenate([np.moveaxis(self.coordinates(x)[3], 0, -1) for x in _pieces(w)], axis=-1)

    def _norms(self, th: np.ndarray, y: np.ndarray, first: int) -> np.ndarray:
        """‖b − TVy‖ in D⁻¹, (ω, columns), for the fixed columns from ``first`` on."""
        z = np.einsum("aw,wrm->warm", th, y)                                                     # weights of A_aV
        q = np.arange(first, first + y.shape[2])
        out = np.diag(self._G00)[q] - 2.0 * np.einsum("mar,warm->wm", self._G0[q], z, optimize=True).real
        Gz = np.einsum("arbs,wbsm->warm", self._G, z, optimize=True)
        out = out + np.einsum("warm,warm->wm", z.conj(), Gz).real
        size = np.diag(self._G00)[q] + np.einsum("warm,warm->wm", z.conj(), Gz).real
        return np.asarray(np.sqrt(np.maximum(out, 0.0) + 1e-15 * size))                       # rounding of the sums

    def bound(self, omega: Any) -> np.ndarray:
        """(places, forces, frequencies): the error is not larger; infinite where nothing can be proven."""
        w = np.atleast_1d(np.asarray(omega, float))
        if not self.proven:
            return np.full((self.C.shape[1], self.B.shape[1], w.size), np.inf)
        out = []
        for x in _pieces(w):
            th, yb, yc, _ = self.coordinates(x)
            nb = self._norms(th, yb, 0)
            nc = nb if self.same else self._norms(th, yc, self.B.shape[1])
            ratio = np.full(x.size, np.inf)
            for a, loss in zip(th, self._loss, strict=False):
                if loss > 0.0:
                    ratio = np.minimum(ratio, a.imag / loss)
            if self.T.C is not None:
                ratio = np.minimum(ratio, x / self.centre)
            out.append(np.einsum("wp,wm->pmw", nc, nb) / np.maximum(ratio, 1e-300))
        return np.concatenate(out, axis=-1)

    def change(self, omega: Any) -> np.ndarray:
        """|H̃ − H̃ before the last full solution| (places, forces, frequencies): an estimate, not a bound."""
        w = np.atleast_1d(np.asarray(omega, float))
        if self._before is None:
            return np.full((self.C.shape[1], self.B.shape[1], w.size), np.inf)
        r = self._before
        S, V = self.small, self.V
        now = self.value(w)
        self.small, self.V = [A[:r, :r] for A in S], V[:, :r]
        try:
            return np.abs(now - self.value(w))
        finally:
            self.small, self.V = S, V

    # ------------------------------------------------------------------------------------------------- frequencies
    def grid(self) -> np.ndarray:
        """Frequencies of the band, dense next to the resonances of the small model."""
        k = len(self.T.parts)
        g = np.array(self.T.moduli(1j * self.centre))
        A = sum((a.real * S for a, S in zip(g, self.small[:k], strict=True)), np.zeros_like(self.small[-1]))
        lam, Y = sla.eigh(0.5 * (A + A.T), self.small[-1])
        on = (lam > (0.5 * self.lo) ** 2) & (lam < (2.0 * self.hi) ** 2)
        lam, Y = lam[on], Y[:, on]
        lose = sum((a.imag * np.einsum("ij,ik,kj->j", Y, S, Y, optimize=True)
                    for a, S in zip(g, self.small[:k], strict=True)), np.zeros(lam.size))
        w = np.sqrt(lam)
        if self.T.C is not None:
            lose = lose + w * np.einsum("ij,ik,kj->j", Y, self.small[k], Y, optimize=True)
        half = np.maximum(0.5 * lose / np.maximum(w, 1e-300), 1e-9 * w)
        x = (w[:, None] + half[:, None] * np.sinh(np.linspace(-7.0, 7.0, 141))).ravel()
        x = np.concatenate([np.linspace(self.lo, self.hi, 401), x])
        return np.unique(np.clip(x, self.lo, self.hi))

    def solve_at(self, omega: float) -> np.ndarray:
        """The full solution at one frequency, added to the basis; returns H there (places, forces)."""
        U = self.T.factor(1j * float(omega)).solve(self._fixed)
        self._before = self.V.shape[1]
        self.add(np.hstack([U.real, U.imag]))
        self.solutions.append(float(omega))
        return np.asarray(self.C.T @ U[:, :self.B.shape[1]])

    # ----------------------------------------------------------------------------------------------- largest value
    def arc(self, lo: np.ndarray, hi: np.ndarray, order: int = 0) -> tuple[Arc, np.ndarray]:
        """(iω)^``order`` H̃ on intervals, as :class:`~toporlogy.solvers.enclosure.Arc`."""
        w = Arc.variable(lo, hi)
        m, h = 1j * w.value.real, w.h
        parts = []
        for _, g in self.T.parts:
            if g is None:
                parts.append(Arc.constant(1.0, w))
            else:
                parts.append(Arc(np.asarray(g(m), complex), 1j * np.asarray(g.rate(m), complex),
                                 0.5 * h * h * g.curvature(lo, hi), h))
        parts += [] if self.T.C is None else [1j * w]
        parts.append(-(w * w))
        S = np.stack(self.small)
        A0, A1 = (np.einsum("aw,aij->wij", np.stack([getattr(p, n) for p in parts]), S, optimize=True)
                  for n in ("value", "slope"))
        size = np.array([np.linalg.norm(s, 2) for s in self.small])
        rho = np.einsum("aw,a->w", np.stack([p.rest for p in parts]), size)
        P = np.linalg.inv(A0)
        b, c = self.V.T @ self.B, self.V.T @ self.C
        Pb, cP = P @ b, np.einsum("ip,wij->wpj", c, P)
        PA = P @ A1
        norm = np.linalg.norm(P, 2, axis=(1, 2))
        U = np.linalg.norm(PA, 2, axis=(1, 2)) * h + norm * rho                            # |T₀⁻¹(T₁δ + R)|
        H0, H1 = cP @ b, -(cP @ A1 @ Pb)
        nb, nc = np.linalg.norm(Pb, axis=1), np.linalg.norm(cP, axis=2)                      # (ω, m), (ω, p)
        nA = np.linalg.norm(A1 @ Pb, axis=1) * h[:, None] + rho[:, None] * nb
        nL = np.linalg.norm(cP @ A1, axis=2) * h[:, None] + rho[:, None] * nc
        with np.errstate(divide="ignore", invalid="ignore"):
            inner = np.where(U < 1.0, norm / np.where(U < 1.0, 1.0 - U, 1.0), np.inf)
            rest = np.einsum("wp,wm->wpm", nc, nb) * rho[:, None, None] + np.einsum(
                "wp,wm->wpm", nL, nA) * inner[:, None, None]
        rest = np.where(np.isnan(rest), np.inf, rest)
        H = Arc(np.moveaxis(H0, 0, -1), np.moveaxis(H1, 0, -1), np.moveaxis(rest, 0, -1), h)
        return H * (1j * w).power(order), np.zeros(lo.shape)

    def largest(self, order: int = 0, rtol: float = 1e-4, offset: Any = 0.0) -> BandMaximum:
        """The largest spectral norm of ``offset`` + (iω)^``order`` H over the band: enclosed for the small model on the
        whole band, widened by the largest bound on :meth:`grid` (module notes)."""
        x = self.grid()
        add = np.broadcast_to(np.asarray(offset, float), (self.C.shape[1], self.B.shape[1]))[:, :, None]

        def on(a: np.ndarray, b: np.ndarray) -> tuple[Arc, np.ndarray]:
            f, out = self.arc(a, b, order)
            return f + add, out
        top = largest_over(on, self.lo, self.hi, rtol, x[::4])
        e = float((np.sqrt((self.bound(x) ** 2).sum(axis=(0, 1))) * x ** order).max())
        at = float(np.sqrt((self.bound(top.at) ** 2).sum()) * top.at ** order)
        return BandMaximum(top.value, top.at, max(top.value - at, 0.0), top.upper + e, top.evaluations, top.between)


def _pieces(w: np.ndarray, size: int = 400) -> list[np.ndarray]:
    return np.array_split(w, max(1, math.ceil(w.size / size)))


@cite("grimme_1997", note="moments of a transfer function from solutions at chosen frequencies")
@cite("rozza_2008", note="greedy choice with a bound from residuals; the bound with the dissipation is derived here")
def reduce_response(T: DynamicStiffness, B: np.ndarray, C: np.ndarray, lo: float, hi: float, order: np.ndarray,
                    blocks: np.ndarray, rtol: float = 1e-6, start: Sequence[np.ndarray] = (), most: int = 60,
                    krylov: int = 0) -> ReducedResponse:
    """The small model whose bound on its grid is at most ``rtol`` times the largest response of each force and place,
    or at rounding. ``start``: real vectors for the beginning (modes, static answers), ``krylov``: number of further
    real ones for each force and place (module notes). ``most``: full solutions at most. ``order`` and ``blocks``:
    elimination order of the unknowns for the real factor."""
    m = ReducedResponse(T, B, C, lo, hi, order, blocks)
    for A in start:
        m.add(A)
    W = m.riesz
    for _ in range(int(krylov)):
        m.add(W)
        W = np.asarray(m.factor.solve(np.asarray(T.M @ W))).reshape(W.shape)
        W = W / np.maximum(np.linalg.norm(W, axis=0), 1e-300)
    if not m.V.shape[1]:
        m.solve_at(m.centre)
    m.accuracy = rtol
    while True:
        x = m.grid()
        H = np.maximum(np.abs(m.value(x)).max(axis=-1), 1e-300)[:, :, None]

        def ratio(w: np.ndarray, H: np.ndarray = H) -> np.ndarray:
            err = m.bound(w) if m.proven else m.change(w)
            return np.asarray((err / (m.accuracy * H)).max(axis=(0, 1)))
        q = ratio(x)
        j = int(np.argmax(q))
        if q[j] <= 1.0 and (m.proven or len(m.solutions) >= 2):
            return m
        if len(m.solutions) >= most:
            raise RuntimeError(f"after {most} full solutions the error at ω = {x[j]:.6g} is still {q[j]:.1e} times the "
                               "tolerance")
        if not math.isfinite(q[j]):
            j = int(np.argmin(np.abs(x - (m.centre if not m.solutions else (
                m.lo if len(m.solutions) == 1 else m.hi)))))
        m.solve_at(float(x[j]))
        if m.proven:                                   # what is left where the full solution is known is rounding
            left = float(ratio(x[j:j + 1])[0])
            m.accuracy *= max(1.0, 4.0 * left)
