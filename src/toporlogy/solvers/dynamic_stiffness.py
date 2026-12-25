"""The dynamic stiffness T(s) = s²M + sC + Σ_m g_m(s) K_m of a linear structure, its factors and its energy.

A motion u e^{st} needs the force T(s)u e^{st}. Each stiffness K_m comes with the modulus function g_m of its material
(:mod:`toporlogy.core.damping`; None: elastic, g = 1), so that several materials with a damping of their own, viscous
dampers C and gyroscopic terms (a skew part of C) stand in one operator. Harmonic motion is s = iω.

The matrices are stored on one common pattern and in the elimination order once; a new s costs a sum of arrays and a
factorisation. The factor is SuperLU's with diagonal pivots preferred and one step of refinement; a solution whose
backward error is above 1e-11 is refused.

**Work.** In one cycle of u(t) = Re(u e^{iωt}) the force puts in W = π Im(fᵀū), and the structure takes
π Σ_m Im g_m(iω) uᴴK_m u + πω uᴴCu. Both are equal for the exact solution; for passive materials no term is negative.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

__all__ = ["DynamicStiffness", "SingularDynamicStiffness", "work_given"]


class SingularDynamicStiffness(RuntimeError):
    """T(s) has no accurate factor: s is a pole, or an undamped resonance is hit."""


class _Factor:
    """T(s)⁻¹ and T(s)⁻ᴴ from ``A``, the matrix in the elimination ``order``."""

    def __init__(self, A: sp.csc_matrix, order: np.ndarray, symmetric: bool, s: complex) -> None:
        self.A, self.order = A, order
        self.size = float(abs(A).sum(axis=0).max())
        options: dict[str, Any] = {"SymmetricMode": True} if symmetric else {}
        try:
            self.lu = spla.splu(self.A, permc_spec="NATURAL", diag_pivot_thresh=0.01, options=options)
        except RuntimeError as e:
            raise SingularDynamicStiffness(f"T(s) is singular at s = {s:.6g} (an undamped resonance?)") from e
        self.s = s

    def solve(self, B: np.ndarray, adjoint: bool = False) -> np.ndarray:
        """T⁻¹B, or T⁻ᴴB with ``adjoint``; shape of ``B``."""
        p, t = self.order, "H" if adjoint else "N"
        b = np.asarray(B, complex).reshape(self.A.shape[0], -1)[p]
        A = self.A.conj().T if adjoint else self.A
        x = self.lu.solve(b, t)
        x = x + self.lu.solve(b - A @ x, t)
        r = np.linalg.norm(b - A @ x, axis=0)
        size = self.size * np.linalg.norm(x, axis=0) + np.linalg.norm(b, axis=0)
        if not (r <= 1e-11 * np.maximum(size, 1e-300)).all():
            raise SingularDynamicStiffness(f"T(s) cannot be solved accurately at s = {self.s:.6g} (backward error "
                                           f"{float((r / np.maximum(size, 1e-300)).max()):.1e})")
        out = np.empty_like(x)
        out[p] = x
        return np.asarray(out.reshape(np.shape(B)))


class DynamicStiffness:
    """T(s) for the mass ``M``, the ``parts`` (K_m, g_m) and the viscous matrix ``C`` (None: none), all (n, n).
    ``order``: elimination order of the unknowns; without it one is found from the pattern. ``n_factor`` counts the
    factorisations."""

    def __init__(self, M: Any, parts: Sequence[tuple[Any, Any]], C: Any = None, order: np.ndarray | None = None
                 ) -> None:
        if not parts:
            raise ValueError("at least one stiffness is required")
        self.M = sp.csr_matrix(M, dtype=float)
        self.parts = [(sp.csr_matrix(K, dtype=float), g) for K, g in parts]
        self.C = None if C is None else sp.csr_matrix(C, dtype=float)
        every = [self.M, *(K for K, _ in self.parts), *([] if self.C is None else [self.C])]
        n = self.M.shape[0]
        for A in every:
            if A.shape != (n, n):
                raise ValueError(f"all matrices must be ({n}, {n}), got {A.shape}")
            if not np.isfinite(A.data).all():
                raise ValueError("a matrix contains NaN or Inf")
        self.n = n
        self.symmetric = all(not A.nnz or float(abs(A - A.T).max()) <= 1e-12 * float(abs(A).max()) for A in every)
        P = sp.csr_matrix(sum(abs(A) for A in every) + sp.identity(n))
        P = sp.csr_matrix(P + P.T)
        P.sort_indices()
        if order is None:
            order = np.asarray(sp.csgraph.reverse_cuthill_mckee(P, symmetric_mode=True), np.int64)
        self._order = np.asarray(order, np.int64)
        if not np.array_equal(np.sort(self._order), np.arange(n)):
            raise ValueError("the order must name each unknown once")
        key = np.repeat(np.arange(n), np.diff(P.indptr)) * n + P.indices
        tags = sp.csr_matrix((np.arange(1, P.nnz + 1), P.indices, P.indptr), shape=(n, n))
        Q = sp.csc_matrix(tags[self._order][:, self._order])
        self._pattern, take = Q, Q.data.astype(np.int64) - 1

        def on(A: sp.csr_matrix) -> np.ndarray:
            A = sp.csr_matrix(A)
            A.sum_duplicates()
            v = np.zeros(P.nnz)
            v[np.searchsorted(key, np.repeat(np.arange(n), np.diff(A.indptr)) * n + A.indices)] = A.data
            return np.asarray(v[take])
        self._m, self._c = on(self.M), None if self.C is None else on(self.C)
        self._k = [on(K) for K, _ in self.parts]
        self.n_factor = 0

    # ----------------------------------------------------------------------------------------------- matrices
    def moduli(self, s: complex) -> list[complex]:
        """g_m(s) of all parts."""
        return [1.0 + 0.0j if g is None else complex(g(s)) for _, g in self.parts]

    def _sum(self, m: complex, c: complex, k: Sequence[complex]) -> sp.csc_matrix:
        v = m * self._m.astype(complex) + (0.0 if self._c is None else c * self._c)
        for a, x in zip(k, self._k, strict=True):
            v = v + a * x
        return sp.csc_matrix((v, self._pattern.indices, self._pattern.indptr), shape=(self.n, self.n))

    def _permuted(self, s: complex) -> sp.csc_matrix:
        return self._sum(s * s, s, self.moduli(s))

    def _back(self, A: sp.csc_matrix) -> sp.csr_matrix:
        q = np.empty(self.n, np.int64)
        q[self._order] = np.arange(self.n)
        return sp.csr_matrix(sp.csr_matrix(A)[q][:, q])

    def matrix(self, s: complex) -> sp.csr_matrix:
        """T(s)."""
        return self._back(self._permuted(complex(s)))

    def rate(self, s: complex) -> sp.csr_matrix:
        """dT/ds."""
        s = complex(s)
        return self._back(self._sum(2.0 * s, 1.0, [0.0j if g is None else complex(g.rate(s)) for _, g in self.parts]))

    # ------------------------------------------------------------------------------------------------ solutions
    def factor(self, s: complex) -> _Factor:
        """The factor of T(s), with ``solve(B, adjoint=False)``; :class:`SingularDynamicStiffness` at a pole."""
        self.n_factor += 1
        return _Factor(self._permuted(complex(s)), self._order, self.symmetric, complex(s))

    def solve(self, s: complex, B: np.ndarray) -> np.ndarray:
        """T(s)⁻¹B."""
        return self.factor(s).solve(B)

    def driven(self, s: complex, dofs: Any, motion: np.ndarray, F: np.ndarray | None = None
               ) -> tuple[np.ndarray, np.ndarray]:
        """(u, f): the motion of all unknowns when ``dofs`` are moved by ``motion`` (nd,) or (nd, nc), and the forces on
        them that this takes; ``F``: further forces on the other unknowns."""
        d = np.asarray(dofs, np.int64)
        if np.unique(d).size != d.size or not d.size:
            raise ValueError("the driven unknowns must be named once each")
        x = np.asarray(motion, complex).reshape(d.size, -1)
        rest = np.ones(self.n, bool)
        rest[d] = False
        A = self.matrix(s)
        U = np.zeros((self.n, x.shape[1]), complex)
        U[d] = x
        f = np.zeros_like(U) if F is None else np.asarray(F, complex).reshape(self.n, -1) * np.ones((1, x.shape[1]))
        b = (f - A @ U)[rest]
        order = (np.cumsum(rest) - 1)[self._order[rest[self._order]]]
        R = sp.csc_matrix(sp.csr_matrix(A[rest][:, rest])[order][:, order])
        self.n_factor += 1
        U[rest] = _Factor(R, order, self.symmetric, complex(s)).solve(b)
        out = (A @ U - f)[d]
        shape = np.shape(motion)[1:]
        return U.reshape(self.n, *shape), np.asarray(out).reshape(d.size, *shape)

    # --------------------------------------------------------------------------------------------------- energy
    def work_taken(self, omega: float, U: np.ndarray) -> np.ndarray:
        """Energy (n_parts + 1, nc) that each part, and the viscous matrix last, takes in one cycle of the motion
        ``U`` (n,) or (n, nc)."""
        V = np.asarray(U, complex).reshape(self.n, -1)

        def form(A: Any) -> np.ndarray:
            return np.asarray(np.einsum("ij,ij->j", V.real, A @ V.real) + np.einsum("ij,ij->j", V.imag, A @ V.imag))
        g = self.moduli(1j * float(omega))
        rows = [math.pi * a.imag * form(K) for a, (K, _) in zip(g, self.parts, strict=True)]
        rows.append(np.zeros(V.shape[1]) if self.C is None else math.pi * float(omega) * form(self.C))
        return np.asarray(rows)


def work_given(F: np.ndarray, U: np.ndarray) -> np.ndarray:
    """π Im(fᵀū), the energy that the force ``F`` puts into the motion ``U`` in one cycle, for every case."""
    f, u = np.asarray(F, complex), np.asarray(U, complex)
    f, u = f.reshape(f.shape[0], -1), u.reshape(u.shape[0], -1)
    return np.asarray(math.pi * np.einsum("ij,ij->j", f, u.conj()).imag)
