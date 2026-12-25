"""Large displacements of an elastic solid on a few shapes, without an approximation of the polynomials.

With the Green–Lagrange strain E = sym H + ½HᵀH, H = ∇u, and the law S = D E (St. Venant–Kirchhoff) the energy
½∫ E : D : E is a polynomial of degree four in the displacements and the internal force one of degree three::

    f(u) = K u + f₂(u) + f₃(u),     f₂: S₂ + H S₁,   f₃: H S₂,     S₁ = D sym H,  S₂ = D ½HᵀH.

On shapes V, u = V q, the strain is linear in y(q) = (q_i, q_i q_j), so that the energy is ½ yᵀG y with **one** small
matrix G = ∫PᵀDP that is computed once (:class:`CubicModel`). Force, stiffness and energy of the small model are those
of the mesh, restricted to V; no coefficients are fitted.

**Which shapes.** A thin part that bends pulls at its supports, and that pull is a motion in its plane of second order.
A model with bending modes alone forbids it and is far too stiff. The motion follows from statics: to second order in q
the rest of the structure answers with −K⁻¹f₂(v_i, v_j), so that these vectors (static derivatives of the modes) join
the modes (:meth:`StVKSolid.shapes`). For three modes these are six vectors. They hold as long as the answer in the
plane is fast against the bending, that is for thin parts.

**Limits.** Large rotations are fine, large strains are not: the law is that of small strains and softens in strong
compression. Solids and plane problems; the material is elastic, damping comes from outside. A basis from the modes at
rest describes motions near rest: a snap to another shape needs shapes from there.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.tensor import voigt_pairs
from toporlogy.fem.buckling import gauss_operators
from toporlogy.references import cite
from toporlogy.solvers.gyroscopic import mass_orthonormal
from toporlogy.solvers.periodic import NonlinearSystem

__all__ = ["CubicModel", "StVKSolid"]


class StVKSolid:
    """The solid behind ``model`` (:class:`~toporlogy.fem.modal.Modal` with plain Q4 or H8 elements, or its mesh form
    with any solid element) with large displacements; ``E``, ``rho``: moduli and densities of the elements."""

    def __init__(self, model: Any, E: Any = 1.0, rho: Any = 1.0) -> None:
        self.model = model
        e, r = (np.broadcast_to(np.asarray(v, float), (model.n_elements,)).copy() for v in (E, rho))
        el = model.elastic
        if hasattr(el, "linear_buckling"):                                                              # general mesh
            b = el.linear_buckling()
            self.dN, self.dV = np.asarray(b._dN), np.asarray(b._dV) * e[:, None]
            self.D = np.asarray(b._D)
        else:
            if model.element not in ("Q4", "H8") or model.ke_index is not None:
                raise ValueError(f"large displacements on the grid need plain Q4 or H8 elements of one material, got "
                                 f"{model.element} (its added modes have no displacement); thin parts bend better on a "
                                 "mesh of Q9, T6 or T10 elements")
            d = model.domain
            dN, _, w = gauss_operators(d.dim)                                                        # unit element
            ne = model.n_elements
            self.dN = np.broadcast_to(dN.transpose(0, 2, 1)[None] / d.h, (ne, len(w), dN.shape[2], d.dim))
            size = d.h ** d.dim * (d.thickness if d.dim == 2 else 1.0)
            self.dV = w[None] * size * e[:, None]
            self.D = np.broadcast_to(np.asarray(el.D), (ne, *np.shape(el.D)[-2:]))
        self.dim = self.dN.shape[3]
        self.edof, self.free, self.ndof = model.edof, np.asarray(model.free), int(model.domain.ndof)
        self.pairs = voigt_pairs(self.dim)
        self.M = sp.csr_matrix(model.mass_matrix(r))
        #: stiffness at rest from the same points as everything here; on curved cells it differs a little from the
        #: model's own, which has another rule
        self.K = self.tangent(np.zeros(self.ndof))

    # --------------------------------------------------------------------------------------------- at the points
    def _gradient(self, u: np.ndarray) -> np.ndarray:
        """H (ne, nq, dim, dim) = ∂u_i/∂X_j."""
        U = np.asarray(u, float)[self.edof].reshape(len(self.edof), -1, self.dim)
        return np.einsum("eqnj,eni->eqij", self.dN, U)

    def _voigt(self, A: np.ndarray) -> np.ndarray:
        """(…, nv) of A + Aᵀ over two, with doubled shears."""
        return np.stack([A[..., i, i] if i == j else A[..., i, j] + A[..., j, i] for i, j in self.pairs], axis=-1)

    def _stress(self, e: np.ndarray) -> np.ndarray:
        s = np.einsum("evw,eqw->eqv", self.D, e)
        out = np.zeros((*s.shape[:2], self.dim, self.dim))
        for v, (i, j) in enumerate(self.pairs):
            out[..., i, j] = out[..., j, i] = s[..., v]
        return out

    def _nodal(self, P: np.ndarray) -> np.ndarray:
        fe = np.einsum("eqnj,eqij,eq->eni", self.dN, P, self.dV)
        return np.bincount(self.edof.ravel(), weights=fe.reshape(len(fe), -1).ravel(), minlength=self.ndof)

    # -------------------------------------------------------------------------------------------- the whole solid
    def whole(self, x: np.ndarray) -> np.ndarray:
        """(ndof, …) from the free degrees of freedom, zero at the supports."""
        u = np.zeros((self.ndof, *np.shape(x)[1:]))
        u[self.free] = x
        return u

    def parts(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(K u, f₂(u), f₃(u)) over all degrees of freedom."""
        H = self._gradient(u)
        S1 = self._stress(self._voigt(H))
        S2 = self._stress(0.5 * self._voigt(np.einsum("eqki,eqkj->eqij", H, H)))
        return self._nodal(S1), self._nodal(S2 + H @ S1), self._nodal(H @ S2)

    def force(self, u: np.ndarray) -> np.ndarray:
        """Internal force over all degrees of freedom."""
        a, b, c = self.parts(u)
        return a + b + c

    def energy(self, u: np.ndarray) -> float:
        H = self._gradient(u)
        e = self._voigt(H) + 0.5 * self._voigt(np.einsum("eqki,eqkj->eqij", H, H))
        return 0.5 * float(np.einsum("eqv,evw,eqw,eq->", e, self.D, e, self.dV))

    def tangent(self, u: np.ndarray) -> sp.csr_matrix:
        """df/du (free, free)."""
        H = self._gradient(u)
        S = self._stress(self._voigt(H) + 0.5 * self._voigt(np.einsum("eqki,eqkj->eqij", H, H)))
        F = H + np.eye(self.dim)
        ne, nq, nn, dim = self.dN.shape
        B = np.stack([np.einsum("eqn,eqk->eqnk", self.dN[..., i], F[..., j]) * (0.5 if i == j else 1.0)
                      + np.einsum("eqn,eqk->eqnk", self.dN[..., j], F[..., i]) * (0.5 if i == j else 1.0)
                      for i, j in self.pairs], axis=2).reshape(ne, nq, len(self.pairs), nn * dim)
        ke = np.einsum("eqva,evw,eqwb,eq->eab", B, self.D, B, self.dV, optimize=True)
        g = np.einsum("eqni,eqij,eqmj,eq->enm", self.dN, S, self.dN, self.dV, optimize=True)
        for c in range(dim):
            ke[:, c::dim, c::dim] += g
        nl = nn * dim
        i, j = np.repeat(self.edof, nl, axis=1).ravel(), np.tile(self.edof, (1, nl)).ravel()
        K = sp.coo_matrix((ke.ravel(), (i, j)), shape=(self.ndof, self.ndof)).tocsr()
        return sp.csr_matrix(K[self.free][:, self.free])

    # ----------------------------------------------------------------------------------------------------- shapes
    @cite("idelsohn_cardona_1985", note="derivatives of modes as shapes; the static form follows from the second order "
                                        "of the equations (module notes)")
    def shapes(self, modes: np.ndarray, solve: Any, pairs: Sequence[tuple[int, int]] | None = None) -> np.ndarray:
        """(ndof, r): the ``modes`` (ndof, k) and the static answers −K⁻¹f₂(v_i, v_j) of all pairs (or ``pairs``),
        M-orthonormal; ``solve(b)`` = K⁻¹b on the free degrees of freedom."""
        P = np.asarray(modes, float).reshape(self.ndof, -1)
        k = P.shape[1]
        P = P / np.abs(P).max(axis=0)
        one = [self.parts(P[:, i])[1] for i in range(k)]
        todo = [(i, j) for i in range(k) for j in range(i, k)] if pairs is None else list(pairs)
        W = np.column_stack([one[i] if i == j else self.parts(P[:, i] + P[:, j])[1] - one[i] - one[j]
                             for i, j in todo]) if todo else np.zeros((self.ndof, 0))
        X = -np.column_stack([np.asarray(solve(w)).reshape(-1) for w in W[self.free].T]) if todo else np.zeros(
            (self.free.size, 0))
        size = np.sqrt(np.maximum(np.einsum("ni,ni->i", X, np.asarray(self.M @ X)), 0.0))
        X = X[:, size > 1e-10 * max(float(size.max()) if size.size else 0.0, 1e-300)]
        V = mass_orthonormal(np.zeros((self.free.size, 0)), np.hstack([P[self.free], X]), self.M)
        out = np.zeros((self.ndof, V.shape[1]))
        out[self.free] = V
        return out

    def on(self, V: np.ndarray) -> CubicModel:
        """The small model on the shapes ``V`` (ndof, r)."""
        V = np.asarray(V, float).reshape(self.ndof, -1)
        r, (ne, nq) = V.shape[1], self.dN.shape[:2]
        I, J = np.triu_indices(r)
        G = np.zeros((r + I.size,) * 2)
        nv = len(self.pairs)
        block = max(1, int(2e7 // (nq * nv * (r + I.size))))
        for a in range(0, ne, block):
            s = slice(a, a + block)
            U = V[self.edof[s]].reshape(-1, self.dN.shape[2], self.dim, r)
            H = np.einsum("eqnj,enir->eqijr", self.dN[s], U)
            L = np.stack([H[..., i, i, :] if i == j else H[..., i, j, :] + H[..., j, i, :] for i, j in self.pairs], 2)
            Q = np.stack([np.einsum("eqkp,eqkp->eqp", H[:, :, :, i, I], H[:, :, :, j, J]) if i == j else
                          np.einsum("eqkp,eqkp->eqp", H[:, :, :, i, I], H[:, :, :, j, J])
                          + np.einsum("eqkp,eqkp->eqp", H[:, :, :, j, I], H[:, :, :, i, J]) for i, j in self.pairs], 2)
            P = np.concatenate([L, Q], axis=3)                                               # (e, q, v, r + pairs)
            X = np.einsum("evw,eqwp,eq->eqvp", self.D[s], P, self.dV[s], optimize=True)
            G += P.reshape(-1, G.shape[0]).T @ X.reshape(-1, G.shape[0])
        F = V[self.free]
        return CubicModel(V, F.T @ (self.M @ F), 0.5 * (G + G.T))

    def system(self, C: Any = None) -> NonlinearSystem:
        """All free degrees of freedom as a :class:`~toporlogy.solvers.periodic.NonlinearSystem`: for small meshes, to
        check a small model."""
        n, fr = self.free.size, self.free

        def force(Q: np.ndarray, V: np.ndarray, tau: np.ndarray) -> np.ndarray:
            return np.column_stack([(b + c)[fr] for _, b, c in (self.parts(self.whole(q)) for q in Q.T)])

        def tangent(Q: np.ndarray, V: np.ndarray, tau: np.ndarray) -> tuple[np.ndarray, None]:
            return np.stack([(self.tangent(self.whole(q)) - self.K).toarray() for q in Q.T], axis=2), None
        return NonlinearSystem(self.M.toarray(), np.zeros((n, n)) if C is None else np.asarray(C, float),
                               self.K.toarray(), force, tangent, None, 3)


@dataclass(frozen=True)
class CubicModel:
    """``shapes`` V (ndof, r), mass ``M`` (r, r) and the matrix ``G`` of the energy ½ yᵀG y, y = (q_i; c_ij q_i q_j for
    i ≤ j) with c = ½ on equal indices and 1 otherwise."""

    shapes: np.ndarray
    M: np.ndarray
    G: np.ndarray

    def __post_init__(self) -> None:
        r = self.r
        I, J = np.triu_indices(r)
        A = np.zeros((I.size, r, r))                                              # ∂y_p/∂q_m = Σ_l A_pml q_l
        p, c = np.arange(I.size), np.where(I == J, 0.5, 1.0)
        A[p, I, J] += c
        A[p, J, I] += c
        object.__setattr__(self, "_A", A)

    @property
    def r(self) -> int:
        return int(self.shapes.shape[1])

    @property
    def K(self) -> np.ndarray:
        """Stiffness at rest (r, r)."""
        return self.G[:self.r, :self.r]

    def _pairs(self, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(∂y₂/∂q (pairs, r, N), y₂ (pairs, N))."""
        A: np.ndarray = self._A                                                             # type: ignore[attr-defined]
        dY = np.einsum("pml,lt->pmt", A, Q)
        return dY, 0.5 * np.einsum("pmt,mt->pt", dY, Q)

    def force(self, Q: np.ndarray, V: Any = None, tau: Any = None) -> np.ndarray:
        """Internal force less K q (r, N)."""
        r, q = self.r, np.asarray(Q, float)
        dY, y = self._pairs(q)
        s1, s2 = self.G[:r, r:] @ y, self.G[r:, :r] @ q + self.G[r:, r:] @ y
        return np.asarray(s1 + np.einsum("pmt,pt->mt", dY, s2))

    def tangent(self, Q: np.ndarray, V: Any = None, tau: Any = None) -> tuple[np.ndarray, None]:
        """(its derivative (r, r, N), None)."""
        r, q = self.r, np.asarray(Q, float)
        dY, y = self._pairs(q)
        s2 = self.G[r:, :r] @ q + self.G[r:, r:] @ y
        X = np.einsum("mp,pnt->mnt", self.G[:r, r:], dY)
        A: np.ndarray = self._A                                                             # type: ignore[attr-defined]
        Z = np.einsum("pmt,pq,qnt->mnt", dY, self.G[r:, r:], dY, optimize=True)
        return np.asarray(X + X.transpose(1, 0, 2) + Z + np.einsum("pmn,pt->mnt", A, s2)), None

    def energy(self, Q: np.ndarray) -> np.ndarray:
        """Strain energy (N,), the part of K included."""
        q = np.asarray(Q, float).reshape(self.r, -1)
        y = np.vstack([q, self._pairs(q)[1]])
        return np.asarray(0.5 * np.einsum("at,ab,bt->t", y, self.G, y))

    def system(self, ratios: Any = 0.0) -> NonlinearSystem:
        """With damping ``ratios`` of the linear modes of the small model (one number, or r)."""
        lam, X = np.linalg.eigh(np.linalg.solve(np.linalg.cholesky(self.M), np.linalg.solve(np.linalg.cholesky(
            self.M), self.K).T))
        Y = np.linalg.solve(np.linalg.cholesky(self.M).T, X)
        z = np.broadcast_to(np.asarray(ratios, float), lam.shape)
        W = self.M @ Y
        C = W @ np.diag(2.0 * z * np.sqrt(np.maximum(lam, 0.0))) @ W.T
        return NonlinearSystem(self.M, C, self.K, self.force, self.tangent, None, 3)

    def load(self, f: Any) -> np.ndarray:
        """(r,) load on the small model from forces (ndof,)."""
        return np.asarray(self.shapes.T @ np.asarray(f, float))

    def static(self, load: Any, start: Any = None, tol: float = 1e-12) -> np.ndarray:
        """q (r,) of the equilibrium under the load (r,) near ``start``, by Newton's method."""
        p, q = np.asarray(load, float), np.zeros(self.r) if start is None else np.asarray(start, float).copy()
        for _ in range(60):
            g = self.K @ q + self.force(q[:, None])[:, 0] - p
            if np.abs(g).max() <= tol * max(float(np.abs(p).max()), float(np.abs(self.K @ q).max()), 1e-300):
                return q
            q = q - np.linalg.solve(self.K + self.tangent(q[:, None])[0][:, :, 0], g)
            if not math.isfinite(float(np.abs(q).max())):
                break
        raise RuntimeError("no equilibrium found from this start: raise the load in steps")
