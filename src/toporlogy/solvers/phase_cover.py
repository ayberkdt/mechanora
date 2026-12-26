"""Eigenvalues of a Hermitian pencil that depends on phases, bounded for all phases at once.

The waves u(x + L_j) = e^{iφ_j} u(x) of a structure of equal cells are the eigenvectors of ::

    K(φ) = Σ_e T_e(φ)ᴴ K_e T_e(φ),   M(φ) = Σ_e T_e(φ)ᴴ M_e T_e(φ),   K(φ) x = λ M(φ) x,   λ₁(φ) ≤ λ₂(φ) ≤ …

with real symmetric K_e, M_e ⪰ 0 and T_e = diag(e^{is·φ}) on the unknowns of element e, s the integer steps to the
cell in which the element meets them. Wanted: λ_n(φ) < s, or λ_{n+1}(φ) > s, for **every** φ. The proof covers the
phases with boxes |φ_j − φ⁰_j| ≤ h_j and decides each from the waves of its centre.

**Gauge.** Every group of unknowns b (all components of a node, the moments on a side, …) may be turned by
exp(i Σ_j δ_j J_{b,j}) with symmetric matrices J_{b,j}, δ = φ − φ⁰; the pencil keeps its eigenvalues. If the unknowns
stand for a field, J_j stands for its multiplication by a function that grows by one over the lattice vector L_j, and
nearby phases become a small change of every element matrix, whatever the elements: with Δ = Σδ_jJ_j and N_e = K_e −
sM_e the form of the pencil at φ⁰ + δ is, for y_τ = e^{iτΔ}y, ::

    yᴴN_ey + yᴴ i[N_e, Δ] y + 2∫₀¹(1 − τ) y_τᴴ Q_e(Δ) y_τ dτ,      Q_e(Δ) = ΔN_eΔ − ½(N_eΔ² + Δ²N_e).

In the continuum Q is the energy of δ ⊗ u and never negative. The element matrices keep this up to a small number:
the blocks Q_e(J_i, J_j) form a matrix ⪰ −μ E_e, E_e = K_e/w + wM_e, w > 0 any frequency. All constants below are the
largest of a few small eigenvalue problems per kind of element: c_N of i[N_e, Δ], c_E of i[E_e, Δ] and c₃ of i[Q_e, Δ]
against E_e over the box; g = e^{c_E}, |h|² = Σh_j².

**λ_n < s in the box** if the form is negative on some space of n dimensions (min–max). The n lowest waves X₁ of the
centre, X₁ᴴMX₁ = 1, X₁ᴴKX₁ = Θ₁, serve if ::

    Θ₁ − s + Σδ_jG_j + X₁ᴴQ(Δ)X₁ + (μ|h|² + c₃g/3)(Θ₁/w + w) ≺ 0,       G_j = X₁ᴴ i[N, J_j] X₁.

With the term of μ the left side is convex in δ, so that its largest eigenvalue is largest at a corner.

**λ_{n+1} > s in the box** if the form is positive on the vectors that are M-orthogonal to n waves. Let q > n waves X of
the centre be known, with residuals R = KX − MXΘ, and let K − tM, θ_q < t, have exactly q negative eigenvalues (counted
from a factorisation, so that no wave is missed). Write such a vector as X₂c + z, XᴴMz = 0. The count gives
zᴴKz ≥ t zᴴMz − η‖z‖², ‖z‖² = zᴴEz, η = Σ‖R_i‖²_{E⁻¹}/(t − θ_i), and with that ::

    zᴴN(φ)z ≥ κ‖z‖²,       κ = [w(t − s) − η(w² + s)]/(w² + t) − c_N − μ|h|²g.

The known part and z meet in δ·Zᴴ, Z_j = i[N, J_j]X₂ without its components along MX, and the box is proven if ::

    Θ₂ − s + Σδ_jG_j − (1 + ϑ) Σδ_iδ_jZ_iᴴE⁻¹Z_j/κ − (1 + 1/ϑ)‖R₂‖²_{E⁻¹}/κ − μ|h|²g(Θ₂/w + w) ≻ 0

at the corners: the left side is concave in δ. A box that does not pass is cut into two halves across the axis that
costs most. Both tests are exact to second order in h: near an extremum that is a point the number of boxes grows with
the logarithm of 1/tolerance, on a flat ridge with its square root.

**Rounding.** The inequalities hold in exact arithmetic. For the count the standard bound of the error of a
factorisation without pivoting, |K − tM − LDLᴴ| ≤ γ|L||D||Lᴴ|, is taken as rE: K − tM + rE has at most q negative
eigenvalues, η grows to (1 + r/w)²Σ‖R_i‖²/(t − θ_i − r(θ_i/w + w)) + r. Everything else has the margin ``MARGIN``.
This is not interval arithmetic.
"""
from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

__all__ = ["PhaseCover", "PhaseFamily", "PhaseWaves", "cover_phases"]

MARGIN = 1e-9            #: relative to s: what a proven box has to spare
DEEPEST = 24             #: a box cut so often will not pass
APART = 1e-3             #: relative gap between two waves in which a count is made
_OPTIONS = {"permc_spec": "NATURAL", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}


def _corners(m: int) -> list[np.ndarray]:
    """Corners of the box |δ_j| ≤ 1, one of each pair ±δ."""
    return [np.array([1.0, *(2.0 * np.array(v, float) - 1.0)]) for v in np.ndindex(*(2,) * (m - 1))]


def _hermitian(A: np.ndarray) -> np.ndarray:
    return np.asarray(0.5 * (A + np.conj(np.swapaxes(A, -1, -2))))


def _largest(W: np.ndarray, A: np.ndarray, B: np.ndarray) -> float:
    """Largest eigenvalue in magnitude of W i[A, B] Wᵀ over a stack of real symmetric matrices A, B."""
    return float(np.abs(np.linalg.eigvalsh(1j * (W @ (A @ B - B @ A) @ np.swapaxes(W, -1, -2)))).max())


def _times(A: np.ndarray, kind: np.ndarray, u: np.ndarray) -> np.ndarray:
    """A[kind] @ u, element by element, without the copies where there are few kinds."""
    if 4 * len(A) > len(u):
        return np.asarray(A[kind] @ u)
    out = np.empty_like(u)
    for t in range(len(A)):
        on = kind == t
        out[on] = np.einsum("ab,ebq->eaq", A[t], u[on])
    return out


@dataclass(frozen=True)
class PhaseWaves:
    """The q lowest waves at one ``phase``: ``lam`` ascending (Ritz values, not below the eigenvalues), ``X`` (n, q)
    M-orthonormal, ``residual`` (q,) ‖Kx − λMx‖ in the norm of E⁻¹."""

    phase: np.ndarray
    lam: np.ndarray
    X: np.ndarray
    residual: np.ndarray
    _MX: np.ndarray = field(repr=False)
    _turn: np.ndarray = field(repr=False)
    _data: tuple[np.ndarray, np.ndarray] = field(repr=False)
    _factor: Any = field(repr=False)


@dataclass(frozen=True)
class PhaseCover:
    """``above``: λ_{n+1}(φ) > ``value`` for all phases in the boxes, else λ_n(φ) < ``value``; a box (cuts, index) has
    the half widths h_j = π/(2·start·2^cuts_j) and the centre (2·index_j + 1)h_j. ``best``: the smallest λ_{n+1}
    (largest λ_n) met, at the phases ``at``; ``solves``: eigenvalue problems; ``margin``: the least that a box had to
    spare, relative to the value it was proven for. ``proven`` is False if a wave on the wrong side of a given target
    was met."""

    n: int
    above: bool
    value: float
    proven: bool
    start: int
    boxes: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]
    margin: float
    best: float
    at: np.ndarray
    solves: int

    def centres(self) -> tuple[np.ndarray, np.ndarray]:
        """(phases (boxes, m), half widths (boxes, m))."""
        h = 0.5 * math.pi / self.start / 2.0 ** np.array([k for k, _ in self.boxes], float)
        return (2.0 * np.array([i for _, i in self.boxes], float) + 1.0) * h, h

    def complete(self, group: Sequence[np.ndarray] = ()) -> bool:
        """Do the boxes and their images under ±``group`` leave no phase out? In integers."""
        if not self.boxes:
            return False
        m, deep = len(self.boxes[0][1]), max(max(k) for k, _ in self.boxes)
        full = np.zeros((2 * self.start * 2 ** deep,) * m, bool)
        for box, g in itertools.product(self.boxes, _closed(group, m)):
            cuts, i = _image(g, box)
            low = [(v + self.start * 2 ** k) * 2 ** (deep - k) for k, v in zip(cuts, i, strict=True)]
            full[tuple(slice(a, a + 2 ** (deep - k)) for a, k in zip(low, cuts, strict=True))] = True
        return bool(full.all())


def _closed(group: Sequence[np.ndarray], m: int) -> list[np.ndarray]:
    """±1 and ±g; every g has to be a signed permutation."""
    out = [np.eye(m, dtype=np.int64)]
    for g in group:
        a = np.asarray(g, np.int64)
        if a.shape != (m, m) or not (np.abs(a).sum(0) == 1).all() or not (np.abs(a).sum(1) == 1).all():
            raise ValueError(f"group: signed permutations of {m} phases are required")
        out.append(a)
    return out + [-g for g in out]


_Box = tuple[tuple[int, ...], tuple[int, ...]]


def _image(g: np.ndarray, box: _Box) -> _Box:
    """The box (cuts, index) onto which the signed permutation g maps a box."""
    cuts, i = box
    return (tuple(int(v) for v in np.abs(g) @ np.asarray(cuts, np.int64)),
            tuple(int(v) for v in (g @ (2 * np.asarray(i, np.int64) + 1) - 1) // 2))


class PhaseFamily:
    """K(φ) and M(φ) element by element (module notes): ``K``, ``M`` (kinds, nl, nl), ``kind`` (ne,); ``dofs`` (ne, nl)
    unknowns of each element, ``shift`` (ne, nl, m) integers s; ``J`` (m, gauges, nl, nl) symmetric generators with
    ``gauge`` (ne,), None if all elements share one; ``place`` (unknowns, m): value of the gauge function at every
    unknown, used for start vectors only. Unknowns that no element has are dropped; ``used`` lists the others."""

    def __init__(self, K: np.ndarray, M: np.ndarray, kind: np.ndarray, dofs: np.ndarray, shift: np.ndarray,
                 J: np.ndarray, place: np.ndarray, gauge: np.ndarray | None = None) -> None:
        self.K, self.M, self.kind = np.asarray(K, float), np.asarray(M, float), np.asarray(kind, np.int64)
        self.used, own = np.unique(np.asarray(dofs, np.int64), return_inverse=True)
        self.dofs, self.shift, self.J = own.reshape(np.shape(dofs)), np.asarray(shift, float), np.asarray(J, float)
        self.gauge = np.zeros(len(self.dofs), np.int64) if gauge is None else np.asarray(gauge, np.int64)
        self.place, self.n, self.m = np.asarray(place, float)[self.used], len(self.used), self.shift.shape[2]
        self.solves = 0
        n, nl = self.n, int(np.shape(dofs)[1])
        rows, cols = np.repeat(self.dofs, nl, axis=1).ravel(), np.tile(self.dofs, (1, nl)).ravel()
        keys, at = np.unique(rows * n + cols, return_inverse=True)
        self._rows, self._cols, self._nnz = keys // n, keys % n, len(keys)
        self._indptr = np.searchsorted(self._rows, np.arange(n + 1))
        turned = np.ptp(self.shift, axis=1).any(axis=1)                                 # elsewhere the entries stay
        self._turned, at = np.flatnonzero(turned), at.reshape(len(self.dofs), -1)
        self._at = at[self._turned].ravel()
        rest = np.flatnonzero(~turned)
        self._fixed = tuple(np.bincount(at[rest].ravel(), A[self.kind[rest]].ravel(), self._nnz)
                            for A in (self.K, self.M))
        P = sp.csc_matrix((np.ones(self._nnz), (self._rows, self._cols)), shape=(n, n)) + n * sp.eye(n, format="csc")
        f = spla.splu(P, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
        self._perm = np.argsort(f.perm_c)
        place_of = np.empty(n, np.int64)
        place_of[self._perm] = np.arange(n)
        r, c = place_of[self._rows], place_of[self._cols]
        self._order = np.lexsort((r, c))
        self._ri, self._ptr = r[self._order], np.searchsorted(c[self._order], np.arange(n + 1))
        self._gather = sp.csr_matrix((np.ones(self.dofs.size), (self.dofs.ravel(), np.arange(self.dofs.size))),
                                     shape=(n, self.dofs.size))
        self._known: dict[tuple[float, ...], tuple[Any, ...]] = {}

    def with_kinds(self, K: np.ndarray, M: np.ndarray, kind: np.ndarray) -> PhaseFamily:
        """The same connections with other element matrices."""
        out = object.__new__(PhaseFamily)
        out.__dict__.update(self.__dict__)
        out.K, out.M, out.kind, out._known, out.solves = np.asarray(K, float), np.asarray(M, float), kind, {}, 0
        nl, on = self.K.shape[1], np.ones(len(self.dofs), bool)
        on[self._turned] = False
        rest = np.flatnonzero(on)
        d = self.dofs[rest]
        keys = self._rows * self.n + self._cols
        at = np.searchsorted(keys, (np.repeat(d, nl, axis=1) * self.n + np.tile(d, (1, nl))).ravel())
        out._fixed = tuple(np.bincount(at, A[kind[rest]].ravel(), self._nnz) for A in (out.K, out.M))
        return out

    # ------------------------------------------------------------------------------------------------ matrices
    def _phases(self, phase: Any) -> np.ndarray:
        p = np.atleast_1d(np.asarray(phase, float))
        if p.shape != (self.m,) or not np.isfinite(p).all():
            raise ValueError(f"a phase has {self.m} finite components")
        return p

    def _entries(self, stiff: bool, turn: np.ndarray) -> np.ndarray:
        on, t = self._turned, turn[self._turned]
        A = (self.K if stiff else self.M)[self.kind[on]]
        Z = (A * (t.conj()[:, :, None] * t[:, None, :])).ravel()
        return np.asarray(self._fixed[0 if stiff else 1] + np.bincount(self._at, Z.real, self._nnz)
                          + 1j * np.bincount(self._at, Z.imag, self._nnz))

    def _csr(self, data: np.ndarray) -> sp.csr_matrix:
        return sp.csr_matrix((data, self._cols, self._indptr), shape=(self.n, self.n))

    def _lu(self, data: np.ndarray) -> Any:
        return spla.splu(sp.csc_matrix((data[self._order], self._ri, self._ptr), shape=(self.n, self.n)), **_OPTIONS)

    def _solve(self, f: Any, B: np.ndarray) -> np.ndarray:
        X = np.empty(B.shape, complex)
        X[self._perm] = f.solve(np.asarray(B[self._perm], complex))
        return X

    def _gathered(self, Z: np.ndarray, turn: np.ndarray) -> np.ndarray:
        """Σ_e T_eᴴ Z_e for Z (ne, nl, q)."""
        return np.asarray(self._gather @ (Z * turn.conj()[:, :, None]).reshape(-1, Z.shape[2]))

    def local(self, W: PhaseWaves, n: int | None = None) -> np.ndarray:
        """(ne, nl, n): the first ``n`` waves on the unknowns of every element, with the phases of ``W``."""
        return np.asarray(W.X[:, :n][self.dofs] * np.exp(1j * (self.shift @ W.phase))[:, :, None])

    def pencil(self, phase: Any) -> tuple[sp.csr_matrix, sp.csr_matrix]:
        """Hermitian K(φ), M(φ)."""
        t = np.exp(1j * (self.shift @ self._phases(phase)))
        return self._csr(self._entries(True, t)), self._csr(self._entries(False, t))

    def negative(self, phase: Any, lam: float) -> int:
        """Number of eigenvalues below ``lam`` at one phase, from the signs of the pivots of K − λM."""
        t = np.exp(1j * (self.shift @ self._phases(phase)))
        d = np.asarray(self._lu(self._entries(True, t) - lam * self._entries(False, t)).U.diagonal())
        return int(np.count_nonzero(d.real < 0.0))

    # ------------------------------------------------------------------------------------------------ waves
    def lowest(self, phase: Any, q: int, w: float = 1.0, start: PhaseWaves | None = None, tol: float = 1e-4,
               seed: int = 0, most: int = 60) -> PhaseWaves:
        """The ``q`` lowest waves by block Lanczos on (K/w + wM)⁻¹M, full orthogonalisation, until the residuals are
        below ``tol`` of the eigenvalues of that operator. A copy of a repeated eigenvalue can be missed; a count
        tells. ``start``: waves at phases near by."""
        p = self._phases(phase)
        t = np.exp(1j * (self.shift @ p))
        k, m = self._entries(True, t), self._entries(False, t)
        E, M, f, guard = self._csr(k / w + w * m), self._csr(m), self._lu(k / w + w * m), 2
        self.solves += 1
        block, rng = min(q + guard, self.n), np.random.default_rng(seed)
        fresh = block if start is None else max(block - start.X.shape[1], 1)
        F = np.asarray(M @ (rng.standard_normal((self.n, fresh)) + 1j * rng.standard_normal((self.n, fresh))))
        V = self._solve(f, F)                                            # F = EV goes along, so that E is never applied
        if start is not None:
            X = start.X * np.exp(1j * (self.place @ (p - start.phase)))[:, None]
            V, F = np.hstack([X, V]), np.hstack([np.asarray(E @ X), F])
        Q, EQ, MQ, W, size = *(np.zeros((self.n, 4 * block), complex) for _ in range(4)), 0
        for _ in range(most):
            V, F = _independent(V, F, Q[:, :size], EQ[:, :size])
            if not V.shape[1]:                                                  # the space is invariant: a fresh vector
                V = rng.standard_normal((self.n, 1)) + 0j
                V, F = _independent(V, np.asarray(E @ V), Q[:, :size], EQ[:, :size])
            new = size + V.shape[1]
            if new > Q.shape[1]:
                more = np.zeros((self.n, max(Q.shape[1], new)), complex)
                Q, EQ, MQ, W = (np.hstack([A, more]) for A in (Q, EQ, MQ, W))
            on, all_ = slice(size, new), slice(0, new)
            Q[:, on], EQ[:, on], MQ[:, on] = V, F, np.asarray(M @ V)
            W[:, on], size = self._solve(f, MQ[:, on]), new
            nu, Y = np.linalg.eigh(_hermitian(Q[:, all_].conj().T @ MQ[:, all_]))
            nu, Y = nu[::-1], Y[:, ::-1]
            c = min(block, new)
            V = W[:, all_] @ Y[:, :c] - (Q[:, all_] @ Y[:, :c]) * nu[:c]                         # residuals of E⁻¹M
            F = MQ[:, all_] @ Y[:, :c] - (EQ[:, all_] @ Y[:, :c]) * nu[:c]
            bad = np.sqrt(np.maximum(np.einsum("ij,ij->j", V.conj(), F).real, 0.0)) > tol * np.maximum(nu[:c], 1e-300)
            if (new >= q and not bad[:q].any()) or new >= self.n:
                break
            V, F = V[:, bad], F[:, bad]
        else:
            raise RuntimeError(f"{q} waves have not settled in {most} steps")
        X, MX = _mass_normal(Q[:, :size] @ Y[:, :q], M)
        KX = np.asarray(self._csr(k) @ X)
        lam, U = np.linalg.eigh(_hermitian(X.conj().T @ KX))
        X, MX = X @ U, MX @ U
        R = KX @ U - MX * lam
        res = np.sqrt(np.maximum(np.einsum("ij,ij->j", R.conj(), self._solve(f, R)).real, 0.0))
        return PhaseWaves(p, lam, X, res, MX, t, (k, m), f)

    def counted(self, phase: Any, q: int, w: float = 1.0, rtol: float = 1e-7) -> np.ndarray:
        """(q,): lower bounds of the ``q`` lowest eigenvalues at one phase, ``rtol`` below the Ritz values and
        confirmed by counts; an eigenvalue of nearly zero, against them and w², gets 0."""
        for seed in range(4):
            W = self.lowest(phase, min(q + 1 + seed, self.n), w, None, 1e-6, seed)
            lam, out = W.lam[:q], np.zeros(q)
            for j in range(q):
                if not lam[j] > 1e-9 * max(float(lam[-1]), w * w):
                    continue
                if j and lam[j] * (1.0 - rtol) <= lam[j - 1]:                                       # one of a group
                    out[j] = out[j - 1]
                    continue
                out[j] = lam[j] * (1.0 - rtol)
                if self.negative(phase, out[j]) > j:
                    break
            else:
                return out
        raise RuntimeError(f"the {q} lowest eigenvalues and the counts do not agree")

    def extremum(self, W: PhaseWaves, k: int, lowest: bool, w: float = 1.0, tol: float = 1e-4, most: int = 8,
                 reach: float = 1.0) -> PhaseWaves:
        """From the phases of ``W`` along the slopes of λ_{k+1} to a phase next to them where it is lowest or highest,
        with ``most`` solutions and not farther than ``reach``: a search, not a proof."""
        sign, best, near = (1.0 if lowest else -1.0), W, W

        def value(p: np.ndarray) -> tuple[float, np.ndarray]:
            nonlocal best, near
            if not (np.array_equal(p, W.phase) and W._turn.size):
                near = self.lowest(p, len(W.lam), w, near, tol)
            lam = float(near.lam[k])
            if sign * lam < sign * best.lam[k]:
                best = near
            slopes = self.slopes(near, slice(k, k + 1), lam)
            return sign * lam, sign * np.array([float(g[0, 0].real) for g in slopes])
        sopt.minimize(value, W.phase, jac=True, method="L-BFGS-B", bounds=[(v - reach, v + reach) for v in W.phase],
                      options={"maxiter": most, "maxfun": most, "ftol": 1e-13})
        return best

    # ------------------------------------------------------------------------------------------------ constants
    def constants(self, w: float, s: float, h: Any = 1.0) -> tuple[float, float, float, float]:
        """(c_N, c_E, μ, c₃) of the module notes for E = K/w + wM, N = K − sM and the box |δ_j| ≤ ``h``_j."""
        size = np.broadcast_to(np.asarray(h, float), (self.m,))
        long = float(size.max())
        key = (w, s, *np.round(size / long, 12))
        if (w, s) not in self._known:
            self._known[w, s] = self._second(w, s)
        W, J, K, M, mu, third = self._known[w, s]
        if key not in self._known:
            E, N = K / w + w * M, K - s * M
            ends = [np.tensordot(d * size / long, J, 1) for d in _corners(self.m)]
            self._known[key] = tuple(max(_largest(W, A, D) for D in ends) for A in (N, E))
        c_n, c_e = self._known[key]
        return c_n * long, c_e * long, mu, float(np.einsum("ijk,i,j,k->", third, size, size, size))

    def _second(self, w: float, s: float) -> tuple[Any, ...]:
        pairs, m, nl = np.unique(np.stack([self.kind, self.gauge], 1), axis=0), self.m, self.K.shape[1]
        K, M, J = self.K[pairs[:, 0]], self.M[pairs[:, 0]], self.J[:, pairs[:, 1]]
        N, W = K - s * M, np.linalg.inv(np.linalg.cholesky(K / w + w * M))
        Q, third = np.zeros((len(pairs), m * nl, m * nl)), np.zeros((m, m, m))
        for i, j in itertools.combinations_with_replacement(range(m), 2):
            both = J[i] @ J[j] + J[j] @ J[i]
            q = 0.5 * (J[i] @ N @ J[j] + J[j] @ N @ J[i]) - 0.25 * (N @ both + both @ N)
            for a, b in {(i, j), (j, i)}:
                Q[:, a * nl:(a + 1) * nl, b * nl:(b + 1) * nl] = W @ q @ np.swapaxes(W, 1, 2)
            third[i, j] = third[j, i] = [_largest(W, q, J[k]) for k in range(m)]
        return W, J, K, M, max(0.0, -float(np.linalg.eigvalsh(Q)[:, 0].min())), third

    def _least(self, w: float) -> float:
        """E(φ) ⪰ this number, for every φ: the least eigenvalue of an element matrix E_e."""
        return float(np.linalg.eigvalsh(self.K / w + w * self.M)[:, 0].min())

    # ------------------------------------------------------------------------------------------------ boxes
    def slopes(self, W: PhaseWaves, on: slice, s: float) -> list[np.ndarray]:
        """G_j = X₁ᴴ ∂(K − sM)/∂φ_j X₁ for the waves ``on`` of ``W``; for one simple eigenvalue s it is ∂s/∂φ_j."""
        return self._first(W, on, s)[3]

    def _first(self, W: PhaseWaves, on: slice, s: float
               ) -> tuple[np.ndarray, np.ndarray, list[np.ndarray], list[np.ndarray]]:
        """(u, N u, J_j u element by element, G_j) for the waves ``on``."""
        u = W.X[:, on][self.dofs] * W._turn[:, :, None]
        y = _times(self.K, self.kind, u) - s * _times(self.M, self.kind, u)
        Ju = [_times(self.J[j], self.gauge, u) for j in range(self.m)]
        G = [1j * np.einsum("eag,eah->gh", y.conj(), a) for a in Ju]
        return u, y, Ju, [a + a.conj().T for a in G]

    def stays_below(self, W: PhaseWaves, n: int, s: float, h: Any, w: float) -> float:
        """> 0 if λ_n < ``s`` for every phase within ``h`` (one number or m) of those of ``W``: what is to spare,
        relative to s."""
        lam = W.lam[:n]
        if not lam[-1] < s:
            return -1.0
        size = np.broadcast_to(np.asarray(h, float), (self.m,))
        _, c_e, mu, c3 = self.constants(w, s, size)
        rest = mu * float(size @ size) + c3 * math.exp(c_e) / 3.0
        _, y, Ju, G = self._first(W, slice(0, n), s)
        base, top = np.diag(lam - s + rest * (lam / w + w)), -math.inf
        for d in (size * c for c in _corners(self.m)):
            a = sum(e * v for e, v in zip(d, Ju, strict=True))
            twice = sum(e * _times(self.J[j], self.gauge, a) for j, e in enumerate(d))
            Na = _times(self.K, self.kind, a) - s * _times(self.M, self.kind, a)
            S = np.einsum("eag,eah->gh", a.conj(), Na) - np.einsum("eag,eah->gh", twice.conj(), y)
            L = sum(e * g for e, g in zip(d, G, strict=True))
            top = max(top, *(float(np.linalg.eigvalsh(base + _hermitian(S) + z * L)[-1]) for z in (1.0, -1.0)))
        return -top / s - MARGIN

    def stays_above(self, W: PhaseWaves, n: int, s: float, h: Any, w: float, share: float = 0.1) -> float | None:
        """> 0 if λ_{n+1} > ``s`` for every phase within ``h`` (one number or m) of those of ``W``: what is to spare,
        relative to s. None: the count does not agree with the waves of ``W``, one of them is missing."""
        lam, q = W.lam, len(W.lam) - 1
        while q > n and not lam[q] - lam[q - 1] > APART * lam[q]:                      # the count needs a gap below λ_q
            q -= 1
        t = float(lam[q]) - 0.1 * float(lam[q] - lam[q - 1])
        if q <= n or not (lam[n] > s and t > s):
            return -1.0
        size = np.broadcast_to(np.asarray(h, float), (self.m,))
        c_n, c_e, mu, _ = self.constants(w, s, size)
        small = mu * float(size @ size) * math.exp(c_e)

        def coercive(r: float) -> float:
            """κ, with an error of the count that is at most rE."""
            d = t - lam[:q] - r * (lam[:q] / w + w)
            if not d[-1] > 0.0:
                return -1.0
            eta = (1.0 + r / w) ** 2 * float((W.residual[:q] ** 2 / d).sum()) + r
            return (w * (t - s) - eta * (w * w + s)) / (w * w + t) - c_n - small
        if coercive(0.0) <= 0.0:
            return -1.0
        up, k = slice(n, q), q - n
        _, y, Ju, G = self._first(W, up, s)
        Z = np.concatenate([1j * (_times(self.K, self.kind, a) - s * _times(self.M, self.kind, a)
                                  - _times(self.J[j], self.gauge, y)) for j, a in enumerate(Ju)], axis=2)
        z = self._gathered(Z, W._turn)
        z = z - W._MX[:, :q] @ (W.X[:, :q].conj().T @ z)
        P = (z.conj().T @ self._solve(W._factor, z)).reshape(self.m, k, self.m, k)
        rho2 = float((W.residual[up] ** 2).sum()) * (1.0 + small / w) ** 2

        def spare(r: float) -> float:
            kappa, low = coercive(r), math.inf
            if kappa <= 0.0:
                return -1.0
            base = np.diag(lam[up] - s - small * (lam[up] / w + w) - (1.0 + 1.0 / share) * rho2 / kappa)
            for d in (size * c for c in _corners(self.m)):
                C = (1.0 + share) / kappa * np.einsum("iajb,i,j->ab", P, d, d)
                L = sum(e * g for e, g in zip(d, G, strict=True))
                low = min(low, *(float(np.linalg.eigvalsh(base - _hermitian(C) + z * L)[0]) for z in (1.0, -1.0)))
            return low / s - MARGIN
        if spare(0.0) <= 0.0:
            return spare(0.0)
        f = self._lu(W._data[0] - t * W._data[1])                                     # the count, for a box that passes
        if int(np.count_nonzero(f.U.diagonal().real < 0.0)) != q:
            return None
        return spare(self._error(f, W._data, t) / self._least(w))

    def _error(self, f: Any, data: tuple[np.ndarray, np.ndarray], t: float) -> float:
        """Bound of ‖K − tM − LDLᴴ‖ and of the error of the entries of K − tM: γ‖|L||D||Lᴴ|‖_∞, γ from the longest
        row."""
        one, L, U = np.ones(self.n), abs(f.L), abs(f.U)
        depth = int(np.bincount(L.indices, minlength=self.n).max())
        eps = float(np.finfo(float).eps)
        size = float(np.bincount(self._rows, np.abs(data[0]) + t * np.abs(data[1]), self.n).max())
        return eps * (4.0 * (depth + 8) * float((L @ (U @ one)).max()) + 32.0 * size)


def _independent(V: np.ndarray, F: np.ndarray, Q: np.ndarray, EQ: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """What the columns of V bring that Q does not have, E-orthonormal, and E times it; F = EV."""
    size = np.sqrt(np.maximum(np.einsum("ij,ij->j", V.conj(), F).real, 0.0))
    V, F = V[:, size > 0.0] / size[size > 0.0], F[:, size > 0.0] / size[size > 0.0]
    for _ in range(3):
        if not V.shape[1]:
            break
        c = EQ.conj().T @ V
        V, F = V - Q @ c, F - EQ @ c
        d, U = np.linalg.eigh(_hermitian(V.conj().T @ F))
        on = d > 1e-14 * max(float(d[-1]), 1e-300)
        T = U[:, on] / np.sqrt(d[on])
        V, F = V @ T, F @ T
    return V, F


def _mass_normal(X: np.ndarray, M: Any) -> tuple[np.ndarray, np.ndarray]:
    for _ in range(2):
        G = _hermitian(X.conj().T @ np.asarray(M @ X))
        X = sla.solve_triangular(np.linalg.cholesky(G), X.conj().T, lower=True).conj().T
    return X, np.asarray(M @ X)


def cover_phases(family: PhaseFamily, n: int, above: bool, tol: float = 0.01, target: float | None = None,
                 group: Sequence[np.ndarray] = (), start: int | None = None, extra: int = 6, most: int = 5000
                 ) -> PhaseCover:
    """Prove λ_{n+1}(φ) > s (``above``) or λ_n(φ) < s for all phases, s = ``target`` or (1 ∓ ``tol``) times the smallest
    λ_{n+1} (largest λ_n) met. ``group``: signed permutations g with λ(gφ) = λ(φ) (λ(−φ) = λ(φ) is always so);
    ``start``: boxes over half a period at first (None: from the size of the boxes that pass at a few phases);
    ``extra``: known waves above the gap; ``most``: eigenvalue problems. A target that a wave contradicts ends the
    search with ``proven`` False."""
    if n < 1 or not 0.0 < tol < 1.0 or (start is not None and start < 1) or extra < 1:
        raise ValueError("n >= 1, 0 < tol < 1, start >= 1 and extra >= 1 are required")
    m, ops, before = family.m, _closed(group, family.m), family.solves
    q, k = (min(n + extra + 1, family.n), n) if above else (n, n - 1)
    if k >= family.n or (above and q < n + 2):
        raise ValueError(f"the family has {family.n} eigenvalues only")
    sign, best, at = (1.0 if above else -1.0), math.inf if above else -math.inf, np.zeros(m)
    w = math.sqrt(max(float(family.lowest(np.full(m, 2.0), q, 1.0, None, 1e-2).lam[k]), 1e-300))
    exact = 5e-4 * math.sqrt(min(tol, 0.1) / 0.01) if target is None else 5e-4       # residuals enter the tests squared

    def look(p: np.ndarray, near: PhaseWaves | None = None, seed: int = 0) -> PhaseWaves:
        nonlocal best, at
        W = family.lowest(p, q, w, near, exact, seed)
        if sign * W.lam[k] < sign * best:
            best, at = float(W.lam[k]), p
        return W

    def wanted() -> float:
        return target if target is not None else best * (1.0 - sign * tol)

    def test(W: PhaseWaves, s: float, h: Any) -> float | None:
        return family.stays_above(W, n, s, h, w) if above else family.stays_below(W, n, s, h, w)

    def thin(W: PhaseWaves) -> PhaseWaves:
        """Start vectors for the boxes inside: no factors kept."""
        none = np.zeros((0, 0))
        return PhaseWaves(W.phase, W.lam, W.X, W.residual, none, none, (none, none), None)
    # the extreme value is wanted before the boxes: a box that is asked for too much is cut in vain
    for c in np.ndindex(*(2,) * m):
        look(np.pi * np.array(c, float))
    typical = [look(p) for p in np.random.default_rng(0).uniform(-np.pi, np.pi, (m + 2, m))]
    if target is None:
        W = family.extremum(min(typical, key=lambda W: sign * float(W.lam[k])), k, sign > 0.0, w, exact)
        if sign * W.lam[k] < sign * best:
            best, at = float(W.lam[k]), W.phase
    start = _typical_start(typical, wanted(), test) if start is None else int(start)
    half = 0.5 * math.pi / start
    done: list[_Box] = []
    asked, margin, value = math.nan, math.inf, None

    def result(ok: bool) -> PhaseCover:
        return PhaseCover(n, above, float("nan") if value is None else value, ok, start, tuple(done), margin, best, at,
                          family.solves - before)
    seen: set[_Box] = set()
    last: PhaseWaves | None = None
    for i in itertools.product(range(-start, start), repeat=m):
        root = (0,) * m, i
        if root in seen:
            continue
        seen |= {_image(g, root) for g in ops}
        stack = [(root, last)]
        while stack:
            box, near = stack.pop()
            h = half / 2.0 ** np.array(box[0], float)
            W = look((2.0 * np.array(box[1], float) + 1.0) * h, near)
            last, s = thin(W), wanted()
            if target is not None and not sign * best > sign * target:
                return result(False)
            # a box may be asked for a little more than now needed, so that the constants stay; never for less
            if not (sign * asked >= sign * s and abs(asked - s) < 0.2 * tol * s and sign * W.lam[k] > sign * asked):
                asked = s
            ok = test(W, asked, h)
            for seed in (1, 2):
                if ok is None:                                                        # a wave was missed: other vectors
                    W = look(W.phase, None, seed)
                    ok = test(W, asked, h)
            if ok is not None and ok > 0.0:
                done.append(box)
                margin, value = min(margin, ok), asked if value is None else (min if above else max)(value, asked)
                continue
            if family.solves - before > most or max(box[0]) > DEEPEST:
                raise RuntimeError(f"boxes of phases are open after {family.solves - before} eigenvalue problems "
                                   f"(extreme value met: {best:.6g}): a wider tol, or more of them, would do")
            cost = [family.constants(w, asked, h[j] * (np.eye(m)[j] + 1e-9))[0] for j in range(m)]
            axis = int(np.argmax(cost))
            cuts = tuple(c + (j == axis) for j, c in enumerate(box[0]))
            halves: list[_Box] = [(cuts, tuple(2 * v + z if j == axis else v for j, v in enumerate(box[1])))
                                  for z in (0, 1)]
            if any(_image(g, halves[0]) == halves[1] for g in ops if _image(g, box) == box):
                halves.pop()                                                            # one is the image of the other
            stack += [(b, last) for b in halves]
    return result(True)


def _typical_start(waves: list[PhaseWaves], s: float, test: Any) -> int:
    """Boxes over half a period that are about as large as pass at most of these phases."""
    sizes = []
    for W in waves:
        low, high = 0.0, 0.5 * math.pi
        for _ in range(9):
            h = 0.5 * (low + high)
            ok = test(W, s, h)
            low, high = (h, high) if ok is not None and ok > 0.0 else (low, h)
        sizes.append(low)
    size = sorted(sizes)[len(sizes) // 3]
    return min(max(math.ceil(0.5 * math.pi / size), 1), 64) if size > 0.0 else 4
