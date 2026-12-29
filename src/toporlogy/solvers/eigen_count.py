"""How many eigenvalues there are, which ones an iteration has missed, and how well the computed ones are known.

K φ = λ M φ with K symmetric and M symmetric positive definite. Counts also hold for a semidefinite M, unknowns without
mass, when K is positive definite on them: they add no finite eigenvalue.

**Counting** (:class:`SpectrumCounter`). By Sylvester's law the number of eigenvalues below σ is the number of negative
eigenvalues of K − σM, which its factorisation L D Lᵀ shows without computing one of them. The computed factorisation
is exact for a matrix that differs by some E, and E changes the count only if it carries an eigenvalue across σ. The
one that is nearest is the most exposed: inverse iteration with the factor itself finds it, and its distance to σ is
compared with the shift |xᵀEx| / xᵀMx that E causes there, which is taken to be at least that of rounding every entry
of K − σM. A count is given when the distance is :data:`SAFETY` times larger, and refused otherwise.

**All modes of a band** (:func:`modes_in_band`). The counts at both ends say how many modes lie between them. The band
is cut until a slice holds few enough for one Lanczos run about its middle, and a slice is done when it has as many as
were counted.

**Missed copies** (:func:`with_missed`). A Lanczos iteration that starts from one vector contains one vector of each
eigenspace. In exact arithmetic it never finds a second copy of a repeated eigenvalue; in practice rounding brings the
copies in, late, and the iteration may stop before. The cure is a second, short iteration in the complement of what was
found (deflation). It is a check that rests on a random start vector and not a proof; the proof is the count.

**Bounds** (:func:`enclosures`). With M-orthonormal Ritz vectors Φ of a group of m values θ, the residual
R = KΦ − MΦ diag(θ) and ρ = ‖M^(−1/2) R‖₂, there are m eigenvalues within ρ of the θ. If the other eigenvalues keep a
distance g > 2ρ from the group, the error is at most ρ²/(g − ρ), and the angle between the span of Φ and the true
eigenspace has sin ≤ ρ/g. A count gives the distance to the eigenvalues that were not computed. Groups whose intervals
touch are taken together: until then nobody knows which eigenvalue belongs to which.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.csgraph as csg
import scipy.sparse.linalg as spla

from toporlogy.references import cite
from toporlogy.solvers.eigen import ShiftError
from toporlogy.solvers.supernodal import PivotError, SupernodalLDL

__all__ = ["SAFETY", "BandModes", "CertifiedModes", "Enclosures", "ShiftedPencil", "SpectrumCounter",
           "certified_modes", "complement", "enclosures", "modes_in_band", "with_missed"]

SAFETY = 1e3             #: distance of the nearest eigenvalue over the shift that the factorisation error causes
ONE_BLOCK = 600          #: up to this size a matrix without a given order is factorised as one dense block
CLOSE = 1e-9             #: relative distance within which a value outside is a further copy of the last one inside
LOOK = 1e-3              #: relative residual of the first look at the complement


# ---------------------------------------------------------------------------------------------------- missed copies
Iteration = Callable[[np.ndarray, np.ndarray, np.ndarray, float], tuple[float, np.ndarray]]


def with_missed(theta: np.ndarray, Phi: np.ndarray, outside: Iteration,
                ritz: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]], start: np.ndarray, tol: float = 0.0,
                limit: int = 50) -> tuple[np.ndarray, np.ndarray, int]:
    """(θ, Φ, number of vectors that had been missed). ``theta`` (k,) > 0 descending and ``Phi`` (n, k): the k largest
    eigenvalues of an operator as an iteration found them. ``outside(theta, Phi, x, tol)`` returns the largest
    eigenvalue on the complement of Φ and its vector, from the start vector x to the relative residual ``tol``;
    ``ritz(V)`` the Ritz values, descending, and vectors in the span of V. While something outside is larger than the
    last one inside, it is taken in. A complete set comes back untouched.

    The Ritz value of the complement approaches its largest eigenvalue from below. It is computed to :data:`LOOK`
    first, which settles the usual case, and to ``tol`` only when it comes that near to the last one inside."""
    k = len(theta)
    for missed in range(limit):
        t, x = outside(theta, Phi, start, LOOK)
        if t > theta[-1] * (1.0 - 2.0 * LOOK):
            t, x = outside(theta, Phi, x, tol)
        if t <= theta[-1] * (1.0 + CLOSE):
            return theta, Phi, missed
        theta, Phi = ritz(np.column_stack([Phi, x]))
        theta, Phi = theta[:k], Phi[:, :k]
    raise RuntimeError(f"{limit} eigenvectors were missed one after the other: the iteration does not converge")


def complement(solve: Callable[[np.ndarray], np.ndarray], M: Any, Phi: np.ndarray
               ) -> Callable[[np.ndarray], np.ndarray]:
    """b ↦ P (K − σM)⁻¹ Pᵀ b with P = 1 − ΦΦᵀM: the inverse on the M-orthogonal complement of the M-orthonormal Φ. The
    projection is applied on both sides. Subtracting Φ (λ − σ)⁻¹ Φᵀb instead leaves the rounding of a number that is
    huge when an eigenvalue lies next to the shift."""
    MP = np.asarray(M @ Phi)

    def apply(b: np.ndarray) -> np.ndarray:
        y = solve(b - MP @ (Phi.T @ b))
        return np.asarray(y - Phi @ (MP.T @ y))
    return apply


# ---------------------------------------------------------------------------------------------------- counting
def _own_order(A: sp.csr_matrix) -> tuple[np.ndarray, np.ndarray]:
    """Order and blocks for a matrix without a mesh: one block, or reverse Cuthill–McKee in pieces of 64."""
    n = A.shape[0]
    if n <= ONE_BLOCK:
        return np.arange(n), np.array([n])
    p = np.asarray(csg.reverse_cuthill_mckee(A, symmetric_mode=True), np.int64)
    return p, np.diff(np.append(np.arange(0, n, 64), n))


class ShiftedPencil:
    """K − σM, factorised. ``negative``: number of eigenvalues below ``sigma``; ``nearest``: estimate of the eigenvalue
    next to it; ``distance`` |nearest − σ| and ``error``, the shift that the error of the factorisation, or rounding in
    the entries of the matrix, causes there."""

    def __init__(self, A: sp.csr_matrix, M: Any, sigma: float, order: np.ndarray, blocks: np.ndarray,
                 share: SupernodalLDL | None) -> None:
        self.A, self.sigma = A, float(sigma)
        self.factor = SupernodalLDL(order, blocks)
        if share is not None:
            self.factor.share(share)
        try:
            self.factor.factor(sp.triu(A, format="csr"))
        except PivotError as e:
            raise ShiftError(f"K − σM is singular at σ = {sigma:.6g}: the shift is an eigenvalue ({e})") from e
        self.negative = int(self.factor.negative)
        x = np.random.default_rng(0).standard_normal((A.shape[0], min(4, A.shape[0])))
        for _ in range(4):
            x = self.solve(np.asarray(M @ x))
            size = np.sqrt(np.einsum("ij,ij->j", x, np.asarray(M @ x)))
            if not (np.isfinite(size).all() and (size > 0.0).all()):
                raise ShiftError(f"the factorisation of K − σM fails at σ = {sigma:.6g}")
            x = np.linalg.qr(x / size)[0]
        G, H = x.T @ np.asarray(M @ x), x.T @ np.asarray(A @ x)
        mu, V = _dense_modes(0.5 * (H + H.T), 0.5 * (G + G.T))
        i = int(np.argmin(np.abs(mu)))
        y = x @ V[:, i]                                                       # M-normalised
        Ay = np.asarray(A @ y)
        self.distance, self.nearest = float(abs(mu[i])), float(sigma + mu[i])
        entries = np.abs(y) @ np.asarray(abs(A) @ np.abs(y)) + 2.0 * abs(sigma) * (np.abs(y) @ (abs(M) @ np.abs(y)))
        self.error = max(float(abs(Ay @ (y - self.solve(Ay)))), float(np.finfo(float).eps * entries))

    @property
    def certain(self) -> bool:
        return self.distance > SAFETY * self.error

    def solve(self, B: np.ndarray) -> np.ndarray:
        """(K − σM)⁻¹ B, without refinement."""
        return np.asarray(self.factor.solve(np.asarray(B, float))).reshape(np.shape(B))

    def refined(self, b: np.ndarray) -> np.ndarray:
        """One step of iterative refinement on top of :meth:`solve`."""
        x = self.solve(b)
        return np.asarray(x + self.solve(b - self.A @ x))


@cite("parlett_1998", note="spectrum slicing with the inertia of K − σM; from memory")
class SpectrumCounter:
    """Counts the eigenvalues of K φ = λ M φ below a number (module notes). ``order``, ``blocks``: elimination order
    of the unknowns and the sizes of its consecutive blocks (:mod:`toporlogy.solvers.ordering`); without them it is
    found from the pattern. The symbolic analysis is done once. ``n_factor`` counts the factorisations."""

    def __init__(self, K: Any, M: Any, order: np.ndarray | None = None, blocks: np.ndarray | None = None) -> None:
        self.K, self.M = sp.csr_matrix(K), sp.csr_matrix(M)
        for A, name in ((self.K, "K"), (self.M, "M")):
            if A.shape[0] != A.shape[1] or A.shape != self.K.shape:
                raise ValueError(f"K and M must be square and of one size, got {self.K.shape} and {self.M.shape}")
            if not np.isfinite(A.data).all():
                raise ValueError(f"{name} contains NaN or Inf")
            if A.nnz and float(abs(A - A.T).max()) > 1e-12 * float(abs(A).max()):
                raise ValueError(f"{name} must be symmetric")
        if (order is None) != (blocks is None):
            raise ValueError("give an order together with its blocks, or neither")
        if order is None or blocks is None:
            pattern = sp.csr_matrix(abs(self.K) + abs(self.M))
            self.order, self.blocks = _own_order(pattern)
        else:
            self.order, self.blocks = np.asarray(order, np.int64), np.asarray(blocks, np.int64)
        self._share: SupernodalLDL | None = None
        self.n_factor = 0

    def at(self, sigma: float) -> ShiftedPencil:
        """The factorised pencil at ``sigma``; :class:`~toporlogy.solvers.eigen.ShiftError` at an eigenvalue."""
        if not math.isfinite(sigma):
            raise ShiftError("the shift must be finite")
        A = sp.csr_matrix(self.K - sigma * self.M)
        A.sort_indices()
        p = ShiftedPencil(A, self.M, sigma, self.order, self.blocks, self._share)
        self._share = p.factor if self._share is None else self._share
        self.n_factor += 1
        return p

    def below(self, sigma: float) -> int:
        """Number of eigenvalues below ``sigma``; refused when the factorisation is not accurate enough to tell."""
        p = self.at(sigma)
        if not p.certain:
            raise ShiftError(f"there is an eigenvalue at σ = {sigma:.6g} to the accuracy of the factorisation "
                             f"(distance {p.distance:.2e}, error {p.error:.2e}): move the shift")
        return p.negative


# ---------------------------------------------------------------------------------------------------- modes of a band
@dataclass(frozen=True)
class BandModes:
    """All eigenpairs with ``lo`` ≤ λ < ``hi``: ``lam`` ascending, ``Phi`` (n, m) M-orthonormal; ``below``: number of
    eigenvalues below ``lo``; ``counted`` = m, found by counting; ``n_factor`` factorisations, ``missed`` vectors that
    the first iteration of their slice had not found."""

    lam: np.ndarray
    Phi: np.ndarray
    lo: float
    hi: float
    below: int
    counted: int
    n_factor: int
    missed: int


def _dense_modes(K: np.ndarray, M: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """All eigenpairs with a finite value. Motions that move no mass follow the others without a force."""
    m, Q = np.linalg.eigh(0.5 * (M + M.T))
    on = m > 1e-13 * max(float(m[-1]), 0.0)
    if on.all():
        lam, V = sla.eigh(K, M)
        return np.asarray(lam), np.asarray(V)
    A, B = Q[:, on] / np.sqrt(m[on]), Q[:, ~on]
    T = A - B @ np.linalg.solve(B.T @ K @ B, B.T @ K @ A)
    H = T.T @ K @ T
    lam, V = np.linalg.eigh(0.5 * (H + H.T))
    return lam, T @ V


def _nearest_modes(c: SpectrumCounter, p: ShiftedPencil, k: int, tol: float) -> tuple[np.ndarray, np.ndarray, int]:
    """The ``k`` eigenpairs nearest to the shift of ``p``, repeated ones included: (λ, Φ, missed)."""
    K, M, n = c.K, c.M, c.K.shape[0]
    s = p.sigma
    if k >= n - 1 or n <= 60:
        lam, V = _dense_modes(K.toarray(), M.toarray())
        near = np.argsort(np.abs(lam - s), kind="stable")[:k]
        return lam[near], V[:, near], 0
    v0 = np.random.default_rng(0).standard_normal(n)

    def run(solve: Callable[[np.ndarray], np.ndarray], m: int, start: np.ndarray, eps: float) -> np.ndarray:
        op = spla.LinearOperator((n, n), matvec=solve, dtype=float)
        return np.asarray(spla.eigsh(K, k=m, M=M, sigma=s, which="LM", OPinv=op, tol=eps, v0=start,
                                     ncv=min(n, max(2 * m + 1, m + 16)))[1])

    def ritz(V: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        H, G = V.T @ (K @ V), V.T @ (M @ V)
        lam, Q = sla.eigh(0.5 * (H + H.T), 0.5 * (G + G.T))
        near = np.argsort(np.abs(lam - s), kind="stable")
        return 1.0 / np.abs(lam[near] - s), V @ Q[:, near]

    def outside(_: np.ndarray, Phi: np.ndarray, x: np.ndarray, eps: float) -> tuple[float, np.ndarray]:
        y = run(complement(p.solve, M, Phi), 1, x, eps)[:, 0]
        return float(1.0 / abs((y @ (K @ y)) / (y @ (M @ y)) - s)), y
    theta, Phi = ritz(run(p.solve, k, v0, tol))
    theta, Phi, missed = with_missed(theta, Phi, outside, ritz, v0[::-1], tol)
    return np.einsum("ij,ij->j", Phi, K @ Phi), Phi, missed


def modes_in_band(K: Any, M: Any, hi: float, lo: float | None = None, order: np.ndarray | None = None,
                  blocks: np.ndarray | None = None, largest: int = 40, tol: float = 0.0) -> BandModes:
    """Every eigenpair with lo ≤ λ < hi (``lo`` None: from below the spectrum), as many as were counted (module notes).
    ``largest``: number of modes in a slice."""
    c = SpectrumCounter(K, M, order, blocks)
    if lo is not None and not lo < hi:
        raise ValueError("lo < hi is required")
    n_hi = c.below(hi)
    if lo is None:                                                         # a shift with nothing below it
        size = max(abs(hi), 1e-300)
        a = -1e-2 * size if hi > -1e-3 * size else 2.0 * hi
        while c.below(a) > 0:
            a = a - 10.0 * max(abs(a), size)
        n_lo = 0
    else:
        a, n_lo = lo, c.below(lo)
    todo, lams, Phis, missed = [(a, hi, n_lo, n_hi)], [], [], 0
    narrow = 1e-9 * max(abs(a), abs(hi))                                   # a group of equal values is not cut
    while todo:
        x, y, nx, ny = todo.pop()
        m = ny - nx
        if m == 0:
            continue
        for share in (0.5, 0.4, 0.6, 0.45, 0.55, 0.3, 0.7):                 # a shift that is not at an eigenvalue
            p = c.at(x + share * (y - x))
            if p.certain:
                break
        else:
            raise ShiftError(f"no shift between {x:.6g} and {y:.6g} is away from an eigenvalue")
        if m > largest and y - x > narrow:
            todo += [(x, p.sigma, nx, p.negative), (p.sigma, y, p.negative, ny)]
            continue
        k = m
        while True:
            lam, Phi, extra = _nearest_modes(c, p, min(k, c.K.shape[0]), tol)
            on = (lam >= x) & (lam < y)
            if int(on.sum()) == m:
                break
            if int(on.sum()) > m or k >= c.K.shape[0]:
                raise RuntimeError(f"{int(on.sum())} modes found and {m} counted between {x:.6g} and {y:.6g}")
            k = min(k + m - int(on.sum()) + 2, c.K.shape[0])                 # the shift is off the middle: some outside
        missed += extra
        lams.append(lam[on])
        Phis.append(Phi[:, on])
    n = c.K.shape[0]
    lam = np.concatenate([np.zeros(0), *lams])
    V = np.column_stack([np.zeros((n, 0)), *Phis])
    if lam.size:                                                            # one Rayleigh–Ritz step over all slices
        H, G = V.T @ (c.K @ V), V.T @ (c.M @ V)
        lam, Q = sla.eigh(0.5 * (H + H.T), 0.5 * (G + G.T))
        V = V @ Q
    return BandModes(lam, V, -math.inf if lo is None else float(lo), float(hi), n_lo, n_hi - n_lo, c.n_factor, missed)


# ---------------------------------------------------------------------------------------------------- bounds
@dataclass(frozen=True)
class Enclosures:
    """``lower`` and ``upper`` (k,) bounds of the eigenvalues, ``sine`` (k,) bounds of the sine of the angle between the
    span of the vectors of a group and its eigenspace, ``residual`` (k,) ρ of the group, ``groups`` of values that are
    not told apart."""

    lower: np.ndarray
    upper: np.ndarray
    sine: np.ndarray
    residual: np.ndarray
    groups: list[np.ndarray]


def _mass_norms(M: sp.csr_matrix, R: np.ndarray) -> np.ndarray:
    """RᵀM⁻¹R by conjugate gradients with the diagonal of M, which is close to M whatever the mesh."""
    d = M.diagonal()
    if not (d > 0.0).all():
        raise ValueError("bounds need a mass on every unknown")
    X, W = np.zeros_like(R), R.copy()
    Z = W / d[:, None]
    P, rz = Z.copy(), np.einsum("ij,ij->j", W, Z)
    stop = 1e-24 * np.maximum(rz, 1e-300)
    for _ in range(500):
        Q = np.asarray(M @ P)
        a = np.divide(rz, np.einsum("ij,ij->j", P, Q), out=np.zeros_like(rz), where=rz > stop)
        X, W = X + a * P, W - a * Q
        Z = W / d[:, None]
        new = np.einsum("ij,ij->j", W, Z)
        if (new <= stop).all():
            break
        P, rz = Z + np.divide(new, rz, out=np.zeros_like(rz), where=rz > stop) * P, new
    else:
        raise ValueError("the mass matrix is too badly conditioned for bounds (or not positive definite)")
    G = R.T @ X
    return np.asarray(0.5 * (G + G.T))


def _bounds(theta: np.ndarray, W: np.ndarray, groups: list[np.ndarray], above: float, below: float
            ) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[np.ndarray]]:
    """(error, sine, ρ (k,), groups) of ascending Ritz values with the Gram matrix ``W`` of their residuals, when every
    other eigenvalue is at least ``above`` or at most ``below``. Each group has as many eigenvalues within ρ as it has
    members, but which ones is known only while the intervals are apart: groups whose intervals touch become one, and
    one that touches the others has no bound."""
    def size(g: np.ndarray) -> float:
        return math.sqrt(max(float(np.linalg.eigvalsh(W[np.ix_(g, g)])[-1]), 0.0))
    groups, rho = list(groups), [size(g) for g in groups]
    i = 0
    while i + 1 < len(groups):
        if theta[groups[i][-1]] + rho[i] >= theta[groups[i + 1][0]] - rho[i + 1]:
            groups[i:i + 2] = [np.concatenate(groups[i:i + 2])]
            rho[i:i + 2] = [size(groups[i])]
            i = max(i - 1, 0)
        else:
            i += 1
    err, sine = np.empty(theta.size), np.empty(theta.size)
    for i, g in enumerate(groups):
        r = rho[i]
        up = min([above] + ([theta[groups[i + 1][0]] - rho[i + 1]] if i + 1 < len(groups) else [])) - theta[g[-1]]
        down = theta[g[0]] - max([below] + ([theta[groups[i - 1][-1]] + rho[i - 1]] if i else []))
        gap = min(up, down)
        err[g] = math.inf if gap <= r else min(r, r * r / (gap - r)) if gap > 2.0 * r else r
        sine[g] = min(1.0, r / gap) if gap > r else 1.0
    return err, sine, np.repeat(rho, [len(g) for g in groups]), groups


@cite("mathias_1998", "davis_kahan_1970", note="quadratic error of Ritz values with a gap, angle of the subspace; from "
                                               "memory, tested")
def enclosures(K: Any, M: Any, lam: np.ndarray, Phi: np.ndarray, others_above: float = math.inf,
               others_below: float = -math.inf, group_rtol: float = 1e-6, pencil: ShiftedPencil | None = None
               ) -> Enclosures:
    """Bounds for the eigenvalues that belong to the pairs ``lam`` (k,) ascending and ``Phi`` (n, k), M-orthonormal
    (module notes). ``others_above`` and ``others_below``: every eigenvalue that is not among the pairs is at least the
    one or at most the other, which a count shows; without them (∞ and −∞) the pairs are taken to be all there is.
    Values closer than ``group_rtol`` are bounded as a group. The rounding of φᵀKφ, eps |φ|ᵀ(|K| + |λ||M|)|φ|, is added
    to the bounds.

    ``pencil``: K − σM with no eigenvalue below σ. The bounds are then found for ν = 1/(λ − σ) in Mφ = ν(K − σM)φ, with
    residuals in the norm of (K − σM)⁻¹. That needs no inverse of M and holds with massless unknowns."""
    K, M = sp.csr_matrix(K), sp.csr_matrix(M)
    lam, Phi = np.asarray(lam, float), np.asarray(Phi, float)
    k = lam.size
    if Phi.shape != (K.shape[0], k) or not k or (np.diff(lam) < 0).any():
        raise ValueError("eigenvalues ascending, one column of Phi for each")
    if np.abs(Phi.T @ (M @ Phi) - np.eye(k)).max() > 1e-8:
        raise ValueError("the vectors must be M-orthonormal")
    s = 0.0 if pencil is None else pencil.sigma
    cut = np.flatnonzero(np.diff(lam) > group_rtol * np.maximum(np.abs(lam[1:] - s), 1e-300)) + 1
    groups = [np.asarray(g) for g in np.split(np.arange(k), cut)]
    F = np.abs(Phi)
    rounding = np.finfo(float).eps * (np.einsum("ij,ij->j", F, abs(K) @ F) + np.abs(lam) * np.einsum(
        "ij,ij->j", F, abs(M) @ F))
    rounding = np.concatenate([np.full(len(g), rounding[g].max()) for g in groups])
    if pencil is None:
        err, sine, rho, groups = _bounds(lam, _mass_norms(M, np.asarray(K @ Phi - (M @ Phi) * lam)), groups,
                                         others_above, others_below)
        return Enclosures(lam - err - rounding, lam + err + rounding, sine, rho, groups)
    if pencil.negative or not lam[0] > s:
        raise ValueError("the shift of the pencil must lie below every eigenvalue")
    nu = 1.0 / (lam - s)
    V = Phi * np.sqrt(nu)                                                        # orthonormal in K − σM
    R = np.asarray(M @ V - (pencil.A @ V) * nu)
    Z = np.column_stack([pencil.refined(r) for r in R.T])
    W = R.T @ Z
    back = np.arange(k)[::-1]                                                    # ν ascending
    err, sine, rho, turned = _bounds(
        nu[back], 0.5 * (W + W.T)[np.ix_(back, back)], [np.sort(k - 1 - g) for g in groups[::-1]], math.inf,
        1.0 / (others_above - s) if math.isfinite(others_above) else 0.0)
    err, sine, rho, groups = err[back], sine[back], rho[back], [np.sort(k - 1 - g) for g in turned[::-1]]
    high = np.where(nu > err, s + 1.0 / np.maximum(nu - err, 1e-300), math.inf)
    return Enclosures(s + 1.0 / (nu + err) - rounding, high + rounding, sine, rho, groups)


# ---------------------------------------------------------------------------------------------------- all together
@dataclass(frozen=True)
class CertifiedModes:
    """The lowest modes with their proof: exactly ``lam.size`` eigenvalues lie below ``below``, they are ``lam`` (k,)
    ascending with the bounds ``lower`` and ``upper``, ``Phi`` (n, k) is M-orthonormal; ``groups`` of equal values and
    ``sine`` bounds of their eigenspaces as in :class:`Enclosures`. ``negative``: number of negative eigenvalues, one
    for each way in which the structure has lost its stability."""

    lam: np.ndarray
    Phi: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    below: float
    negative: int
    groups: list[np.ndarray]
    sine: np.ndarray
    n_factor: int


def certified_modes(K: Any, M: Any, k: int, order: np.ndarray | None = None, blocks: np.ndarray | None = None,
                    tol: float = 0.0, gap: float = 1e-5) -> CertifiedModes:
    """The ``k`` lowest eigenpairs, and the further ones that belong to the group of the last one, counted and bounded
    (module notes). K may be singular (a free body) or indefinite. ``gap``: relative distance that ends a group."""
    c = SpectrumCounter(K, M, order, blocks)
    n = c.K.shape[0]
    if not 1 <= k <= n - 2:
        raise ValueError(f"k must lie in [1, {n - 2}], got {k}")
    massive = int(np.count_nonzero(np.asarray(abs(c.M).sum(axis=0)).ravel()))   # unknowns without mass have no mode
    if k > massive:
        raise ValueError(f"only {massive} unknowns have a mass, and so there are no {k} modes")
    size = float(abs(c.K).sum(axis=0).max()) / max(float(abs(c.M).sum(axis=0).max()), 1e-300)
    shift = 0.0
    while True:                                                             # a shift with nothing below it
        try:
            p = c.at(shift)
            if p.certain and p.negative == 0:
                break
        except ShiftError:
            pass
        shift = -1e-6 * size if shift == 0.0 else 100.0 * shift
        if abs(shift) > 1e6 * size:
            raise ShiftError("no shift below the spectrum was found: is M positive definite?")
    more = 2
    while True:
        want = min(k + more, massive)
        lam, Phi, _ = _nearest_modes(c, p, want, tol)
        up = np.argsort(lam, kind="stable")
        lam, Phi = lam[up], Phi[:, up]
        if want == massive:
            m, s = massive, math.inf
            break
        width = np.diff(lam[k - 1:])
        end = np.flatnonzero(width > gap * np.maximum(np.abs(lam[k:]), 1e-9 * size))
        if end.size:
            m = k + int(end[0])
            s = 0.5 * float(lam[m - 1] + lam[m])
            break
        more *= 2
    if math.isfinite(s):
        found = c.below(s)
        if found != m:
            raise RuntimeError(f"{m} modes were computed below {s:.6g} and {found} are there")
    lam, Phi = lam[:m], Phi[:, :m]
    H, G = Phi.T @ (c.K @ Phi), Phi.T @ (c.M @ Phi)
    lam, Q = sla.eigh(0.5 * (H + H.T), 0.5 * (G + G.T))
    Phi = Phi @ Q
    e = enclosures(c.K, c.M, lam, Phi, others_above=s, pencil=p)
    return CertifiedModes(lam, Phi, e.lower, e.upper, s, int((e.upper < 0.0).sum()), e.groups, e.sine, c.n_factor)
