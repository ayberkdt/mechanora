"""Waves of a periodic medium, bounded from both sides for the medium itself, not for a mesh of it.

The medium is constant in every pixel (voxel) of a grid of equal parallelograms: the finished designs of the library are
such media, holes included. For its waves u(x + L_j) = e^{iφ_j}u(x), a(u, u) = ∫ ε(u):C:ε(u), b(u, u) = ∫ρ|u|², ::

    λ_j(φ) = min over j-dimensional spaces of the largest a(u, u)/b(u, u),        ω_j = √λ_j.

**From above** by the values of conforming elements (:meth:`PixelMedium.conforming`), a smaller choice of spaces.

**From below** (:meth:`PixelMedium.bounding`) by an inequality on every pixel T. Let Λu be the moments of u against the
polynomials of degree one inside T and on each side of T. The moments on a side are the same from both of its pixels. ::

    (1)   Z_T(Λu) ≤ a_T(u, u) − s b_T(u, u)     for every u on T with finite energy

makes the number of eigenvalues below s at most the number of negative eigenvalues of Σ_T Z_T, with the phases: on the
span of the waves below s, Σ_T Z_T(Λu) ≤ a − sb < 0, and Λu = 0 is impossible there because Z_T(0) = 0. No constant of
the literature, no convexity, no smoothness, no small mesh is needed, only (1). It is built in three steps on the unit
element (E = ρ = 1; a pixel of size h scales it):

1. *Stiffness.* K(û) = max_τ 2ℓ_τ(û) − ‖τ‖² over stress fields τ with linear tractions on the sides and a divergence of
   degree one, ‖·‖ the norm of the complementary energy, ℓ_τ(Λu) = ∫τ:ε(u): the principle of complementary energy, so
   K(Λu) ≤ a(u, u). The fields are cubic on each of the cones over the sides, equal tractions between them.
2. *What the moments do not see.* If Λw = 0 then ‖w‖² ≤ k₀ a(w, w). k₀ comes from the element itself: cut into m^d
   similar parts it is bounded by ‖w‖² ≤ Σ‖Pw‖² + (k₁/m²) a(w, w) with the moments P of the parts and K of the parts;
   k₁, the constant without the sides, satisfies k₁(1 − 1/m²) ≤ 1/λ_h by the same division, and needs nothing else.
3. *Mass.* Let ũ be any field with Λũ = û, w = u − ũ, η = sk₀ < 1. For the best τ of step 1, ∫τ:ε(w) = 0 and
   ‖σ(ũ) − τ‖² = a(ũ, ũ) − K(û), so that ::

       a(u, u) − sb(u, u) ≥ a(ũ, ũ) − sb(ũ, ũ) − [ (a(ũ, ũ) − K(û))^½ + s k₀^½ ‖ũ − Pũ‖ ]²/(1 − η)
                          ≥ K(û) − s { |û_T|² + 2/(1 − η) [ ‖ũ − Pũ‖² + k₀ (a(ũ, ũ) − K(û)) ] }.

   The bracket is made small by the choice of ũ among tensor polynomials. It is of fourth order in h for smooth waves.

With K_e = E h^{d−2} K and M_e = ρ h^d {…}, η = s k₀ h² ρ/E at the largest s wanted, the pencil of the moments has
λ_{h,j}(φ) ≤ λ_j(φ) as long as λ_{h,j} is below that s. For a uniform medium the bound is 2·10⁻⁴ to 1.5·10⁻³ below the
exact waves with 8 pixels a side.

**All phases** (:meth:`PixelMedium.gap`): :mod:`toporlogy.solvers.phase_cover` proves ω_n < a for the conforming pencil
and ω_{n+1} > b for the bounding one, for every φ. If b > a, no wave of the medium has a frequency between them,
whatever its direction. The phase is put where waves are slow (:meth:`~toporlogy.fem.bloch.PeriodicCell.phase_fields`).

**Limits.** Linear elasticity or a scalar wave, no damping; infinitely many cells; the pixels are the medium, a curved
boundary is not. Exact arithmetic up to the margins of the cover: no interval arithmetic.
"""
from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import numpy as np

from toporlogy.fem.bloch import BandGap, PeriodicCell
from toporlogy.references import cite
from toporlogy.solvers.phase_cover import PhaseCover, PhaseFamily, PhaseWaves, cover_phases

__all__ = ["BoundingElement", "MediumGap", "PixelMedium", "bounding_element"]

CUBIC = 3                #: degree of the stress fields; with less some elements have motions without stress
SAFE = 1e-10             #: relative room for the rounding errors of the element matrices
_PAIRS = {2: [(0, 0), (1, 1), (0, 1)], 3: [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]}            # Voigt


# -------------------------------------------------------------------------------------------------- polynomials
def _powers(p: int, dim: int) -> list[tuple[int, ...]]:
    every = [m for m in itertools.product(range(p + 1), repeat=dim) if sum(m) <= p]
    return sorted(every, key=lambda m: (sum(m), tuple(-v for v in m)))


def _gauss(n: int, dim: int) -> tuple[np.ndarray, np.ndarray]:
    """Points and weights on [−½, ½]^dim; one point of weight one for dim = 0."""
    g, w = np.polynomial.legendre.leggauss(n)
    pts = np.array(list(itertools.product(0.5 * g, repeat=dim)), float).reshape(-1, dim)
    return pts, np.array([math.prod(v) for v in itertools.product(0.5 * w, repeat=dim)])


def _line(t: np.ndarray, a: int, slope: bool = False) -> np.ndarray:
    """Legendre polynomial of degree a on [−½, ½], mean square one, or its derivative."""
    c = np.r_[np.zeros(a), math.sqrt(2.0 * a + 1.0)]
    if slope:
        return np.asarray(2.0 * np.polynomial.legendre.legval(2.0 * t, np.polynomial.legendre.legder(c)))
    return np.asarray(np.polynomial.legendre.legval(2.0 * t, c))


def _legendre(powers: Sequence[tuple[int, ...]], t: np.ndarray, slope: int = -1) -> np.ndarray:
    """(points, functions): products of Legendre polynomials, or their derivatives along the axis ``slope``."""
    out = np.ones((len(t), len(powers)))
    for f, m in enumerate(powers):
        for i, a in enumerate(m):
            out[:, f] *= _line(t[:, i], a, i == slope)
    return out


def _law(C: Any, dim: int) -> np.ndarray:
    """(nc, nc): elasticity in Voigt's order, or the tensor of a scalar wave."""
    A = np.asarray(C, float)
    A = A * np.eye(dim) if A.ndim == 0 else A
    if A.shape not in ((dim, dim), (len(_PAIRS[dim]),) * 2) or np.abs(A - A.T).max() > 1e-12 * np.abs(A).max():
        raise ValueError(f"law: a number, a symmetric ({dim}, {dim}) tensor or a symmetric elasticity matrix in "
                         "Voigt's order")
    if not np.linalg.eigvalsh(A)[0] > 0.0:
        raise ValueError("law: positive definite is required")
    return A


def _traction(normal: np.ndarray, nc: int) -> np.ndarray:
    """(components of u, nc): traction of a stress on a plane; its transpose turns a gradient into a strain."""
    dim = len(normal)
    if nc == dim:
        return np.asarray(normal[None, :])
    T = np.zeros((dim, nc))
    for c, (i, j) in enumerate(_PAIRS[dim]):
        T[i, c] += normal[j]
        if i != j:
            T[j, c] += normal[i]
    return T


# -------------------------------------------------------------------------------------------------- the element
@dataclass(frozen=True)
class BoundingElement:
    """The unit element (volume one, E = ρ = 1) of the module notes on the moments: first those inside, function by
    function, then those of the sides (axis, low and high end), each with all components. ``K`` stiffness; ``inner``
    number of moments inside, whose mass is one each; ``rest``: ‖ũ − Pũ‖² + k₀(a(ũ, ũ) − K); ``k0``, ``k1`` constants.
    """

    K: np.ndarray
    inner: int
    rest: np.ndarray
    k0: float
    k1: float


def _complementary(C: np.ndarray, A: np.ndarray) -> np.ndarray:
    """K of step 1 for the parallelepiped with the sides A (rows), volume one."""
    dim, nc, p = len(A), len(C), CUBIC
    nt = 1 if nc == dim else dim
    faces = [(a, s) for a in range(dim) for s in (0, 1)]
    mons = _powers(p, dim)
    nm, at = len(mons), {m: i for i, m in enumerate(mons)}
    N = len(faces) * nc * nm                                                       # a monomial of a component in a cone

    def part(f: int, c: int) -> slice:
        return slice((f * nc + c) * nm, (f * nc + c + 1) * nm)

    def values(X: np.ndarray) -> np.ndarray:
        return np.stack([np.prod(X ** np.array(m), axis=1) for m in mons], axis=1)

    def on_face(f: int, t: np.ndarray) -> np.ndarray:
        a, s = faces[f]
        return np.asarray((s - 0.5) * A[a] + t @ np.delete(A, a, axis=0))
    # complementary energy: a cone is r·(point of the side), r in (0, 1), with the volume element r^(d−1)/2
    F, S = np.zeros((N, N)), np.linalg.inv(C)
    ft, fw = _gauss(p + 2, dim - 1)
    r, rw = _gauss(p + 2, 1)
    r = r[:, 0] + 0.5
    for f in range(len(faces)):
        B = values((r[:, None, None] * on_face(f, ft)[None]).reshape(-1, dim))
        G = B.T @ (np.outer(rw * r ** (dim - 1), fw).ravel()[:, None] * 0.5 * B)
        F[f * nc * nm:(f + 1) * nc * nm, f * nc * nm:(f + 1) * nc * nm] = np.kron(S, G)
    slope = np.zeros((dim, nm, nm))
    for j, m in enumerate(mons):
        for i in range(dim):
            if m[i]:
                low = tuple(v - (k == i) for k, v in enumerate(m))
                slope[i, at[low], j] = m[i]
    div = np.zeros((len(faces), nt, nm, N))
    for f, i, c in itertools.product(range(len(faces)), range(dim), range(nc)):
        T = _traction(np.eye(dim)[i], nc)
        for a in range(nt):
            div[f, a][:, part(f, c)] += T[a, c] * slope[i]
    rows: list[np.ndarray] = []
    for f, (e, m) in itertools.product(range(len(faces)), enumerate(mons)):
        if sum(m) > 1:                                                            # the divergence has degree one
            rows += list(div[f, :, e])
        elif f:                                                            # and is one field in all cones
            rows += list(div[f, :, e] - div[0, :, e])
    lattice = np.array(_powers(p, dim - 1), float) / p                                  # points that fix a polynomial
    for f, g in itertools.combinations(range(len(faces)), 2):                            # equal tractions between cones
        (a, s), (b, u) = faces[f], faces[g]
        if a == b:
            continue
        span = np.vstack([((s - 0.5) * A[a] + (u - 0.5) * A[b])[None], np.delete(A, (a, b), axis=0)])
        T, B = _traction(np.linalg.svd(span)[2][-1], nc), values(lattice @ span)
        for i in range(nt):
            R = np.zeros((len(B), N))
            for c in range(nc):
                R[:, part(f, c)] += T[i, c] * B
                R[:, part(g, c)] -= T[i, c] * B
            rows += list(R)
    qt, qw = _gauss(p + 2, dim)
    mean = _legendre(_powers(1, dim), qt).T @ (qw[:, None] * values(qt @ A))
    work = [-np.einsum("fl,aln->fan", mean, div[0]).reshape(-1, N)]                        # rows: ℓ_τ of every moment
    on, normals = _powers(p, dim - 1), np.linalg.inv(A)
    for f, (a, s) in enumerate(faces):
        area = float(np.linalg.norm(normals[:, a]))                                               # volume one: 1/height
        T = _traction(normals[:, a] * (1.0 if s else -1.0) / area, nc)
        B = _legendre(on, ft).T @ (fw[:, None] * values(on_face(f, ft)))
        t = np.zeros((len(on), nt, N))
        for c in range(nc):
            t[:, :, part(f, c)] += np.einsum("i,fl->fil", T[:, c], B)
        rows += list(t[dim:].reshape(-1, N))                                                     # linear tractions only
        work.append(area * t[:dim].reshape(-1, N))
    R = np.array(rows)
    size = np.linalg.norm(R, axis=1)
    R = R[size > 1e-13] / size[size > 1e-13, None]
    _, sv, vt = np.linalg.svd(R)
    rank = int((sv > 1e-9 * sv[0]).sum())
    if rank < len(sv) and sv[rank] > 1e-12 * sv[0]:
        raise ValueError("the pixels are too flat for the stress fields")
    Z = vt[rank:].T
    Q = np.vstack(work) @ Z
    return np.asarray(Q @ np.linalg.solve(Z.T @ F @ Z, Q.T))


def _numbers(shape: Sequence[int], inner: int, side: int, periodic: bool) -> tuple[np.ndarray, np.ndarray]:
    """(ne, nl) numbers of the moments and (ne, nl, dim) steps to the neighbouring cell."""
    dim, n = len(shape), np.array(shape)
    I = np.stack([a.ravel() for a in np.meshgrid(*map(np.arange, shape), indexing="ij")], axis=1)
    big, ne = n + (0 if periodic else 1), len(I)
    dofs, steps = [np.arange(ne)[:, None] * inner + np.arange(inner)], [np.zeros((ne, inner, dim), np.int64)]
    for a, s in itertools.product(range(dim), (0, 1)):
        i = I + s * np.eye(dim, dtype=np.int64)[a]
        step = i // n if periodic else np.zeros_like(i)
        key = np.ravel_multi_index(tuple((i - step * n).T), tuple(big)) + a * int(np.prod(big))
        dofs.append(ne * inner + key[:, None] * side + np.arange(side))
        steps.append(np.repeat(step[:, None], side, axis=1))
    return np.hstack(dofs), np.concatenate(steps, axis=1)


def _constants(C: np.ndarray, A: np.ndarray, m: int) -> tuple[float, float]:
    """(k₀, k₁) of step 2 from the division into m^d parts."""
    dim, nt = len(A), 1 if len(C) == len(A) else len(A)
    K, inner = _complementary(C, A) * m ** (2 - dim), (dim + 1) * nt                        # of a part, sides A/m
    side, ne = dim * nt, m ** dim
    d, _ = _numbers((m,) * dim, inner, side, False)
    names, own = np.unique(d, return_inverse=True)
    d, n, off = own.reshape(d.shape), len(names), ne * inner
    G = np.zeros((n, n))
    np.add.at(G, (d[:, :, None], d[:, None, :]), K[None])
    I = np.stack([a.ravel() for a in np.meshgrid(*[np.arange(m)] * dim, indexing="ij")], axis=1)
    one, face = _powers(1, dim), _powers(1, dim - 1)
    qt, qw = _gauss(2, dim)
    ft, fw = _gauss(2, dim - 1)
    # moments of the whole element from those of its parts
    whole = np.zeros((inner, n))
    for e, i in enumerate(I):
        T = _legendre(one, (i + 0.5 + qt) / m - 0.5).T @ (qw[:, None] * _legendre(one, qt)) / ne
        whole[:, d[e, :inner]] += np.kron(T, np.eye(nt))
    outer = []
    for a, s in itertools.product(range(dim), (0, 1)):
        R = np.zeros((side, n))
        for e in map(int, np.flatnonzero(I[:, a] == s * (m - 1))):
            T = (_legendre(face, (np.delete(I[e], a) + 0.5 + ft) / m - 0.5).T
                 @ (fw[:, None] * _legendre(face, ft)) / m ** (dim - 1))
            R[:, d[e, inner + (2 * a + s) * side:inner + (2 * a + s + 1) * side]] += np.kron(T, np.eye(nt))
        outer.append(R)
    # k₁: |x − Px|²/ne against the least energy with these moments inside, polynomials taken out
    S = G[:off, :off] - G[:off, off:] @ np.linalg.solve(G[off:, off:], G[off:, :off])
    Q = whole[:, :off].T * math.sqrt(ne)                                                          # orthonormal columns
    X = np.linalg.svd(Q, full_matrices=True)[0][:, inner:]
    b, c = X.T @ S @ Q, Q.T @ S @ Q
    out = b @ np.linalg.pinv(0.5 * (c + c.T), rcond=1e-9, hermitian=True) @ b.T
    lam = float(np.linalg.eigvalsh(X.T @ S @ X - out)[0]) * ne
    k1 = 1.0 / (lam * (1.0 - 1.0 / m ** 2))
    # k₀: no moments of the whole element; a finite penalty can only make the bound larger
    L = np.vstack([whole, *outer])
    H = np.linalg.cholesky(G + 1e3 * float(np.trace(K)) / len(K) * L.T @ L)
    W = np.linalg.solve(H, np.eye(n)[:, :off])
    k0 = float(np.linalg.eigvalsh(W.T @ W)[-1]) / ne + k1 / m ** 2
    return k0 * (1.0 + 1e-6), k1 * (1.0 + 1e-6)


def _rest(C: np.ndarray, A: np.ndarray, K: np.ndarray, k0: float) -> np.ndarray:
    """Bracket of step 3 for the best ũ among tensor polynomials."""
    dim, nc, degree = len(A), len(C), 4 if len(A) == 2 else 3
    nt, full = 1 if nc == dim else dim, list(itertools.product(range(degree + 1), repeat=dim))
    t, w = _gauss(degree + 1, dim)
    ft, fw = _gauss(degree + 1, dim - 1)
    one, face, iA = _powers(1, dim), _powers(1, dim - 1), np.linalg.inv(A)
    rows = [np.kron(_legendre(one, t).T @ (w[:, None] * _legendre(full, t)), np.eye(nt))]
    for a, s in itertools.product(range(dim), (-0.5, 0.5)):
        V = _legendre(full, np.insert(ft, a, s, axis=1))
        rows.append(np.kron(_legendre(face, ft).T @ (fw[:, None] * V), np.eye(nt)))
    L, H = np.vstack(rows), _energy(C, iA, np.stack([_legendre(full, t, j) for j in range(dim)]), w)
    beyond = np.kron(np.diag([float(sum(m) > 1) for m in full]), np.eye(nt))
    Q = beyond + k0 * H
    mu = float(np.trace(Q))
    S = np.linalg.inv(L @ np.linalg.solve(Q + mu * L.T @ L, L.T)) - mu * np.eye(len(L))           # least xᵀQx, Lx = û
    return np.asarray(S - k0 * K)


def _energy(C: np.ndarray, iA: np.ndarray, slopes: np.ndarray, w: np.ndarray) -> np.ndarray:
    """∫ε:C:ε for functions with the derivatives ``slopes`` (dim, points, functions) along the sides."""
    dim, nc = len(iA), len(C)
    g = np.einsum("ij,jqf->iqf", iA, slopes)
    B = np.einsum("iac,iqf->cqfa", np.stack([_traction(e, nc) for e in np.eye(dim)]), g)
    B = B.reshape(nc, len(w), -1)
    return np.asarray(np.einsum("cqf,cd,dqg,q->fg", B, C, B, w, optimize=True))


@lru_cache(maxsize=64)
def _made(law: bytes, sides: bytes, dim: int, m: int) -> BoundingElement:
    A = np.frombuffer(sides).reshape(dim, dim)
    C = np.frombuffer(law)
    C = C.reshape((round(math.sqrt(C.size)),) * 2)
    K = _complementary(C, A)
    k0, k1 = _constants(C, A, m)
    R, inner = _rest(C, A, K, k0), (dim + 1) * (1 if len(C) == dim else dim)
    K, R = (1.0 - SAFE) * 0.5 * (K + K.T), 0.5 * (R + R.T) + SAFE * np.eye(len(K))
    for v in (K, R):
        v.setflags(write=False)
    return BoundingElement(K, inner, R, k0, k1)


@cite("carstensen_ern_puttkammer_2021", note="the aim, direct lower bounds of higher order, there with another element "
      "for −Δ; the element, its constants and the form with a count are derived here")
def bounding_element(law: Any, sides: Any, parts: int | None = None) -> BoundingElement:
    """The element that bounds a − sb from below (module notes) for a parallelogram or parallelepiped with the ``sides``
    (rows; only the shape counts) and the ``law`` of modulus one. ``parts``: division behind its constants, default 8
    in the plane and 3 in space."""
    A = np.asarray(sides, float)
    if A.shape not in ((2, 2), (3, 3)) or not abs(np.linalg.det(A)) > 1e-3 * np.prod(np.linalg.norm(A, axis=1)):
        raise ValueError("sides: 2 or 3 independent vectors of a pixel that is not flat")
    A = A / abs(np.linalg.det(A)) ** (1.0 / len(A))
    m = (8 if len(A) == 2 else 3) if parts is None else int(parts)
    if m < 2:
        raise ValueError("parts >= 2 is required")
    return _made(_law(law, len(A)).tobytes(), A.round(14).tobytes(), len(A), m)


def _conforming_element(C: np.ndarray, A: np.ndarray, degree: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(K, M, places of the nodes in sides of the element) of the Lagrange element with (degree + 1)^dim nodes."""
    dim, nt = len(A), 1 if len(C) == len(A) else len(A)
    t, w = _gauss(degree + 1, dim)
    full = list(itertools.product(range(degree + 1), repeat=dim))
    nodes = np.array(full, float) / degree - 0.5
    inv = np.linalg.inv(_legendre(full, nodes))
    volume = abs(float(np.linalg.det(A)))
    H = _energy(C, np.linalg.inv(A), np.stack([_legendre(full, t, j) @ inv for j in range(dim)]), w * volume)
    V = _legendre(full, t) @ inv
    return H, np.kron(V.T @ ((w * volume)[:, None] * V), np.eye(nt)), nodes


# -------------------------------------------------------------------------------------------------- the medium
@dataclass(frozen=True)
class MediumGap(BandGap):
    """:class:`~toporlogy.fem.bloch.BandGap` of the medium itself. ``below`` proves ω_n² < bottom[1]² with conforming
    elements, ``above`` ω_{n+1}² > top[0]² with bounding ones; ``mesh``: relative distance of the two bounds of ω_n
    and of ω_{n+1} at the phases of the extrema, what a finer grid could still give."""

    below: PhaseCover
    above: PhaseCover
    mesh: tuple[float, float]


class PixelMedium:
    """``E``, ``rho`` (n₁, …, n_d) moduli and densities of the pixels of one cell, both 0 in a hole; ``law``: elasticity
    of modulus one in Voigt's order, or a number (tensor) for a scalar wave div(E∇u) + ω²ρu = 0; a list of laws if the
    materials differ in more than their modulus, with ``which`` (n₁, …, n_d), the number of the law of every pixel;
    ``lattice`` (d, d): the vectors along which the axes of the arrays run, default the unit square or cube."""

    def __init__(self, E: Any, rho: Any, law: Any, lattice: Any = None, which: Any = None) -> None:
        self.E, self.rho = np.asarray(E, float), np.asarray(rho, float)
        self.dim = self.E.ndim
        if self.dim not in (2, 3) or self.rho.shape != self.E.shape:
            raise ValueError("E and rho: two arrays of the same shape with 2 or 3 axes")
        solid = self.rho > 0.0
        if not (np.isfinite(self.E).all() and np.isfinite(self.rho).all() and ((self.E > 0.0) == solid).all()
                and (self.E >= 0.0).all() and (self.rho >= 0.0).all() and solid.any()):
            raise ValueError("E and rho: finite, positive together or 0 together (a hole)")
        given = list(law) if which is not None else [law]
        self.laws = [_law(c, self.dim) for c in given]
        self.which = np.zeros(self.E.shape, np.int64) if which is None else np.asarray(which, np.int64)
        if len({len(c) for c in self.laws}) != 1 or self.which.shape != self.E.shape or not (
                (self.which >= 0) & (self.which < len(self.laws))).all():
            raise ValueError("which: the number of a law of the list for every pixel, all laws of one kind")
        self.lattice = np.eye(self.dim) if lattice is None else np.asarray(lattice, float)
        if self.lattice.shape != (self.dim,) * 2 or not abs(np.linalg.det(self.lattice)) > 0.0:
            raise ValueError(f"lattice: {self.dim} independent vectors")
        self.sides = self.lattice / np.array(self.E.shape)[:, None]
        self.ncomp = 1 if len(self.laws[0]) == self.dim else self.dim
        self._on = np.flatnonzero(solid.ravel())
        every = np.stack([a.ravel()[self._on] for a in (self.E, self.rho, self.which.astype(float))], axis=1)
        self._materials, kind = np.unique(every, axis=0, return_inverse=True)
        self._kind = kind.ravel()
        self._corner: np.ndarray | None = None
        self._layouts: dict[Any, PhaseFamily] = {}
        self._families: dict[tuple[str, float], PhaseFamily] = {}

    # ------------------------------------------------------------------------------------------------ gauge
    def _corners(self) -> np.ndarray:
        """(dim, pixels, 2, …, 2): at the corners of the solid pixels a function that grows by one over the lattice
        vector, more where waves are slow."""
        if self._corner is None:
            n, dim = np.array(self.E.shape), self.dim
            grid = np.stack(np.meshgrid(*[np.arange(v + 1) for v in n], indexing="ij"), -1).reshape(-1, dim)
            I = np.stack([a.ravel() for a in np.meshgrid(*map(np.arange, n), indexing="ij")], axis=1)
            ends = np.array(list(itertools.product((0, 1), repeat=dim)))
            cells = np.ravel_multi_index(tuple(np.moveaxis(I[:, None] + ends, 2, 0)), tuple(n + 1))
            one = [_conforming_element(c, self.sides, 1) for c in self.laws]
            K, M = (np.stack([e[i] for e in one]) for i in (0, 1))
            solid = self.rho.ravel() > 0.0                                        # a hole takes any change of the phase
            E = np.where(solid, self.E.ravel(), 1e-6 * self.E.max())
            rho = np.where(solid, self.rho.ravel(), self.rho.max())
            c = PeriodicCell(grid @ self.sides, self.lattice, cells, K, M, self.ncomp, self.which.ravel(), E, rho)
            self._corner = c.phase_fields()[:, cells[self._on]].reshape(dim, len(self._on), *(2,) * dim)
        return self._corner

    # ------------------------------------------------------------------------------------------------ pencils
    def with_fields(self, E: Any, rho: Any) -> PixelMedium:
        """The same cell with other moduli and densities, holes at the same places; keeps the layout and the phase
        fields of this medium, which are not the best for the new one."""
        out = PixelMedium(E, rho, self.laws, self.lattice, self.which)
        if not np.array_equal(out._on, self._on):
            raise ValueError("other holes: a new medium is needed")
        out._corner, out._layouts = self._corners(), self._layouts
        return out

    def bounding(self, limit: float) -> PhaseFamily:
        """The pencil whose eigenvalues up to ``limit`` (a square of a frequency) are not above those of the medium, at
        every phase (module notes)."""
        key = ("bounding", float(limit))
        if key not in self._families:
            if "bounding" not in self._layouts:
                self._layouts["bounding"] = self._bounding_layout()
            (h2, volume), eta, el, (E, rho) = self._scale(), self._eta(limit), self._bounds(), self._values()
            inside = np.diag((np.arange(el[0].K.shape[0]) < el[0].inner).astype(float))
            K, rest = np.stack([e.K for e in el]), np.stack([e.rest for e in el])
            M = rho * volume * (inside + 2.0 / (1.0 - eta[:, None, None]) * rest)
            self._families[key] = self._layouts["bounding"].with_kinds(E * K * volume / h2, M, self._kind)
        return self._families[key]

    def conforming(self, degree: int = 2) -> PhaseFamily:
        """The pencil of conforming elements with (degree + 1)^d nodes a pixel: its eigenvalues are not below those of
        the medium, at every phase."""
        key = ("conforming", float(degree))
        if key not in self._families:
            one = [_conforming_element(c, self.sides, int(degree)) for c in self.laws]
            if key not in self._layouts:
                self._layouts[key] = self._conforming_layout(one[0][2], int(degree))
            E, rho = self._values()
            K, M = (np.stack([one[int(c)][i] for c in self._materials[:, 2]]) for i in (0, 1))
            self._families[key] = self._layouts[key].with_kinds(E * K, rho * M, self._kind)
        return self._families[key]

    def _values(self) -> tuple[np.ndarray, np.ndarray]:
        """(E, ρ) of every material, to multiply its element matrices with."""
        return self._materials[:, 0, None, None], self._materials[:, 1, None, None]

    def _bounds(self) -> list[BoundingElement]:
        """The unit element of every material."""
        return [bounding_element(self.laws[int(c)], self.sides) for c in self._materials[:, 2]]

    def _scale(self) -> tuple[float, float]:
        """(square of the size, volume) of a pixel."""
        volume = abs(float(np.linalg.det(self.sides)))
        return volume ** (2.0 / self.dim), volume

    def _eta(self, limit: float) -> np.ndarray:
        """η of every material (module notes)."""
        k0 = np.array([e.k0 for e in self._bounds()])
        eta = np.asarray(float(limit) * k0 * self._scale()[0] * self._materials[:, 1] / self._materials[:, 0])
        if not eta.max() < 0.9:
            raise ValueError(f"the pixels are too large for ω = {math.sqrt(limit):.6g}: "
                             f"{math.sqrt(eta.max() / 0.5):.2g} times as many a side would do")
        return eta

    def _pixels(self) -> np.ndarray:
        """(solid pixels, dim): their indices."""
        every = np.meshgrid(*map(np.arange, self.E.shape), indexing="ij")
        return np.stack([a.ravel() for a in every], axis=1)[self._on]

    def _bounding_layout(self) -> PhaseFamily:
        dim, nt, inner, ne = self.dim, self.ncomp, (self.dim + 1) * self.ncomp, len(self._on)
        side, X = dim * nt, self._corners()
        nl = inner + 2 * dim * side
        dofs, step = (a[self._on] for a in _numbers(self.E.shape, inner, side, True))
        t, w = _gauss(3, dim)
        ft, fw = _gauss(3, dim - 1)
        one, face = _legendre(_powers(1, dim), t), _legendre(_powers(1, dim - 1), ft)
        J, place = np.zeros((dim, ne, nl, nl)), np.zeros((int(dofs.max()) + 1, dim))
        mean = X.reshape(dim, ne, -1).mean(axis=2)

        def rise(V: np.ndarray, b: int) -> np.ndarray:
            """Mean difference along the axis b of the corners (dim, ne, 2, …)."""
            return np.asarray(np.diff(V, axis=2 + b).reshape(dim, ne, -1).mean(axis=2)[:, :, None, None])
        for b in range(dim):
            R = np.kron(one.T @ ((w * t[:, b])[:, None] * one), np.eye(nt))
            J[:, :, :inner, :inner] += rise(X, b) * R
        place[dofs[:, :inner].ravel()] = np.repeat(mean.T, inner, axis=0)
        for g, (a, s) in enumerate(itertools.product(range(dim), (0, 1))):
            on, V = slice(inner + g * side, inner + (g + 1) * side), np.take(X, s, axis=2 + a)
            level = V.reshape(dim, ne, -1).mean(axis=2)
            J[:, :, on, on] = (level - mean)[:, :, None, None] * np.eye(side)
            for b in range(dim - 1):
                R = np.kron(face.T @ ((fw * ft[:, b])[:, None] * face), np.eye(nt))
                J[:, :, on, on] += rise(V, b) * R
            place[dofs[:, on].ravel()] = np.repeat(level.T - step[:, on.start], side, axis=0)
        return PhaseFamily(np.zeros((1, nl, nl)), np.zeros((1, nl, nl)), np.zeros(ne, np.int64), dofs, step, J, place,
                           np.arange(ne))

    def _conforming_layout(self, nodes: np.ndarray, degree: int) -> PhaseFamily:
        dim, nt, n, pixels = self.dim, self.ncomp, np.array(self.E.shape) * degree, self._pixels()
        ne, nl = len(pixels), len(nodes) * nt
        g = pixels[:, None] * degree + np.rint((nodes + 0.5) * degree).astype(np.int64)
        step = g // n
        number = np.ravel_multi_index(tuple(np.moveaxis(g - step * n, 2, 0)), tuple(n))
        dofs = (number[:, :, None] * nt + np.arange(nt)).reshape(ne, nl)
        X = self._corners().reshape(dim, ne, -1)
        ends = np.array(list(itertools.product((-0.5, 0.5), repeat=dim)))
        v = X @ np.prod(0.5 + 2.0 * ends[:, None] * nodes[None], axis=2)                                 # at the nodes
        x = np.repeat(v - X.mean(axis=2, keepdims=True), nt, axis=2)
        place = np.zeros((int(np.prod(n)) * nt, dim))
        place[dofs.ravel()] = np.repeat(np.moveaxis(v, 0, 2) - step, nt, axis=1).reshape(-1, dim)
        return PhaseFamily(np.zeros((1, nl, nl)), np.zeros((1, nl, nl)), np.zeros(ne, np.int64), dofs,
                           np.repeat(step, nt, axis=1), x[..., None] * np.eye(nl), place, np.arange(ne))

    def slopes(self, W: PhaseWaves, weights: np.ndarray, limit: float | None = None) -> tuple[np.ndarray, np.ndarray]:
        """(∂/∂E, ∂/∂ρ) of Σ_i w_iλ_i in the shape of the medium, for waves ``W`` of the conforming pencil or, with its
        ``limit``, of the bounding one; equal eigenvalues need equal weights."""
        n, volume = len(weights), self._scale()[1]
        name: Any = ("conforming", 2.0) if limit is None else "bounding"
        layout = self._layouts[name]
        u = layout.local(W, n)
        w, lam = np.asarray(weights, float), W.lam[:n]

        dE, dr = np.zeros(len(u)), np.zeros(len(u))

        def form(A: np.ndarray, c: np.ndarray, on: np.ndarray) -> np.ndarray:
            return np.asarray(np.einsum("eag,ab,ebg,g->e", u[on].conj(), A, u[on], c, optimize=True).real)
        for i, c in enumerate(self.laws):
            on = np.flatnonzero(self._materials[self._kind, 2] == i)
            if limit is None:
                K, M, _ = _conforming_element(c, self.sides, 2)
                dE[on], dr[on] = form(K, w, on), -form(M, w * lam, on)
                continue
            el, eta = bounding_element(c, self.sides), self._eta(limit)[self._kind[on]]
            E, rho, _ = self._materials[self._kind[on]].T
            rest = 2.0 * volume / (1.0 - eta) ** 2 * form(el.rest, w * lam, on)
            dE[on] = form(el.K, w, on) * volume / self._scale()[0] + rest * eta * rho / E
            dr[on] = -volume * np.einsum("eag,g->e", np.abs(u[on][:, :el.inner]) ** 2, w * lam) - rest
        out = np.zeros((2, self.E.size))
        out[:, self._on] = dE, dr
        return out[0].reshape(self.E.shape), out[1].reshape(self.E.shape)

    # ------------------------------------------------------------------------------------------------ symmetry
    def symmetry(self, tol: float = 1e-12) -> list[np.ndarray]:
        """Signed permutations g of the axes that map the medium onto itself, up to a translation; ω(gφ) = ω(φ) for
        them. In integers for the arrays, to ``tol`` for lattice and law."""
        out, metric = [], self.lattice @ self.lattice.T
        stack = np.stack([self.E / self.E.max(), self.rho / self.rho.max(), self.which / len(self.laws)])
        axes = tuple(range(1, self.dim + 1))
        for order in itertools.permutations(range(self.dim)):
            for signs in itertools.product((1, -1), repeat=self.dim):
                g = np.zeros((self.dim,) * 2, np.int64)
                g[range(self.dim), order] = signs
                turned = np.transpose(stack, (0, *(1 + a for a in order)))
                turned = np.flip(turned, tuple(1 + i for i, s in enumerate(signs) if s < 0))
                if turned.shape != stack.shape or np.abs(g @ metric @ g.T - metric).max() > tol * np.abs(metric).max():
                    continue
                R = np.linalg.solve(self.lattice, g @ self.lattice).T                        # x′ = Rx for ξ′ = gξ
                if any(np.abs(_turned_law(c, R) - c).max() > tol * np.abs(c).max() for c in self.laws):
                    continue
                far = np.fft.fftn(stack, axes=axes) * np.fft.fftn(turned, axes=axes).conj()
                like = np.fft.ifftn(far, axes=axes).real.sum(axis=0)
                for step in np.argwhere(like > like.max() - 1e-9 * (stack ** 2).sum())[:8]:
                    if np.array_equal(np.roll(turned, step, axis=axes), stack):
                        out.append(g)
                        break
        return out

    # ------------------------------------------------------------------------------------------------ results
    def bands(self, phase: Any, n: int = 6) -> tuple[np.ndarray, np.ndarray]:
        """(n,), (n,): bounds of the ``n`` lowest frequencies of the medium at one phase, from below and from above."""
        up = self.conforming().lowest(phase, n, 1.0, tol=1e-6).lam
        limit = 1.001 * float(up[-1])
        low = np.minimum(self.bounding(limit).counted(phase, n, math.sqrt(max(limit, 1e-300))), limit)
        return np.sqrt(low), np.sqrt(np.maximum(up, 0.0))

    def gap(self, n: int, tol: float = 0.01, start: int | None = None, extra: int = 6, most: int = 5000) -> MediumGap:
        """Largest ω_n and smallest ω_{n+1} of the medium over all phases, enclosed (module notes); the covers spend
        ``tol`` of the frequency, the rest is the distance of the two bounds on this grid."""
        if n < 1 or not 0.0 < tol < 0.5:
            raise ValueError("n >= 1 and 0 < tol < 0.5 are required")
        upper, group, rel = self.conforming(), self.symmetry(), 2.0 * tol
        below = cover_phases(upper, n, False, rel, None, group, start, extra, most)
        w = math.sqrt(below.value)
        found = [np.pi * np.array(c, float) for c in np.ndindex(*(2,) * self.dim)] + [below.at]
        limit = min(float(upper.lowest(p, n + 1, w).lam[n]) for p in found)                 # above the smallest ω_{n+1}
        lower = self.bounding(limit)
        above = cover_phases(lower, n, True, rel, None, group, start, extra, most)
        if not above.value <= limit:
            raise RuntimeError("the lower bound passed the upper one: a defect")
        bottom = math.sqrt(min(float(lower.counted(below.at, n, w)[n - 1]), limit))
        top = math.sqrt(float(upper.lowest(above.at, n + 1, w, tol=1e-6).lam[n]))
        return MediumGap(n, (bottom, math.sqrt(below.value)), (math.sqrt(above.value), top), below.at, above.at,
                         below.solves + above.solves, below, above,
                         (1.0 - bottom / math.sqrt(below.best), 1.0 - math.sqrt(above.best) / top))


def _turned_law(C: np.ndarray, R: np.ndarray) -> np.ndarray:
    """The law of the material turned by the orthogonal matrix R."""
    dim = len(R)
    if len(C) == dim:
        return np.asarray(R @ C @ R.T)
    pairs = _PAIRS[dim]
    T = np.zeros_like(C)                                                    # stress of the turned body in Voigt's order
    for c, (i, j) in enumerate(pairs):
        for d, (k, m) in enumerate(pairs):
            T[c, d] = R[i, k] * R[j, m] + (R[i, m] * R[j, k] if k != m else 0.0)
    return np.asarray(T @ C @ T.T)
