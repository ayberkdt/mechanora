"""What a structure does after it has buckled, and how much of its load an imperfection takes away (Koiter).

A buckling load says when a perfect structure can leave its shape, not what the real one carries. A column goes on
beyond its critical load; a frame or an arch with a deviation of a hundredth of its thickness may fail far below it. The
difference is in the third and fourth derivatives of the energy at the critical state, and here they are exact: the
energy of the solid (:class:`~toporlogy.fem.cubic_model.StVKSolid`) is a polynomial of degree four in the
displacements, so that differences of its tangent give its derivatives without an error of truncation.

**Critical state** (:func:`critical_state`). The equilibrium under λf is followed, bending before buckling included, to
the load λ_c at which the lowest eigenvalue of the tangent W″ is zero. The path itself passes that load smoothly, but
its equations are singular there; it is taken from two states at a small distance on both sides, and only the parts
that are not singular are solved for at λ_c. A state whose mode φ takes up work of the load (φᵀf ≠ 0) is a limit
point: the structure snaps, and there is nothing to expand.

**Reduction** (:class:`PostBuckling`). With the modes φ_i, u = u_c + Δλ u′ + Σξ_iφ_i + ½Σξ_iξ_jw_ij and w from its own
equilibrium (W″w_ij = −W‴[φ_i, φ_j] outside of the modes), the energy that decides is ::

    ½(μ_iδ_ij + Δλ C_ij + κ_ij λ/λ_c) ξ_iξ_j + ⅙A_ijk ξ_iξ_jξ_k + 1/24 B_ijkl ξ_iξ_jξ_kξ_l − (Δλ h_i + γ_i λ/λ_c) ξ_i,

    C_ij = W‴[φ_i, φ_j, u′],   A = W‴[φφφ],   B = W⁗[φφφφ] + Σ₃ W‴[φ_i, φ_j, w_kl].

One mode, no imperfection: λ/λ_c = 1 + aξ + bξ², a = −A/(2Cλ_c), b = −B/(6Cλ_c). a ≠ 0: one direction of the
deflection is weak, and b is not complete (terms Δλξ³ and Δλ²ξ² of the same order are left out). a = 0, b < 0: both
directions are weak. a = 0, b > 0: the structure carries more than λ_c.

**Imperfections** are deviations ψ of the shape without stress: strain E(u + ψ) − E(ψ). Two sets of numbers count, both
linear in ψ. γ_i = p_iᵀψ pushes the structure into the mode and takes away a load of the order γ^(1/2) (a ≠ 0) or
γ^(2/3) (a = 0). κ_ij = q_ijᵀψ changes the critical load itself, by the order κ: it is all that a symmetric deviation
of a symmetric structure does. p_i = −∂/∂ψ of φ_iᵀ(internal force) at the critical state; for deviations that leave
the supports alone these are the forces ∫B(0)ᵀD B(u_c)φ_i that would bend the unloaded structure into the mode. The
largest load follows from the small energy, by its path from zero load (:meth:`PostBuckling.limit_loads`), for many
imperfections at once. Hence

* **the worst shape** (:meth:`PostBuckling.worst`) of all that are not larger than ε in a given norm. For small ε it is
  W⁻¹p, W the matrix of the norm: the buckling mode only if the size is measured by strain energy;
* **random shapes** (:meth:`PostBuckling.sample`): the numbers are Gaussian if the shape is, and few. For one mode and γ
  alone the distribution of the largest load is known in closed form (:meth:`PostBuckling.probability`). A measurement
  of the shape at some points narrows the field (:func:`shape_fields`).

**Limits.** An expansion: right for small imperfections, with an error that grows like the next power of the deflection.
:class:`~toporlogy.fem.imperfect.ImperfectStructure` is the whole solid with the same imperfection, to see how far it
holds. Elastic material, small strains, dead loads. Thin parts need elements that bend (a mesh of Q9, T6, T10) and
enough of them: b is a small difference of large numbers there. Modes that nearly coincide have to be taken together
(``modes``): the first one alone would be weakened by what it leaves out.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import permutations
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import ndtr

from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.cubic_model import StVKSolid
from toporlogy.references import cite
from toporlogy.solvers.eigen_count import certified_modes

__all__ = ["CriticalState", "PostBuckling", "bordered_solver", "critical_state", "deviation_norm", "second_force",
           "shape_fields", "stress_stiffness"]



def deviation_norm(solid: StVKSolid, length: float = 0.0) -> sp.csr_matrix:
    """Matrix W (ndof, ndof) of the size of a deviation, ψᵀWψ = mean of |ψ|² + ``length``² · mean of |∇ψ|² over the
    volume of the ``solid``: a root mean square that does not allow shapes much shorter than the length."""
    el = solid.model.elastic
    if hasattr(el, "linear_buckling"):
        dV = np.asarray(el.linear_buckling()._dV)
    else:
        d = solid.model.domain
        dV = np.full(solid.dV.shape, d.h ** d.dim * (d.thickness if d.dim == 2 else 1.0) / solid.dV.shape[1])
    V, nn = float(dV.sum()), solid.dN.shape[2]
    share = np.repeat(dV.sum(axis=1) / (nn * V), nn * solid.dim)
    W = sp.diags(np.bincount(solid.edof.ravel(), weights=share, minlength=solid.ndof)).tocsr()
    if length:
        k = np.einsum("eqni,eqmi,eq->enm", solid.dN, solid.dN, dV / V, optimize=True)
        nl = nn * solid.dim
        ke = np.einsum("enm,ij->enimj", k, np.eye(solid.dim)).reshape(len(k), nl, nl)
        i, j = np.repeat(solid.edof, nl, axis=1).ravel(), np.tile(solid.edof, (1, nl)).ravel()
        W = W + length ** 2 * sp.coo_matrix((ke.ravel(), (i, j)), shape=W.shape).tocsr()
    return sp.csr_matrix(W)


@dataclass(frozen=True)
class CriticalState:
    """``load`` λ_c with the displacements ``u`` (ndof,) and their ``rate`` du/dλ along the path before buckling,
    without the part of modes that the load pushes; ``modes`` (ndof, m), largest displacement of a node 1; ``values``
    (m,) μ_i = φ_iᵀW″φ_i, the first one zero; ``linear``: load of the linear buckling analysis."""

    load: float
    u: np.ndarray
    rate: np.ndarray
    modes: np.ndarray
    values: np.ndarray
    linear: float


@dataclass(frozen=True)
class _State:
    """Equilibrium under ``lam``: free displacements ``x``, dx/dλ, lowest eigenvalue of the tangent and its vector."""

    lam: float
    x: np.ndarray
    rate: np.ndarray
    mu: float
    phi: np.ndarray


def second_force(solid: StVKSolid, H: np.ndarray, X: np.ndarray, Y: np.ndarray, unit: float = 1.0) -> np.ndarray:
    """W‴[x, y, ·] (ndof,) at the displacement gradient ``H`` of the points, for two directions with the gradients ``X``
    and ``Y`` (ne, nq, dim, dim). With ``unit`` = 0 the change of the internal force by a deviation ψ instead of u."""
    F = H + np.eye(solid.dim)
    Tx, Ty = (solid._stress(solid._voigt(np.einsum("eqki,eqkj->eqij", F, G))) for G in (X, Y))
    N = solid._stress(solid._voigt(np.einsum("eqki,eqkj->eqij", X, Y)))
    return solid._nodal(X @ Ty + Y @ Tx + (F if unit else H) @ N)


def stress_stiffness(solid: StVKSolid, S: np.ndarray) -> sp.csr_matrix:
    """(free, free) of ∫∇δu : ∇u S for the stresses ``S`` (ne, nq, dim, dim) of the points."""
    g = np.einsum("eqni,eqij,eqmj,eq->enm", solid.dN, S, solid.dN, solid.dV, optimize=True)
    nl = solid.edof.shape[1]
    ke = np.einsum("enm,ij->enimj", g, np.eye(solid.dim)).reshape(len(g), nl, nl)
    i, j = np.repeat(solid.edof, nl, axis=1).ravel(), np.tile(solid.edof, (1, nl)).ravel()
    A = sp.coo_matrix((ke.ravel(), (i, j)), shape=(solid.ndof,) * 2).tocsr()
    return sp.csr_matrix(A[solid.free][:, solid.free])


def bordered_solver(K: Any, Q: np.ndarray, R: np.ndarray | None = None) -> Any:
    """Solver of [[K, Q], [Rᵀ, 0]] (x; y) = (b; c) for regular systems with a singular K; b (n, …), c (m, …) or None.
    Returns (x, y). R = Q by default."""
    n, m = K.shape[0], Q.shape[1]
    R = Q if R is None else R
    k = float(abs(K).max())
    q, r = (k / max(float(np.abs(v).max()), 1e-300) for v in (Q, R))
    lu = spla.splu(sp.csc_matrix(sp.bmat([[K, sp.csr_matrix(q * Q)], [sp.csr_matrix(r * R.T), None]])))

    def solve(b: np.ndarray, c: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        z = lu.solve(np.concatenate([b, np.zeros((m, *b.shape[1:])) if c is None else r * np.asarray(c, float)]))
        return np.asarray(z[:n]), np.asarray(z[n:]) * q
    return solve


def _lowest(solid: StVKSolid, K: Any, k: int, scale: float) -> tuple[np.ndarray, np.ndarray]:
    """The k lowest eigenvalues, with all copies of the last one, and their vectors. They are counted after a shift by
    ``scale``, their size in the unloaded structure: next to the critical load distances relative to themselves mean
    nothing."""
    c = certified_modes(K + scale * solid.M, solid.M, k, gap=1e-3)
    return c.lam - scale, c.Phi


def _march(solid: StVKSolid, p: np.ndarray, lam: float, guess: np.ndarray, reach: float, scale: float
           ) -> _State | None:
    """Equilibrium under λp by Newton's method from ``guess``, or None if there is none within ``reach`` of it."""
    x, size = guess.copy(), abs(lam) * float(np.linalg.norm(p))
    for it in range(20):
        r = lam * p - solid.force(solid.whole(x))[solid.free]
        K = solid.tangent(solid.whole(x))
        small = float(np.linalg.norm(r)) <= 1e-11 * size + 1e-15 * float(abs(K).max()) * float(np.linalg.norm(x))
        try:
            lu = spla.splu(sp.csc_matrix(K))
        except RuntimeError:
            return None
        d = lu.solve(r)
        if not np.isfinite(d).all():
            return None
        x = x + d
        if float(np.linalg.norm(x - guess)) > reach:
            return None
        if small or (it and float(np.linalg.norm(d)) <= 1e-13 * float(np.linalg.norm(x))):
            K = solid.tangent(solid.whole(x))
            val, Phi = _lowest(solid, K, 1, scale)
            return _State(lam, x, np.asarray(spla.splu(sp.csc_matrix(K)).solve(p)), float(val[0]), Phi[:, 0])
    return None


def _between(a: _State, b: _State, lam: float) -> np.ndarray:
    """Displacements at λ from values and rates of two states."""
    h = b.lam - a.lam
    t = (lam - a.lam) / h
    return np.asarray((1 + 2 * t) * (1 - t) ** 2 * a.x + t * t * (3 - 2 * t) * b.x
                      + h * t * (1 - t) ** 2 * a.rate - h * t * t * (1 - t) * b.rate)


@cite("koiter_1945", note="stability judged by the third and fourth derivatives of the energy; not read, derived in "
                          "the module notes")
def critical_state(solid: StVKSolid, f: np.ndarray, modes: int = 1, steps: int = 8, near: float = 0.01,
                   limit: float = 50.0) -> CriticalState:
    """The first load factor at which the structure under λ ``f`` (ndof,) loses its stability (module notes), with the
    ``modes`` lowest modes there. The path before is followed in steps of the linear critical load over ``steps``,
    smaller where it bends, up to ``limit`` times that load; ``near``: distance of the two states around λ_c over λ_c.
    """
    fr, p = solid.free, np.asarray(f, float).reshape(-1)[solid.free]
    if not np.linalg.norm(p) > 0.0 or not 1 <= modes < fr.size - 2:
        raise ValueError("a load on the free degrees of freedom and 1 <= modes are required")
    lu = spla.splu(sp.csc_matrix(solid.K))
    rest = np.zeros(fr.size)
    rate = np.asarray(lu.solve(p))
    KG = stress_stiffness(solid, solid._stress(solid._voigt(solid._gradient(solid.whole(rate)))))
    nu, _ = largest_inverse_factors(solid.K, KG, lu.solve, 1)
    if not nu[0] > 0.0:
        raise ValueError("the structure does not buckle under this load, only under the opposite one")
    linear = 1.0 / float(nu[0])
    c = certified_modes(solid.K, solid.M, 1)
    scale = float(c.lam[0])
    if not scale > 0.0:
        raise ValueError("the structure can move without load: supports are missing")
    a, step = _State(0.0, rest, rate, scale, c.Phi[:, 0]), linear / max(int(steps), 1)
    b: _State | None = None
    while b is None:                                                                     # a state with the mode beyond
        jump = step * a.rate
        s = _march(solid, p, a.lam + step, a.x + jump, 0.25 * float(np.linalg.norm(jump)), scale)
        if s is None:
            step *= 0.5
            if step < 1e-4 * linear:
                raise ValueError(f"no equilibrium next to {a.lam:.6g} times the load: the structure snaps at a limit "
                                 "point before it buckles; follow its path (solvers.continuation)")
        elif s.mu <= 0.0:
            b = s
        elif s.lam > limit * linear:
            raise ValueError(f"no critical load below {limit:g} times the one of the linear analysis")
        else:
            a, step = s, min(1.5 * step, linear / max(int(steps), 1))
    for _ in range(60):                                                             # both states close, none too close
        guess = a.lam + (b.lam - a.lam) * a.mu / (a.mu - b.mu)
        d = near * guess
        if 0.25 * d <= guess - a.lam <= 1.25 * d and 0.25 * d <= b.lam - guess <= 1.25 * d:
            break
        lam = guess + d if 0.25 * d <= guess - a.lam <= 1.25 * d else guess - d
        s = _march(solid, p, lam, _between(a, b, lam), math.inf, scale)
        if s is None:
            raise ValueError(f"no equilibrium next to the critical load {guess:.6g}")
        a, b = (s, b) if s.mu > 0.0 else (a, s)
    else:
        raise RuntimeError("no two states around the critical load were found")
    lam = a.lam + (b.lam - a.lam) * a.mu / (a.mu - b.mu)
    m, step = int(modes), math.inf
    x = _between(a, b, lam)
    val, Phi = _lowest(solid, solid.tangent(solid.whole(x)), m, scale)
    if val.size > m:
        raise ValueError(f"the modes {m} to {val.size} have the same critical value: ask for {val.size} modes")
    for _ in range(30):
        x = _between(a, b, lam)
        for _ in range(3):                                                    # all that is not singular, to rounding
            K = solid.tangent(solid.whole(x))
            x = x + bordered_solver(K, np.asarray(solid.M @ Phi))(lam * p - solid.force(solid.whole(x))[fr])[0]
        K = solid.tangent(solid.whole(x))
        val, Phi = (v[..., :m] for v in _lowest(solid, K, m, scale))
        rate = bordered_solver(K, np.asarray(solid.M @ Phi))(p)[0]
        G = solid._gradient(solid.whole(Phi[:, 0]))
        slope = float(second_force(solid, solid._gradient(solid.whole(x)), G, G)[fr] @ rate)
        new = lam - float(val[0]) / slope if slope != 0.0 else math.nan
        if not a.lam < new < b.lam:
            raise RuntimeError("the critical load did not settle between the two states around it")
        step, was = abs(new - lam), step
        lam = new
        if step <= 1e-12 * lam or step >= 0.5 * was and step <= 1e-6 * lam:                        # rounding remains
            break
    else:
        raise RuntimeError("the critical load did not settle")
    work = abs(float(Phi[:, 0] @ p)) / (float(np.linalg.norm(Phi[:, 0])) * float(np.linalg.norm(p)))
    if work > 1e-6:
        raise ValueError(f"the mode at {lam:.6g} times the load takes up work of the load (cosine {work:.1e}): a limit "
                         "point, not a bifurcation")
    val = np.concatenate([[0.0], val[1:]])
    t, h = (lam - a.lam) / (b.lam - a.lam), b.lam - a.lam                       # the path has a part along the modes
    along = 6.0 * t * (1.0 - t) * (b.x - a.x) / h + (1.0 - t) * (1.0 - 3.0 * t) * a.rate + t * (3.0 * t - 2.0) * b.rate
    free = np.abs(Phi.T @ p) <= 1e-6 * np.linalg.norm(Phi, axis=0) * np.linalg.norm(p)
    rate = rate + Phi @ np.where(free, Phi.T @ np.asarray(solid.M @ along), 0.0)
    out = solid.whole(Phi)
    size = np.linalg.norm(out.reshape(-1, solid.dim, Phi.shape[1]), axis=1).max(axis=0)
    sign = np.where(out[np.abs(out).argmax(axis=0), np.arange(Phi.shape[1])] < 0.0, -1.0, 1.0)
    return CriticalState(float(lam), solid.whole(x), solid.whole(rate), out * sign / size, val / size ** 2, linear)


def _even(T: np.ndarray) -> np.ndarray:
    """The part that does not depend on the order of the indices."""
    turns = list(permutations(range(T.ndim)))
    return np.asarray(sum(np.transpose(T, q) for q in turns) / len(turns))


class PostBuckling:
    """The small energy of ``solid`` under the dead load ``f`` at a ``state`` of :func:`critical_state` (module notes).
    ``A`` and ``B`` hold its third and fourth derivatives by (ξ_1 … ξ_m, Δλ), ``h`` (m,) the work of the load on the
    modes; ``W2`` (ndof, m + 1, m + 1) the fields w; ``P`` (ndof, m) with γ = Pᵀψ, ``Q`` (ndof, r) with the numbers of a
    deviation that multiply two of (ξ, Δλ)."""

    def __init__(self, solid: StVKSolid, f: np.ndarray, state: CriticalState) -> None:
        self.solid, self.state, fr = solid, state, solid.free
        p, m = np.asarray(f, float).reshape(-1)[fr], state.modes.shape[1]
        E = np.column_stack([state.modes, state.rate])                                # the load is one more direction
        F, n = E[fr], m + 1
        self.pairs = [(i, j) for i in range(n) for j in range(i, n)]
        H = solid._gradient(state.u)
        S = solid._stress(solid._voigt(H) + 0.5 * solid._voigt(np.einsum("eqki,eqkj->eqij", H, H)))
        G = [solid._gradient(E[:, i]) for i in range(n)]
        t, N = np.zeros((fr.size, n, n)), np.zeros((*H.shape[:2], len(solid.pairs), n, n))
        for i, j in self.pairs:
            t[:, i, j] = t[:, j, i] = second_force(solid, H, G[i], G[j])[fr]
            N[..., i, j] = N[..., j, i] = solid._voigt(np.einsum("eqki,eqkj->eqij", G[i], G[j]))
        w = -bordered_solver(solid.tangent(state.u), np.asarray(solid.M @ F[:, :m]))(t.reshape(fr.size, -1))[0]
        w = w.reshape(t.shape)
        self.W2 = solid.whole(w)
        self.A = _even(np.einsum("nij,nk->ijk", t, F))
        self.B = 3.0 * _even(np.einsum("eqvij,evw,eqwkl,eq->ijkl", N, solid.D, N, solid.dV, optimize=True)
                             + np.einsum("nij,nkl->ijkl", t, w))
        h = F[:, :m].T @ p
        idle = np.abs(h) <= 1e-6 * np.linalg.norm(F[:, :m], axis=0) * np.linalg.norm(p)
        self.h = np.where(idle, 0.0, h)
        for k in np.flatnonzero(idle):                                         # ξ_k counts from the unbuckled path
            for at in {tuple(q) for q in permutations((int(k), m, m))}:
                self.A[at] = 0.0
            for at in {tuple(q) for q in permutations((int(k), m, m, m))}:
                self.B[at] = 0.0

        def pushed(X: np.ndarray) -> np.ndarray:                                          # −∂/∂ψ of vᵀ(internal force)
            T = solid._stress(solid._voigt(np.einsum("eqki,eqkj->eqij", H + np.eye(solid.dim), X)))
            return -solid._nodal(X @ S + H @ T)
        self.P = np.stack([pushed(G[i]) for i in range(m)], -1)
        self.pairs = self.pairs[:-1]
        self.Q = np.stack([second_force(solid, H, G[i], G[j], 0.0) - pushed(solid._gradient(self.W2[:, i, j]))
                           for i, j in self.pairs], -1)
        self.mu, self.load, self.m = np.asarray(state.values, float), state.load, m

    # ------------------------------------------------------------------------------------------------ one mode
    def _one(self) -> None:
        if self.m != 1:
            raise ValueError(f"defined for one mode, not for {self.m} together")

    @property
    def a(self) -> float:
        """λ/λ_c = 1 + aξ + bξ² for one mode, ξ its largest displacement."""
        self._one()
        return float(-self.A[0, 0, 0] / (2.0 * self.A[0, 0, 1] * self.load))

    @property
    def b(self) -> float:
        self._one()
        d = self.a * self.load
        c4 = self.B[0, 0, 0, 0] / 6.0 + 0.5 * self.B[0, 0, 0, 1] * d + 0.5 * self.B[0, 0, 1, 1] * d * d
        return float(-c4 / (self.A[0, 0, 1] * self.load))

    def numbers(self, psi: np.ndarray) -> np.ndarray:
        """(m + r,) or (N, m + r): γ_i, then κ for each of the ``pairs``, of the stress-free deviations ``psi`` (ndof,)
        or (ndof, N) of the shape."""
        return np.asarray(np.asarray(psi, float).T @ np.hstack([self.P, self.Q]))

    def needed(self, share: float) -> tuple[float, float]:
        """(γ₋ < 0, γ₊ > 0) with the largest load ``share`` · λ_c, for one mode and γ alone, growing with the load;
        infinite where no imperfection of that sign brings the load so low."""
        self._one()
        if not 0.0 < share < 1.0:
            raise ValueError("a share between 0 and 1 is required")
        d = (share - 1.0) * self.load
        k = float(self.mu[0] + d * self.A[0, 0, 1] + 0.5 * d * d * self.B[0, 0, 1, 1])
        a3, b4 = float(self.A[0, 0, 0] + d * self.B[0, 0, 0, 1]), float(self.B[0, 0, 0, 0])
        roots = np.roots([0.5 * b4, a3, k]) if b4 != 0.0 else np.array([-k / a3]) if a3 != 0.0 else np.zeros(0)
        x = roots.real[np.abs(roots.imag) <= 1e-9 * np.abs(roots)]

        def load(v: Any) -> float:
            return float(k * v + 0.5 * a3 * v * v + b4 * v ** 3 / 6.0) / share
        down, up = x[x < 0.0], x[x > 0.0]                                       # dγ/dξ = 0, the nearest on each side
        return load(down.max()) if down.size else -math.inf, load(up.min()) if up.size else math.inf

    def probability(self, share: float, deviation: float, mean: float = 0.0) -> float:
        """Probability that the largest load lies below ``share`` · λ_c when γ is Gaussian with this ``mean`` and
        standard ``deviation``, for one mode and γ alone."""
        lo, hi = self.needed(share)
        return float(ndtr((lo - mean) / deviation) + ndtr((mean - hi) / deviation))

    # ------------------------------------------------------------------------------------------------ paths
    def _terms(self, x: np.ndarray, d: np.ndarray, g: np.ndarray, k: np.ndarray
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(residual (N, m), its derivatives by ξ (N, m, m) and by Δλ (N, m)) for γ ``g`` (N, m) and κ ``k``
        (N, m + 1, m + 1)."""
        m = self.m
        e = np.concatenate([x, d[:, None]], axis=1)
        A = np.einsum("ijk,nk->nij", self.A[:m], e)
        B = np.einsum("nijk,nk->nij", np.einsum("ijkl,nl->nijk", self.B[:m], e), e)
        y = (1.0 + d / self.load)[:, None]
        kx = np.einsum("nij,nj->ni", k[:, :m, :m], x)
        push = k[:, :m, m] - self.h
        r = np.einsum("nij,nj->ni", 0.5 * A + B / 6.0, e) + self.mu * x + y * kx - g + d[:, None] * push
        J = A + 0.5 * B
        return (r, J[:, :, :m] + np.diag(self.mu) + y[:, :, None] * k[:, :m, :m],
                J[:, :, m] + kx / self.load + push)

    def _from(self) -> float:
        """Load over λ_c at which the paths begin: where the unbuckled structure of the small energy is stiffest. That
        is zero load, unless the structure deforms so much before it buckles that an expansion about λ_c does not
        reach there."""
        y = np.linspace(0.0, 0.98, 50)
        d = (y - 1.0) * self.load
        m = self.m
        K = np.diag(self.mu) + d[:, None, None] * self.A[:m, :m, m]
        K = K + 0.5 * (d * d)[:, None, None] * self.B[:m, :m, m, m]
        return float(y[int(np.argmax(np.linalg.eigvalsh(K)[:, 0]))])

    def follow(self, numbers: np.ndarray, ds: float = 0.02, top: float = 1.5, most: int = 20000
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Paths of the small energy from zero load for the ``numbers`` (N, m + r) of N imperfections, or (N, m) for γ
        alone: (largest load over λ_c (N,), infinite when the load reaches ``top`` without one; load over λ_c (steps,
        N); deflections (steps, N, m)), nan after the end of a path. The largest load is the first maximum, or the
        first point at which the path loses its stability sideways; −inf when that lies below the loads for which the
        small energy holds. ``ds``: arc length over the deflection at which the terms of higher order matter."""
        z = np.atleast_2d(np.asarray(numbers, float))
        N, m = len(z), self.m
        g, kap = z[:, :m], np.zeros((N, m + 1, m + 1))
        if z.shape[1] > m:
            for (a, b), v in zip(self.pairs, z[:, m:].T, strict=True):
                kap[:, a, b] = kap[:, b, a] = v
        else:
            kap[:, :m, m] = -g / self.load
        c = float(np.abs(np.diag(self.A[:m, :m, m])).max()) * self.load
        X = 1.0 / max(float(np.abs(self.A[:m, :m, :m]).max()) / (2.0 * c),
                      math.sqrt(float(np.abs(self.B[:m, :m, :m, :m]).max()) / (6.0 * c)), 1e-300)
        size = c * X
        e = np.clip(0.15 * np.sqrt(np.linalg.norm(g, axis=1) / size), 1e-2 * ds, ds)
        x, d = np.zeros((N, m)), np.full(N, (self._from() - 1.0) * self.load)
        for _ in range(30):                                                 # the start: modes that the load pushes
            r, J, _ = self._terms(x, d, g, kap)
            if np.abs(r).max() <= 1e-13 * size:
                break
            x = x - np.linalg.solve(J, r[:, :, None])[:, :, 0]

        def matrix(J: np.ndarray, gl: np.ndarray, t: np.ndarray) -> np.ndarray:
            return np.concatenate([np.concatenate([J * X, gl[:, :, None] * self.load], 2) / size, t[:, None, :]], 1)

        def tangent(i: np.ndarray, old: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            _, J, gl = self._terms(x[i], d[i], g[i], kap[i])
            t = np.linalg.solve(matrix(J, gl, old), np.eye(m + 1)[None, :, m:].repeat(len(i), 0))[:, :, 0]
            return t / np.linalg.norm(t, axis=1, keepdims=True), np.linalg.eigvalsh(J)[:, 0]
        t, low = tangent(np.arange(N), np.eye(m + 1)[m:].repeat(N, 0))
        out = np.full(N, -np.inf)
        live, again = np.flatnonzero((low > 0.0) & (np.abs(x).max(axis=1) < X)), np.zeros(N, int)
        loads, places = [1.0 + d / self.load], [x.copy()]
        for _ in range(most):
            if not live.size:
                return out, np.stack(loads), np.stack(places)
            i, old = live, np.concatenate([x[live] / X, (d[live] / self.load)[:, None]], 1)
            z = old + e[i, None] * t[i]
            for _ in range(4):
                r, J, gl = self._terms(z[:, :m] * X, z[:, m] * self.load, g[i], kap[i])
                q = np.concatenate([r / size, (np.einsum("ni,ni->n", t[i], z - old) - e[i])[:, None]], 1)
                z = z - np.linalg.solve(matrix(J, gl, t[i]), q[:, :, None])[:, :, 0]
            y0, s0, low0, was = 1.0 + d[i] / self.load, e[i] * t[i, m], low[i], (x[i], d[i], t[i], low[i])
            x[i], d[i] = z[:, :m] * X, z[:, m] * self.load
            t[i], low[i] = tangent(i, t[i])
            y1, s1, low1 = 1.0 + d[i] / self.load, e[i] * t[i, m], low[i]
            end = np.flatnonzero((s1 <= 0.0) | (low1 <= 0.0) | (y1 >= top))
            back = end[(again[i[end]] < 3) & (y1[end] < top)]                    # the last step again, in shorter ones
            for new, old in zip((x, d, t, low), was, strict=True):
                new[i[back]] = old[back]
            e[i[back]] *= 0.25
            again[i[back]] += 1
            end = np.setdiff1d(end, back)
            for j in end:
                rise = y1[j] - y0[j]
                q = np.array([s0[j] + s1[j] - 2.0 * rise, 3.0 * rise - 2.0 * s0[j] - s1[j], s0[j], y0[j]])
                if s1[j] <= 0.0:                                                          # maximum of the cubic
                    v = np.roots(np.polyder(q))
                    v = v.real[(np.abs(v.imag) < 1e-9) & (v.real >= 0.0) & (v.real <= 1.0)]
                    out[i[j]] = max([float(np.polyval(q, w)) for w in v] + [float(y0[j]), float(y1[j])])
                else:
                    out[i[j]] = float(np.polyval(q, low0[j] / (low0[j] - low1[j]))) if low1[j] <= 0.0 else np.inf
            row, spot = np.full(N, np.nan), np.full((N, m), np.nan)
            row[i], spot[i] = 1.0 + d[i] / self.load, x[i]
            loads.append(row)
            places.append(spot)
            live = np.delete(live, end)
        raise RuntimeError(f"{live.size} paths did not end within {most} steps")

    def limit_loads(self, numbers: np.ndarray, ds: float = 0.02, block: int = 2000) -> np.ndarray:
        """Largest load over λ_c (N,) for the ``numbers`` of N imperfections as in :meth:`follow`."""
        g = np.atleast_2d(np.asarray(numbers, float))
        return np.concatenate([self.follow(g[i:i + block], ds)[0] for i in range(0, len(g), block)])

    # ------------------------------------------------------------------------------------------------ shapes
    def norm(self, length: float = 0.0) -> sp.csr_matrix:
        """:func:`deviation_norm` of this solid."""
        return deviation_norm(self.solid, length)

    def worst(self, size: float, W: Any, tries: int = 720, rounds: int = 6) -> tuple[np.ndarray, float]:
        """(shape ψ (ndof,), largest load over λ_c) of the deviation that takes away most of all with ψᵀWψ ≤ ``size``²
        (module notes); ``W`` (ndof, ndof), positive definite, as from :meth:`norm`. The best of ``tries`` directions in
        the space of the numbers that count; with several modes it is improved in ``rounds``."""
        N = np.hstack([self.P, self.Q])
        d = np.maximum(np.linalg.norm(N, axis=0), 1e-300)
        Y = np.asarray(spla.splu(sp.csc_matrix(W)).solve(N / d))
        G = (N / d).T @ Y
        c = np.sqrt(np.maximum(np.diag(G), 0.0))
        c = np.where(c > 1e-12 * c.max(), c, np.inf)                                      # numbers that nothing moves
        e, V = np.linalg.eigh(0.5 * (G + G.T) / np.outer(c, c))
        good = e > 1e-12
        root = np.sqrt(np.where(good, e, 0.0))
        r = N.shape[1]
        rng = np.random.default_rng(0)
        if r == 2:
            a = 2.0 * np.pi * np.arange(tries) / tries
            n, rounds = np.stack([np.cos(a), np.sin(a)], 1), 0
        else:
            n = np.concatenate([rng.standard_normal((tries, r)), np.eye(r), -np.eye(r)])

        def loads(n: np.ndarray) -> np.ndarray:
            return self.limit_loads(size * (n @ (V * root @ V.T)) * np.where(np.isfinite(c), c, 0.0) * d)
        n = n / np.linalg.norm(n, axis=1, keepdims=True)
        load = loads(n)
        for k in range(rounds):
            best = n[np.argsort(load)[:10]]
            more = np.repeat(best, 20, axis=0) + 0.3 * 0.5 ** k * rng.standard_normal((20 * len(best), r))
            more = more / np.linalg.norm(more, axis=1, keepdims=True)
            n, load = np.concatenate([n, more]), np.concatenate([load, loads(more)])
        at = int(np.argmin(load))
        if not math.isfinite(load[at]):                                           # no answer: the shape for small sizes
            y = Y[:, 0] if self.m == 1 else Y[:, :self.m] @ np.ones(self.m)
            return size * y / math.sqrt(float(y @ (W @ y))), float(load[at])
        back =  V * np.where(good, 1.0 / np.where(good, root, 1.0), 0.0) @ V.T @ n[at]
        return size * Y @ (back / c), float(load[at])

    def sample(self, fields: np.ndarray, count: int = 10000, seed: int = 0, mean: np.ndarray | None = None
               ) -> np.ndarray:
        """Largest loads over λ_c (count,), ascending, for the random deviations ``mean`` + Σz_k ``fields``[:, k], z
        standard normal, as from :func:`shape_fields`."""
        G = self.numbers(fields)
        z = np.random.default_rng(seed).standard_normal((int(count), len(G)))
        return np.sort(self.limit_loads(z @ G + (0.0 if mean is None else self.numbers(mean))))


def shape_fields(points: np.ndarray, direction: np.ndarray, deviation: float, length: float,
                 measured: tuple[np.ndarray, np.ndarray, float] | None = None, keep: float = 0.9999
                 ) -> tuple[np.ndarray, np.ndarray]:
    """(mean (ndof,), fields (ndof, k)) of a random deviation of the shape: at each of the ``points`` (n, dim) the unit
    vector ``direction`` (n, dim) times a Gaussian field with this standard ``deviation`` and the correlation
    exp(−r²/2ℓ²), ℓ = ``length``. ``measured``: (points measured (m,), values (m,), standard deviation of their
    error): the field is conditioned on them, so that only what the measurement leaves open stays random. The k fields
    hold the share ``keep`` of the variance that is left. For a thin part give all nodes across the thickness the point
    of its middle surface, or the field changes the thickness too. Dense: for some thousand points."""
    X, D = np.asarray(points, float), np.asarray(direction, float)
    C = deviation ** 2 * np.exp(-((X[:, None] - X[None]) ** 2).sum(axis=2) / (2.0 * length ** 2))
    mean = np.zeros(len(X))
    if measured is not None:
        at, value, error = np.asarray(measured[0], np.int64), np.asarray(measured[1], float), float(measured[2])
        G = np.linalg.solve(C[np.ix_(at, at)] + error ** 2 * np.eye(at.size), C[at]).T
        mean, C = G @ value, C - G @ C[at]
    e, V = np.linalg.eigh(0.5 * (C + C.T))
    e, V = np.maximum(e[::-1], 0.0), V[:, ::-1]
    k = int(np.searchsorted(np.cumsum(e), keep * e.sum())) + 1
    F = V[:, :k] * np.sqrt(e[:k])
    return (mean[:, None] * D).ravel(), (F[:, None, :] * D[:, :, None]).reshape(D.size, -1)
