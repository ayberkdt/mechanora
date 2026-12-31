"""Vibrations of a solid that turns: whirl, critical speeds, blades that the spin stiffens, shafts that their own
losses make unstable, and bodies in space that turn about the wrong axis.

In the frame that turns with the constant rate Ω about the axis e, a point at X + u has the velocity u̇ + Ω e × (X + u).
With the shape functions this gives, exactly for the mesh, ::

    M ü + (C + 2ΩG) u̇ + (K + Ω²K_σ + Ω²S) u = Ω² f,        G = m ⊗ [e]×,  S = m ⊗ [e]×²,  f = −S X,

with M = m ⊗ 1: G is the Coriolis term, S ≼ 0 takes stiffness away from motions across the axis (the load Ω²f moves out
with them), and K_σ is the stress stiffness of the static answer K u₁ = f to the load of a unit rate: a stretched blade
is stiffer. The matrices are to first order in the strain that the spin causes. The rigid motions come out exactly:
turning the whole solution about the axis costs nothing, tilting it gives λ = ±iΩ.

**A body in space** has no supports. It can only turn steadily when the axis goes through the centre of mass and is a
principal axis; otherwise the load has a resultant that nothing takes, and the class says which. Its translation is
split off. What is left of the rigid motion is the nutation, λ = ±iΩ√((C − A)(C − B)/(AB)) for the moments A, B across
and C about the axis, with a correction for the flexibility, and its real part tells how fast losses inside the body
damp it (C largest) or make it grow (C smallest).

**A rotor on bearings.** What turns with the rotor (a clamped blade root) is a support of the model. A bearing stands
still (:class:`Bearing`). When its stiffness and damping are alike in all directions across the axis, cross-coupling
included, it is constant in the turning frame too, where its damping also pushes sideways. Otherwise its terms turn
with twice the speed, and the motion is e^{λt} times a function with the period π/Ω (:meth:`RotatingStructure.floquet`,
Hill's method on a few modes). That covers rotors and bearings that are both unround, for which no frame with constant
coefficients exists.

**Critical speeds.** The unbalance stands still in the turning frame. It is critical where the static stiffness
K + Ω²(K_σ + S) is singular: a linear eigenproblem for Ω², of the form of buckling, with no search along a diagram
(:meth:`RotatingStructure.critical_speeds`).

**Whirl.** 2 Im Σ m u_a ū_b/Σ m(|u_a|² + |u_b|²) over the nodes is +1 when all points run around in the sense of the
spin as seen in the turning frame, −1 against it, 0 along lines. A shaft that bends with the frequency ω and the whirl
±1 is seen from outside with Ω ± ω. For blades and discs with n waves around it is nΩ ± ω; a gauge on the rotor sees ω.

**Limits:** solids (3 displacements per node, or 2 in the plane across the axis), linear, constant rate, axis through a
fixed point; bearings act on the mean motion of their nodes across the axis. Losses inside the material are viscous
(C = βK) in the turning frame.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.body_motion import determinate_supports, rigid_motions
from toporlogy.fem.buckling import LinearBuckling, largest_inverse_factors
from toporlogy.references import cite
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness
from toporlogy.solvers.eigen import ShiftError
from toporlogy.solvers.eigen_count import ShiftedPencil, SpectrumCounter, certified_modes
from toporlogy.solvers.gyroscopic import mass_orthonormal, whirl_count, whirl_modes
from toporlogy.solvers.polynomial_eigen import quadratic_modes

__all__ = ["Bearing", "Campbell", "RotatingModes", "RotatingStructure"]

_J = np.array([[0.0, -1.0], [1.0, 0.0]])


@dataclass(frozen=True)
class Bearing:
    """A support that stands still while the structure turns. It feels the mean motion of ``nodes`` across the axis,
    with weights whose centre lies on the axis. ``at``: its place along the axis, counted from the ``point`` of the
    structure; None: where the mean of the nodes lies, which in an irregular mesh is not the middle of a journal.
    ``stiffness`` and ``damping``: a number, or (2, 2) along the fixed directions a and b of
    :attr:`RotatingStructure.frame`. Off-diagonal terms of opposite sign are the cross-coupling of a fluid film."""

    nodes: Any
    stiffness: Any = 0.0
    damping: Any = 0.0
    at: float | None = None

    @staticmethod
    def split(A: Any) -> tuple[np.ndarray, np.ndarray]:
        """(part that is the same in every direction, A₊): in the turning frame A is the first plus A₊e^{2iΩt} plus its
        conjugate."""
        a = np.asarray(A, float)
        a = float(a) * np.eye(2) if a.ndim == 0 else a
        if a.shape != (2, 2) or not np.isfinite(a).all():
            raise ValueError("a bearing has a number or a (2, 2) matrix for stiffness and damping")
        even = 0.5 * np.trace(a) * np.eye(2) + 0.5 * (a[1, 0] - a[0, 1]) * _J
        p, q = 0.5 * (a[0, 0] - a[1, 1]), 0.5 * (a[0, 1] + a[1, 0])
        return even, 0.5 * (p - 1j * q) * np.array([[1.0, 1j], [1j, -1.0]])


@dataclass(frozen=True)
class RotatingModes:
    """Motions x e^{λt} in the turning frame at the ``rate`` Ω: ``lam`` (k,) with Im λ ≥ 0, ``X`` (ndof, k) complex,
    ``whirl`` (module notes), ``backward`` errors; ``counted``: number of whirl frequencies below ``below``, found by
    counting, or None where no count exists."""

    rate: float
    lam: np.ndarray
    X: np.ndarray
    whirl: np.ndarray
    backward: np.ndarray
    counted: int | None = None
    below: float = math.nan

    @property
    def frequency(self) -> np.ndarray:
        """Hz, as a gauge on the rotor sees it."""
        return np.asarray(self.lam.imag / (2.0 * math.pi))

    @property
    def seen_from_outside(self) -> np.ndarray:
        """\\|Ω ± ω\\|/2π for motions of a shaft that run around (\\|whirl\\| near one)."""
        return np.asarray(np.abs(self.rate + np.sign(self.whirl) * self.lam.imag) / (2.0 * math.pi))

    @property
    def growth(self) -> np.ndarray:
        """Re λ: positive when the motion grows."""
        return np.asarray(self.lam.real)


@dataclass(frozen=True)
class Campbell:
    """Motions at several rates: ``rates`` (s,), and for each the ``k`` lowest: ``lam`` and ``whirl`` (s, k);
    ``critical``: speeds at which an unbalance is in resonance (undamped)."""

    rates: np.ndarray
    lam: np.ndarray
    whirl: np.ndarray
    critical: np.ndarray = field(default_factory=lambda: np.zeros(0))

    @property
    def stable(self) -> np.ndarray:
        """(s,): no motion grows faster than rounding makes it."""
        return np.asarray((self.lam.real <= 1e-9 * np.abs(self.lam).max(axis=1, keepdims=True)).all(axis=1))


class RotatingStructure:
    """See the module notes. ``model``: :class:`~toporlogy.fem.modal.Modal` or its mesh form; ``E``, ``rho``: moduli and
    densities of its elements; ``axis`` (3,) through ``point`` (None: the centre of mass); in the plane the axis is
    normal to it. ``bearings``; ``internal``: β of the material's losses C = βK; ``stress``: with K_σ."""

    def __init__(self, model: Any, E: Any = 1.0, rho: Any = 1.0, axis: Any = (0.0, 0.0, 1.0), point: Any = None,
                 bearings: Sequence[Bearing] = (), internal: float = 0.0, stress: bool = True) -> None:
        self.model, dim = model, int(model.domain.dim)
        e_, r_ = (np.broadcast_to(np.asarray(v, float), (model.n_elements,)).copy() for v in (E, rho))
        if not internal >= 0.0:
            raise ValueError("internal >= 0 is required")
        X = np.asarray(model.domain.node_coords() if hasattr(model.domain, "node_coords")
                       else model.elastic.problem.mesh.points, float)
        self.nodes, self.dim, self.internal = X, dim, float(internal)
        axis = np.asarray(axis, float).reshape(-1)
        e = np.array([0.0, 0.0, 1.0]) if dim == 2 else axis / max(float(np.linalg.norm(axis)), 1e-300)
        if e.size != 3 or not np.isfinite(e).all() or abs(np.linalg.norm(e) - 1.0) > 1e-12:
            raise ValueError("axis: three numbers that are not all zero")
        a = np.eye(3)[int(np.argmin(np.abs(e)))] if dim == 3 else np.array([1.0, 0.0, 0.0])
        a = a - e * float(a @ e)
        a /= np.linalg.norm(a)
        #: fixed directions a, b across the axis and the axis itself (rows); the turning ones agree with them at t = 0
        self.frame = np.stack([a, np.cross(e, a), e])
        cross = np.array([[0.0, -e[2], e[1]], [e[2], 0.0, -e[0]], [-e[1], e[0], 0.0]])[:dim, :dim]
        self.m = self._scalar_mass(r_)
        fr, nn = model.free, len(X)
        self.free, self.ndof = np.asarray(fr), nn * dim
        total = float(self.m.sum())
        c = np.asarray(self.m.sum(axis=0)).reshape(-1) @ X / total
        self.point = c if point is None else np.asarray(point, float).reshape(-1)[:dim]
        Y = X - self.point

        def on(A: np.ndarray) -> sp.csr_matrix:
            return sp.csr_matrix(sp.csr_matrix(sp.kron(self.m, sp.csr_matrix(A)))[fr][:, fr])
        self.M, self.G, self.S = on(np.eye(dim)), on(cross), on(cross @ cross)
        self.K = sp.csr_matrix(model.stiffness(e_))
        self.load = -np.asarray(self.m @ (Y @ (cross @ cross).T)).reshape(-1)                          # unit rate
        self.bearings = list(bearings)
        #: (2, free) for every bearing: from the unknowns to the mean motion along a and b that it feels
        self.feels = [self._mean(np.atleast_1d(np.asarray(b.nodes, np.int64)), b.at) for b in self.bearings]
        self._k = [Bearing.split(b.stiffness) for b in self.bearings]
        self._c = [Bearing.split(b.damping) for b in self.bearings]
        self.anisotropic = any(np.abs(p).max() > 0.0 for _, p in [*self._k, *self._c])
        # ---- what holds it, and the static answer to the spin
        hold = sp.csr_matrix(self.K.shape)
        for P, (k0, _) in zip(self.feels, self._k, strict=True):
            hold = hold + P.T @ sp.csr_matrix(0.5 * (k0 + k0.T)) @ P
        self.held = sp.csr_matrix(self.K + hold)
        R = rigid_motions(Y)
        fixed = np.setdiff1d(self._used_dofs(), fr)
        rows = [R[fixed]] + [P @ R[fr] for P, (k0, _) in zip(self.feels, self._k, strict=True) if k0[0, 0] > 0.0]
        self._loose = R[fr] @ _null(np.vstack(rows), np.abs(R).max(axis=0)) if rows[0].size or len(rows) > 1 else R[fr]
        f, L = self.load[fr], self._loose
        if L.shape[1]:
            unit = np.linalg.norm(np.abs(L), axis=0) * np.linalg.norm(f)
            left = L.T @ f / np.maximum(unit, 1e-300)
            if np.abs(left).max() > 1e-9:
                raise ValueError("no steady rotation about this axis: its load has a resultant that nothing takes "
                                 f"({np.abs(left).max():.1e} of the load). A free body turns steadily only about a "
                                 "principal axis through its centre of mass (core.mass_properties)")
        self._pins = determinate_supports(L) if L.shape[1] else np.zeros(0, np.int64)
        self.free_body = L.shape[1] == R.shape[1]
        self._rest = np.setdiff1d(np.arange(fr.size), self._pins)
        self._order: tuple[Any, Any] = (None, None)
        u = np.zeros(self.ndof)
        u[fr[self._rest]] = self._static().refined(f[self._rest])
        #: displacements of the steady rotation with the unit rate; times Ω² for another one
        self.steady = u
        self.KS = sp.csr_matrix(self.K.shape)
        if stress:
            make = getattr(model, "linear_buckling", None)
            self.KS = sp.csr_matrix((make() if callable(make) else LinearBuckling(model.elastic)).geometric_matrix(
                e_, u))
        self._start: np.ndarray | None = None

    # ------------------------------------------------------------------------------------------------- set-up
    def _scalar_mass(self, rho: np.ndarray) -> sp.csr_matrix:
        """m (nodes, nodes) with M = m ⊗ 1."""
        model, dim = self.model, self.dim
        ne, nl = model.edof.shape
        me = np.stack([model._mass_forces(rho, np.broadcast_to(np.eye(nl)[j], (ne, nl))) for j in range(nl)], axis=2)
        m = me[:, ::dim, ::dim]
        if np.abs(me - np.einsum("eab,ij->eaibj", m, np.eye(dim)).reshape(me.shape)).max() > 1e-12 * np.abs(me).max():
            raise ValueError("a mass that is not the same in all directions: solids only")
        nodes, nn = model.edof[:, ::dim] // dim, len(self.nodes)
        i, j = np.repeat(nodes, nl // dim, axis=1).ravel(), np.tile(nodes, (1, nl // dim)).ravel()
        A = sp.coo_matrix((m.ravel(), (i, j)), shape=(nn, nn)).tocsr()
        extra = np.zeros(nn * dim)
        extra[model.free] = model.point_mass
        if extra.any():
            each = extra.reshape(nn, dim)
            on = np.zeros(nn * dim, bool)
            on[model.free] = True
            top = each.max(axis=1)
            if (np.abs(each - top[:, None])[on.reshape(nn, dim)] > 1e-12 * top.max()).any():
                raise ValueError("carried masses must act in all directions alike")
            A = A + sp.diags(top)
        A = sp.csr_matrix(0.5 * (A + A.T))
        A.sort_indices()
        return A

    def _used_dofs(self) -> np.ndarray:
        return np.unique(self.model.edof)

    def _mean(self, nodes: np.ndarray, at: float | None) -> sp.csr_matrix:
        """(2, free): mean motion of the nodes along a and b. The weights are as even as they can be with their centre
        on the axis: in an irregular mesh the plain mean would feel the turning itself, which moves no bearing. Their
        centre along the axis is ``at``, when it is given."""
        if not nodes.size:
            raise ValueError("a bearing needs nodes")
        n, Y = nodes.size, (self.nodes[nodes] - self.point) @ self.frame[:2, :self.dim].T
        A = np.vstack([np.ones(n), Y.T / max(float(np.abs(Y).max()), 1e-300)])
        w, wanted = np.full(n, 1.0 / n), np.array([1.0, 0.0, 0.0])
        if at is not None:
            if self.dim == 2:
                raise ValueError("a bearing of a plane structure has no place along the axis")
            z = (self.nodes[nodes] - self.point) @ self.frame[2] - float(at)
            A, wanted = np.vstack([A, z / max(float(np.abs(z).max()), 1e-300)]), np.append(wanted, 0.0)
        even = w + np.linalg.lstsq(A, wanted - A @ w, rcond=None)[0]
        if np.abs(A @ even - wanted).max() < 1e-9:                          # else they lie on one side of the axis
            w = even
        elif at is not None:
            raise ValueError(f"the nodes of a bearing cannot have their centre at {at:g} along the axis")
        P = np.zeros((2, self.ndof))
        for c in range(self.dim):
            P[:, nodes * self.dim + c] = self.frame[:2, c][:, None] * w
        return sp.csr_matrix(P[:, self.free])

    def _static(self) -> ShiftedPencil:
        """The factor of the stiffness that holds the structure at rest, without its loose rigid motions."""
        r = self._rest
        s = SpectrumCounter(self.held[r][:, r], self.M[r][:, r], *self._order)
        self._order = s.order, s.blocks
        p = s.at(0.0)
        if p.negative:
            raise ValueError("the structure at rest is not stable")
        return p

    # ------------------------------------------------------------------------------------------------- matrices
    def matrices(self, rate: float) -> tuple[sp.csr_matrix, sp.csr_matrix, sp.csr_matrix]:
        """(M, C, K) of the motion about the steady rotation, in the turning frame, free degrees of freedom; of
        bearings only what is the same in all directions."""
        w = float(rate)
        C = 2.0 * w * self.G + self.internal * self.K
        K = self.K + w * w * (self.KS + self.S)
        for P, (k, _), (c, _) in zip(self.feels, self._k, self._c, strict=True):
            C = C + P.T @ sp.csr_matrix(c) @ P
            K = K + P.T @ sp.csr_matrix(k + w * c @ _J) @ P
        return self.M, sp.csr_matrix(C), sp.csr_matrix(K)

    def _round(self, what: str) -> None:
        if self.anisotropic:
            raise ValueError(f"{what}: a bearing that is not alike in all directions turns in this frame; use floquet")

    # ---------------------------------------------------------------------------------------------------- modes
    def _inverse(self, K: sp.csr_matrix, rate: float) -> tuple[ShiftedPencil, bool]:
        """(factor of the symmetric part of K plus μM, whether μ = 0 did)."""
        Ks = sp.csr_matrix(0.5 * (K + K.T))
        size = float(abs(self.K).sum(axis=0).max()) / float(abs(self.M).sum(axis=0).max())
        c = SpectrumCounter(Ks, self.M)
        mu = 0.0 if not self._loose.shape[1] else 1.5 * rate * rate + 1e-9 * size
        while True:
            try:
                p = c.at(-mu)
                if p.certain and not p.negative:
                    return p, mu == 0.0
            except ShiftError:
                pass
            mu = 2.0 * mu + 1.5 * rate * rate + 1e-9 * size

    def modes(self, rate: float, k: int = 6, count: bool = False, tol: float = 1e-13) -> RotatingModes:
        """The ``k`` motions with the smallest \\|λ\\| at the ``rate`` (rad per unit of time). ``count``: also count the
        whirl frequencies up to beyond the last one (no damping, stable stiffness), and compare."""
        self._round("modes")
        M, C, K = self.matrices(rate)
        n = M.shape[0]
        T = np.zeros((n, 0))
        if self.free_body:                                                          # the translation goes its own way
            T = np.linalg.qr(rigid_motions(self.nodes)[self.free][:, :self.dim])[0]
            MT = np.asarray(self.M @ T)
            T = T @ np.linalg.inv(np.linalg.cholesky(T.T @ MT)).T
        MT = np.asarray(self.M @ T)

        def without(x: np.ndarray) -> np.ndarray:
            return np.asarray(x - T @ (MT.T @ x))
        p, plain = self._inverse(K, rate)
        want = min(k + 6 + T.shape[1], n - 2)
        if self._start is None or self._start.shape[1] < want:
            self._start = certified_modes(self.held, self.M, want).Phi
        start = without(without(self._start))
        start = start[:, np.einsum("ni,ni->i", start, np.asarray(self.M @ start)) > 1e-12]
        found = whirl_modes(M, C, K, k, lambda r: without(np.asarray(p.solve(r))), start, tol)
        X = np.zeros((self.ndof, k), complex)
        X[self.free] = found.X
        counted, below = None, math.nan
        if count:
            if not plain or self.internal or any(np.abs(c).max() > 0.0 for c, _ in self._c):
                raise ValueError("a count needs a stable stiffness and no damping")
            w = np.sort(found.lam.imag)
            gap = np.flatnonzero(np.diff(w) > 1e-3 * w[1:])                    # between two groups that stand apart
            below = float(0.5 * (w[gap[-1]] + w[gap[-1] + 1])) if gap.size else float(w[-1]) * (1.0 + 1e-6)
            counted = whirl_count(M, C, K, below)
            if counted != int((w < below).sum()):
                raise RuntimeError(f"{counted} whirl frequencies lie below {below:.6g}, {int((w < below).sum())} were "
                                   "found: ask for more modes")
        return RotatingModes(float(rate), found.lam, X, self.whirl(X), found.backward, counted, below)

    def whirl(self, X: np.ndarray) -> np.ndarray:
        """(k,) sense of the motions ``X`` (ndof, k) (module notes)."""
        U = np.asarray(X).reshape(len(self.nodes), self.dim, -1)
        a, b = (np.einsum("c,nck->nk", self.frame[i][:self.dim], U) for i in range(2))
        turn = np.einsum("nk,nk->k", a, np.asarray(self.m @ b).conj()).imag
        size = sum(np.einsum("nk,nk->k", v, np.asarray(self.m @ v).conj()).real for v in (a, b))
        return np.asarray(2.0 * turn / np.maximum(size, 1e-300))

    @cite("southwell_gough_1921", note="ω² = ω₀² + BΩ² to first order in Ω²; from memory, follows from the matrices")
    def southwell(self, shape: np.ndarray) -> tuple[float, float]:
        """(B, D) with ω² ≈ ω₀² + (B − D)Ω² for a mode at rest ``shape`` (ndof,) without Coriolis coupling: stiffening
        by the stress, softening by the load that moves out with the mode."""
        v = np.asarray(shape, float)[self.free]
        m = float(v @ (self.M @ v))
        return float(v @ (self.KS @ v)) / m, -float(v @ (self.S @ v)) / m

    def campbell(self, rates: Any, k: int = 6, critical: int = 0) -> Campbell:
        """The ``k`` lowest motions at every one of the ``rates``, and the first ``critical`` critical speeds."""
        w = np.atleast_1d(np.asarray(rates, float))
        each = [self.modes(float(v), k) for v in w]
        return Campbell(w, np.stack([m.lam for m in each]), np.stack([m.whirl for m in each]),
                        self.critical_speeds(critical)[0] if critical else np.zeros(0))

    # ------------------------------------------------------------------------------------------------- unbalance
    def critical_speeds(self, k: int = 3) -> tuple[np.ndarray, np.ndarray]:
        """(speeds (≤ k,), shapes (ndof, ≤ k)) at which the undamped structure has no stiffness against a load that
        turns with it (module notes). Fewer than ``k`` when the stress stiffness holds against the others."""
        self._round("critical_speeds")
        r, n = self._rest, self.free.size
        T = sp.csr_matrix(self.KS + self.S)
        if self._loose.shape[1] and np.abs(T @ self._loose).max() > 1e-9 * float(abs(T).max()) * np.abs(
                self._loose).max() * n ** 0.5:
            raise ValueError("the structure can leave its axis: hold it across the axis, or give it bearings")
        p = self._static()
        K, B = self.held[r][:, r], T[r][:, r]
        mu, Phi = largest_inverse_factors(K, B, lambda b: np.asarray(p.solve(b)), min(int(k), r.size - 2), 0.0)
        on = mu > 1e-14 * max(float(np.abs(mu).max()), 1e-300)
        X = np.zeros((self.ndof, int(on.sum())))
        full = np.zeros((n, X.shape[1]))
        full[r] = Phi[:, on]
        X[self.free] = full
        return 1.0 / np.sqrt(mu[on]), X

    def response(self, rate: float, load: np.ndarray | None = None) -> np.ndarray:
        """(ndof,) displacements in the turning frame under the load of the spin, second order effects and damping of
        the bearings included, plus ``load`` (ndof,) that turns with the structure."""
        self._round("response")
        _, _, K = self.matrices(rate)
        r = self._rest
        b = rate * rate * self.load
        b = b if load is None else b + np.asarray(load, float)
        x = DynamicStiffness(self.M[r][:, r], [(K[r][:, r], None)]).solve(0.0, b[self.free][r]).real
        out = np.zeros(self.ndof)
        out[self.free[r]] = x
        return out

    # ------------------------------------------------------------------------------ bearings that differ by direction
    def reduced(self, m: int = 20) -> np.ndarray:
        """(free, r) basis for :meth:`floquet`: ``m`` modes at rest and the shapes that the bearings push."""
        V = certified_modes(self.held, self.M, min(m, self.free.size - 2)).Phi
        if self.feels:
            r = self._rest
            B = np.asarray(sp.vstack(self.feels).T.toarray())
            W = np.zeros_like(B)
            W[r] = np.asarray(self._static().refined(B[r]))
            V = np.hstack([V, W])
        return mass_orthonormal(np.zeros((V.shape[0], 0)), V, self.M)

    def small(self, rate: float, V: np.ndarray) -> tuple[np.ndarray, ...]:
        """(M, C₀, K₀, C₊, K₊) on the basis ``V``: C(t) = C₀ + C₊e^{2iΩt} + conjugate, K(t) alike."""
        M, C, K = (V.T @ (A @ V) for A in self.matrices(rate))
        n = V.shape[1]
        Cp, Kp = np.zeros((n, n), complex), np.zeros((n, n), complex)
        for P, (_, k), (_, c) in zip(self.feels, self._k, self._c, strict=True):
            Q = np.asarray(P @ V)
            Cp += Q.T @ c @ Q
            Kp += Q.T @ (k + rate * c @ _J) @ Q
        return np.asarray(M), np.asarray(C), np.asarray(K), Cp, Kp

    def floquet(self, rate: float, k: int = 6, modes: int = 20, harmonics: int = 3) -> tuple[np.ndarray, np.ndarray]:
        """(exponents λ (≤ k,), share of the mean motion (≤ k,)) for bearings of any kind: motions e^{λt}Σ_j u_j
        e^{2ijΩt}, \\|j\\| ≤ ``harmonics``, on :meth:`reduced`. An exponent is known up to multiples of 2iΩ; of its
        copies the one with the largest u₀ is given. Growth of any motion: Re λ > 0."""
        if not rate > 0.0 or harmonics < 1:
            raise ValueError("rate > 0 and harmonics >= 1 are required")
        M, C0, K0, Cp, Kp = self.small(rate, self.reduced(modes))
        n, h = M.shape[0], int(harmonics)
        N = 2 * h + 1
        A2, A1, A0 = (np.zeros((n * N, n * N), complex) for _ in range(3))
        for j in range(-h, h + 1):
            s, q = 2j * j * rate, slice((j + h) * n, (j + h + 1) * n)
            A2[q, q], A1[q, q], A0[q, q] = M, 2.0 * s * M + C0, s * s * M + s * C0 + K0
            for step, C, K in ((-1, Cp, Kp), (1, Cp.conj(), Kp.conj())):                       # from u_{j∓1}
                o = j + step
                if -h <= o <= h:
                    p = slice((o + h) * n, (o + h + 1) * n)
                    A1[q, p], A0[q, p] = C, 2j * o * rate * C + K
        z = quadratic_modes(A2, A1, A0, left=False)
        U = np.linalg.norm(z.X.reshape(N, n, -1), axis=1)
        share = U[h] / np.linalg.norm(U, axis=0)
        ok = np.isfinite(z.lam) & (U.argmax(axis=0) == h)
        lam, share = z.lam[ok], share[ok]
        order = np.lexsort((-lam.imag, np.round(np.abs(lam), 9)))[:k]
        return lam[order], share[order]


def _null(A: np.ndarray, size: np.ndarray) -> np.ndarray:
    """Basis of the null space, the largest entry of each column one. ``size`` (k,): what is large in a column of A."""
    size = np.maximum(size, 1e-300)
    _, s, Vt = np.linalg.svd(A / size)
    rank = int((s > 1e-10 * max(float(s[0]) if s.size else 0.0, 1e-300)).sum())
    N = Vt[rank:].T / size[:, None]
    return np.asarray(N / np.maximum(np.abs(N).max(axis=0), 1e-300)) if N.size else np.zeros((A.shape[1], 0))
