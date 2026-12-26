"""Waves in periodic structures: bands, group velocity, gaps proven over the whole zone, decay, effective mass.

One cell of a periodic structure with the lattice vectors L_j carries every wave of the infinite structure: a wave is a
motion u with u(x + L_j) = e^{iφ_j} u(x), φ_j = k·L_j. The nodes of a face repeat those of the opposite one with that
phase, u = T(φ) p, and the cell has the Hermitian problem ::

    Tᴴ K T p = ω² Tᴴ M T p,        ω₁(φ) ≤ ω₂(φ) ≤ …        (2π-periodic in every φ_j, and ω(−φ) = ω(φ)).

**Bands** (:meth:`PeriodicCell.bands`) are counted (:mod:`toporlogy.solvers.hermitian_modes`), so that none is missed
where several meet. The **group velocity** is the derivative of ω at the wave vector, exact for the discrete cell; where
bands meet it belongs to a direction.

**No band faster than** (:meth:`PeriodicCell.speed_limit`). Let X be any number at every node that grows by one over the
lattice vector L_j. The phase can be put into all nodes, u = e^{iφ_jX} p with p periodic, without a change of the bands,
and then ∂λ/∂φ_j = Σ_e u_eᴴ i[K_e − ω²M_e, X_e] u_e for uᴴMu = 1, a sum over the elements. Each term is at most ::

    V_e (u_eᴴK_eu_e/ω + ω u_eᴴM_eu_e),     V_e = ρ(i[K_e − ω²M_e, X_e]; K_e/ω + ωM_e),

the largest eigenvalue of one small Hermitian matrix against another, and the brackets add up to 2ω. With λ = ω² this is
|∂ω/∂φ_j| ≤ max_e V_e(ω): no wave of this frequency is faster, whatever its phases. For waves much longer than an
element V_e tends to the largest wave speed of the material times |∇X|. X = x is a choice, and not the best: the phase
does better to change where waves are slow, and a few weighted Laplace solutions put it there. A light void counts as
well: the faster its waves, the more of the phase has to change in the walls and ligaments beside it, and the longer
the proof below. A cell of blocks and ligaments needed 92, 344, 1220 and 1368 solutions with a void 1, 2, 5 and 32
times as fast as the solid, for the same answer.

**A gap for all waves** (:meth:`PeriodicCell.gap`): the largest ω_n and the smallest ω_{n+1} over all φ, enclosed.
Around a phase φ₀ at which the q lowest waves are known, N(δ) = K(φ₀ + δ) − sM(φ₀ + δ) is looked at with the phase in
all nodes, Δ = Σδ_jX_j, for a box of δ at once:

* ω_n² < s in the whole box if N(δ) is negative on the n lowest waves x of φ₀. Its part of first order there is a small
  matrix linear in δ, whose largest eigenvalue is convex and so largest at a corner of the box.
* ω_{n+1}² > s in the whole box if N(δ) is positive on everything M-orthogonal to these n waves (max-min principle). On
  the known waves n + 1 … q the part of first order is again exact, its smallest eigenvalue smallest at a corner. The
  unknown waves lie above λ_{q+1}, whose lower bound is a count, and what couples them to the known ones, N′x without
  its known components, is computed.
* The rest is of second order: ½ [Δ, [Δ, N_e]] element by element, against E = K_e/w + wM_e as above.

A box that passes neither test is cut. The bounds are sharp to second order in its size, so that a maximum is enclosed
to one per cent with some hundred solutions. The usual walk along the edges of the irreducible zone proves nothing:
the extrema may lie inside, and for a cell without symmetry they do.

**Waves that decay** (:meth:`PeriodicCell.decay`). At a given real ω the factor μ_j = e^{iφ_j} is the unknown: a
quadratic eigenproblem of the size of one face, after the nodes inside the cell are eliminated. |μ| = 1 are the waves
of the bands, the others live near an end or a disturbance; ln|μ| of the slowest is what one more cell adds to a
finite structure.

**Effective mass** (:meth:`PeriodicCell.dynamic_mass`): the force over the acceleration of a cell whose boundary moves
as one rigid piece. Next to the frequency of an inner resonator it is negative, and a wave longer than the cell cannot
pass.

**Limits.** Linear, no damping in the bands (``decay`` takes a loss factor); the proof is one of the discrete cell,
whose frequencies are above those of the continuum by the discretisation error of the mesh.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as csg
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from toporlogy.core.domain import Domain, require_grid
from toporlogy.fem.elements import D_iso, D_plane_stress, element_matrix_from_D
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.modal import element_mass
from toporlogy.references import cite
from toporlogy.solvers.hermitian_modes import hermitian_negative, lowest_hermitian
from toporlogy.solvers.polynomial_eigen import quadratic_modes

__all__ = ["BandGap", "Bands", "PeriodicCell", "WaveNumbers"]


@dataclass(frozen=True)
class Bands:
    """The lowest waves at one ``phase`` (m,): ``omega`` (n,) ascending with the bounds ``lower`` and ``upper``, ``X``
    (independent dofs, n) complex and M-orthonormal, ``groups`` of values that are not told apart; no other wave lies
    below ``below``; ``residual`` as in :class:`~toporlogy.solvers.hermitian_modes.HermitianModes`."""

    phase: np.ndarray
    omega: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    X: np.ndarray
    groups: tuple[tuple[int, ...], ...]
    below: float
    residual: float


@dataclass(frozen=True)
class BandGap:
    """Between band ``n`` and the next: ``bottom`` (lo, hi) encloses the largest ω_n over all phases, ``top`` (lo, hi)
    the smallest ω_{n+1}; ``at_bottom``, ``at_top``: phases of the best samples; ``solves``: eigenvalue solutions
    used."""

    n: int
    bottom: tuple[float, float]
    top: tuple[float, float]
    at_bottom: np.ndarray
    at_top: np.ndarray
    solves: int

    @property
    def open(self) -> bool:
        """No wave of any direction between the two bands, proven."""
        return self.top[0] > self.bottom[1]

    @property
    def closed(self) -> bool:
        """The bands overlap, shown by two waves."""
        return self.top[1] <= self.bottom[0]

    @property
    def width(self) -> tuple[float, float]:
        """Bounds of the width over the frequency in the middle, 2(top − bottom)/(top + bottom)."""
        def w(t: float, b: float) -> float:
            return -2.0 if math.isinf(b) else 2.0 * (t - b) / (t + b) if t + b > 0.0 else 0.0
        return w(self.top[0], self.bottom[1]), w(self.top[1], self.bottom[0])


@dataclass(frozen=True)
class WaveNumbers:
    """Waves of one frequency along a lattice vector: ``mu`` (q,) factor over one cell, by growing |ln|μ||; ``X``
    (dofs of the face, q); ``backward`` error."""

    omega: float
    mu: np.ndarray
    X: np.ndarray
    backward: np.ndarray

    @property
    def decay(self) -> np.ndarray:
        """|ln|μ|| of every wave: amplitude lost over one cell, in nepers."""
        with np.errstate(divide="ignore"):
            return np.asarray(np.abs(np.log(np.abs(self.mu))))

    def travelling(self, tol: float = 1e-8) -> np.ndarray:
        """Phases of the waves that do not decay."""
        return np.sort(np.angle(self.mu[self.decay <= tol]))


class PeriodicCell:
    """The cell of a structure that repeats along ``lattice`` (m, dim), m ≤ dim: with fewer vectors than dimensions it
    is a strip or a beam with free surfaces.

    ``points`` (nn, dim); ``cells`` (ne, nodes) node numbers; ``Ke``, ``Me`` (types, nl, nl) element matrices,
    node-major with ``ncomp`` unknowns; ``kind`` (ne,) type of each element (None: one type each); ``E``, ``rho``
    (ne,) factors. Nodes of a face without a partner on the other side are free: a hole may cut the boundary of the
    cell."""

    def __init__(self, points: np.ndarray, lattice: Any, cells: np.ndarray, Ke: np.ndarray, Me: np.ndarray, ncomp: int,
                 kind: np.ndarray | None = None, E: Any = 1.0, rho: Any = 1.0, tol: float = 1e-8) -> None:
        P, L = np.asarray(points, float), np.atleast_2d(np.asarray(lattice, float))
        cells = np.asarray(cells, np.int64)
        if L.shape[1] != P.shape[1] or not 1 <= len(L) <= P.shape[1] or np.linalg.matrix_rank(L) < len(L):
            raise ValueError(f"lattice: 1 to {P.shape[1]} independent vectors of {P.shape[1]} components")
        self.points, self.lattice, self.cells, self.ncomp = P, L, cells, int(ncomp)
        self.Ke, self.Me = np.asarray(Ke, float), np.asarray(Me, float)
        self.kind = np.arange(len(cells)) if kind is None else np.asarray(kind, np.int64)
        used = np.unique(cells)
        size = float(np.linalg.norm(L, axis=1).min())

        def home(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            """(first of the points that are the same one modulo the lattice, lattice steps n of each point)."""
            n = np.floor(x @ np.linalg.pinv(L) + 1e-6)
            near = cKDTree(x - n @ L).query_pairs(tol * size, output_type="ndarray")
            g = sp.coo_matrix((np.ones(len(near)), (near[:, 0], near[:, 1])), shape=(len(x),) * 2)
            label = csg.connected_components(g, directed=False)[1]
            order = np.lexsort((np.arange(len(x)), np.abs(n).sum(axis=1), label))                    # n = 0 comes first
            lead = order[np.unique(label[order], return_index=True)[1]]
            return lead[label], n
        first, n = home(P[used])
        if len(np.unique(home(P[cells].mean(axis=1))[0])) < len(cells):
            raise ValueError("elements lie on each other modulo the lattice: this is not the period of the cell")
        master, shift = np.arange(len(P)), np.zeros((len(P), len(L)))
        master[used], shift[used] = used[first], n - n[first]
        for j, a in enumerate(L):
            if not shift[:, j].any():
                raise ValueError(f"no two nodes are the lattice vector {a.tolist()} apart")
        self.master, self.shift = master, shift
        self.independent, own = np.unique(master[used], return_inverse=True)
        self._own = np.full(len(P), -1, np.int64)
        self._own[used] = own
        c = np.arange(self.ncomp)
        self.dofs = (self._own[cells][:, :, None] * self.ncomp + c).reshape(len(cells), -1)
        self.n = len(self.independent) * self.ncomp
        self._pattern = Pattern(self.dofs, (self.n, self.n))
        self._shift = np.repeat(shift[cells], self.ncomp, axis=1)                                       # (ne, nl, m)
        self._place = np.repeat(P[self.independent] @ np.linalg.pinv(L), self.ncomp, axis=0)        # in lattice vectors
        self._fields: np.ndarray | None = None
        self._grid: tuple[tuple[int, ...], tuple[int, ...]] | None = None     # isotropic full box: shape, axes repeated
        self.E, self.rho = (self._factor(v, n) for v, n in ((E, "E"), (rho, "rho")))

    def _factor(self, v: Any, name: str) -> np.ndarray:
        x = np.broadcast_to(np.asarray(v, float), (len(self.cells),)).copy()
        if not (np.isfinite(x).all() and (x > 0.0).all()):
            raise ValueError(f"{name} must be finite and > 0 in every element")
        return x

    # ------------------------------------------------------------------------------------------------ construction
    @classmethod
    def from_grid(cls, domain: Domain, E: Any, rho: Any, nu: float = 0.3, D: np.ndarray | None = None,
                  along: Sequence[int] | None = None) -> PeriodicCell:
        """The box of a grid as the cell, with the moduli and densities of its active elements. ``along``: axes on which
        it repeats (default all). ``D``: other elasticity of modulus one (default plane stress, or 3-D isotropic)."""
        require_grid(domain, "PeriodicCell.from_grid", "PeriodicCell.from_mesh")
        d, el = domain, domain.active_elements
        if np.any(np.asarray(domain.frac).ravel()[el] != 1.0):
            raise ValueError("partly filled elements have no element matrix here")
        C = (D_iso(nu) if d.dim == 3 else D_plane_stress(nu)) if D is None else np.asarray(D, float)
        K = element_matrix_from_D(d.dim, "H8" if d.dim == 3 else "Q4", C)
        size = (d.h, d.h ** 3) if d.dim == 3 else (d.thickness, d.thickness * d.h ** 2)
        cells = np.asarray(d.edof)[el][:, ::d.dim] // d.dim
        axes = range(d.dim) if along is None else [int(a) for a in along]
        lat = np.stack([np.eye(d.dim)[a] * d.shape[a] * d.h for a in axes])
        pts = np.asarray(d.node_coords(), float)
        out = cls(pts, lat, cells, size[0] * K[None], size[1] * element_mass(d.dim)[None], d.dim,
                  np.zeros(len(el), np.int64), E, rho)
        if D is None and len(el) == int(np.prod(d.shape)):
            out._grid = tuple(d.shape), tuple(axes)
        return out

    @classmethod
    def from_mesh(cls, mesh: Any, D: Any, rho: Any, lattice: Any, thickness: float = 1.0, E: Any = 1.0) -> PeriodicCell:
        """A meshed cell (:class:`~toporlogy.fem.mesh.mesh.Mesh`): curved holes, skew lattices, higher elements.
        ``D``: physical elasticity, one or one per cell; ``rho``: density likewise; ``E``: further factors."""
        from toporlogy.fem.mesh import kernels as kn
        from toporlogy.fem.mesh.problem import ElasticProblem
        from toporlogy.fem.mesh.quadrature import rule
        p = ElasticProblem(mesh, D, thickness)
        g = kn.geometry(p.ref, mesh.cell_points(), rule(p.ref.cell, 2 * p.ref.degree))
        return cls(mesh.points, lattice, mesh.cells, p.element_stiffness(), kn.mass(g, 1.0, p.ncomp, thickness),
                   p.ncomp, None, E, rho)

    def with_fields(self, E: Any = None, rho: Any = None) -> PeriodicCell:
        """The same cell with other moduli or densities of its elements."""
        out = object.__new__(PeriodicCell)
        out.__dict__.update(self.__dict__)
        out.E = self.E if E is None else out._factor(E, "E")
        out.rho = self.rho if rho is None else out._factor(rho, "rho")
        out._fields = None
        return out

    def volumes(self) -> np.ndarray:
        """(ne,): mass of every element for density one."""
        return np.asarray(np.einsum("eaibi->e", self.Me.reshape(
            len(self.Me), self.cells.shape[1], self.ncomp, self.cells.shape[1], self.ncomp))[self.kind] / self.ncomp)

    def mirrored(self, tol: float = 1e-12) -> list[bool]:
        """For each lattice vector: is the cell its own mirror image along it, so that ω does not change with the sign
        of that phase? Known for isotropic boxes of a grid only (False otherwise)."""
        if self._grid is None:
            return [False] * len(self.lattice)
        shape, axes = self._grid
        fields = [v.reshape(shape) for v in (self.E, self.rho)]
        return [all(np.abs(v - np.flip(v, a)).max() <= tol * v.max() for v in fields) for a in axes]

    # ------------------------------------------------------------------------------------------------ matrices
    def phase(self, k: Any) -> np.ndarray:
        """φ_j = k·L_j of the wave vector ``k`` (rad per length)."""
        return np.asarray(self.lattice @ np.asarray(k, float))

    def wave_vector(self, phase: Any) -> np.ndarray:
        """The wave vector (in the span of the lattice) with these phases."""
        return np.asarray(np.linalg.pinv(self.lattice) @ self._phase(phase))

    def _phase(self, phase: Any) -> np.ndarray:
        p = np.atleast_1d(np.asarray(phase, float))
        if p.shape != (len(self.lattice),) or not np.isfinite(p).all():
            raise ValueError(f"a phase has {len(self.lattice)} finite components, one per lattice vector")
        return p

    def _blocks(self, stiff: bool) -> np.ndarray:
        return (self.Ke if stiff else self.Me)[self.kind] * (self.E if stiff else self.rho)[:, None, None]

    def _assembled(self, Z: np.ndarray) -> tuple[sp.csr_matrix, sp.csr_matrix]:
        return self._pattern.assemble(Z.real), self._pattern.assemble(Z.imag)

    def _turn(self, phase: np.ndarray) -> np.ndarray:
        """(ne, nl, nl): factor of every entry of the element matrices."""
        t = np.exp(1j * (self._shift @ phase))
        return np.asarray(t.conj()[:, :, None] * t[:, None, :])

    def matrices(self, phase: Any) -> tuple[sp.csr_matrix, sp.csr_matrix]:
        """Hermitian K(φ) and M(φ) on the independent degrees of freedom."""
        t = self._turn(self._phase(phase))
        out = []
        for stiff in (True, False):
            A, B = self._assembled(self._blocks(stiff) * t)
            out.append(sp.csr_matrix(A + 1j * B))
        return out[0], out[1]

    # ------------------------------------------------------------------------------------------------ bands
    @cite("bloch_1929", note="waves in a periodic structure; the finite element form is standard")
    def bands(self, phase: Any, n: int = 6, start: Bands | None = None) -> Bands:
        """The ``n`` lowest waves with these phases and those that belong to the group of the last one. ``start``: waves
        with phases near by."""
        p = self._phase(phase)
        if not 1 <= n <= self.n:
            raise ValueError(f"1 <= n <= {self.n} is required")
        K, M = self.matrices(p)
        V = None if start is None else start.X * np.exp(1j * (self._place @ (p - start.phase)))[:, None]
        r = lowest_hermitian(K, M, n, self._mass_below(), V)
        w, lo, hi = (np.sqrt(np.maximum(v, 0.0)) for v in (r.lam, r.lower, r.upper))
        cut = np.flatnonzero(np.r_[True, np.diff(w) > 1e-7 * w[1:]])
        groups = tuple(tuple(range(s, e)) for s, e in zip(cut, [*cut[1:], w.size], strict=True))
        return Bands(p, w, lo, hi, r.X, groups, math.sqrt(r.below), r.residual)

    def _mass_below(self) -> np.ndarray:
        """Diagonal d with M(φ) ⪰ diag(d) for every φ: element by element, M_e ⪰ c diag(M_e)."""
        diag = np.einsum("eaa->ea", self.Me)
        if not (diag > 0.0).all():
            raise ValueError("every unknown needs a mass")
        s = 1.0 / np.sqrt(diag)
        c = np.linalg.eigvalsh(self.Me * s[:, :, None] * s[:, None, :])[:, 0]
        if not (c > 1e-12).all():
            raise ValueError("an element has a motion without mass")
        w = (diag * c[:, None])[self.kind] * self.rho[:, None]
        return np.bincount(self.dofs.ravel(), weights=w.ravel(), minlength=self.n)

    def energies(self, b: Bands, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(ne,), (ne,): Σ_i w_i u_iᴴ K_e u_i for elements of modulus one and Σ_i w_i ω_i² u_iᴴ M_e u_i for density
        one, the derivatives of Σ_i w_i ω_i² with respect to E and, with the other sign, ρ of the elements; for a
        group of equal frequencies the weights have to be equal."""
        n = len(weights)
        u = b.X[:, :n][self.dofs] * np.exp(1j * (self._shift @ b.phase))[:, :, None]
        w = np.asarray(weights, float)
        k = np.einsum("eag,eag,g->e", u.conj(), self.Ke[self.kind] @ u, w).real
        m = np.einsum("eag,eag,g->e", u.conj(), self.Me[self.kind] @ u, w * b.omega[:n] ** 2).real
        return np.asarray(k), np.asarray(m)

    def count(self, phase: Any, omega: float) -> int:
        """Number of waves with these phases below ``omega``."""
        K, M = self.matrices(phase)
        return hermitian_negative(K - float(omega) ** 2 * M)[0]

    def phase_slopes(self, b: Bands, group: Sequence[int], j: int) -> np.ndarray:
        """Projection of ∂(K − λM)/∂φ_j on the waves of one group: its eigenvalues are the slopes ∂λ/∂φ_j."""
        X = b.X[:, list(group)]
        lam = float(np.mean(b.omega[list(group)] ** 2))
        on = np.flatnonzero(np.ptp(self._shift[:, :, j], axis=1) > 0.0)
        t = np.exp(1j * (self._shift[on] @ b.phase))
        x = X[self.dofs[on]] * t[:, :, None]                                                               # (e, nl, g)
        A = (self.Ke[self.kind[on]] * self.E[on, None, None] - lam * self.Me[self.kind[on]] * self.rho[on, None, None])
        y = np.einsum("eab,ebg->eag", A, x)
        s = self._shift[on, :, j][:, :, None]
        G = 1j * (np.einsum("eag,eah->gh", y.conj(), s * x) - np.einsum("eag,eah->gh", (s * x).conj(), y))
        return np.asarray(0.5 * (G + G.conj().T))

    def group_velocity(self, b: Bands, direction: Any = None) -> np.ndarray:
        """∂ω/∂k. Without a ``direction``: (n, dim), nan for bands that meet there. With one: the slopes (n,) along it,
        where bands meet those of the branches that leave the point. nan where ω = 0."""
        n, m, dim = len(b.omega), len(self.lattice), self.lattice.shape[1]
        out = np.full((n, dim) if direction is None else n, np.nan)
        rate = None if direction is None else self._rate(direction)
        for g in b.groups:
            i = list(g)
            if max(i) >= n or not b.omega[i[0]] > 0.0:
                continue
            G = [self.phase_slopes(b, i, j) for j in range(m)]
            if rate is None:
                if len(i) == 1:
                    out[i[0]] = self.lattice.T @ np.array([float(x[0, 0].real) for x in G]) / (2.0 * b.omega[i[0]])
            else:
                S = sum(r * x for r, x in zip(rate, G, strict=True))
                out[i] = np.linalg.eigvalsh(S) / (2.0 * b.omega[i])
        return out

    def _rate(self, direction: Any) -> np.ndarray:
        """∂φ/∂k along a direction: φ = Lk."""
        d = np.asarray(direction, float).reshape(-1)
        if d.shape != (self.lattice.shape[1],) or not np.linalg.norm(d) > 0.0:
            raise ValueError(f"a direction has {self.lattice.shape[1]} components")
        d = d / np.linalg.norm(d)
        rate = np.asarray(self.lattice @ d)
        if np.linalg.norm(np.linalg.pinv(self.lattice) @ rate - d) > 1e-9:
            raise ValueError("the direction does not lie in the span of the lattice")
        return rate

    def path(self, corners: Any, n: int = 6, per: int = 12) -> tuple[np.ndarray, np.ndarray]:
        """(phases (q, m), ω (q, n)) along straight lines between the ``corners`` (c, m), ``per`` steps each."""
        c = np.asarray(corners, float)
        steps = [a + (b - a) * t for a, b in zip(c[:-1], c[1:], strict=True) for t in np.arange(per) / per] + [c[-1]]
        at = np.stack(steps)
        return at, np.stack([self.bands(p, n).omega[:n] for p in at])

    # ------------------------------------------------------------------------------------------------ speed limit
    def _fastest(self, X: np.ndarray, w: float) -> float:
        """Bound of |∂ω/∂φ| at ω = ``w`` for the phase φX, X (nn,) a nodal field."""
        K, M = self._blocks(True), self._blocks(False)
        W = np.linalg.inv(np.linalg.cholesky(K / w + w * M))
        x, A = np.repeat(X[self.cells], self.ncomp, axis=1), K - w * w * M
        S = W @ (1j * (A * x[:, None, :] - x[:, :, None] * A)) @ np.swapaxes(W, 1, 2)
        return float(np.abs(np.linalg.eigvalsh(S)).max())

    def _phase_field(self, j: int, rounds: int = 40) -> np.ndarray:
        """Nodal field that grows by one over L_j and little where waves are fast (module notes): Σ_e V_e (c_e|∇X|)^q
        is made small for growing q by weighted Laplace solutions."""
        X = self.points @ np.linalg.pinv(self.lattice)[:, j]
        X = X[self.master] + self.shift[:, j]                                                           # exact jumps
        c = self.cells
        i, k = np.triu_indices(c.shape[1], 1)
        far = np.linalg.norm(self.points[c[:, i]] - self.points[c[:, k]], axis=2)
        size = np.einsum("eaa->e", self.Me)[self.kind]
        speed = np.sqrt(np.einsum("eaa->e", self.Ke)[self.kind] / size * self.E / self.rho) * far.min(axis=1)
        rows, cols, n = self._own[c[:, i]].ravel(), self._own[c[:, k]].ravel(), len(self.independent)
        jump = (self.shift[c[:, i], j] - self.shift[c[:, k], j]).ravel()

        def rate(Y: np.ndarray) -> np.ndarray:
            return np.asarray(speed * np.sqrt(np.mean((Y[c[:, i]] - Y[c[:, k]]) ** 2 / far ** 2, axis=1)))
        a = rate(X)
        best, field, w = float(a.max()), X, speed ** 2
        for r in range(rounds if n > 1 else 0):
            v = ((size * w)[:, None] / far ** 2).ravel()
            G = sp.coo_matrix((np.r_[v, v, -v, -v], (np.r_[rows, cols, rows, cols], np.r_[rows, cols, cols, rows])),
                              shape=(n, n)).tocsc()
            f = np.bincount(rows, weights=-v * jump, minlength=n) + np.bincount(cols, weights=v * jump, minlength=n)
            y = np.zeros(n)
            y[1:] = spla.spsolve(G[1:, 1:], f[1:])
            Y = np.where(self._own >= 0, y[self._own], 0.0) + self.shift[:, j]
            if not np.isfinite(Y).all():
                break
            a = rate(Y)
            if a.max() < best:
                best, field = float(a.max()), Y
            q = min(2.0 + 0.5 * (r + 1), 12.0)
            w = np.sqrt(w * speed ** 2 * np.maximum((a / a.max()) ** (q - 2.0), 1e-9))                       # damped
        return field

    def phase_fields(self) -> np.ndarray:
        """(m, nn): for each lattice vector a nodal field that grows by one over it, more where waves are slow (module
        notes)."""
        if self._fields is None:
            self._fields = np.stack([self._phase_field(j) for j in range(len(self.lattice))])
        return self._fields

    def speed_limit(self, omega: float, direction: Any = None) -> Any:
        """No wave of the frequency ``omega`` has |∂ω/∂φ_j| above these (m,) values; with a ``direction``, no group
        velocity along it (length per time) above this one (module notes)."""
        w, X = float(omega), self.phase_fields()
        if not w > 0.0:
            raise ValueError("omega > 0 is required")
        if direction is None:
            return np.array([self._fastest(x, w) for x in X])
        return self._fastest(self._rate(direction) @ X, w)

    def _constants(self, w: float) -> tuple[float, float, float, float]:
        """Largest i[K_e, Δ], i[M_e, Δ], ½[Δ, [Δ, K_e]], ½[Δ, [Δ, M_e]] against K_e/w + wM_e for |δ_j| ≤ 1."""
        X, m = self.phase_fields(), len(self.lattice)
        K, M = self._blocks(True), self._blocks(False)
        W = np.linalg.inv(np.linalg.cholesky(K / w + w * M))
        x = np.repeat(X[:, self.cells], self.ncomp, axis=2)                                               # (m, ne, nl)
        x = x - x.mean(axis=2, keepdims=True)

        def once(A: np.ndarray, d: np.ndarray) -> np.ndarray:
            return np.asarray(A * d[:, None, :] - d[:, :, None] * A)

        def largest(A: np.ndarray) -> float:
            return float(np.abs(np.linalg.eigvalsh(W @ A @ np.swapaxes(W, 1, 2))).max())
        signs = [np.array([1.0, *(2.0 * np.array(s, float) - 1.0)]) for s in np.ndindex(*(2,) * (m - 1))]
        out = [max(largest(1j * once(A, np.tensordot(s, x, 1))) for s in signs) for A in (K, M)]
        out += [0.5 * sum(largest(once(once(A, x[i]), x[j])) for i in range(m) for j in range(m)) for A in (K, M)]
        return out[0], out[1], out[2], out[3]

    def _box(self, b: Bands, n: int, s: tuple[float, float], h: float, w: float, c: tuple[float, float, float, float]
             ) -> bool:
        """ω_n² < s[0] and ω_{n+1}² > s[1] for every phase within ``h`` of those of ``b`` (module notes)?"""
        X, q, m = self.phase_fields(), len(b.omega), len(self.lattice)
        lam, top = b.omega ** 2, b.below ** 2 * (1.0 - 1e-9)
        if not (lam[n - 1] < s[0] and lam[n] > s[1] and top > s[1]):
            return False
        E, grow = lam / w + w, math.exp(h * (c[0] / w + w * c[1]))                                # E of the known waves
        rest = [h * h * (c[2] + v * c[3]) * grow for v in s]
        kappa = w * (top - s[1]) / (top + w * w) - h * (c[0] + s[1] * c[1]) * grow
        if kappa <= 0.0 or (lam[:n] - s[0] + rest[0] * E[:n]).max() >= 0.0:
            return False
        u = b.X[self.dofs] * np.exp(1j * (self._shift @ b.phase))[:, :, None]                           # (ne, nl, q)
        x = np.repeat(X[:, self.cells], self.ncomp, axis=2)[:, :, :, None]
        Kb, Mb = self._blocks(True), self._blocks(False)
        Ku, Mu = np.asarray(Kb @ u), np.asarray(Mb @ u)
        corner = [np.array([1.0, *(2.0 * np.array(v, float) - 1.0)]) for v in np.ndindex(*(2,) * (m - 1))]

        def slopes(on: slice, y: np.ndarray) -> list[np.ndarray]:
            g = [1j * np.einsum("eag,eah->gh", y.conj(), x[j] * u[:, :, on]) for j in range(m)]
            return [a + a.conj().T for a in g]
        low, up = slice(0, n), slice(n, q)
        G = slopes(low, (Ku - s[0] * Mu)[:, :, low])
        for d in corner:
            S = h * sum(e * g for e, g in zip(d, G, strict=True))
            for sign in (1.0, -1.0):
                if np.linalg.eigvalsh(np.diag(lam[low] - s[0] + rest[0] * E[low]) + sign * S)[-1] >= 0.0:
                    return False
        y = (Ku - s[1] * Mu)[:, :, up]
        G, v = slopes(up, y), u[:, :, up]
        Z = np.stack([1j * (Kb @ (x[j] * v) - s[1] * (Mb @ (x[j] * v)) - x[j] * y) for j in range(m)], axis=-1)
        z = self._gathered(Z.reshape(*Z.shape[:2], -1), b.phase)                        # N′x, columns (wave, vector)
        z = z - self._gathered(Mu, b.phase) @ (b.X.conj().T @ z)                                 # beyond the known ones
        P = self._inverse_mass_form(b.phase, z).reshape(q - n, m, q - n, m)
        share = 0.3
        off = (rest[1] + b.residual / math.sqrt(top + w * w)) ** 2 * (1.0 + 1.0 / share) / kappa
        base = np.diag(lam[up] - s[1] - (rest[1] + off) * E[up])
        for d in corner:
            S = h * sum(e * g for e, g in zip(d, G, strict=True))
            C = (1.0 + share) * h * h * w / (top + w * w) / kappa * np.einsum("aibj,i,j->ab", P, d, d)
            for sign in (1.0, -1.0):
                if np.linalg.eigvalsh(base - C + sign * S)[0] <= 0.0:
                    return False
        return True

    def _inverse_mass_form(self, phase: np.ndarray, Z: np.ndarray, steps: int = 12) -> np.ndarray:
        """Upper bound (in the order of Hermitian matrices) of ZᴴM(φ)⁻¹Z: some steps of conjugate gradients Y ≈ M⁻¹Z,
        then YᴴMY + YᴴR + RᴴY + Rᴴd⁻¹R with R = Z − MY and M ⪰ diag(d)."""
        M, d = self.matrices(phase)[1], self._mass_below()[:, None]
        D = np.real(M.diagonal())[:, None]
        Y, R = np.zeros_like(Z), Z.copy()
        W = R / D
        V, rz = W.copy(), np.real(np.einsum("ij,ij->j", R.conj(), W))
        for _ in range(steps):
            MV = np.asarray(M @ V)
            a = rz / np.maximum(np.real(np.einsum("ij,ij->j", V.conj(), MV)), 1e-300)
            Y, R = Y + a * V, R - a * MV
            W = R / D
            new = np.real(np.einsum("ij,ij->j", R.conj(), W))
            V, rz = W + new / np.maximum(rz, 1e-300) * V, new
        R = Z - np.asarray(M @ Y)
        P = Y.conj().T @ np.asarray(M @ Y) + Y.conj().T @ R + R.conj().T @ Y + R.conj().T @ (R / d)
        return np.asarray(0.5 * (P + P.conj().T))

    def _gathered(self, Z: np.ndarray, phase: np.ndarray) -> np.ndarray:
        """Tᴴ of element vectors (ne, nl, q)."""
        Z = Z * np.exp(-1j * (self._shift @ phase))[:, :, None]
        out = np.zeros((self.n, Z.shape[2]), complex)
        np.add.at(out, self.dofs, Z)
        return out

    def gap(self, n: int, tol: float = 0.01, start: int = 2, extra: int = 4, most: int = 20000) -> BandGap:
        """Largest ω_n and smallest ω_{n+1} over all phases, enclosed (module notes) to ``tol`` of the frequency between
        them; ``start``: boxes over half a period at the beginning; ``extra``: waves used above the gap; ``most``:
        eigenvalue solutions. Ends as soon as two waves show that the bands overlap; the enclosures say nothing then."""
        if n < 1 or not 0.0 < tol < 1.0 or start < 1 or extra < 1:
            raise ValueError("n >= 1, 0 < tol < 1, start >= 1 and extra >= 1 are required")
        m, q = len(self.lattice), min(n + extra, self.n)
        if q <= n:
            raise ValueError(f"the cell has {self.n} waves only")
        low, high, at_low, at_high, solves = -1.0, math.inf, np.zeros(m), np.zeros(m), 0

        def look(p: np.ndarray, near: Bands | None = None) -> Bands:
            nonlocal low, high, at_low, at_high, solves
            f = self.bands(p, q, near)
            solves += 1
            if f.lower[n - 1] > low:
                low, at_low = float(f.lower[n - 1]), p
            if f.upper[n] < high:
                high, at_high = float(f.upper[n]), p
            return f
        for corner in np.ndindex(*(2,) * m):
            look(np.pi * np.array(corner, float))
        half = 0.5 * np.pi / start                                         # ω(−φ) = ω(φ), and what the mirrors leave
        axes = [np.arange(0 if j == 0 or one else -start, start) * 2.0 * half + half
                for j, one in enumerate(self.mirrored())]
        boxes = [(p, look(p)) for p in np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, m)]
        w = 0.5 * (low + high)
        c = self._constants(w)
        up, down = low, high
        while boxes and high > low:
            slack = 0.5 * tol * (low + high)
            a, b = low + slack, high - slack
            left = [(p, f) for p, f in boxes if not self._box(f, n, (a * a, b * b), half, w, c)]
            if len(left) < len(boxes):
                up, down = max(up, a), min(down, b)
            if solves + 2 ** m * len(left) > most:
                raise RuntimeError(f"{len(left)} boxes of phases are open after {solves} solutions (bands about "
                                   f"{low:.6g} and {high:.6g}): a wider tol, or more solutions, would do")
            half *= 0.5
            to = half * (2.0 * np.array(list(np.ndindex(*(2,) * m))) - 1.0)
            boxes = [(r, look(r, f)) for p, f in left for r in p + to]
        if high <= low:
            up, down = math.inf, 0.0
        return BandGap(n, (low, max(up, low)), (min(down, high), high), at_low, at_high, solves)

    # ------------------------------------------------------------------------------------------------ given frequency
    @cite("mace_manconi_2008", note="wave numbers of a cell from its dynamic stiffness; from memory, not confirmed")
    def decay(self, omega: float, j: int = 0, phase: Any = None, loss: float = 0.0) -> WaveNumbers:
        """All waves of the frequency ``omega`` along the lattice vector ``j``, with the given phases along the others
        (default zero); ``loss``: loss factor of the stiffness, K(1 + i loss)."""
        m, w = len(self.lattice), float(omega)
        if not 0 <= j < m or not w > 0.0:
            raise ValueError("omega > 0 and a lattice vector that exists are required")
        if (self.shift[:, j] < 0.0).any() or (self.shift[:, j] > 1.0).any():
            raise ValueError("the cell has no two opposite faces along this vector: give it as a parallelogram")
        p = np.zeros(m) if phase is None else self._phase(phase).copy()
        p[j] = 0.0
        Z = (self._blocks(True) * (1.0 + 1j * loss) - w * w * self._blocks(False)) * self._turn(p)
        step = self._shift[:, None, :, j] - self._shift[:, :, None, j]                 # +1: the column lies one cell on
        parts = []
        for s in (0.0, 1.0, -1.0):
            A, B = self._assembled(np.where(step == s, Z, 0.0))
            parts.append(sp.csr_matrix(A + 1j * B))
        face = np.unique(self._own[self.master[np.flatnonzero((self.shift[:, j] > 0.0) & (self._own >= 0))]])
        on = (face[:, None] * self.ncomp + np.arange(self.ncomp)).ravel()
        inner = np.setdiff1d(np.arange(self.n), on)
        D0, up, down = parts
        P, Q, R = (A[on][:, on].toarray() for A in (up, D0, down))
        if inner.size:
            try:
                lu = spla.splu(sp.csc_matrix(D0[inner][:, inner]))
                Z0, Zp = (lu.solve(A[inner][:, on].toarray()) for A in (D0, up))
            except RuntimeError as e:
                raise ValueError(f"omega = {w} is a resonance of the cell with this face held: move it a little") from e
            F0, Fm = D0[on][:, inner], down[on][:, inner]
            P, Q, R = P - F0 @ Zp, Q - F0 @ Z0 - Fm @ Zp, R - Fm @ Z0
        if not loss and not p.any():
            P, Q, R = P.real, Q.real, R.real
        q = quadratic_modes(P, Q, R, left=False)
        ok = np.isfinite(q.lam) & (q.lam != 0.0)
        mu, X, back = q.lam[ok], q.X[:, ok], q.backward[ok]
        order = np.argsort(np.abs(np.log(np.abs(mu))), kind="stable")
        return WaveNumbers(w, mu[order], X[:, order], back[order])

    def dynamic_mass(self, omega: float) -> np.ndarray:
        """(dim, dim): force on the boundary of the cell over its acceleration when all nodes of the faces move as one
        rigid piece with the frequency ``omega`` (module notes); at zero frequency the mass of the cell."""
        w = float(omega)
        if self.ncomp != self.points.shape[1]:
            raise ValueError("an effective mass needs displacements as unknowns")
        used = np.unique(self.cells)
        image = self.shift.any(axis=1)
        paired = np.intersect1d(np.concatenate([np.flatnonzero(image), self.master[image]]), used)
        nd = self.ncomp
        e = (self.cells[:, :, None] * nd + np.arange(nd)).reshape(len(self.cells), -1)
        pat = Pattern(e, (len(self.points) * nd,) * 2)
        K, M = pat.assemble(self._blocks(True)), pat.assemble(self._blocks(False))
        R = np.zeros((K.shape[0], nd))
        R[(used[:, None] * nd + np.arange(nd)).ravel()] = np.tile(np.eye(nd), (len(used), 1))
        total = R.T @ (M @ R)
        if w == 0.0:
            return np.asarray(total)
        inner = (np.setdiff1d(used, paired)[:, None] * nd + np.arange(nd)).ravel()
        if not inner.size:
            return np.asarray(total)
        # u = R + v with v = 0 on the faces: (K − ω²M) v = ω² M R inside
        f = w * w * np.asarray(M @ R)
        try:
            v = spla.splu(sp.csc_matrix((K - w * w * M)[inner][:, inner])).solve(f[inner])
        except RuntimeError as e:
            raise ValueError(f"omega = {w} is a resonance of the cell with its faces held") from e
        return np.asarray(total + f[inner].T @ v / (w * w))
