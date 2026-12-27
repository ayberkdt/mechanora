"""Parts that are reduced one by one and put together (component mode synthesis, Craig and Bampton; Guyan).

The free unknowns of a part are those of its boundary, b, and the others, i. The part keeps ::

    u = [ B    0  ] [ q ]        X = −K_ii⁻¹ K_ib B      (constraint modes: what the inside does when b moves slowly)
        [ X    Z  ] [ z ]        Z: modes of the part with b held, and static answers to loads on the inside

B is the identity, or the few motions that the boundary is allowed (``motions``: a rigid face has six). Z without a
column is Guyan's condensation. Every static answer to forces on the boundary, and to the loads that were given, is
exact, whatever Z is.

**Put together** (:func:`join`): the boundaries follow each other through links u_to = T u_from
(:class:`~toporlogy.fem.interface_map.InterfaceMap`), forces go back with Tᵀ. The result is a
:class:`~toporlogy.fem.modal_analysis.StructuralModel` like any other, with a small K and M, and :meth:`StructuralModel.
on_all` gives the motion of every unknown of every part. Modal analysis, frequency responses and their bounds work on
it. Each part can have a damping of its own.

**What the reduction costs, with a proof.** What was left out, W, is orthogonal to everything that was kept, V, in the
sense of K, since K X̄ = 0 on the inside and Z spans eigenvectors and static answers. So ::

    K = [ K_V   0  ]     M = [ M_V   C  ]     K_W ≥ λ_c M_W ,
        [  0   K_W ]         [ Cᵀ   M_W ]

λ_c below every mode with b held that was left out (they are counted). For λ < λ_c the number of eigenvalues of (K, M)
below λ is the number of negative ones of the Schur complement K_V − λM_V − λ² C (K_W − λM_W)⁻¹ Cᵀ (Sylvester,
Haynsworth), and (K_W − λM_W)⁻¹ ≤ λ_c/(λ_c − λ) K_W⁻¹. With R = C K_W⁻¹ Cᵀ, which needs one static solution for each
column of V, and θ_k the eigenvalues of (K_V, M_V) ::

    ν_k ≤ λ_k ≤ θ_k ,     ν_k the k-th eigenvalue of ( K_V , M_V + θ_k λ_c/(λ_c − θ_k) R ).

Both sides are eigenvalues of small matrices; nothing of the whole is assembled (:meth:`JoinedParts.frequencies`). The
rational form of the whole problem is the one from which Elssel and Voss derive a bound that needs no R and is wider.

A response changes to first order by δH = x_Cᵀ E x_B, E = ω⁴ λ_c/(λ_c − ω²) Σ R/g, x the answers of the small model
(:meth:`JoinedParts.change_of_response`): an estimate and no bound.
"""
from __future__ import annotations

import math
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.fem.interface_map import InterfaceMap
from toporlogy.fem.mesh.constraints import LinearConstraints
from toporlogy.fem.modal_analysis import StructuralModel
from toporlogy.fem.structure import Unknowns
from toporlogy.references import cite
from toporlogy.solvers.eigen_count import SpectrumCounter, certified_modes, modes_in_band

__all__ = ["JoinedParts", "Link", "ReducedPart", "join", "link", "reduce_part", "synthesis"]


@dataclass(frozen=True)
class ReducedPart:
    """A part made small. ``structure``: the part; ``boundary``: the degrees of freedom that stay as they are, or None
    where the first ``p`` coordinates are given motions of it. ``K``, ``M``: (p + z, p + z); ``basis`` (free, p + z);
    ``R``: what was left out (module notes); ``cutoff`` λ_c; ``modes``: number of modes with the boundary held;
    ``seconds``."""

    structure: StructuralModel
    boundary: np.ndarray | None
    p: int
    K: np.ndarray
    M: np.ndarray
    basis: np.ndarray
    R: np.ndarray
    cutoff: float
    modes: int
    seconds: float

    @property
    def size(self) -> int:
        return int(self.K.shape[0])

    def at(self, dofs: Any) -> np.ndarray:
        """Coordinates that are the degrees of freedom ``dofs`` of the part (or the given motions of these numbers)."""
        d = np.atleast_1d(np.asarray(dofs, np.int64))
        if self.boundary is None:
            if d.size and (d.min() < 0 or d.max() >= self.p):
                raise ValueError(f"the boundary of this part has {self.p} motions")
            return d
        k = np.searchsorted(self.boundary, d)
        if (k >= len(self.boundary)).any() or (self.boundary[np.minimum(k, len(self.boundary) - 1)] != d).any():
            raise ValueError("a degree of freedom of the link is not one of the boundary of this part")
        return k


@cite("craig_bampton_1968", "guyan_1965", note="modes with the boundary held and constraint modes; the bound of what "
      "is left out is derived here")
def reduce_part(structure: StructuralModel, boundary: Any, modes: int | None = None, up_to: float | None = None,
                motions: Any = None, loads: Any = None) -> ReducedPart:
    """Reduce a part (module notes). ``boundary``: degrees of freedom of the whole part that other parts, supports or
    observers need; they must be free. ``modes``: number of modes with the boundary held (0: Guyan), or ``up_to``: all
    below this circular frequency. ``motions`` (len(boundary), p): the only motions that the boundary makes. ``loads``
    (n, m): forces on the inside whose static answers are kept."""
    if (modes is None) == (up_to is None):
        raise ValueError("give modes (a number) or up_to (a circular frequency)")
    t0, s = time.perf_counter(), structure
    dofs = np.atleast_1d(np.asarray(boundary, np.int64))
    where = np.full(s.ndof, -1, np.int64)
    where[s.free] = np.arange(s.free.size)
    if not dofs.size or np.unique(dofs).size != dofs.size or (where[dofs] < 0).any():
        raise ValueError("the boundary needs free degrees of freedom of the part, each once")
    if motions is None:
        dofs = np.sort(dofs)
    b = where[dofs]
    i = np.setdiff1d(np.arange(s.free.size), b)
    B = np.eye(b.size) if motions is None else np.asarray(motions, float).reshape(b.size, -1)
    K, M = sp.csr_matrix(s.K), sp.csr_matrix(s.M)
    Kii, Mii = sp.csr_matrix(K[i][:, i]), sp.csr_matrix(M[i][:, i])
    n, p = i.size, B.shape[1]
    if n < 3:
        raise ValueError("nothing is left inside the boundary: this part need not be reduced")
    held = SpectrumCounter(Kii, Mii).at(0.0)
    if held.negative or not held.certain:
        raise ValueError("the part still moves, or has buckled, when its boundary is held: more of it has to be held, "
                         "or to belong to the boundary")

    def answer(F: np.ndarray) -> np.ndarray:
        return np.column_stack([held.refined(f) for f in F.T]) if F.shape[1] else np.zeros((n, 0))
    X = -answer(np.asarray(K[i][:, b] @ B))
    if up_to is not None:
        Phi, cutoff = modes_in_band(Kii, Mii, float(up_to) ** 2).Phi, float(up_to) ** 2
    elif modes == 0:
        Phi, cutoff = np.zeros((n, 0)), float(certified_modes(Kii, Mii, 1).lower[0])
    else:
        c = certified_modes(Kii, Mii, min(int(modes or 0), n - 2))
        Phi, cutoff = c.Phi, float(c.below)
    F = np.zeros((s.free.size, 0)) if loads is None else s.on_free(np.asarray(loads, float).reshape(s.ndof, -1))
    W = answer(F[i])
    Z = np.hstack([Phi, _beside(W, Phi, Kii)])
    G = Z.T @ np.asarray(Kii @ Z)                                                    # diagonal for modes and Beside
    MX = np.asarray(M[i][:, b] @ B) + np.asarray(Mii @ X)
    MZ = np.asarray(Mii @ Z)
    Kq = sla.block_diag(B.T @ (np.asarray(K[b][:, b] @ B) + np.asarray(K[b][:, i] @ X)), G)
    Mbb = B.T @ (np.asarray(M[b][:, b] @ B) + np.asarray(M[b][:, i] @ X)) + X.T @ MX
    Mbz = B.T @ np.asarray(M[b][:, i] @ Z) + X.T @ MZ
    Mq = np.block([[Mbb, Mbz], [Mbz.T, Z.T @ MZ]])
    L = np.hstack([MX, MZ])
    A = Z.T @ L
    left = L.T @ answer(L) - A.T @ (np.linalg.solve(G, A) if len(G) else A)
    basis = np.zeros((s.free.size, p + Z.shape[1]))
    basis[b, :p], basis[i, :p], basis[i, p:] = B, X, Z
    return ReducedPart(s, dofs if motions is None else None, p, _even(Kq), _even(Mq), basis, _even(left), cutoff,
                       Phi.shape[1], time.perf_counter() - t0)


def _even(A: np.ndarray) -> np.ndarray:
    return np.asarray(0.5 * (A + A.T))


def _beside(W: np.ndarray, Phi: np.ndarray, K: sp.csr_matrix) -> np.ndarray:
    """Columns of ``W`` K-orthogonal to the modes ``Phi`` and to each other, of the energy one; those that add nothing
    are left out."""
    kept: list[np.ndarray] = []
    KP = np.asarray(K @ Phi)
    lam = np.einsum("ij,ij->j", Phi, KP)
    for w in W.T:
        size = math.sqrt(max(float(w @ (K @ w)), 0.0))
        v = w.copy()
        for _ in range(2):
            v -= Phi @ ((KP.T @ v) / lam)
            for q in kept:
                v -= q * float(q @ (K @ v))
        e = math.sqrt(max(float(v @ (K @ v)), 0.0))
        if e > 1e-8 * size:
            kept.append(v / e)
    return np.column_stack(kept) if kept else np.zeros((len(Phi), 0))


@dataclass(frozen=True)
class Link:
    """The degrees of freedom ``rows`` of the part number ``to`` are ``T`` times those of ``columns`` of the part
    ``source``; both numbers in the order in which the parts are joined."""

    to: int
    source: int
    T: sp.csr_matrix
    rows: np.ndarray
    columns: np.ndarray


def link(to: int, source: int, T: InterfaceMap | Any, rows: Any = None, columns: Any = None) -> Link:
    """A :class:`Link` from an interface map between two parts, or from a matrix with the numbers of its ``rows`` and
    ``columns`` in the parts. A map with numbers of its own (a point with six motions) takes ``columns``: which
    degrees of freedom of the other part they are."""
    A = sp.csr_matrix(T.T if isinstance(T, InterfaceMap) else T)
    r = np.arange(A.shape[0]) if rows is None else np.asarray(rows, np.int64)
    c = np.arange(A.shape[1]) if columns is None else np.asarray(columns, np.int64)
    if (len(r), len(c)) != A.shape:
        raise ValueError(f"a link of {A.shape[0]} rows and {A.shape[1]} columns, with {len(r)} and {len(c)} numbers")
    given = T.given if isinstance(T, InterfaceMap) else np.arange(A.shape[0])
    A = A[given]
    used = np.unique(A.indices)
    return Link(int(to), int(source), sp.csr_matrix(A[:, used]), r[given], c[used])


@dataclass(frozen=True)
class JoinedParts:
    """``model``: the parts together, as small as they are (module notes); ``select`` (coordinates of all parts,
    coordinates of the model); ``first``: where the coordinates of each part begin."""

    parts: tuple[ReducedPart, ...]
    model: StructuralModel
    select: np.ndarray
    first: np.ndarray

    def _of(self, i: int) -> np.ndarray:
        return self.select[self.first[i]:self.first[i + 1]]

    def stiffness_of(self, i: int) -> np.ndarray:
        """Stiffness of one part in the coordinates of the model, for a damping of its own."""
        S = self._of(i)
        return _even(S.T @ self.parts[i].K @ S)

    def left_out(self, i: int) -> np.ndarray:
        S = self._of(i)
        return _even(S.T @ self.parts[i].R @ S)

    @property
    def cutoff(self) -> float:
        """λ_c: no mode of a part with its boundary held that was left out lies below."""
        return min(p.cutoff for p in self.parts)

    @property
    def share(self) -> float:
        """Unknowns of the model over the free ones of the parts."""
        return self.model.free.size / sum(p.structure.free.size for p in self.parts)

    def motion(self, i: int, q: np.ndarray) -> np.ndarray:
        """Motions (n_i, …) of all degrees of freedom of the part ``i`` for coordinates ``q`` of the model."""
        x = self._of(i) @ np.asarray(q)
        return self.parts[i].structure.on_all(self.parts[i].basis @ x)

    def frequencies(self, k: int) -> tuple[np.ndarray, np.ndarray]:
        """(lower, upper) bounds of the ``k`` lowest natural frequencies (cycles per time) of the parts together,
        unreduced (module notes). ``upper`` are the frequencies of the small model; 0 stands for no lower bound, above
        the cutoff."""
        K, M = self.model.K.toarray(), self.model.M.toarray()
        R = np.asarray(sum(self.left_out(i) for i in range(len(self.parts))))
        theta = sla.eigh(K, M, eigvals_only=True)[:k]
        floor = 1e-9 * abs(theta[-1])
        low = np.zeros(len(theta))
        for j, t in enumerate(theta):
            if floor < t < self.cutoff * (1.0 - 1e-9):
                low[j] = sla.eigh(K, M + t / (1.0 - t / self.cutoff) * R, eigvals_only=True, subset_by_index=[j, j])[0]
        a, b = (np.sqrt(np.maximum(v, 0.0)) / (2.0 * np.pi) for v in (low, theta))
        return a, b

    def change_of_response(self, omega: Any, forces: Any, places: Any, moduli: Sequence[Any] | None = None,
                           alpha: float = 0.0) -> np.ndarray:
        """(places, forces, frequencies) estimate of what the parts that were left out change in the response H(ω), to
        first order; above the cutoff infinite. ``forces``, ``places`` (n, …) on all degrees of freedom of the parts one
        after the other; ``moduli``: modulus function of each part (None: elastic)."""
        w = np.atleast_1d(np.asarray(omega, float))
        g = [None] * len(self.parts) if moduli is None else list(moduli)
        Ks, Rs = [self.stiffness_of(i) for i in range(len(g))], [self.left_out(i) for i in range(len(g))]
        M = self.model.M.toarray()
        B, C = (self.model.on_free(np.asarray(v, float).reshape(self.model.ndof, -1)) for v in (forces, places))
        out = np.full((C.shape[1], B.shape[1], len(w)), np.inf, complex)
        for j, x in enumerate(w):
            if x * x >= self.cutoff:
                continue
            f = [1.0 if q is None else complex(q(1j * x)) for q in g]
            T = sum(a * K for a, K in zip(f, Ks, strict=True)) - (x * x - 1j * alpha * x) * M
            E = x ** 4 / (1.0 - x * x / self.cutoff) * sum(R / a for a, R in zip(f, Rs, strict=True))
            Y = np.linalg.solve(T, np.hstack([B, C]))
            out[..., j] = Y[:, B.shape[1]:].T @ E @ Y[:, :B.shape[1]]
        return out


def join(parts: Sequence[ReducedPart], links: Sequence[Link]) -> JoinedParts:
    """The reduced ``parts`` joined by ``links``. The unknowns of the result are numbered part by part."""
    first = np.cumsum([0, *(p.size for p in parts)])
    n, blocks = int(first[-1]), []
    for q in links:
        to, source = parts[q.to], parts[q.source]
        A = sp.coo_matrix(q.T)
        m = A.shape[0]
        r = np.concatenate([np.arange(m), A.row])
        c = np.concatenate([first[q.to] + to.at(q.rows), first[q.source] + source.at(q.columns)[A.col]])
        blocks.append(sp.csr_matrix((np.concatenate([np.ones(m), -A.data]), (r, c)), shape=(m, n)))
    C = sp.vstack(blocks, format="csr") if blocks else sp.csr_matrix((0, n))
    red = LinearConstraints(C, np.zeros((C.shape[0], 1))).eliminate(redundant="drop")
    S = np.asarray(red.T.todense())
    offset = np.cumsum([0, *(p.structure.ndof for p in parts)])
    follow = np.vstack([p.structure.on_all(p.basis @ S[a:b])
                        for p, a, b in zip(parts, first[:-1], first[1:], strict=True)])
    K = sum(S[a:b].T @ p.K @ S[a:b] for p, a, b in zip(parts, first[:-1], first[1:], strict=True))
    M = sum(S[a:b].T @ p.M @ S[a:b] for p, a, b in zip(parts, first[:-1], first[1:], strict=True))
    groups = tuple(replace(g, first=g.first + int(offset[i]), owner=f"{i}:{g.owner}") for i, p in enumerate(parts)
                   for g in _groups(p.structure))
    whole = sp.block_diag([_matrix(p.structure) for p in parts], format="csr")
    X = np.vstack([p.structure.nodes for p in parts])
    model = StructuralModel(sp.csr_matrix(_even(np.asarray(K))), sp.csr_matrix(_even(np.asarray(M))), whole,
                            np.arange(S.shape[1]), X, X.shape[1], None, None, follow, groups)
    return JoinedParts(tuple(parts), model, S, first)


def _groups(s: StructuralModel) -> tuple[Unknowns, ...]:
    if s.groups is not None:
        return s.groups
    d, c = s.nodes.shape[1], s.per_node
    axes = tuple("xyz"[:d])
    out = [Unknowns("displacement", axes, "length", s.nodes, 0, c)]
    if c > d:
        out.append(Unknowns("rotation", axes if d == 3 else ("z",), "1", s.nodes, d, c))
    return tuple(out)


def _matrix(s: StructuralModel) -> sp.csr_matrix:
    if sp.issparse(s.whole) or isinstance(s.whole, np.ndarray):
        return sp.csr_matrix(s.whole)
    raise ValueError("the mass of the whole part is not a matrix: build the part with structural_model of a "
                     "LinearStructure")


def synthesis(structures: Sequence[StructuralModel], links: Sequence[Link], modes: int | None = None,
              up_to: float | None = None, also: Mapping[int, Any] | None = None,
              loads: Mapping[int, Any] | None = None) -> JoinedParts:
    """Reduce every structure with the boundary that the ``links`` need and join them. ``also``: part → further degrees
    of freedom that stay as they are; ``loads``: part → forces (n, m) on its inside whose static answers are kept."""
    need: list[set[int]] = [set() for _ in structures]
    for q in links:
        need[q.to].update(q.rows.tolist())
        need[q.source].update(q.columns.tolist())
    for i, d in (also or {}).items():
        need[i].update(np.atleast_1d(np.asarray(d, np.int64)).tolist())
    return join([reduce_part(s, sorted(need[i]), modes, up_to, loads=(loads or {}).get(i))
                 for i, s in enumerate(structures)], links)
