"""Modal analysis of a finished structure: frequencies with a proof, masses in six directions, energies, preload.

:mod:`toporlogy.fem.modal` serves an optimiser: few modes, fast, with derivatives. This module answers the questions
that are asked of a result.

* **Is a frequency missing?** The number of frequencies below a limit is counted (Sylvester's law), and every value has
  an upper and a lower bound (:func:`~toporlogy.solvers.eigen_count.certified_modes`). The bounds are those of the
  discrete problem; the error of the mesh is another matter: a consistent mass gives frequencies above the exact ones,
  a lumped mass usually below (:func:`lumped_mass`), and the two together show its size.
* **What moves?** With the rigid motions R about the centre of mass, three translations and three rotations,
  Γ = φᵀMR is the participation of a mode and Γ² its effective mass (or inertia) in that direction. All modes together
  carry RᵀMR less the part that hangs on the supports directly, which is given for itself, so that the usual rule
  "90 % of the mass" can be checked against what the modes can reach at all.
* **How much of the structure takes part?** (∫e dm)²/(m ∫e² dm) with e = |φ|² is 1 for a motion of the whole and goes to
  the share of the mass that vibrates when a mode is local.
* **Where is the energy?** Strain and kinetic energy per element.
* **What does a preload do?** K + K_G(σ₀) instead of K: tension raises the frequencies, compression lowers them, and the
  first one reaches zero at the buckling load. The number of negative eigenvalues says how many modes have buckled.
* **What does it carry?** An object with a mass, a centre and an inertia tensor on a patch of nodes, or springs to the
  ground (:func:`carried_mass`, :func:`ground_springs`). The object follows the mean rigid motion of its nodes and does
  not stiffen them.

Linear vibrations about an equilibrium; the preload does not change with the vibration.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.mass_properties import MassDistribution
from toporlogy.fem.body_motion import BodyMotion, rigid_motions
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.structure import LinearStructure, Unknowns, motions_of_the_whole
from toporlogy.solvers.eigen_count import certified_modes
from toporlogy.solvers.ordering import MeshOrder

__all__ = ["ModalReport", "StructuralModel", "carried_mass", "ground_springs", "lumped_mass", "modal_analysis",
           "structural_model"]


@dataclass(frozen=True)
class StructuralModel:
    """What the dynamics need of a structure: ``K`` and ``M`` (free, free), the mass ``whole`` over all n degrees of
    freedom, the ``free`` ones, ``nodes`` (nn, dim), ``per_node`` degrees of freedom, and an elimination ``order`` with
    its ``blocks``.

    Where conditions tie degrees of freedom to each other (ties, rigid faces, hinges), ``follow`` (n, free) gives all
    of them from the free ones, and ``groups`` says what they are when they are not ``per_node`` at every node (points
    with rotations, bolts)."""

    K: sp.csr_matrix
    M: sp.csr_matrix
    whole: Any
    free: np.ndarray
    nodes: np.ndarray
    per_node: int
    order: np.ndarray | None = None
    blocks: np.ndarray | None = None
    follow: sp.csr_matrix | np.ndarray | None = None
    groups: tuple[Unknowns, ...] | None = None

    @property
    def ndof(self) -> int:
        return int(self.nodes.shape[0] * self.per_node) if self.groups is None else int(self.whole.shape[0])

    def on_free(self, F: Any) -> np.ndarray:
        """Forces (n, …) on all degrees of freedom as those on the free ones that do the same work."""
        return np.asarray(F[self.free] if self.follow is None else self.follow.T @ F)

    def on_all(self, U: np.ndarray) -> np.ndarray:
        """Motions (free, …) of all degrees of freedom."""
        if self.follow is not None:
            return np.asarray(self.follow @ U.reshape(len(U), -1)).reshape(-1, *U.shape[1:])
        out = np.zeros((self.ndof, *U.shape[1:]), U.dtype)
        out[self.free] = U
        return out

    def rigid(self, about: Any = None) -> np.ndarray:
        """(n, 3 or 6) unit translations and rotations about the point ``about`` (default the origin)."""
        return rigid_motions(self.nodes, about, self.per_node) if self.groups is None else motions_of_the_whole(
            self.groups, about)

    def places(self) -> np.ndarray:
        """(places, dim) numbers of the displacements, place by place."""
        d = self.nodes.shape[1]
        if self.groups is None:
            return np.arange(self.ndof).reshape(-1, self.per_node)[:, :d]
        return np.vstack([g.numbers().reshape(-1, d) for g in self.groups if g.quantity == "displacement"
                          and len(g.components) == d])

    def plus(self, K: Any = None, M: Any = None) -> StructuralModel:
        """The model with a further stiffness and mass (n, n) over all degrees of freedom."""
        k, m, w, fr, T = self.K, self.M, self.whole, self.free, self.follow

        def on(A: sp.csr_matrix) -> sp.csr_matrix:
            return A[fr][:, fr] if T is None else T.T @ A @ T
        if K is not None:
            k = sp.csr_matrix(k + on(sp.csr_matrix(K)))
        if M is not None:
            extra = sp.csr_matrix(M)
            m, old = sp.csr_matrix(m + on(extra)), w
            w = spla.LinearOperator(old.shape, matvec=lambda v: np.asarray(old @ v).reshape(-1) + extra @ np.reshape(
                v, -1), dtype=float)
        return replace(self, K=k, M=m, whole=w)


def structural_model(model: Any, E: Any = 1.0, rho: Any = 1.0) -> StructuralModel:
    """:class:`StructuralModel` of a :class:`~toporlogy.fem.modal.Modal` (grid),
    :class:`~toporlogy.optimization.mesh_responses.MeshModal` or :class:`~toporlogy.fem.laminated_shell.LaminatedShell`
    for the moduli ``E`` and densities ``rho`` of its elements (for a shell: factors). Any
    :class:`~toporlogy.fem.structure.LinearStructure` (a part of any mesh, a frame, a grid) brings its own moduli,
    masses and conditions."""
    if isinstance(model, LinearStructure):
        if not (np.ndim(E) == np.ndim(rho) == 0 and E == 1.0 and rho == 1.0):
            raise ValueError("a structure has its own moduli and densities; E and rho are not used")
        return _of_structure(model)
    if isinstance(model, LaminatedShell):
        K = model.factorized(E)[0]
        whole = model.mass_matrix(rho)
        M = whole[model.free][:, model.free]
        M = sp.csr_matrix(0.5 * (M + M.T))
        order = model.elimination(K)
        return StructuralModel(K, M, whole, model.free, model.mesh.nodes, 6, *order)
    e, r = (np.broadcast_to(np.asarray(v, float), (model.n_elements,)).copy() for v in (E, rho))
    K, M = model.stiffness(e), model.mass_matrix(r)
    if hasattr(model.elastic, "elimination_order"):
        nodes, order = np.asarray(model.domain.node_coords(), float), (model.elastic.elimination_order(),
                                                                       model.elastic.elimination_blocks())
    else:
        p = model.elastic.problem.order.pattern(_sorted(K), model.free)
        nodes, order = np.asarray(model.elastic.problem.mesh.points, float), (p.order, p.blocks)
    return StructuralModel(K, M, model.whole_mass(r), model.free, nodes, nodes.shape[1], *order)


def _of_structure(s: LinearStructure) -> StructuralModel:
    if getattr(s, "contacts", None):
        raise ValueError("a part with faces that touch has no natural frequencies; tie them or leave them out")
    red, groups = s.reduce(["load"]), s.unknowns()
    if any("r" in g.components for g in groups):
        raise ValueError("the dynamics needs a body that can move in every direction; the natural frequencies of an "
                         "axisymmetric part, for motions that are the same all around: ElasticModel.modes")
    K, M = sp.csr_matrix(s.stiffness()), sp.csr_matrix(s.mass())
    if not abs(M).max() > 0.0:
        raise ValueError("the structure has no mass")
    Kr, Mr = _sorted(red.reduce_matrix(K)), _sorted(red.reduce_matrix(M))
    X, k = np.asarray(groups[0].places, float), groups[0].between
    if not red.pure_selection or any(g.owner for g in groups):
        return StructuralModel(Kr, Mr, M, red.masters, X, k, None, None, sp.csr_matrix(red.T), groups)
    p = MeshOrder(X, k).pattern(Kr, red.masters)
    return StructuralModel(Kr, Mr, M, red.masters, X, k, p.order, p.blocks)


def _sorted(K: Any) -> sp.csr_matrix:
    A = sp.csr_matrix(K)
    return A if A.has_sorted_indices else A.sorted_indices()


# ---------------------------------------------------------------------------------------------------- objects, springs
def carried_mass(nodes: np.ndarray, patch: Sequence[int] | np.ndarray, body: MassDistribution,
                 per_node: int | None = None) -> sp.csr_matrix:
    """(n, n) mass of a rigid object with the mass, centre and inertia of ``body`` on the nodes ``patch``: it moves with
    their mean rigid motion ξ = (RᵀR)⁻¹Rᵀu about its own centre, which may lie away from them. The nodes must not lie in
    one point or, in space, on one line."""
    X = np.asarray(nodes, float)
    n = np.unique(np.asarray(patch, np.int64))
    dim = X.shape[1]
    c = dim if per_node is None else int(per_node)
    R = rigid_motions(X[n], body.centre[:dim])
    G = R.T @ R
    s = np.sqrt(np.maximum(np.diag(G), 1e-300))
    if not n.size or np.linalg.cond(G / np.outer(s, s)) > 1e10:
        raise ValueError("a carried mass needs nodes that hold it: not one point, and in space not one line")
    T = np.linalg.solve(G, R.T)
    J = body.inertia if dim == 3 else body.inertia[2:, 2:]
    I = np.zeros((R.shape[1],) * 2)
    I[:dim, :dim], I[dim:, dim:] = body.mass * np.eye(dim), J
    dofs = (c * n[:, None] + np.arange(dim)).ravel()
    A = T.T @ I @ T
    i, j = np.meshgrid(dofs, dofs, indexing="ij")
    return sp.csr_matrix((0.5 * (A + A.T).ravel(), (i.ravel(), j.ravel())), shape=(len(X) * c,) * 2)


def ground_springs(ndof: int, dofs: Sequence[int] | np.ndarray, stiffness: Any) -> sp.csr_matrix:
    """(ndof, ndof) springs between the degrees of freedom ``dofs`` and the ground; ``stiffness``: one or one for
    each."""
    d = np.asarray(dofs, np.int64)
    k = np.broadcast_to(np.asarray(stiffness, float), d.shape)
    if not (k >= 0.0).all():
        raise ValueError("a spring needs a stiffness >= 0")
    return sp.csr_matrix((k, (d, d)), shape=(ndof, ndof))


def lumped_mass(model: Any, rho: Any = 1.0) -> sp.csr_matrix:
    """Diagonal mass (free, free) of a grid or mesh model: the diagonal of each element matrix, scaled to the mass of
    the element (Hinton, Rock & Zienkiewicz)."""
    r = np.broadcast_to(np.asarray(rho, float), (model.n_elements,))
    grid = hasattr(model, "mgeom")
    d = np.broadcast_to(np.diag(model.ME) * model.mgeom, (model.n_elements, len(model.ME))) if grid else np.einsum(
        "eaa->ea", model.me)
    dim = model.domain.dim
    e = model.mgeom * np.ones(model.n_elements) if grid else model.me[:, ::dim, ::dim].sum((1, 2))
    w = d * (e / (d.sum(axis=1) / dim))[:, None] * r[:, None]
    n = np.bincount(model.edof.ravel(), weights=w.ravel(), minlength=model.domain.ndof)
    return sp.csr_matrix(sp.diags(n[model.free] + model.point_mass))


# ---------------------------------------------------------------------------------------------------- the analysis
@dataclass(frozen=True)
class ModalReport:
    """``eigenvalue`` λ = ω² (k,) with the bounds ``lower`` and ``upper``; exactly k eigenvalues lie below ``below``;
    ``negative`` of them are negative; ``groups`` of equal ones. ``modes`` (n, k): M-orthonormal, on all degrees of
    freedom. ``participation`` Γ (k, 3 or 6) for the unit translations and the unit rotations about the ``body``'s
    centre; ``total`` RᵀMR's diagonal, ``held``: what the supports carry of it directly."""

    eigenvalue: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    below: float
    negative: int
    groups: list[np.ndarray]
    modes: np.ndarray
    participation: np.ndarray
    total: np.ndarray
    held: np.ndarray
    share: np.ndarray
    body: BodyMotion

    @property
    def frequency(self) -> np.ndarray:
        """Natural frequencies in Hz (for units with the second); negative for a mode that has buckled."""
        return np.asarray(np.sign(self.eigenvalue) * np.sqrt(np.abs(self.eigenvalue)) / (2.0 * np.pi))

    @property
    def effective(self) -> np.ndarray:
        """Effective masses and moments of inertia Γ² (k, 3 or 6)."""
        return np.asarray(self.participation ** 2)

    @property
    def cumulative(self) -> np.ndarray:
        """Sum of the effective masses up to each mode over what all modes together can carry."""
        return np.asarray(np.cumsum(self.effective, axis=0) / np.maximum(self.total - self.held, 1e-300))

    def modes_for(self, share: float = 0.9) -> np.ndarray:
        """Number of modes (3 or 6,) that carry ``share`` of the mass in each direction, 0 where the computed ones do
        not."""
        on = self.cumulative >= share
        return np.where(on.any(axis=0), on.argmax(axis=0) + 1, 0)

    def table(self) -> list[dict[str, Any]]:
        """One record for each mode: frequency with bounds, effective shares, share of the structure that takes part."""
        t = np.maximum(self.total, 1e-300)
        f = np.sqrt(np.maximum(np.stack([self.lower, self.upper]), 0.0)) / (2.0 * np.pi)
        return [{"mode": i + 1, "frequency": float(self.frequency[i]), "frequency_bounds": f[:, i].tolist(),
                 "effective_share": (self.effective[i] / t).tolist(), "taking_part": float(self.share[i])}
                for i in range(self.eigenvalue.size)]


def modal_analysis(model: StructuralModel, k: int = 10, tol: float = 0.0) -> ModalReport:
    """The ``k`` lowest modes of a structure with their proof, their masses and the share of the structure that takes
    part (module notes); all modes of the last group are included. A free body gives its rigid motions as modes with
    λ = 0."""
    c = certified_modes(model.K, model.M, k, model.order, model.blocks, tol)
    full = model.on_all(c.Phi)
    body = BodyMotion(model.whole, model.nodes, model.per_node, None if model.groups is None else model.rigid)
    total = np.diag(body.A).copy()
    gamma = full.T @ body.MR
    a = model.on_free(body.MR)
    reach = np.array([_quadratic(model.M, a[:, i]) for i in range(a.shape[1])])
    at = model.places()
    w = np.asarray(model.whole @ model.rigid()[:, 0]).reshape(-1)[at[:, 0]]                # masses of the places
    e = (full[at] ** 2).sum(axis=1)
    share = (w @ e) ** 2 / np.maximum(w.sum() * (w @ e ** 2), 1e-300)
    return ModalReport(c.lam, c.lower, c.upper, c.below, c.negative, c.groups, full, gamma, total,
                       np.maximum(total - reach, 0.0), share, body)


def _quadratic(M: sp.csr_matrix, a: np.ndarray) -> float:
    """aᵀM⁻¹a, for a semidefinite M over the unknowns that have a mass."""
    d = M.diagonal()
    on = d > 1e-14 * d.max()
    A, b = M[on][:, on], a[on]
    x, info = spla.cg(A, b, rtol=1e-13, maxiter=2000, M=sp.diags(1.0 / d[on]))
    if info != 0:
        x = np.asarray(spla.spsolve(sp.csc_matrix(A), b))
    return float(b @ x)
