"""Responses of a design on a general mesh beside compliance and volume: failure indices, linear buckling, natural
frequencies, and any response of a load history (``docs/foundations/prereg/SC3_mesh_responses.md``).

Aggregation, relaxation, interpolation, mode tracking and reliability flags do not depend on the mesh and are those of
the grid: :mod:`~toporlogy.optimization.stress`, :mod:`~toporlogy.optimization.local`,
:mod:`~toporlogy.optimization.buckling`, :mod:`~toporlogy.optimization.dynamics`. This module adds what does:

* :class:`MeshFailureIndex`, a local field: any criterion of :mod:`~toporlogy.optimization.strength` at the points of a
  quadrature rule in every cell. One point (the centroid) for Q4 and H8 is what the grid does. In quadratic cells the
  stress varies inside the cell, and ``degree=2`` sees more of it than the centroid.
* :class:`MeshFatigueIndex`, the damage of a programme of load blocks (:mod:`~toporlogy.optimization.fatigue`) at the
  same points.
* :class:`MeshBuckling`, the operator behind :class:`~toporlogy.optimization.buckling.BucklingKS`; physics
  :class:`~toporlogy.optimization.mesh_study.MeshElasticity`.
* :class:`MeshModal`, the physics behind :class:`~toporlogy.optimization.dynamics.MinEigenvalueKS`,
  :class:`~toporlogy.optimization.dynamics.FrequencyMargin` and the others. It also solves statics, so that a compliance
  and a frequency can meet in one study.
* :class:`MeshHistory` and :class:`HistoryResponse`: a :class:`~toporlogy.fem.mesh.history.HistoryProblem` along a path
  as the physics. All its responses are differentiated in one reverse pass.

**Linear buckling is the bifurcation load of the undeformed, perfect, elastic structure.** The load a real structure
collapses at is lower, sometimes several times.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from typing import Any

import numpy as np
import scipy.sparse as sp
import torch

from toporlogy.core.material import Strength
from toporlogy.core.tensor import voigt_pairs
from toporlogy.fem.buckling import LinearBuckling, largest_inverse_factors
from toporlogy.fem.mechanisms import check_moduli
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.quadrature import nodal_rule, rule
from toporlogy.fem.modal import Modal, lowest_modes
from toporlogy.optimization.dynamics import LinearMass
from toporlogy.optimization.fatigue import FatigueBlocks
from toporlogy.optimization.history_adjoint import HistoryResponses, HistoryStep, HistoryView
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.strength import Criterion, expand_plane, make_criterion
from toporlogy.optimization.stress import RelaxedIndex

__all__ = ["HistoryResponse", "MeshBuckling", "MeshFailureIndex", "MeshFatigueIndex", "MeshHistory", "MeshModal",
           "stress_stiffness_degree"]


def _needs_mesh_elasticity(who: str, physics: Any) -> None:
    if not isinstance(physics, MeshElasticity):
        raise TypeError(f"{who} needs a MeshElasticity (solid or plane cells), got {type(physics).__name__}")


# ---------------------------------------------------------------------------------------------- stress
class MeshFailureIndex(RelaxedIndex):
    """Failure index of the solid material at the points of a rule of ``degree`` in every cell, relaxed with the density
    of the cell (:mod:`~toporlogy.optimization.stress`): values (cells · points, cases).

    ``D``: unit-modulus elasticity of the physics, (k, k) or (n_cells, k, k). ``szz_row``: plane strain in 2-D, the row
    of the unit-modulus stiffness that gives σzz (:func:`toporlogy.core.material.out_of_plane_row`); without it 2-D is
    plane stress. ``exclude``: cells left out (bool), for loaded points, supports and re-entrant corners, where the
    stress of the continuum is unbounded. ``degree``: of the rule whose points are looked at, or ``"nodes"``: the nodes
    of every cell, which lie on the outline, where a stress is largest. Other arguments as
    :class:`~toporlogy.optimization.stress.FailureIndex`."""

    name = "failure_index"

    def __init__(self, domain: MeshDomain, criterion: Criterion, D: Any, szz_row: Any = None,
                 degree: int | str = 1, E0: float | None = None, form: str = "ratio", q: float = 0.5,
                 penal: float = 3.0, exclude: Any = None, cases: Any = None) -> None:
        if not isinstance(domain, MeshDomain):
            raise TypeError(f"MeshFailureIndex needs a MeshDomain, got {type(domain).__name__}; a grid Domain has "
                            "toporlogy.optimization.stress.FailureIndex, a shell has no stress response")
        super().__init__(form, q, penal, E0, cases)
        mesh, k = domain.mesh, 3 if domain.dim == 2 else 6
        self.domain, self.criterion, self.meaning = domain, criterion, criterion.meaning
        self.D = np.asarray(D, float)
        if self.D.shape not in ((k, k), (mesh.n_cells, k, k)):
            raise ValueError(f"D must be {k} x {k} or ({mesh.n_cells}, {k}, {k}), got {self.D.shape}")
        if szz_row is not None and (domain.dim == 3 or np.shape(szz_row) != (3,)):
            raise ValueError("szz_row: (3,), for 2-D plane strain only")
        self.szz_row = None if szz_row is None else np.asarray(szz_row, float)
        out = np.zeros(mesh.n_cells, bool) if exclude is None else np.asarray(exclude, bool)
        if out.shape != (mesh.n_cells,):
            raise ValueError(f"exclude has shape {out.shape}, the mesh {mesh.n_cells} cells")
        self.cells = np.flatnonzero(~out)
        if not len(self.cells):
            raise ValueError("the stress field has no cell (everything excluded)")
        if criterion.per_element and len(np.asarray(criterion.R)) != mesh.n_cells:
            raise ValueError(f"the criterion has {len(np.asarray(criterion.R))} material frames, the mesh "
                             f"{mesh.n_cells} cells")
        places = nodal_rule(mesh.ref) if degree == "nodes" else rule(mesh.ref.cell, int(degree))
        g = kn.geometry(mesh.ref, mesh.cell_points(self.cells), places)
        self._dN, self._nodes = torch.as_tensor(g.dNdx), torch.as_tensor(mesh.cells[self.cells], dtype=torch.long)
        self.nq = g.dV.shape[1]
        self.elements = np.repeat(self.cells, self.nq)
        self._w = torch.as_tensor(g.dV.reshape(-1) / g.dV.mean())

    def stresses(self, ctx: EvalContext) -> torch.Tensor:
        """(cells · points · cases, 6) stress of the solid material, the cases one after the other at every point."""
        if ctx.U is None:
            raise ValueError(f"{type(self).__name__} needs U")
        U = ctx.U if self.cases is None else ctx.U[:, self.cases]
        dim, nc, E0 = self.domain.dim, U.shape[1], self._modulus(ctx)
        un = U.reshape(-1, dim, nc)[self._nodes]                                               # (m, nodes, dim, nc)
        H = torch.einsum("eqnj,enic->eqcij", self._dN.to(U.dtype), un).reshape(-1, dim, dim)
        eps = torch.stack([H[:, i, i] if i == j else H[:, i, j] + H[:, j, i] for i, j in voigt_pairs(dim)], dim=1)
        if self.D.ndim == 2:
            sig = E0 * eps @ torch.as_tensor(self.D, dtype=U.dtype).T
        else:
            own = torch.as_tensor(self.D[self.cells], dtype=U.dtype)
            e = eps.reshape(len(self.cells), -1, eps.shape[1])
            sig = E0 * torch.einsum("ekl,epl->epk", own, e).reshape(eps.shape)
        if dim == 2:
            sig = expand_plane(sig, None if self.szz_row is None else
                               E0 * eps @ torch.as_tensor(self.szz_row, dtype=U.dtype))
        return sig

    def solid_ratio(self, ctx: EvalContext) -> torch.Tensor:
        """Unrelaxed index of the solid material (cells · points, cases)."""
        sig = self.stresses(ctx)
        nc = sig.shape[0] // len(self.elements)
        if self.criterion.per_element:
            R = np.repeat(np.asarray(self.criterion.R)[self.cells], self.nq * nc, axis=0)
            return self.criterion.index(sig, R=R).reshape(-1, nc)
        return self.criterion.index(sig).reshape(-1, nc)

    def weights(self, ctx: EvalContext) -> torch.Tensor:
        """Volume of each point over the mean volume, repeated per load case."""
        n = (ctx.U.shape[1] if ctx.U is not None else 1) if self.cases is None else len(self.cases)
        return self._w.to(ctx.xphys.dtype)[:, None].expand(-1, n)


class MeshFatigueIndex(MeshFailureIndex):
    """Damage of a programme of load blocks as an index, D^{1/k}, at the points of a rule in every cell
    (:mod:`toporlogy.optimization.fatigue`): values (cells · points, 1). ``programme``: a
    :class:`~toporlogy.optimization.fatigue.FatigueBlocks`; other arguments as for :class:`MeshFailureIndex`."""

    name = "fatigue"

    def __init__(self, domain: MeshDomain, programme: FatigueBlocks, D: Any, **options: Any) -> None:
        super().__init__(domain, make_criterion("von_mises", Strength(programme.strength)), D, **options)
        self.programme, self.meaning = programme, Meaning("1", assumes=("miner", "proportional_blocks"))

    def solid_ratio(self, ctx: EvalContext) -> torch.Tensor:
        s = self.stresses(ctx)
        n = len(self.elements)
        return self.programme.index(s.reshape(n, s.shape[0] // n, s.shape[1]).permute(0, 2, 1))

    def weights(self, ctx: EvalContext) -> torch.Tensor:
        return self._w.to(ctx.xphys.dtype)[:, None]


# ---------------------------------------------------------------------------------------------- buckling
def stress_stiffness_degree(ref: Any) -> int:
    """Degree of ∇Nᵀ σ ∇N with σ = D B u on affine simplices and parallelograms."""
    return 3 * int(ref.degree) if ref.kind == "Q" else max(1, 3 * (int(ref.degree) - 1))


class MeshBuckling(LinearBuckling):
    """Stress stiffness, buckling modes and the pieces of their Rayleigh quotients on the mesh of a
    :class:`~toporlogy.optimization.mesh_study.MeshElasticity`; the interface of
    :class:`~toporlogy.fem.buckling.LinearBuckling`. ``degree``: quadrature (default exact on straight cells)."""

    def __init__(self, physics: MeshElasticity, degree: int | None = None) -> None:
        _needs_mesh_elasticity("MeshBuckling", physics)
        p = physics.problem
        self.model: Any = physics                                                              # not a grid model
        self.dim = p.mesh.dim
        g = kn.geometry(p.ref, p.mesh.cell_points(),
                        rule(p.ref.cell, stress_stiffness_degree(p.ref) if degree is None else int(degree)))
        self._dN, self._dV = g.dNdx, g.dV * (p.thickness if self.dim == 2 else 1.0)
        self._D = np.broadcast_to(p.D, (p.mesh.n_cells, *p.D.shape[-2:]))
        self._pairs = voigt_pairs(self.dim)

    def _blocks(self) -> list[slice]:
        ne, nq, nn, dim = self._dN.shape
        return kn.cell_blocks(ne, 8 * nq * len(self._pairs) * nn * dim)

    def element_stress(self, EG_active: np.ndarray, u: np.ndarray) -> np.ndarray:
        """Stress (ne, nq, k) at the points for the displacements ``u`` (ndof,) or (ne, nloc) and the stress moduli
        ``EG_active``."""
        ue = self._of_cells(u)
        out = np.empty((*self._dN.shape[:2], len(self._pairs)))
        for s in self._blocks():
            eps = np.einsum("eqkj,ej->eqk", kn.strain_matrix(self._dN[s]), ue[s])
            out[s] = np.einsum("ekl,eql->eqk", self._D[s], eps)
        return out * np.asarray(EG_active, float)[:, None, None]

    def element_matrices(self, EG_active: np.ndarray, u: np.ndarray) -> np.ndarray:
        """(ne, nloc, nloc) stress stiffness of every cell."""
        return kn.prestress_stiffness(self._dN, self.element_stress(EG_active, u), self._dV)

    def geometric_matrix(self, EG_active: np.ndarray, u: np.ndarray) -> sp.csr_matrix:
        fr = self.model.free
        K = self.model.problem.pattern.assemble(self.element_matrices(EG_active, u))[fr][:, fr]
        return ((K + K.T) * 0.5).tocsr()

    def modes(self, E_active: np.ndarray, EG_active: np.ndarray, u: np.ndarray, k: int = 6, tol: float = 1e-10,
              KG0: sp.spmatrix | None = None) -> tuple[np.ndarray, np.ndarray]:
        """The ``k`` largest μ = 1/λ (descending) and their modes (ndof, k), K-normalised; with ``KG0`` (stress
        stiffness of a fixed preload) (K + KG0)-normalised."""
        m = self.model
        K, fact = m.factorized(E_active)
        n = K.shape[0]
        if not 1 <= k < n - 1:
            raise ValueError(f"need 1 <= k < {n - 1} (free DOFs − 1), got {k}")
        if KG0 is not None:
            mu0 = largest_inverse_factors(K, sp.csr_matrix(KG0), lambda b: fact.solve(b).reshape(-1), 1, tol)[0][0]
            if mu0 >= 1.0:
                raise ValueError(f"the preload alone buckles (load factor 1/mu0 = {1 / mu0:.4g} <= 1)")
            K = (K + KG0).tocsr()
            fact = Factorization(K, "spd", order=m.problem.order, unknowns=m.free, min_size=m.problem.min_ordered)
        KG = self.geometric_matrix(EG_active, u)
        mu, Phi = largest_inverse_factors(K, KG, lambda b: fact.solve(b).reshape(-1), k, tol)
        full = np.zeros((m.problem.ndof, k))
        full[m.free] = Phi
        return mu, full

    def mode_forms(self, modes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """``C`` (ne, k, nloc) with φᵀ K_G φ = Σ_e E_G,e C[e, i]·u_e; ``kE`` (ne, k) with φᵀ K φ = Σ_e E_e kE[e, i]."""
        m = self.model
        pe = modes[m.edof]                                                                      # (ne, nloc, k)
        ne, _, nn, dim = self._dN.shape
        C = np.empty((ne, modes.shape[1], nn * dim))
        for s in self._blocks():
            H = np.einsum("eqni,enck->eqick", self._dN[s], pe[s].reshape(-1, nn, dim, modes.shape[1]))
            mv = np.stack([np.einsum("eqck,eqck->eqk", H[:, :, i], H[:, :, j]) * (1.0 if i == j else 2.0)
                           for i, j in self._pairs], axis=2)                                    # (m, nq, voigt, k)
            DB = np.einsum("evw,eqwl->eqvl", self._D[s], kn.strain_matrix(self._dN[s]))
            C[s] = np.einsum("eq,eqvk,eqvl->ekl", self._dV[s], mv, DB, optimize=True)
        return C, np.einsum("eak,eab,ebk->ek", pe, m.ke, pe, optimize=True)


# ---------------------------------------------------------------------------------------------- frequencies
class MeshModal(Modal):
    """Natural frequencies on a mesh: K φ = λ M φ with the stiffness of ``elastic`` and a consistent mass. ``mass``:
    module x̄ → density per cell (default :class:`~toporlogy.optimization.dynamics.LinearMass`, ρ₀ = 1). ``sigma``:
    shift, below λ₁; negative for a structure without supports. Other arguments as
    :class:`~toporlogy.fem.modal.Modal`. ``solve`` is the static solution of ``elastic``."""

    def __init__(self, elastic: MeshElasticity, mass: Any = None, n_modes: int = 6, sigma: float = 0.0,
                 tol: float = 0.0, cluster_tol: float = 1e-3, repeated: str = "warn") -> None:
        _needs_mesh_elasticity("MeshModal", elastic)
        if repeated not in ("warn", "raise", "ignore"):
            raise ValueError("repeated: warn | raise | ignore")
        if n_modes < 1:
            raise ValueError("n_modes ≥ 1 is required")
        p = elastic.problem
        domain: Any = elastic.domain
        self.elastic: Any = elastic
        self.domain, self.mass = domain, LinearMass(domain) if mass is None else mass
        self.n_modes, self.sigma, self.tol = int(n_modes), float(sigma), float(tol)
        self.cluster_tol, self.repeated = float(cluster_tol), repeated
        self.elements, self.edof, self.free = elastic.elements, elastic.edof, elastic.free
        g = kn.geometry(p.ref, p.mesh.cell_points(), rule(p.ref.cell, 2 * p.ref.degree))
        self.me = kn.mass(g, 1.0, p.ncomp, p.thickness)                                         # unit density, per cell
        self.point_mass = np.zeros(len(self.free))
        self.last_lambda, self.last_modes = np.zeros(0), np.zeros((p.ndof, 0))
        self.last_clusters = []
        self.n_eigen_solves = 0
        self.solve, self.linear_buckling = elastic.solve, elastic.linear_buckling

    def add_point_mass(self, nodes: Sequence[int], mass: float, directions: Sequence[int] | None = None) -> None:
        d = np.arange(self.domain.dim) if directions is None else np.asarray(directions, np.int64)
        dofs = (self.domain.dim * np.asarray(nodes, np.int64).reshape(-1, 1) + d).ravel()
        at = np.searchsorted(self.free, dofs)
        ok = (at < len(self.free)) & (self.free[np.minimum(at, len(self.free) - 1)] == dofs)
        np.add.at(self.point_mass, at[ok], float(mass))

    def _reduced(self, Ke: np.ndarray) -> sp.csr_matrix:
        fr = self.free
        return self.elastic.problem.pattern.assemble(Ke)[fr][:, fr].tocsr()

    def stiffness(self, E_active: np.ndarray) -> sp.csr_matrix:
        return self._reduced(np.asarray(E_active, float)[:, None, None] * self.elastic.ke)

    def mass_matrix(self, rho_active: np.ndarray) -> sp.csr_matrix:
        M = self._reduced(np.asarray(rho_active, float)[:, None, None] * self.me)
        return (M + sp.diags(self.point_mass)).tocsr() if self.point_mass.any() else M

    def _mass_forces(self, rho: np.ndarray, ve: np.ndarray) -> np.ndarray:
        return np.asarray(rho[:, None] * np.einsum("eab,eb->ea", self.me, ve))

    def solve_numpy(self, E_active: np.ndarray, rho_active: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
        if not 1 <= k < self.n_free:
            raise ValueError(f"k must lie in [1, {self.n_free - 1}]")
        E = check_moduli(E_active, self.n_elements)
        rho = check_moduli(rho_active, self.n_elements, "density", allow_zero=True)
        p, M = self.elastic.problem, self.mass_matrix(rho)
        if self.sigma == 0.0:
            K, fact = self.elastic.factorized(E)                                           # shared with the statics
        else:
            K = self.stiffness(E)
            kind = "spd" if self.sigma < 0.0 else "general"
            fact = Factorization((K - self.sigma * M).tocsr(), kind, order=p.order, unknowns=self.free,
                                 min_size=p.min_ordered)
        self.n_eigen_solves += 1
        return lowest_modes(K, M, lambda b: fact.solve(b).reshape(-1), k, self.sigma, self.tol)

    def static(self, E_active: np.ndarray, b: np.ndarray) -> np.ndarray:
        return np.asarray(self.elastic.factorized(np.asarray(E_active, float))[1].solve(b)).reshape(np.shape(b))

    def element_modal_energies(self, modes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        pe = modes[self.edof]
        kq, mq = (np.einsum("eak,eab,ebk->ek", pe, A, pe, optimize=True) for A in (self.elastic.ke, self.me))
        return kq, mq


# ---------------------------------------------------------------------------------------------- load histories
class MeshHistory:
    """A load history as the physics of a study: the cells of ``problem`` scaled by E_e / ``E0``, where E is the
    study's interpolation of the density. Moduli, strengths and viscosities of a cell are scaled alike
    (:class:`~toporlogy.fem.mesh.history.HistoryProblem`), so a grey cell yields at the strain of the solid.

    ``responses``: name → function of a :class:`~toporlogy.optimization.history_adjoint.HistoryView`;
    :class:`HistoryResponse` picks one by its name. Values and gradients of all of them come from one forward run and
    one reverse pass per design. A design whose path cannot be solved raises ``StepRejected``: the step sizes are part
    of the problem and are not changed here."""

    name = "mesh_history"
    assumes = ("at_rest_on_the_path",)

    def __init__(self, domain: MeshDomain, problem: HistoryProblem, path: Sequence[HistoryStep],
                 responses: Mapping[str, Callable[[HistoryView], torch.Tensor]], E0: float = 1.0,
                 **options: Any) -> None:
        if problem.mesh is not domain.mesh:
            raise ValueError("the history problem and the design domain must share one mesh")
        if not responses:
            raise ValueError("no response was given")
        self.domain, self.elements, self.E0 = domain, domain.active_elements, float(E0)
        self.names = tuple(responses)
        self.responses = HistoryResponses(problem, path, list(responses.values()), **options)

    def values(self, ctx: EvalContext) -> dict[str, torch.Tensor]:
        """All responses of the design of ``ctx``, computed once."""
        if "history" not in ctx.extra:
            v = self.responses(ctx.E.reshape(-1) / self.E0)
            ctx.extra["history"] = dict(zip(self.names, v.unbind(), strict=True))
        out: dict[str, torch.Tensor] = ctx.extra["history"]
        return out


class HistoryResponse(Response):
    """The response ``name`` of a :class:`MeshHistory`. ``meaning``: what it is, if that is known; by itself it has
    kinks where a point begins to yield or to soften inside a step."""

    needs = frozenset({"history"})
    meaning = Meaning("", "kinks", "where a point begins to yield, to unload or to soften")

    def __init__(self, name: str, meaning: Meaning | None = None) -> None:
        self.name = name
        if meaning is not None:
            self.meaning = meaning

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if not isinstance(ctx.physics, MeshHistory):
            raise TypeError("HistoryResponse needs a MeshHistory physics")
        if self.name not in ctx.physics.names:
            raise ValueError(f"{self.name!r} is not one of the responses {ctx.physics.names}")
        return ctx.physics.values(ctx)[self.name]
