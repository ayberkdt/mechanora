"""The iterative solver for the unknowns of a mesh: what :mod:`toporlogy.solvers.amg` cannot know from the matrix.

It needs the motions without strain (rigid motions of the whole model, reference points included) and, for quadratic
cells, the interpolation from the same mesh with linear cells: a node on an edge is the mean of the two ends. Unknowns
that are held or that follow others from a tie are not in the matrix any more. A node beside one that follows others is
kept as a coarse node of its own, because the mean of the ends would miss what the other end does."""
from __future__ import annotations

from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.mesh.matrix_free import CellLevel, CellStiffness
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.references import cite
from toporlogy.solvers.amg import (
    IterationError,
    IterationReport,
    SmoothedAggregation,
    conjugate_gradients,
    padded,
)

__all__ = ["MeshMultigrid", "linear_level", "modes_with_multigrid", "solve_with_multigrid", "solve_without_matrix"]


def linear_level(mesh: Mesh, keep: np.ndarray, follow: np.ndarray) -> Any:
    """Prolongation (blocks of ``mesh.dim``) from the vertices to all nodes; ``keep`` and ``follow`` (n,): unknowns in
    the matrix, unknowns that follow others. Unknowns after those of the mesh are kept as they are."""
    dim, nv = mesh.dim, mesh.ref.n_vertices
    n = len(keep) // dim
    W = mesh.ref.vertex_weights()
    row, col, w = [], [], []
    known = np.zeros(n, bool)                                                # an edge has another number in each cell
    for a in range(nv, mesh.ref.n_nodes):
        node, first = np.unique(mesh.cells[:, a], return_index=True)
        node, first = node[~known[node]], first[~known[node]]
        known[node] = True
        for v in np.flatnonzero(W[a] > 1e-12):
            row.append(node)
            col.append(mesh.cells[first, v])
            w.append(np.full(len(node), W[a, v]))
    r, c, x = np.concatenate(row), np.concatenate(col), np.concatenate(w)
    # nodes that stay: vertices, reference points, nodes beside one that follows, nodes of no cell
    own = np.ones(n, bool)
    own[r] = False
    own[mesh.cells[:, :nv]] = True
    own[r[follow.reshape(n, dim).any(axis=1)[c]]] = True
    use = ~own[r]
    r, c, x = np.concatenate([r[use], np.flatnonzero(own)]), np.concatenate([c[use], np.flatnonzero(own)]), \
        np.concatenate([x[use], np.ones(own.sum())])
    number = np.cumsum(own) - 1
    G = sp.csr_matrix((np.arange(len(r)) + 1, (r, number[c])), shape=(n, int(own.sum())))
    k = keep.reshape(n, dim)
    data = np.zeros((len(r), dim, dim))
    data[:, np.arange(dim), np.arange(dim)] = x[:, None] * (k[r] & k[c])
    return sp.bsr_matrix((data[G.data - 1], G.indices, G.indptr), shape=(n * dim, G.shape[1] * dim))


def _padded_model(mesh: Mesh, masters: np.ndarray, follow: np.ndarray, modes: np.ndarray
                  ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """For whole nodes: which unknowns are in the matrix, which follow others, the motions and the places."""
    n, dim = len(modes), mesh.dim
    N = -(-n // dim) * dim
    keep, slaves = np.zeros(N, bool), np.zeros(N, bool)
    keep[masters] = True
    slaves[:n] = follow
    B, X = np.zeros((N, modes.shape[1])), np.zeros((N // dim, dim))
    B[masters] = modes[masters]
    X[:mesh.n_nodes] = mesh.points
    return keep, slaves, B, X


def _preconditioner(mesh: Mesh, K: sp.csr_matrix, masters: np.ndarray, follow: np.ndarray, modes: np.ndarray,
                    degree: int) -> SmoothedAggregation:
    """The multigrid cycle for the matrix of the unknowns ``masters``, padded to whole nodes."""
    keep, slaves, B, X = _padded_model(mesh, masters, follow, modes)
    first = linear_level(mesh, keep, slaves) if mesh.ref.degree > 1 else None
    A = padded(K, masters, len(modes), mesh.dim)
    del K                                                  # a gigabyte for a million unknowns, if nobody else has it
    return SmoothedAggregation(A, B, mesh.dim, first=first, points=X, degree=degree)


class MeshMultigrid:
    """Conjugate gradients with the multigrid cycle for the unknowns ``masters`` of a model (their numbers in the full
    vector, ascending), set up once and used for any number of loads. ``K``: the matrix of these unknowns, or with ``T``
    (u = T z) the stiffness of the cells without a matrix (:mod:`toporlogy.fem.mesh.matrix_free`): the same iteration,
    with a few per cent of the memory for the finest level. ``follow`` (n,): unknowns that follow others; ``modes``
    (n, m): motions without strain in the full numbering."""

    def __init__(self, mesh: Mesh, K: sp.csr_matrix | CellStiffness, masters: np.ndarray, follow: np.ndarray,
                 modes: np.ndarray, T: sp.csr_matrix | None = None, degree: int = 2) -> None:
        self.masters = masters
        if T is None:
            kept = [sp.csr_matrix(K)]
            del K
            self.cycle = _preconditioner(mesh, kept.pop(), masters, follow, modes, degree)
            self.A, self.n = self.cycle.levels[0].A, self.cycle.sizes[0]
            return
        assert isinstance(K, CellStiffness)
        keep, slaves, B, X = _padded_model(mesh, masters, follow, modes)
        first = linear_level(mesh, keep, slaves)
        self.A = CellLevel(K, T, masters, slaves, first)
        self.cycle = SmoothedAggregation(self.A, B, mesh.dim, first=first, points=X, degree=degree)
        self.cycle.setup_s += self.A.setup_s
        self.n = self.A.n

    @property
    def setup_s(self) -> float:
        """Seconds that the levels took."""
        return self.cycle.setup_s

    def solve(self, F: np.ndarray, rtol: float = 1e-10, max_iterations: int = 400, start: np.ndarray | None = None
              ) -> tuple[np.ndarray, IterationReport]:
        """z with K z = F (n, k) up to a relative error of about ``rtol`` in the energy norm. ``start``: a solution for
        nearly the same load; the error is measured against the whole solution all the same."""
        f = np.zeros((self.n, F.shape[1]))
        f[self.masters] = F
        if start is None:
            z, report = conjugate_gradients(self.A, f, self.cycle, rtol, max_iterations)
            return z[self.masters], report
        x = np.zeros_like(f)
        x[self.masters] = start
        r = f - self.A @ x
        whole, rest = (np.einsum("ij,ij->j", v, self.cycle(v)) for v in (f, r))
        near = float(np.sqrt((rest / np.maximum(whole, 1e-300)).max(initial=0.0)))
        if near <= rtol:
            off = np.linalg.norm(r, axis=0) / np.maximum(np.linalg.norm(f, axis=0), 1e-300)
            return start.copy(), IterationReport(0, float(off.max(initial=0.0)), [near], list(self.cycle.sizes))
        d, report = conjugate_gradients(self.A, r, self.cycle, rtol / near, max_iterations)
        x += d
        off = np.linalg.norm(f - self.A @ x, axis=0) / np.maximum(np.linalg.norm(f, axis=0), 1e-300)
        report.residual = float(off.max(initial=0.0))
        return x[self.masters], report


def solve_with_multigrid(mesh: Mesh, K: sp.csr_matrix, F: np.ndarray, masters: np.ndarray, follow: np.ndarray,
                         modes: np.ndarray, rtol: float = 1e-10, degree: int = 2, max_iterations: int = 400
                         ) -> tuple[np.ndarray, IterationReport]:
    """Solve K z = F once (:class:`MeshMultigrid`)."""
    return MeshMultigrid(mesh, K, masters, follow, modes, degree=degree).solve(F, rtol, max_iterations)


def solve_without_matrix(mesh: Mesh, K: CellStiffness, T: sp.csr_matrix, F: np.ndarray, masters: np.ndarray,
                         follow: np.ndarray, modes: np.ndarray, rtol: float = 1e-10, degree: int = 2,
                         max_iterations: int = 400) -> tuple[np.ndarray, IterationReport]:
    """:func:`solve_with_multigrid` for Tᵀ K T z = F with products cell by cell instead of the matrix."""
    return MeshMultigrid(mesh, K, masters, follow, modes, T, degree).solve(F, rtol, max_iterations)


def _orthonormal(W: np.ndarray, M: Any, V: np.ndarray, MV: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The part of the columns ``W`` that is new beside ``V`` (Vᵀ M V = 1) with Wᵀ M W = 1, and M W."""
    for _ in range(2):                                                                      # twice is enough
        W = W - V @ (MV.T @ W)
        size = np.sqrt(np.maximum(np.einsum("ij,ij->j", W, np.asarray(M @ W)), 0.0))
        W = W[:, size > 0.0] / size[size > 0.0]
        if not W.shape[1]:
            break
        g, S = np.linalg.eigh(W.T @ np.asarray(M @ W))
        W = W @ (S[:, g > 1e-14 * g[-1]] / np.sqrt(g[g > 1e-14 * g[-1]]))
    return W, np.asarray(M @ W)


@cite("knyazev_2001", note="the preconditioned residual as new direction; here the whole subspace is kept up to a size "
                           "and not three blocks of it, because that form stopped at an error of 1e-7 to 1e-4")
def modes_with_multigrid(mesh: Mesh, K: sp.csr_matrix, M: sp.csr_matrix, masters: np.ndarray, follow: np.ndarray,
                         modes: np.ndarray, n: int, shift: float = 0.0, rtol: float = 1e-9, rounds: int = 20
                         ) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """The ``n`` lowest pairs of K φ = λ M φ without a factorisation of K: (λ, φ with φᵀ M φ = 1, report). ``shift`` > 0
    makes K + shift M definite where a body can move freely.

    Rayleigh-Ritz in a subspace that grows by the residuals after one multigrid cycle (block Davidson), M-orthonormal
    throughout; when it has 8 blocks it starts again from its 3 lowest. The error of an eigenvalue is estimated by
    r · C r / λ, r = K φ − λ M φ and C the multigrid cycle (nearly K⁻¹); the iteration ends when it is below ``rtol``
    for all, or after 8 ``rounds`` steps. A few more vectors than wanted are kept, for speed and because the last ones
    settle late."""
    A = sp.csr_matrix(K + shift * M) if shift else K
    cycle = _preconditioner(mesh, A, masters, follow, modes, 2)
    size = cycle.sizes[0]

    def precondition(r: np.ndarray) -> np.ndarray:
        R = np.zeros((size, r.shape[1]))
        R[masters] = r
        return np.asarray(cycle(R)[masters])
    m = len(masters)
    q = max(n, min(n + max(4, n // 2), m // 4))
    none = np.zeros((m, 0))
    V, MV = _orthonormal(precondition(np.asarray(M @ np.random.default_rng(0).normal(size=(m, q)))), M, none, none)
    AV = np.asarray(A @ V)
    H = V.T @ AV
    error = np.full(n, np.inf)
    for step in range(1, 8 * rounds + 1):
        lam, S = np.linalg.eigh(0.5 * (H + H.T))
        S = S[:, :q]
        r = AV @ S - (MV @ S) * lam[:S.shape[1]]
        W = precondition(r)
        error = np.abs(np.einsum("ij,ij->j", r, W))[:n] / np.maximum(np.abs(lam[:n]), 1e-300)
        if not np.isfinite(error).all():
            break
        if len(error) == n and error.max() <= rtol:
            return lam[:n] - shift, V @ S[:, :n], {"method": "iterative", "iterations": step, "error": error}
        if V.shape[1] + q > min(8 * q, m):
            lam, S = np.linalg.eigh(0.5 * (H + H.T))
            S = S[:, :3 * q]
            V, MV, AV, H = V @ S, MV @ S, AV @ S, np.diag(lam[:S.shape[1]])
        W, MW = _orthonormal(W, M, V, MV)
        if not W.shape[1]:
            break
        AW = np.asarray(A @ W)
        mixed = V.T @ AW
        H = np.block([[H, mixed], [mixed.T, W.T @ AW]])
        V, MV, AV = np.hstack([V, W]), np.hstack([MV, MW]), np.hstack([AV, AW])
    raise IterationError(f"the natural frequencies did not settle in {8 * rounds} steps (error {error.max():.1e}, "
                         f"wanted {rtol:.0e}); use method='direct'")
