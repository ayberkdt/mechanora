"""The iterative solver for the unknowns of a mesh: what :mod:`toporlogy.solvers.amg` cannot know from the matrix.

It needs the motions without strain (rigid motions of the whole model, reference points included) and, for quadratic
cells, the interpolation from the same mesh with linear cells: a node on an edge is the mean of the two ends. Unknowns
that are held or that follow others from a tie are not in the matrix any more. A node beside one that follows others is
kept as a coarse node of its own, because the mean of the ends would miss what the other end does."""
from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, lobpcg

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

__all__ = ["linear_level", "modes_with_multigrid", "solve_with_multigrid", "solve_without_matrix"]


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
    return SmoothedAggregation(padded(K, masters, len(modes), mesh.dim), B, mesh.dim, first=first, points=X,
                               degree=degree)


def solve_with_multigrid(mesh: Mesh, K: sp.csr_matrix, F: np.ndarray, masters: np.ndarray, follow: np.ndarray,
                         modes: np.ndarray, rtol: float = 1e-10, degree: int = 2, max_iterations: int = 400
                         ) -> tuple[np.ndarray, IterationReport]:
    """Solve K z = F for the unknowns ``masters`` of the model (their numbers in the full vector, ascending); ``follow``
    (n,) unknowns that follow others; ``modes`` (n, m) motions without strain in the full numbering."""
    M = _preconditioner(mesh, K, masters, follow, modes, degree)
    f = np.zeros((M.sizes[0], F.shape[1]))
    f[masters] = F
    z, report = conjugate_gradients(M.levels[0].A, f, M, rtol, max_iterations)
    return z[masters], report


def solve_without_matrix(mesh: Mesh, K: CellStiffness, T: sp.csr_matrix, F: np.ndarray, masters: np.ndarray,
                         follow: np.ndarray, modes: np.ndarray, rtol: float = 1e-10, degree: int = 2,
                         max_iterations: int = 400) -> tuple[np.ndarray, IterationReport]:
    """:func:`solve_with_multigrid` for Tᵀ K T z = F with products cell by cell instead of the matrix
    (:mod:`toporlogy.fem.mesh.matrix_free`): the same iteration, with a few per cent of the memory for the finest
    level."""
    keep, slaves, B, X = _padded_model(mesh, masters, follow, modes)
    first = linear_level(mesh, keep, slaves)
    A = CellLevel(K, T, masters, slaves, first)
    M = SmoothedAggregation(A, B, mesh.dim, first=first, points=X, degree=degree)
    M.setup_s += A.setup_s
    f = np.zeros((A.n, F.shape[1]))
    f[masters] = F
    z, report = conjugate_gradients(A, f, M, rtol, max_iterations)
    return z[masters], report


@cite("knyazev_2001", note="locally optimal block preconditioned conjugate gradients, SciPy's implementation")
def modes_with_multigrid(mesh: Mesh, K: sp.csr_matrix, M: sp.csr_matrix, masters: np.ndarray, follow: np.ndarray,
                         modes: np.ndarray, n: int, shift: float = 0.0, rtol: float = 1e-9, rounds: int = 20
                         ) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """The ``n`` lowest pairs of K φ = λ M φ without a factorisation of K: (λ, φ with φᵀ M φ = 1, report). ``shift`` > 0
    makes K + shift M definite where a body can move freely.

    The error of an eigenvalue is estimated by r · C r / λ, r = K φ − λ M φ and C the multigrid cycle (nearly K⁻¹); the
    iteration ends when it is below ``rtol`` for all. A few more vectors than wanted are kept, for speed and because
    the last ones settle late."""
    A = sp.csr_matrix(K + shift * M) if shift else K
    cycle = _preconditioner(mesh, A, masters, follow, modes, 2)
    size = cycle.sizes[0]

    def precondition(r: np.ndarray) -> np.ndarray:
        R = np.zeros((size, 1 if r.ndim == 1 else r.shape[1]))
        R[masters] = r.reshape(len(masters), -1)
        return np.asarray(cycle(R)[masters]).reshape(r.shape)
    C = LinearOperator(A.shape, matvec=precondition, matmat=precondition, dtype=float)
    q = min(n + max(4, n // 2), len(masters) // 4)
    X = precondition(np.asarray(M @ np.random.default_rng(0).normal(size=(len(masters), q))))
    error = np.full(n, np.inf)
    for turn in range(1, rounds + 1):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                                          # it warns when it is not done yet
            lam, X = lobpcg(A, X, B=M, M=C, largest=False, tol=0.0, maxiter=8)[:2]
        order = np.argsort(lam)
        lam, X = lam[order], X[:, order]
        r = np.asarray(A @ X[:, :n] - (M @ X[:, :n]) * lam[:n])
        error = np.abs(np.einsum("ij,ij->j", r, precondition(r))) / np.maximum(np.abs(lam[:n]), 1e-300)
        if not np.isfinite(error).all():
            break
        if error.max() <= rtol:
            return lam[:n] - shift, X[:, :n], {"method": "iterative", "iterations": 8 * turn, "error": error}
    raise IterationError(f"the natural frequencies did not settle in {8 * rounds} iterations (error {error.max():.1e}, "
                         f"wanted {rtol:.0e}); use method='direct'")
