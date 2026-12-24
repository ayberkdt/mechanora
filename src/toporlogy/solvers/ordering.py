"""Fill-reducing elimination order for matrices on a regular node grid: geometric nested dissection.

The SPD systems of :mod:`toporlogy.fem` live on the node grid of a :class:`~toporlogy.Domain`. Nested dissection
(George 1973) splits the node box along its longest axis by one plane of nodes (the separator), orders both halves
recursively and the separator last; a box with at most ``leaf`` nodes (or less than three nodes along its longest
axis) keeps its C order. On a grid the separators are known exactly, so no graph partitioner is needed.

Measured on this repository's grids against SuperLU's ``MMD_AT_PLUS_A`` (the previous order;
``docs/olcumler/cozucu_siralama.md``): fill 24.3 → 18.0 and factorisation 2.1x faster at 52 920 DOF (3-D), 2.5x at
241 200 DOF (2-D); compliance unchanged to 2e-14. :class:`~toporlogy.solvers.DirectSolver` uses the order with
diagonal pivots (``SymmetricMode``, ``diag_pivot_thresh = 0``), i.e. as a symmetric elimination order, which is
stable for SPD matrices only: callers set it for stiffness and conductivity matrices, not for K − σM or tangents.

General meshes have no separators known in advance. :func:`mesh_dissection` cuts at a median coordinate and takes as
separator the nodes on one side of the cut that the matrix couples with the other side, so any coupling the matrix
holds (interface elements, tied nodes, high-order edges) is respected. :class:`MeshOrder` keeps the order, the blocks
and the index maps of a system as long as the unknowns and the sparsity pattern stay the same, compared entry by
entry, never by size (``docs/foundations/prereg/SE2_mesh_factorization.md``).
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.references import cite

__all__ = ["LEAF_NODES", "nested_dissection_nodes", "nested_dissection_dofs", "nested_dissection_blocks",
           "mesh_dissection", "OrderedPattern", "MeshOrder"]

LEAF_NODES = 64
"""Boxes with at most this many nodes are not split further (16, 64 and 256 measured; 64 the fastest, 2-D and 3-D)."""


@cite("george_1973")
def nested_dissection_nodes(node_shape: Sequence[int], leaf: int = LEAF_NODES) -> np.ndarray:
    """Permutation of the C-order node numbers of a grid with ``node_shape`` nodes per axis (every node once)."""
    return np.concatenate(_parts(node_shape, leaf))


def _parts(node_shape: Sequence[int], leaf: int) -> list[np.ndarray]:
    """The nested dissection as its parts in elimination order: leaf boxes and separator planes (node numbers)."""
    dims = tuple(int(n) for n in node_shape)
    if not dims or min(dims) < 1:
        raise ValueError(f"node_shape must be positive, got {node_shape}")
    if leaf < 1:
        raise ValueError("leaf >= 1 is required")
    strides = np.array([int(np.prod(dims[i + 1:], dtype=np.int64)) for i in range(len(dims))], dtype=np.int64)
    parts: list[np.ndarray] = []

    def box(lo: list[int], hi: list[int]) -> np.ndarray:
        grids = np.meshgrid(*[np.arange(a, b, dtype=np.int64) for a, b in zip(lo, hi, strict=True)], indexing="ij")
        return np.asarray(sum(g.ravel() * s for g, s in zip(grids, strides, strict=True)), dtype=np.int64)

    stack: list[tuple[list[int], list[int], bool]] = [(list([0] * len(dims)), list(dims), False)]
    # explicit stack (post-order: part 1, part 2, separator) so deep grids cannot hit the recursion limit
    while stack:
        lo, hi, emit = stack.pop()
        if emit:
            parts.append(box(lo, hi))
            continue
        ext = [b - a for a, b in zip(lo, hi, strict=True)]
        if min(ext) <= 0:
            continue
        a = int(np.argmax(ext))
        if int(np.prod(ext)) <= leaf or ext[a] < 3:
            parts.append(box(lo, hi))
            continue
        mid = (lo[a] + hi[a]) // 2
        hi1, lo2, los, his = list(hi), list(lo), list(lo), list(hi)
        hi1[a], lo2[a], los[a], his[a] = mid, mid + 1, mid, mid + 1
        stack.append((los, his, True))      # popped last: the separator comes after both halves
        stack.append((lo2, hi, False))
        stack.append((lo, hi1, False))
    return parts


def nested_dissection_dofs(node_shape: Sequence[int], dofs_per_node: int, free: np.ndarray,
                           leaf: int = LEAF_NODES) -> np.ndarray:
    """Order of the reduced (free-DOF) system: ``perm[k]`` = index into ``free`` of the k-th unknown eliminated.

    DOF numbering as :class:`~toporlogy.Domain`: DOF ``dofs_per_node · node + d``; the DOFs of one node stay together.
    """
    return nested_dissection_blocks(node_shape, dofs_per_node, free, leaf)[0]


def nested_dissection_blocks(node_shape: Sequence[int], dofs_per_node: int, free: np.ndarray,
                             leaf: int = LEAF_NODES) -> tuple[np.ndarray, np.ndarray]:
    """:func:`nested_dissection_dofs` and the number of unknowns of each part (leaf box or separator plane) in that
    order: consecutive groups, the dense blocks of :class:`~toporlogy.solvers.supernodal.SupernodalCholesky`. A part
    without free DOFs has size 0."""
    free = np.asarray(free, np.int64)
    parts = _parts(node_shape, leaf)
    nodes = np.concatenate(parts)
    dofs = (dofs_per_node * nodes[:, None] + np.arange(dofs_per_node, dtype=np.int64)[None, :]).ravel()
    n_total = int(np.prod([int(n) for n in node_shape], dtype=np.int64)) * dofs_per_node
    if free.size and (free.min() < 0 or free.max() >= n_total):
        raise ValueError("free DOF outside the node grid")
    pos = np.full(n_total, -1, np.int64)
    pos[free] = np.arange(len(free), dtype=np.int64)
    p = pos[dofs]
    keep = p >= 0
    part_of = np.repeat(np.arange(len(parts)), [dofs_per_node * len(q) for q in parts])
    sizes = np.bincount(part_of[keep], minlength=len(parts)).astype(np.int64)
    return p[keep], sizes


# ------------------------------------------------------------------------------------------------- general meshes
def _cut(c: np.ndarray) -> np.ndarray | None:
    """Upper side of the cut between two distinct values of ``c`` that divides the nodes most evenly, None when all
    values are equal."""
    v, count = np.unique(c, return_counts=True)
    if len(v) < 2:
        return None
    below = np.cumsum(count)[:-1]
    return c > v[int(np.argmin(np.abs(below - 0.5 * len(c))))]


@cite("george_1973")
def mesh_dissection(points: np.ndarray, graph: sp.csr_matrix, leaf: int = LEAF_NODES) -> list[np.ndarray]:
    """Nested dissection of the nodes ``points`` (n, dim) with the couplings ``graph`` (n, n; symmetric pattern): the
    parts in elimination order, every node once. A part is a leaf of at most ``leaf`` nodes or a separator. The cut
    is made along the axes at least half as long as the longest one; of the two possible separators per axis (the
    coupled nodes below or above the cut) the one with the smallest size times (1 + imbalance of the rest) is taken."""
    X = np.asarray(points, float)
    n = len(X)
    if X.ndim != 2 or graph.shape != (n, n):
        raise ValueError(f"points (n, dim) and graph (n, n) with the same n, got {X.shape} and {graph.shape}")
    if leaf < 1:
        raise ValueError("leaf >= 1 is required")
    G = sp.csr_matrix((np.ones(graph.nnz, np.int32), graph.indices, graph.indptr), shape=graph.shape)
    mark = np.zeros(n, np.int32)
    parts: list[np.ndarray] = []
    stack: list[tuple[np.ndarray, bool]] = [(np.arange(n, dtype=np.int64), False)]
    while stack:
        s, whole = stack.pop()
        if whole or len(s) <= leaf:
            if len(s):
                parts.append(s)
            continue
        ext = np.ptp(X[s], axis=0)
        best: tuple[float, np.ndarray, np.ndarray, np.ndarray] | None = None
        for a in np.flatnonzero(ext >= 0.5 * ext.max()):
            up = _cut(X[s, a])
            if up is None:
                continue
            lo, hi = s[~up], s[up]
            for near, far in ((lo, hi), (hi, lo)):
                mark[far] = 1
                touch = np.asarray(G[near] @ mark).ravel() > 0
                mark[far] = 0
                rest = near[~touch]
                cost = touch.sum() * (1.0 + abs(len(rest) - len(far)) / max(1, len(rest) + len(far)))
                if best is None or cost < best[0]:
                    best = (float(cost), rest, far, near[touch])
        if best is None:                                            # all nodes at one place
            parts.append(s)
            continue
        stack += [(best[3], True), (best[2], False), (best[1], False)]
    return parts


class OrderedPattern:
    """Order, blocks and index maps of one square system: ``unknowns`` (n,) are the global numbers of its rows, the
    pattern is that of the CSR matrix ``A``. ``mirror`` maps the data of A to those of Aᵀ, ``upper`` selects the upper
    triangle; both need a pattern that is symmetric (``symmetric``), as every finite-element pattern is. The dense
    factorisations of :mod:`toporlogy.solvers.supernodal` put their analysis into ``analysis``."""

    def __init__(self, A: sp.csr_matrix, unknowns: np.ndarray, groups: list[np.ndarray]) -> None:
        n = A.shape[0]
        self.n = n
        self.unknowns = np.array(unknowns, np.int64)
        self.indptr, self.indices = A.indptr.copy(), A.indices.copy()
        self.order = np.concatenate(groups) if groups else np.zeros(0, np.int64)
        self.blocks = np.array([len(g) for g in groups], np.int64)
        rows = np.repeat(np.arange(n, dtype=np.int64), np.diff(A.indptr))
        t = sp.csr_matrix((np.arange(1, A.nnz + 1, dtype=np.int64), A.indices, A.indptr), shape=A.shape).T.tocsr()
        t.sort_indices()
        self.symmetric = bool(np.array_equal(t.indptr, A.indptr) and np.array_equal(t.indices, A.indices))
        short: Any = np.int32 if A.nnz < 2 ** 31 else np.int64
        self.mirror: np.ndarray = (t.data - 1).astype(short)
        self.upper: np.ndarray = np.flatnonzero(A.indices >= rows).astype(short)
        self.upper_indices = A.indices[self.upper].copy()
        self.upper_indptr = np.concatenate([[0], np.cumsum(np.bincount(rows[self.upper], minlength=n))]
                                           ).astype(A.indptr.dtype)
        self.analysis: Any = None

    def matches(self, A: sp.csr_matrix, unknowns: np.ndarray) -> bool:
        """The same unknowns and the same positions of the entries, compared one by one."""
        return (A.shape == (self.n, self.n) and np.array_equal(unknowns, self.unknowns)
                and np.array_equal(A.indptr, self.indptr) and np.array_equal(A.indices, self.indices))

    def upper_triangle(self, data: np.ndarray) -> sp.csr_matrix:
        return sp.csr_matrix((data[self.upper], self.upper_indices, self.upper_indptr), shape=(self.n, self.n))

    def asymmetry(self, data: np.ndarray) -> float:
        """Largest |A − Aᵀ| over the largest |A| (inf when the pattern itself is not symmetric)."""
        if not self.symmetric:
            return float("inf")
        size = float(np.abs(data).max(initial=0.0))
        return 0.0 if size == 0.0 else float(np.abs(data - data[self.mirror]).max(initial=0.0)) / size


class MeshOrder:
    """Elimination order of the reduced systems of one mesh problem.

    ``points`` (n_nodes, dim), ``ncomp`` unknowns per node, global number ``ncomp · node + component``. Unknowns with
    a number outside this range (multipliers of a bordered system) belong to no node and are eliminated last.
    :meth:`pattern` returns the :class:`OrderedPattern` of a system and keeps the last ``keep`` of them;
    ``n_analyses`` counts how often one was built."""

    def __init__(self, points: np.ndarray, ncomp: int, leaf: int = LEAF_NODES, keep: int = 2) -> None:
        self.points = np.array(points, float)
        self.ncomp = int(ncomp)
        if self.points.ndim != 2 or self.ncomp < 1 or keep < 1:
            raise ValueError("MeshOrder: points (n_nodes, dim), ncomp >= 1 and keep >= 1 are required")
        self.leaf, self.keep = int(leaf), int(keep)
        self._kept: list[OrderedPattern] = []
        self.n_analyses = 0

    def pattern(self, A: sp.csr_matrix, unknowns: np.ndarray) -> OrderedPattern:
        """The order of the system ``A`` (CSR with sorted indices) whose rows are the global ``unknowns``."""
        unknowns = np.asarray(unknowns, np.int64).reshape(-1)
        if A.shape != (len(unknowns), len(unknowns)):
            raise ValueError(f"MeshOrder: {len(unknowns)} unknowns for a matrix of shape {A.shape}")
        for i, p in enumerate(self._kept):
            if p.matches(A, unknowns):
                self._kept.insert(0, self._kept.pop(i))
                return p
        p = OrderedPattern(A, unknowns, self._groups(A, unknowns))
        self._kept = [p, *self._kept][:self.keep]
        self.n_analyses += 1
        return p

    def _groups(self, A: sp.csr_matrix, unknowns: np.ndarray) -> list[np.ndarray]:
        n_dofs = self.ncomp * len(self.points)
        nodal = (unknowns >= 0) & (unknowns < n_dofs)
        node_of = np.where(nodal, unknowns // self.ncomp, -1)
        nodes, local = np.unique(node_of[nodal], return_inverse=True)
        rows = np.repeat(np.arange(len(unknowns)), np.diff(A.indptr))
        to_node = np.full(len(unknowns), -1, np.int64)
        to_node[nodal] = local.reshape(-1)
        i, j = to_node[rows], to_node[A.indices]
        on = (i >= 0) & (j >= 0)
        g = sp.csr_matrix((np.ones(int(on.sum()), np.int32), (i[on], j[on])), shape=(len(nodes), len(nodes)))
        graph = (g + g.T).tocsr()
        members = np.argsort(to_node, kind="stable")                # rows of one node together, multipliers first
        start = np.searchsorted(to_node[members], np.arange(len(nodes) + 1))
        out = []
        for part in mesh_dissection(self.points[nodes], graph, self.leaf):
            out.append(np.concatenate([members[start[k]:start[k + 1]] for k in part]))
        rest = np.flatnonzero(~nodal)
        return [*out, rest] if len(rest) else out
