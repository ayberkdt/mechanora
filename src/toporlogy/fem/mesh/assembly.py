"""Sparse assembly with a reusable sparsity pattern.

The pattern of ``Σ_e P_eᵀ K_e P_e`` depends only on the element DOF lists; it is built once (:class:`Pattern`) and
every later assembly adds the element entries to their places in the stored CSR structure, in the order of the elements
(the same scheme, and the same bits, as the ``bincount`` of :class:`toporlogy.fem.elastic.Elasticity`). Rectangular
blocks (the u-p coupling of a mixed formulation) use the same class with different row and column DOF lists. The work
is done in pieces of :data:`PIECE` entries, so that no temporary array grows with the mesh.
"""
from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import scipy.sparse as sp

__all__ = ["PIECE", "Pattern", "assemble_vector"]

PIECE = 1 << 18
"""Element entries handled at once."""


class Pattern:
    """CSR pattern of a sum of element blocks.

    Parameters
    ----------
    rows : (ne, m) int
        Global row index of each element row.
    cols : (ne, n) int, optional
        Global column index of each element column (default ``rows``: a square, symmetric pattern).
    shape : (int, int)

    If the rows of a square pattern come in whole nodes (k unknowns with the numbers k·i … k·i + k − 1), only the
    pattern of the nodes is stored: a ninth of the entries in space.
    """

    def __init__(self, rows: np.ndarray, shape: tuple[int, int], cols: np.ndarray | None = None) -> None:
        rows = np.asarray(rows, np.int64)
        square = cols is None
        cols = rows if cols is None else np.asarray(cols, np.int64)
        if rows.ndim != 2 or cols.ndim != 2 or len(rows) != len(cols):
            raise ValueError("rows (ne, m) and cols (ne, n) with the same ne")
        if rows.size and (rows.min() < 0 or rows.max() >= shape[0] or cols.min() < 0 or cols.max() >= shape[1]):
            raise ValueError("element DOF out of range")
        self.shape = (int(shape[0]), int(shape[1]))
        self.block = (rows.shape[1], cols.shape[1])
        self.n_elements = len(rows)
        k = self.k = _unknowns_per_node(rows, self.shape) if square else 1
        rows, cols = rows[:, ::k] // k, cols[:, ::k] // k
        if max(self.shape) < 2 ** 31:
            rows, cols = rows.astype(np.int32), cols.astype(np.int32)
        r = np.repeat(rows, cols.shape[1], axis=1).ravel()
        c = np.tile(cols, (1, rows.shape[1])).ravel()
        A = sp.csr_matrix((np.ones(len(r), np.int8), (r, c)), shape=(shape[0] // k, shape[1] // k))   # values unused
        A.sum_duplicates()
        A.sort_indices()
        place = sp.csr_matrix((np.arange(A.nnz, dtype=np.int32 if A.nnz < 2 ** 31 else np.int64), A.indices, A.indptr),
                              shape=A.shape)
        self._place = np.empty(len(r), place.data.dtype)                             # of every element entry
        for s in range(0, len(r), PIECE):
            self._place[s:s + PIECE] = np.asarray(place[r[s:s + PIECE], c[s:s + PIECE]]).ravel()
        self._ind, self._ptr = A.indices, A.indptr
        self.n_assemblies = 0

    @property
    def nnz(self) -> int:
        return len(self._ind) * self.k ** 2

    def assemble(self, Ke: np.ndarray) -> sp.csr_matrix:
        """Global matrix of element blocks Ke (ne, m, n) in this pattern (a new CSR matrix)."""
        Ke = np.asarray(Ke, float)
        if Ke.shape != (self.n_elements, *self.block):
            raise ValueError(f"element blocks must be ({self.n_elements}, {self.block[0]}, {self.block[1]}), "
                             f"got {Ke.shape}")
        return self.assemble_parts([Ke])

    def assemble_parts(self, parts: Iterable[np.ndarray]) -> sp.csr_matrix:
        """The same for blocks that come in pieces, in the order of the elements, so that not all of them have to be
        in the memory together."""
        k = self.k
        m, n = self.block[0] // k, self.block[1] // k
        data = np.zeros((k, k, len(self._ind)))
        done = 0
        for Ke in parts:
            step = max(1, PIECE // (m * n))
            for s in range(0, len(Ke), step):
                piece = Ke[s:s + step].reshape(-1, m, k, n, k)
                at = self._place[(done + s) * m * n:(done + s + len(piece)) * m * n].astype(np.intp)
                for i in range(k):
                    for j in range(k):
                        np.add.at(data[i, j], at, piece[:, :, i, :, j].ravel())
            done += len(Ke)
        if done != self.n_elements:
            raise ValueError(f"blocks for {done} of {self.n_elements} elements")
        if k == 1:
            A = sp.csr_matrix((data[0, 0], self._ind.copy(), self._ptr.copy()), shape=self.shape)
        else:
            A = sp.bsr_matrix((data.transpose(2, 0, 1).copy(), self._ind, self._ptr), shape=self.shape).tocsr()
            A.has_sorted_indices = A.has_canonical_format = True
        self.n_assemblies += 1
        return A


def _unknowns_per_node(rows: np.ndarray, shape: tuple[int, int]) -> int:
    """The largest k ≤ 6 for which all rows are whole nodes of k unknowns."""
    for k in (6, 5, 4, 3, 2):
        if rows.shape[1] % k == 0 and shape[0] % k == 0 and rows.size:
            R = rows.reshape(len(rows), -1, k)
            if not (R[..., 0] % k).any() and (R[..., :1] + np.arange(k) == R).all():
                return k
    return 1


def assemble_vector(n: int, dofs: np.ndarray, fe: np.ndarray) -> np.ndarray:
    """Global vector (n,) of element vectors fe (ne, m) at element DOFs ``dofs`` (ne, m)."""
    return np.bincount(np.asarray(dofs, np.int64).ravel(), weights=np.asarray(fe, float).ravel(), minlength=n)
