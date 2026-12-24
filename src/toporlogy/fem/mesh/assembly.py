"""Sparse assembly with a reusable sparsity pattern.

The pattern of ``Σ_e P_eᵀ K_e P_e`` depends only on the element DOF lists; it is built once (:class:`Pattern`) and
every later assembly adds the element entries to their places in the stored CSR structure, in the order of the elements
(the same scheme, and the same bits, as the ``bincount`` of :class:`toporlogy.fem.elastic.Elasticity`). Rectangular
blocks (the u-p coupling of a mixed formulation) use the same class with different row and column DOF lists. The work
is done in pieces of :data:`PIECE` entries, so that no temporary array grows with the mesh.
"""
from __future__ import annotations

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
    """

    def __init__(self, rows: np.ndarray, shape: tuple[int, int], cols: np.ndarray | None = None) -> None:
        rows = np.asarray(rows, np.int64)
        cols = rows if cols is None else np.asarray(cols, np.int64)
        if rows.ndim != 2 or cols.ndim != 2 or len(rows) != len(cols):
            raise ValueError("rows (ne, m) and cols (ne, n) with the same ne")
        if rows.size and (rows.min() < 0 or rows.max() >= shape[0] or cols.min() < 0 or cols.max() >= shape[1]):
            raise ValueError("element DOF out of range")
        self.shape = (int(shape[0]), int(shape[1]))
        self.block = (rows.shape[1], cols.shape[1])
        self.n_elements = len(rows)
        if max(self.shape) < 2 ** 31:
            rows, cols = rows.astype(np.int32), cols.astype(np.int32)
        r = np.repeat(rows, cols.shape[1], axis=1).ravel()
        c = np.tile(cols, (1, rows.shape[1])).ravel()
        A = sp.csr_matrix((np.ones(len(r), np.int8), (r, c)), shape=self.shape)      # the values are not used
        A.sum_duplicates()
        A.sort_indices()
        place = sp.csr_matrix((np.arange(A.nnz, dtype=np.int32 if A.nnz < 2 ** 31 else np.int64), A.indices, A.indptr),
                              shape=self.shape)
        self._place = np.empty(len(r), place.data.dtype)                             # of every element entry
        for s in range(0, len(r), PIECE):
            self._place[s:s + PIECE] = np.asarray(place[r[s:s + PIECE], c[s:s + PIECE]]).ravel()
        self._csr = sp.csr_matrix((np.zeros(A.nnz), A.indices, A.indptr), shape=self.shape)
        self.n_assemblies = 0

    @property
    def nnz(self) -> int:
        return int(self._csr.nnz)

    def assemble(self, Ke: np.ndarray) -> sp.csr_matrix:
        """Global matrix of element blocks Ke (ne, m, n) in this pattern (a new CSR matrix, shared structure)."""
        Ke = np.asarray(Ke, float)
        if Ke.shape != (self.n_elements, *self.block):
            raise ValueError(f"element blocks must be ({self.n_elements}, {self.block[0]}, {self.block[1]}), "
                             f"got {Ke.shape}")
        A = self._csr.copy()
        data, w = np.zeros(self._csr.nnz), Ke.reshape(-1)
        for s in range(0, len(w), PIECE):
            np.add.at(data, self._place[s:s + PIECE].astype(np.intp), w[s:s + PIECE])
        A.data = data
        self.n_assemblies += 1
        return A


def assemble_vector(n: int, dofs: np.ndarray, fe: np.ndarray) -> np.ndarray:
    """Global vector (n,) of element vectors fe (ne, m) at element DOFs ``dofs`` (ne, m)."""
    return np.bincount(np.asarray(dofs, np.int64).ravel(), weights=np.asarray(fe, float).ravel(), minlength=n)
