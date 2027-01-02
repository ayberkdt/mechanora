"""Supernodal (multifrontal) sparse Cholesky for SPD matrices with a given elimination order and block partition.

``K = L Lᵀ`` in a given elimination order ``perm`` whose unknowns are grouped into consecutive blocks (supernodes):
each block is eliminated as one dense frontal matrix with LAPACK/BLAS (``potrf``, ``trsm``, ``gemm``), so the dense
work runs in the multithreaded BLAS of NumPy/SciPy instead of SuperLU's sequential kernels, and the Cholesky does
half the arithmetic of an LU. The grid physics pass the geometric nested dissection of
:mod:`toporlogy.solvers.ordering`, whose parts (leaf boxes and separator planes) are the blocks.

Symbolic analysis (once per sparsity pattern, reused while the pattern does not change): for block b with unknowns
``B`` (positions ``s_b … e_b − 1`` of the order), its structure is

    struct(b) = {i ≥ e_b : K[i, j] ≠ 0 structurally for some j ∈ B} ∪ ⋃_{children c} {i ∈ struct(c) : i ≥ e_b},

and the parent of b is the block of min(struct(b)). This is the block elimination structure, a superset of the
column structures of the scalar Cholesky factor (columns of one block share one row set), so the factor is exact
(rounding aside) for any consecutive partition; a poor partition only stores more zeros.

Numeric factorisation of block b (front ``[B, struct(b)]``):

    F11 = K[B, B] + Σ_c U_c[B, B],   F21 = K[S, B] + Σ_c U_c[S, B],   F22 = Σ_c U_c[S, S]      (S = struct(b))
    L11 = chol(F11),   L21 = F21 L11⁻ᵀ,   U_b = F22 − L21 L21ᵀ  (passed to the parent).

A non-positive pivot (the matrix is not SPD at these values, or singular) raises :class:`CholeskyPivotError`;
there is no pivoting and no fallback.

The result differs from SuperLU's LU (same order, diagonal pivots) by rounding only; it is not bit for bit the same.

Two relatives share the symbolic analysis (``docs/foundations/prereg/SE2_mesh_factorization.md``):

* :class:`SupernodalLDL` for symmetric matrices that need not be definite (a tangent past a limit point): the pivot
  block is factorised as P L D Lᵀ Pᵀ with 1 × 1 and 2 × 2 pivots (Bunch–Kaufman, LAPACK ``sytrf``),
  X = F11⁻¹ F21ᵀ, U_b = F22 − F21 X. By Sylvester's law the negative eigenvalues of the matrix are those of the pivot
  blocks, counted in ``negative``.
* :class:`SupernodalLU` for matrices with a symmetric pattern and different values on the two sides (a tangent that is
  not symmetric): F11 = P L U with row exchanges, L21 = F21 U⁻¹, U12 = L⁻¹ Pᵀ F12, U_b = F22 − L21 U12.

Only the lower triangle of an update matrix is formed in the two symmetric factorisations. The unknowns of a child sit
in few consecutive runs of the front of its parent (separators are kept together), so an update matrix is added run by
run, as slices of dense matrices, and entry by entry only where the runs are short.

The factor lies in one array (``docs/foundations/prereg/SE5_memory.md``): the pivot block and the rows below it are
filled, factorised and solved in place there, and a second factorisation with the same object writes over the first.
The update matrices share a second array, freed at the end; the analysis gives each of them the first gap that is long
enough while it lives (from its own block to that of its parent). Many separate blocks, freed and made again with
every matrix, left holes that the process did not get back.

The LDLᵀ and the LU exchange rows inside a pivot block only. A pivot block can then be singular or badly scaled
although the matrix is not: an exact zero pivot raises :class:`PivotError`, and the caller has to check the residual
(:class:`toporlogy.fem.mesh.linear.Factorization` does, and goes to SuperLU with full row pivoting).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

__all__ = ["SupernodalCholesky", "SupernodalLDL", "SupernodalLU", "CholeskyPivotError", "PivotError", "AMALGAMATE"]

AMALGAMATE = 0
"""Default of ``amalgamate``: a block is merged with its parent when the parent is the next block in the order and the
merged block has at most this many unknowns (fewer, larger dense blocks: less Python per block, more stored zeros).
0 = off. Measured post hoc (docs/olcumler/hizlandirma.md §P1): 256 / 1024 make the 2-D factorisation 1.5x / 1.8x
faster at 60 600 DOF but store more than SuperLU's L + U at 120 x 40 (the pre-registered H3g fails), and do not help
in 3-D; so off by default."""


RUN_ENTRIES = 128
"""An update matrix is added run by run when a pair of runs holds at least this many entries on average (measured 24 Dec
2026: a slice costs about 1 µs, an entry added by index about 6 ns)."""


class PivotError(RuntimeError):
    """A pivot block is exactly singular."""


class CholeskyPivotError(PivotError):
    """A pivot block of the supernodal Cholesky is not positive definite."""


Run = tuple[int, int, int]


def _runs(positions: np.ndarray, offset: int) -> list[Run]:
    """Consecutive runs (a, b, target) of ascending ``positions``: entries offset + a … offset + b − 1 go to target …"""
    cut = np.concatenate([[0], np.flatnonzero(np.diff(positions) != 1) + 1, [len(positions)]])
    return [(offset + int(a), offset + int(b), int(positions[a])) for a, b in zip(cut[:-1], cut[1:], strict=True)]


@dataclass
class _Block:
    start: int                      # first position in the elimination order
    stop: int                       # one past the last
    struct: np.ndarray              # positions (in the order) of the later unknowns coupled to the block, ascending
    src11: np.ndarray               # indices into A_upper.data of the entries that belong to F11 (ns × ns)
    dst11: np.ndarray               # their flat positions there
    src21: np.ndarray               # the same for F21 (len(struct) × ns)
    dst21: np.ndarray
    # per child: number, unknowns of its struct inside this block (k1), their positions in the block, positions of the
    # others in the struct (torch index tensors), and the runs (from, to, target start) of both or None (entry by entry)
    children: list[tuple[int, int, Any, Any, tuple[list[Run], list[Run]] | None]]
    at: int = 0                     # place of its update matrix in the array of the updates


class _Supernodal:
    """Elimination order, block partition and symbolic analysis, shared by the three factorisations.

    Parameters
    ----------
    order : array (n,)
        Elimination order: ``order[k]`` is the unknown eliminated k-th.
    blocks : array of int
        Sizes of the consecutive groups of ``order`` eliminated as one dense block; they sum to n.
    amalgamate : int
        Merge a block into its parent when the parent follows it and the merged size is at most this (0: never).
    """

    def __init__(self, order: np.ndarray, blocks: np.ndarray, amalgamate: int = AMALGAMATE) -> None:
        self.amalgamate = int(amalgamate)
        self.order = np.asarray(order, np.int64)
        n = len(self.order)
        sizes = np.asarray(blocks, np.int64)
        if sizes.ndim != 1 or (sizes < 0).any() or int(sizes.sum()) != n:
            raise ValueError(f"blocks: non-negative sizes summing to the number of unknowns ({n})")
        if not np.array_equal(np.sort(self.order), np.arange(n)):
            raise ValueError("order is not a permutation")
        self.n = n
        sizes = sizes[sizes > 0]
        self._given = np.concatenate([[0], np.cumsum(sizes)])     # the partition as given
        self._bounds = self._given                                # after amalgamation (set by the analysis)
        self._pattern: tuple[np.ndarray, np.ndarray] | None = None
        self._blocks: list[_Block] = []
        self._store = np.zeros(0)                            # the factor, block after block
        self._updates = 0                                    # entries of the array of the update matrices
        self.factor_nnz = 0                                  # stored entries of L (dense blocks, both parts)
        self.n_analyses = 0

    def pivots(self) -> np.ndarray:
        """Magnitudes of the pivots of the last factorisation (the eigenvalues of a 2 × 2 pivot of the LDLᵀ)."""
        raise NotImplementedError

    def share(self, other: _Supernodal) -> None:
        """Take over the symbolic analysis of ``other`` (same order and blocks)."""
        if not np.array_equal(self.order, other.order) or not np.array_equal(self._given, other._given):
            raise ValueError("share: another order or partition")
        self._pattern, self._blocks, self._bounds = other._pattern, other._blocks, other._bounds
        self._updates = other._updates
        self.factor_nnz, self.amalgamate = other.factor_nnz, other.amalgamate

    def matches(self, order: np.ndarray, blocks: np.ndarray) -> bool:
        """True when ``order`` and ``blocks`` are those of this instance (its analysis can be reused)."""
        sizes = np.asarray(blocks, np.int64)
        sizes = sizes[sizes > 0]
        return (np.array_equal(np.asarray(order), self.order)
                and np.array_equal(np.concatenate([[0], np.cumsum(sizes)]), self._given))

    # ------------------------------------------------------------------ symbolic
    def _values(self, A_upper: sp.csr_matrix) -> np.ndarray:
        """The entries of the upper triangle; the analysis is made when the pattern is not the analysed one."""
        A = sp.csr_matrix(A_upper)
        if A.shape != (self.n, self.n):
            raise ValueError(f"matrix has shape {A.shape}, the order {self.n} unknowns")
        if (self._pattern is None or not np.array_equal(self._pattern[0], A.indptr)
                or not np.array_equal(self._pattern[1], A.indices)):
            self._analyse(A)
        return np.asarray(A.data, float)

    def _storage(self, sides: int = 1) -> list[tuple[np.ndarray, ...]]:
        """Zeroed views (ns, ns) and ``sides`` times (len(struct), ns) of the one array of the factor, per block."""
        sizes = [(blk.stop - blk.start, len(blk.struct)) for blk in self._blocks]
        total = sum(ns * (ns + sides * nr) for ns, nr in sizes)
        if len(self._store) == total:
            self._store[:] = 0.0
        else:
            self._store = np.zeros(0)                        # freed before the new one is made
            self._store = np.zeros(total)
        out, o = [], 0
        for ns, nr in sizes:
            views = [self._store[o:o + ns * ns].reshape(ns, ns)]
            o += ns * ns
            for _ in range(sides):
                views.append(self._store[o:o + nr * ns].reshape(nr, ns))
                o += nr * ns
            out.append(tuple(views))
        return out

    def peak_entries(self) -> tuple[int, int]:
        """(entries of the factor as stored, these and the array of the update matrices) of the analysed pattern for
        one triangle; the factor of the LU is about twice as large."""
        stored = sum((blk.stop - blk.start) * (blk.stop - blk.start + len(blk.struct)) for blk in self._blocks)
        return stored, stored + self._updates

    def _place_updates(self) -> None:
        """Give every update matrix the first gap that is long enough among those alive when it is made."""
        alive: dict[int, tuple[int, int]] = {}
        self._updates = 0
        for b, blk in enumerate(self._blocks):
            size = len(blk.struct) ** 2
            blk.at = 0
            for start, length in sorted(alive.values()):
                if blk.at + size <= start:
                    break
                blk.at = max(blk.at, start + length)
            if size:
                alive[b] = (blk.at, size)
                self._updates = max(self._updates, blk.at + size)
            for child, *_ in blk.children:
                alive.pop(child, None)

    @staticmethod
    def _front(room: np.ndarray, blk: _Block) -> Any:
        """The zeroed matrix F22 of a block at its place in the array ``room`` of the update matrices."""
        import torch
        nr = len(blk.struct)
        F = room[blk.at:blk.at + nr * nr].reshape(nr, nr)
        F[:] = 0.0
        return torch.from_numpy(F)

    def _analyse(self, A: sp.csr_matrix) -> None:
        self.n_analyses += 1
        self._bounds = self._given
        self._structure(A)
        if self.amalgamate > 0:
            b = self._bounds
            keep = [0]
            size = 0
            for k, blk in enumerate(self._blocks[:-1]):
                size += blk.stop - blk.start
                nxt = self._blocks[k + 1]
                parent_next = len(blk.struct) > 0 and nxt.start <= blk.struct[0] < nxt.stop
                if parent_next and size + (nxt.stop - nxt.start) <= self.amalgamate:
                    continue                                       # merge k with k + 1
                keep.append(k + 1)
                size = 0
            keep.append(len(self._blocks))
            merged = b[np.asarray(keep)]
            if len(merged) < len(b):
                self._bounds = merged
                self._structure(A)

    def _structure(self, A: sp.csr_matrix) -> None:
        import torch
        n = self.n
        iperm = np.empty(n, np.int64)
        iperm[self.order] = np.arange(n)
        rows = np.repeat(np.arange(n, dtype=np.int64), np.diff(A.indptr))
        pr, pc = iperm[rows], iperm[A.indices.astype(np.int64)]
        lo_row, lo_col = np.maximum(pr, pc), np.minimum(pr, pc)       # lower-triangle position in the order
        bounds = self._bounds
        nb = len(bounds) - 1
        blk_of = np.repeat(np.arange(nb), np.diff(bounds))
        col_blk = blk_of[lo_col]
        srt = np.argsort(col_blk, kind="stable")
        cuts = np.searchsorted(col_blk[srt], np.arange(nb + 1))
        pending: list[list[tuple[int, np.ndarray]]] = [[] for _ in range(nb)]
        blocks: list[_Block] = []
        nnz = 0
        for b in range(nb):
            s0, s1 = int(bounds[b]), int(bounds[b + 1])
            ns = s1 - s0
            src = srt[cuts[b]:cuts[b + 1]]
            r, c = lo_row[src], lo_col[src] - s0
            parts = [r[r >= s1]] + [st[st >= s1] for _, st in pending[b]]
            struct = np.unique(np.concatenate(parts)) if parts else np.zeros(0, np.int64)
            in11 = r < s1
            r2 = r[~in11]
            maps = (src[in11], (r[in11] - s0) * ns + c[in11], src[~in11], np.searchsorted(struct, r2) * ns + c[~in11])
            if max(A.nnz, ns * (ns + len(struct))) < 2 ** 31:
                maps = tuple(x.astype(np.int32) for x in maps)       # half the memory
            children = []
            for child, st in pending[b]:
                k1 = int(np.searchsorted(st, s1))
                p1, p2 = st[:k1] - s0, np.searchsorted(struct, st[k1:])
                u1, u2 = _runs(p1, 0) if k1 else [], _runs(p2, k1) if len(p2) else []
                worth = len(st) ** 2 >= RUN_ENTRIES * (len(u1) + len(u2)) ** 2
                children.append((child, k1, torch.from_numpy(p1), torch.from_numpy(p2), (u1, u2) if worth else None))
            blocks.append(_Block(s0, s1, struct, *maps, children))
            nnz += ns * (ns + 1) // 2 + ns * len(struct)
            if len(struct):
                pending[int(blk_of[struct[0]])].append((b, struct))
            pending[b] = []
        self._blocks = blocks
        self._place_updates()
        self.factor_nnz = nnz
        self._pattern = (A.indptr.copy(), A.indices.copy())


class SupernodalCholesky(_Supernodal):
    """Factor and solve an SPD matrix given by its upper triangle (CSR, as :class:`~toporlogy.solvers.DirectSolver`).

    Parameters
    ----------
    order : array (n,)
        Elimination order: ``order[k]`` is the unknown eliminated k-th.
    blocks : array of int
        Sizes of the consecutive groups of ``order`` eliminated as one dense block; they sum to n.
    amalgamate : int
        Merge a block into its parent when the parent follows it and the merged size is at most this (0: never).
    """

    def __init__(self, order: np.ndarray, blocks: np.ndarray, amalgamate: int = AMALGAMATE) -> None:
        super().__init__(order, blocks, amalgamate)
        self._L11: list = []                                 # torch tensors (lower factors per block)
        self._L21: list = []

    def pivots(self) -> np.ndarray:
        return np.concatenate([L.diagonal().numpy() for L in self._L11]) ** 2

    def factor(self, A_upper: sp.csr_matrix) -> None:
        import torch                       # lazily: toporlogy loads PARDISO before torch (toporlogy/__init__)
        data = self._values(A_upper)
        self._L11, self._L21 = [], []                        # no factor while the new one is being made
        updates: dict[int, Any] = {}
        L11s: list[torch.Tensor] = []
        L21s: list[torch.Tensor] = []
        info = torch.empty((), dtype=torch.int32)
        room = np.empty(self._updates)
        for b, (blk, (F11, F21)) in enumerate(zip(self._blocks, self._storage(), strict=True)):
            F11.reshape(-1)[blk.dst11] = data[blk.src11]
            F21.reshape(-1)[blk.dst21] = data[blk.src21]
            L11, L21, T22 = torch.from_numpy(F11), torch.from_numpy(F21), self._front(room, blk)
            _extend_add(blk, updates, L11, L21, T22)
            # F11 and F22 are complete in their lower triangles only; Cholesky reads the lower one
            torch.linalg.cholesky_ex(L11, out=(L11, info))
            if int(info) != 0:
                raise CholeskyPivotError(
                    f"supernodal Cholesky: block {b} (order positions {blk.start}..{blk.stop - 1}) is not positive "
                    f"definite (pivot {int(info)}): the matrix is singular or not SPD at these values")
            if len(blk.struct):
                torch.linalg.solve_triangular(L11.mT, L21, upper=True, left=False, out=L21)
                updates[b] = _minus_lower(T22, L21, L21.mT)      # F22 − L21 L21ᵀ
            L11s.append(L11)
            L21s.append(L21)
        self._L11, self._L21 = L11s, L21s

    def solve(self, B: np.ndarray) -> np.ndarray:
        """Solve with the current factor; ``B`` (n,) or (n, k) in the original numbering."""
        import torch
        if not self._L11:
            raise RuntimeError("factor() first")
        B = np.asarray(B, float)
        Yn = B.reshape(self.n, -1)[self.order]
        Y = torch.from_numpy(Yn)
        for blk, L11, L21 in zip(self._blocks, self._L11, self._L21, strict=True):
            y = torch.linalg.solve_triangular(L11, Y[blk.start:blk.stop], upper=False)
            Y[blk.start:blk.stop] = y
            if len(blk.struct):
                Yn[blk.struct] -= (L21 @ y).numpy()
        for blk, L11, L21 in zip(reversed(self._blocks), reversed(self._L11), reversed(self._L21), strict=True):
            r = Y[blk.start:blk.stop]
            if len(blk.struct):
                r = r - L21.mT @ torch.from_numpy(Yn[blk.struct])
            Y[blk.start:blk.stop] = torch.linalg.solve_triangular(L11.mT, r, upper=True)
        X = np.empty_like(Yn)
        X[self.order] = Yn
        return X.reshape(B.shape)


def _minus_lower(F: Any, A: Any, B: Any) -> Any:
    """F ← F − A B on the lower triangle of a symmetric update, in strips of rows (each strip up to its own end)."""
    n = len(F)
    strip = max(128, -(-n // 8))
    for i in range(0, n, strip):
        j = min(i + strip, n)
        F[i:j, :j].addmm_(A[i:j], B[:, :j], alpha=-1.0)
    return F


def _extend_add(blk: _Block, updates: dict[int, Any], F11: Any, F21: Any, F22: Any, F12t: Any = None) -> None:
    """Add the update matrices of the children to the front. Without ``F12t`` the matrix is symmetric and only the
    lower triangles are used; with it (LU) all four parts, the upper right one transposed in ``F12t``."""
    N11, N21, N22 = F11.numpy(), F21.numpy(), F22.numpy()          # the same memory; slices cost less in NumPy
    N12t = None if F12t is None else F12t.numpy()
    for child, k1, p1, p2, runs in blk.children:
        U = updates.pop(child)
        if runs is None:                                           # one addition per position (they are unique)
            if k1:
                F11.index_put_((p1[:, None], p1[None, :]), U[:k1, :k1], accumulate=True)
                if len(p2):
                    F21.index_put_((p2[:, None], p1[None, :]), U[k1:, :k1], accumulate=True)
                    if F12t is not None:
                        F12t.index_put_((p2[:, None], p1[None, :]), U[:k1, k1:].mT, accumulate=True)
            if len(p2):
                F22.index_put_((p2[:, None], p2[None, :]), U[k1:, k1:], accumulate=True)
            continue
        r1, r2 = runs
        V = U.numpy()
        for part, target in ((r1, N11), (r2, N22)):
            for i, (a, b, t) in enumerate(part):
                for c, d, v in (part if N12t is not None else part[:i + 1]):
                    target[t:t + b - a, v:v + d - c] += V[a:b, c:d]
        for a, b, t in r2:
            for c, d, v in r1:
                N21[t:t + b - a, v:v + d - c] += V[a:b, c:d]
                if N12t is not None:
                    N12t[t:t + b - a, v:v + d - c] += V[c:d, a:b].T


class SupernodalLDL(_Supernodal):
    """Factor and solve a symmetric matrix that need not be definite, given by its upper triangle (module notes).
    ``negative``: number of negative eigenvalues of the last matrix (Sylvester's law of inertia); ``lowest``: its lowest
    pivot, with its sign."""

    def __init__(self, order: np.ndarray, blocks: np.ndarray, amalgamate: int = AMALGAMATE) -> None:
        super().__init__(order, blocks, amalgamate)
        self._D: list[tuple[Any, Any]] = []
        self._Xt: list[Any] = []                             # Xᵀ, stored like F21
        self._pivots: list[np.ndarray] = []
        self.negative = 0
        self.lowest = 0.0

    def pivots(self) -> np.ndarray:
        return np.concatenate(self._pivots)

    def factor(self, A_upper: sp.csr_matrix) -> None:
        import torch
        data = self._values(A_upper)
        self._D, self._Xt = [], []
        updates: dict[int, Any] = {}
        Ds: list[tuple[Any, Any]] = []
        Xs: list[Any] = []
        sizes: list[np.ndarray] = []
        negative, lowest = 0, np.inf
        room = np.empty(self._updates)
        for b, (blk, (F11, X21)) in enumerate(zip(self._blocks, self._storage(), strict=True)):
            ns, nr = blk.stop - blk.start, len(blk.struct)
            F21 = np.zeros((nr, ns))
            F11.reshape(-1)[blk.dst11] = data[blk.src11]
            F21.reshape(-1)[blk.dst21] = data[blk.src21]
            LD, T21, T22 = torch.from_numpy(F11), torch.from_numpy(F21), self._front(room, blk)
            _extend_add(blk, updates, LD, T21, T22)
            piv, info = torch.empty(ns, dtype=torch.int32), torch.empty((), dtype=torch.int32)
            torch.linalg.ldl_factor_ex(LD, out=(LD, piv, info))           # reads the lower triangle
            if int(info) != 0:
                raise PivotError(f"supernodal LDL: block {b} (order positions {blk.start}..{blk.stop - 1}) is "
                                 f"singular (pivot {int(info)})")
            d, pv = torch.diagonal(LD).numpy(), piv.numpy()
            one = pv > 0
            negative += int((d[one] < 0).sum()) + int((~one).sum()) // 2     # a 2 x 2 pivot has one of each sign
            sizes.append(np.abs(d[one]))
            lowest = min(lowest, float(d[one].min(initial=np.inf)))
            k = np.flatnonzero(~one)[::2]                                   # first rows of the 2 x 2 pivots
            if len(k):
                off = torch.diagonal(LD, -1).numpy()[k]
                mid, rad = 0.5 * (d[k] + d[k + 1]), np.hypot(0.5 * (d[k] - d[k + 1]), off)
                sizes.append(np.abs(np.concatenate([mid + rad, mid - rad])))
                lowest = min(lowest, float((mid - rad).min()))
            Xt = torch.from_numpy(X21)
            if nr:
                Xt.copy_(torch.linalg.ldl_solve(LD, piv, T21.mT).mT)
                updates[b] = _minus_lower(T22, T21, Xt.mT)
            Ds.append((LD, piv))
            Xs.append(Xt)
        self._D, self._Xt, self._pivots, self.negative, self.lowest = Ds, Xs, sizes, negative, lowest

    def solve(self, B: np.ndarray) -> np.ndarray:
        """Solve with the current factor; ``B`` (n,) or (n, k) in the original numbering."""
        import torch
        if not self._D:
            raise RuntimeError("factor() first")
        B = np.asarray(B, float)
        Yn = B.reshape(self.n, -1)[self.order]
        Y = torch.from_numpy(Yn)
        for blk, Xt in zip(self._blocks, self._Xt, strict=True):
            if len(blk.struct):
                Yn[blk.struct] -= (Xt @ Y[blk.start:blk.stop]).numpy()
        for blk, (LD, piv), Xt in zip(reversed(self._blocks), reversed(self._D), reversed(self._Xt), strict=True):
            y = torch.linalg.ldl_solve(LD, piv, Y[blk.start:blk.stop])
            if len(blk.struct):
                y = y - Xt.mT @ torch.from_numpy(Yn[blk.struct])
            Y[blk.start:blk.stop] = y
        out = np.empty_like(Yn)
        out[self.order] = Yn
        return out.reshape(B.shape)


class SupernodalLU(_Supernodal):
    """Factor and solve a matrix with a symmetric pattern and arbitrary values (module notes)."""

    def __init__(self, order: np.ndarray, blocks: np.ndarray, amalgamate: int = AMALGAMATE) -> None:
        super().__init__(order, blocks, amalgamate)
        self._f: list[tuple[Any, Any, Any, Any]] = []          # LU, row order, L21, U12ᵀ per block

    def pivots(self) -> np.ndarray:
        return np.abs(np.concatenate([f[0].diagonal().numpy() for f in self._f]))

    def factor(self, A_upper: sp.csr_matrix, mirrored: np.ndarray) -> None:
        """``A_upper``: upper triangle (CSR) of the matrix; ``mirrored``: for each of its entries (i, j) the entry
        (j, i) of the matrix."""
        import torch
        data = self._values(A_upper)
        mirrored = np.asarray(mirrored, float)
        if mirrored.shape != data.shape:
            raise ValueError("mirrored: one value per entry of the upper triangle")
        later = self._row_is_later(A_upper)                    # (i, j) lies below the diagonal in the order
        low, up = np.where(later, data, mirrored), np.where(later, mirrored, data)
        self._f = []
        updates: dict[int, Any] = {}
        out: list[tuple[Any, Any, Any, Any]] = []
        room = np.empty(self._updates)
        for b, (blk, (F11, F21, U12)) in enumerate(zip(self._blocks, self._storage(2), strict=True)):
            ns, nr = blk.stop - blk.start, len(blk.struct)
            F12t = np.zeros((nr, ns))
            row, col = np.divmod(blk.dst11, ns)
            F11[col, row] = up[blk.src11]                      # the diagonal is written twice with the same value
            F11[row, col] = low[blk.src11]
            F21.reshape(-1)[blk.dst21] = low[blk.src21]
            F12t.reshape(-1)[blk.dst21] = up[blk.src21]
            LU, L21, T12, U12t = (torch.from_numpy(F) for F in (F11, F21, F12t, U12))
            T22 = self._front(room, blk)
            _extend_add(blk, updates, LU, L21, T22, T12)
            piv, info = torch.empty(ns, dtype=torch.int32), torch.empty((), dtype=torch.int32)
            torch.linalg.lu_factor_ex(LU, out=(LU, piv, info))
            if int(info) != 0:
                raise PivotError(f"supernodal LU: block {b} (order positions {blk.start}..{blk.stop - 1}) is "
                                 f"singular (pivot {int(info)})")
            perm = torch.arange(ns)
            for k, q in enumerate((piv - 1).tolist()):         # LAPACK row exchanges as a permutation
                if q != k:
                    perm[k], perm[q] = perm[q].clone(), perm[k].clone()
            if nr:
                torch.linalg.solve_triangular(LU, L21, upper=True, left=False, out=L21)
                torch.index_select(T12, 1, perm, out=U12t)     # P F12, transposed
                torch.linalg.solve_triangular(LU, U12t.mT, upper=False, unitriangular=True, out=U12t.mT)
                updates[b] = T22.addmm_(L21, U12t.mT, alpha=-1.0)
            out.append((LU, perm, L21, U12t))
        self._f = out

    def _row_is_later(self, A: sp.csr_matrix) -> np.ndarray:
        iperm = np.empty(self.n, np.int64)
        iperm[self.order] = np.arange(self.n)
        rows = np.repeat(np.arange(self.n, dtype=np.int64), np.diff(A.indptr))
        return iperm[rows] >= iperm[A.indices]

    def solve(self, B: np.ndarray, transpose: bool = False) -> np.ndarray:
        """X with A X = B (or Aᵀ X = B); ``B`` (n,) or (n, k) in the original numbering."""
        import torch
        if not self._f:
            raise RuntimeError("factor() first")
        solve = torch.linalg.solve_triangular
        B = np.asarray(B, float)
        Yn = B.reshape(self.n, -1)[self.order]
        Y = torch.from_numpy(Yn)
        for blk, (LU, perm, L21, U12t) in zip(self._blocks, self._f, strict=True):
            r = Y[blk.start:blk.stop]
            y = solve(LU.mT, r, upper=False) if transpose else solve(LU, r[perm], upper=False, unitriangular=True)
            Y[blk.start:blk.stop] = y
            if len(blk.struct):
                Yn[blk.struct] -= ((U12t if transpose else L21) @ y).numpy()
        for blk, (LU, perm, L21, U12t) in zip(reversed(self._blocks), reversed(self._f), strict=True):
            r = Y[blk.start:blk.stop].clone()
            if len(blk.struct):
                r -= (L21 if transpose else U12t).mT @ torch.from_numpy(Yn[blk.struct])
            if transpose:
                y = torch.empty_like(r)
                y[perm] = solve(LU.mT, r, upper=True, unitriangular=True)
            else:
                y = solve(LU, r, upper=True)
            Y[blk.start:blk.stop] = y
        out = np.empty_like(Yn)
        out[self.order] = Yn
        return out.reshape(B.shape)
