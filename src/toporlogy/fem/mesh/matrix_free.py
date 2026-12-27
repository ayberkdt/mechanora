"""Products with the stiffness of a mesh without its matrix, and the finest level of a multigrid cycle made of them.

A tetrahedron of ten nodes has a matrix of 900 numbers. A part made of such cells needs about a kilobyte of matrix for
every unknown, and several copies of it while it is solved. The product K x does not need the matrix. For each cell::

    K_e u_e = sum_q w_q det J (dN/dx)^T D eps(u_e),        dN/dx = dN/dxi . J^-1

takes the inverse of J and the volume: ten numbers for a cell with straight edges, ten per point for any other. The
derivatives dN/dxi are one small matrix for all cells, so the first and the last step are a dense product for a whole
block of cells, and the steps between them are sums of arrays as long as the block. That takes about as long as the
product with the stored matrix.

**What a solution needs besides products** (:class:`CellLevel`):

* supports: rows and columns of held unknowns are left out;
* cells beside a tie, an oblique support or a rigid face, and springs: these few keep a matrix, condensed as always;
* the diagonal blocks of the nodes for the smoother, and larger blocks through thin walls as with a matrix;
* the matrix of the same mesh with linear cells, Pᵀ K P, summed up from Pᵀ K_e P, where P gives a node on an edge the
  mean of the two ends. All coarser levels are those of :mod:`toporlogy.solvers.amg`.

This is for cells with nodes on their edges (T6, T10, T7, T11, Q9). Linear cells have no such next level; theirs is made
from the matrix itself. Bodies of revolution and cells whose change of volume is averaged have other strains and keep
their matrix as well (:func:`why_not`)."""
from __future__ import annotations

import time
from collections.abc import Iterator
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.references import cite
from toporlogy.solvers.amg import columns

__all__ = ["CellLevel", "CellProducts", "CellStiffness", "why_not"]

BLOCK = 4096
"""Cells that are worked on together: their numbers should stay in the cache."""
_PART = 1024
"""Cells whose matrices are there together, where matrices are needed after all."""
_KINDS = 256
"""With more different materials than this every cell keeps its own."""
_PAIRS = {2: ((0, 0), (1, 1), (0, 1)), 3: ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))}
"""Voigt order: the derivatives that make a strain."""

Kinds = tuple[np.ndarray, np.ndarray, "np.ndarray | None"]
"""What the elasticity of the cells is made of: matrices (n, k, k), the number of the matrix of every cell, a factor of
every cell or None."""


def why_not(problem: Any) -> str | None:
    """Why ``problem`` (an :class:`~toporlogy.fem.mesh.problem.ElasticProblem`) needs its matrix, or None."""
    if problem.around:
        return "a body of revolution"
    if problem.volume is not None:
        return "cells that share one change of volume (nearly incompressible material)"
    return None


@dataclass
class _Block:
    """``nodes`` of the block, the ``place`` of the nodes of each cell in them (nodes of a cell, cells), ``J`` =
    ∂ξ_r/∂x_j (dim, dim, 1 or points, cells), ``w`` det J times thickness and factor (points, cells), ``D`` (k, k) or
    (k, k, cells); ``bent``: the rule for curved cells."""

    nodes: np.ndarray
    place: np.ndarray
    J: np.ndarray
    w: np.ndarray
    D: np.ndarray
    cells: np.ndarray
    bent: bool


class CellProducts:
    """K x of the cells ``cells`` (default all) of an elastic problem, for x (nodes · dim, …).

    ``keep`` (nodes · dim,): the unknowns that take part (default all). ``kinds``: what the elasticity of the cells is
    made of, if the caller knows; otherwise it is found out."""

    def __init__(self, problem: Any, cells: np.ndarray | None = None, keep: np.ndarray | None = None,
                 kinds: Kinds | None = None, block: int = BLOCK) -> None:
        reason = why_not(problem)
        if reason:
            raise ValueError(f"products without a matrix: not for {reason}")
        self.problem, self.block = problem, int(block)
        mesh, ref = problem.mesh, problem.ref
        self.dim, self.n_nodes, self.k = mesh.dim, mesh.n_nodes, problem.k
        self.t = problem.thickness if self.dim == 2 else 1.0
        self.keep = None if keep is None or keep.all() else np.asarray(keep, bool).reshape(-1, self.dim)
        # straight cells take the smallest rule that is exact for them, whatever others in the mesh need
        d = kn.stiffness_degree(ref)
        self.rules = [rule(ref.cell, d) if ref.kind == "P" and not ref.bubble and problem.degree >= d else problem.rule,
                      problem.rule]
        self._dN = [np.swapaxes(ref.grad(q.points), 1, 2).reshape(-1, ref.n_nodes).copy() for q in self.rules]
        self._store = np.empty(0)
        cells = np.arange(mesh.n_cells) if cells is None else np.asarray(cells, np.int64)
        table, kind, factor = self._materials(cells) if kinds is None else (kinds[0], kinds[1][cells], kinds[2])
        bent = self._curved(cells)
        order = np.lexsort((bent, kind))                                               # straight cells of a kind first
        self.blocks: list[_Block] = []
        s = 0
        while s < len(order):
            pick = order[s:s + self.block]
            pick = pick[(kind[pick] == kind[pick[0]]) & (bent[pick] == bent[pick[0]])]
            s += len(pick)
            c = cells[pick]
            D = np.moveaxis(problem.D[c], 0, -1) if table is None else np.asarray(table[kind[pick[0]]], float)
            self.blocks.append(self._block(c, D, None if factor is None else factor[c], bool(bent[pick[0]])))

    def _curved(self, cells: np.ndarray) -> np.ndarray:
        """Cells with a node that does not lie where the corners would put it."""
        mesh, ref = self.problem.mesh, self.problem.ref
        out, W, nv, step = np.zeros(len(cells), bool), ref.vertex_weights(), ref.n_vertices, 8 * self.block
        for s in range(0, len(cells), step):
            X = mesh.cell_points(cells[s:s + step])
            size = np.abs(X[:, 1:] - X[:, :1]).max(axis=(1, 2))
            out[s:s + step] = np.abs(X - W @ X[:, :nv]).max(axis=(1, 2)) > 1e-12 * size
        return out

    def _materials(self, cells: np.ndarray) -> tuple[Any, np.ndarray, None]:
        D = self.problem.D
        if D.ndim == 2:
            return D[None], np.zeros(len(cells), np.int64), None
        table, kind = np.unique(D[cells].reshape(len(cells), -1), axis=0, return_inverse=True)
        if len(table) > max(1, min(_KINDS, len(cells) // 32)):
            return None, np.zeros(len(cells), np.int64), None
        return table.reshape(-1, self.k, self.k), kind.ravel(), None

    def _block(self, c: np.ndarray, D: np.ndarray, factor: np.ndarray | None, bent: bool) -> _Block:
        mesh, ref, q = self.problem.mesh, self.problem.ref, self.rules[bent]
        J = np.swapaxes(mesh.cell_points(c), 1, 2)[:, None] @ ref.grad(q.points)[None]               # (c, q, dim, dim)
        w = q.weights[None] * np.linalg.det(J) * self.t * (1.0 if factor is None else factor[:, None])
        if (np.abs(J - J[:, :1]) <= 1e-12 * np.abs(J).max(axis=(1, 2, 3), keepdims=True)).all():
            J = J[:, :1]
        nodes, place = np.unique(mesh.cells[c], return_inverse=True)
        small = np.int32 if max(self.n_nodes, mesh.n_cells) < 2 ** 31 else np.int64
        return _Block(nodes.astype(small), place.reshape(len(c), -1).T.astype(np.int32),
                      np.moveaxis(np.linalg.inv(J), (0, 1), (3, 2)).copy(), w.T.copy(), D, c.astype(small), bent)

    @property
    def stored(self) -> int:
        """Bytes that are kept."""
        return sum(b.nodes.nbytes + b.place.nbytes + b.J.nbytes + b.w.nbytes + b.cells.nbytes
                   + (b.D.nbytes if b.D.ndim == 3 else 0) for b in self.blocks)

    def __call__(self, x: np.ndarray) -> np.ndarray:
        X = np.asarray(x, float).reshape(self.n_nodes, self.dim, -1)
        if self.keep is not None:
            X = X * self.keep[:, :, None]
        Y = np.zeros_like(X)
        for b in self.blocks:
            for m in range(X.shape[2]):
                self._add(b, X[b.nodes, :, m], Y, m)
        if self.keep is not None:
            Y *= self.keep[:, :, None]
        return Y.reshape(np.shape(x))

    def _room(self, c: int, dN: np.ndarray) -> tuple[np.ndarray, ...]:
        """Arrays for a block of ``c`` cells: new ones for every step would cost more than the sums in them."""
        dim, k, (nqd, nn) = self.dim, self.k, dN.shape
        shapes = ((dim, nn, c), (dim, nqd, c), (k, nqd // dim, c), (k, nqd // dim, c), (nqd // dim, c))
        sizes = [int(np.prod(v)) for v in shapes]
        if self._store.size < sum(sizes):
            self._store = np.empty(sum(sizes))
        at = np.cumsum([0, *sizes])
        return tuple(self._store[a:a + n].reshape(v) for a, n, v in zip(at, sizes, shapes, strict=False))

    def _add(self, b: _Block, own: np.ndarray, Y: np.ndarray, m: int) -> None:
        """Y[:, :, m] += the forces of the cells of a block for the displacements ``own`` of its nodes."""
        dim, J, dN, pairs = self.dim, b.J, self._dN[b.bent], _PAIRS[self.dim]
        c = b.place.shape[1]
        U, H, e, s, t = self._room(c, dN)
        for i in range(dim):
            np.take(own[:, i], b.place, out=U[i], mode="clip")
        G = np.matmul(dN, U, out=H).reshape(dim, -1, dim, c)                               # [i, :, r]: ∂u_i/∂ξ_r
        for a, (i, j) in enumerate(pairs):
            parts = [(G[i, :, r], J[r, j]) for r in range(dim)]
            _sum_of_products(parts if i == j else parts + [(G[j, :, r], J[r, i]) for r in range(dim)], e[a], t)
        if b.D.ndim == 2:
            np.matmul(b.D, e.reshape(self.k, -1), out=s.reshape(self.k, -1))
        else:
            np.einsum("abc,bqc->aqc", b.D, e, out=s)
        s *= b.w
        of = {(i, j): s[a] for a, (i, j) in enumerate(pairs)}
        of.update({(j, i): v for (i, j), v in of.items()})
        for i in range(dim):
            for r in range(dim):
                _sum_of_products([(of[i, j], J[r, j]) for j in range(dim)], G[i, :, r], t)
        np.matmul(dN.T, H, out=U)
        place = b.place.ravel()
        for i in range(dim):
            Y[b.nodes, i, m] += np.bincount(place, U[i].ravel(), len(b.nodes))

    def matrices(self) -> Iterator[tuple[_Block, np.ndarray]]:
        """The matrices (cells, m, m) of the cells, a part of a block at a time, with zeros for unknowns that take no
        part."""
        mesh = self.problem.mesh
        for whole, some in ((w, slice(s, s + _PART)) for w in self.blocks for s in range(0, len(w.cells), _PART)):
            b = _Block(whole.nodes, whole.place[:, some], whole.J, whole.w[:, some],
                       whole.D if whole.D.ndim == 2 else whole.D[..., some], whole.cells[some], whole.bent)
            g = kn.geometry(self.problem.ref, mesh.cell_points(b.cells), self.rules[b.bent], check=False)
            Ke = kn.stiffness(g, b.D if b.D.ndim == 2 else np.moveaxis(b.D, -1, 0), self.t)
            Ke *= (b.w[0] / (g.dV[:, 0] * self.t))[:, None, None]                                     # the factor
            if self.keep is not None:
                on = self.keep[mesh.cells[b.cells]].reshape(len(Ke), -1)
                Ke *= on[:, :, None] & on[:, None, :]
            yield b, Ke


def _sum_of_products(pairs: list[tuple[np.ndarray, np.ndarray]], out: np.ndarray, t: np.ndarray) -> None:
    for n, (a, b) in enumerate(pairs):
        np.multiply(a, b, out=t if n else out)
        if n:
            out += t


class CellStiffness(LinearOperator):
    """The stiffness of an :class:`~toporlogy.fem.mesh.model.ElasticModel` with its springs, reference points and bolts
    as an operator, ``K @ u``. :meth:`matrix` assembles it after all, for those who need its entries."""

    def __init__(self, model: Any, kinds: Kinds | None = None) -> None:
        self.model, self.kinds = model, kinds
        self.cells = CellProducts(model.problem, kinds=kinds)
        n = model.n_total
        self.extra = sp.csr_matrix((n, n))
        for S in model.springs_K:
            S = S.copy()
            S.resize((n, n))
            self.extra = sp.csr_matrix(self.extra + S)
        super().__init__(float, (n, n))

    def _matmat(self, X: np.ndarray) -> np.ndarray:
        Y = np.asarray(self.extra @ X)
        Y[:self.model.n] += self.cells(X[:self.model.n])
        return Y

    def _matvec(self, x: np.ndarray) -> np.ndarray:
        return self._matmat(np.asarray(x).reshape(-1, 1)).reshape(np.shape(x))

    def _adjoint(self) -> CellStiffness:
        return self

    def matrix(self) -> sp.csr_matrix:
        """The assembled matrix."""
        return self.model.stiffness()


class CellLevel:
    """The finest level of a multigrid cycle for Tᵀ K T, u = T z + u0, in the numbering of all unknowns, filled up to
    whole nodes, with a one on the diagonal of each unknown that is held or follows others.

    ``masters``: the unknowns z; ``follow``: unknowns that follow others; ``first``: the prolongation from the linear
    cells (:func:`toporlogy.fem.mesh.iterative.linear_level`). ``local`` (BSR) holds the entries inside the blocks
    ``labels`` of the smoother, ``coarse`` is Pᵀ A P."""

    @cite("kronbichler_2012", note="products of the cells instead of a matrix; the formulas are derived here")
    def __init__(self, K: CellStiffness, T: sp.csr_matrix, masters: np.ndarray, follow: np.ndarray, first: Any,
                 flat: float = 4.0) -> None:
        t0 = time.perf_counter()
        model, mesh = K.model, K.model.mesh
        self.dim, self.n = mesh.dim, first.shape[0]
        self.shape = (self.n, self.n)
        self.keep = np.zeros(self.n, bool)
        self.keep[masters] = True
        beside = follow[:model.n].reshape(-1, self.dim).any(axis=1)[mesh.cells].any(axis=1)
        self.rest = self._condensed(K, T, masters, np.flatnonzero(beside))
        self.cells = CellProducts(model.problem, np.flatnonzero(~beside), self.keep[:model.n], K.kinds)
        self.labels = self._labels(mesh, flat)
        self.local, self.coarse = self._sums(mesh, first.tocsr())
        self.nnz = self.cells.stored // 8 + self.rest.nnz + self.local.nnz
        self.setup_s = time.perf_counter() - t0

    def __matmul__(self, x: np.ndarray) -> np.ndarray:
        y, m = np.asarray(self.rest @ x), self.cells.n_nodes * self.dim
        y[:m] += self.cells(x[:m])
        return y

    def _condensed(self, K: CellStiffness, T: sp.csr_matrix, masters: np.ndarray, few: np.ndarray) -> sp.csr_matrix:
        """Tᵀ (springs, and the matrix of the cells ``few``) T, and the ones on the diagonal."""
        rest, problem = K.extra, K.model.problem
        if len(few):
            rows, cols, vals = [], [], []
            for b, Ke in CellProducts(problem, few, kinds=K.kinds).matrices():
                at = problem.dofs_of(b.cells)
                rows.append(np.repeat(at, at.shape[1], axis=1).ravel())
                cols.append(np.tile(at, (1, at.shape[1])).ravel())
                vals.append(Ke.ravel())
            rest = rest + sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                        shape=rest.shape)
        E = sp.csr_matrix((np.ones(len(masters)), (masters, np.arange(len(masters)))), shape=(self.n, len(masters)))
        other = np.flatnonzero(~self.keep)
        ones = sp.csr_matrix((np.ones(len(other)), (other, other)), shape=self.shape)
        return sp.csr_matrix(E @ sp.csr_matrix(T.T @ rest @ T) @ E.T + ones)

    def _labels(self, mesh: Any, flat: float) -> np.ndarray:
        """The block of the smoother for each node (:func:`toporlogy.solvers.amg.columns`): neighbours are nodes with a
        common entry of the condensed matrix, from the cells and from what keeps a matrix."""
        n = self.n // self.dim
        X = np.zeros((n, self.dim))
        X[:mesh.n_nodes] = mesh.points
        a, b = np.triu_indices(mesh.ref.n_nodes, 1)
        live = self.keep.reshape(n, self.dim).any(axis=1)
        R = self.rest.tobsr(blocksize=(self.dim, self.dim))
        row = np.repeat(np.arange(n), np.diff(R.indptr))
        full = (row < R.indices) & (np.abs(R.data).max(axis=(1, 2)) > 0.0)

        def pairs() -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray]]:
            for block in self.cells.blocks:
                i, j = mesh.cells[block.cells][:, a].ravel(), mesh.cells[block.cells][:, b].ravel()
                on = live[i] & live[j]
                yield i[on], j[on], np.linalg.norm(X[i[on]] - X[j[on]], axis=1)
            i, j = row[full], R.indices[full]
            d = np.linalg.norm(X[i] - X[j], axis=1)
            yield i[d > 0.0], j[d > 0.0], d[d > 0.0]
        return columns(n, X, pairs, flat)

    def _corners(self, mesh: Any, P: sp.csr_matrix) -> tuple[np.ndarray, np.ndarray]:
        """The coarse number of each corner, (nodes,), and which of its unknowns take part, (nodes, dim)."""
        corners = np.unique(mesh.cells[:, :mesh.ref.n_vertices])
        number, held = np.full(mesh.n_nodes, -1), np.zeros((mesh.n_nodes, self.dim), bool)
        number[corners] = P.indices[P.indptr[corners * self.dim]] // self.dim                # a corner is a coarse node
        held[corners] = self.keep[corners[:, None] * self.dim + np.arange(self.dim)]
        return number, held

    def _sums(self, mesh: Any, P: sp.csr_matrix) -> tuple[Any, Any]:
        """The blocks of the smoother and Pᵀ A P, both from one round over the matrices of the cells."""
        dim, nn, nv, n, n1 = self.dim, mesh.ref.n_nodes, mesh.ref.n_vertices, self.n // self.dim, P.shape[1]
        number, held = self._corners(mesh, P)
        alone = bool(np.array_equal(self.labels, np.arange(n)))
        diagonal, off = np.zeros((n, dim, dim)), []
        W = np.kron(mesh.ref.vertex_weights(), np.eye(dim))                            # (nodes · dim, corners · dim)
        every = np.arange(nn)

        def parts() -> Iterator[np.ndarray]:
            for b, Ke in self.cells.matrices():
                cells = mesh.cells[b.cells]
                k4 = Ke.reshape(len(cells), nn, dim, nn, dim)
                own = k4[:, every, :, every, :]                                               # (nodes, cells, dim, dim)
                for i in range(dim):
                    for j in range(dim):
                        diagonal[b.nodes, i, j] += np.bincount(b.place.ravel(), own[..., i, j].ravel(),
                                                               len(b.nodes))
                if not alone:
                    lab = self.labels[cells]
                    e, p, q = np.nonzero((lab[:, :, None] == lab[:, None, :]) & ~np.eye(nn, dtype=bool))
                    off.append((cells[e, p], cells[e, q], k4[e, p, :, q, :]))
                on = held[cells[:, :nv]].reshape(len(cells), nv * dim)
                yield (W.T @ Ke @ W) * (on[:, :, None] & on[:, None, :])
        coarse = sp.csr_matrix(P.T @ self.rest @ P)
        if self.cells.blocks:
            of = number[mesh.cells[np.concatenate([b.cells for b in self.cells.blocks])][:, :nv]]
            dofs = (of[:, :, None] * dim + np.arange(dim)).reshape(len(of), nv * dim)
            coarse = sp.csr_matrix(coarse + Pattern(dofs, (n1, n1)).assemble_parts(parts()))
        R = self.rest.tobsr(blocksize=(dim, dim))
        row = np.repeat(np.arange(n), np.diff(R.indptr))
        mine = self.labels[row] == self.labels[R.indices]
        off.append((row[mine], R.indices[mine], R.data[mine]))
        i, j, v = (np.concatenate(x) for x in zip(*off, strict=True))
        local = sp.bsr_matrix((diagonal, np.arange(n), np.arange(n + 1)), shape=self.shape) + _blocks(i, j, v, n)
        local = local.tobsr(blocksize=(dim, dim))
        local.sort_indices()
        return local, coarse.tobsr(blocksize=(dim, dim))


def _blocks(i: np.ndarray, j: np.ndarray, v: np.ndarray, n: int) -> Any:
    """The sum of the blocks v (m, b, b) at the places (i, j) of a matrix of n × n blocks."""
    b = v.shape[1]
    code, back = np.unique(i.astype(np.int64) * n + j, return_inverse=True)
    data = np.zeros((len(code), b, b))
    np.add.at(data, back.ravel(), v)
    ptr = np.concatenate([[0], np.cumsum(np.bincount(code // n, minlength=n))])
    return sp.bsr_matrix((data, code % n, ptr), shape=(n * b, n * b))
