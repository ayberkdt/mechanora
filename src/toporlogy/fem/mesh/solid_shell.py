"""Thin cells: strains of eight-node hexahedra for plates and shells with one or a few cells through the thickness.

An H8 cell that is thin or long is much too stiff in bending: its displacements cannot bend without shear, and
Poisson's ratio cannot make its pressed side thicker. The strains of a thin cell are therefore not those of its
displacements at every point. With natural coordinates r, s in the plane, t through the thickness and the strains
e_ij = g_i · ∂u/∂j + g_j · ∂u/∂i in them (g_i = ∂x/∂i the base vectors):

* transverse shear from the middles of the edges, where bending makes none (Dvorkin and Bathe 1984):
  e_rt(r, s, t) = ½ (1 − s) e_rt(0, −1, t) + ½ (1 + s) e_rt(0, 1, t), and e_st likewise. The height t is that of the
  point. The shear of the middle of the wall, t = 0, is often taken at every height; where a wall grows thicker and the
  lines through it lean, g_r changes with t as much as the cell is long, and the strains stay wrong by the product of
  the two slopes however small the cells are (up to 18 % in the check of a warped and tapered shell, FD_C04);
* thickness strain from the four corners of the middle plane, bilinear between them: a curved shell whose cells are flat
  then does not become thicker when it is bent (Betsch and Stein 1995);
* eight more strains M α that no displacement makes, among them e_tt = t, which lets the two sides of a bent plate
  become thinner and thicker, and e_rr = r, e_ss = s, e_rs = (r, s), which let a cell bend in its own plane (Simo and
  Rifai 1990). Their integral over a cell is zero, so a constant stress does no work on them and the patch test stays.

**One strain matrix.** The amounts α follow from the condition that the stress does no work on M: with B̃ the strains of
the first two points, H = ∫ Mᵀ D M dV and L = ∫ Mᵀ D B̃ dV

    α = −H⁻¹ L u,     B = B̃ − M H⁻¹ L,     K = ∫ Bᵀ D B dV = ∫ B̃ᵀ D B̃ dV − Lᵀ H⁻¹ L.

Everything that is made of B stays as it is: stiffness, stresses at any point, estimated errors, vibration. A free
strain ε₀ (temperature) moves α as well; the stress is D (B u − ε₀ + M H⁻¹ ∫ Mᵀ D ε₀ dV).

**Large turns.** The quadratic strain ½ (∂u/∂i · ∂u/∂j) is taken at the same places as e_ij, and so is the stiffness
that a stress adds (:meth:`ThinCells.prestress`). Taken at every point instead, it does not fit the forces that hold the
stress in balance: a channel section would then buckle by twisting at a seventh of its load.

**Which way is the thickness?** The way through the wall: from a cell through its opposite faces to the next cells until
the surface on both sides, in each of the three directions, and the shortest of the three ways counts
(:func:`wall_axis`). So a wall of several cells, or one whose cells are smaller in its plane than it is thick, has one
direction everywhere. Cells need no neighbours of the same kind: faces and unknowns are those of H8.

**What it does not do.** One cell through the thickness has a constant transverse shear and no factor 5/6 for it; a
plate that is ten times as long as thick comes out 0.8 % stiffer than the theory with that factor. Here the strains hold
for an elastic law, because α was eliminated with D; in a history, whose law may flow and whose cells may turn far,
:mod:`toporlogy.fem.mesh.thin_history` finds α. Warped or tapered cells do not hold a constant strain exactly; the error
falls with their size. Long cells with strongly crooked sides are less exact, as those of every shell with four nodes.
"""
from __future__ import annotations

from collections.abc import Iterator
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.fem.mesh.quadrature import QuadratureRule
from toporlogy.references import cite

__all__ = ["ThinCells", "thickness_axis", "wall_axis"]

_SIGNS = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]],
                  float)
_EXTRA = 8                                                                    # strains that no displacement makes


def thickness_axis(X: np.ndarray) -> np.ndarray:
    """(cells,) the direction 0, 1 or 2 of the reference cell in which H8 cells ``X`` (cells, 8, 3) are thinnest."""
    out = np.empty((len(X), 3))
    for i in range(3):
        a, b = X[:, _SIGNS[:, i] < 0], X[:, _SIGNS[:, i] > 0]
        out[:, i] = np.linalg.norm(b.mean(axis=1) - a.mean(axis=1), axis=1)
    return np.asarray(out.argmin(axis=1))


def wall_axis(X: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """(cells,) the direction 0, 1 or 2 of the reference cell that leads through the wall (module notes), of H8 cells
    with the nodes ``cells`` (cells, 8) at ``X`` (cells, 8, 3). Equal ways: the last direction."""
    n = len(cells)
    length = np.empty((n, 3))
    faces = np.empty((n, 3, 2, 4), np.int64)
    for i in range(3):
        low, high = np.flatnonzero(_SIGNS[:, i] < 0), np.flatnonzero(_SIGNS[:, i] > 0)
        length[:, i] = np.linalg.norm(X[:, high].mean(axis=1) - X[:, low].mean(axis=1), axis=1)
        faces[:, i, 0], faces[:, i, 1] = cells[:, low], cells[:, high]
    # a way is a chain of (cell, direction) pairs that are joined where two cells share a face
    _, face = np.unique(np.sort(faces.reshape(-1, 4), axis=1), axis=0, return_inverse=True)
    pair = np.repeat(np.arange(3 * n), 2)
    order = np.argsort(face.ravel(), kind="stable")
    f, p = face.ravel()[order], pair[order]
    same = f[1:] == f[:-1]
    joined = sp.coo_matrix((np.ones(same.sum()), (p[:-1][same], p[1:][same])), shape=(3 * n, 3 * n))
    _, chain = connected_components(joined, directed=False)
    way = np.bincount(chain, length.ravel())[chain].reshape(n, 3)
    return np.asarray(2 - (way[:, ::-1] <= (1.0 + 1e-6) * way.min(axis=1, keepdims=True)).argmax(axis=1))


def _grad(x: np.ndarray) -> np.ndarray:
    """∂N/∂ξ (points, 8, 3) at ``x`` (points, 3)."""
    f = 0.5 * (1.0 + x[:, None, :] * _SIGNS)                                                     # (points, 8, 3)
    d = 0.5 * _SIGNS
    return np.stack([d[:, 0] * f[..., 1] * f[..., 2], f[..., 0] * d[:, 1] * f[..., 2], f[..., 0] * f[..., 1] * d[:, 2]],
                    axis=-1)


def _pairs(X: np.ndarray, x: np.ndarray, axes: tuple[int, int, int], which: tuple[tuple[int, int], ...]) -> np.ndarray:
    """Natural strains e_ij = ∂X/∂i · ∂u/∂j + ∂X/∂j · ∂u/∂i of the displacements u as matrices (cells, points, pairs,
    24); ``axes``: r, s, t in the reference cell; e_ij with i ≠ j is the engineering shear."""
    dN = _grad(x)[:, :, list(axes)]                                                     # (points, 8, 3): r, s, t
    g = np.einsum("pai,cax->cpix", dN, X)                                                 # base vectors (c, p, i, x)
    out = np.empty((len(X), len(x), len(which), 8, 3))
    for k, (i, j) in enumerate(which):
        out[:, :, k] = dN[None, :, :, i, None] * g[:, :, None, j]
        if i != j:
            out[:, :, k] += dN[None, :, :, j, None] * g[:, :, None, i]
    return out.reshape(len(X), len(x), len(which), 24)


def _places(x: np.ndarray, axes: tuple[int, int, int]
            ) -> list[tuple[int, tuple[int, int], np.ndarray, np.ndarray | None]]:
    """Where the natural strains at ``x`` come from: number and directions of each, the reference points at which it is
    taken and their shares (points of ``x``, places); None: at ``x`` itself."""
    y = x[:, list(axes)]                                                                                # r, s, t

    def at(p: Any) -> np.ndarray:
        q = np.zeros((len(p), 3))
        q[:, list(axes)] = p
        return q
    corners = 0.25 * (1.0 + y[:, :1] * [-1, 1, 1, -1]) * (1.0 + y[:, 1:2] * [-1, -1, 1, 1])
    height, level = np.unique(y[:, 2], return_inverse=True)
    own = np.repeat(level[:, None] == np.arange(len(height)), 2, axis=1)                # places at a point's own height
    side = np.tile([-1.0, 1.0], len(height))
    zero, up = np.zeros(len(side)), np.repeat(height, 2)
    return [(0, (0, 0), x, None), (1, (1, 1), x, None), (5, (0, 1), x, None),
            (2, (2, 2), at([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]]), corners),
            (4, (0, 2), at(np.column_stack([zero, side, up])), own * 0.5 * (1.0 + y[:, 1:2] * side)),
            (3, (1, 2), at(np.column_stack([side, zero, up])), own * 0.5 * (1.0 + y[:, :1] * side))]


def _to_space(Ji: np.ndarray) -> np.ndarray:
    """Matrices (…, 6, 6) that make Voigt strains in x, y, z of natural strains rr, ss, tt, st, rt, rs; ``Ji`` (…, 3,
    3): ∂(r, s, t)/∂x."""
    T = np.empty((*Ji.shape[:-2], 6, 6))
    nat = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
    for a, (k, m) in enumerate(((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))):
        for b, (i, j) in enumerate(nat):
            v = Ji[..., i, k] * Ji[..., j, m]
            if i != j:
                v = v + Ji[..., j, k] * Ji[..., i, m]
            if k != m:
                v = v if i != j else 2.0 * v
            elif i != j:
                v = 0.5 * v
            T[..., a, b] = v
    return T


class ThinCells:
    """The strain matrices of thin cells (module notes). ``X`` (cells, 8, 3); ``D`` (6, 6) or one per cell; ``rule``:
    the points of the stiffness; ``axis``: 0, 1 or 2 for every cell, or None for the thinnest direction."""

    def __init__(self, X: np.ndarray, D: np.ndarray, rule: QuadratureRule, axis: np.ndarray | int | None = None
                 ) -> None:
        self.X = np.asarray(X, float)
        n = len(self.X)
        self.axis = thickness_axis(self.X) if axis is None else np.broadcast_to(np.asarray(axis, np.int64), (n,)).copy()
        centre = np.einsum("ai,cax->cix", _grad(np.zeros((1, 3)))[0], self.X)                    # ∂x/∂ξ_i at the centre
        self.detJ0 = np.linalg.det(centre)
        Ji = np.linalg.inv(centre).swapaxes(1, 2)                                                # ∂ξ_i/∂x in rows
        order = np.stack([(self.axis + 1) % 3, (self.axis + 2) % 3, self.axis], axis=1)
        self.T0 = _to_space(np.take_along_axis(Ji, order[:, :, None], axis=1))
        self.points = np.asarray(rule.points, float)
        self.weights = np.asarray(rule.weights, float)
        self.D = np.asarray(D, float)
        self.G, self.Hinv = self._condensed()

    def _by_axis(self, cells: np.ndarray) -> Iterator[tuple[np.ndarray, tuple[int, int, int]]]:
        """Which of ``cells`` have one direction as their thickness, and the directions r, s, t of these."""
        for a in range(3):
            on = np.flatnonzero(self.axis[cells] == a)
            if len(on):
                yield on, ((a + 1) % 3, (a + 2) % 3, a)

    def displaced(self, x: np.ndarray, cells: np.ndarray, about: np.ndarray | None = None) -> np.ndarray:
        """B̃ (len(cells), points, 6, 24) at the reference points ``x``. ``about`` (len(cells), 8, 3): displacements w
        that take the place of the shape, which then makes sym(∇wᵀ ∇u) of u."""
        B = np.empty((len(cells), len(x), 6, 24))
        for on, axes in self._by_axis(cells):
            X = self.X[cells[on]]
            W = X if about is None else about[on]
            e = np.empty((len(on), len(x), 6, 24))
            for k, pair, q, share in _places(x, axes):
                v = _pairs(W, q, axes, (pair,))[:, :, 0]
                e[:, :, k] = v if share is None else np.einsum("pq,cqj->cpj", share, v)
            J = np.einsum("pai,cax->cpix", _grad(x), X)                                             # ∂x/∂ξ_i in rows
            B[on] = _to_space(np.linalg.inv(J).swapaxes(2, 3)[:, :, list(axes)]) @ e                # by ∂(r, s, t)/∂x
        return B

    def more(self, x: np.ndarray, cells: np.ndarray) -> np.ndarray:
        """M (len(cells), points, 6, 8) at the reference points ``x``."""
        M = np.empty((len(cells), len(x), 6, _EXTRA))
        for on, axes in self._by_axis(cells):
            r, s, t = x[:, list(axes)].T
            m = np.zeros((len(x), 6, _EXTRA))
            m[:, 0, 0], m[:, 1, 1], m[:, 5, 2], m[:, 5, 3] = r, s, r, s
            m[:, 2, 4], m[:, 2, 5], m[:, 2, 6], m[:, 2, 7] = t, t * r, t * s, t * r * s
            detJ = np.linalg.det(np.einsum("pai,cax->cpix", _grad(x), self.X[cells[on]]))
            ratio = self.detJ0[cells[on]][:, None] / detJ
            M[on] = ratio[:, :, None, None] * (self.T0[cells[on]][:, None] @ m[None])
        return M

    def _assumed(self, x: np.ndarray, cells: np.ndarray, about: np.ndarray | None = None
                 ) -> tuple[np.ndarray, np.ndarray]:
        """B̃ and M of :meth:`displaced` and :meth:`more`."""
        return self.displaced(x, cells, about), self.more(x, cells)

    def shape_gradient(self, x: np.ndarray, cells: np.ndarray, ue: np.ndarray) -> np.ndarray:
        """∂u/∂x (len(cells), points, 3, 3) of the displacements ``ue`` (len(cells), 8, 3) as they are."""
        dN = _grad(x)
        J = np.einsum("pai,cax->cpix", dN, self.X[cells])
        return np.asarray(np.einsum("cak,pai,cpxi->cpkx", ue, dN, np.linalg.inv(J), optimize=True))

    def _volumes(self, x: np.ndarray, w: np.ndarray, cells: np.ndarray) -> np.ndarray:
        return np.asarray(np.linalg.det(np.einsum("pai,cax->cpix", _grad(x), self.X[cells])) * w)

    def _stiff(self, cells: np.ndarray) -> np.ndarray:
        return np.broadcast_to(self.D, (len(self.X), 6, 6))[cells]

    def _condensed(self) -> tuple[np.ndarray, np.ndarray]:
        """H⁻¹ L (cells, 8, 24) and H⁻¹."""
        n = len(self.X)
        G, Hi = np.empty((n, _EXTRA, 24)), np.empty((n, _EXTRA, _EXTRA))
        for cells in np.array_split(np.arange(n), max(1, n // 2048)):
            B, M = self._assumed(self.points, cells)
            MD = np.einsum("cpki,ckl,cp->cpil", M, self._stiff(cells), self._volumes(self.points, self.weights, cells))
            Hi[cells] = np.linalg.inv(np.einsum("cpil,cplj->cij", MD, M))
            G[cells] = Hi[cells] @ np.einsum("cpil,cplj->cij", MD, B)
        return G, Hi

    @cite("dvorkin_bathe_1984", "betsch_stein_1995", "simo_rifai_1990",
          note="which strains come from where; written down here from the ideas, the formulas are not copied")
    def matrix(self, x: np.ndarray, cells: Any = None, about: np.ndarray | None = None) -> np.ndarray:
        """B (cells, points, 6, 24) of the module notes at the reference points ``x`` of some of the cells. ``about``
        (cells, 8, 3): displacements w; then the matrix that makes the strain sym(∇wᵀ ∇u) of u, which a large rotation
        adds, in the same way."""
        c = np.arange(len(self.X)) if cells is None else np.arange(len(self.X))[cells]
        B, M = self._assumed(np.asarray(x, float), c, about)
        if about is None:
            G = self.G[c]
        else:
            own, N = self._assumed(self.points, c, about)
            G = np.einsum("cil,cpkl,ckm,cpmj,cp->cij", self.Hinv[c], N, self._stiff(c), own,
                          self._volumes(self.points, self.weights, c), optimize=True)
        return np.asarray(B - np.einsum("cpki,cij->cpkj", M, G))

    def prestress(self, s: np.ndarray, cells: Any = None) -> np.ndarray:
        """What the stresses ``s`` (cells, points of the rule, 6) add to the stiffness, ∫ s : sym(∇uᵀ ∇v) with the
        strains of these cells (cells, 24, 24). M does no work on s."""
        c = np.arange(len(self.X)) if cells is None else np.arange(len(self.X))[cells]
        out = np.zeros((len(c), 8, 8))
        x, sw = self.points, s * self._volumes(self.points, self.weights, c)[:, :, None]
        for on, axes in self._by_axis(c):
            Ji = np.linalg.inv(np.einsum("pai,cax->cpix", _grad(x), self.X[c[on]])).swapaxes(2, 3)[:, :, list(axes)]
            own = np.einsum("cpki,cpk->cpi", _to_space(Ji), sw[on])                             # on natural strains
            for k, (i, j), q, share in _places(x, axes):
                dN = _grad(q)[:, :, list(axes)]
                P = np.einsum("qa,qb->qab", dN[:, :, i], dN[:, :, j])
                v = own[:, :, k] if share is None else own[:, :, k] @ share
                out[on] += np.einsum("cq,qab->cab", v, P if i == j else P + P.swapaxes(1, 2))
        return np.asarray(np.einsum("cab,xy->caxby", out, np.eye(3)).reshape(len(c), 24, 24))

    def free(self, e0: np.ndarray, cells: Any = None, x: np.ndarray | None = None) -> np.ndarray:
        """What a free strain ``e0`` (cells, points of the rule, 6) becomes for the stress D (B u − result), at the
        points of the rule or, with ``x``, only what is added to it there."""
        c = np.arange(len(self.X)) if cells is None else np.arange(len(self.X))[cells]
        _, M = self._assumed(self.points, c)
        a = np.einsum("cij,cpkj,ckl,cpl,cp->ci", self.Hinv[c], M, self._stiff(c), e0,
                      self._volumes(self.points, self.weights, c))
        if x is None:
            return np.asarray(e0 - np.einsum("cpki,ci->cpk", M, a))
        return np.asarray(-np.einsum("cpki,ci->cpk", self._assumed(np.asarray(x, float), c)[1], a))
