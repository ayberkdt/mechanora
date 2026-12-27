"""Thin cells: strains of eight-node hexahedra for plates and shells with one or a few cells through the thickness.

An H8 cell that is thin or long is much too stiff in bending: its displacements cannot bend without shear, and
Poisson's ratio cannot make its pressed side thicker. The strains of a thin cell are therefore not those of its
displacements at every point. With natural coordinates r, s in the plane, t through the thickness and the strains
e_ij = g_i · ∂u/∂j + g_j · ∂u/∂i in them (g_i = ∂x/∂i the base vectors):

* transverse shear from the middles of the edges, where bending makes none (Dvorkin and Bathe 1984):
  e_rt = ½ (1 − s) e_rt(0, −1, 0) + ½ (1 + s) e_rt(0, 1, 0), and e_st likewise;
* thickness strain from the four corners of the middle plane, bilinear between them: a curved shell whose cells are flat
  then does not become thicker when it is bent (Betsch and Stein 1995);
* eight more strains M α that no displacement makes, among them e_tt = t, which lets the two sides of a bent plate
  become thinner and thicker, and e_rr = r, e_ss = s, e_rs = (r, s), which let a cell bend in its own plane (Simo and
  Rifai 1990). Their integral over a cell is zero, so a constant stress does no work on them and the patch test stays.

**One strain matrix.** The amounts α follow from the condition that the stress does no work on M: with B̃ the strains of
the first two points, H = ∫ Mᵀ D M dV and L = ∫ Mᵀ D B̃ dV

    α = −H⁻¹ L u,     B = B̃ − M H⁻¹ L,     K = ∫ Bᵀ D B dV = ∫ B̃ᵀ D B̃ dV − Lᵀ H⁻¹ L.

Everything that is made of B stays as it is: stiffness, stresses at any point, estimated errors, buckling and
vibration. A free strain ε₀ (temperature) moves α as well; the stress is D (B u − ε₀ + M H⁻¹ ∫ Mᵀ D ε₀ dV).

**Which way is the thickness?** The direction of the reference cell in which its edges are shortest, chosen for each
cell, or given. Cells need no neighbours of the same kind: faces and unknowns are those of H8.

**What it does not do.** One cell through the thickness has a constant transverse shear; a plate that is ten times as
long as thick is then 0.8 % too stiff. By symmetry two cells do no better, three do. The strains hold for an elastic
law: α was eliminated with D. Warped or tapered cells do not hold a constant strain exactly; the error falls with their
size.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from toporlogy.fem.mesh.quadrature import QuadratureRule
from toporlogy.references import cite

__all__ = ["ThinCells", "thickness_axis"]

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

    def _assumed(self, x: np.ndarray, cells: np.ndarray, about: np.ndarray | None = None
                 ) -> tuple[np.ndarray, np.ndarray]:
        """B̃ and M (len(cells), points, 6, 24 and 8) at the reference points ``x``. ``about`` (len(cells), 8, 3):
        displacements w that take the place of the shape in B̃, which then makes sym(∇wᵀ ∇u) of u."""
        B = np.empty((len(cells), len(x), 6, 24))
        M = np.empty((len(cells), len(x), 6, _EXTRA))
        for a in range(3):
            on = np.flatnonzero(self.axis[cells] == a)
            if not len(on):
                continue
            axes = ((a + 1) % 3, (a + 2) % 3, a)
            X = self.X[cells[on]]
            W = X if about is None else about[on]
            y = x[:, list(axes)]                                                                        # r, s, t

            def at(p: list[list[float]], axes: tuple[int, int, int] = axes) -> np.ndarray:
                """Reference coordinates of points given as r, s, t."""
                q = np.zeros((len(p), 3))
                q[:, list(axes)] = p
                return q
            e = np.empty((len(on), len(x), 6, 24))
            e[:, :, (0, 1, 5)] = _pairs(W, x, axes, ((0, 0), (1, 1), (0, 1)))
            tt = _pairs(W, at([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]]), axes, ((2, 2),))[:, :, 0]
            w = 0.25 * (1.0 + y[:, :1] * [-1, 1, 1, -1]) * (1.0 + y[:, 1:2] * [-1, -1, 1, 1])
            e[:, :, 2] = np.einsum("pq,cqj->cpj", w, tt)
            rt = _pairs(W, at([[0, -1, 0], [0, 1, 0]]), axes, ((0, 2),))[:, :, 0]
            e[:, :, 4] = np.einsum("pq,cqj->cpj", 0.5 * (1.0 + y[:, 1:2] * [-1, 1]), rt)
            st = _pairs(W, at([[-1, 0, 0], [1, 0, 0]]), axes, ((1, 2),))[:, :, 0]
            e[:, :, 3] = np.einsum("pq,cqj->cpj", 0.5 * (1.0 + y[:, :1] * [-1, 1]), st)
            J = np.einsum("pai,cax->cpix", _grad(x), X)                                             # ∂x/∂ξ_i in rows
            Ji = np.linalg.inv(J).swapaxes(2, 3)[:, :, list(axes)]                                  # ∂(r, s, t)/∂x
            B[on] = _to_space(Ji) @ e
            r, s, t = y.T
            m = np.zeros((len(x), 6, _EXTRA))
            m[:, 0, 0], m[:, 1, 1], m[:, 5, 2], m[:, 5, 3] = r, s, r, s
            m[:, 2, 4], m[:, 2, 5], m[:, 2, 6], m[:, 2, 7] = t, t * r, t * s, t * r * s
            ratio = self.detJ0[cells[on]][:, None] / np.linalg.det(J)
            M[on] = ratio[:, :, None, None] * (self.T0[cells[on]][:, None] @ m[None])
        return B, M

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
