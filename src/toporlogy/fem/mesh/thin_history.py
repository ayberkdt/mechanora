"""Thin cells in a history: walls that turn far, and laws that flow in them.

The cells are those of :mod:`toporlogy.fem.mesh.solid_shell`: an H8 for plates and shells whose strains are taken at
chosen places and have eight parts more that no displacement makes. There an elastic law and small turns let these parts
be eliminated once and for all. Here they are found in every state.

**Strains.** With the base vectors G_i of the undeformed and g_i of the deformed cell the natural strains are
½ (g_i · g_j − G_i · G_j), at the same places as the linear ones. With B̃(X) the matrices of the linear strains, made
with the shape X, this is

    Ẽ(u) = ½ (B̃(X + u) + B̃(X)) u,     δẼ = B̃(X + u) δu,     Ê = Ẽ(u) + M α.

A rigid turn has no strain, however large it is. With small displacements Ê = B̃(X) u + M α.

**Law.** A law of large strains is asked with F̂ = Û, Û² = I + 2 Ê: its stress S and stiffness ℂ = ∂S/∂E do not depend
on a turn. True stresses are those of R Û with the rotation R of the displacements at the point.

**The eight more.** α makes the stress do no work on M: ∫ Mᵀ S dV = 0 in every cell. That is solved cell by cell with
Newton's method whenever displacements are tried, starting from the last α and what an elastic wall would add. The
history then sees a cell that has forces and a stiffness like any other,

    f = ∫ B̃ᵀ S dV,     K = ∫ B̃ᵀ ℂ B̃ dV + K(S) − ∫ B̃ᵀ ℂ M dV · (∫ Mᵀ ℂ M dV)⁻¹ · ∫ Mᵀ ℂ B̃ dV,

with B̃ = B̃(X + u) and K(S) = :meth:`~toporlogy.fem.mesh.solid_shell.ThinCells.prestress`.

**Fewer iterations.** A thin wall is a thousand times stiffer in its plane than across it. A correction of the
displacements that is right to first order turns the cells and stretches them in second order, and the stresses of that
stretch are large: the stiffness K(S) that they add at the next iterate has little to do with the solution, and Newton's
method needs twenty rounds for what is nearly a turn. So K(S) is taken with the stresses that the last system of
equations had foreseen, S′ = S + ∂S/∂u δu, not with those that the law says now. They are the same at the solution. This
is Newton's method for displacements and stresses as two unknowns, with the stresses gone from the equations (Magisano,
Leonetti and Garcea 2017); forces, and so the result, do not know of it.

**Yielding through the thickness.** A cell has two points across the wall, at ± t/√12 from its middle. With one cell
the moment of a wall that has yielded all through is 2/√3 = 1.155 of what it should be. With two it is right, and so is
every even number; the first yield at the surface comes a little late with few of them.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

import numpy as np

from toporlogy.core.constitutive import InadmissibleState, TimeStep
from toporlogy.fem.mesh.solid_shell import ThinCells
from toporlogy.references import cite

if TYPE_CHECKING:
    from toporlogy.fem.mesh.history import HistoryProblem

__all__ = ["ThinHistory"]

_ROUNDS = 25
_ENOUGH = 1e-11                                          # work on M over that of the amounts of its parts
_DUST = 1e-14                                                     # strain that is rounding: laws see F, whose size is 1
_BLOCK = 1024                                                                    # cells at once (9 kB of matrices each)
_REMEMBER = 20000                  # more cells than that go without the foreseen stresses, and make their matrices anew


def _tensor(e: np.ndarray) -> np.ndarray:
    """Voigt strains (…, 6) with engineering shear as symmetric tensors."""
    out = np.empty((*e.shape[:-1], 3, 3))
    for v, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))):
        out[..., i, j] = out[..., j, i] = e[..., v] if i == j else 0.5 * e[..., v]
    return out


def _stretch(e: np.ndarray) -> np.ndarray:
    """Û − I = (I + 2 Ê)^½ − I of Voigt strains Ê (…, 6), with all digits of a small strain."""
    if not np.isfinite(e).all():
        raise InadmissibleState("a thin cell is turned inside out")
    w, v = np.linalg.eigh(_tensor(e))
    if not w.min(initial=0.0) > -0.5:
        raise InadmissibleState("a thin cell is turned inside out")
    return np.asarray(np.einsum("...ik,...k,...jk->...ij", v, 2.0 * w / (1.0 + np.sqrt(1.0 + 2.0 * w)), v))


class ThinHistory:
    """The thin cells of a history (module notes): ``cells`` of the mesh, with the strains ``of`` them. ``alpha``
    (cells, 8) belong to the last displacements that were tried."""

    def __init__(self, cells: np.ndarray, of: ThinCells) -> None:
        self.cells, self.of = np.asarray(cells, np.int64), of
        self.every = np.arange(len(self.cells))
        self.M = of.more(of.points, self.every)
        self.still = of.displaced(of.points, self.every) if len(self.cells) <= _REMEMBER else None              # B̃(X)
        self.reset()

    def reset(self) -> None:
        """Back to the undeformed cells."""
        self.alpha = np.zeros((len(self.cells), self.M.shape[-1]))
        self._elastic = np.zeros_like(self.alpha)                           # what an elastic wall has at the same place
        self._kept = self.alpha, self._elastic
        self._moved: tuple[np.ndarray, np.ndarray] | None = None                       # u and B̃(X + u) of the last call
        self._now: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None            # u, S and ∂S/∂u of the last call
        self._from: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None         # the same where K was solved last

    def keep(self, u: np.ndarray) -> None:
        """The displacements ``u``, the last that were tried, are accepted; the next step begins there."""
        self._kept = self.alpha, self._elastic
        self.solved(u)

    def forget(self) -> None:
        """Nothing is foreseen from here on, so that a history that goes on from a checkpoint does the same."""
        self._now = self._from = None

    def back(self) -> None:
        """They are not: go on from the last accepted ones."""
        self.alpha, self._elastic = self._kept

    # ------------------------------------------------------------------ strains
    def _displacements(self, hp: HistoryProblem, u: np.ndarray, rows: np.ndarray) -> np.ndarray:
        return np.asarray(u[hp.cell_dofs[self.cells[rows]]].reshape(len(rows), 8, 3))

    def _strain(self, hp: HistoryProblem, u: np.ndarray, rows: np.ndarray, x: np.ndarray | None = None) -> np.ndarray:
        """Ẽ (rows, points, 6) at the reference points ``x``, None: at those of the stiffness."""
        ue = self._displacements(hp, u, rows)
        still = self.still[rows] if x is None and self.still is not None else self.of.displaced(
            self.of.points if x is None else x, rows)
        e = np.einsum("cpkj,cj->cpk", still, ue.reshape(len(rows), 24), optimize=True)
        if hp.measure == "finite":
            B = self._matrices(hp, u, rows, ue) if x is None else self.of.displaced(x, rows, self.of.X[rows] + ue)
            e = 0.5 * (e + np.einsum("cpkj,cj->cpk", B, ue.reshape(len(rows), 24), optimize=True))
        return np.asarray(e)

    def _matrices(self, hp: HistoryProblem, u: np.ndarray, rows: np.ndarray, ue: np.ndarray) -> np.ndarray:
        """B̃(X + u) at the points of the stiffness, kept for the next question about the same displacements."""
        if self.still is None:
            return self.of.displaced(self.of.points, rows, self.of.X[rows] + ue)
        if self._moved is None or not np.array_equal(self._moved[0], u):
            every = self._displacements(hp, u, self.every)
            self._moved = np.array(u), np.concatenate([self.of.displaced(self.of.points, r, self.of.X[r] + every[r])
                                                       for r in self._blocks()])
        return self._moved[1][rows]

    def _seen(self, hp: HistoryProblem, e: np.ndarray) -> np.ndarray:
        """Strains as the gradients that a law is asked with."""
        return _stretch(e) if hp.measure == "finite" else _tensor(e)

    def gradient(self, hp: HistoryProblem, u: np.ndarray, rows: np.ndarray, x: np.ndarray, alpha: np.ndarray | None
                 ) -> np.ndarray:
        """R Û − I (rows, points, 3, 3) at the reference points ``x``, or the strains if they are small. ``alpha``: of
        the state ``u``, one row for each of the thin cells (None: that of the last displacements that were tried)."""
        a = (self.alpha if alpha is None else alpha)[rows]
        e = self._strain(hp, u, rows, x) + np.einsum("cpki,ci->cpk", self.of.more(x, rows), a)
        H = self._seen(hp, e)
        if hp.measure != "finite":
            return H
        v, _, w = np.linalg.svd(np.eye(3) + self.of.shape_gradient(x, rows, self._displacements(hp, u, rows)))
        return np.asarray(v @ w @ (np.eye(3) + H) - np.eye(3))

    # ------------------------------------------------------------------ state
    def respond(self, hp: HistoryProblem, u: np.ndarray, H: np.ndarray, step: TimeStep, energy: bool, free_strain: Any
                ) -> Any:
        """What the law says of the displacements ``u`` (n,), with α found (module notes). ``H`` (cells of the mesh,
        points, 3, 3): the gradients of the other cells."""
        E, start = np.empty(self.M.shape[:3]), np.empty_like(self.alpha)
        for rows in self._blocks():
            E[rows] = self._strain(hp, u, rows)
            start[rows] = -np.einsum("cij,cpkj,ckl,cpl,cp->ci", self.of.Hinv[rows], self.M[rows], self.of._stiff(rows),
                                     E[rows], hp.dV[self.cells[rows]], optimize=True)
        a = self._kept[0] + start - self._kept[1]
        w = hp.dV[self.cells]
        shape = (hp.ne, hp.nq, 6)
        for _ in range(_ROUNDS):
            H[self.cells] = self._seen(hp, E + np.einsum("cpki,ci->cpk", self.M, a))
            r = hp.respond(hp.model, H.reshape(-1, 3, 3).copy(), hp.store.committed, step, energy, free_strain)
            S = r.stress.reshape(shape)[self.cells]
            C = r.tangent.reshape(*shape, 6)[self.cells]
            left = np.einsum("cpki,cpk,cp->ci", self.M, S, w)
            size = np.einsum("cpki,cpk,cp->c", np.abs(self.M), np.abs(S), w)
            dust = np.einsum("cpki,cp->c", np.abs(self.M), w) * np.abs(C).max(axis=(1, 2, 3))
            if not (np.abs(left).max(axis=1) > _ENOUGH * size + _DUST * dust).any():
                self.alpha, self._elastic = a, start
                return r
            a = a - np.linalg.solve(np.einsum("cpki,cpkl,cplj,cp->cij", self.M, C, self.M, w, optimize=True),
                                    left[..., None])[..., 0]
        raise InadmissibleState("no strains across a thin cell are in balance with its stresses")

    def _blocks(self) -> list[np.ndarray]:
        return np.array_split(self.every, max(1, -(-len(self.every) // _BLOCK)))

    def solved(self, u: np.ndarray) -> None:
        """The system of equations at the displacements ``u`` is about to be solved."""
        now = self._now
        self._from = now if now is not None and np.array_equal(u[:len(now[0])], now[0]) else None

    @cite("magisano_2017", note="the stresses that the last system foresaw in the stiffness; written down here")
    def forces(self, hp: HistoryProblem, u: np.ndarray, S: np.ndarray, C: np.ndarray, fe: np.ndarray,
               Ke: np.ndarray) -> None:
        """Forces and stiffnesses of the thin cells into ``fe`` (cells of the mesh, 24) and ``Ke``; ``S`` and ``C``: of
        all cells."""
        large = hp.measure == "finite"
        remember = large and len(self.cells) <= _REMEMBER
        by_u = np.empty((*self.M.shape[:3], 24)) if remember else None
        last = self._from if remember else None
        for rows in self._blocks():
            c = self.cells[rows]
            B = self._matrices(hp, u, rows, self._displacements(hp, u, rows)) if large else \
                self.of.displaced(self.of.points, rows) if self.still is None else self.still[rows]
            w, M = hp._dVs[c], self.M[rows]
            wC = C[c] * w[:, :, None, None]
            CB = wC @ B
            fe[c] = np.einsum("cpkj,cpk,cp->cj", B, S[c], w, optimize=True)
            K = np.einsum("cpki,cpkj->cij", B, CB, optimize=True)
            CM = wC @ M
            H = np.einsum("cpki,cpkj->cij", M, CM, optimize=True)
            G = np.linalg.solve(H, np.einsum("cpki,cpkj->cij", M, CB, optimize=True))
            K -= np.einsum("cpki,cpkj->cij", B, CM, optimize=True) @ G
            if large:
                s = S[c]
                if by_u is not None:
                    by_u[rows] = C[c] @ (B - M @ G[:, None])
                if last is not None:
                    du = (u[:len(last[0])] - last[0])[hp.cell_dofs[c]]
                    s = last[1][rows] + np.einsum("cpkj,cj->cpk", last[2][rows], du)
                K += self.of.prestress(s * hp.scale[c][:, None, None], rows)
            Ke[c] = K
        self._now = None if by_u is None else (np.array(u), S[self.cells], by_u)

    # ------------------------------------------------------------------ for another process
    def checkpoint(self) -> dict[str, np.ndarray]:
        return {"alpha": self._kept[0], "elastic": self._kept[1]}

    def restore(self, cp: Mapping[str, Any]) -> None:
        self._kept = np.array(cp["alpha"], float), np.array(cp["elastic"], float)
        self.back()
