"""Fields from one mesh to another, and what each way keeps.

    t = carry_field(old, T, new, "mass", weight=(rho_c_old, rho_c_new))
    print(t)                                            # integral, extremes, square, distance before and after
    v = carry_cells(old, density, new, bounds=(0, 1))
    f = carry_forces(old, f_old, new)

**Nodal fields** (:func:`carry_field`):

==========  ====================================================================================================
"nodes"     the value of the old field at every new node. Keeps linear fields, extremes, and nothing else: the
            integral drifts, and what is carried to and fro many times becomes flat. For displacements.
"mass"      the new field that is nearest to the old one in ∫ w (·)² dV, then corrected by a linear function so that
            ∫ w u and ∫ w x u are exactly those of the old field: heat, momentum and moment of momentum (w = ρ c, ρ).
            Of all fields of the new mesh it is the best to the order of the element, but it can swing past the old
            extremes beside a jump.
"bounded"   "mass" for elements of the first degree, then every value outside of the bounds is cut and what is
            missing is given to the nodes that have room for it: ∫ w u and the bounds are kept, ∫ w x u no longer.
==========  ====================================================================================================

The integrals over the new cells take the old field at points inside of them. It has kinks there, so they are not exact;
fields of the new mesh are found again exactly all the same, and the correction makes the integrals of the old mesh,
which are exact, those of the new field.

**Cell fields** (:func:`carry_cells`) are means over the new cells, corrected in the same way within the bounds.

**Forces** at nodes (:func:`carry_forces`) are what displacements are not: they go by the transpose of "nodes", so that
they do the same work on every displacement of the new mesh, and their resultant and moment are kept.

Stresses and the state of a plastic part belong together with their law: :mod:`toporlogy.fem.mesh.transfer`."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.transfer import _around

__all__ = ["CarriedField", "carry_cells", "carry_field", "carry_forces"]


@dataclass(frozen=True)
class CarriedField:
    """``values`` on the new mesh; the rest is (before, after), one number for each component: ``integral`` ∫ w u,
    ``moment`` ∫ w x u (dim, components), ``square`` ∫ w u² (twice the kinetic energy for a velocity and w = ρ),
    ``low`` and ``high`` of the nodal (cell) values; ``distance``: √(∫ w (new − old)²) over √(∫ w old²), all
    components together; ``outside``: points of the new mesh that lie beside the old one; ``mass``: ∫ w on both meshes.
    Where these differ, because an interface or a curved border lies elsewhere in the new cells, no field can keep both
    ∫ w u and a constant u: "mass" keeps the integral and changes the constant."""

    values: np.ndarray
    way: str
    integral: tuple[np.ndarray, np.ndarray]
    moment: tuple[np.ndarray, np.ndarray]
    square: tuple[np.ndarray, np.ndarray]
    low: tuple[np.ndarray, np.ndarray]
    high: tuple[np.ndarray, np.ndarray]
    distance: float
    outside: int
    mass: tuple[float, float]

    def __str__(self) -> str:
        def pair(a: tuple[np.ndarray, np.ndarray]) -> str:
            one, two = (np.array2string(np.atleast_1d(v), precision=6, separator=", ") for v in a)
            return f"{one} -> {two}"
        off = self.mass[1] / self.mass[0] - 1.0
        return (f"carried by {self.way}: integral {pair(self.integral)}; square {pair(self.square)}; lowest "
                f"{pair(self.low)}; highest {pair(self.high)}; distance {self.distance:.3g}"
                + (f"; the weights of the two meshes differ by {off:.2g}" if abs(off) > 1e-9 else ""))


class _On:
    """Points of a mesh with weights: for integrals of fields of this mesh, and for values of another one."""

    def __init__(self, mesh: Mesh, degree: int, weight: Any) -> None:
        self.mesh, self.q = mesh, rule(mesh.ref.cell, degree)
        g = kn.geometry(mesh.ref, mesh.cell_points(), self.q)
        w = np.broadcast_to(np.asarray(1.0 if weight is None else weight, float), (mesh.n_cells,))
        if not (np.isfinite(w).all() and (w > 0).all()):
            raise ValueError("weights above 0, one number or one for each cell")
        self.x, self.N, self.dV = g.x, g.N, g.dV * w[:, None]

    def at(self, u: np.ndarray) -> np.ndarray:
        """(cells, points, components) of a nodal field."""
        return np.asarray(np.einsum("qn,enc->eqc", self.N, u[self.mesh.cells]))

    def integrals(self, v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """∫ w v, ∫ w x v (dim, components), ∫ w v² of values at the points."""
        return (np.einsum("eq,eqc->c", self.dV, v), np.einsum("eq,eqi,eqc->ic", self.dV, self.x, v),
                np.einsum("eq,eqc->c", self.dV, v ** 2))


def _nodal(mesh: Mesh, u: Any, n: int, what: str) -> tuple[np.ndarray, bool]:
    v = np.asarray(u, float)
    if v.ndim not in (1, 2) or len(v) != n or not np.isfinite(v).all():
        raise ValueError(f"{what}: {n} finite rows, got {v.shape}")
    return v.reshape(n, -1), v.ndim == 1


def _degree(old: Mesh, new: Mesh) -> int:
    """Of the points in the new cells: more where these are larger than the old ones."""
    size = [float(np.median(np.abs(kn.geometry(m.ref, m.cell_points(), rule(m.ref.cell, 2)).dV.sum(axis=1))))
            ** (1 / m.dim) / m.ref.degree for m in (new, old)]
    n = 4 if new.dim == 2 else 2
    return min(2 * new.ref.degree + max(n, math.ceil(n * size[0] / size[1])), 16 if new.dim == 2 else 10)


def _found(mesh: Mesh, X: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Cells and places in them for many points, in portions."""
    got = [_around(mesh, X[i:i + 40_000]) for i in range(0, max(len(X), 1), 40_000)]
    return np.concatenate([c for c, _, _ in got]), np.concatenate([x for _, x, _ in got]), sum(k for *_, k in got)


def carry_field(old: Mesh, u: Any, new: Mesh, way: str = "mass", weight: tuple[Any, Any] | None = None,
                bounds: tuple[float, float] | None = None) -> CarriedField:
    """A nodal field (nodes,) or (nodes, components) of ``old`` on ``new`` (notes of the module). ``weight``: w on the
    old and on the new mesh, one number or one for each cell; 1 if nothing is given. ``bounds`` for "bounded": the
    extremes of ``u`` if nothing is given."""
    if way not in ("nodes", "mass", "bounded"):
        raise ValueError(f"nodes, mass or bounded, got {way!r}")
    if old.dim != new.dim:
        raise ValueError(f"meshes of dimension {old.dim} and {new.dim}")
    if way == "bounded" and new.ref.degree > 1:
        raise ValueError(f"a field of {new.element} cells is not bounded by its values at the nodes; use the first "
                         "degree")
    U, flat = _nodal(old, u, old.n_nodes, "a field on the old mesh")
    w = weight or (None, None)
    had, has = _On(old, 2 * old.ref.degree + 2, w[0]), _On(new, _degree(old, new), w[1])
    before = had.integrals(had.at(U))
    cell, xi, outside = _found(old, has.x.reshape(-1, new.dim))
    seen = np.einsum("pn,pnc->pc", old.ref.shape(xi), U[old.cells[cell]]).reshape(*has.x.shape[:2], -1)
    if way == "nodes":
        cell, xi, outside = _found(old, new.points)
        V = np.einsum("pn,pnc->pc", old.ref.shape(xi), U[old.cells[cell]])
    else:
        n = new.ref.n_nodes
        rows, cols = np.repeat(new.cells, n, axis=1).ravel(), np.tile(new.cells, (1, n)).ravel()
        Me = np.einsum("eq,qi,qj->eij", has.dV, has.N, has.N)
        lost = np.setdiff1d(np.arange(new.n_nodes), new.cells)                               # nodes of no cell keep 0
        M = sp.csc_matrix((Me.ravel(), (rows, cols)), (new.n_nodes,) * 2) + sp.csc_matrix(
            (np.ones(len(lost)), (lost, lost)), (new.n_nodes,) * 2)
        b = np.zeros((new.n_nodes, U.shape[1]))
        np.add.at(b, new.cells, np.einsum("eq,qi,eqc->eic", has.dV, has.N, seen))
        V = splu(M).solve(b)
        # the linear function that gives the integrals of the old field
        P = np.concatenate([np.ones((*has.x.shape[:2], 1)), has.x - _middle(had)], axis=2)
        A = np.einsum("eq,eqi,eqj->ij", has.dV, P, P)
        got = np.einsum("eq,eqi,eqc->ic", has.dV, P, has.at(V))
        Q = np.concatenate([np.ones((*had.x.shape[:2], 1)), had.x - _middle(had)], axis=2)
        want = np.einsum("eq,eqi,eqc->ic", had.dV, Q, had.at(U))
        c = np.linalg.solve(A, want - got)
        V = V + np.column_stack([np.ones(new.n_nodes), new.points - _middle(had)]) @ c
        if way == "bounded":
            m = np.zeros(new.n_nodes)
            np.add.at(m, new.cells, np.einsum("eq,qi->ei", has.dV, has.N))
            for k in range(V.shape[1]):
                lo, hi = (U[:, k].min(), U[:, k].max()) if bounds is None else bounds
                V[:, k] = _within(V[:, k], m, before[0][k], lo, hi)
    mine = has.at(V)
    after = has.integrals(mine)
    off = float(np.einsum("eq,eqc->", has.dV, (mine - seen) ** 2))
    all_ = max(float(np.einsum("eq,eqc->", has.dV, seen ** 2)), 1e-300)
    return CarriedField(V[:, 0] if flat else V, way, (before[0], after[0]), (before[1], after[1]),
                        (before[2], after[2]), (U.min(axis=0), V.min(axis=0)), (U.max(axis=0), V.max(axis=0)),
                        math.sqrt(off / all_), outside, (float(had.dV.sum()), float(has.dV.sum())))


def _middle(had: _On) -> np.ndarray:
    """The centre of the weights, so that the linear functions are well scaled."""
    return np.asarray(np.einsum("eq,eqi->i", had.dV, had.x) / had.dV.sum())


def _within(v: np.ndarray, m: np.ndarray, total: float, lo: float, hi: float) -> np.ndarray:
    """Values in [lo, hi] with Σ m v = total: cut, and what is missing goes to those that have room, by their room."""
    w = float(m.sum())
    slack = 1e-12 * w * max(abs(lo), abs(hi), 1e-300)
    if not lo * w - slack <= total <= hi * w + slack:
        raise ValueError(f"no field within [{lo:g}, {hi:g}] has the mean {total / w:g}")
    out = np.clip(v, lo, hi)
    for _ in range(3):                                                       # once is enough; the rest is rounding
        miss = total - float(m @ out)
        room = hi - out if miss > 0 else out - lo
        have = float(m @ room)
        if miss == 0.0 or have <= 0.0:
            break
        out = np.clip(out + miss / have * room, lo, hi)
    return np.asarray(out)


def carry_cells(old: Mesh, values: Any, new: Mesh, weight: tuple[Any, Any] | None = None,
                bounds: tuple[float, float] | None = None) -> CarriedField:
    """One value for each cell of ``old`` (cells,) or (cells, components) → means over the cells of ``new``, corrected
    so that ∫ w v stays, within ``bounds`` (the extremes of the old values if nothing is given)."""
    U, flat = _nodal(old, values, old.n_cells, "a field on the old cells")
    w = weight or (None, None)
    had, has = _On(old, 2, w[0]), _On(new, max(6, _degree(old, new)), w[1])
    own = np.repeat(U[:, None], had.dV.shape[1], axis=1)
    before = had.integrals(own)
    cell, _, outside = _found(old, has.x.reshape(-1, new.dim))
    seen = U[cell].reshape(*has.x.shape[:2], -1)
    m = has.dV.sum(axis=1)
    V = np.einsum("eq,eqc->ec", has.dV, seen) / m[:, None]
    for k in range(V.shape[1]):
        lo, hi = (U[:, k].min(), U[:, k].max()) if bounds is None else bounds
        V[:, k] = _within(V[:, k], m, before[0][k], lo, hi)
    mine = np.repeat(V[:, None], has.dV.shape[1], axis=1)
    after = has.integrals(mine)
    off = float(np.einsum("eq,eqc->", has.dV, (mine - seen) ** 2))
    all_ = max(float(np.einsum("eq,eqc->", has.dV, seen ** 2)), 1e-300)
    return CarriedField(V[:, 0] if flat else V, "cells", (before[0], after[0]), (before[1], after[1]),
                        (before[2], after[2]), (U.min(axis=0), V.min(axis=0)), (U.max(axis=0), V.max(axis=0)),
                        math.sqrt(off / all_), outside, (float(had.dV.sum()), float(has.dV.sum())))


def carry_forces(old: Mesh, f: Any, new: Mesh) -> np.ndarray:
    """Forces at the nodes of ``old`` (nodes, components) → at the nodes of ``new`` with the same work on every
    displacement of the new mesh, the same resultant and the same moment."""
    F, flat = _nodal(old, f, old.n_nodes, "forces on the old mesh")
    on = np.flatnonzero(np.abs(F).max(axis=1) > 0.0)
    out = np.zeros((new.n_nodes, F.shape[1]))
    if len(on):
        cell, xi, _ = _found(new, old.points[on])
        np.add.at(out, new.cells[cell], np.einsum("pn,pc->pnc", new.ref.shape(xi), F[on]))
    return out[:, 0] if flat else out
