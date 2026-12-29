"""Laminated shells beyond the first buckling load: moderately large rotations.

:class:`NonlinearShell` takes a :class:`~toporlogy.fem.laminated_shell.LaminatedShell` and adds to its membrane strains
the quadratic terms of the displacement gradient along the surface,

    ε⁰_αβ = (linear part of the element) + ½ u,α · u,β ,

all three displacement components included (Green and Lagrange); curvatures and transverse shear stay linear in the
rotations. This is the theory of von Kármán in the axes of every element: right for deflections of several thicknesses,
as long as the rotations stay below about ten degrees (:attr:`EquilibriumPoint.rotation` reports the largest slope).
The material is linear elastic and the loads keep their direction.

The residual ∫(B + B_n(u))ᵀ (C ε − r_T) dA − λ f − f₀ and its tangent, the geometric stiffness included, go to the
shared solvers of :mod:`toporlogy.solvers.continuation`: load steps, one prescribed displacement, or the arc length for
a path that turns.

**Imperfections** (:func:`imperfect`). A perfect flat panel stays flat until the bifurcation factor of
:meth:`~toporlogy.fem.laminated_shell.LaminatedShell.buckling`. A real one has a shape of its own; the nodes are moved
by a given amplitude along a mode, and the deflection then grows from the start. The factor at which this path reaches a
limit of the strength, or turns, is the answer that the linear analysis cannot give. It depends on the shape and size of
the imperfection, which have to be measured or assumed.

:func:`~toporlogy.solvers.imperfection.southwell` finds the bifurcation factor again from the growing deflection of a
slightly imperfect panel.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.shell import ShellMesh
from toporlogy.solvers.continuation import (ArcLengthSettings, ContinuationPath, arc_length, displacement_control)
from toporlogy.solvers.newton import LinearSolveFailure, Linearization, NewtonSettings, newton

__all__ = ["EquilibriumPoint", "NonlinearShell", "imperfect"]


@dataclass
class EquilibriumPoint:
    """Load ``factor``, displacements ``u`` (6 nn,) and the largest ``rotation`` |∂w/∂x| of the surface [radians]."""

    factor: float
    u: np.ndarray
    rotation: float


class NonlinearShell:
    """The shell of the module notes. ``load``: the forces f (6 nn,) that λ multiplies; ``dead``: f₀, constant forces;
    ``dT0``, ``dT1``: temperature change ΔT₀ + z ΔT₁ of the elements, constant. ``motions`` (6 nn, m): u = T x instead
    of one unknown for every displacement that is not held, for edges that move as one, such as those of a panel
    between the plates of a testing machine; its rows of held displacements have to be zero."""

    def __init__(self, shell: LaminatedShell, load: Any, dead: Any = None, dT0: Any = 0.0, dT1: Any = 0.0,
                 motions: Any = None) -> None:
        self.shell, n = shell, shell.ndof
        self.T: sp.csr_matrix | None = None if motions is None else sp.csr_matrix(motions)
        if self.T is not None and (self.T.shape[0] != n or self.T[shell.fixed].nnz):
            raise ValueError(f"motions: a matrix with {n} rows, those of held displacements zero")
        self.f = np.asarray(load, float).reshape(n)
        self.f0 = np.zeros(n) if dead is None else np.asarray(dead, float).reshape(n)
        self.load = self._down(self.f)
        if not np.any(self.load):
            raise ValueError("NonlinearShell: the load has no component on a free degree of freedom")
        T0, T1 = (np.broadcast_to(np.asarray(v, float), (shell.mesh.ne,)) for v in (dT0, dT1))
        self.rT = np.zeros((shell.mesh.ne, 8))
        if T0.any() or T1.any():
            unit = np.stack([[s.thermal(1.0, 0.0), s.thermal(0.0, 1.0)] for s in shell.sections])
            self.rT = T0[:, None] * unit[shell.section_of, 0] + T1[:, None] * unit[shell.section_of, 1]
        # u,α (3 components × 2 directions) from the 24 values of an element, at the Gauss points
        g = np.stack([p["g"] for p in shell._pts], 1)                                          # (ne, nq, 2, 4)
        self.H = np.zeros((*g.shape[:2], 3, 2, 24))
        for i in range(4):
            for c in range(3):
                self.H[:, :, c, :, 6 * i + c] = g[:, :, :, i]
        self.drill = shell.element_stiffness(np.zeros_like(shell.C))
        self.drill += kn.btcb(shell.Bd[:, :, None, :], (shell.drill * shell.C[:, 2, 2])[:, None, None], shell.dA)

    # ------------------------------------------------------------------------------------------ element level
    def strains(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Generalised strains (ne, nq, 8) with the quadratic terms, and u,α (ne, nq, 3, 2)."""
        ue = np.asarray(u, float)[self.shell.edof]
        e = np.einsum("eqij,ej->eqi", self.shell.B, ue)
        d = np.einsum("eqcaj,ej->eqca", self.H, ue)
        e[..., 0] += 0.5 * (d[..., 0] ** 2).sum(-1)
        e[..., 1] += 0.5 * (d[..., 1] ** 2).sum(-1)
        e[..., 2] += (d[..., 0] * d[..., 1]).sum(-1)
        return e, d

    def resultants(self, u: np.ndarray) -> np.ndarray:
        """[N, M, Q] (ne, nq, 8)."""
        return np.asarray(np.einsum("eij,eqj->eqi", self.shell.C, self.strains(u)[0]) - self.rT[:, None])

    def _element(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        s = self.shell
        e, d = self.strains(u)
        r = np.einsum("eij,eqj->eqi", s.C, e) - self.rT[:, None]
        B = s.B.copy()
        B[:, :, 0] += np.einsum("eqc,eqcj->eqj", d[..., 0], self.H[:, :, :, 0])
        B[:, :, 1] += np.einsum("eqc,eqcj->eqj", d[..., 1], self.H[:, :, :, 1])
        B[:, :, 2] += np.einsum("eqc,eqcj->eqj", d[..., 0], self.H[:, :, :, 1]) + \
            np.einsum("eqc,eqcj->eqj", d[..., 1], self.H[:, :, :, 0])
        fe = kn.bts(B, r, s.dA) + np.einsum("eij,ej->ei", self.drill, np.asarray(u, float)[s.edof])
        N = np.stack([np.stack([r[..., 0], r[..., 2]], -1), np.stack([r[..., 2], r[..., 1]], -1)], -2)
        Ke = kn.btcb(B, s.C, s.dA) + self.drill
        for c in range(3):
            Ke += np.einsum("eqai,eqab,eqbj,eq->eij", self.H[:, :, c], N, self.H[:, :, c], s.dA, optimize=True)
        return fe, Ke

    # ------------------------------------------------------------------------------------------ problem for the solvers
    def _down(self, f: np.ndarray) -> np.ndarray:
        """Forces on all displacements as forces on the unknowns."""
        return np.asarray(f[self.shell.free] if self.T is None else self.T.T @ f)

    def full(self, x: np.ndarray) -> np.ndarray:
        if self.T is not None:
            return np.asarray(self.T @ x)
        u = np.zeros(self.shell.ndof)
        u[self.shell.free] = x
        return u

    def _own(self, start: EquilibriumPoint | None) -> np.ndarray:
        """The unknowns that belong to a point."""
        if start is None:
            return np.zeros(len(self.load))
        if self.T is None:
            return np.asarray(start.u[self.shell.free])
        return np.asarray(spsolve(sp.csc_matrix(self.T.T @ self.T), self.T.T @ start.u))

    def linearize(self, x: np.ndarray, lam: float = 1.0) -> Linearization:
        s = self.shell
        fe, Ke = self._element(self.full(x))
        R = assemble_vector(s.ndof, s.edof, fe) - lam * self.f - self.f0
        K = s.assemble(Ke)
        K = K[s.free][:, s.free].tocsr() if self.T is None else sp.csr_matrix(self.T.T @ K @ self.T)
        K = ((K + K.T) * 0.5).tocsr()
        return Linearization(self._down(R), K, float(abs(K).sum(axis=0).max()), None, {})

    def _factor(self, K: sp.csr_matrix, least: int) -> Factorization:
        if self.T is not None:
            return Factorization(K, "symmetric_indefinite")
        return Factorization(K, "symmetric_indefinite", order=self.shell._order, unknowns=self.shell.free,
                             min_size=least)

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        if "factor" not in lin.aux:
            try:
                lin.aux["factor"] = self._factor(lin.matrix, self.shell._min_ordered)
            except RuntimeError as e:
                raise LinearSolveFailure(str(e)) from e
        out = np.asarray(lin.aux["factor"].solve(np.asarray(rhs, float)))
        if not np.isfinite(out).all():
            raise LinearSolveFailure("the solution is not finite")
        return out

    def stable(self, point: EquilibriumPoint) -> bool:
        """True when the tangent at the displacements and the factor of ``point`` has no negative eigenvalue: a small
        push under this dead load makes a small deflection."""
        return self._factor(self.linearize(self._own(point), point.factor).matrix, 1).report.negative == 0

    # ------------------------------------------------------------------------------------------ paths
    def _point(self, x: np.ndarray, lam: float) -> EquilibriumPoint:
        u = self.full(x)
        d = self.strains(u)[1]
        w = np.einsum("eqca,eqc->eqa", d, np.stack([p["R"][:, 2] for p in self.shell._pts], 1))
        return EquilibriumPoint(float(lam), u, float(np.sqrt((w ** 2).sum(-1)).max()))

    def _points(self, path: ContinuationPath) -> list[EquilibriumPoint]:
        return [self._point(p.x, p.lam) for p in path.points]

    def load_steps(self, factors: Sequence[float], tol: float = 1e-9, max_iter: int = 30,
                   start: EquilibriumPoint | None = None) -> list[EquilibriumPoint]:
        """Equilibria at the load ``factors``, one after the other, from rest or from the point ``start``. Raises where
        there is none."""
        x, out = self._own(start), []
        size = float(np.linalg.norm(self.load))
        # what is there without the load, at the supports too: constant forces, and the thrust of a heated held shell
        s = self.shell
        rest = float(np.linalg.norm(assemble_vector(s.ndof, s.edof, self._element(np.zeros(s.ndof))[0]) - self.f0))
        for lam in factors:
            prob = _Fixed(self, float(lam))
            scale = max(abs(float(lam)) * size, rest, 1e-12 * size)
            # full steps: a new deflection first makes large membrane forces, which the next correction takes back, so
            # the residual has to be allowed to grow at the start
            rules = NewtonSettings(max_iter=max_iter, rtol=tol, divergence=float("inf"), stagnation_window=max_iter + 1)
            res = newton(prob, x, scale, rules, lam)
            if not res.converged:
                raise RuntimeError(f"no equilibrium found at the load factor {lam:g}: {res.record.reason}")
            x = res.x
            out.append(self._point(x, float(lam)))
        return out

    def along(self, dof: int, values: Sequence[float], start: EquilibriumPoint | None = None,
              tol: float = 1e-9) -> list[EquilibriumPoint]:
        """The path on which the displacement ``dof`` takes the ``values`` one after the other; λ is an unknown. With
        ``motions`` it has to be one of the unknowns, alone or together with others that move as much."""
        if self.T is None:
            k = np.flatnonzero(self.shell.free == int(dof))
        else:
            row = self.T[int(dof)]
            k = row.indices[row.data == 1.0] if row.nnz == 1 else np.zeros(0, np.int64)
        if not k.size:
            raise ValueError(f"degree of freedom {dof} is held" + ("" if self.T is None else " or no unknown"))
        lam = 0.0 if start is None else start.factor
        return self._points(displacement_control(self, self._own(start), lam, int(k[0]), values, rtol=tol,
                                                 eta_tol=1e-13))

    def path(self, ds: float, stop: Callable[[EquilibriumPoint], bool], max_steps: int = 200, tol: float = 1e-9,
             start: EquilibriumPoint | None = None, largest: float | None = None) -> list[EquilibriumPoint]:
        """The path by arc length with the first step ``ds`` (norm of the displacement increment) until ``stop``."""
        x0, lam = self._own(start), 0.0 if start is None else start.factor
        s = ArcLengthSettings(ds, ds_max=ds if largest is None else largest, max_steps=max_steps, rtol=tol,
                              eta_tol=1e-13)
        return self._points(arc_length(self, x0, lam, s, lambda x, f: stop(self._point(x, f))))


class _Fixed:
    """One load factor of a :class:`NonlinearShell` for the shared Newton solver."""

    conservative = False

    def __init__(self, owner: NonlinearShell, lam: float) -> None:
        self.owner, self.lam = owner, lam

    def linearize(self, x: np.ndarray) -> Linearization:
        return self.owner.linearize(x, self.lam)

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        return self.owner.solve(lin, rhs)


def imperfect(mesh: ShellMesh, shape: Any, amplitude: float) -> ShellMesh:
    """The mesh with its nodes moved by the translations of ``shape`` (6 nn,), scaled so that the largest is
    ``amplitude``."""
    d = np.asarray(shape, float).reshape(-1, 6)[:, :3]
    size = float(np.linalg.norm(d, axis=1).max())
    if not size > 0.0:
        raise ValueError("the shape does not move any node")
    return ShellMesh(mesh.nodes + d * (amplitude / size), mesh.facets, dict(mesh.node_sets))


