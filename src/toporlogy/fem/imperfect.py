"""The largest load of a solid whose shape is not quite the drawn one, and what changes it.

The deviation ψ is free of stress: with displacements u from the deviating shape the strain is E(u + ψ) − E(ψ), E
Green's strain on the drawn shape. The whole solid (:class:`~toporlogy.fem.cubic_model.StVKSolid`) is followed,
nothing is expanded; the small energy of :mod:`toporlogy.fem.koiter` is the approximation of this.

**Path** (:meth:`ImperfectStructure.limit`). Not the load is prescribed but the way s = cᵀu along the present direction
of the path. Each state solves ::

    [K  −f] [du/ds]   [0]
    [cᵀ  0] [dλ/ds] = [1],

which is regular at the largest load, and there dλ/ds = 0. A step counts only if the displacements follow the mean of
the rates at its ends and if K has no negative eigenvalue while the load still grows: Newton's method may else end on
another branch, such as the one of a structure that is pressed straight beyond its critical load. When smaller steps
do not help, the structure has left the path sideways, and there is no answer from this path. A Newton iteration on
dλ/ds, with the exact second derivative of λ(s), ends at the limit point itself. It is the first maximum of this path:
whether another branch lies lower is another question.

**What changes the largest load.** At the limit point φ = du/ds is the null vector of K, and any change of the internal
force r moves the load by ::

    dλ = φᵀdr / φᵀf

without a further solution: with respect to the modulus (or the width) of every element, and with respect to the
deviation itself (Wriggers and Simo; the first is in many texts). From the second follows

**the worst deviation of the whole solid** (:meth:`ImperfectStructure.worst`): among all ψ with ψᵀWψ ≤ ε² the load is
stationary where ψ = −εW⁻¹g/√(gᵀW⁻¹g), g = dλ/dψ. The iteration of this equation starts from the worst shape of the
small energy. It finds a worst neighbour, not a proven worst of all.

**In a design loop** the worst deviation belongs to the design, but at its optimum the load does not change with ψ to
first order; so the derivative with ψ held is the derivative of the worst case (Danskin), as long as it is unique.

**Limits.** Elastic, small strains, dead loads. ψ changes the strains, not the volume of the elements: an error of the
order of the strain in the stiffness.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.fem.cubic_model import StVKSolid
from toporlogy.fem.koiter import bordered_solver, second_force, stress_stiffness
from toporlogy.references import cite
from toporlogy.solvers.eigen import ShiftError
from toporlogy.solvers.eigen_count import SpectrumCounter
from toporlogy.solvers.newton import Linearization, LinearSolveFailure

__all__ = ["ImperfectStructure", "LimitPoint"]


@dataclass(frozen=True)
class _Point:
    """State on a path: s = cᵀx, free displacements ``x`` and load, dx/ds, dλ/ds, d²λ/ds²."""

    s: float
    x: np.ndarray
    lam: float
    v: np.ndarray
    l1: float
    l2: float


@dataclass(frozen=True)
class LimitPoint:
    """First maximum of the load: ``load`` λ*, displacements ``u`` (ndof,), ``mode`` φ (ndof,) in which the structure
    gives way, largest displacement of a node 1, and ``curvature`` d²λ/ds² < 0 for u + sφ. ``by_factor`` (ne,):
    derivative of λ* by a factor on the modulus (or width) of each element, their sum is λ*; ``by_shape`` (ndof,): by
    the deviation. ``path`` (steps, 2): largest displacement and load on the way."""

    load: float
    u: np.ndarray
    mode: np.ndarray
    curvature: float
    by_factor: np.ndarray
    by_shape: np.ndarray
    path: np.ndarray


class ImperfectStructure:
    """``solid`` under the dead load λ ``f`` (ndof,) with the deviation ``psi`` (ndof,) of its shape. It also has the
    form that the path follower of :mod:`toporlogy.solvers.continuation` asks for, x being the free displacements."""

    def __init__(self, solid: StVKSolid, f: np.ndarray, psi: np.ndarray) -> None:
        self.solid, self.psi = solid, np.asarray(psi, float).reshape(-1)
        self.f = np.asarray(f, float).reshape(-1)
        self.load = self.f[solid.free]
        if self.psi.shape != (solid.ndof,) or not np.linalg.norm(self.load) > 0.0:
            raise ValueError("a deviation (ndof,) and a load on the free degrees of freedom are required")
        self.Hp = solid._gradient(self.psi)
        self.Sp = self._strain_stress(self.Hp)
        self._Kp = stress_stiffness(solid, self.Sp)

    def _strain_stress(self, H: np.ndarray) -> np.ndarray:
        s = self.solid
        return s._stress(s._voigt(H) + 0.5 * s._voigt(np.einsum("eqki,eqkj->eqij", H, H)))

    def _flux(self, u: np.ndarray) -> np.ndarray:
        """F S at the points for displacements ``u`` (ndof,) from the deviating shape."""
        H = self.solid._gradient(u) + self.Hp
        return (H + np.eye(self.solid.dim)) @ (self._strain_stress(H) - self.Sp)

    def force(self, u: np.ndarray) -> np.ndarray:
        """Internal force (ndof,)."""
        return self.solid._nodal(self._flux(np.asarray(u, float)))

    def tangent(self, u: np.ndarray) -> sp.csr_matrix:
        """(free, free)."""
        return sp.csr_matrix(self.solid.tangent(np.asarray(u, float) + self.psi) - self._Kp)

    # -------------------------------------------------------------------------- for toporlogy.solvers.continuation
    def linearize(self, x: np.ndarray, lam: float) -> Linearization:
        u = self.solid.whole(np.asarray(x, float))
        K = self.tangent(u)
        return Linearization(self.force(u)[self.solid.free] - lam * self.load, K, float(abs(K).sum(axis=0).max()))

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        try:
            return np.asarray(spla.splu(sp.csc_matrix(lin.matrix)).solve(np.asarray(rhs, float)))
        except RuntimeError as e:
            raise LinearSolveFailure(str(e)) from e

    # ------------------------------------------------------------------------------------------------ the limit point
    def _at(self, s: float, c: np.ndarray, x: np.ndarray, lam: float) -> tuple[np.ndarray, float, Any] | None:
        """(free displacements, load, bordered solver) with cᵀx = s, from a start next to it."""
        size = float(np.linalg.norm(self.load))
        q = -self.load[:, None]
        for it in range(15):
            u = self.solid.whole(x)
            r = lam * self.load - self.force(u)[self.solid.free]
            solve = bordered_solver(self.tangent(u), q, c[:, None])
            d, dl = solve(r, np.array([s - float(c @ x)]))
            if not (np.isfinite(d).all() and np.isfinite(dl).all()):
                return None
            x, lam = x + d, lam + float(dl[0])
            if it and float(np.linalg.norm(d)) <= 1e-11 * float(np.linalg.norm(x)) and abs(float(dl[0])) * size <= \
                    1e-11 * max(abs(lam) * size, 1e-300):
                return x, lam, bordered_solver(self.tangent(self.solid.whole(x)), q, c[:, None])
        return None

    def _point(self, s: float, c: np.ndarray, x: np.ndarray, lam: float) -> _Point | None:
        """The state with cᵀx = s next to (x, lam), and the rates of the path there."""
        got = self._at(s, c, x, lam)
        if got is None:
            return None
        x, lam, solve = got
        v, l1 = solve(np.zeros_like(x), np.array([1.0]))
        G = self.solid._gradient(self.solid.whole(v))
        bend = second_force(self.solid, self.solid._gradient(self.solid.whole(x)) + self.Hp, G, G)[self.solid.free]
        return _Point(float(c @ x), x, lam, v, float(l1[0]), float(solve(-bend)[1][0]))

    @staticmethod
    def _sideways(lam: float) -> str:
        return (f"the structure leaves this path sideways at the load {lam:.6g} or before, not at its largest load: "
                "give the deviation a part along that mode")

    def _largest(self, x: np.ndarray) -> float:
        return float(np.linalg.norm(self.solid.whole(x).reshape(-1, self.solid.dim), axis=1).max())

    def _negative(self, x: np.ndarray) -> int:
        try:
            return int(SpectrumCounter(self.tangent(self.solid.whole(x)), self.solid.M).at(0.0).negative)
        except ShiftError:                                                                 # at the limit of stability
            return 0

    def _stable(self, at: LimitPoint) -> bool:
        """Whether the zero eigenvalue of a limit point is the lowest one."""
        M, v = self.solid.M, at.mode[self.solid.free]
        size = float(v @ (self.solid.K @ v)) / float(v @ (M @ v))
        try:
            return SpectrumCounter(self.tangent(at.u), M).below(-1e-3 * size) == 0
        except ShiftError:                                                          # an eigenvalue at this very number
            return False

    def _climb(self, step: float, most: float) -> tuple[list[_Point], np.ndarray, float, list[Any]] | None:
        """From rest to the first point beyond the maximum: (the last two points, direction c of the last step, its
        length, the path), or None when the displacements reach ``most`` before."""
        M = self.solid.M
        x, lam, l1 = np.zeros(self.load.size), 0.0, 1.0
        v = np.asarray(spla.splu(sp.csc_matrix(self.tangent(self.solid.whole(x)))).solve(self.load))
        path, h, unstable = [(0.0, 0.0)], float(step), math.inf
        while True:
            size = math.sqrt(float(v @ (M @ v)))
            v, l1 = v / size, l1 / size
            c = np.asarray(M @ v)
            ds, s = h / self._largest(v), float(c @ x)
            new = self._point(s + ds, c, x + ds * v, lam + ds * l1)
            if new is not None:
                way = new.x - x
                off = float(np.linalg.norm(way - 0.5 * ds * (v + new.v)) / np.linalg.norm(way))
                turn = 1.0 / math.sqrt(float(new.v @ (M @ new.v)))                 # cosine of the angle, as cᵀv = 1
                if off > 0.5 or turn < (0.5 if new.l1 > 0.0 else 0.9):
                    new = None
                elif new.l1 > 0.0 and self._negative(new.x) > 0:
                    unstable, new = new.lam, None
            if new is None:
                h *= 0.5
                if h < 1e-7 * step:
                    if unstable - lam <= 0.01 * abs(lam):
                        raise ValueError(self._sideways(lam))
                    raise RuntimeError(f"the path could not be followed beyond the load {lam:.6g}")
                continue
            path.append((self._largest(new.x), new.lam))
            if new.l1 <= 0.0:
                return [_Point(s, x, lam, v, l1, 0.0), new], c, ds, path
            if path[-1][0] > most:
                return None
            x, lam, v, l1, h = new.x, new.lam, new.v, new.l1, 1.5 * h

    def _top(self, states: list[_Point], c: np.ndarray, reach: float, path: list[Any]) -> LimitPoint | None:
        """Newton's method on dλ/ds = 0 along the direction ``c``, from two points around the maximum, or from one next
        to it with the bound ``reach`` for its steps; None if it does not settle."""
        two = len(states) == 2
        now, was = states[-1], math.inf
        for _ in range(40):
            ds = -now.l1 / now.l2 if now.l2 < 0.0 else math.nan
            x, lam = now.x + ds * now.v, now.lam + ds * now.l1 + 0.5 * ds * ds * now.l2
            if two:
                a, b = states
                if not a.s < now.s + ds < b.s or abs(now.l1) > 0.5 * was:                      # Hermite's cubic instead
                    h = b.s - a.s
                    q = np.array([3.0 * (h * (a.l1 + b.l1) - 2.0 * (b.lam - a.lam)),
                                  2.0 * (3.0 * (b.lam - a.lam) - h * (2.0 * a.l1 + b.l1)), h * a.l1])
                    t = np.roots(q)
                    t = t.real[(np.abs(t.imag) < 1e-9) & (t.real > 0.0) & (t.real < 1.0)]
                    at = min(max(float(t[0]), 0.1), 0.9) if t.size else 0.5
                    x = ((1 + 2 * at) * (1 - at) ** 2 * a.x + at * at * (3 - 2 * at) * b.x
                         + h * at * (1 - at) ** 2 * a.v - h * at * at * (1 - at) * b.v)
                    ds = a.s + at * h - now.s
                    lam = float(a.lam + h * a.l1 * at + 0.5 * q[1] * at ** 2 + q[0] * at ** 3 / 3.0)
            elif not abs(ds) <= reach:
                return None
            was = abs(now.l1)
            new = self._point(now.s + ds, c, x, lam)
            for _ in range(6):                                                    # a shorter step from the last state
                if new is not None:
                    break
                ds *= 0.5
                new = self._point(now.s + ds, c, now.x + ds * now.v, now.lam + ds * now.l1)
            if new is None:
                return None
            path.append((self._largest(new.x), new.lam))
            done = abs(new.s - now.s) * self._largest(new.v) <= 1e-6 * self._largest(new.x) and new.l2 < 0.0
            now = new
            if done:
                return self._answer(now.x, now.lam, now.v, now.l2, path)
            if two:
                states = [new, states[1]] if new.l1 > 0.0 else [states[0], new]
        return None

    def _answer(self, x: np.ndarray, lam: float, v: np.ndarray, l2: float, path: list[Any]) -> LimitPoint:
        so, big = self.solid, self._largest(v)
        u, null = so.whole(x), so.whole(v) / big
        work = float(null[so.free] @ self.load)
        Hu, G = so._gradient(u), so._gradient(null)
        F = Hu + self.Hp + np.eye(so.dim)
        S = self._strain_stress(Hu + self.Hp) - self.Sp
        by_factor = np.einsum("eqij,eqij,eq->e", G, F @ S, so.dV) / work
        T = so._stress(so._voigt(np.einsum("eqki,eqkj->eqij", F, G)))
        return LimitPoint(lam, u, null, l2 / big ** 2, by_factor, so._nodal(G @ S + Hu @ T) / work, np.array(path))

    @cite("wriggers_simo_1990", note="extended systems for limit points; not read. The derivative of the load follows "
                                     "from the null vector (module notes)")
    def limit(self, step: float, start: LimitPoint | None = None, most: float = math.inf) -> LimitPoint | None:
        """The first maximum of the load (module notes), or None when the largest displacement of a node reaches
        ``most`` without one. ``step``: first increment of that displacement, for instance a fifth of the thickness of
        a thin part; ``start``: limit point of a structure that differs little, from which the search begins; if it
        ends at a state that has lost its stability before, the path is followed from rest instead."""
        if not step > 0.0:
            raise ValueError("step > 0 is required")
        if start is not None:
            v = start.mode[self.solid.free]
            c = np.asarray(self.solid.M @ v) / math.sqrt(float(v @ (self.solid.M @ v)))
            x = start.u[self.solid.free]
            now = self._point(float(c @ x), c, x, start.load)
            near = None if now is None else self._top([now], c, step * float(c @ v), [])
            if near is not None and self._stable(near):
                return near
        end = self._climb(step, most)
        if end is None:
            return None
        top = self._top(*end)
        if top is None:
            raise RuntimeError("the limit point did not settle")
        if not self._stable(top):
            raise ValueError(self._sideways(top.load))
        return top

    def worst(self, W: Any, size: float, step: float, start: LimitPoint | None = None, tol: float = 1e-6,
              most: int = 30, reach: float = math.inf) -> tuple[ImperfectStructure, LimitPoint]:
        """(structure, its limit point) with the deviation of ψᵀWψ = ``size``² that takes away most of the load (module
        notes), by iteration from the present one. ``step`` and ``start`` as in :meth:`limit`, ``reach`` as ``most``
        there."""
        lu = spla.splu(sp.csc_matrix(W))
        now, at = self, self.limit(step, start, reach)
        if at is None:
            raise ValueError("this structure has no limit point")
        for _ in range(most):
            g = at.by_shape
            y = np.asarray(lu.solve(g))
            new = ImperfectStructure(self.solid, self.f, -size * y / math.sqrt(float(g @ y)))
            p = new.limit(step, at, reach)
            if p is None or p.load >= at.load and now is not self:
                break
            gain, now, at = at.load - p.load, new, p
            if abs(gain) <= tol * at.load:
                break
        return now, at
