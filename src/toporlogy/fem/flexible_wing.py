"""Wings that give way under the air: the lift they carry then, divergence, and flutter and gusts of the whole wing.

**Two meshes.** The structure is a frame, a shell or a part of any mesh; the air has its own panels or strips. H gives
the upward motion of any point of the wing from the unknowns of the structure (:mod:`toporlogy.fem.interface_map`: the
nearest cross-section of a frame, or the nearest place of a face). Forces go back with Hᵀ, so the air does on the
structure the work that it does on its own panels, and force and moment arrive as they left.

**Air.** :class:`LatticeAir`: vortices and doublets on a :class:`~toporlogy.fem.lifting_surface.LiftingSurface`, for 0 ≤
M < 1. :class:`StripAir`: every strip of the span as a wing without ends, with Theodorsen's forces; for long, straight
wings, and exact for any motion e^{pt}. Both give the steady lift as Lᵀ G R u per dynamic pressure, R: slope ∂z/∂x where
the flow follows the surface, L: motion of the places where the lift acts.

**At rest** (:meth:`FlexibleWing.deflected`): (K − q Lᵀ G R) u = q Lᵀ G (−α) + other loads. **Divergence**
(:meth:`FlexibleWing.divergence`): K u = q Lᵀ G R u. As many slopes as there are panels decide, so the matrix
R K⁻¹ Lᵀ G of their size has the eigenvalues 1/q, and the structure is solved for once. The derivative with respect to
a change of the stiffness is dq = yᵀ dK u / (yᵀ Lᵀ G R u) with the left vector y.

**Swinging** (:meth:`FlexibleWing.in_stream`): the lowest natural modes carry the motion, u = Φ q. Strips give A(s) for
every s. The lattice gives it for s = ik, at the reduced frequencies asked for. Between them it is interpolated, for
growing and falling motions a sum of decays stands in (:meth:`~toporlogy.fem.aeroelastic.RationalAir.fit`), and
``fit_error`` says how far that is off. At the edge of flutter s = ik holds, so speed and frequency there do not depend
on the sum of decays.

Small motions about a flat wing, thin, no separation, no shock waves. The steady lift does not change the modes. Checks:
``docs/foundations/prereg/FD_E03_wings.md``.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.interpolate import CubicSpline

from toporlogy.core.unsteady_airfoil import kussner_lags, sears
from toporlogy.fem.aeroelastic import Aeroelastic, PlateAir, RationalAir
from toporlogy.fem.frame import Frame
from toporlogy.fem.interface_map import MeshFace, interface_map
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.mesh.model import ElasticModel, ModelError
from toporlogy.fem.mesh.mortar import nearest_on_facets
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.solvers.eigen_count import certified_modes
from toporlogy.solvers.linear_system import LinearSolver

__all__ = ["DeflectedWing", "Divergence", "FlexibleWing", "LatticeAir", "StripAir"]


class LatticeAir:
    """The air on ``surface`` at the Mach number ``M`` (module notes)."""

    def __init__(self, surface: LiftingSurface, M: float = 0.0) -> None:
        self.surface, self.M = surface, float(M)
        self.lift_at, self.flow_at = surface.points(0.25), surface.points(0.75)
        # the slope there from the places a quarter of the panel before and behind it
        self.before, self.behind, self.apart = surface.points(0.5), surface.points(1.0), 0.5 * surface.chord

    def steady(self) -> np.ndarray:
        """G (panels, panels): lift of the panels over the dynamic pressure for the slopes ∂z/∂x."""
        return np.asarray(self.surface.area[:, None] * self.surface.pressures(np.eye(len(self.surface)), 0.0, self.M))

    def swinging(self, k: float, slope: np.ndarray, motion: np.ndarray) -> np.ndarray:
        """Lift of the panels for the ``slope`` and the ``motion`` (panels, m) at ω/U = ``k``."""
        return np.asarray(self.surface.area[:, None] * self.surface.pressures(slope + 1j * k * motion, k, self.M))


class StripAir:
    """Strips of the span between the lines ``edges`` (n + 1,), with the front edge at ``x`` and the ``chord`` in the
    middle of each (n,), and the ``slope`` of the lift curve (one, or one for each strip)."""

    def __init__(self, edges: Any, x: Any, chord: Any, slope: Any = 2.0 * math.pi) -> None:
        e = np.asarray(edges, float)
        n = len(e) - 1
        if n < 1 or (np.diff(e) <= 0.0).any():
            raise ValueError("strips: growing edges are required")
        self.y, self.width = 0.5 * (e[1:] + e[:-1]), np.diff(e)
        self.x, self.chord, self.slope = (np.broadcast_to(np.asarray(v, float), (n,)).copy() for v in (x, chord, slope))
        if (self.chord <= 0.0).any():
            raise ValueError("strips: chords > 0 are required")

        def at(part: float) -> np.ndarray:
            return np.column_stack([self.x + part * self.chord, self.y, np.zeros(n)])
        self.lift_at, self.flow_at = at(0.25), at(0.75)
        self.before, self.behind, self.apart = at(0.0), at(1.0), self.chord
        self.middle = at(0.5)

    def steady(self) -> np.ndarray:
        return np.diag(-self.slope * self.chord * self.width)

    def plates(self) -> list[PlateAir]:
        """Each strip as a plate that turns about the middle of its chord."""
        return [PlateAir(0.5 * c, 0.0, a) for c, a in zip(self.chord, self.slope, strict=True)]


@dataclass(frozen=True, eq=False)
class DeflectedWing:
    """Motions ``u`` (unknowns of the structure), ``lift`` of every panel or strip as a force, ``total`` lift and
    ``moment`` about the y axis, the angle ``alpha`` [rad] of the root, and the ``slope`` −∂z/∂x that the wing adds to
    it where the flow follows the surface."""

    u: np.ndarray
    lift: np.ndarray
    total: float
    moment: float
    alpha: float
    slope: np.ndarray


@dataclass(frozen=True, eq=False)
class Divergence:
    """Dynamic pressures ``q`` of static divergence, ascending, ``shapes`` (unknowns, k) and ``left`` vectors on the
    free unknowns, both with their products ``size`` = yᵀ Lᵀ G R u."""

    q: np.ndarray
    shapes: np.ndarray
    free: np.ndarray
    left: np.ndarray
    size: np.ndarray

    def speed(self, rho: float) -> float:
        """The lowest speed; infinite without divergence."""
        return math.sqrt(2.0 * float(self.q[0]) / rho) if len(self.q) else math.inf

    def change(self, dK: Any, i: int = 0) -> float:
        """dq of the ``i``-th for a change ``dK`` of the stiffness on the free unknowns."""
        return float(self.left[:, i] @ (dK @ self.free[:, i]) / self.size[i])


class FlexibleWing:
    """``structure`` under ``air`` (module notes). ``face``: where the skin of a structure other than a frame is: the
    name of a face of an ElasticModel, or a pair (facet element, (faces, nodes) numbers) for others."""

    def __init__(self, structure: Any, air: LatticeAir | StripAir, face: Any = None) -> None:
        self.part, self.air, self.face = structure, air, face
        self.s = structure if isinstance(structure, StructuralModel) else structural_model(structure)
        if self.s.nodes.shape[1] != 3:
            raise ModelError("a wing needs a structure in space")
        self.L = self.lifts(air.lift_at)
        self.R = sp.csr_matrix(sp.diags(1.0 / air.apart) @ (self.lifts(air.behind) - self.lifts(air.before)))
        self._K: LinearSolver | None = None

    # ------------------------------------------------------------------ from one mesh to the other
    def lifts(self, points: np.ndarray) -> sp.csr_matrix:
        """H (points, free unknowns): the upward motion of points of the wing."""
        P = np.asarray(points, float)
        if isinstance(self.part, Frame):
            T = interface_map("section", P, self.part).T[2::3]
        elif isinstance(self.part, ElasticModel) and self.face is not None and not isinstance(self.face, tuple):
            T = interface_map("nearest", P, MeshFace(self.part.mesh, self.part.facets(self.face))).T[2::3]
            T = sp.hstack([T, sp.csr_matrix((len(P), self.s.ndof - T.shape[1]))], format="csr")
        elif isinstance(self.face, tuple):
            kind, faces = str(self.face[0]), np.asarray(self.face[1], np.int64)
            which, N, far, size = nearest_on_facets(kind, self.s.nodes[faces], P)
            if (far > size).any():
                raise ModelError(f"the wing reaches {far.max():.3g} beyond the face of the structure")
            cols = self.s.per_node * faces[which] + 2
            rows = np.broadcast_to(np.arange(len(P))[:, None], cols.shape)
            T = sp.csr_matrix((N.ravel(), (rows.ravel(), cols.ravel())), shape=(len(P), self.s.ndof))
        else:
            raise ModelError("face: a structure that is no frame needs the face that carries the skin")
        T = sp.csr_matrix(T)
        return sp.csr_matrix(T[:, self.s.free] if self.s.follow is None else T @ sp.csr_matrix(self.s.follow))

    def _solve(self, B: np.ndarray) -> np.ndarray:
        """K⁻¹ B."""
        if self._K is None:
            self._K = LinearSolver(self.s.K, "spd", "direct")
        if np.ndim(B) == 1:
            return np.asarray(self._K.solve(B).x)
        return np.column_stack([self._K.solve(b).x for b in np.asarray(B).T])

    # ------------------------------------------------------------------ steady
    def deflected(self, q: float, alpha: float = 0.0, load: np.ndarray | None = None, lift: float | None = None
                  ) -> DeflectedWing:
        """The wing at the dynamic pressure ``q`` and the angle ``alpha`` of its root, under a further ``load`` on all
        unknowns; with ``lift`` the angle is the one that gives this total lift."""
        G = self.air.steady()
        n = len(G)
        own = np.zeros(self.s.K.shape[0]) if load is None else np.asarray(self.s.on_free(np.asarray(load, float)))
        # slopes w = R u, u = K⁻¹ (q Lᵀ G (w − α) + own): a system of the size of the panels
        F = self._solve(np.asarray(self.L.T @ G))
        A = np.eye(n) - q * (self.R @ F)
        first = self._solve(own)
        right = np.column_stack([-q * (self.R @ F) @ np.ones(n), self.R @ first])
        w = np.linalg.solve(A, right)                                             # for α = 1 and for the further load
        per, rest = G @ (w[:, 0] - 1.0), G @ w[:, 1]
        if lift is not None:
            if not q > 0.0:
                raise ValueError("deflected: a lift needs a dynamic pressure > 0")
            alpha = float((lift / q - rest.sum()) / per.sum())
        slope = w[:, 0] * alpha + w[:, 1]
        loads = q * (per * alpha + rest)
        u = q * F @ (slope - alpha) + first
        return DeflectedWing(self.s.on_all(u), loads, float(loads.sum()),
                             float(-(self.air.lift_at[:, 0] * loads).sum()), float(alpha), -slope)

    def divergence(self, k: int = 3) -> Divergence:
        """The ``k`` lowest dynamic pressures at which the wing turns away; none: empty."""
        G = self.air.steady()
        F = self._solve(np.asarray(self.L.T @ G))
        mu, V = sla.eig(self.R @ F)
        big = np.abs(mu).max(initial=0.0)
        on = np.flatnonzero((np.abs(mu.imag) <= 1e-8 * big) & (mu.real > 1e-10 * big))
        on = on[np.argsort(-mu.real[on])][:k]
        q = 1.0 / mu.real[on]
        free = np.column_stack([q[i] * (F @ np.real(V[:, j])) for i, j in enumerate(on)]) if len(on) else np.zeros(
            (self.s.K.shape[0], 0))
        # left vectors: Kᵀ y = q Rᵀ Gᵀ L y, the same small problem with L K⁻ᵀ Rᵀ Gᵀ
        B = self._solve(np.asarray(self.R.T @ G.T))
        nu, W = sla.eig(self.L @ B)
        left = np.empty_like(free)
        for i, v in enumerate(q):
            j = int(np.argmin(np.abs(nu * v - 1.0)))
            left[:, i] = v * (B @ np.real(W[:, j]))
        size = np.array([left[:, i] @ (self.L.T @ (G @ (self.R @ free[:, i]))) for i in range(len(q))])
        return Divergence(q, self.s.on_all(free), free, left, size)

    # ------------------------------------------------------------------ swinging
    def modes(self, k: int) -> tuple[np.ndarray, np.ndarray]:
        """ω² (k,) and mass-normalized shapes (free unknowns, k) of the structure without air."""
        r = certified_modes(self.s.K, self.s.M, k)
        return r.lam[:k], r.Phi[:, :k]

    def in_stream(self, modes: int = 8, b: float | None = None, k: Sequence[float] | None = None, terms: int = 8,
                  rates: Sequence[float] | None = None, gust_terms: int = 12, damping: float = 0.0) -> Aeroelastic:
        """The equations for the lowest ``modes``. ``b``: length of the reduced frequency, default half the largest
        chord. For a lattice ``k``: reduced frequencies at which it is solved, 0 among them, and ``rates`` of the
        decays; for strips ``terms`` of Wagner's function. ``damping``: ratio of every mode without air."""
        lam, Phi = self.modes(modes)
        M, K = np.eye(modes), np.diag(lam)
        C = np.diag(2.0 * damping * np.sqrt(np.maximum(lam, 0.0)))
        if isinstance(self.air, StripAir):
            ref = float(b or 0.5 * self.air.chord.max())
            return self._strips(self.air, M, K, C, Phi, ref, terms, gust_terms)
        surface = self.air.surface
        ref = float(b or 0.5 * np.bincount(surface.strip, surface.chord).max())
        kk = np.unique(np.asarray([0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0] if k is None else k, float))
        if kk[0] != 0.0:
            raise ValueError("in_stream: the reduced frequency 0 is needed among k")
        A = self.forces(Phi, kk / ref)
        fit = RationalAir.fit(kk, A, np.geomspace(max(0.5 * kk[1], 1e-3), kk[-1], 6) if rates is None else np.asarray(
            rates, float))
        between = CubicSpline(kk, A, axis=0)

        def air(s: complex) -> np.ndarray:
            z = complex(s)
            if abs(z.real) <= 1e-12 * abs(z) and 0.0 <= z.imag <= kk[-1]:
                return np.asarray(between(z.imag))
            return fit(z)
        out = Aeroelastic(M, K, air, fit, ref, C)
        out.shapes, out.fit_error = self.s.on_all(Phi), fit.off(kk, A)
        return out

    def forces(self, Phi: np.ndarray, w: Sequence[float] | np.ndarray) -> np.ndarray:
        """A (len(w), m, m): forces of the lattice on the motions ``Phi`` (free unknowns, m) at ω/U = ``w``."""
        assert isinstance(self.air, LatticeAir)
        up, slope, act = self.lifts(self.air.flow_at) @ Phi, self.R @ Phi, self.L @ Phi
        return np.array([act.T @ self.air.swinging(float(q), slope, up) for q in w], complex)

    def _strips(self, air: StripAir, M: np.ndarray, K: np.ndarray, C: np.ndarray, Phi: np.ndarray, ref: float,
                terms: int, gust_terms: int) -> Aeroelastic:
        h, turn = -(self.lifts(air.middle) @ Phi), -(self.R @ Phi)                                  # (strips, modes)
        plates, n = air.plates(), Phi.shape[1]
        both = np.stack([h, turn], axis=1) * np.sqrt(air.width)[:, None, None]                  # (strips, 2, modes)

        def exact(s: complex) -> np.ndarray:
            return np.asarray(sum(B.T @ p(s * p.b / ref) @ B for p, B in zip(plates, both, strict=True)))
        A0, A1, A2 = np.zeros((3, n, n))
        groups: dict[float, list[np.ndarray]] = {}
        for p, B in zip(plates, both, strict=True):
            r, z = p.lags(terms), p.b / ref
            A0, A1, A2 = A0 + B.T @ r.A0 @ B, A1 + z * B.T @ r.A1 @ B, A2 + z * z * B.T @ r.A2 @ B
            for j, x in enumerate(r.rates):                                           # s z + x = z (s + x/z)
                e = B.T @ r.E[:, j] / z
                g = groups.setdefault(float(f"{x / z:.12g}"), [np.zeros((n, n)), np.zeros((n, n))])
                g[0] += np.outer(e, r.F0[j] @ B)
                g[1] += np.outer(e, z * r.F1[j] @ B)
        rates = np.array(sorted(groups))
        lags = RationalAir(A0, A1, A2, np.tile(np.eye(n), (1, len(rates))), np.vstack([groups[x][0] for x in rates]),
                           np.vstack([groups[x][1] for x in rates]), np.repeat(rates, n))
        gust = exact_gust = None
        if np.ptp(air.chord) <= 1e-9 * air.chord.max() and np.ptp(air.x) <= 1e-9 * air.chord.max() and abs(
                0.5 * air.chord[0] / ref - 1.0) < 1e-12:                                    # all strips meet it at once
            force = air.slope * air.chord * air.width
            gust = (np.asarray((self.L @ Phi).T @ force), kussner_lags(gust_terms))

            def exact_gust(s: Any) -> np.ndarray:
                return np.asarray(np.exp(-np.asarray(s)) * sears(s))
        out = Aeroelastic(M, K, exact, lags, ref, C, gust, exact_gust)
        out.shapes, out.fit_error = self.s.on_all(Phi), 0.0
        return out
