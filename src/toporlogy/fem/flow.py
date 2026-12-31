"""Steady incompressible flow with a Brinkman resistance on the grid, and the energy equation carried by it.

Flow. ρ (u·∇)u = ∇·(μ(∇u + ∇uᵀ)) − ∇p − α u, ∇·u = 0: the Navier–Stokes equations in the fluid (α ≈ 0), a porous
resistance that stops the flow in the solid (α large); a design changes α per element (Borrvall & Petersson 2003 for
Stokes flow, Gersborg-Hansen, Sigmund & Haber [gersborg_hansen_2005] for Navier–Stokes; records only, texts not read).
The discretisation follows Alexandersen (2022), whose text and code (BSD-3) were read: bilinear velocity and pressure
with SUPG and PSPG,

    R_u(a) = ∫ α N_a u + μ ∇N_a·(∇u + ∇uᵀ) + ρ N_a (u·∇)u − ∇N_a p + ρ t (u·∇N_a) m,
    R_p(a) = ∫ N_a ∇·u + t ∇N_a·m,        m = α u + ρ (u·∇)u + ∇p,
    t = ((2ρ|u₀|/d)² + (sμ/d²)² + α²)^(−1/2),   d = h √dim the element diagonal, u₀ the velocity at the centre

(t = τ/ρ of that paper, so ρ = 0 gives Stokes flow). The viscous part of the strong residual, which bilinear shape
functions do not have, is missing from m; at an inlet and an outlet this acts like a wrong condition for the pressure
and costs accuracy in proportion to t. s = 24 (``stabilisation``, default) is the diffusive limit of Franca & Frey
(1992) for linear elements, d²/(24μ); Alexandersen's s = 12 gives twice that t and, in a plane channel, 1.5 times the
error of the velocity and twice that of the pressure drop (test NF1c). Written here for quadrilaterals and hexahedra,
integrated with 3 Gauss points per direction, which is exact for every term. The tangent contains the derivative of t.

Heat (:class:`AdvectionHeat`). c u·∇T − ∇·(k∇T) = q with c = ρ c_p per volume, SUPG with
t_T = ((2c|u₀|/d)² + (12k/d²)²)^(−1/2); linear in T, one-way coupled (forced convection: the properties do not depend
on T, no buoyancy).

State vector: velocities (dim per node, node-interleaved), then nodal pressures, then nodal temperatures. The solvers
are sparse LU with a nested-dissection order and an explicit residual check; Newton is :mod:`toporlogy.solvers.newton`
with backtracking, and a density (Reynolds number) continuation when it fails. Both solves have exact discrete
adjoints. Outlets act through the normal traction, so mass is conserved to rounding (:class:`PressureCondition`).
Not modelled: turbulence, unsteady flow, slip, compressibility, temperature-dependent viscosity.
Pre-registered checks: ``docs/foundations/prereg/TMD_T3_flow.md``.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import torch

from toporlogy.core.domain import Domain, require_grid
from toporlogy.fem.heat import element_nodes
from toporlogy.references import cite
from toporlogy.solvers.newton import Linearization, LinearSolveFailure, NewtonSettings, newton
from toporlogy.solvers.ordering import nested_dissection_nodes

__all__ = ["VelocityCondition", "PressureCondition", "Flow", "FlowNotConverged", "AdvectionHeat", "FlowPhysics",
           "ConjugateHeatPhysics", "dissipation", "boundary_nodes", "parabolic_inlet"]


class FlowNotConverged(RuntimeError):
    """Newton failed from the given start, from Stokes flow and along the density continuation."""


@dataclass(frozen=True)
class VelocityCondition:
    """Velocity ``values`` (n_nodes, n_components) of ``components`` at ``nodes``."""

    nodes: np.ndarray
    components: tuple[int, ...]
    values: np.ndarray


@dataclass(frozen=True)
class PressureCondition:
    """Pressure ``value`` at the outlet ``nodes``. Default: as the normal traction −p n on the outlet's faces, so the
    continuity equation holds at every node and the flow leaves what it takes in, to rounding. ``strong``: the nodal
    pressures are fixed (as in Alexandersen's code); their continuity equations are then dropped and a coarse mesh
    loses some of the flow (2 to 5 % on 20 elements, test NF9)."""

    nodes: np.ndarray
    value: float = 0.0
    strong: bool = False


def boundary_nodes(domain: Domain) -> np.ndarray:
    """Nodes on the boundary of the active region (nodes that fewer than 2^dim active elements share)."""
    en = element_nodes(domain, domain.active_elements)
    n = np.bincount(en.ravel(), minlength=domain.nn)
    return np.flatnonzero((n > 0) & (n < 2 ** domain.dim))


def parabolic_inlet(domain: Domain, nodes: np.ndarray, velocity: Sequence[float] | np.ndarray) -> VelocityCondition:
    """``velocity`` (the peak value) times Π 4 s (1 − s) over the axes along which the nodes extend, s ∈ [0, 1] the
    position inside their bounding box: a parabola on an edge, the product of two on a rectangle."""
    X = np.asarray(domain.node_coords(), float)[nodes]
    lo, ext = X.min(axis=0), np.ptp(X, axis=0)
    f = np.ones(len(X))
    for a in np.flatnonzero(ext > 1e-9 * domain.h):
        s = (X[:, a] - lo[a]) / ext[a]
        f *= 4.0 * s * (1.0 - s)
    v = np.asarray(velocity, float)
    if v.shape != (domain.dim,):
        raise ValueError(f"velocity must have {domain.dim} components, got {v.shape}")
    return VelocityCondition(np.asarray(nodes, np.int64), tuple(range(domain.dim)), f[:, None] * v)


class _Grid:
    """Shape functions, connectivity and sparse pattern of ``nf`` unknown fields per node on the active elements."""

    def __init__(self, domain: Domain, fields: Sequence[str]) -> None:
        self.domain, self.dim, self.nn = domain, domain.dim, domain.nn
        self.elements = domain.active_elements
        self.en = element_nodes(domain, self.elements)
        ne, nen = self.en.shape
        dim = self.dim
        blocks, at = [], 0
        self.offset: dict[str, int] = {}
        for f in fields:
            self.offset[f] = at
            if f == "u":
                blocks.append((dim * self.en[:, :, None] + np.arange(dim)).reshape(ne, -1))
                at += dim * self.nn
            else:
                blocks.append(at + self.en)
                at += self.nn
        self.ndof, self.edof = at, np.concatenate(blocks, axis=1)
        # reference element in the grid's corner order: signs of the corners from the node coordinates of one element
        X = np.asarray(domain.node_coords(), float)
        c = X[self.en[0]]
        xi_n = 2.0 * (c - c.min(axis=0)) / domain.h - 1.0
        g, w = np.polynomial.legendre.leggauss(3)
        pts = np.stack(np.meshgrid(*[g] * dim, indexing="ij"), axis=-1).reshape(-1, dim)
        wts = np.prod(np.stack(np.meshgrid(*[w] * dim, indexing="ij"), axis=-1).reshape(-1, dim), axis=1)
        fac = 0.5 * (1.0 + pts[:, None, :] * xi_n[None])                      # (q, a, axis)
        self.N = fac.prod(axis=2)
        self.B = np.empty((len(pts), nen, dim))
        for a in range(dim):
            others = [b for b in range(dim) if b != a]
            self.B[:, :, a] = xi_n[None, :, a] / domain.h * fac[:, :, others].prod(axis=2)
        depth = domain.thickness if dim == 2 else 1.0
        self.w = wts * (0.5 * domain.h) ** dim * depth
        self.diagonal = domain.h * np.sqrt(dim)
        used = np.zeros(self.nn, bool)
        used[self.en] = True
        self.used = used
        # nested dissection of the nodes, all fields of a node together
        order = nested_dissection_nodes([n + 1 for n in domain.shape])
        cols = [dim * order + i for i in range(dim)] if "u" in self.offset else []
        cols += [self.offset[f] + order for f in fields if f != "u"]
        self.order = np.stack(cols, axis=1).ravel()

    def pattern(self, free: np.ndarray) -> None:
        """Assembly map of the element matrices onto the CSC pattern of the free unknowns in elimination order."""
        pos = np.full(self.ndof, -1, np.int64)
        perm = self.order[free[self.order]]
        pos[perm] = np.arange(perm.size)
        n = self.edof.shape[1]
        r, c = pos[np.repeat(self.edof, n, axis=1).ravel()], pos[np.tile(self.edof, (1, n)).ravel()]
        self.keep = np.flatnonzero((r >= 0) & (c >= 0))
        key = c[self.keep] * perm.size + r[self.keep]
        uniq, self.slot = np.unique(key, return_inverse=True)
        self.perm, self.size = perm, perm.size
        self.indices = (uniq % perm.size).astype(np.int32)
        count = np.bincount(uniq // perm.size, minlength=perm.size)
        self.indptr = np.concatenate([[0], np.cumsum(count)]).astype(np.int32)

    def matrix(self, Ke: np.ndarray) -> sp.csc_matrix:
        data = np.bincount(self.slot, weights=Ke.reshape(-1)[self.keep], minlength=self.indices.size)
        return sp.csc_matrix((data, self.indices, self.indptr), shape=(self.size, self.size))

    def vector(self, Re: np.ndarray) -> np.ndarray:
        return np.bincount(self.edof.ravel(), weights=Re.ravel(), minlength=self.ndof)


class _LU:
    """LU of a matrix in elimination order (diagonal preferred as pivot), residual-checked; COLAMD with full partial
    pivoting when the check fails."""

    def __init__(self, A: sp.csc_matrix, tol: float = 1e-9) -> None:
        self.A, self.tol = A, tol
        self.norm = float(abs(A).sum(axis=0).max()) if A.nnz else 0.0
        if not np.isfinite(self.norm):
            raise LinearSolveFailure("the matrix has non-finite entries")
        self._safe = False
        self._factor()

    def _factor(self) -> None:
        try:
            self.lu = spla.splu(self.A, permc_spec="COLAMD") if self._safe else \
                spla.splu(self.A, permc_spec="NATURAL", diag_pivot_thresh=1e-3, options={"SymmetricMode": True})
        except RuntimeError as e:
            if self._safe:
                raise LinearSolveFailure(str(e)) from None
            self._safe = True
            self._factor()

    def solve(self, b: np.ndarray, trans: str = "N") -> np.ndarray:
        A = self.A if trans == "N" else self.A.T
        x = self.lu.solve(b, trans)
        for _ in range(3):
            r = b - A @ x
            eta = float(np.abs(r).max()) / (self.norm * float(np.abs(x).max()) + float(np.abs(b).max()) + 1e-300)
            if np.isfinite(eta) and eta <= 1e-14:
                break
            if not np.isfinite(eta):
                break
            x = x + self.lu.solve(r, trans)
        if not np.isfinite(eta) or eta > self.tol:
            if self._safe:
                raise LinearSolveFailure(f"backward error {eta:.1e}")
            self._safe = True
            self._factor()
            return self.solve(b, trans)
        return x


@cite("alexandersen_2022", "borrvall_petersson_2003", "franca_frey_1992",
      note="SUPG/PSPG weak form and stabilisation parameter; Brinkman resistance and the dissipation functional; the "
           "diffusive limit of the parameter")
class Flow:
    """Navier–Stokes–Brinkman flow (module notes) on a grid ``domain``.

    ``velocity`` / ``pressure``: conditions, applied in order (a later one replaces an earlier one at the same
    unknown). Boundary nodes without a condition are open (zero traction). When the velocity is prescribed on the whole
    boundary the pressure is fixed at one node (its level is free) and the inflow must balance. ``density`` 0: Stokes.
    ``stabilisation``: s of the module notes; 12 reproduces Alexandersen's code.
    """

    not_the_model = ("newton_steps",)

    def __init__(self, domain: Domain, viscosity: float, density: float = 0.0,
                 velocity: Sequence[VelocityCondition] = (), pressure: Sequence[PressureCondition] = (),
                 rtol: float = 1e-10, max_iter: int = 30, stabilisation: float = 24.0) -> None:
        require_grid(domain, "Flow")
        if not (np.isfinite(viscosity) and viscosity > 0 and np.isfinite(density) and density >= 0):
            raise ValueError(f"viscosity > 0 and density >= 0 are required, got {viscosity}, {density}")
        if not (np.isfinite(stabilisation) and stabilisation > 0):
            raise ValueError(f"stabilisation > 0 is required, got {stabilisation}")
        self.stabilisation = float(stabilisation)
        self.domain, self.dim, self.nn = domain, domain.dim, domain.nn
        self.mu, self.rho = float(viscosity), float(density)
        self.settings = NewtonSettings(rtol=float(rtol), eta_tol=1e-15, max_iter=int(max_iter),
                                       line_search="backtracking", merit="residual")
        self.grid = g = _Grid(domain, ("u", "p"))
        dim, nn = self.dim, self.nn
        self.ndof = g.ndof
        fixed = np.zeros(self.ndof, bool)
        value = np.zeros(self.ndof)
        for v in velocity:
            nodes, val = np.asarray(v.nodes, np.int64), np.broadcast_to(np.asarray(v.values, float),
                                                                       (len(v.nodes), len(v.components)))
            if nodes.size == 0 or not g.used[nodes].all():
                raise ValueError("a velocity condition needs nodes of the flow region")
            for j, comp in enumerate(v.components):
                fixed[dim * nodes + comp], value[dim * nodes + comp] = True, val[:, j]
        self.load = np.zeros(self.ndof)
        strong = False
        for pc in pressure:
            nodes = np.asarray(pc.nodes, np.int64)
            if nodes.size == 0 or not g.used[nodes].all():
                raise ValueError("a pressure condition needs nodes of the flow region")
            if pc.strong:
                fixed[dim * nn + nodes], value[dim * nn + nodes] = True, float(pc.value)
                strong = True
            else:
                faces, area = self._faces(nodes)
                share = -float(pc.value) * area / faces.shape[1] * self._normals(faces)
                for a in range(dim):
                    np.add.at(self.load, dim * faces + a, share[:, a, None])
        self.gauge: int | None = None
        rim = boundary_nodes(domain)
        if not strong and fixed[(dim * rim[:, None] + np.arange(dim)).ravel()].all():
            self.gauge = int(np.flatnonzero(g.used)[0])
            fixed[dim * nn + self.gauge] = True
            net = float(self._divergence(value[: dim * nn]))
            size = float(np.abs(value[: dim * nn]).max()) * domain.h ** (dim - 1)
            if abs(net) > 1e-9 * max(size, 1e-300):
                raise ValueError(f"the velocity is prescribed on the whole boundary but the net inflow is {-net:.3g}: "
                                 "add an outlet with a pressure condition")
        off = np.flatnonzero(~g.used)
        fixed[(dim * off[:, None] + np.arange(dim)).ravel()] = True
        fixed[dim * nn + off] = True
        self.free_mask, self.value = ~fixed, value
        self.free = np.flatnonzero(self.free_mask)
        g.pattern(self.free_mask)
        self.scale_floor = 1e-300
        self.newton_steps: list[int] = []
        self._cache: tuple[bytes, np.ndarray, _LU] | None = None

    # ------------------------------------------------------------------ element level
    def _divergence(self, vel: np.ndarray) -> float:
        g = self.grid
        Ue = vel[g.dim * g.en[:, :, None] + np.arange(g.dim)]
        return float(np.einsum("q,qaj,eaj->", g.w, g.B, Ue))

    def _split(self, U: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g = self.grid
        Ue = U[g.edof]
        n = g.dim * g.en.shape[1]
        return Ue[:, :n].reshape(-1, g.en.shape[1], g.dim), Ue[:, n:]

    def _stabilisation(self, alpha: np.ndarray, Ue: np.ndarray, rho: float) -> tuple[np.ndarray, np.ndarray]:
        """(t, u₀) per element."""
        d = self.grid.diagonal
        u0 = Ue.mean(axis=1)
        return (4.0 * rho ** 2 * (u0 ** 2).sum(axis=1) / d ** 2 + (self.stabilisation * self.mu / d ** 2) ** 2
                + alpha ** 2) ** -0.5, u0

    def element_arrays(self, alpha: np.ndarray, U: np.ndarray, rho: float, tangent: bool = True
                       ) -> tuple[np.ndarray, np.ndarray | None]:
        """Residual (ne, nd) and tangent (ne, nd, nd) of the elements, unknowns u then p."""
        g, mu = self.grid, self.mu
        dim, (ne, nen) = g.dim, g.en.shape
        Ue, Pe = self._split(U)
        t, u0 = self._stabilisation(alpha, Ue, rho)
        Ru, Rp = np.zeros((ne, nen, dim)), np.zeros((ne, nen))
        I = np.eye(dim)
        if tangent:
            Kuu, Kup = np.zeros((ne, nen, dim, nen, dim)), np.zeros((ne, nen, dim, nen))
            Kpu, Kpp = np.zeros((ne, nen, nen, dim)), np.zeros((ne, nen, nen))
            dt = -4.0 * rho ** 2 * (t ** 3)[:, None] * u0 / g.diagonal ** 2 / nen       # ∂t/∂U_bk, equal for all b
        for q, w in enumerate(g.w):
            N, B = g.N[q], g.B[q]
            u = np.einsum("a,eai->ei", N, Ue)
            G = np.einsum("aj,eai->eij", B, Ue)
            c = u @ B.T                                                                # u·∇N_a
            Gu = np.einsum("eij,ej->ei", G, u)
            m = alpha[:, None] * u + rho * Gu + Pe @ B
            S = G + np.swapaxes(G, 1, 2)
            wt = w * t
            Ru += w * (N[None, :, None] * (alpha[:, None] * u + rho * Gu)[:, None, :]
                       + mu * np.einsum("aj,eij->eai", B, S) - B[None] * (Pe @ N)[:, None, None])
            Ru += rho * wt[:, None, None] * c[:, :, None] * m[:, None, :]
            Bm = m @ B.T
            Rp += w * N[None] * np.trace(G, axis1=1, axis2=2)[:, None] + wt[:, None] * Bm
            if not tangent:
                continue
            A = alpha[:, None] * N[None] + rho * c                                      # ∂m_i/∂U_bi without G
            sc = w * (alpha[:, None, None] * np.outer(N, N) + mu * (B @ B.T) + rho * N[None, :, None] * c[:, None, :]) \
                + (rho * wt)[:, None, None] * c[:, :, None] * A[:, None, :]
            Kuu += np.einsum("eab,ik->eaibk", sc, I)
            Kuu += w * mu * np.einsum("ak,bi->aibk", B, B)[None]
            na = w * rho * N[None] + rho ** 2 * wt[:, None] * c                          # factor of N_b G_ik
            Kuu += np.einsum("ea,b,eik->eaibk", na, N, G, optimize=True)
            Kuu += np.einsum("e,b,ak,ei->eaibk", rho * wt, N, B, m, optimize=True)
            Kuu += np.einsum("ea,ei,ek->eaik", rho * w * c, m, dt, optimize=True)[:, :, :, None, :]
            Kup += np.einsum("ea,bi->eaib", (rho * wt)[:, None] * c, B) - w * np.einsum("ai,b->aib", B, N)[None]
            Kpu += w * np.einsum("a,bk->abk", N, B)[None]
            Kpu += np.einsum("e,ak,eb->eabk", wt, B, A, optimize=True)
            Kpu += np.einsum("e,ai,eik,b->eabk", rho * wt, B, G, N, optimize=True)
            Kpu += np.einsum("ea,ek->eak", w * Bm, dt)[:, :, None, :]
            Kpp += wt[:, None, None] * (B @ B.T)[None]
        R = np.concatenate([Ru.reshape(ne, -1), Rp], axis=1)
        if not tangent:
            return R, None
        nu = nen * dim
        K = np.empty((ne, nu + nen, nu + nen))
        K[:, :nu, :nu], K[:, :nu, nu:] = Kuu.reshape(ne, nu, nu), Kup.reshape(ne, nu, nen)
        K[:, nu:, :nu], K[:, nu:, nu:] = Kpu.reshape(ne, nen, nu), Kpp
        return R, K

    def resistance_derivative(self, alpha: np.ndarray, U: np.ndarray, lam: np.ndarray, rho: float | None = None
                              ) -> np.ndarray:
        """λᵀ ∂R/∂α_e for every active element."""
        g, rho = self.grid, self.rho if rho is None else rho
        Ue, Pe = self._split(U)
        Lu, Lp = self._split(lam)
        t, _ = self._stabilisation(alpha, Ue, rho)
        ta = -t ** 3 * alpha
        out = np.zeros(len(alpha))
        for q, w in enumerate(g.w):
            N, B = g.N[q], g.B[q]
            u = np.einsum("a,eai->ei", N, Ue)
            G = np.einsum("aj,eai->eij", B, Ue)
            c = u @ B.T
            m = alpha[:, None] * u + rho * np.einsum("eij,ej->ei", G, u) + Pe @ B
            lu, gl = np.einsum("a,eai->ei", N, Lu), Lp @ B
            v = rho * np.einsum("ea,eai->ei", c, Lu) + gl                                # weight of the residual m
            out += w * ((lu * u).sum(axis=1) + ta * (v * m).sum(axis=1) + t * (v * u).sum(axis=1))
        return out

    # ------------------------------------------------------------------ solve
    def _problem(self, alpha: np.ndarray, rho: float) -> Any:
        flow, g = self, self.grid

        class Problem:
            conservative = False

            def full(self, x: np.ndarray) -> np.ndarray:
                U = flow.value.copy()
                U[g.perm] = x
                return U

            def linearize(self, x: np.ndarray) -> Linearization:
                R, K = flow.element_arrays(alpha, self.full(x), rho)
                assert K is not None
                A = g.matrix(K)
                return Linearization((g.vector(R) - flow.load)[g.perm], A, float(abs(A).sum(axis=0).max()))

            def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
                return _LU(lin.matrix).solve(rhs)
        return Problem()

    def solve_numpy(self, alpha: np.ndarray, U0: np.ndarray | None = None) -> np.ndarray:
        """State (u, p) of all nodes for the resistances ``alpha`` (n_active,) > = 0; Newton from ``U0``, then from
        Stokes flow, then along ρ·(0.1, 0.25, 0.5, 0.75, 1)."""
        alpha = np.asarray(alpha, float)
        if alpha.shape != (len(self.grid.elements),) or not (np.isfinite(alpha).all() and (alpha >= 0).all()):
            raise ValueError(f"alpha must have {len(self.grid.elements)} finite values >= 0")
        g = self.grid
        R0, _ = self.element_arrays(alpha, self.value, 0.0, tangent=False)
        scale = max(float(np.linalg.norm((g.vector(R0) - self.load)[g.perm])), self.scale_floor)
        if scale == self.scale_floor:                                      # no flow is driven
            return self.value.copy()
        self.newton_steps = []

        def run(x: np.ndarray, rho: float) -> tuple[bool, np.ndarray]:
            p = self._problem(alpha, rho)
            out = newton(p, x, scale, self.settings)
            self.newton_steps.append(out.record.iterations)
            self._last_reason = out.record.reason
            if out.converged and rho == self.rho and out.lin is not None:
                self._cache = (alpha.tobytes(), out.x, out.lin.matrix)
            return out.converged, out.x
        x = np.zeros(g.size)
        if U0 is not None:
            ok, x1 = run(np.asarray(U0, float)[g.perm], self.rho)
            if ok:
                return _full_state(self, x1)
        ok, x = run(x, 0.0)
        if ok and self.rho > 0:
            ok, x1 = run(x, self.rho)
            if not ok:
                x1 = x
                for s in (0.1, 0.25, 0.5, 0.75, 1.0):
                    ok, x1 = run(x1, s * self.rho)
                    if not ok:
                        break
            x = x1
        if not ok:
            raise FlowNotConverged(f"the flow did not converge ({self._last_reason}); Newton steps per attempt "
                                   f"{self.newton_steps}. Is the flow steady at this Reynolds number?")
        return _full_state(self, x)

    def factor_at(self, alpha: np.ndarray, U: np.ndarray) -> _LU:
        """Factorised tangent at a converged state (the one of the last solve is reused)."""
        c = self._cache
        if c is not None and c[0] == alpha.tobytes() and np.array_equal(c[1], U[self.grid.perm]):
            A = c[2]
        else:
            _, K = self.element_arrays(alpha, U, self.rho)
            assert K is not None
            A = self.grid.matrix(K)
        return A if isinstance(A, _LU) else _LU(A)

    def solve(self, alpha: torch.Tensor, U0: np.ndarray | None = None) -> torch.Tensor:
        """State (ndof,), differentiable in ``alpha``."""
        out: torch.Tensor = _FlowSolve.apply(alpha, self, U0)
        return out

    def velocities(self, U: np.ndarray) -> np.ndarray:
        return np.asarray(U)[: self.dim * self.nn].reshape(self.nn, self.dim)

    def pressures(self, U: np.ndarray) -> np.ndarray:
        return np.asarray(U)[self.dim * self.nn: self.ndof]

    def boundary_flux(self, U: np.ndarray, nodes: np.ndarray) -> float:
        """∫ u·n over the boundary faces whose nodes all belong to ``nodes`` (outward positive)."""
        faces, area = self._faces(np.asarray(nodes, np.int64))
        v = self.velocities(U)[faces].mean(axis=1)                         # (faces, dim): bilinear, exact
        return float((v * self._normals(faces)).sum() * area)

    def _faces(self, nodes: np.ndarray) -> tuple[np.ndarray, float]:
        """(faces × nodes, area) of the boundary faces whose nodes all belong to ``nodes``."""
        from toporlogy.fem.steady_heat import Film, exposed_faces
        f = exposed_faces(self.domain, Film(1.0, 0.0, 0.0, 0.0), nodes, "fixed", name="boundary")
        return f.nodes, float(f.area)

    def _normals(self, faces: np.ndarray) -> np.ndarray:
        """Outward unit normals of boundary faces given by their nodes."""
        X = np.asarray(self.domain.node_coords(), float)
        c = X[faces]
        flat = np.ptp(c, axis=1) < 1e-9 * self.domain.h
        axis = flat.argmax(axis=1)
        n = np.zeros((len(faces), self.dim))
        centres = X[self.grid.en].mean(axis=1)
        from scipy.spatial import cKDTree
        fc = c.mean(axis=1)
        _, e = cKDTree(centres).query(fc)
        n[np.arange(len(faces)), axis] = np.sign((fc - centres[e])[np.arange(len(faces)), axis])
        return n


def _full_state(flow: Flow, x: np.ndarray) -> np.ndarray:
    U = flow.value.copy()
    U[flow.grid.perm] = x
    return U


class _FlowSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, alpha: torch.Tensor, flow: Flow, U0: np.ndarray | None) -> torch.Tensor:
        a = alpha.detach().cpu().double().numpy()
        U = flow.solve_numpy(a, U0)
        ctx.flow, ctx.a, ctx.state, ctx.dtype = flow, a.copy(), U, alpha.dtype
        return torch.from_numpy(U.copy())

    @staticmethod
    def backward(ctx: Any, gU: torch.Tensor) -> tuple[Any, None, None]:
        flow: Flow = ctx.flow
        G, perm = gU.detach().cpu().double().numpy(), flow.grid.perm
        lam = np.zeros(flow.ndof)
        if np.any(G[perm]):
            lam[perm] = flow.factor_at(ctx.a, ctx.state).solve(G[perm], "T")
        return torch.from_numpy(-flow.resistance_derivative(ctx.a, ctx.state, lam)).to(ctx.dtype), None, None


# ------------------------------------------------------------------------------------------------ dissipation
class _Dissipation(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, alpha: torch.Tensor, U: torch.Tensor, flow: Flow) -> torch.Tensor:
        a, u = alpha.detach().cpu().double().numpy(), U.detach().cpu().double().numpy()
        g = flow.grid
        Ue, _ = flow._split(u)
        phi, da, dU = 0.0, np.zeros(len(a)), np.zeros_like(Ue)
        for q, w in enumerate(g.w):
            N, B = g.N[q], g.B[q]
            v = np.einsum("a,eai->ei", N, Ue)
            G = np.einsum("aj,eai->eij", B, Ue)
            S = G + np.swapaxes(G, 1, 2)
            v2 = (v * v).sum(axis=1)
            phi += w * float(0.5 * a @ v2 + 0.5 * flow.mu * (G * S).sum())
            da += 0.5 * w * v2
            dU += w * (N[None, :, None] * (a[:, None] * v)[:, None, :] + flow.mu * np.einsum("aj,eij->eai", B, S))
        gu = np.zeros(len(u))
        gu[: flow.dim * flow.nn] = np.bincount((g.dim * g.en[:, :, None] + np.arange(g.dim)).ravel(),
                                               weights=dU.ravel(), minlength=flow.dim * flow.nn)
        ctx.da, ctx.dU, ctx.dtype = da, gu, alpha.dtype
        return torch.tensor(phi, dtype=torch.float64)

    @staticmethod
    def backward(ctx: Any, s: torch.Tensor) -> tuple[Any, Any, None]:
        return s * torch.from_numpy(ctx.da).to(ctx.dtype), s * torch.from_numpy(ctx.dU), None


def dissipation(flow: Flow, alpha: torch.Tensor, U: torch.Tensor) -> torch.Tensor:
    """φ = ∫ ½ α u·u + ½ μ ∇u : (∇u + ∇uᵀ), the functional of Borrvall & Petersson: half of the dissipated power."""
    out: torch.Tensor = _Dissipation.apply(alpha, U, flow)
    return out


# ------------------------------------------------------------------------------------------------ energy equation
class AdvectionHeat:
    """Advection and conduction of heat by a given velocity field (module notes): ``capacity`` c = ρ c_p per volume,
    ``fixed`` nodes at temperatures ``values``; :meth:`solve` for element conductivities, a flow state and nodal heat
    inputs. Boundary parts without a fixed temperature carry no conductive flux (an outlet lets c T u·n through)."""

    def __init__(self, flow: Flow, capacity: float, fixed: np.ndarray, values: Any) -> None:
        if not (np.isfinite(capacity) and capacity >= 0):
            raise ValueError(f"capacity >= 0 is required, got {capacity}")
        self.flow, self.c = flow, float(capacity)
        self.grid = g = _Grid(flow.domain, ("T",))
        nodes = np.asarray(fixed, np.int64).reshape(-1)
        if nodes.size == 0 or not g.used[nodes].all():
            raise ValueError("the energy equation needs at least one node of the part with a fixed temperature")
        self.value = np.zeros(g.ndof)
        self.value[nodes] = np.broadcast_to(np.asarray(values, float), nodes.shape)
        free = g.used.copy()
        free[nodes] = False
        self.fixed_nodes = np.unique(nodes)
        g.pattern(free)
        self.reference_temperature = float(self.value[self.fixed_nodes].min())

    def _elements(self, k: np.ndarray, U: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(K_e, t_T, u₀)."""
        g, c0 = self.grid, self.c
        Ue, _ = self.flow._split(U)
        u0 = Ue.mean(axis=1)
        d = g.diagonal
        t = (4.0 * c0 ** 2 * (u0 ** 2).sum(axis=1) / d ** 2 + (12.0 * k / d ** 2) ** 2) ** -0.5
        K = np.zeros((len(k), g.en.shape[1], g.en.shape[1]))
        for q, w in enumerate(g.w):
            N, B = g.N[q], g.B[q]
            a = c0 * (np.einsum("a,eai->ei", N, Ue) @ B.T)                                # c u·∇N
            K += w * (N[None, :, None] * a[:, None, :] + k[:, None, None] * (B @ B.T)[None]
                      + (t[:, None] * a)[:, :, None] * a[:, None, :])
        return K, t, u0

    def solve_numpy(self, k: np.ndarray, U: np.ndarray, Q: np.ndarray) -> np.ndarray:
        g = self.grid
        K, _, _ = self._elements(k, U)
        self._lu = _LU(g.matrix(K))
        self._key = (k.tobytes(), U.tobytes())
        rhs = Q - g.vector(np.einsum("eab,eb->ea", K, self.value[g.en]))
        T = self.value.copy()
        T[g.perm] = self._lu.solve(rhs[g.perm])
        return T

    def solve(self, k: torch.Tensor, U: torch.Tensor, Q: np.ndarray) -> torch.Tensor:
        """Nodal temperatures (nn,), differentiable in ``k`` and in the flow state ``U``."""
        out: torch.Tensor = _HeatSolve.apply(k, U, self, Q)
        return out

    def adjoint(self, k: np.ndarray, U: np.ndarray, T: np.ndarray, G: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(dJ/dk, dJ/dU) for dJ/dT = ``G``."""
        g, c0, flow = self.grid, self.c, self.flow
        if getattr(self, "_key", None) != (k.tobytes(), U.tobytes()):
            K, _, _ = self._elements(k, U)
            self._lu, self._key = _LU(g.matrix(K)), (k.tobytes(), U.tobytes())
        lam = np.zeros(g.ndof)
        lam[g.perm] = self._lu.solve(G[g.perm], "T")
        Ue, _ = flow._split(U)
        Te, Le = T[g.en], lam[g.en]
        d, nen = g.diagonal, g.en.shape[1]
        u0 = Ue.mean(axis=1)
        t = (4.0 * c0 ** 2 * (u0 ** 2).sum(axis=1) / d ** 2 + (12.0 * k / d ** 2) ** 2) ** -0.5
        dk, dt, dUe = np.zeros(len(k)), np.zeros(len(k)), np.zeros_like(Ue)
        for q, w in enumerate(g.w):
            N, B = g.N[q], g.B[q]
            u = np.einsum("a,eai->ei", N, Ue)
            gT, gL, l = Te @ B, Le @ B, Le @ N
            aT, aL = c0 * (u * gT).sum(axis=1), c0 * (u * gL).sum(axis=1)
            dk += w * (gT * gL).sum(axis=1)
            dt += w * aT * aL
            du = c0 * ((l + t * aL)[:, None] * gT + (t * aT)[:, None] * gL)
            dUe += w * N[None, :, None] * du[:, None, :]
        dk += dt * (-t ** 3 * (12.0 / d ** 2) ** 2 * k)
        dUe += (dt * (-4.0 * c0 ** 2 * t ** 3 / d ** 2) / nen)[:, None, None] * u0[:, None, :]
        gU = np.zeros(flow.ndof)
        gU[: flow.dim * flow.nn] = np.bincount((g.dim * g.en[:, :, None] + np.arange(g.dim)).ravel(),
                                               weights=dUe.ravel(), minlength=flow.dim * flow.nn)
        return -dk, -gU

    def advected_heat(self, U: np.ndarray, T: np.ndarray, k: np.ndarray, Q: np.ndarray) -> dict[str, float]:
        """Heat that enters at the fixed temperatures (reaction) and the input ``Q``; their sum leaves through the open
        boundary: ``outflow`` = Σ_a R_a without the constraint of the fixed nodes, i.e. ∮ c T u·n of the scheme."""
        g = self.grid
        K, _, _ = self._elements(k, U)
        r = g.vector(np.einsum("eab,eb->ea", K, T[g.en])) - Q
        return {"reaction": float(r[self.fixed_nodes].sum()), "input": float(Q.sum()),
                "outflow": float(g.vector(np.einsum("eab,eb->ea", K, T[g.en])).sum())}


class _HeatSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, k: torch.Tensor, U: torch.Tensor, heat: AdvectionHeat, Q: np.ndarray) -> torch.Tensor:
        kn, un = k.detach().cpu().double().numpy(), U.detach().cpu().double().numpy()
        T = heat.solve_numpy(kn, un, Q)
        ctx.heat, ctx.k, ctx.state, ctx.T, ctx.dtype = heat, kn.copy(), un.copy(), T, k.dtype
        return torch.from_numpy(T.copy())

    @staticmethod
    def backward(ctx: Any, gT: torch.Tensor) -> tuple[Any, Any, None, None]:
        dk, dU = ctx.heat.adjoint(ctx.k, ctx.state, ctx.T, gT.detach().cpu().double().numpy())
        return torch.from_numpy(dk).to(ctx.dtype), torch.from_numpy(dU), None, None


# ------------------------------------------------------------------------------------------------ Study physics
class FlowPhysics:
    """Study physics ``flow``: resistance α_e = ``alpha_max`` · E_e / ``E0`` with E from the study's interpolation (RAMP
    in x̄ is the usual choice), so a full element (x̄ = 1) is solid and an empty one fluid. The state is (u, p),
    (ndof, 1). Every evaluation starts Newton from the last converged state (``warm_start``)."""

    name = "flow"
    needs_density = False
    assumes = ("steady_flow",)

    def __init__(self, flow: Flow, alpha_max: float, E0: float = 1.0, warm_start: bool = True) -> None:
        for key, v in (("alpha_max", alpha_max), ("E0", E0)):
            if not (np.isfinite(float(v)) and float(v) > 0):
                raise ValueError(f"{key} > 0 is required, got {v}")
        self.flow, self.domain = flow, flow.domain
        self.alpha_max, self.E0, self.warm_start = float(alpha_max), float(E0), bool(warm_start)
        self.state_dofs = flow.ndof
        self.state_loads = np.zeros((flow.ndof, 1))
        self.last: np.ndarray | None = None
        self.n_solves = 0

    @property
    def free(self) -> np.ndarray:
        """Unknowns of the state that no condition fixes."""
        return self.flow.free

    def resistance(self, E_active: torch.Tensor) -> torch.Tensor:
        return E_active * (self.alpha_max / self.E0)

    def _flow_state(self, E_active: torch.Tensor) -> torch.Tensor:
        U = self.flow.solve(self.resistance(E_active), self.last if self.warm_start else None)
        self.last = U.detach().numpy().copy()
        self.n_solves += 1
        return U

    def solve(self, E_active: torch.Tensor, F: Any) -> torch.Tensor:
        return self._flow_state(E_active)[:, None]

    def point_fields(self, U: np.ndarray) -> dict[str, np.ndarray]:
        """Nodal fields of a state for output files: ``velocity`` (three components), ``pressure``, and
        ``temperature`` with conjugate heat."""
        f = self.flow
        u = np.asarray(U, float).reshape(-1)
        v = np.zeros((f.nn, 3))
        v[:, : f.dim] = f.velocities(u)
        out = {"velocity": v, "pressure": f.pressures(u).copy()}
        if u.size > f.ndof:
            out["temperature"] = u[f.ndof:].copy()
        return out

    def describe(self) -> list[str]:
        """Lines for ``toporlogy validate``."""
        f = self.flow
        v = f.velocities(f.value)
        speed = float(np.sqrt((v ** 2).sum(axis=1)).max())
        out = [f"fluid: viscosity {f.mu:g}, density {f.rho:g}" + (" (Stokes flow)" if f.rho == 0 else ""),
               f"largest prescribed velocity {speed:g}; resistance of the solid {self.alpha_max:g}"]
        if f.gauge is not None:
            out.append("closed domain: pressure fixed at one node")
        return out


class ConjugateHeatPhysics(FlowPhysics):
    """Study physics ``conjugate_heat``: :class:`FlowPhysics` and the energy equation in fluid and solid with
    k_e = k_f + (k_s − k_f) x̄/(1 + q (1 − x̄)). The state is (u, p, T), ((dim + 2) nn, 1); ``Q`` the nodal heat
    input."""

    name = "conjugate_heat"
    needs_density = True

    def __init__(self, flow: Flow, heat: AdvectionHeat, Q: np.ndarray, alpha_max: float, k_fluid: float,
                 k_solid: float, q: float = 0.0, E0: float = 1.0, warm_start: bool = True) -> None:
        super().__init__(flow, alpha_max, E0, warm_start)
        if not (k_fluid > 0 and k_solid > 0 and q >= 0):
            raise ValueError(f"k_fluid > 0, k_solid > 0 and q >= 0 are required, got {k_fluid}, {k_solid}, {q}")
        self.heat, self.k_fluid, self.k_solid, self.q = heat, float(k_fluid), float(k_solid), float(q)
        self.temperature_offset = flow.ndof
        self.state_dofs = flow.ndof + flow.nn
        Q = np.asarray(Q, float).reshape(-1)
        if Q.shape != (flow.nn,):
            raise ValueError(f"Q must have one value per node ({flow.nn})")
        self.state_loads = np.concatenate([np.zeros(flow.ndof), Q])[:, None]

    @property
    def free(self) -> np.ndarray:
        """Unknowns of the state that no condition fixes."""
        return np.concatenate([self.flow.free, self.temperature_offset + np.sort(self.heat.grid.perm)])

    @property
    def reference_temperature(self) -> float:
        """The coldest prescribed temperature (usually the inlet's)."""
        return self.heat.reference_temperature

    def conductivities(self, x_active: torch.Tensor) -> torch.Tensor:
        return self.k_fluid + (self.k_solid - self.k_fluid) * x_active / (1.0 + self.q * (1.0 - x_active))

    def solve(self, E_active: torch.Tensor, F: Any,
              x_active: torch.Tensor | None = None) -> torch.Tensor:
        if x_active is None:
            raise ValueError("conjugate_heat needs the physical density of the active elements (needs_density)")
        U = self._flow_state(E_active)
        Q = np.asarray(F, float)[self.temperature_offset:, 0]
        T = self.heat.solve(self.conductivities(x_active), U, Q)
        return torch.cat([U, T])[:, None]

    def describe(self) -> list[str]:
        h = self.heat
        t = h.value[h.fixed_nodes]
        return [*super().describe(), f"heat: input {float(self.state_loads.sum()):.6g}, conductivity {self.k_fluid:g} "
                f"(fluid) and {self.k_solid:g} (solid), capacity {h.c:g} per volume",
                f"fixed temperature {t.min():g} ... {t.max():g} at {len(t)} nodes"]
