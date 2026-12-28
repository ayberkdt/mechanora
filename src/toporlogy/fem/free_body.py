"""Linear elasticity of a body that nothing holds: the loads are balanced by the inertia of the design itself.

A launcher in flight, a satellite under its thruster, a part in a drop: the loads accelerate the body, and every piece
of it is loaded by its own inertia. With the rigid motions R that the body is free to make (all of them, or those that
a symmetry plane leaves) the state is the solution of the symmetric system

    [ K     M R ] [ U ]   [ F ]
    [ RᵀM    0  ] [ α ] = [ 0 ] ,

because the first row times Rᵀ gives (RᵀMR) α = RᵀF: α is the rigid acceleration, F − MRα has no resultant, and RᵀMU = 0
measures the displacement in the mean axes of the body (:mod:`toporlogy.fem.body_motion`). It is found with the ordinary
stiffness on supports that hold the body without redundancy; those carry nothing, whichever they are.

**Derivatives.** The system is symmetric, so the adjoint (λ, β) of a response with the derivative g = ∂J/∂U is the same
solution for the load g, and

    dJ = −λᵀ dK U − λᵀ dM (R α) − (R β)ᵀ dM U .

The centre of mass, the inertia tensor and α move with the design, and no term for them is missing: they enter through
RᵀMU = 0 and RᵀMλ = 0. For the compliance FᵀU = (F − MRα)ᵀU no further solution is needed, λ = U and β = α.

**Limits.** Steady rigid acceleration of a body at rest: no centrifugal load of a spin, no vibration after a sudden load
(the largest dynamic answer to a sudden load is up to twice the steady one). Small strains. Grey material weighs more
than it carries under SIMP (E/ρ ∝ x̄^(p−1)); use the two-range laws of :mod:`toporlogy.optimization.dynamics`.
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import torch

from toporlogy.core.domain import Domain, require_grid
from toporlogy.fem.body_motion import determinate_supports, rigid_motions
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.modal import element_mass

__all__ = ["FreeBodyElasticity"]


class FreeBodyElasticity:
    """Study physics ``free_body`` (module notes) on the regular grid. ``mass``: module x̄ → density per element.
    ``fixed``: degrees of freedom that are really held (a symmetry plane), none by default; the other arguments as
    for :class:`~toporlogy.fem.elastic.Elasticity`. ``held``: the degrees of freedom that hold the free motions
    during the solution."""

    name = "free_body"
    needs_density = True
    assumes = ("linear_elastic", "small_displacements", "quasi_static")

    def __init__(self, domain: Domain, mass: Any, fixed: Sequence[int] | np.ndarray = (), nu: float = 0.3,
                 element: str | None = None, solver: Any = None, elasticity: np.ndarray | None = None) -> None:
        require_grid(domain, "FreeBodyElasticity")
        dim, X, dofs = domain.dim, np.asarray(domain.node_coords(), float), domain.active_dofs
        fixed = np.unique(np.asarray(fixed, np.int64))
        about = X[np.unique(dofs // dim)].mean(axis=0)
        R = rigid_motions(X, about)
        self._size = float(np.abs(R[dofs]).max())
        R[:, dim:] /= self._size
        out = np.ones(domain.ndof, bool)
        out[dofs] = False
        R[out] = 0.0
        self._about, self._motions = about, np.eye(R.shape[1])
        if fixed.size:                                                          # motions that the real supports leave
            _, s, Vt = np.linalg.svd(R[fixed])
            self._motions = Vt[int((s > 1e-9 * max(float(s[0]), 1e-300)).sum()):].T
        if not self._motions.shape[1]:
            raise ValueError("free_body: the supports hold the body in every direction; use physics elasticity")
        self.R = R @ self._motions
        self.R[np.abs(self.R) < 1e-14] = 0.0
        rows = np.setdiff1d(dofs, fixed)
        self.held = rows[determinate_supports(self.R[rows])]
        self.fixed = fixed
        self.mech = Elasticity(domain, np.union1d(fixed, self.held), nu=nu, element=element, solver=solver,
                               elasticity=elasticity)
        self.domain, self.mass = domain, mass
        self._scale = domain.h ** 3 if dim == 3 else domain.thickness * domain.h ** 2
        self._me = element_mass(dim) * self._scale
        self.point_mass = np.zeros(domain.ndof)
        self.last_acceleration: tuple[np.ndarray, np.ndarray] | None = None

    # what the responses of a state read from an elastic model
    @property
    def solver(self) -> Any:
        return self.mech.solver

    @property
    def free(self) -> np.ndarray:
        return self.mech.free

    @property
    def n_solves(self) -> int:
        return self.mech.n_solves

    def add_point_mass(self, nodes: Sequence[int] | np.ndarray, mass: float) -> None:
        """Mass ``mass`` on each of ``nodes`` in every direction: equipment that the body carries."""
        n = np.asarray(nodes, np.int64).reshape(-1)
        for c in range(self.domain.dim):
            np.add.at(self.point_mass, self.domain.dim * n + c, float(mass))

    # ------------------------------------------------------------------ NumPy
    def mass_times(self, rho: np.ndarray, V: np.ndarray) -> np.ndarray:
        """M V (ndof, k) for the densities ``rho`` of the active elements."""
        m = self.mech
        out = np.empty_like(V)
        for c in range(V.shape[1]):
            w = np.asarray(rho, float)[:, None] * (V[:, c][m.edof] @ self._me)
            out[:, c] = np.bincount(m.edof.ravel(), weights=w.ravel(), minlength=self.domain.ndof)
        return out + self.point_mass[:, None] * V

    def _solve(self, rho: np.ndarray, F: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(U, α) of the module notes with the factorisation that ``mech`` holds."""
        MR = self.mass_times(rho, self.R)
        A = self.R.T @ MR
        w = np.linalg.eigvalsh(A)
        if not w[0] > 1e-12 * w[-1]:
            raise ValueError("free_body: the design has no mass, or it is on a line: its acceleration is not defined")
        G, a = np.asarray(F, float).copy(), np.zeros((A.shape[0], F.shape[1]))
        G[self.fixed] = 0.0
        for _ in range(2):                                                                      # twice: rounding of F
            da = np.linalg.solve(A, self.R.T @ G)
            a, G = a + da, G - MR @ da
        U = self.mech._solve_free(G)
        for _ in range(2):
            U = U - self.R @ np.linalg.solve(A, MR.T @ U)
        return U, a

    def solve_numpy(self, E_active: np.ndarray, F: np.ndarray, rho_active: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(U, α): displacements (ndof, n_cases) in the mean axes and the coordinates (k, n_cases) of the rigid
        acceleration field R α."""
        F2 = self.mech._loads(F)
        self.mech.factor(E_active)
        self.mech.n_solves += 1
        return self._solve(rho_active, F2)

    def acceleration(self, rho_active: np.ndarray, a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Acceleration of the centre of mass and angular acceleration (3, n_cases) from the coordinates ``a``."""
        dim, q = self.domain.dim, self._motions @ a
        one = self.mass_times(rho_active, rigid_motions(self.domain.node_coords(), self._about)[:, :dim])
        X = np.asarray(self.domain.node_coords(), float) - self._about
        r = np.array([one[0::dim, 0] @ X[:, i] for i in range(dim)]) / one[0::dim, 0].sum()
        t, w = np.zeros((3, a.shape[1])), np.zeros((3, a.shape[1]))
        t[:dim], w[-(q.shape[0] - dim):] = q[:dim], q[dim:] / self._size
        c = np.zeros(3)
        c[:dim] = r
        return t + np.cross(w.T, c).T, w

    # ------------------------------------------------------------------ autograd
    def densities(self, x: torch.Tensor) -> torch.Tensor:
        """Mass densities of the active elements from their physical densities ``x``."""
        act = torch.as_tensor(self.mech.elements, dtype=torch.long)
        grid = torch.zeros(self.domain.ne, dtype=x.dtype).index_copy(0, act, x)
        out: torch.Tensor = self.mass(grid.reshape(self.domain.shape)).reshape(-1)[act]
        return out

    def solve(self, E_active: torch.Tensor, F: Any, x: torch.Tensor | None = None) -> torch.Tensor:
        """Differentiable ``U`` (ndof, n_cases) in the moduli and in the physical densities ``x``."""
        if x is None:
            raise ValueError("free_body needs the physical density of the active elements (needs_density)")
        U: torch.Tensor = _FreeSolve.apply(E_active, self.densities(x), self, self.mech._loads(F))
        return U

    def describe(self) -> list[str]:
        """Lines for ``toporlogy validate``."""
        return [f"free body: {self.R.shape[1]} rigid motions are free and balanced by the inertia of the design"]


class _FreeSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, rho: torch.Tensor, model: FreeBodyElasticity, F: np.ndarray) -> torch.Tensor:
        E_np, r_np = (v.detach().cpu().double().numpy() for v in (E, rho))
        U, a = model.solve_numpy(E_np, F, r_np)
        model.last_acceleration = model.acceleration(r_np, a)
        ctx.model, ctx.F, ctx.U, ctx.a, ctx.E, ctx.rho, ctx.token = model, F, U, a, E_np, r_np, model.mech._token
        return torch.from_numpy(U).to(dtype=torch.float64)

    @staticmethod
    def backward(ctx: Any, gU: torch.Tensor) -> tuple[Any, Any, None, None]:
        model: FreeBodyElasticity = ctx.model
        m, G, U, F = model.mech, gU.detach().cpu().double().numpy(), ctx.U, ctx.F
        lam, b = np.zeros_like(U), np.zeros_like(ctx.a)
        need = []
        for c in range(U.shape[1]):
            g, f = G[:, c], F[:, c]
            s = float(g @ f) / max(float(f @ f), 1e-300)
            if np.linalg.norm(g - s * f) <= 1e-12 * np.linalg.norm(g):                          # self-adjoint
                lam[:, c], b[:, c] = s * U[:, c], s * ctx.a[:, c]
            else:
                need.append(c)
        if need:
            if m._token != ctx.token:
                m.factor(ctx.E)
            lam[:, need], b[:, need] = model._solve(ctx.rho, G[:, need])
            m.n_adjoint_solves += 1
        dE = -m.geom * m.element_energy(U, lam).sum(axis=1)
        acc, adj = (model.R @ ctx.a)[m.edof], (model.R @ b)[m.edof]
        me = model._me
        drho = -np.einsum("eac,ab,ebc->e", lam[m.edof], me, acc, optimize=True) \
            - np.einsum("eac,ab,ebc->e", adj, me, U[m.edof], optimize=True)
        return torch.from_numpy(dE), torch.from_numpy(drho), None, None
