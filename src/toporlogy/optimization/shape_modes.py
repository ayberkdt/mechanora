"""Natural frequencies and buckling factors of a part whose nodes move with the design
(``docs/foundations/prereg/GP_G11b_derivatives_by_dimensions.md``).

    Constraint(ShapeFrequency(120.0, rho=7.85e-9), 1.0)            # no natural frequency below 120
    Constraint(ShapeBuckling(3.0), 1.0)                            # no buckling below three times the load

Both are responses of a :func:`~toporlogy.optimization.shape.shape_study`. An eigenvalue is written as the quotient of
two integrals over the moved cells with its shape held fixed. Its value is the eigenvalue, and its derivative by the
nodes is that of the discrete problem, since the shape makes the quotient stationary. The stresses in the geometric
stiffness follow the displacements, whose part in the derivative comes back through the adjoint of the study.

Several eigenvalues are put together in a p-norm. It has one derivative also where some of them are equal or change
their order, as long as the whole group is among those that are calculated: ask for a few more than you need.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import scipy.sparse.linalg as spla
import torch

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.shape import ShapeModel, _by_cell, _model, _points, _strain, shape_energy
from toporlogy.references import cite

__all__ = ["ShapeBuckling", "ShapeFrequency", "geometric_energy", "kinetic_energy"]


def kinetic_energy(mesh: Mesh, q: QuadratureRule, rho: torch.Tensor, X: torch.Tensor, u: torch.Tensor,
                   thickness: float = 1.0) -> torch.Tensor:
    """(cases,) ∫ ρ u·u dV for (ndof, cases); ``rho`` (cells,)."""
    dV = _points(mesh.ref, q, X[torch.as_tensor(mesh.cells, dtype=torch.long)])[1]
    v = torch.einsum("qn,enic->eqic", torch.tensor(mesh.ref.shape(q.points)), _by_cell(mesh, u))
    return thickness * torch.einsum("e,eq,eqic,eqic->c", rho, dV, v, v)


def geometric_energy(mesh: Mesh, q: QuadratureRule, D: torch.Tensor, X: torch.Tensor, u: torch.Tensor, v: torch.Tensor,
                     thickness: float = 1.0) -> torch.Tensor:
    """(shapes,) ∫ σ(u) : ∇vᵀ ∇v dV for one displacement (ndof, 1) and shapes (ndof, shapes)."""
    dNdx, dV = _points(mesh.ref, q, X[torch.as_tensor(mesh.cells, dtype=torch.long)])
    e = _strain(dNdx, _by_cell(mesh, u))[..., 0]
    s = torch.einsum("kl,eql->eqk", D, e) if D.dim() == 2 else torch.einsum("ekl,eql->eqk", D, e)
    dim = mesh.dim
    if dim == 2:
        S = torch.stack([s[..., 0], s[..., 2], s[..., 2], s[..., 1]], dim=-1).reshape(*s.shape[:2], 2, 2)
    else:
        S = torch.stack([s[..., i] for i in (0, 5, 4, 5, 1, 3, 4, 3, 2)], dim=-1).reshape(*s.shape[:2], 3, 3)
    H = torch.einsum("eqnj,enic->eqijc", dNdx, _by_cell(mesh, v))
    return thickness * torch.einsum("eq,eqjk,eqijc,eqikc->c", dV, S, H, H)


def _together(r: torch.Tensor, p: float) -> torch.Tensor:
    big = r.detach().max()
    out: torch.Tensor = big * ((r / big) ** p).sum() ** (1.0 / p)
    return out


class ShapeFrequency(Response):
    """p-norm of (f_min/f_i)² over the ``n_modes`` lowest frequencies, for a constraint with ``upper`` 1: they are all
    above ``f_min``. ``rho``: one density or one per cell. ``last``: the frequencies of the last evaluation."""

    name = "frequency_ratio"
    meaning = Meaning("1", assumes=("linear_vibration", "whole_clusters"))
    not_the_model = ("last",)

    def __init__(self, f_min: float, rho: Any, n_modes: int = 4, p: float = 16.0) -> None:
        if not f_min > 0.0 or n_modes < 1 or not p >= 1.0:
            raise ValueError("f_min > 0, n_modes >= 1 and p >= 1 are required")
        self.f_min, self.rho, self.n_modes, self.p = float(f_min), np.asarray(rho, float), int(n_modes), float(p)
        self.last = np.zeros(0)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        m, X = _model(ctx, "ShapeFrequency")
        rho = np.broadcast_to(self.rho, (m.base.n_cells,)).copy()
        prob = m.problem(ctx.E.detach().reshape(-1).numpy())
        q = rule(m.base.ref.cell, 2 * m.base.ref.degree + (0 if m.base.ref.degree == 1 else 1))
        K, M = prob.K, prob.mass(rho, degree=2 * m.base.ref.degree + (0 if m.base.ref.degree == 1 else 1))
        free = np.setdiff1d(np.arange(K.shape[0]), m.fixed)
        solve = prob.factorize(K, free).solve
        inverse = spla.LinearOperator((len(free), len(free)), lambda v: np.asarray(solve(v)).ravel(), dtype=float)
        lam, V = spla.eigsh(K[free][:, free], self.n_modes, M[free][:, free], sigma=0.0, OPinv=inverse,
                            v0=np.random.default_rng(0).normal(size=len(free)))
        shapes = np.zeros((K.shape[0], self.n_modes))
        shapes[free] = V
        v, lam_ = torch.from_numpy(shapes), torch.from_numpy(lam)
        own = kinetic_energy(m.base, q, torch.from_numpy(rho), X, v, m.thickness)
        stiff = torch.stack([shape_energy(m.base, m.rule, torch.from_numpy(m.D), X, v[:, [i]], v[:, [i]], m.thickness)
                             for i in range(self.n_modes)])
        value = lam_ + (stiff - stiff.detach()) - lam_ * (own - own.detach())
        self.last = np.sqrt(lam) / (2.0 * math.pi)
        return _together((2.0 * math.pi * self.f_min) ** 2 / value, self.p)


@cite("zienkiewicz_taylor_2013", note="the geometric stiffness of a solid; from memory")
class ShapeBuckling(Response):
    """p-norm of ``least``/λ_i over the ``n_modes`` lowest positive buckling factors of a load case, for a constraint
    with ``upper`` 1. ``last``: the factors of the last evaluation."""

    name, needs = "buckling_ratio", frozenset({"u"})
    meaning = Meaning("1", assumes=("whole_clusters",))
    not_the_model = ("last",)

    def __init__(self, least: float, case: int = 0, n_modes: int = 3, p: float = 16.0) -> None:
        if not least > 0.0 or n_modes < 1 or not p >= 1.0:
            raise ValueError("least > 0, n_modes >= 1 and p >= 1 are required")
        self.least, self.case, self.n_modes, self.p = float(least), int(case), int(n_modes), float(p)
        self.last = np.zeros(0)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if ctx.U is None:
            raise ValueError("ShapeBuckling needs U")
        m, X = _model(ctx, "ShapeBuckling")
        u = ctx.U[:, [self.case]]
        mu, V = self._lowest(m, ctx.E.detach().reshape(-1).numpy(), u.detach().numpy())
        v = torch.from_numpy(V)
        D = torch.from_numpy(m.D)
        g = geometric_energy(m.base, m.rule, D, X, u, v, m.thickness)
        a = torch.stack([shape_energy(m.base, m.rule, D, X, v[:, [i]], v[:, [i]], m.thickness)
                         for i in range(self.n_modes)])
        mu_ = torch.from_numpy(mu)
        value = mu_ - (g - g.detach()) - mu_ * (a - a.detach())
        self.last = 1.0 / mu
        return _together(self.least * value, self.p)

    def _lowest(self, m: ShapeModel, p: np.ndarray, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The largest μ = 1/λ of −K_g φ = μ K φ with φᵀ K φ = 1."""
        prob = m.problem(p)
        Kg = prob.pattern.assemble(prob.prestress(prob.stress(u.ravel()), prob.geom.dV * m.thickness, slice(None)))
        K = prob.K
        free = np.setdiff1d(np.arange(K.shape[0]), m.fixed)
        solve = prob.factorize(K, free).solve
        inverse = spla.LinearOperator((len(free), len(free)), lambda v: np.asarray(solve(v)).ravel(), dtype=float)
        mu, V = spla.eigsh(-Kg[free][:, free], self.n_modes, K[free][:, free], Minv=inverse, which="LA",
                           v0=np.random.default_rng(0).normal(size=len(free)))
        if not (mu > 0.0).all():
            raise ValueError(f"fewer than {self.n_modes} positive buckling factors under this load")
        order = np.argsort(-mu)
        out = np.zeros((K.shape[0], self.n_modes))
        out[free] = V[:, order]
        return mu[order], out
