"""Shape design on a mesh: the nodes move with the design, and the derivatives are those of the discrete problem
(``docs/foundations/prereg/FD_O02_shape_and_sizes.md``).

**Design.** The nodes are at X(p) = X₀ + Σ_i p_i V_i. A field V_i moves the nodes of an edge or a face as wanted and
takes the inside along: :func:`motion_field` lets the inside follow like an elastic body whose small cells are stiff, so
that they keep their shape. A design whose cells fold or come close to it is refused (:class:`BadShape`, a
:class:`~toporlogy.fem.mesh.history.StepRejected`, which GCMMA answers with a shorter step). After large changes a new
mesh on the new outline is the better start for the next round: :meth:`ShapeModel.mesh`.

**Derivative.** With the weak form written as a function of the nodes,

    a(X; u, v) = ∫ ε(v) : D ε(u) dV ,     l(X; v) = F·v − ∫ p n·v dS ,

and K(X) λ = ∂J/∂u, the derivative of a response J(X, u) is ∂J/∂X − ∂a(X; u, λ)/∂X + ∂l(X; λ)/∂X at fixed u and λ. a and
l are evaluated in torch at the points of the cells (:func:`shape_energy`, :func:`pressure_work`), and autograd returns
their derivatives by the nodes. That is exact for the discrete problem in every isoparametric cell, straight or curved;
the solution itself comes from :class:`~toporlogy.fem.mesh.problem.ElasticProblem` on the moved mesh.

**Use.** :func:`shape_study` gives a :class:`~toporlogy.optimization.study.Study` with the numbers p as its design.
``Compliance``, ``Displacement``, :class:`ShapeVolume` and :class:`ShapeStress` (in an
:class:`~toporlogy.optimization.local.Aggregated`) work on it. The stress is that at the points of the cells of this
mesh; the largest stress of the returned shape has to be found on a mesh made for it.

**Not here.** Changes of the topology. Body forces and temperatures. Loads given as nodal forces stay at their nodes:
put them on edges that do not move, or give a pressure. """
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import replace
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import torch

from toporlogy.core.tensor import voigt_pairs
from toporlogy.design.chain import Chain, Embed
from toporlogy.fem.mesh import ElasticProblem, Mesh
from toporlogy.fem.mesh.history import StepRejected
from toporlogy.fem.mesh.kernels import stiffness_degree
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.mesh.quality import CellQuality, cell_quality
from toporlogy.fem.mesh.reference import ReferenceElement
from toporlogy.optimization.laminate_design import VariableDomain, VariableRange
from toporlogy.optimization.local import LocalField
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.study import Constraint, Study

__all__ = ["BadShape", "ShapeModel", "ShapePhysics", "ShapeStress", "ShapeVolume", "motion_field", "pressure_work",
           "shape_energy", "shape_study"]


class BadShape(StepRejected):
    """The cells of this design are folded, or too flat to be believed."""


# ------------------------------------------------------------------------------------------------ weak forms in torch
def _points(ref: ReferenceElement, q: QuadratureRule, X: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """(∂N/∂x (cells, points, nodes, dim), dV (cells, points)) of cells with the nodes ``X`` (cells, nodes, dim)."""
    dN, w = torch.tensor(ref.grad(q.points)), torch.tensor(q.weights)
    J = torch.einsum("eni,qnj->eqij", X, dN)
    return torch.einsum("qnk,eqkj->eqnj", dN, torch.linalg.inv(J)), w * torch.linalg.det(J)


def _strain(dNdx: torch.Tensor, u: torch.Tensor) -> torch.Tensor:
    """Strains (cells, points, k, cases) in Voigt order of node displacements ``u`` (cells, nodes, dim, cases)."""
    H = torch.einsum("eqnj,enic->eqijc", dNdx, u)
    dim = u.shape[2]
    return torch.stack([H[:, :, i, i] if i == j else H[:, :, i, j] + H[:, :, j, i] for i, j in voigt_pairs(dim)], dim=2)


def _by_cell(mesh: Mesh, u: torch.Tensor) -> torch.Tensor:
    """(cells, nodes, dim, cases) from (ndof, cases)."""
    dim = mesh.dim
    return u.reshape(-1, dim, u.shape[1])[torch.as_tensor(mesh.cells, dtype=torch.long)]


def shape_energy(mesh: Mesh, q: QuadratureRule, D: torch.Tensor, X: torch.Tensor, u: torch.Tensor, v: torch.Tensor,
                 thickness: float = 1.0) -> torch.Tensor:
    """Σ_c a(X; u_c, v_c) for displacements (ndof, cases) and nodes ``X`` (n, dim); ``D`` (k, k) or (cells, k, k)."""
    dNdx, dV = _points(mesh.ref, q, X[torch.as_tensor(mesh.cells, dtype=torch.long)])
    eu, ev = (_strain(dNdx, _by_cell(mesh, w)) for w in (u, v))
    s = torch.einsum("kl,eqlc->eqkc", D, eu) if D.dim() == 2 else torch.einsum("ekl,eqlc->eqkc", D, eu)
    out: torch.Tensor = thickness * torch.einsum("eq,eqkc,eqkc->", dV, s, ev)
    return out


def pressure_work(mesh: Mesh, facets: np.ndarray, side: np.ndarray, X: torch.Tensor, v: torch.Tensor, degree: int
                  ) -> torch.Tensor:
    """(cases,) −∫ n·v dS over ``facets`` (cell, number of its facet) for v (ndof, cases): work of a unit pressure.
    ``side`` ±1: whether the normal of the node order points outwards."""
    from toporlogy.fem.mesh.reference import get
    ref = mesh.ref
    nodes = np.array([mesh.cells[c][list(ref.facets[f])] for c, f in facets])
    fr = get(ref.facet_element)
    q = rule(fr.cell, degree)
    N, dN, w = (torch.tensor(a) for a in (fr.shape(q.points), fr.grad(q.points), q.weights))
    at = torch.as_tensor(nodes, dtype=torch.long)
    T = torch.einsum("fni,qnj->fqij", X[at], dN)
    if mesh.dim == 2:
        n = torch.stack([T[..., 1, 0], -T[..., 0, 0]], dim=-1)
    else:
        n = torch.linalg.cross(T[..., 0], T[..., 1])
    vq = torch.einsum("qn,fnic->fqic", N, v.reshape(-1, mesh.dim, v.shape[1])[at])
    out: torch.Tensor = -torch.einsum("f,q,fqi,fqic->c", torch.from_numpy(side), w, n, vq)
    return out


# --------------------------------------------------------------------------------------------- how the inside follows
def motion_field(mesh: Mesh, moving: Mapping[str, Any], still: Sequence[Any] = (), sliding: Mapping[int, Any] | None =
                 None, stiffen: float = 1.0) -> np.ndarray:
    """(n, dim) motion of all nodes when some move as given.

    ``moving``: name of a node set, or any name with the pair (nodes, motions (m, dim)). ``still``: node sets or node
    numbers that do not move. ``sliding``: axis → nodes that keep their coordinate along it (a line of symmetry). The
    inside follows as an elastic body without lateral contraction whose modulus is (largest cell / own size) to the
    power ``stiffen``, so that small cells keep their shape and large ones give."""
    dim, n = mesh.dim, mesh.n_nodes

    def of(which: Any) -> np.ndarray:
        return np.asarray(mesh.node_sets[which] if isinstance(which, str) else which, np.int64).reshape(-1)
    value = np.full(n * dim, np.nan)
    for axis, which in (sliding or {}).items():
        value[dim * of(which) + int(axis)] = 0.0
    for which in still:
        for k in range(dim):
            value[dim * of(which) + k] = 0.0
    for name, given in moving.items():
        nodes, v = given if isinstance(given, tuple) else (name, given)
        at = of(nodes)
        v = np.broadcast_to(np.asarray(v, float), (len(at), dim))
        for k in range(dim):
            value[dim * at + k] = v[:, k]
    k = 3 if dim == 2 else 6
    D = np.eye(k)
    D[dim:, dim:] *= 0.5
    prob = ElasticProblem(mesh, D)
    size = np.asarray(prob.geom.dV, float).sum(axis=1)
    K = prob.pattern.assemble((size.max() / size)[:, None, None] ** float(stiffen) * prob.element_stiffness())
    known = np.flatnonzero(np.isfinite(value))
    free = np.setdiff1d(np.arange(n * dim), known)
    u = np.zeros(n * dim)
    u[known] = value[known]
    if len(free):
        u[free] = spla.splu(sp.csc_matrix(K[free][:, free])).solve(-(K[free][:, known] @ u[known]))
    return u.reshape(n, dim)


# ------------------------------------------------------------------------------------------------ the model
class ShapeModel:
    """A linear elastic part whose nodes move with the numbers p.

    ``fields``: name → (n, dim) motion for p = 1; ``lower``, ``upper``: ranges of the numbers. ``D``: (k, k) or one for
    each cell. ``fixed``: unknowns held at zero; they may belong to nodes that move. ``pressure``: list, for every load
    case, of (facets, p) pairs or None; the pressure acts on the moved face. ``least_quality``: smallest mean ratio of a
    cell that is accepted (:mod:`toporlogy.fem.mesh.quality`: 1 for the ideal shape, 0 for a flat one)."""

    def __init__(self, mesh: Mesh, D: Any, fixed: Any, fields: Mapping[str, Any], lower: Any, upper: Any,
                 thickness: float = 1.0, pressure: Sequence[Any] | None = None, least_quality: float = 0.05) -> None:
        self.base, self.names = mesh, tuple(fields)
        if not self.names:
            raise ValueError("a shape needs at least one field of motion")
        self.fields = np.stack([np.asarray(v, float) for v in fields.values()])
        if self.fields.shape[1:] != mesh.points.shape or not np.isfinite(self.fields).all():
            raise ValueError(f"a field of motion has the shape {mesh.points.shape}, got {self.fields.shape[1:]}")
        n = len(self.names)
        self.lower, self.upper = (np.broadcast_to(np.asarray(v, float), (n,)).copy() for v in (lower, upper))
        if not (self.lower < self.upper).all():
            raise ValueError("lower < upper is required for every number")
        self.D, self.thickness = np.asarray(D, float), float(thickness)
        self.fixed = np.unique(np.asarray(fixed, np.int64))
        self.least_quality = float(least_quality)
        # one rule for all designs: that of curved cells for tetrahedra whose straight edges the motion may bend
        self.degree = stiffness_degree(mesh.ref) + 1 if mesh.element == "T10" else None
        self.rule = ElasticProblem(mesh, self.D, thickness=self.thickness, degree=self.degree).rule
        self.pressure: list[list[tuple[np.ndarray, np.ndarray, float]]] = [
            [self._face(f, p) for f, p in (case or ())] for case in (pressure or ())]
        self._fields = torch.from_numpy(self.fields)
        self._X0 = torch.from_numpy(np.asarray(mesh.points, float))

    def _face(self, facets: Any, p: float) -> tuple[np.ndarray, np.ndarray, float]:
        """Facets with the side of their node order, read from the first mesh."""
        ref, mesh = self.base.ref, self.base
        f = np.asarray(facets, np.int64).reshape(-1, 2)
        middle = mesh.points[mesh.cells[f[:, 0]][:, :ref.n_vertices]].mean(axis=1)
        from toporlogy.fem.mesh.reference import get
        nv = get(ref.facet_element).n_vertices
        V = np.stack([mesh.points[mesh.cells[c][list(ref.facets[k])[:nv]]] for c, k in f])
        if mesh.dim == 2:
            t = V[:, 1] - V[:, 0]
            flat = np.stack([t[:, 1], -t[:, 0]], axis=1)
        else:
            flat = np.cross(V[:, 1] - V[:, 0], V[:, -1] - V[:, 0])
        side = np.sign(np.einsum("fi,fi->f", flat, V.mean(axis=1) - middle))
        return f, side.astype(float), float(p)

    def points(self, p: torch.Tensor) -> torch.Tensor:
        """(n, dim) nodes for the numbers ``p``."""
        return self._X0 + torch.einsum("i,ink->nk", p, self._fields)

    def quality(self, p: Any) -> CellQuality:
        return cell_quality(self._moved(np.asarray(p, float)))

    def _moved(self, p: np.ndarray) -> Mesh:
        return replace(self.base, points=np.asarray(self.base.points + np.tensordot(p, self.fields, 1)))

    def mesh(self, p: Any) -> Mesh:
        """The mesh of a design; :class:`BadShape` when a cell is folded or flatter than ``least_quality``."""
        m = self._moved(np.asarray(p, float))
        q = cell_quality(m)
        low = float(q.mean_ratio_min.min())
        if len(q.inverted) or not low >= self.least_quality:
            e = int(np.argmin(q.mean_ratio_min))
            raise BadShape(f"cell {e} has the mean ratio {low:.3g} (least accepted {self.least_quality:g}): the design "
                           "needs another mesh, or narrower ranges")
        return m

    def problem(self, p: Any) -> ElasticProblem:
        return ElasticProblem(self.mesh(p), self.D, thickness=self.thickness, degree=self.degree)


class _ShapeSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, p: torch.Tensor, phys: ShapePhysics, F: np.ndarray) -> torch.Tensor:
        pn = p.detach().cpu().double().numpy()
        U, fact = phys.solve_numpy(pn, F)
        ctx.phys, ctx.fact, ctx.U, ctx.p = phys, fact, U, p.detach()
        return torch.from_numpy(U)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[Any, None, None]:
        phys, m = ctx.phys, ctx.phys.model
        G, lam = g.detach().numpy(), np.zeros_like(ctx.U)
        lam[phys.free] = ctx.fact.solve(G[phys.free]).reshape(len(phys.free), -1)
        with torch.enable_grad():
            p = ctx.p.clone().requires_grad_(True)
            X, L = m.points(p), torch.from_numpy(lam)
            phi = -shape_energy(m.base, m.rule, torch.from_numpy(m.D), X, torch.from_numpy(ctx.U), L, m.thickness)
            work = phys.moving_work(X, L)
            if work is not None:
                phi = phi + work.sum()
            (dp,) = torch.autograd.grad(phi, p)
        return dp, None, None


class ShapePhysics:
    """Physics of a ``Study`` whose variables are the numbers of ``model``: ``solve(p, F)`` → U (ndof, cases)."""

    name = "shape"
    assumes = ("linear_elastic", "small_displacements", "quasi_static")

    def __init__(self, model: ShapeModel) -> None:
        self.model = model
        self.state_dofs = model.base.n_nodes * model.base.dim
        self.free = np.setdiff1d(np.arange(self.state_dofs), model.fixed)
        self.n_solves = 0

    def moving_work(self, X: torch.Tensor, V: torch.Tensor) -> torch.Tensor | None:
        """(cases,) work of the pressures on the moved faces in the motions ``V`` (ndof, cases)."""
        m = self.model
        if not any(m.pressure):
            return None
        out = []
        for c in range(V.shape[1]):
            w = torch.zeros((), dtype=torch.float64)
            for f, side, p in m.pressure[c] if c < len(m.pressure) else ():
                w = w + p * m.thickness * pressure_work(m.base, f, side, X, V[:, [c]], 2 * m.base.ref.degree + 1)[0]
            out.append(w)
        return torch.stack(out)

    def total_load(self, p: torch.Tensor, F: Any) -> torch.Tensor:
        """Nodal forces and the pressures on the moved faces (ndof, cases), differentiable by p."""
        f = torch.as_tensor(np.asarray(F, float))
        f = f[:, None] if f.ndim == 1 else f
        if not any(self.model.pressure):
            return f
        V = torch.zeros((len(f), f.shape[1]), dtype=torch.float64, requires_grad=True)
        with torch.enable_grad():
            work = self.moving_work(self.model.points(p), V)
            assert work is not None
            (add,) = torch.autograd.grad(work.sum(), V, create_graph=torch.is_grad_enabled() and p.requires_grad)
        return f + add

    def solve_numpy(self, p: np.ndarray, F: Any) -> tuple[np.ndarray, Any]:
        prob = self.model.problem(p)
        with torch.no_grad():
            f = self.total_load(torch.from_numpy(p), F).numpy()
        U = np.zeros_like(f)
        fact = prob.factorize(prob.pattern.assemble(np.asarray(prob.element_stiffness())), self.free)
        U[self.free] = fact.solve(f[self.free]).reshape(len(self.free), -1)
        self.n_solves += 1
        return U, fact

    def solve(self, p: torch.Tensor, F: Any) -> torch.Tensor:
        out: torch.Tensor = _ShapeSolve.apply(p, self, np.asarray(F, float))
        return out


# ------------------------------------------------------------------------------------------------ responses
def _model(ctx: EvalContext, who: str) -> tuple[ShapeModel, torch.Tensor]:
    if not isinstance(ctx.physics, ShapePhysics):
        raise ValueError(f"{who} needs the physics ShapePhysics, got {type(ctx.physics).__name__}")
    return ctx.physics.model, ctx.physics.model.points(ctx.E.reshape(-1))


class ShapeVolume(Response):
    """Volume of the part (in 2-D area times thickness), or with ``rho`` its mass; one density per cell or for all."""

    name = "volume"
    meaning = Meaning("length^3")

    def __init__(self, rho: Any = None) -> None:
        self.rho = None if rho is None else np.asarray(rho, float)
        if rho is not None:
            self.name, self.meaning = "mass", Meaning("mass")

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        m, X = _model(ctx, "ShapeVolume")
        dV = _points(m.base.ref, m.rule, X[torch.as_tensor(m.base.cells, dtype=torch.long)])[1].sum(dim=1)
        r = 1.0 if self.rho is None else torch.from_numpy(np.broadcast_to(self.rho, dV.shape).copy())
        return m.thickness * (r * dV).sum()


class ShapeStress(LocalField):
    """Von Mises stress over ``limit`` at the points of the cells (points of ``cells``, cases); for an
    :class:`~toporlogy.optimization.local.Aggregated`. In 2-D plane stress; ``szz_row``: for plane strain, the row of D
    that gives σ_zz (:func:`toporlogy.core.material.out_of_plane_row`). ``cells``: those looked at, without the ones
    under point loads and at corners, where the stress has no limit."""

    name, needs = "stress", frozenset({"u"})

    def __init__(self, limit: float, cells: Any = None, szz_row: Any = None) -> None:
        if not limit > 0.0:
            raise ValueError("limit > 0")
        self.limit = float(limit)
        self.cells = None if cells is None else np.unique(np.asarray(cells, np.int64))
        self.szz_row = None if szz_row is None else np.asarray(szz_row, float)

    def _at(self, m: ShapeModel) -> torch.Tensor:
        return torch.as_tensor(np.arange(m.base.n_cells) if self.cells is None else self.cells, dtype=torch.long)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if ctx.U is None:
            raise ValueError("ShapeStress needs U")
        m, X = _model(ctx, "ShapeStress")
        at = self._at(m)
        dNdx, _ = _points(m.base.ref, m.rule, X[torch.as_tensor(m.base.cells, dtype=torch.long)[at]])
        e = _strain(dNdx, _by_cell(m.base, ctx.U)[at])
        D = torch.from_numpy(m.D)
        s = torch.einsum("kl,eqlc->eqkc", D, e) if D.dim() == 2 else torch.einsum("ekl,eqlc->eqkc", D[at], e)
        if m.base.dim == 2:
            z = torch.zeros_like(s[:, :, 0]) if self.szz_row is None else torch.einsum(
                "l,eqlc->eqc", torch.from_numpy(self.szz_row), e)
            sx, sy, t2 = s[:, :, 0], s[:, :, 1], s[:, :, 2] ** 2
        else:
            sx, sy, z = s[:, :, 0], s[:, :, 1], s[:, :, 2]
            t2 = (s[:, :, 3:] ** 2).sum(dim=2)
        v2 = 0.5 * ((sx - sy) ** 2 + (sy - z) ** 2 + (z - sx) ** 2) + 3.0 * t2
        return torch.sqrt(v2 + (1e-9 * self.limit) ** 2).reshape(-1, ctx.U.shape[1]) / self.limit

    def weights(self, ctx: EvalContext) -> torch.Tensor:
        """Volume of each point over the mean one, repeated per case."""
        m, X = _model(ctx, "ShapeStress")
        dV = _points(m.base.ref, m.rule, X[torch.as_tensor(m.base.cells, dtype=torch.long)[self._at(m)]])[1].reshape(-1)
        return (dV / dV.mean()).repeat_interleave(1 if ctx.U is None else ctx.U.shape[1])


def shape_study(model: ShapeModel, loads: Any, objective: Response, constraints: Sequence[Constraint], optimizer: Any,
                **options: Any) -> Study:
    """The ``Study`` of ``model`` under nodal ``loads`` (ndof,) or (ndof, cases) and the pressures of the model. Its
    design vector is in [0, 1]ⁿ; ``study.interp`` gives the numbers p. ``options`` go to ``Study``."""
    cases = max(len(model.pressure), 1)
    F = np.zeros((model.base.n_nodes * model.base.dim, cases)) if loads is None else np.asarray(loads, float)
    F = F[:, None] if F.ndim == 1 else F
    if model.pressure and F.shape[1] != cases:
        raise ValueError(f"{F.shape[1]} load cases of forces and {cases} of pressures")
    if not (np.isfinite(F).all() and (F.any() or any(model.pressure))):
        raise ValueError("no load was given")
    d: Any = VariableDomain(len(model.names), len(F))
    if not math.isfinite(float(np.sum(model.upper - model.lower))):
        raise ValueError("every number needs a finite range")
    return Study(d, ShapePhysics(model), F, Chain([Embed(d)]), VariableRange(model.lower, model.upper), objective,
                 constraints, optimizer, **options)
