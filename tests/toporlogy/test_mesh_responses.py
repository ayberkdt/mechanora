"""Failure indices, buckling, frequencies and load histories as responses on a general mesh: against the grid code on a
grid, against closed forms, against differences on distorted meshes, and inside a study
(docs/foundations/prereg/SC3_mesh_responses.md, GM1-GM12)."""
from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
import torch

from toporlogy.core.constitutive import TimeStep
from toporlogy.core.domain import Domain
from toporlogy.core.material import OrthotropicStrength, Strength
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.design.chain import Chain, Embed, Passive
from toporlogy.design.interp import SIMP
from toporlogy.fem.buckling import BucklingClusterWarning
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.elements import D_iso, D_plane_strain, D_plane_stress
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.modal import Modal
from toporlogy.optimization import buckling, mesh_responses as M
from toporlogy.optimization.dynamics import FrequencyMargin, MinEigenvalueKS, Negated, eigenvalues
from toporlogy.optimization.history_adjoint import HistoryStep, end_compliance, external_work
from toporlogy.optimization.local import Aggregated, AugmentedLagrangian
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity, MeshFilterLink, MeshVolume
from toporlogy.optimization.responses import Compliance, EvalContext
from toporlogy.optimization.strength import Criterion
from toporlogy.optimization.stress import FailureIndex, VonMises
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.optimizers.mma import MMA

NU = 0.3
METAL = Strength(tension=0.02, compression=0.03)
PLY = OrthotropicStrength(Xt=0.05, Xc=0.03, Yt=0.01, Yc=0.02, S12=0.012, S13=0.012, S23=0.01, Zt=0.01, Zc=0.02)


def rel(a: Any, b: Any) -> float:
    return float(np.abs(np.asarray(a) - np.asarray(b)).max() / np.abs(np.asarray(b)).max())


def context(domain: Any, physics: Any, F: np.ndarray, x: torch.Tensor, solve: bool = True) -> EvalContext:
    interp = SIMP(domain, penal=3.0, emin_ratio=1e-6)
    E = interp(x)
    act = torch.as_tensor(np.asarray(domain.active_elements))
    return EvalContext(domain, x, E, physics.solve(E.reshape(-1)[act], F) if solve else None, F, physics=physics,
                       interp=interp)


def both(dim: int) -> tuple[Domain, Elasticity, MeshDomain, MeshElasticity, np.ndarray, np.ndarray, np.ndarray]:
    """A block of the grid and the same block as a mesh: physics, two load cases, a random density."""
    d = Domain((12, 5), h=0.7) if dim == 2 else Domain((6, 3, 3), h=0.7)
    X = d.node_coords()
    fixed = d.dofs(np.flatnonzero(X[:, 0] < 1e-9))
    end = np.flatnonzero(X[:, 0] > X[:, 0].max() - 1e-9)
    F = np.zeros((d.ndof, 2))
    F[dim * end, 0] = -1.0 / len(end)
    F[dim * end + 1, 1] = -0.01 / len(end)                                  # run 1: 0.05, which buckles the 2-D block
    D = D_plane_stress(NU) if dim == 2 else D_iso(NU)
    m = MeshDomain(Mesh.from_domain(d))
    x = np.random.default_rng(1).uniform(0.3, 1.0, d.shape)
    return d, Elasticity(d, fixed, elasticity=D, element="Q4" if dim == 2 else "H8"), m, MeshElasticity(m, D, fixed), F, x, D


def value_and_gradient(f: Callable[[EvalContext], torch.Tensor], domain: Any, physics: Any, F: np.ndarray,
                       x: np.ndarray, solve: bool = True) -> tuple[np.ndarray, np.ndarray]:
    xt = torch.tensor(x.reshape(domain.shape), requires_grad=True)
    v = f(context(domain, physics, F, xt, solve))
    w = torch.as_tensor(np.random.default_rng(2).normal(size=tuple(v.shape)))
    (v * w).sum().backward()                                                                     # type: ignore[no-untyped-call]
    assert xt.grad is not None
    return v.detach().numpy(), xt.grad.numpy().reshape(-1).copy()


# ---------------------------------------------------------------------------------------------- GM1-GM3: the grid
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("kind", ["von_mises", "drucker_prager", "tsai_wu"])
@pytest.mark.parametrize("form", ["ratio", "polynomial"])
def test_gm1_failure_index_on_a_grid(dim: int, kind: str, form: str) -> None:
    d, grid, m, mesh, F, x, D = both(dim)
    crit = Criterion(kind, PLY if kind == "tsai_wu" else METAL)
    a = value_and_gradient(FailureIndex(d, crit, D=D, form=form), d, grid, F, x)
    b = value_and_gradient(M.MeshFailureIndex(m, crit, D, form=form), m, mesh, F, x)
    print(f"GM1 {dim}-D {kind} {form}: value {rel(b[0], a[0]):.1e}, gradient {rel(b[1], a[1]):.1e}")
    assert rel(b[0], a[0]) <= 1e-10 and rel(b[1], a[1]) <= 1e-10


def test_gm1_plane_strain_and_own_material_per_cell() -> None:
    d, _, m, _, F, x, _ = both(2)
    fixed = d.dofs(np.flatnonzero(d.node_coords()[:, 0] < 1e-9))
    D, row = D_plane_strain(NU), np.asarray(D_iso(NU))[2, [0, 1, 5]]
    crit = Criterion("drucker_prager", METAL)
    a = value_and_gradient(FailureIndex(d, crit, D=D, szz_row=row), d, Elasticity(d, fixed, elasticity=D), F, x)
    b = value_and_gradient(M.MeshFailureIndex(m, crit, D, szz_row=row), m, MeshElasticity(m, D, fixed), F, x)
    assert rel(b[0], a[0]) <= 1e-10 and rel(b[1], a[1]) <= 1e-10
    own = np.array([D_plane_stress(NU) * s for s in np.random.default_rng(3).uniform(0.5, 2.0, m.n_design)])
    crit = Criterion("von_mises", METAL)
    ex = np.zeros(m.n_design, bool)
    ex[::7] = True
    a = value_and_gradient(FailureIndex(d, crit, D=own, exclude=ex.reshape(d.shape), cases=[1]), d,
                           Elasticity(d, fixed, elasticity=own), F, x)
    b = value_and_gradient(M.MeshFailureIndex(m, crit, own, exclude=ex, cases=[1]), m, MeshElasticity(m, own, fixed), F, x)
    assert b[0].shape == (int((~ex).sum()), 1) and rel(b[0], a[0]) <= 1e-10 and rel(b[1], a[1]) <= 1e-10


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("preload", [None, 1])
def test_gm2_buckling_on_a_grid(dim: int, preload: int | None) -> None:
    d, grid, m, mesh, F, x, _ = both(dim)

    def mu(ctx: EvalContext) -> torch.Tensor:
        return buckling.inverse_load_factors(ctx, 4, 0, preload_case=preload)
    a, b = value_and_gradient(mu, d, grid, F, x), value_and_gradient(mu, m, mesh, F, x)
    print(f"GM2 {dim}-D preload {preload}: value {rel(b[0], a[0]):.1e}, gradient {rel(b[1], a[1]):.1e}; mu {a[0]}")
    assert a[0][0] > 0 and rel(b[0], a[0]) <= 1e-10 and rel(b[1], a[1]) <= 1e-7


@pytest.mark.parametrize("dim", [2, 3])
def test_gm3_frequencies_on_a_grid(dim: int) -> None:
    d, grid, m, mesh, F, x, D = both(dim)
    modal = Modal(d, grid.fixed, element=grid.element, elasticity=D)
    own = M.MeshModal(mesh)
    modal.add_point_mass([d.ndof // dim - 1], 0.4)
    own.add_point_mass([d.ndof // dim - 1], 0.4)
    a, b = (value_and_gradient(lambda c: eigenvalues(c, 5), q, p, F, x, False) for q, p in ((d, modal), (m, own)))
    print(f"GM3 {dim}-D: value {rel(b[0], a[0]):.1e}, gradient {rel(b[1], a[1]):.1e}")
    assert rel(b[0], a[0]) <= 1e-10 and rel(b[1], a[1]) <= 1e-7


# ---------------------------------------------------------------------------------------------- GM4: other elements
def distorted(element: str) -> tuple[MeshDomain, MeshElasticity, np.ndarray, Any]:
    if element in ("T3", "T6", "Q4", "Q9"):
        n = (8, 3) if element in ("T3", "Q4") else (5, 2)
        m, D = perturb(rectangle(*n, 3.0, 1.0, element=element), 0.05, seed=4), D_plane_stress(NU)
    else:
        n3 = (4, 2, 2) if element != "T10" else (3, 1, 1)
        m, D = perturb(box(*n3, 3.0, 1.0, 0.8, element=element), 0.05, seed=4), D_iso(NU)
    dim = m.dim
    left, end = np.flatnonzero(m.points[:, 0] < 1e-9), np.flatnonzero(m.points[:, 0] > 3.0 - 1e-9)
    F = np.zeros((m.n_nodes * dim, 2))
    F[dim * end, 0] = -1.0 / len(end)
    F[dim * end + 1, 1] = -0.0025 / len(end)                                    # run 1: 0.05, which buckles every mesh
    dom = MeshDomain(m)
    return dom, MeshElasticity(dom, D, (dim * left[:, None] + np.arange(dim)).ravel()), F, D


def responses(dom: MeshDomain, D: Any) -> dict[str, Any]:
    metal = Criterion("von_mises", METAL)
    local = AugmentedLagrangian(MeshVolume(dom), M.MeshFailureIndex(dom, metal, D, degree=2, form="polynomial"),
                                reference=1.0)
    return {"stress, p-norm": Aggregated(M.MeshFailureIndex(dom, metal, D, degree=2), "pnorm", 8.0, weighted=True),
            "stress, augmented Lagrangian": local,
            "buckling": buckling.BucklingKS(4, rho=20.0, scale=1.0),
            "buckling with a preload": buckling.BucklingKS(4, rho=20.0, scale=1.0, preload_case=1),
            "frequency": MinEigenvalueKS(4, rho=20.0, scale=0.01),
            "two load cases": Compliance([1.0, 1.6e4])}


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_gm4_differences_on_distorted_meshes(element: str) -> None:
    dom, elastic, F, D = distorted(element)
    physics = M.MeshModal(elastic)
    rng = np.random.default_rng(5)
    x, d = rng.uniform(0.5, 1.0, dom.n_design), rng.normal(size=dom.n_design)
    out = {}
    for name, f in responses(dom, D).items():
        _, g = value_and_gradient(f, dom, physics, F, x)
        g = g / float(torch.as_tensor(np.random.default_rng(2).normal(size=())))

        def at(h: float, f: Any = f) -> float:
            with torch.no_grad():
                return float(f(context(dom, physics, F, torch.tensor(x + h * d))))
        slope, v0 = float(g @ d), at(0.0)
        central = min(abs((at(h) - at(-h)) / (2 * h) - slope) for h in (1e-3, 1e-4, 1e-5)) / abs(slope)
        rest = [abs(at(h) - v0 - h * slope) for h in (4e-3, 2e-3, 1e-3)]
        out[name] = (central, float(np.log2(rest[0] / rest[1])), float(np.log2(rest[1] / rest[2])))
    print(f"GM4 {element}: " + "; ".join(f"{k} {c:.1e} ({p:.2f}, {q:.2f})" for k, (c, p, q) in out.items()))
    assert all(c <= 1e-6 for c, _, _ in out.values())
    assert all(q >= 1.8 for _, _, q in out.values())


# ---------------------------------------------------------------------------------------------- GM5: closed forms
def beam(element: str, n: tuple[int, int], slender: float = 20.0) -> tuple[MeshDomain, MeshElasticity, np.ndarray]:
    """Cantilever of height 1 without lateral contraction (ν = 0, E = 1)."""
    m = rectangle(*n, slender, 1.0, element=element)
    left = np.flatnonzero(m.points[:, 0] < 1e-9)
    dom = MeshDomain(m)
    phys = MeshElasticity(dom, D_plane_stress(0.0), np.concatenate([2 * left, 2 * left + 1]))
    F = phys.problem.traction(m.facet_sets["right"], [-1.0, 0.0])
    return dom, phys, F[:, None]


@pytest.mark.parametrize(("element", "n"), [("T6", (40, 2)), ("Q9", (20, 1)), ("Q4", (320, 16))])
def test_gm5_column_and_cantilever(element: str, n: tuple[int, int]) -> None:
    dom, phys, F = beam(element, n)
    L, EI = 20.0, 1.0 / 12.0
    x = torch.ones(dom.shape, dtype=torch.float64)
    ctx = context(dom, M.MeshModal(phys), F, x)
    load = 1.0 / float(buckling.inverse_load_factors(ctx, 1)[0])
    euler = math.pi ** 2 * EI / (4 * L ** 2)
    exact = euler / (1.0 + euler / (5.0 / 6.0 * 0.5))                                             # with shear, Engesser
    omega = math.sqrt(float(eigenvalues(ctx, 1)[0]))
    thin = 1.8751040687 ** 2 * math.sqrt(EI / L ** 4)
    print(f"GM5 {element}: buckling {load / exact - 1:+.2e} of the shear-soft column; frequency {omega / thin - 1:+.2e} of "
          "the thin beam")
    assert abs(load / exact - 1) <= 2e-3
    assert -1e-2 <= omega / thin - 1 <= 1e-3


@pytest.mark.parametrize("element", ["T6", "Q9", "T10"])
def test_gm5_the_index_of_a_linear_stress(element: str) -> None:
    """Pure bending has a quadratic displacement, which these elements hold on straight cells: the index is that of the
    height of the point."""
    m = perturb(box(3, 2, 1, 3.0, 1.0, 0.5, element=element) if element == "T10" else rectangle(3, 2, 3.0, 1.0, element=element),
                0.08, seed=6)
    D = D_iso(0.0) if m.dim == 3 else D_plane_stress(0.0)
    dom, P, k = MeshDomain(m), m.points, 1e-3
    u = np.zeros((m.n_nodes, m.dim))
    u[:, 0], u[:, 1] = -k * P[:, 0] * (P[:, 1] - 0.5), 0.5 * k * P[:, 0] ** 2
    f = M.MeshFailureIndex(dom, Criterion("von_mises", METAL), D, degree=2, E0=7.0)
    one = torch.ones(dom.shape, dtype=torch.float64)
    ctx = EvalContext(dom, one, one, torch.tensor(u.reshape(-1, 1)))                                # type: ignore[arg-type]
    from toporlogy.fem.mesh import kernels as kn
    from toporlogy.fem.mesh.quadrature import rule
    q = rule(m.ref.cell, 2)
    y = np.einsum("qn,end->eqd", m.ref.shape(q.points), m.cell_points())[:, :, 1].reshape(-1)
    want = 7.0 * k * np.abs(y - 0.5) / METAL.allowable_tension
    got = f.solid_ratio(ctx)[:, 0].numpy()
    assert np.abs(got - want).max() <= 1e-6 * 1.01 and kn.geometry(m.ref, m.cell_points(), q).dV.size == len(got)
    v = f.weights(ctx)[:, 0].numpy()
    assert v.mean() == pytest.approx(1.0, rel=1e-12)


# ---------------------------------------------------------------------------------------------- GM6, GM7: invariance
@pytest.mark.parametrize("element", ["T6", "T10"])
def test_gm6_free_bodies_have_rigid_modes(element: str) -> None:
    dom, elastic, _, D = distorted(element)
    free = M.MeshModal(MeshElasticity(dom, D, []), sigma=-1e-3, n_modes=8)
    rigid = 3 if dom.dim == 2 else 6
    lam, modes = free.modes_numpy(np.ones(dom.n_design), np.ones(dom.n_design), rigid + 2)
    total = sum(float(modes[:, j] @ free.full_modes(free.mass_matrix(np.ones(dom.n_design)) @ modes[free.free])[:, j])
                for j in range(rigid + 2))
    assert np.abs(lam[:rigid]).max() <= 1e-10 * lam[rigid] and total == pytest.approx(rigid + 2, rel=1e-10)


def test_gm7_a_turned_structure_is_the_same() -> None:
    dom, elastic, F, D = distorted("T6")
    c, s = math.cos(0.7), math.sin(0.7)
    Q = np.array([[c, -s], [s, c]])
    m = dom.mesh
    turned = MeshDomain(Mesh(m.points @ Q.T, m.cells, "T6"))
    FT = (F.reshape(-1, 2, 2).transpose(0, 2, 1) @ Q.T).transpose(0, 2, 1).reshape(F.shape)
    fixed = np.setdiff1d(np.arange(turned.ndof), elastic.free)
    x = np.random.default_rng(7).uniform(0.4, 1.0, dom.n_design)
    crit = Criterion("raghava", METAL)
    for f, g in ((M.MeshFailureIndex(dom, crit, D, degree=2), M.MeshFailureIndex(turned, crit, D, degree=2)),
                 (lambda k: buckling.inverse_load_factors(k, 3),) * 2, (lambda k: eigenvalues(k, 3),) * 2):
        a = value_and_gradient(f, dom, M.MeshModal(elastic), F, x)
        b = value_and_gradient(g, turned, M.MeshModal(MeshElasticity(turned, D, fixed)), FT, x)
        assert rel(b[0], a[0]) <= 1e-9 and rel(b[1], a[1]) <= 1e-7


# ---------------------------------------------------------------------------------------------- GM8, GM9: planted faults
def test_gm8_the_pieces_of_the_rayleigh_quotient() -> None:
    """φᵀ K_G φ from the matrices and from the pieces the gradient uses; a shear term counted once is seen."""
    for element in ("T6", "Q9", "T10"):
        dom, elastic, _, _ = distorted(element)
        lb, rng = M.MeshBuckling(elastic), np.random.default_rng(8)
        u, phi, EG = rng.normal(size=dom.ndof), rng.normal(size=(dom.ndof, 2)), rng.uniform(0.2, 1.0, dom.n_design)
        KG = lb.element_matrices(EG, u)
        pe = phi[elastic.edof]
        want = np.einsum("eak,eab,ebk->k", pe, KG, pe)

        def pieces(op: M.MeshBuckling, u: np.ndarray = u, phi: np.ndarray = phi, EG: np.ndarray = EG,
                   edof: np.ndarray = elastic.edof) -> np.ndarray:
            return np.asarray(np.einsum("e,ekl,el->k", EG, op.mode_forms(phi)[0], u[edof]))
        assert rel(pieces(lb), want) <= 1e-12
        wrong = M.MeshBuckling(elastic)
        scale = np.array([1.0 if i == j else 0.5 for i, j in wrong._pairs])
        wrong._D = scale[:, None] * wrong._D
        assert rel(pieces(wrong), want) >= 1e-3


def test_gm9_forgotten_terms_are_seen(monkeypatch: pytest.MonkeyPatch) -> None:
    """The stress stiffness depends on the design through the displacements as well."""
    dom, elastic, F, _ = distorted("T6")
    rng = np.random.default_rng(9)
    x, d = rng.uniform(0.5, 1.0, dom.n_design), rng.normal(size=dom.n_design)

    def mu(xt: torch.Tensor, detach: bool = False) -> torch.Tensor:
        ctx = context(dom, elastic, F, xt)
        if detach:
            assert ctx.U is not None
            ctx.U = ctx.U.detach()
        return buckling.inverse_load_factors(ctx, 1)[0]
    slopes = []
    for detach in (False, True):
        xt = torch.tensor(x, requires_grad=True)
        mu(xt, detach).backward()                                                                # type: ignore[no-untyped-call]
        assert xt.grad is not None
        slopes.append(float(xt.grad.numpy() @ d))
    h = 1e-4
    central = float((mu(torch.tensor(x + h * d)) - mu(torch.tensor(x - h * d))) / (2 * h))
    print(f"GM9: with the displacements {abs(slopes[0] / central - 1):.1e}, without {abs(slopes[1] / central - 1):.1e}")
    assert abs(slopes[0] / central - 1) <= 1e-6 and abs(slopes[1] / central - 1) >= 1e-2


def test_gm9_a_cut_cluster_is_reported() -> None:
    """A square column buckles in two directions at one load."""
    m = box(6, 2, 2, 8.0, 1.0, 1.0)
    left, end = np.flatnonzero(m.points[:, 0] < 1e-9), np.flatnonzero(m.points[:, 0] > 8.0 - 1e-9)
    dom = MeshDomain(m)
    phys = MeshElasticity(dom, D_iso(NU), (3 * left[:, None] + np.arange(3)).ravel())
    F = phys.problem.traction(m.facet_sets["right"], [-1.0, 0.0, 0.0])[:, None]
    assert len(end) == 9
    x = torch.ones(dom.shape, dtype=torch.float64)
    f = buckling.BucklingKS(1)
    with pytest.warns(BucklingClusterWarning):
        f(context(dom, phys, F, x))
    assert f.last_reliability is not None and f.last_reliability.flags == ("cluster_cut",)
    g = buckling.BucklingKS(2)
    g(context(dom, phys, F, x))
    assert g.last_reliability is not None and g.last_reliability.reliable


# ---------------------------------------------------------------------------------------------- GM10, GM11: in a study
def study(dom: MeshDomain, physics: Any, F: np.ndarray, objective: Any, constraints: list[Constraint],
          rmin: float) -> Study:
    chain = Chain([Embed(dom), MeshFilterLink(dom, rmin), Passive(dom)])                         # type: ignore[arg-type]
    return Study(dom, physics, F, chain, SIMP(dom, penal=3.0, emin_ratio=1e-6), objective,       # type: ignore[arg-type]
                 constraints, MMA())


def bracket(n: int = 14) -> tuple[MeshDomain, MeshElasticity, np.ndarray, np.ndarray]:
    """L-shaped bracket of T3 cells, held at the top, loaded at the end of its arm over a fifth of the arm's height."""
    m = rectangle(n, n, 1.0, 1.0, element="T3")
    c = m.points[m.cells].mean(axis=1)
    m = Mesh(m.points, m.cells[~((c[:, 0] > 0.4) & (c[:, 1] > 0.4))], "T3")
    P = m.points
    used = np.unique(m.cells)
    top = np.intersect1d(used, np.flatnonzero(P[:, 1] > 1.0 - 1e-9))
    tip = np.intersect1d(used, np.flatnonzero((P[:, 0] > 1.0 - 1e-9) & (P[:, 1] > 0.4 - 0.2 * 0.4 - 1e-9)))
    dom = MeshDomain(m)
    F = np.zeros((dom.ndof, 1))
    F[2 * tip + 1] = -1.0 / len(tip)
    near = np.linalg.norm(dom.centroids - np.array([1.0, 0.4]), axis=1) < 0.12
    return dom, MeshElasticity(dom, D_plane_stress(NU), np.concatenate([2 * top, 2 * top + 1])), F, near


def test_gm10_stress_constrained_volume() -> None:
    dom, phys, F, near = bracket()
    full = context(dom, phys, F, torch.ones(dom.shape, dtype=torch.float64))
    peak = float(M.MeshFailureIndex(dom, Criterion("von_mises", Strength(tension=1.0)), phys.problem.D, exclude=near
                                    ).solid_ratio(full).max())
    field = M.MeshFailureIndex(dom, Criterion("von_mises", Strength(tension=1.6 * peak)), phys.problem.D, exclude=near)
    limit = Constraint(Aggregated(field, "pnorm", 8.0, adaptive=0.5), upper=1.0)
    s = study(dom, phys, F, MeshVolume(dom), [limit], 0.1)
    r = s.run(np.full(dom.n_design, 0.8), max_iter=60, tol=1e-3)
    print(f"GM10 stress: volume {r.objective:.3f}, aggregate {list(r.constraint_values.values())[0]:.3f}, largest index in "
          f"solid cells {field.last_solid_ratio:.3f}")
    assert r.objective <= 0.7 and list(r.constraint_values.values())[0] <= 1.01 and field.last_solid_ratio <= 1.15


def test_gm10_buckling_and_frequency_constraints() -> None:
    """Minimum volume of a column under a buckling and a frequency limit that the uniform start of 0.6 just misses."""
    m = rectangle(20, 5, 8.0, 2.0, element="Q4")
    left = np.flatnonzero(m.points[:, 0] < 1e-9)
    dom = MeshDomain(m)
    elastic = MeshElasticity(dom, D_plane_stress(NU), np.concatenate([2 * left, 2 * left + 1]))
    F = elastic.problem.traction(m.facet_sets["right"], [-0.5, 0.0])[:, None]
    physics = M.MeshModal(elastic, n_modes=4)
    start = context(dom, physics, F, torch.full(dom.shape, 0.6, dtype=torch.float64))
    lam = 1.05 / float(buckling.inverse_load_factors(start, 1)[0])
    f1 = math.sqrt(float(eigenvalues(start, 1)[0]) * 1.05) / (2 * math.pi)
    b = buckling.BucklingKS(4, rho=50.0)
    limits = [Constraint(b, upper=1.0 / lam, name="buckling"),
              Constraint(FrequencyMargin(f1, n_modes=3), upper=0.0, scale=1.0, name="frequency")]
    r = study(dom, physics, F, MeshVolume(dom), limits, 0.6).run(np.full(dom.n_design, 0.7), max_iter=60, tol=1e-3)
    end = context(dom, physics, F, torch.tensor(r.xphys))
    got = 1.0 / float(buckling.inverse_load_factors(end, 1)[0]), math.sqrt(float(eigenvalues(end, 1)[0])) / (2 * math.pi)
    print(f"GM10 column: volume {r.objective:.3f}, load factor {got[0] / lam:.3f} and frequency {got[1] / f1:.3f} of the "
          f"demand, {b.last_reliability}")
    assert r.objective < 0.6 and got[0] >= 0.99 * lam and got[1] >= 0.99 * f1
    assert b.last_reliability is not None and b.last_reliability.reliable


def test_gm10_the_lowest_frequency_can_be_raised() -> None:
    dom, elastic, F, _ = distorted("T6")
    s = study(dom, M.MeshModal(elastic), np.zeros((dom.ndof, 1)), Negated(MinEigenvalueKS(3)),
              [Constraint(MeshVolume(dom), upper=0.5)], 0.5)
    r = s.run(np.full(dom.n_design, 0.5), max_iter=40, tol=1e-3)
    assert r.feasible and -r.objective >= 1.2 * -r.history["f0"][0]


def loaded(element: str = "T6") -> tuple[MeshDomain, HistoryProblem, list[HistoryStep]]:
    """A beam pushed past yield and released."""
    m = perturb(rectangle(8, 3, 3.0, 1.0, element=element), 0.03, seed=10)
    left, end = np.flatnonzero(m.points[:, 0] < 1e-9), np.flatnonzero(m.points[:, 0] > 3.0 - 1e-9)
    fixed = np.concatenate([2 * left, 2 * left + 1])
    f = np.zeros(m.n_nodes * 2)
    f[2 * end + 1] = -1.0 / len(end)
    path = [HistoryStep(TimeStep(n, 1.0), a * 2.2e7 * f, (fixed, np.zeros(len(fixed))))
            for n, a in enumerate((0.25, 0.4, 0.5, 0.25, 0.0))]
    return MeshDomain(m), HistoryProblem(m, PhysicalJ2(160e9, 80e9, 400e6, 5e9), on_outside="ignore"), path


def test_gm11_a_history_in_a_study(monkeypatch: pytest.MonkeyPatch) -> None:
    dom, problem, path = loaded()
    tip = int(np.argmax(problem.mesh.points[:, 0]))
    physics = M.MeshHistory(dom, problem, path, {
        "work": lambda h: external_work(h) * 1e-3, "sag": lambda h: 1e3 * h.u[-1, 2 * tip + 1] ** 2 * 1e3,
        "peak": lambda h: 1e2 * (h.u[2, 2 * tip + 1]) ** 2}, tol=1e-11)
    s = study(dom, physics, np.zeros((dom.ndof, 1)), M.HistoryResponse("sag"),
              [Constraint(MeshVolume(dom), upper=0.7), Constraint(M.HistoryResponse("work"), upper=1e9)], 0.4)
    rng = np.random.default_rng(11)
    x, d = rng.uniform(0.6, 0.8, dom.n_design), rng.normal(size=dom.n_design)       # run 1: 0.75 to 0.95, no yielding
    runs = [0]
    step = HistoryProblem.restart

    def counted(self: HistoryProblem, scale: Any = None) -> None:
        runs[0] += 1
        step(self, scale)
    monkeypatch.setattr(HistoryProblem, "restart", counted)
    e = s.evaluate(x)
    assert runs[0] == 1                                                          # two responses, one forward run
    fd = [(s.evaluate(x + h * d, False), s.evaluate(x - h * d, False), h) for h in (1e-3, 1e-4, 1e-5)]
    for g, pick in ((e.df0, lambda q: q.f0), (e.dg[1], lambda q: q.g[1])):
        slope = float(g @ d)
        assert min(abs((pick(a) - pick(b)) / (2 * h) - slope) for a, b, h in fd) <= 1e-6 * abs(slope)
    r = s.run(np.full(dom.n_design, 0.7), max_iter=15, tol=1e-3)
    print(f"GM11: squared sag {r.history['f0'][0]:.3g} to {r.objective:.3g} at the same volume")
    assert r.feasible and r.objective <= 0.5 * r.history["f0"][0]


def test_ob7_a_study_goes_on_when_a_candidate_cannot_be_solved(monkeypatch: pytest.MonkeyPatch) -> None:
    """SC6, OB7: GCMMA asks for designs whose load history has no solution; they are refused and counted."""
    dom, problem, path = loaded("T3")
    tip = int(np.argmax(problem.mesh.points[:, 0]))
    physics = M.MeshHistory(dom, problem, path, {"tip": lambda h: 1e2 * h.u[2, 2 * tip + 1].abs()})
    step = HistoryProblem.step

    def weak(self: HistoryProblem, *a: Any, **k: Any) -> Any:
        if self.scale.mean() < 0.3:
            raise StepRejected("step to t = 1: no convergence (planted)")
        return step(self, *a, **k)
    monkeypatch.setattr(HistoryProblem, "step", weak)
    s = study(dom, physics, np.zeros((dom.ndof, 1)), MeshVolume(dom), [Constraint(M.HistoryResponse("tip"), upper=1e3)], 0.4)
    s.optimizer = GCMMA(move=0.3)
    r = s.run(np.full(dom.n_design, 0.9), max_iter=8, tol=1e-3)
    assert r.settings["unsolved_candidates"] >= 1 and problem.scale.mean() >= 0.3 and r.objective < 0.8
    s.optimizer = MMA(move=0.3)                                                # MMA does not ask, so it ends with the error
    with pytest.raises(StepRejected, match="planted"):
        s.run(np.full(dom.n_design, 0.9), max_iter=8, tol=1e-3)


# ---------------------------------------------------------------------------------------------- GM12: refusals
def test_gm12_refusals() -> None:
    dom, elastic, F, D = distorted("T6")
    metal = Criterion("von_mises", METAL)
    with pytest.raises(ValueError, match="D must be"):
        M.MeshFailureIndex(dom, metal, np.eye(6))
    with pytest.raises(ValueError, match="exclude"):
        M.MeshFailureIndex(dom, metal, D, exclude=np.zeros(3, bool))
    with pytest.raises(ValueError, match="everything excluded"):
        M.MeshFailureIndex(dom, metal, D, exclude=np.ones(dom.n_design, bool))
    with pytest.raises(ValueError, match="szz_row"):
        M.MeshFailureIndex(dom, metal, D, szz_row=np.ones(6))
    with pytest.raises(ValueError, match="material frames"):
        M.MeshFailureIndex(dom, Criterion("tsai_wu", PLY, R=np.tile(np.eye(3), (3, 1, 1))), D)
    with pytest.raises(ValueError, match="form"):
        M.MeshFailureIndex(dom, metal, D, form="smooth")
    with pytest.raises(ValueError, match="grid"):                               # the grid field does not take a mesh
        VonMises(dom, 1.0)
    with pytest.raises(ValueError, match="n_modes"):
        M.MeshModal(elastic, n_modes=0)
    with pytest.raises(ValueError, match="preload alone"):
        ctx = context(dom, elastic, np.column_stack([F[:, 0], 1e3 * F[:, 0]]), torch.ones(dom.shape, dtype=torch.float64))
        buckling.inverse_load_factors(ctx, 1, 0, preload_case=1)
    own, problem, path = loaded()
    with pytest.raises(ValueError, match="share one mesh"):
        M.MeshHistory(dom, problem, path, {"c": end_compliance})
    with pytest.raises(ValueError, match="no response"):
        M.MeshHistory(own, problem, path, {})
    physics = M.MeshHistory(own, problem, path, {"c": end_compliance})
    x = torch.ones(own.shape, dtype=torch.float64)
    with pytest.raises(ValueError, match="'d' is not one"):
        M.HistoryResponse("d")(EvalContext(own, x, x, physics=physics))                                 # type: ignore[arg-type]
    with pytest.raises(TypeError, match="MeshHistory"):
        M.HistoryResponse("c")(EvalContext(own, x, x, physics=elastic))                                 # type: ignore[arg-type]
