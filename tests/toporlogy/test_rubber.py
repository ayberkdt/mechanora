"""Material that hardly changes its volume, and metals that flow at large strains: ``docs/foundations/prereg/FD_M03_rubber.md``.

* RU1 to RU3: the law of Yeoh, the forces and tangents of the cells against derivatives of their energy by torch, states that they hold.
* RU4 to RU6: are the pairs of functions stable; a bonded pad and a spinning tube for Poisson's ratios up to 0.4999.
* RU7 to RU9: large strains against NGSolve with two fields, and a tube of rubber blown up.
* RU10: rounds of Newton's method and the bulk modulus.
* RU11, RU12: a tube that flows at large strains, a tube that creeps.
* RU13 to RU16: analysis files, files for other programs, cells that are nearly inside out, the examples."""
from __future__ import annotations

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import torch

from toporlogy.configuration.analysis import read_analysis
from toporlogy.core import tensor as T
from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep
from toporlogy.core.creep import NortonCreep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import ArrudaBoyce, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.vtu import read_vtu
from toporlogy.execution.analyse import analyse
from toporlogy.execution.calculix import run_calculix
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.fem.mesh import history as hist
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.findings import check_model
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.mesh import Mesh, box, bubbled, perturb, rectangle, unbubbled
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.quadrature import rule, symmetric_rule
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.solvers.diagnostics import StepCost

ROOT = Path(__file__).resolve().parents[2]
RAMP = Course([0, 1], [0, 1])
PLANE, SPACE = ("Q4", "Q9", "T7"), ("H8", "T11")
try:
    import ngsolve
except ImportError:
    ngsolve = None
needs_ngsolve = [pytest.mark.ngsolve, pytest.mark.skipif(ngsolve is None, reason="ngsolve not installed")]


def moduli(mu: float, kappa: float) -> Elastic:
    return Elastic(9 * kappa * mu / (3 * kappa + mu), (3 * kappa - 2 * mu) / (2 * (3 * kappa + mu)))


def small_mesh(element: str, seed: int = 1) -> Mesh:
    m = rectangle(2, 2, 1.0, 1.0, element) if element in (*PLANE, "T6") else box(1, 1, 1 if element == "T11" else 2, 1.0, 1.0, 1.0, element)
    return perturb(m, 0.1, seed=seed)


def ring(n: int, around: int, element: str, a: float, b: float) -> Mesh:
    """A quarter of a ring in the plane; its sides are left (inside), right (outside), bottom (y = 0) and top (x = 0)."""
    m = rectangle(n, around, 1.0, 1.0, "T6" if element == "T7" else element)
    r, w = a + (b - a) * m.points[:, 0], 0.5 * math.pi * m.points[:, 1]
    m = replace(m, points=np.column_stack([r * np.cos(w), r * np.sin(w)]))
    return bubbled(m) if element == "T7" else m


# ------------------------------------------------------------------------------------------------------ RU1
C10, C20, C30, KAPPA = 0.6, -0.03, 0.0015, 900.0
RUBBERS = {
    "mooney_rivlin": (MooneyRivlin(0.4, 0.1, KAPPA), lambda i: 0.4, lambda i: 0.1),
    "yeoh": (Yeoh(C10, C20, C30, KAPPA), lambda i: C10 + 2 * C20 * (i - 3) + 3 * C30 * (i - 3) ** 2, lambda i: 0.0),
    "gent": (Gent(1.1, 60.0, KAPPA), lambda i: 0.55 / (1 - (i - 3) / 60.0), lambda i: 0.0),
    "arruda_boyce": (ArrudaBoyce(1.2, 9.0, KAPPA), lambda i: 1.2 * sum(k * c * i ** (k - 1) / 9.0 ** (k - 1) for k, c in enumerate(
        (1 / 2, 1 / 20, 11 / 1050, 19 / 7000, 519 / 673750), 1)), lambda i: 0.0),
    "ogden": (Ogden([0.9, 0.05], [1.8, -3.0], KAPPA), None, None),
}


@pytest.mark.parametrize("mode", ["uniaxial", "planar", "equibiaxial"])
@pytest.mark.parametrize("name", list(RUBBERS))
def test_ru1_closed_forms(name, mode):
    law, first, second = RUBBERS[name]
    worst = 0.0
    for a in (0.4, 0.8, 1.3, 2.0, 3.5):
        s = {"uniaxial": (a, a ** -0.5, a ** -0.5), "planar": (a, 1.0, 1 / a), "equibiaxial": (a, a, a ** -2)}[mode]
        r = law.evaluate(Kinematics(np.diag(s)[None] - np.eye(3), "finite"), None, None, MaterialRequest())
        F = np.diag(s)
        true = F @ T.voigt_to_stress(r.stress)[0] @ F.T
        if name == "ogden":
            want = sum(2 * m / p * (s[0] ** p - s[2] ** p) for m, p in ((0.9, 1.8), (0.05, -3.0)))
        else:
            i = sum(v * v for v in s)
            want = 2 * (s[0] ** 2 - s[2] ** 2) * (first(i) + s[1] ** 2 * second(i))
        worst = max(worst, abs(true[0, 0] - true[2, 2] - want) / abs(want))
    print(name, mode, worst)
    assert worst < 1e-11


def test_ru1_yeoh_that_would_pull_itself_apart():
    for c20, c30, at in ((-0.06, 0.0015, None), (-0.03, 0.0, C10 / 0.06), (-math.sqrt(3 * C10 * 0.0015), 0.0015, None)):
        with pytest.raises(ValueError, match="pull itself apart") as e:
            Yeoh(C10, c20, c30, KAPPA)
        x = float(str(e.value).split("I1 - 3 = ")[1].split(" ")[0])
        assert abs(C10 + 2 * c20 * x + 3 * c30 * x * x) < 1e-3 * C10 and (at is None or abs(x / at - 1) < 1e-3)
    for bad in ((0.0, 0.0, 0.0, 1.0), (1.0, 0.0, -1.0, 1.0), (1.0, math.nan, 0.0, 1.0), (1.0, 0.0, 0.0, 0.0)):
        with pytest.raises(ValueError):
            Yeoh(*bad)
    assert Yeoh(C10, 0.0, 0.0, KAPPA).mu0 == pytest.approx(MooneyRivlin(C10, 0.0, KAPPA).mu0)


# ------------------------------------------------------------------------------------------------------ RU2
def energy_of_cells(m: Mesh, q, degree, c10: float, c01: float, kappa: float, weight):
    """The energy of the cells as a function of the displacements, written here from its definition: J at the points, in every cell the
    straight line (or constant) through it with the smallest mean square error, F scaled to that volume, Mooney-Rivlin."""
    ref, d = m.ref, m.dim
    X = torch.tensor(m.points[m.cells])
    G = torch.tensor(ref.grad(q.points))
    jac = torch.einsum("eai,qaj->eqij", X, G)
    dN = torch.einsum("qaj,eqji->eqai", G, torch.linalg.inv(jac))
    w = torch.linalg.det(jac) * torch.tensor(q.weights) * torch.tensor(weight)[:, None]
    x = torch.einsum("qa,eai->eqi", torch.tensor(ref.shape(q.points)), X)
    cells = torch.tensor(m.cells)

    def pi(u):
        F2 = torch.eye(d, dtype=torch.float64) + torch.einsum("eai,eqaj->eqij", u.reshape(-1, d)[cells], dN)
        F = torch.zeros((*F2.shape[:2], 3, 3), dtype=torch.float64)
        F[..., 2, 2] = 1.0
        F[..., :d, :d] = F2
        J = torch.linalg.det(F)
        theta = []
        for e in range(len(J)):
            if degree[e] < 0:
                theta.append(J[e])
                continue
            P = torch.ones((len(q.weights), 1), dtype=torch.float64)
            if degree[e] == 1:
                P = torch.cat([P, x[e] - x[e].mean(0)], 1)
            A = P.T @ (w[e][:, None] * P)
            theta.append(P @ torch.linalg.solve(A, P.T @ (w[e] * J[e])))
        theta = torch.stack(theta)
        F = (theta / J)[..., None, None] ** (1 / 3) * F
        C = F.transpose(-1, -2) @ F
        J = torch.linalg.det(F)
        i1 = C.diagonal(dim1=-2, dim2=-1).sum(-1)
        i2 = 0.5 * (i1 ** 2 - (C @ C).diagonal(dim1=-2, dim2=-1).sum(-1))
        psi = c10 * (J ** (-2 / 3) * i1 - 3) + c01 * (J ** (-4 / 3) * i2 - 3) + 0.5 * kappa * torch.log(J) ** 2
        return (w * psi).sum()
    return pi


@pytest.mark.parametrize("element, some", [(e, s) for e in (*PLANE, *SPACE) for s in ("all", "some")])
def test_ru2_forces_and_tangents_by_other_derivatives(element, some):
    m = small_mesh(element)
    low = m.ref.degree - 1
    degree = np.full(m.n_cells, low)
    if some == "some":
        degree[::2] = -1
        if low == 1:
            degree[1] = 0
    rng = np.random.default_rng(4)
    scale, thick = rng.uniform(0.5, 2.0, m.n_cells), 3.0 if m.dim == 2 else 1.0
    p = HistoryProblem(m, MooneyRivlin(0.4, 0.1, KAPPA), thick, dilatation=degree if some == "some" else "projected", scale=scale)
    u = (0.02 if low else 0.05) * rng.standard_normal(p.ndof)
    f, K = p.linearize(u, TimeStep(0.0, 1.0))
    pi = energy_of_cells(m, p.geom.rule, degree, 0.4, 0.1, KAPPA, scale * thick)
    x = torch.tensor(u, requires_grad=True)
    g = torch.autograd.grad(pi(x), x)[0].numpy()
    H = torch.autograd.functional.hessian(pi, torch.tensor(u)).numpy()
    print(element, some, p.soft if isinstance(p.soft, int) else p.soft.tolist(), np.abs(f - g).max() / np.abs(g).max(), np.abs(K.toarray() - H).max() / np.abs(H).max())
    assert np.abs(f - g).max() < 1e-11 * np.abs(g).max() and np.abs(K.toarray() - H).max() < 1e-10 * np.abs(H).max()


@pytest.mark.parametrize("element", [*PLANE, *SPACE])
def test_ru2_the_rounds_solve_the_same_equations(element):
    """Volumes and mean stresses as unknowns of their own: at the fields that belong to a displacement the condensed equations are those
    of the cells, and a small change moves the fields as the exact ones."""
    m, rng = small_mesh(element), np.random.default_rng(5)
    for law in (MooneyRivlin(0.4, 0.1, KAPPA), FiniteJ2Hencky(1000.0, 400.0, 3.0, hardening=10.0)):
        p = HistoryProblem(m, law, 3.0 if m.dim == 2 else 1.0, dilatation="projected", scale=rng.uniform(0.5, 2.0, m.n_cells))
        u, st = 0.02 * rng.standard_normal(p.ndof), TimeStep(0.0, 1.0)
        f, K = p.linearize(u, st)
        on = hist._Free(np.arange(p.ndof), np.zeros(p.ndof), np.zeros(0, int))

        def fields(x):
            q = hist._OwnVolumes(p, st, np.zeros(p.ndof), on, False, StepCost())
            q.begin(x, x)
            return q
        q = fields(u)
        lin = q.at(u)
        same = abs(p.pattern.assemble(lin.matrix) - K).max() / abs(K).max(), np.abs(lin.residual - f).max() / np.abs(f).max()
        errors, v = [], rng.standard_normal(p.ndof)
        for h in (1e-4, 1e-5):
            du = h * v
            q = fields(u)
            q.at(u)
            q.move(du)
            z = fields(u + du)
            errors.append((np.abs(q.theta - z.theta).max(), np.abs(q.p - z.p).max() / np.abs(z.p).max()))
        order = [math.log10(a / b) for a, b in zip(*errors, strict=True)]
        print(element, type(law).__name__, same, errors, order)
        assert max(same) < 1e-12 and min(order) > 1.5


# ------------------------------------------------------------------------------------------------------ RU3
@pytest.mark.parametrize("element", [*PLANE, *SPACE])
def test_ru3_a_uniform_state_and_a_turn(element):
    m = perturb(rectangle(3, 3, 1.0, 1.0, element) if element in PLANE else box(2, 2, 2, 1.0, 1.0, 1.0, element), 0.06, seed=2)
    law, d = MooneyRivlin(0.4, 0.1, KAPPA), m.dim
    p = HistoryProblem(m, law, dilatation="projected")
    F = np.eye(3)
    F[:d, :d] = np.array([[1.3, 0.4, 0.1], [-0.1, 0.8, 0.2], [0.05, 0.1, 0.98]])[:d, :d]
    held, want = m.boundary_nodes(), m.points @ (F[:d, :d] - np.eye(d)).T
    dofs = m.dofs(held)
    for k in range(1, 6):
        r = p.step(TimeStep((k - 1) / 5, 0.2), None, (dofs, k / 5 * want[held].ravel()))
    one = law.evaluate(Kinematics((F - np.eye(3))[None], "finite"), None, None, MaterialRequest())
    s = T.voigt_to_stress(one.stress)[0]
    pick = [s[0, 0], s[1, 1], s[2, 2], s[0, 1]] if d == 2 else [s[0, 0], s[1, 1], s[2, 2], s[1, 2], s[0, 2], s[0, 1]]
    off = np.abs(r.u.reshape(-1, d) - want).max(), np.abs(r.stress - pick).max() / KAPPA
    # a turned body has turned forces, and a turn alone has none
    rng = np.random.default_rng(6)
    Q = np.linalg.qr(rng.standard_normal((d, d)))[0]
    Q[:, 0] *= np.sign(np.linalg.det(Q))
    u = (0.005 if element == "T11" else 0.02) * rng.standard_normal(m.points.shape)
    f = p.linearize(u.ravel(), TimeStep(1.0, 1.0))[0].reshape(-1, d)
    g = p.linearize(((m.points + u) @ Q.T - m.points).ravel(), TimeStep(1.0, 1.0))[0].reshape(-1, d)
    none = p.linearize((m.points @ Q.T - m.points).ravel(), TimeStep(1.0, 1.0))[0]
    print(element, "uniform", off, "turned", np.abs(g - f @ Q.T).max() / np.abs(f).max(), "turn alone", np.abs(none).max() / KAPPA)
    assert off[0] < 1e-9 and off[1] < 1e-9
    assert np.abs(g - f @ Q.T).max() < 1e-11 * np.abs(f).max() and np.abs(none).max() < 1e-12 * KAPPA


# ------------------------------------------------------------------------------------------------------ RU4
def inf_sup(m: Mesh, degree: int) -> np.ndarray:
    """Values σ of ∫ p div v = σ |p| |∇v| for the pressures of the cells, the boundary held, in rising order. The first is zero: a constant
    pressure does nothing."""
    X, d = m.cell_points(), m.dim
    g = kn.geometry(m.ref, X, kn.cell_rule(m.ref, X))
    n, cd, ne = m.n_nodes * d, m.cell_dofs(d), m.n_cells
    k = np.einsum("eqai,eqbi,eq->eab", g.dNdx, g.dNdx, g.dV)
    A = np.zeros((n, n))
    for i in range(d):
        r = cd[:, i::d]
        np.add.at(A, (r[:, :, None], r[:, None, :]), k)
    P = kn.volume_basis(g, g, degree)
    s = P.shape[2]
    at = np.arange(ne * s).reshape(ne, s)
    B, M = np.zeros((ne * s, n)), np.zeros((ne * s, ne * s))
    np.add.at(B, (at[:, :, None], cd[:, None, :]), np.einsum("eqi,eqad,eq->eiad", P, g.dNdx, g.dV).reshape(ne, s, -1))
    M[at[:, :, None], at[:, None, :]] = np.einsum("eqi,eqj,eq->eij", P, P, g.dV)
    free = np.setdiff1d(np.arange(n), m.dofs(m.boundary_nodes()))
    L = np.linalg.cholesky(M)
    B = np.linalg.solve(L, B[:, free])
    w = np.linalg.eigvalsh(B @ np.linalg.solve(A[np.ix_(free, free)], B.T))
    return np.sqrt(np.maximum(np.sort(w), 0.0))


def test_ru4_the_pairs_are_stable():
    found = {}
    for element, degree, sizes in (("T7", 1, (3, 6)), ("Q9", 1, (3, 6)), ("T6", 1, (3, 6)), ("T11", 1, (3, 4))):
        for n in sizes:
            m = perturb(rectangle(n, n, 1.0, 1.0, element) if element != "T11" else box(n, n, n, 1.0, 1.0, 1.0, element), 0.12 / n, seed=2)
            found[element, n] = inf_sup(m, degree)[:3]
    print({k: v.round(4).tolist() for k, v in found.items()})
    for e, sizes in (("T7", (3, 6)), ("Q9", (3, 6)), ("T11", (3, 4))):
        a, b = (found[e, n] for n in sizes)
        assert a[0] < 1e-6 and b[0] < 1e-6 and b[1] > 0.85 * a[1] and b[1] > 0.01               # no other mode, and no less with small cells
    assert found["T7", 6][1] > 0.2 and found["Q9", 6][1] > 0.2
    assert found["T6", 6][1] < 1e-6                                                                   # why T7 has a node more


# ------------------------------------------------------------------------------------------------------ RU5
def pad(element: str, layers: int, nu: float, dilatation: str = "auto", width: float = 10.0, space: bool = False) -> float:
    """Force of a bonded pad of height 1 per unit of its compression (a half in the plane, a quarter in space)."""
    if space:
        n = layers + 1 if element == "T11" else 2 * layers
        m, up = box(n, n, layers, 0.5 * width, 0.5 * width, 1.0, element), 2
        M = ElasticModel(m, Elastic(1.0, nu), dilatation=dilatation).fix("left", "x").fix("bottom", "y")
        low, top = "back", "front"
    else:
        m, up, low, top = rectangle(5 * layers, layers, 0.5 * width, 1.0, element), 1, "bottom", "top"
        M = ElasticModel(m, Elastic(1.0, nu), plane="strain", dilatation=dilatation).fix("left", "x")
    move = np.zeros(m.dim)
    move[up] = -0.01
    M.fix(low).fix(top, "all", move)
    return 2.0 * M.solve().energy() / 0.01 ** 2


def test_ru5_a_bonded_pad():
    out = {}
    for nu in (0.3, 0.45, 0.49, 0.4999):
        ref = pad("Q9", 12, nu)
        out[nu] = {e: pad(e, n, nu) / ref - 1 for e, n in (("Q9", 2), ("T7", 2), ("Q4", 8))}
        if nu == 0.4999:
            old = {e: pad(e, n, nu, "full") / ref - 1 for e, n in (("Q9", 2), ("T6", 2), ("Q4", 8))}
            G, K = 1 / (2 * (1 + nu)), 1 / (3 * (1 - 2 * nu))
            beta = 5.0 * math.sqrt(12 * G / K)
            strip = 5.0 * (K * (1 - math.tanh(beta) / beta) + 4 * G)                           # the pressure of a thin layer, and 4 G
            print("thin layer", strip / ref - 1)
            assert abs(strip / ref - 1) < 0.05
    print({k: {e: f"{100 * v:+.2f} %" for e, v in d.items()} for k, d in out.items()}, "without", {e: f"{100 * v:+.1f} %" for e, v in old.items()})
    for nu, d in out.items():
        assert abs(d["Q9"]) < 0.015 and abs(d["T7"]) < 0.015 and abs(d["Q4"]) < 0.03, nu
    assert old["T6"] > 0.1 and old["Q9"] > 0.1 and old["Q4"] > 0.5


def test_ru5_the_error_stops_growing():
    """Written after the first run, because a falsifier spoke: from ν = 0.45 to 0.4999 the error of Q9 and Q4 grows more than three
    times. It does not go on: with a bulk modulus a hundred times larger still it is the same."""
    off = {}
    for nu in (0.4999, 0.499999):
        ref = pad("Q9", 12, nu)
        off[nu] = np.array([pad(e, n, nu) / ref - 1 for e, n in (("Q9", 2), ("T7", 2), ("Q4", 8), ("Q9", 4), ("T7", 4), ("Q4", 16))])
    near, far = off.values()
    print("ν = 0.4999", near.round(5), "0.499999", far.round(5))
    assert np.abs(far / near - 1).max() < 0.05 and (np.abs(near[3:]) < 0.45 * np.abs(near[:3])).all()


def test_ru5_a_square_pad():
    for nu in (0.45, 0.4999):
        fine, tet = pad("H8", 8, nu, width=6.0, space=True), pad("T11", 3, nu, width=6.0, space=True)
        print(nu, "T11 beside H8", tet / fine - 1)
        assert abs(tet / fine - 1) < 0.03
    assert pad("H8", 4, 0.4999, "full", 6.0, True) > 3.0 * fine


# ------------------------------------------------------------------------------------------------------ RU6
def spin(n: int, element: str, nu: float) -> tuple[float, float, float]:
    """A long tube that turns: errors of the displacement and the hoop stress inside and of the mean stress of the cells."""
    a, b = 10.0, 20.0
    m = ring(n, 2 * n, element, a, b)
    M = ElasticModel(m, Elastic(1.0, nu, rho=1.0), plane="strain").fix("top", "x").fix("bottom", "y").spin(1.0)
    s = M.solve()
    v = nu / (1 - nu)
    k = (3 + v) / 8

    def exact(r):
        return k * (a * a + b * b - (a * b / r) ** 2 - r * r), k * (a * a + b * b + (a * b / r) ** 2 - (1 + 3 * v) / (3 + v) * r * r)
    at = int(np.argmin(np.abs(m.points - [a, 0.0]).sum(1)))
    inner = exact(a)
    u = s.displacement()[at, 0] / (a * (1 - nu ** 2) * (inner[1] - v * inner[0])) - 1
    g = M.problem.at(rule(m.ref.cell, 5))
    raw = s.full_stress(geometry=g)[..., :3].mean(-1)
    want = (1 + nu) * np.sum(exact(np.hypot(g.x[..., 0], g.x[..., 1])), 0) / 3
    c, j = np.argwhere(m.cells == at)[0]
    return abs(u), float(np.sqrt((g.dV * (raw - want) ** 2).sum() / (g.dV * want ** 2).sum())), abs(recover_stress(s).cells[c, j, 1] / inner[1] - 1)


@pytest.mark.parametrize("element", PLANE)
def test_ru6_a_spinning_tube(element):
    sizes = (8, 16) if element == "Q4" else (4, 8)
    for nu in (0.45, 0.4999):
        e = [spin(n, element, nu) for n in sizes]
        order = math.log2(e[0][1] / e[1][1])
        print(element, nu, [[f"{100 * x:.3f} %" for x in v] for v in e], "order of the mean stress", order)
        assert order > (0.8 if element == "Q4" else 1.4)
        assert e[1][0] < 0.005 and e[1][1] < (0.05 if element == "Q4" else 0.01) and e[1][2] < 0.005
    if element == "T7":
        assert spin(8, "T6", 0.4999)[1] > 1.0                                                          # without the node in the middle


@pytest.mark.parametrize("element", [*PLANE, "H8"])
def test_ru6_a_tube_around_its_axis(element):
    """ν = 0.4999 and a pressure inside: a body of revolution, and one eighth of a turn in space."""
    a, b, nu, p = 10.0, 20.0, 0.4999, 1.0
    if element == "H8":
        flat = ring(10, 10, "Q4", a, b)
        X = np.vstack([np.column_stack([flat.points, np.full(flat.n_nodes, z)]) for z in (0.0, 1.0)])
        m = Mesh(X, np.column_stack([flat.cells, flat.cells + flat.n_nodes]), "H8")
        on = np.hypot(X[:, 0], X[:, 1])
        M = ElasticModel(m, Elastic(1.0, nu)).fix(m.facets_where(lambda Y: np.abs(Y[:, 2] * (1 - Y[:, 2])) < 1e-9), "z")
        M.fix(m.facets_where(lambda Y: np.abs(Y[:, 0]) < 1e-9), "x").fix(m.facets_where(lambda Y: np.abs(Y[:, 1]) < 1e-9), "y")
        f = m.boundary_facets()
        M.pressure(f[(on[m.facet_nodes(f)] < a + 1e-9).all(axis=1)], p)
        at = int(np.argmin(np.abs(X - [a, 0.0, 0.0]).sum(1)))
    else:
        n = 10 if element == "Q4" else 5
        m = rectangle(n, 1, b - a, 2.0, element, (a, 0.0))
        M = ElasticModel(m, Elastic(1.0, nu), plane="axisymmetric").fix("top", "y").fix("bottom", "y").pressure("left", p)
        at = int(np.argmin(np.abs(m.points - [a, 0.0]).sum(1)))
    u = M.solve().displacement()[at, 0]
    want = p * a * a * (1 + nu) / (b * b - a * a) * ((1 - 2 * nu) * a + b * b / a)
    print(element, u / want - 1)
    assert abs(u / want - 1) < 0.01


# ------------------------------------------------------------------------------------------------------ RU7, RU8
def cook(n: int, element: str, law, load: float) -> tuple[float, int]:
    m = rectangle(n, n, 1.0, 1.0, "T6" if element == "T7" else element)
    x, y = m.points.T
    m = replace(m, points=np.column_stack([48 * x, 44 * x + y * (44 * (1 - x) + 16 * x)]))
    m = bubbled(m) if element == "T7" else m
    M = ElasticModel(m, moduli(law.mu0, law.kappa), plane="strain").fix("left").traction("right", [0.0, load], case="F")
    s = PartHistory(M, law, large=True).run({"F": RAMP}, 0.125, {"end": 1.0})
    assert not s.stopped
    corner = int(np.argmin(np.abs(m.points - [48.0, 60.0]).sum(1)))
    return float(s.displacement("end")[corner, 1]), sum(q["iterations"] for q in s.log)


@pytest.mark.parametrize("ratio", [pytest.param(r, marks=needs_ngsolve) for r in (2.0, 5000.0)])
def test_ru7_cook_in_ngsolve(ratio):
    from _ngsolve_rubber import cook as theirs
    law = MooneyRivlin(30.0, 10.0, ratio * 80.0)
    want = theirs(30.0, 10.0, ratio * 80.0, 6.25)
    got = {e: cook(n, e, law, 6.25) for e, n in (("Q9", 16), ("T7", 16), ("Q4", 32))}
    print(ratio, want, {e: (f"{100 * (v / want - 1):+.2f} %", k) for e, (v, k) in got.items()})
    assert abs(got["Q9"][0] / want - 1) < 0.005 and abs(got["T7"][0] / want - 1) < 0.01 and abs(got["Q4"][0] / want - 1) < 0.02


def pad_here(m):
    law = MooneyRivlin(0.4, 0.1, 1000.0)
    M = ElasticModel(m, moduli(law.mu0, law.kappa)).fix("bottom", "y").fix("back").fix("front", "all", [0.3, 0.0, -0.2], case="F")
    s = PartHistory(M, law, large=True).run({"F": RAMP}, 0.25, {"end": 1.0})
    return s, s.reaction(s.supports()[-1], "end")[0]


@pytest.mark.xfail(strict=True, reason="missed as registered: the forces converge slowly at the bonded edges, and the reference (h = 0.5, "
                                       "order 3) lies itself about 15 % above the end of its row, further than the cells here; "
                                       "test_ru8_the_same_cells_in_ngsolve compares on one mesh")
@pytest.mark.parametrize("element", [pytest.param(e, marks=needs_ngsolve) for e in SPACE])
def test_ru8_a_pad_pressed_and_sheared_in_ngsolve(element):
    from _ngsolve_rubber import pad as theirs
    want = theirs(0.4, 0.1, 1000.0, 0.2, 0.3)
    s, got = pad_here(box(12, 6, 6, 2.0, 1.0, 1.0, "H8") if element == "H8" else box(6, 3, 3, 2.0, 1.0, 1.0, "T11"))
    off = got[0] / want[0] - 1, got[2] / want[1] - 1
    print(element, "NGSolve", want, "here", got, "off", off, [q["iterations"] for q in s.log])
    assert max(map(abs, off)) < 0.03


@pytest.mark.parametrize("element", [pytest.param(e, marks=needs_ngsolve) for e in SPACE])
def test_ru8_the_same_cells_in_ngsolve(element):
    """One discrete problem in two programs: the same corners, functions, own volumes and degree of the rules; everything
    else (shape functions, derivatives of the energy, assembly, equations of 27 to 36 unknowns per cell) is NGSolve's."""
    from _ngsolve_rubber import pad_on as theirs
    m = box(8, 4, 4, 2.0, 1.0, 1.0, "H8") if element == "H8" else box(4, 2, 2, 2.0, 1.0, 1.0, "T11")
    used, corners = np.unique(m.cells[:, :8 if element == "H8" else 4], return_inverse=True)
    want = theirs(m.points[used], corners.reshape(m.n_cells, -1), 0.4, 0.1, 1000.0, 0.2, 0.3)
    s, got = pad_here(m)
    off = got[0] / want[0] - 1, got[2] / want[1] - 1
    print(element, "NGSolve", want, "here", got, "off", off, [q["iterations"] for q in s.log])
    assert max(map(abs, off)) < 1e-10


# ------------------------------------------------------------------------------------------------------ RU9
@pytest.mark.parametrize("element", PLANE)
def test_ru9_a_tube_blown_up(element):
    """Incompressible Mooney-Rivlin in plane strain: p = μ [ln(λ_a/λ_b) + (λ_b⁻² - λ_a⁻²)/2]; κ = 10 000 μ, in four steps."""
    A, B, stretch, law = 1.0, 2.0, 1.5, MooneyRivlin(0.4, 0.1, 1e4)
    outer = math.sqrt(B * B + A * A * (stretch ** 2 - 1)) / B
    p = math.log(stretch / outer) + 0.5 * (outer ** -2 - stretch ** -2)
    m = ring(8 if element == "Q4" else 4, 8, element, A, B)
    M = ElasticModel(m, moduli(law.mu0, law.kappa), plane="strain").fix("top", "x").fix("bottom", "y").pressure("left", p, case="p")
    s = PartHistory(M, law, large=True).run({"p": RAMP}, 0.25, {"end": 1.0})
    r = np.linalg.norm(m.points + s.displacement("end"), axis=1)
    inside, out = r[m.node_sets["left"]] / A, r[m.node_sets["right"]] / B
    J = np.linalg.det(np.eye(3) + s.part.hp.gradient(s.vector("end")))
    rounds = [q["iterations"] for q in s.log]
    print(element, inside.mean() / stretch - 1, np.ptp(inside), out.mean() / outer - 1, "volume", np.ptp(J), "iterations", rounds)
    assert abs(inside.mean() / stretch - 1) < 0.01 and np.ptp(inside) < 0.01 and abs(out.mean() / outer - 1) < 0.01
    assert np.abs(J - 1).max() < 1e-3 and len(rounds) == 4


# ------------------------------------------------------------------------------------------------------ RU10
def test_ru10_rounds_do_not_grow_with_the_bulk_modulus():
    m = rectangle(8, 4, 4.0, 1.0, "Q9")
    out, u = {}, {}
    for ratio in (10.0, 1e3, 1e5):
        law = MooneyRivlin(0.4, 0.1, ratio)
        M = ElasticModel(m, moduli(1.0, ratio), plane="strain").fix("bottom").fix("top", "all", [0.5, -0.1], case="F")
        s = PartHistory(M, law, large=True).run({"F": RAMP}, 0.25, {"end": 1.0})
        out[ratio] = [q["iterations"] for q in s.log], len(s.log)
        u[ratio] = s.vector("end")
    # the same by Newton's method alone, with its steps made shorter where it needs that, to the same end
    p = HistoryProblem(m, MooneyRivlin(0.4, 0.1, 1e3), dilatation="projected")
    held = np.unique(np.concatenate([m.dofs(m.node_sets["bottom"]), m.dofs(m.node_sets["top"])]))
    end = np.zeros((m.n_nodes, 2))
    end[m.node_sets["top"]] = [0.5, -0.1]
    alone = p.advance(1.0, 0.25, lambda t: (None, (held, t * end.ravel()[held])), start="tangent")
    count = sum(r.iterations for r in alone.records)
    print(out, "alone", count, "steps", len(alone.results), "same end", np.abs(p.u - u[1e3]).max())
    assert all(n == 4 for _, n in out.values()) and max(max(v) for v, _ in out.values()) <= 7
    assert max(out[1e5][0]) <= max(out[10.0][0]) + 2 and count > 2 * sum(out[1e3][0])
    assert np.abs(p.u - u[1e3]).max() < 1e-7


# ------------------------------------------------------------------------------------------------------ RU11
@pytest.mark.parametrize("element, dilatation", [("Q4", "auto"), ("Q9", "auto"), ("T6", "auto"), ("H8", "auto"), pytest.param("Q4", "full", marks=pytest.mark.xfail(
    strict=True, reason="missed as registered: cells that hold their volume at every point carry 1.094 times the pressure, not 1.3 times as at small strains (S04)"))])
def test_ru11_a_tube_that_flows(element, dilatation):
    """Ideally plastic, plane strain, widened by a tenth of its inner radius: p = (2/√3) σ_y ln(b/a) with the radii of now."""
    a, b, sy, E, nu = 10.0, 20.0, 1.0, 1000.0, 0.3
    law = FiniteJ2Hencky(E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), sy)
    flat = ring(8 if element in ("Q4", "H8") else 4, 8, "Q4" if element == "H8" else element, a, b)
    if element == "H8":
        X = np.vstack([np.column_stack([flat.points, np.full(flat.n_nodes, z)]) for z in (0.0, 1.0)])
        m = Mesh(X, np.column_stack([flat.cells, flat.cells + flat.n_nodes]), "H8")
        M = ElasticModel(m, Elastic(E, nu)).fix(m.facets_where(lambda Y: np.abs(Y[:, 2] * (1 - Y[:, 2])) < 1e-9), "z")
        inner = np.flatnonzero(np.hypot(X[:, 0], X[:, 1]) < a + 1e-9)
    else:
        m, inner = flat, flat.node_sets["left"]
        M = ElasticModel(m, Elastic(E, nu), plane="strain")
    M.fix(m.facets_where(lambda Y: np.abs(Y[:, 0]) < 1e-9), "x").fix(m.facets_where(lambda Y: np.abs(Y[:, 1]) < 1e-9), "y")
    f = m.boundary_facets()
    r = np.hypot(m.points[:, 0], m.points[:, 1])
    face = f[(r[m.facet_nodes(f)] < a + 1e-9).all(axis=1)]
    M.fix(face, "all", lambda Y: 1.0 * np.column_stack([Y[:, :2] / np.hypot(Y[:, 0], Y[:, 1])[:, None], np.zeros((len(Y), m.dim - 2))]), case="F")
    part = PartHistory(M, law, large=True, dilatation=dilatation)
    s = part.run({"F": RAMP}, 0.05, {"end": 1.0})
    x = m.points + s.displacement("end")
    rest = s.states["end"].rest[:M.n].reshape(-1, m.dim)
    radial = (rest[inner, :2] * x[inner, :2]).sum(1) / np.hypot(x[inner, 0], x[inner, 1])
    now, out = a + 1.0, math.sqrt(b * b + (a + 1.0) ** 2 - a * a)
    p, want = float(radial.sum()) / (0.5 * math.pi * now), 2 / math.sqrt(3) * sy * math.log(out / now)
    print(element, dilatation, part.hp.soft, p / want - 1, s.stopped, "iterations", sum(q["iterations"] for q in s.log), "steps", len(s.log))
    if dilatation == "full":
        assert p > 1.3 * want
    else:
        assert not s.stopped and abs(p / want - 1) < 0.02


# ------------------------------------------------------------------------------------------------------ RU12
def test_ru12_a_tube_that_creeps():
    """Norton's law with n = 5 in plane strain: the inner radius grows at the rate of the closed form when the stresses stay."""
    E, nu, A, s0, n, a, b, p = 200e3, 0.3, 1e-6, 100.0, 5.0, 10.0, 20.0, 60.0
    law = NortonCreep(E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), A, s0, n)
    want = math.sqrt(3) / 2 * A * (p / (2 / math.sqrt(3) * s0 * n / 2 * (a ** (-2 / n) - b ** (-2 / n)))) ** n / a
    out = {}
    for element, k, how in (("Q4", 8, "auto"), ("Q9", 4, "auto"), ("T6", 4, "auto"), ("Q4", 8, "full")):
        m = ring(k, 2 * k, element, a, b)
        M = ElasticModel(m, Elastic(E, nu), plane="strain").fix("top", "x").fix("bottom", "y").pressure("left", p, case="p")
        part = PartHistory(M, law, dilatation=how)
        at = 2 * int(np.argmin(np.abs(m.points - [a, 0.0]).sum(1)))
        s = part.run({"p": Course([0, 1, 3e4], [0, 1, 1])}, 1500.0, {"before": 28500.0, "end": 3e4})
        out[element, how] = float(s.vector("end")[at] - s.vector("before")[at]) / 1500.0 / want - 1
    print({k: f"{100 * v:+.2f} %" for k, v in out.items()})
    assert all(abs(v) < 0.03 for (_, how), v in out.items() if how == "auto") and out["Q4", "full"] < -0.1
    # a law whose shear stiffness fades keeps its volume in the end, whatever it does at first
    soft = GeneralizedMaxwell(PronySeries(0.01, (1.0,), (10.0,)), PronySeries(2.0, (), ()))
    M = ElasticModel(rectangle(2, 2, 1.0, 1.0, "Q4"), Elastic(1.0, 0.3), plane="strain").fix("bottom").pressure("top", 1e-3, case="p")
    assert PartHistory(M, soft).hp.soft == 0


# ------------------------------------------------------------------------------------------------------ RU13
def rubber_file(folder: Path, element: str = "T6", solve: str = "", law: str = "{type: yeoh, C10: 0.5, C20: -0.02, C30: 0.001, kappa: 500}",
                plane: str = "strain", solid: bool = False) -> Path:
    drawn = "outline: {type: rectangle, lo: [0, 0], hi: [20, 10], names: [low, right, high, left]}"
    part = f"{{type: extruded, {drawn}, height: 10, n: 2}}" if solid else f"{{type: drawing, {drawn}}}"
    f = folder / f"{len(list(folder.glob('*.yaml')))}.yaml"
    f.write_text(f"""name: block
units: {{length: mm, force: N}}
{'' if solid else f'plane: {plane}'}
part: {part}
mesh: {{size: 5, element: {element}}}
material: {{law: {law}}}
supports: [{{type: fixed, where: low}}]
loads: {{pull: [{{type: displacement, where: high, value: {[1, 2, 0] if solid else [1, 2]}}}]}}
history: {{loads: {{pull: {{ramp: 1}}}}, step: 0.5, report: {{end: 1}}, large: true}}
{solve}
results: [{{reaction: low}}]
limits: [{{stress: max_principal, upper: 50}}]
""", encoding="utf-8")
    return f


def told(folder: Path) -> dict:
    """What the results of a run say: code → level and text."""
    return {x["code"]: x for x in json.loads((folder / "results.json").read_text(encoding="utf-8"))["findings"]}


def test_ru13_a_file_with_rubber(tmp_path):
    o, folder, _ = analyse(rubber_file(tmp_path), tmp_path / "a")
    r, f = json.loads((folder / "results.json").read_text(encoding="utf-8")), told(folder)
    assert o.model.mesh.element == "T7" and o.history.part.hp.soft == 1 and "T7" in json.dumps(r["mesh"])
    assert f["incompressible"]["level"] == "note" and "linear function" in f["incompressible"]["text"]
    assert "cells_that_cannot_flow" not in f and (folder / "report.html").is_file()
    # the file for ParaView has cells that it knows and all nodes
    assert len(read_vtu(folder / "fields.vtu").points) == o.model.mesh.n_nodes
    old, folder, _ = analyse(rubber_file(tmp_path, solve="solve: {dilatation: full}"), tmp_path / "b")
    assert old.model.mesh.element == "T6" and old.history.part.hp.soft is None and told(folder)["incompressible"]["level"] == "warning"
    t3, folder, _ = analyse(rubber_file(tmp_path, "T3"), tmp_path / "c")
    say = told(folder)["incompressible"]
    assert t3.model.mesh.element == "T3" and say["level"] == "warning" and "T6" in say["text"]
    flat, folder, _ = analyse(rubber_file(tmp_path, plane="stress"), tmp_path / "d")
    assert flat.model.mesh.element == "T6" and "incompressible" not in told(folder)
    solid, _, _ = analyse(rubber_file(tmp_path, "T10", solid=True), tmp_path / "e")
    assert solid.model.mesh.element == "T11" and not solid.history.stopped
    stiff, _, _ = analyse(rubber_file(tmp_path, law="{type: mooney_rivlin, C10: 0.5, kappa: 5}"), tmp_path / "f")
    assert stiff.model.mesh.element == "T6" and stiff.history.part.hp.soft is None                        # κ/μ = 5: ν = 0.41
    forces = {k: float(np.linalg.norm(x.history.reaction("low", "end")[0])) for k, x in (("T7", o), ("T6", old), ("T3", t3))}
    print(forces)
    assert forces["T3"] > forces["T6"] > forces["T7"]


def test_ru13_a_linear_part_with_rubber(tmp_path):
    f = tmp_path / "gasket.yaml"
    f.write_text("""name: gasket
units: {length: mm, force: N}
plane: strain
part: {type: drawing, outline: {type: rectangle, lo: [0, 0], hi: [20, 4], names: [low, right, high, left]}}
mesh: {size: 2}
material: {E: 3, nu: 0.4995}
supports: [{type: fixed, where: low}]
loads: {press: [{type: displacement, where: high, value: [0, -0.1]}]}
results: [{reaction: low}]
""", encoding="utf-8")
    forces = {}
    for how in ("auto", "full", "projected"):
        f.write_text(f.read_text(encoding="utf-8").split("solve:")[0] + f"solve: {{dilatation: {how}}}\n", encoding="utf-8")
        o, _, _ = analyse(f, tmp_path / how)
        forces[how] = abs(float(o.solution.reaction("low")[0][1])), o.model.mesh.element
    fine = f.read_text(encoding="utf-8").split("solve:")[0].replace("size: 2", "size: 0.5, element: Q9")
    f.write_text(fine, encoding="utf-8")
    o, _, _ = analyse(f, tmp_path / "fine")
    ref = abs(float(o.solution.reaction("low")[0][1]))
    print(forces, ref)
    assert forces["auto"][1] == "T7" and forces["full"][1] == "T6" and forces["projected"][0] == pytest.approx(forces["auto"][0], rel=1e-12)
    assert abs(forces["auto"][0] / ref - 1) < 0.03 and abs(forces["full"][0] / ref - 1) > 3 * abs(forces["auto"][0] / ref - 1)
    with pytest.raises(Exception, match="dilatation"):
        f.write_text(fine + "solve: {dilatation: half}\n", encoding="utf-8")
        read_analysis(f)


# ------------------------------------------------------------------------------------------------------ RU14
def test_ru14_cells_that_only_we_have(tmp_path):
    flat, solid = rectangle(3, 2, 3.0, 2.0, "T7"), box(1, 2, 1, 1.0, 2.0, 1.0, "T11")
    for m, plain, n in ((flat, "T6", 6), (solid, "T10", 10)):
        back = unbubbled(m)
        assert back.element == plain and back.n_nodes == m.n_nodes and back.cells.shape[1] == n and unbubbled(back) is back
        assert np.allclose(m.points[m.cells[:, -1]], m.points[m.cells[:, :m.dim + 1]].mean(1))
        volume = lambda q: kn.geometry(q.ref, q.cell_points(), rule(q.ref.cell, 4)).dV.sum()  # noqa: E731
        assert volume(m) == pytest.approx(volume(back), rel=1e-14)
        for kind in (".msh", ".inp"):
            with pytest.raises(ValueError, match="unbubbled"):
                write_mesh(tmp_path / f"a{kind}", m)
            write_mesh(tmp_path / f"a{kind}", back)
        assert write_mesh(tmp_path / "a.vtu", m, {"x": m.points[:, 0]}).is_file()
    curved = perturb(rectangle(2, 2, 1.0, 1.0, "T6"), 0.05, seed=1, curved=0.05)
    b = bubbled(curved)
    xi = np.random.default_rng(0).random((40, 2)) / 2
    there = np.einsum("qa,eai->eqi", b.ref.shape(xi), b.cell_points()) - np.einsum("qa,eai->eqi", curved.ref.shape(xi), curved.cell_points())
    assert np.abs(there).max() < 1e-14                                                           # curved cells keep their shape
    with pytest.raises(ValueError, match="not for Q9"):
        bubbled(rectangle(1, 1, 1.0, 1.0, "Q9"))
    M = ElasticModel(flat, Elastic(1.0, 0.499), plane="strain").fix("left").traction("right", [0.0, 0.01])
    with pytest.raises(NotAvailable, match="dilatation: full|not installed"):
        run_calculix(M, tmp_path / "ccx", "load")
    q = symmetric_rule("tet", 5)
    for i in range(6):
        for j in range(6 - i):
            for k in range(6 - i - j):
                want = math.factorial(i) * math.factorial(j) * math.factorial(k) / math.factorial(i + j + k + 3)
                assert (q.weights * np.prod(q.points ** [i, j, k], axis=1)).sum() == pytest.approx(want, rel=1e-13)
    assert len(q.weights) == 14 and (q.weights > 0).all()


def test_ru14_what_a_part_says():
    say = {}
    for element in ("T3", "T6", "T7", "Q4", "Q9"):
        for how in ("auto", "full"):
            M = ElasticModel(rectangle(2, 2, 1.0, 1.0, element), Elastic(1.0, 0.4999), plane="strain", dilatation=how)
            say[element, how] = {f.code: f.level for f in check_model(M)}.get("incompressible"), None if M.problem.volume is None else int(M.problem.volume[0])
    assert say == {("T3", "auto"): ("warning", None), ("T3", "full"): ("warning", None), ("T6", "auto"): ("warning", None), ("T6", "full"): ("warning", None),
                   ("T7", "auto"): ("note", 1), ("T7", "full"): ("warning", None), ("Q4", "auto"): ("note", 0), ("Q4", "full"): ("warning", None),
                   ("Q9", "auto"): ("note", 1), ("Q9", "full"): ("warning", None)}
    # steel beside rubber keeps its cells as they are, number by number
    m = rectangle(4, 2, 2.0, 1.0, "Q4")
    m.cell_tags, m.regions = (m.cell_centroids()[:, 0] > 1.0).astype(int), {"rubber": 0, "steel": 1}
    M = ElasticModel(m, {"rubber": Elastic(1.0, 0.499), "steel": Elastic(1000.0, 0.3)}, plane="strain")
    plain = ElasticModel(m, {"rubber": Elastic(1.0, 0.499), "steel": Elastic(1000.0, 0.3)}, plane="strain", dilatation="full")
    a, b = (x.problem.element_stiffness() for x in (M, plain))
    assert (a[m.cell_tags == 1] == b[m.cell_tags == 1]).all() and (a[m.cell_tags == 0] != b[m.cell_tags == 0]).any()
    # below 0.45 nothing changes at all
    for plane, nu in (("strain", 0.449), ("stress", 0.4999)):
        assert ElasticModel(m, {"rubber": Elastic(1.0, nu), "steel": Elastic(1000.0, 0.3)}, plane=plane).problem.volume is None
    with pytest.raises(ValueError, match="dilatation"):
        ElasticModel(m, Elastic(1.0, 0.3), dilatation="half")


# ------------------------------------------------------------------------------------------------------ RU15
def test_ru15_a_cell_that_is_nearly_inside_out():
    """The corner of one cell is pushed in until det F is negative there, while it is positive at the points of the rule: the page asks for
    stresses at the corners, and gets those that the points say."""
    m = rectangle(2, 1, 2.0, 1.0, "Q9")
    law = MooneyRivlin(0.4, 0.1, 5.0)
    M = ElasticModel(m, moduli(1.0, 5.0), plane="strain")
    corner = int(np.argmin(np.abs(m.points - [2.0, 1.0]).sum(1)))
    held = np.setdiff1d(m.boundary_nodes(), [corner])
    M.fix(held).fix(np.array([corner]), "all", [-0.25, -0.25], case="F")                    # det F is 1 - 6 a at the corner, 1 - 3.5 a inside
    s = PartHistory(M, law, large=True).run({"F": RAMP}, 0.05, {"end": 1.0})
    g = kn.geometry(m.ref, m.cell_points(), kn.QuadratureRule("quad", m.ref.nodes, np.ones(9), 0, "nodes"), check=False)
    F = np.eye(2) + np.einsum("eai,eqaj->eqij", s.displacement("end")[m.cells], g.dNdx)
    J = np.linalg.det(F)
    state = s.state("end")
    calm = s.part.calm(state, g, np.arange(2))
    v = s.full_stress("end", geometry=g)
    print("stopped", s.stopped, "det F at the corner", J[1].min(), "calm", calm, "largest stress", np.abs(v).max(), "at the points", np.abs(state.stress).max())
    assert J[1].min() < 0.3 * J[0].min() and calm.tolist() == [True, False] and np.isfinite(v).all()
    assert np.abs(v[1]).max() < 10 * np.abs(state.stress).max()
    np.testing.assert_allclose(v[1], s._spread(state.stress, None, g, np.array([1]))[0])


# ------------------------------------------------------------------------------------------------------ RU16
def test_ru16_the_bearing(tmp_path):
    o, folder, _ = analyse(ROOT / "examples" / "analysis" / "bridge_bearing.yaml", tmp_path / "a")
    down, side = (o.history.reaction("lower", k)[0] for k in ("pressed", "pushed"))
    r, rows = json.loads((folder / "results.json").read_text(encoding="utf-8")), o.history.log
    print(down, side, [q["iterations"] for q in rows], list(told(folder)), r["limits"])
    assert [v["verdict"] for v in r["limits"]] == ["PASS"] and o.model.mesh.element == "T7" and not o.history.stopped and len(rows) == 10
    # stiffness of three layers of rubber sideways: G A / h, and 300 times as stiff down as that without shims
    G, area, height = 0.9, 100.0 * 300.0, 24.0
    assert abs(-side[0] / (G * area / height * 12.0) - 1) < 0.5
    assert down[1] > 10 * (4 * G * area / 30.0 * 2.4)
