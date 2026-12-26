"""M01 of the foundation plan: one point driver, plane stress for every law, what a law can do as data
(``docs/foundations/prereg/FD_M01_point.md``). The conformance checks of the wrapped laws run in ``test_conformance.py``.

* M01-1: condensed linear laws against the compliance; the neo-Hooke law against its own plane stress.
* M01-2: tension, then shear of a thin tube without hardening, against the closed form.
* M01-3: finite strain at a point: metal in tension and back, rubber in tension, simple shear, against closed forms.
* M01-4: the driver: force control and strain control are inverse to each other; its tangent; bad input.
* M01-5: states: rollback, restart, a state of another law.
* M01-6: a strip with a hole beyond yield in plane stress, against CalculiX and against a thin slab of solid cells.
* M01-7: what a law can do, against what is claimed of it; the page is current.
* M01-8: derivatives of an update of a wrapped law.

    python tests/toporlogy/test_material_point.py --write          # docs/foundations/LAW_CAPABILITIES.md
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import _calculix as cx
import numpy as np
import pytest
import scipy.optimize as so
from _laws import FIBRE, GR, KR, SY, G, K, cases, leaning, orthotropic

from toporlogy.core import tensor as T
from toporlogy.core.capabilities import capabilities, suits
from toporlogy.core.constitutive import (InadmissibleState, Kinematics, LinearElastic, MaterialRequest, NeoHooke, StateStore, TimeStep,
                                         drive_material_point)
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import FiberTension, MooneyRivlin
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.update_derivative import DerivativeUnavailable, derivative_method, update_derivative
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.mesh import Mesh, rectangle

PAGE = Path(__file__).resolve().parents[2] / "docs" / "foundations" / "LAW_CAPABILITIES.md"
E, NU = 9 * K * G / (3 * K + G), (3 * K - 2 * G) / (6 * K + 2 * G)
IN = [0, 1, 5]


# --------------------------------------------------------------------------------------------------------- condensation
def test_m01_1_condensed_laws():
    rng = np.random.default_rng(0)
    H = 1e-3 * rng.normal(size=(20, 2, 2))
    H = 0.5 * (H + np.swapaxes(H, 1, 2))
    e = np.stack([H[:, 0, 0], H[:, 1, 1], 2 * H[:, 0, 1]], axis=1)
    for name, C in (("isotropic", isotropic_stiffness(200e9, 0.3)), ("ply", orthotropic()), ("leaning ply", leaning(orthotropic()))):
        law = PlaneStress(LinearElastic(C))
        r = law.evaluate(Kinematics(H, "small", "stress"), None, law.initial_state(20), MaterialRequest(energy=True))
        Q = np.linalg.inv(np.linalg.inv(C)[np.ix_(IN, IN)])                              # by the compliance: no stress across
        assert np.abs(r.stress - e @ Q).max() <= 1e-12 * np.abs(r.stress).max(), name
        assert np.abs(r.tangent - Q).max() <= 1e-12 * np.abs(Q).max(), name
        assert np.allclose(r.energy, 0.5 * np.einsum("ni,ij,nj->n", e, Q, e), rtol=1e-12)
        want = (np.linalg.inv(C)[np.ix_([2, 3, 4], IN)] @ (e @ Q).T).T                           # what the free sides do
        assert np.abs(r.trial_state["through"] - want).max() <= 1e-12 * np.abs(want).max(), name
    F = np.eye(2) + 0.25 * rng.normal(size=(30, 2, 2))
    F = F[np.linalg.det(F) > 0.4]
    own, law = NeoHooke(0.3), PlaneStress(NeoHooke(0.3))
    a = own.evaluate(Kinematics(F - np.eye(2), "finite", "stress"), request=MaterialRequest(energy=True))
    b = law.evaluate(Kinematics(F - np.eye(2), "finite", "stress"), None, law.initial_state(len(F)), MaterialRequest(energy=True))
    assert np.abs(a.stress - b.stress).max() <= 1e-11 * np.abs(a.stress).max() and np.abs(a.tangent - b.tangent).max() <= 1e-10 * np.abs(a.tangent).max()
    assert np.allclose(a.energy, b.energy, rtol=1e-11) and np.allclose((1 + b.diagnostics["thickness_strain"]) ** 2, 1 + 2 * a.diagnostics["E33"], rtol=1e-11)
    fibre = FiberTension(MooneyRivlin(0.5 * GR, 0.0, KR), 2 * GR, 1.0, (math.cos(0.5), 0.0, math.sin(0.5)))
    with pytest.raises(InadmissibleState, match="shears across the plane"):
        leaned = PlaneStress(fibre)
        leaned.evaluate(Kinematics(np.array([[[0.2, 0.0], [0.0, 0.0]]]), "finite", "stress"), None, leaned.initial_state(1))
    flat = PlaneStress(FiberTension(MooneyRivlin(0.5 * GR, 0.0, KR), 2 * GR, 1.0, (1.0, 0.0, 0.0)))
    assert flat.evaluate(Kinematics(np.array([[[0.2, 0.0], [0.0, 0.0]]]), "finite", "stress"), None, flat.initial_state(1)).stress[0, 0] > 0
    assert len(FIBRE) == 3


# --------------------------------------------------------------------------------------------- tension, then shear of a tube
def tube(theta):
    """(σ, τ, γ) of a thin tube held at its yield strain and then twisted, no hardening: σ = Y cos θ, τ = Y/√3 sin θ,
    γ = Y/√3 [(1/G − 3/E) sin θ + 3/E ln(sec θ + tan θ)] (Prandtl and Reuss; derived in the preregistration)."""
    return SY * np.cos(theta), SY / math.sqrt(3) * np.sin(theta), SY / math.sqrt(3) * (
        (1 / G - 3 / E) * np.sin(theta) + 3 / E * np.log(1 / np.cos(theta) + np.tan(theta)))


def test_m01_2_tension_then_shear():
    law = PlaneStress(PhysicalJ2(K, G, SY))
    top = tube(math.radians(75))[2]
    rows = []
    for n in (25, 50, 100, 200):
        g = np.linspace(0, top, n + 1)
        strain = np.stack([np.full(n + 1, SY / E), 0 * g, g], axis=1)
        go = drive_material_point(law, strain, 0 * strain, [True, False, True], tol=1e-8 * SY)
        theta = np.array([so.brentq(lambda t, x=x: tube(t)[2] - x, 0, 1.5) for x in g])
        s, t, _ = tube(theta)
        rows.append([np.abs(go.stress[:, 0] - s).max() / SY, np.abs(go.stress[:, 2] - t).max() / SY])
        assert np.abs(go.stress[:, 1]).max() <= 1e-7 * SY
    rows = np.array(rows)
    order = np.log2(rows[:-1] / rows[1:])
    print("steps 25, 50, 100, 200: error of the tension", rows[:, 0], "of the shear", rows[:, 1], "order", order.round(2).tolist())
    assert rows[-1].max() <= 5e-3 and order[-1].min() >= 0.9


# ----------------------------------------------------------------------------------------------------------- finite strain
def test_m01_3_metal_in_tension():
    """Logarithmic strain ln λ = τ/E + p, Kirchhoff stress τ = Y + H p, nominal stress τ/λ; then back below yield."""
    H = 2e9
    law = FiniteJ2Hencky(K, G, SY, hardening=H)
    lam = np.concatenate([np.exp(np.linspace(0, 0.3, 13)[1:]), [np.exp(0.3 - 1.0 * SY / E)]])
    strain = np.zeros((len(lam), 6))
    strain[:, 0] = lam - 1
    go = drive_material_point(law, strain, 0 * strain, [True] + [False] * 5, tol=1e-9 * SY)
    ln = np.log(lam[:-1])
    p = (ln - SY / E) / (1 + H / E)
    tau = SY + H * p
    assert np.abs(go.stress[:-1, 0] * lam[:-1] / tau - 1).max() <= 1e-9
    side = np.exp(-NU * tau / E - 0.5 * p)
    assert np.abs(go.F[:-1, 1, 1] / side - 1).max() <= 1e-9 and np.abs(go.F[:, 1, 1] - go.F[:, 2, 2]).max() <= 1e-12
    assert np.allclose([s["p"][0] for s in go.states[:-1]], p, rtol=1e-9)
    J = lam[:-1] * side ** 2
    assert np.abs(go.cauchy[:-1, 0, 0] * J / tau - 1).max() <= 1e-9 and np.abs(go.stress[:, 1:]).max() <= 1e-8 * SY
    back = tau[-1] - E * 1.0 * SY / E
    assert go.stress[-1, 0] * lam[-1] == pytest.approx(back, rel=1e-8) and go.states[-1]["p"][0] == pytest.approx(p[-1], rel=1e-12)
    print("nominal stress at the largest load", go.stress[:, 0].max() / SY, "of the yield stress at stretch", lam[int(np.argmax(go.stress[:, 0]))])
    flat = drive_material_point(PlaneStress(law), strain[:, IN], 0 * strain[:, IN], [True, False, False], tol=1e-9 * SY)
    assert np.abs(flat.stress[:, 0] - go.stress[:, 0]).max() <= 1e-8 * SY and np.abs(flat.cauchy[:, 0, 0] - go.cauchy[:, 0, 0]).max() <= 1e-8 * SY


def test_m01_3_rubber():
    """Tension of a slightly compressible Mooney–Rivlin solid: the side stretch minimises the energy written down here again;
    nominal stress by the derivative of that energy. Simple shear: σ₁₂ = 2 (C₁₀ + C₀₁) γ, σ₁₁ − σ₂₂ = 2 (C₁₀ + C₀₁) γ²."""
    a, b = 0.35 * GR, 0.15 * GR
    law = MooneyRivlin(a, b, KR)

    def psi(x, y):
        J = x * y * y
        i1, i2 = J ** (-2 / 3) * (x * x + 2 * y * y), J ** (-4 / 3) * (2 * x * x * y * y + y ** 4)
        return a * (i1 - 3) + b * (i2 - 3) + 0.5 * KR * math.log(J) ** 2
    stretch = np.array([0.6, 0.8, 1.2, 1.6, 2.0])
    strain = np.zeros((5, 6))
    strain[:, 0] = stretch - 1
    go = [drive_material_point(law, strain[i:i + 1], 0 * strain[:1], [True] + [False] * 5, tol=1e-6, strain0=[x - 1, x ** -0.5 - 1, x ** -0.5 - 1, 0, 0, 0])
          for i, x in enumerate(stretch)]
    for x, r in zip(stretch, go, strict=True):
        y = so.minimize_scalar(lambda y, x=x: psi(x, y) / GR, bracket=(0.9 * x ** -0.5, 1.1 * x ** -0.5), tol=1e-14).x
        h = 1e-4
        P = (8 * (psi(x + h, y) - psi(x - h, y)) - (psi(x + 2 * h, y) - psi(x - 2 * h, y))) / (12 * h)
        assert r.F[0, 1, 1] == pytest.approx(y, abs=1e-7) and r.stress[0, 0] == pytest.approx(P, rel=1e-6), x
    g = np.array([0.1, 0.5, 1.0])
    shear = np.zeros((3, 6))
    shear[:, 5] = g
    s = drive_material_point(law, shear, 0 * shear, [True] * 6).cauchy
    assert np.allclose(s[:, 0, 1], 2 * (a + b) * g, rtol=1e-9) and np.allclose(s[:, 0, 0] - s[:, 1, 1], 2 * (a + b) * g ** 2, rtol=1e-9)
    assert np.abs(s - np.swapaxes(s, 1, 2)).max() <= 1e-9 * np.abs(s).max()


def there_and_back(law, path):
    """(stresses along the path, strains found from these stresses)"""
    n = path.shape[1]
    a = drive_material_point(law, path, 0 * path, [True] * n)
    b = drive_material_point(law, 0 * path, a.stress, [False] * n, tol=1e-9 * np.abs(a.stress).max(), max_iter=60)
    return a, b


def random_path(seed: int = 4, amount: float = 0.02) -> np.ndarray:
    return np.linspace(0, 1, 6)[1:, None] * amount * np.random.default_rng(seed).normal(size=6)


@pytest.mark.xfail(strict=True, reason="the check as registered is wrong: this path has a mean stress of six yield stresses, more than the "
                   "hardening modulus; the same nominal stresses then belong to two deformations, and the driver finds the other one "
                   "(FD_M01_point.md)")
def test_m01_4_the_registered_path_back():
    path = random_path()
    _, b = there_and_back(FiniteJ2Hencky(K, G, SY, hardening=2e9), path)
    assert np.abs(b.strain - path).max() <= 1e-6 * 0.02


def test_m01_4_two_deformations_of_one_nominal_stress():
    """Both are in balance with the prescribed forces: one flows on, the other has gone back into the elastic range."""
    path = random_path()
    a, b = there_and_back(FiniteJ2Hencky(K, G, SY, hardening=2e9), path)
    assert np.abs(b.stress - a.stress).max() <= 1e-8 * np.abs(a.stress).max() and np.abs(b.strain - a.strain).max() > 0.01
    assert a.states[3]["p"][0] > a.states[2]["p"][0] and b.states[3]["p"][0] == b.states[2]["p"][0]
    assert np.abs(a.stress[2]).max() > 2e9 / 2


def test_m01_4_driver():
    rng = np.random.default_rng(4)
    for law, amount in ((FiniteJ2Hencky(K, G, SY, hardening=2e10), 0.02), (MooneyRivlin(0.35 * GR, 0.15 * GR, KR), 0.2),
                        (PlaneStress(FiniteJ2Hencky(K, G, SY, hardening=2e10)), 0.02), (PlaneStress(MooneyRivlin(0.35 * GR, 0.15 * GR, KR)), 0.2)):
        n = 3 if getattr(law, "plane_stress", False) else 6
        way = rng.normal(size=n)
        if n == 6:
            way[:3] -= way[:3].mean()                                                             # no change of volume at first
        path = np.linspace(0, 1, 6)[1:, None] * amount * way
        a = drive_material_point(law, path, 0 * path, [True] * n)
        size = np.abs(a.stress).max()
        b = drive_material_point(law, 0 * path, a.stress, [False] * n, tol=1e-9 * size, max_iter=60)
        assert np.abs(b.strain - path).max() <= 1e-6 * amount, law.name
        # the tangent of the driver, taken at the last step by differences
        from toporlogy.core.constitutive import _nominal
        pairs = T.voigt_pairs(3 if n == 6 else 2)
        st = {k: np.asarray(v) for k, v in a.states[-2].items()}

        def P(v, law=law, st=st, pairs=pairs):
            H = np.zeros((3, 3) if len(pairs) == 6 else (2, 2))
            for q, (i, j) in enumerate(pairs):
                H[i, j] = v[q]
            r = law.evaluate(Kinematics(H[None], "finite", "3d" if len(pairs) == 6 else "stress"), None, st, MaterialRequest())
            return _nominal(H, r, pairs)
        v, h = path[-1], 1e-6 * amount
        D = np.stack([(P(v + h * d)[0] - P(v - h * d)[0]) / (2 * h) for d in np.eye(n)], axis=1)
        assert np.abs(D - P(v)[1]).max() <= 1e-5 * np.abs(D).max(), law.name
    with pytest.raises(ValueError, match=r"control \(3,\)"):
        drive_material_point(PlaneStress(PhysicalJ2(K, G, SY)), np.zeros((2, 6)), np.zeros((2, 6)), [True] * 6)
    with pytest.raises(ValueError, match=r"control \(6,\)"):
        drive_material_point(PhysicalJ2(K, G, SY), np.zeros((2, 6)), np.zeros((3, 6)), [True] * 6)


# ------------------------------------------------------------------------------------------------------------------ states
def test_m01_5_states():
    law = PlaneStress(PhysicalJ2(K, G, SY, hardening=2e9))
    path = np.stack([np.linspace(0, 8e-3, 9)[1:], np.linspace(0, -2e-3, 9)[1:], np.linspace(0, 6e-3, 9)[1:]], axis=1)
    whole = drive_material_point(law, path, 0 * path, [True] * 3)
    store = StateStore(law, 1)
    drive_material_point(law, path[:5], 0 * path[:5], [True] * 3, store=store)
    kept = store.checkpoint()
    other = StateStore(law, 1)
    other.restore(kept)
    rest = drive_material_point(law, path[5:], 0 * path[5:], [True] * 3, store=other, strain0=path[4])
    assert np.array_equal(rest.stress, whole.stress[5:]) and all(np.array_equal(rest.states[-1][k], whole.states[-1][k]) for k in kept)
    for wrong, words in (({k: v for k, v in kept.items() if k != "through"}, "through missing"), ({**kept, "extra": np.zeros(1)}, "no such field"),
                         ({**kept, "alpha": np.zeros(3)}, r"alpha \(3,\), expected \(1,\)"), (StateStore(PhysicalJ2(K, G, SY), 1).checkpoint(), "another law or body")):
        with pytest.raises(ValueError, match=words):
            other.restore(wrong)
    assert all(np.array_equal(other.committed[k], rest.states[-1][k]) for k in kept)                       # untouched by a refusal
    # a step of a part that is rejected leaves the part as it was
    m = rectangle(3, 2, 3.0, 2.0)
    part = HistoryProblem(m, law, plane="stress")
    left, right = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 3 - 1e-9)
    dofs = np.concatenate([2 * left, 2 * right, [2 * left[0] + 1]])

    def pull(k, e, **more):
        return part.step(TimeStep(float(k), 1.0), prescribed=(dofs, np.concatenate([0.0 * left, np.full(len(right), 3 * e), [0.0]])), **more)
    pull(0, 3e-3)
    before, u = part.store.checkpoint(), part.u.copy()
    with pytest.raises(StepRejected):
        pull(1, 9e-3, max_iter=0)
    assert all(np.array_equal(part.store.committed[k], v) for k, v in before.items()) and np.array_equal(part.u, u)
    r = pull(1, 9e-3)
    point = drive_material_point(law, np.array([[3e-3, 0, 0], [9e-3, 0, 0]]), np.zeros((2, 3)), [True, False, False], tol=1e-9 * SY)
    sigma = r.stress.reshape(-1, 3)
    assert np.abs(sigma[:, 0] - point.stress[-1, 0]).max() <= 1e-8 * SY and np.abs(sigma[:, 1:]).max() <= 1e-6 * SY


# ------------------------------------------------------------------------------------------- a strip with a hole beyond yield
def strip(n: int) -> Mesh:
    """A quarter of a strip 10 wide and 20 long [mm] with a hole of radius 3: cells between the hole and the outside."""
    from toporlogy.core.drawing import Outline, path
    from toporlogy.fem.mesh.planar import mesh_outline
    o = Outline(path((3.0, 0.0), {"to": (10.0, 0.0), "name": "low"}, {"to": (10.0, 10.0), "name": "right"}, {"to": (0.0, 10.0), "name": "top"},
                     {"to": (0.0, 3.0), "name": "side"}, {"to": "start", "centre": (0.0, 0.0), "clockwise": True, "name": "hole"}))
    return mesh_outline(o, 10.0 / n, "Q4", near={"hole": 3.0 / n})


STEPS = (0.012, 0.02, 0.03, 0.045)                                                                     # displacement of the end [mm]
METAL = {"E": 200e3, "nu": 0.3, "Y": 300.0, "H": 2000.0}                                              # MPa


def pulled(m: Mesh, law, thickness: float, dim: int = 2) -> np.ndarray:
    """Force on the quarter at the end x = 10 for the displacements STEPS."""
    p = HistoryProblem(m, law, thickness=thickness if dim == 2 else 1.0, **({"plane": "stress"} if dim == 2 else {}), on_outside="ignore")
    x0, y0, end = (m.nodes_where(lambda X, i=i, v=v: np.abs(X[:, i] - v) < 1e-9) for i, v in ((0, 0.0), (1, 0.0), (0, 10.0)))
    held = [dim * x0, dim * y0 + 1, *([dim * m.nodes_where(lambda X: X[:, 2] < 1e-9) + 2] if dim == 3 else [])]
    dofs = np.concatenate([*held, dim * end])
    out = []
    for k, u in enumerate(STEPS):
        r = p.step(TimeStep(float(k), 1.0), prescribed=(dofs, np.concatenate([np.zeros(len(dofs) - len(end)), np.full(len(end), u)])))
        out.append(float(r.reactions[-len(end):].sum()))
    return np.array(out)


def metal():
    E_, nu = METAL["E"], METAL["nu"]
    return PhysicalJ2(E_ / 3 / (1 - 2 * nu), E_ / 2 / (1 + nu), METAL["Y"], hardening=METAL["H"])


@pytest.fixture(scope="module")
def flat_forces():
    m = strip(12)
    return m, pulled(m, PlaneStress(metal()), 0.2)


def drawn_out(m: Mesh, thickness: float) -> Mesh:
    """The same cells as one layer of solid cells: free on one side, on a plane of symmetry on the other."""
    n = m.n_nodes
    return Mesh(np.vstack([np.column_stack([m.points, np.zeros(n)]), np.column_stack([m.points, np.full(n, thickness)])]), np.hstack([m.cells, m.cells + n]), "H8")


@pytest.mark.xfail(strict=True, reason="missed as registered: 0.63 % instead of 0.5 %. A solid cell holds the stress across the plate at zero on its "
                   "average only, not at every point; the difference is one of the size of the cells, not of the thickness (test_m01_6b)")
def test_m01_6_thin_slab(flat_forces):
    m, flat = flat_forces
    slab = pulled(drawn_out(m, 0.2), metal(), 1.0, 3)
    print("plane stress", flat, "slab", slab, "apart", np.abs(slab / flat - 1).max())
    assert np.abs(slab / flat - 1).max() <= 5e-3


def test_m01_6b_slab_and_size_of_the_cells():
    """Written after the first run: the slab and plane stress come together when the cells get smaller, not when the plate gets
    thinner."""
    apart = {}
    for n, thickness in ((6, 0.2), (12, 0.2), (12, 0.02), (24, 0.2)):
        m = strip(n)
        flat = pulled(m, PlaneStress(metal()), thickness)
        apart[n, thickness] = np.abs(pulled(drawn_out(m, thickness), metal(), 1.0, 3) / flat - 1).max()
        if n == 24:
            assert flat[-1] < 0.7 * flat[0] / STEPS[0] * STEPS[-1]                                      # far beyond yield
    print({k: f"{v:.2%}" for k, v in apart.items()})
    assert apart[24, 0.2] <= 3e-3 and apart[24, 0.2] < 0.5 * apart[12, 0.2] < 0.75 * apart[6, 0.2]
    assert apart[12, 0.02] == pytest.approx(apart[12, 0.2], rel=0.1)


@pytest.mark.skipif(cx.CCX is None, reason="CalculiX (ccx) is not installed")
def test_m01_6_calculix(flat_forces, tmp_path):
    """CalculiX on the same quadrilaterals (CPS4: it draws them out itself), hardening as a table."""
    m, flat = flat_forces
    x0, y0, end = (m.nodes_where(lambda X, i=i, v=v: np.abs(X[:, i] - v) < 1e-9) for i, v in ((0, 0.0), (1, 0.0), (0, 10.0)))

    def nset(name, nodes):
        rows = [", ".join(str(int(a) + 1) for a in nodes[k:k + 12]) for k in range(0, len(nodes), 12)]
        return f"*NSET, NSET={name}\n" + ",\n".join(rows)
    write_mesh(tmp_path / "check.inp", m)
    model = "\n".join([nset("NX0", x0), nset("NY0", y0), nset("NEND", end), "*MATERIAL, NAME=METAL", "*ELASTIC", f"{METAL['E']}, {METAL['nu']}",
                       "*PLASTIC", f"{METAL['Y']}, 0.0", f"{METAL['Y'] + METAL['H']}, 1.0", "*SOLID SECTION, ELSET=EVERY, MATERIAL=METAL", "0.2",
                       "*BOUNDARY", "NX0, 1, 1", "NY0, 2, 2"])
    step = "\n".join("\n".join(["*STEP, INC=200", "*STATIC", "0.25, 1.0, 1e-5, 0.25", "*BOUNDARY", f"NEND, 1, 1, {u}", "*NODE PRINT, NSET=NEND, TOTALS=ONLY, FREQUENCY=1000",
                                "RF", "*END STEP"]) for u in STEPS)
    p = cx.deck(tmp_path, m, step, model, "CPS4")
    forces = []
    cx.run(p)
    text = p.with_suffix(".dat").read_text()
    for block in text.split("total force")[1:]:
        numbers = [ln.split() for ln in block.splitlines()[1:] if ln.strip()]
        forces.append(float(numbers[0][0]))
    ccx = np.array(forces[-len(STEPS):])
    print("CalculiX", ccx, "here", flat, "apart", np.abs(ccx / flat - 1).max())
    assert len(forces) == len(STEPS) and np.abs(ccx / flat - 1).max() <= 0.02


# ----------------------------------------------------------------------------------------------------------- what a law can do
def table() -> dict:
    return {n: capabilities(c.model, c.amplitude, c.duration or 1.0, c.temperature or 300.0) for n, c in cases().items()}


def page() -> str:
    yes = {True: "yes", False: ""}
    L = ["# What the material laws can do (generated)", "",
         "Written by `python tests/toporlogy/test_material_point.py --write`: every law is called and asked "
         "([capabilities](../../src/toporlogy/core/capabilities.py)). That it answers does not say that it answers right; that is "
         "[the conformance of the laws](prereg/SB1_conformance.md). Parameters are synthetic.", "",
         "| Law | Strain | 3-D | Plane strain | Plane stress | Needs | Physical units | Memory | Energy | Dissipation | Symmetric tangent | Derivative of an update |",
         "|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|"]
    for name, c in table().items():
        if name.startswith("PlaneStress("):
            continue
        L.append(f"| {name} | {c.kinematics} | {yes['3d' in c.planes]} | {yes['strain' in c.planes]} | "
                 f"{'own' if 'stress' in c.planes else 'wrapped' if c.wrapped_stress else ''} | {', '.join(c.needs)} | {yes[c.physical]} | "
                 f"{', '.join(c.memory)} | {yes[c.energy]} | {yes[c.dissipation]} | {yes[c.symmetric]} | {c.derivative} |")
    L += ["", "*Plane stress*: `own`, the law is written for it; `wrapped`, through `PlaneStress(law)`. *Physical units*: parameters with a dimension; the "
          "others are laws for a modulus of one, or without a scale of their own. *Symmetric tangent*: after two steps in different directions at the size of the conformance path, where most laws flow."]
    return "\n".join(L) + "\n"


def test_m01_7_what_a_law_can_do():
    for name, c in table().items():
        claim = cases()[name]
        assert ("time" in c.needs) <= (claim.duration > 0) and ("temperature" in c.needs) <= (claim.temperature is not None), name
        assert not claim.symmetric_tangent or c.symmetric, name
        assert c.memory == tuple(claim.model.state_fields) and c.derivative == derivative_method(claim.model)
        assert ("stress" in c.planes) == (bool(getattr(claim.model, "plane_stress", False)) or name == "NeoHooke"), (name, c.planes)
        assert "3d" in c.planes or c.planes == ("stress",), (name, c.planes)
    t = table()
    assert t["PhysicalJ2"].wrapped_stress and not t["PhysicalJ2"].planes.count("stress") and t["NortonCreep"].needs == ("time",)
    assert t["ThermoElasticPoint"].needs == ("time", "temperature") and not t["Chaboche"].symmetric and t["PhysicalJ2"].physical
    assert suits(PhysicalJ2(K, G, SY), "3d") == "" and "PlaneStress(law)" in suits(PhysicalJ2(K, G, SY), "stress")
    creep, hot = cases()["NortonCreep"].model, cases()["ThermoElasticPoint"].model
    assert "physical time" in suits(creep, "strain") and suits(creep, "strain", step=True) == "" and "temperature" in suits(hot, "3d", step=True)
    assert "units of the modulus" in suits(PhysicalJ2(K, G, SY), "3d", physical=False) and suits(PlaneStress(creep), "stress", step=True) == ""
    assert "not written for space" in suits(PlaneStress(creep), "3d", step=True)
    with pytest.raises(ValueError, match="plane:"):
        suits(creep, "flat")


def test_m01_7_page_is_current():
    assert PAGE.read_text(encoding="utf-8") == page(), "python tests/toporlogy/test_material_point.py --write"


def test_m01_8_derivative_of_an_update():
    """A wrapped law has no equations of its own: no derivative unless differences are asked for; those agree with the tangent."""
    law = PlaneStress(PhysicalJ2(K, G, SY, hardening=2e9))
    e = np.array([[[6e-3, 1e-3], [1e-3, -2e-3]]])
    kin = Kinematics(e, "small", "stress")
    assert derivative_method(law) == "differences"
    with pytest.raises(DerivativeUnavailable, match="not written down"):
        update_derivative(law, kin, law.initial_state(1), MaterialRequest())


if __name__ == "__main__":
    if "--write" in sys.argv:
        PAGE.write_text(page(), encoding="utf-8")
        print(f"wrote {PAGE}")
