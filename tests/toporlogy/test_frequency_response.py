"""DY11: frequency response functions, directly and from modes with a bound (prereg DY11_frequency_response.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.core.damping import ConstantLoss, FractionalZener, KelvinVoigt, Relaxation, StructuralLoss
from toporlogy.core.domain import Domain
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.random_vibration import von_mises_form
from toporlogy.core.viscoelastic import PronySeries
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.frequency_response import FrequencyResponse, cycle_peak, phasor
from toporlogy.fem.harmonic import Damping, HarmonicElasticity
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.optimization.stress import centroid_stress
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness, SingularDynamicStiffness, work_given

RNG = np.random.default_rng
MODELS: dict[str, Any] = {
    "structural": StructuralLoss(0.03), "constant loss": ConstantLoss(0.03, 1.0), "Kelvin-Voigt": KelvinVoigt(0.02),
    "relaxation": Relaxation(PronySeries(1.0, np.array([0.1, 0.05]), np.array([1.0, 0.1]))),
    "fractional": FractionalZener(1.0, 0.3, 0.5, 0.5)}


def bare(K: np.ndarray, M: np.ndarray, per_node: int = 1) -> StructuralModel:
    """A model without geometry."""
    n = len(K)
    return StructuralModel(sp.csr_matrix(K), sp.csr_matrix(M), sp.csr_matrix(M), np.arange(n), np.zeros((n // per_node, per_node)), per_node)


def held(shape: tuple[int, ...], h: float = 1.0, element: str | None = None, nu: float = 0.3) -> Modal:
    d = Domain(shape, h=h)
    return Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=nu, element=element)


def test_fr1_two_masses() -> None:
    """All functions of two masses in closed form, for every damping model; what an inverse means."""
    w = np.linspace(0.2, 3.0, 15)
    k1, k2, m1, m2 = 2.0, 3.0, 1.0, 0.5
    K, M = np.array([[k1 + k2, -k2], [-k2, k2]]), np.diag([m1, m2])
    worst = {}
    for name, g in MODELS.items():
        t = FrequencyResponse(bare(K, M), g, alpha=0.04).direct(w, [0, 1], [0, 1])
        x = g(1j * w)
        a, b, c = x * (k1 + k2) - w ** 2 * m1 + 0.04j * w * m1, -x * k2, x * k2 - w ** 2 * m2 + 0.04j * w * m2
        D = a * c - b * b
        H = np.array([[c, -b], [-b, a]]) / D
        T = np.array([[a, b], [b, c]])
        worst[name] = max(float(np.abs(p / q - 1).max()) for p, q in (
            (t.value, H), (t.mobility, 1j * w * H), (t.accelerance, -w ** 2 * H), (t.stiffness, T), (t.impedance, T / (1j * w)),
            (t.apparent_mass, -T / w ** 2)))
    alone = 1 / t.value[0, 0] / (a - b * b / c) - 1                                              # the other mass free: condensed stiffness
    print("FR1", worst, "1/H_ii is the condensed stiffness", np.abs(alone).max(), "and not T_ii", np.abs(1 / t.value[0, 0] / a - 1).max())
    assert max(worst.values()) <= 1e-12 and np.abs(alone).max() <= 1e-12 and np.abs(1 / t.value[0, 0] / a - 1).max() > 0.1
    s = FrequencyResponse(bare(np.array([[4.0]]), np.eye(1)), StructuralLoss(0.1)).base([1.0, 2.0, 3.0], [1.0], [0])
    r2 = np.array([1.0, 2.0, 3.0]) ** 2 / 4
    assert np.abs(np.abs(s.value[0, 0]) / np.sqrt((1 + 0.01) / ((1 - r2) ** 2 + 0.01)) - 1).max() <= 1e-12


def test_fr2_the_bound_holds() -> None:
    """Few modes against all of them: the error never exceeds the bound, over the computed modes and above them, for four
    kinds of damping, with and without corrections, for a held and for a free body."""
    rng = RNG(0)
    rows: dict[str, Any] = {}
    d = Domain((6, 2, 2), h=1.0)
    free = Modal(d, [], nu=0.3, sigma=-0.01)
    for body, m in (("held", held((6, 2, 2))), ("free", free)):
        s = structural_model(m, rng.uniform(0.5, 1, m.n_elements), rng.uniform(0.5, 1, m.n_elements))
        lam, Phi = sla.eigh(s.K.toarray(), s.M.toarray())
        lam = np.where(np.abs(lam) < 1e-10, 0.0, lam)
        f = [s.free.size - 1, s.free.size - 2, 17]
        dofs = s.free[f]
        k = 10
        w = np.linspace(0.02, 1.4 * math.sqrt(lam[k]), 400)
        for name, r in (("structural", FrequencyResponse(s, StructuralLoss(0.02))), ("relaxation", FrequencyResponse(s, MODELS["relaxation"], alpha=0.01)),
                        ("constant loss", FrequencyResponse(s, ConstantLoss(0.05, 0.3))), ("ratios", FrequencyResponse(s, ratios=0.01))):
            if r.ratios is None:
                den = r.modulus(1j * w) * lam[:, None] - w ** 2 + 1j * w * r.alpha
            else:
                den = lam[:, None] - w ** 2 + 0.02j * np.sqrt(lam)[:, None] * w
            H = np.einsum("pi,mi,iw->pmw", Phi[f], Phi[f], 1 / den)
            for q in (0, 1) if r.ratios is not None else (0, 1, 2, 3):
                t = r.modal(w, dofs, dofs, k, q)
                err = np.abs(t.value - H)
                floor = 1e-9 * np.abs(H).max()
                low = w < 0.5 * math.sqrt(lam[k])
                with np.errstate(invalid="ignore"):
                    over = float((err / (t.bound + floor)).max())
                rows[f"{body} {name} {q}"] = (round(over, 3), float((err / np.abs(H))[:, :, low].max()), float(np.median((t.bound / np.maximum(err, 1e-300))[[0, 1, 2], [0, 1, 2]][:, low])))
    for key, v in rows.items():
        print("FR2", key, "error/bound", v[0], "relative error at low frequencies", f"{v[1]:.1e}", "bound/error of driving points", round(v[2], 2))
    assert max(v[0] for v in rows.values()) <= 1.0
    for b in ("held", "free"):
        for name in ("structural", "relaxation", "constant loss"):
            e = [rows[f"{b} {name} {q}"][1] for q in range(4)]
            assert e[1] <= 0.5 * e[0] and e[2] <= 0.5 * e[1]
    assert max(v[2] for key, v in rows.items() if not key.endswith("0")) <= 2


def test_fr3_viscoelastic_rod() -> None:
    """Axial receptance of a rod with a modulus that depends on the frequency: tan(κL)/(E*Aκ), κ = ω√(ρ/E*)."""
    L, g = 8.0, FractionalZener(1.0, 0.4, 2.0, 0.6)
    w = np.linspace(0.05, 1.1, 30)                                                            # over three resonances
    E = g(1j * w)
    kap = w * np.sqrt(1 / E)
    exact = np.tan(kap * L) / (E * kap)
    err = []
    for n in (16, 32, 64):
        m = held((n, 2), L / n, "Q4", 0.0)
        s = structural_model(m)
        end = np.flatnonzero(np.isclose(np.asarray(m.domain.node_coords())[:, 0], L))
        F = np.zeros((s.ndof, 1))
        F[2 * end, 0] = np.array([0.5, 1.0, 0.5])[np.argsort(np.argsort(np.asarray(m.domain.node_coords())[end, 1]))] / 2
        H = FrequencyResponse(s, g).direct(w, F, [int(2 * end[0])]).value[0, 0] * (2 * L / n)                    # times the area
        err.append(float(np.abs(H / exact - 1).max()))
    order = np.log2(np.array(err[:-1]) / err[1:])
    print("FR3 errors", err, "orders", order)
    assert err[-1] <= 0.02 and (np.abs(order - 2) <= 0.25).all()


def test_fr4_energy() -> None:
    """What the forces put in per cycle is what the two materials, the dampers and the ground take."""
    rng = RNG(1)
    m = held((6, 2, 2))
    soft = np.zeros(m.n_elements, bool)
    soft[::3] = True
    s = structural_model(m)
    parts = [(m.stiffness(np.where(soft, 0.0, 1.0)), MODELS["structural"]), (m.stiffness(np.where(soft, 0.3, 0.0)), FractionalZener(1.0, 2.0, 1.0, 0.5))]
    dash = np.zeros(m.n_free)
    dash[[5, 77]] = 0.2
    r = FrequencyResponse(s, parts=parts, alpha=0.01, viscous=sp.diags(dash))
    worst = 0.0
    F = rng.normal(size=(s.ndof, 3)) + 0.0
    for w in (0.05, 0.3, 0.9):
        U = r.direct([w], F).value[:, :, 0][s.free]
        took, gave = r.operator.work_taken(w, U), work_given(F[s.free], U)
        worst = max(worst, float(np.abs(took.sum(0) / gave - 1).max()))
        assert (took >= 0).all() and (gave > 0).all()
    print("FR4 balance", worst, "shares", took[:, 0] / gave[0])
    assert worst <= 1e-9


def test_fr5_moving_supports() -> None:
    """All supports moved alike give the answer of the relative formulation; their force is mass times acceleration; two
    supports that move against each other."""
    d = Domain((8, 2), h=1.0)
    x = np.asarray(d.node_coords())
    root = d.dofs(np.flatnonzero(x[:, 0] == 0))
    fixed, loose = Modal(d, root, nu=0.3), Modal(d, [], nu=0.3, sigma=-0.01)
    g, w = ConstantLoss(0.05, 0.2), np.array([0.02, 0.11, 0.35, 0.8])
    tip = np.array([d.ndof - 1, d.ndof - 2])
    a = FrequencyResponse(structural_model(fixed), g)
    b = FrequencyResponse(structural_model(loose), g)
    rel = a.base(w, [0.0, 1.0], tip)
    err, newton = 0.0, 0.0
    for j, q in enumerate(w):
        U, f = b.driven(q, root, np.tile([0.0, 1.0], len(root) // 2) * (-1 / q ** 2))
        err = max(err, float(np.abs(-q * q * U[tip] / rel.value[:, 0, j] - 1).max()))
        momentum = (structural_model(loose).whole @ (-q * q * U.real) + 1j * (structural_model(loose).whole @ (-q * q * U.imag)))
        newton = max(newton, abs(f[1::2].sum() / momentum[1::2].sum() - 1))
    mod = a.base(w, [0.0, 1.0], tip, k=6, corrections=2)
    inside = float((np.abs(mod.value - rel.value) / mod.bound).max())
    far = np.flatnonzero(x[:, 0] == 8)
    ends = np.r_[root, d.dofs(far)]
    pull = np.where(ends % 2 == 0, np.where(np.isin(ends // 2, far), 1.0, -1.0), 0.0)
    U, f = b.driven(1e-4, ends, pull)
    mid = np.abs(U[2 * np.flatnonzero(x[:, 0] == 4)]).max()
    stiff = f[: len(root)][::2].sum().real / g(1e-4j).real
    print("FR5 relative and driven", err, "Newton", newton, "modal error/bound", inside, "middle", mid, "force", stiff)
    assert err <= 1e-9 and newton <= 1e-9 and inside <= 1 and mid <= 1e-9 and -0.6 <= stiff <= -0.5


def test_fr6_largest_value_of_a_cycle() -> None:
    """Von Mises stress and displacement over a cycle against 20 000 phases."""
    rng = RNG(2)
    t = np.linspace(0, 2 * np.pi, 20001)
    worst, over = 0.0, 0.0
    for n in (3, 6):
        V = von_mises_form(n)
        for _ in range(40):
            x = rng.normal(size=n) + 1j * rng.normal(size=n)
            y = np.real(x[:, None] * np.exp(1j * t))
            far = math.sqrt(np.einsum("it,ij,jt->t", y, V, y).max())
            worst = max(worst, abs(cycle_peak(x, V) / far - 1))
            over = max(over, math.sqrt((x.conj() @ V @ x).real) / far)
        assert over <= math.sqrt(2) + 1e-9
    e = cycle_peak(np.array([3.0, 4.0j]))
    circle = abs(cycle_peak(np.array([1.0, 1.0j])) - 1)                                       # and the root of squares gives √2
    m = held((8, 3))
    s = structural_model(m)
    U = FrequencyResponse(s, StructuralLoss(0.1)).direct([0.05], [s.ndof - 1]).value[:, 0, 0]
    import torch
    sig = phasor(lambda u: centroid_stress(m.domain, torch.from_numpy(u)[:, None], 0.3).numpy()[..., 0], U)
    vm = cycle_peak(sig if sig.shape[-1] == 3 else sig.T, von_mises_form(3))
    at = np.asarray(m.domain.element_centers())[vm.argmax()]
    print("FR6 against phases", worst, "root of squares over it", over, "ellipse", e, "hottest element at", at, vm.max())
    assert worst <= 1e-7 and max(abs(e - 4), circle) <= 1e-14 and at[0] < 1


def test_fr7_many_forces() -> None:
    """Reciprocity, also with a gyroscopic term; the largest singular value is the largest gain of any force pattern."""
    rng = RNG(3)
    A = rng.normal(size=(12, 12))
    K, M = A @ A.T + np.eye(12), np.diag(rng.uniform(1, 2, 12))
    S = rng.normal(size=(12, 12))
    G = 0.3 * (S - S.T)
    w = np.linspace(0.3, 5, 9)
    plain = FrequencyResponse(bare(K, M), StructuralLoss(0.05)).direct(w, [0, 3, 5], [0, 3, 5]).value
    one, other = (FrequencyResponse(bare(K, M), StructuralLoss(0.05), viscous=x).direct(w, [0, 3, 5], [0, 3, 5]) for x in (G, -G))
    rec = np.abs(plain - plain.transpose(1, 0, 2)).max() / np.abs(plain).max(), np.abs(one.value - other.value.transpose(1, 0, 2)).max() / np.abs(one.value).max()
    turned = np.abs(one.value - one.value.transpose(1, 0, 2)).max() / np.abs(one.value).max()
    best = np.zeros(w.size)
    for _ in range(3000):
        f = rng.normal(size=3) + 1j * rng.normal(size=3)
        best = np.maximum(best, np.linalg.norm(np.einsum("pmw,m->pw", one.value, f / np.linalg.norm(f)), axis=0))
    top = one.singular_values[0]
    gain = [abs(np.linalg.norm(one.value[:, :, j] @ one.worst_forces(j)[1]) / top[j] - 1) for j in range(w.size)]
    print("FR7 reciprocity", rec, "without it", turned, "random patterns reach", (best / top).min(), (best / top).max(), "worst forces", max(gain))
    assert max(rec) <= 1e-12 and turned > 1e-2 and (best <= top * (1 + 1e-12)).all() and (best / top).min() >= 0.95 and max(gain) <= 1e-12


def test_fr8_other_ways_and_refusals() -> None:
    """The grid solution of `fem.harmonic`; a general mesh and a laminated shell, directly and from modes; refusals."""
    d = Domain((8, 3), h=0.5)
    root = d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0))
    old = HarmonicElasticity(d, root, damping=Damping(0.02, 0.01, 0.03))
    w, one = np.array([0.05, 0.4]), np.ones(d.ne)
    F = np.zeros(d.ndof)
    F[-1] = 1.0
    s = structural_model(old.modal)

    class Both:                                                                              # loss factor and Rayleigh β together
        def __call__(self, z: Any) -> Any:
            return 1 + 0.02j + 0.03 * np.asarray(z)
    new = FrequencyResponse(s, Both(), alpha=0.01).direct(w, F[:, None]).value[:, 0]
    grid = float(np.abs(new - old.solve_numpy(one, one, F, w)[:, 0]).max() / np.abs(new).max())
    mesh = rectangle(8, 2, 4.0, 1.0, "Q9")
    el = MeshElasticity(MeshDomain(mesh), D_plane_stress(0.3), (2 * np.flatnonzero(mesh.points[:, 0] < 1e-9)[:, None] + [0, 1]).ravel())
    sheet = flat_rectangle(1.0, 0.6, 8, 5)
    n0 = np.flatnonzero(sheet.nodes[:, 0] == 0)
    shell = LaminatedShell(sheet, LaminateSection.isotropic(70.0, 0.3, 0.02, rho=2.7), (6 * n0[:, None] + np.arange(6)).ravel())
    inside = {}
    for name, model in (("mesh", structural_model(MeshModal(el))), ("shell", structural_model(shell))):
        r = FrequencyResponse(model, StructuralLoss(0.02))
        out = [int(model.free[-1]), int(model.free[model.free.size // 2])]
        top = math.sqrt(r.modes(8).lam[5])
        x = np.linspace(0.05, 1, 12) * top
        a, b = r.direct(x, out, out), r.modal(x, out, out, 8, 2)
        inside[name] = float((np.abs(a.value - b.value) / (b.bound + 1e-9 * np.abs(a.value).max())).max()), float(np.abs(a.value - b.value).max() / np.abs(a.value).max())
    print("FR8 grid", grid, "mesh and shell: error/bound, error", inside)
    assert grid <= 1e-10 and max(v[0] for v in inside.values()) <= 1
    with pytest.raises(SingularDynamicStiffness, match="singular"):
        DynamicStiffness(np.eye(1), [(4.0 * np.eye(1), None)]).solve(2j, np.ones(1))
    r = FrequencyResponse(s, parts=[(s.K, StructuralLoss(0.1)), (s.K, None)])
    with pytest.raises(ValueError, match="couple the modes"):
        r.modal(w, [int(s.free[0])], [int(s.free[0])])
    with pytest.raises(ValueError, match="held by a support"):
        r.driven(1.0, [int(root[0])], [1.0])
    with pytest.raises(ValueError, match="belong to modes"):
        FrequencyResponse(s, ratios=0.01).direct(w, [int(s.free[0])])
    with pytest.raises(ValueError, match="stand alone"):
        FrequencyResponse(s, StructuralLoss(0.1), ratios=0.01)
    with pytest.raises(ValueError, match="as many forces as places"):
        FrequencyResponse(s).direct(w, [int(s.free[0])], [int(s.free[0]), int(s.free[1])]).stiffness.sum()
    with pytest.raises(ValueError, match="once"):
        DynamicStiffness(np.eye(2), [(np.eye(2), None)], order=np.array([0, 0]))
