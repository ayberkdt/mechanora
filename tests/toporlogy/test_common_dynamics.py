"""VR — vibrations on the common model (preregistration: docs/foundations/prereg/FD_D01_common_dynamics.md)."""
import math
import re
import subprocess

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.optimize as sopt

from _calculix import CCX, deck
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.damping import StructuralLoss
from toporlogy.execution.analyse import run_analysis
from toporlogy.configuration.analysis import read_analysis
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.mesh.mesh import Mesh, box
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.fem.mesh.stability import modes_under, vibrating
from toporlogy.fem.mesh.swing import at_instant, loss_parts, worst_instant
from toporlogy.fem.modal_analysis import modal_analysis, structural_model

E, RHO = 210e9, 7800.0
TAU = 2.0 * math.pi


def beam(n, L, sec, dim=3, shear=False):
    X = np.zeros((n + 1, dim))
    X[:, 0] = np.linspace(0.0, L, n + 1)
    return Frame(X, [[i, i + 1] for i in range(n)], sec, Elastic(E, 0.3, rho=RHO), shear=shear)


def test_vr1_a_free_beam():
    L, sec = 2.0, Section.rectangle(0.02, 0.03)
    r = modal_analysis(structural_model(beam(16, L, sec)), 10)
    b = np.array([sopt.brentq(lambda x: math.cos(x) * math.cosh(x) - 1.0, a, c) for a, c in ((4.0, 5.0), (7.0, 8.0))])
    exact = np.sort([x * x / (TAU * L * L) * math.sqrt(E * I / (RHO * sec.A)) for x in b for I in (sec.Iy, sec.Iz)])
    print("VR1", r.frequency, exact, r.frequency[6:10] / exact - 1.0)
    assert np.abs(r.frequency[:6]).max() < 1e-4 * exact[0]
    assert np.abs(r.frequency[6:10] / exact - 1.0).max() < 2e-3
    assert np.abs(r.effective[:6].sum(axis=0) / r.total - 1.0).max() < 1e-6
    assert (r.effective[6:] / r.total).max() < 1e-6
    assert r.total[0] == pytest.approx(L * sec.A * RHO)


def test_vr2_a_beam_under_tension():
    L, sec, n = 2.0, Section.rectangle(0.02, 0.03), 16
    f = beam(n, L, sec, dim=2).fix(0, ["x", "y"]).fix(n, "y").force(n, [1.0, 0.0], case="N")
    N = f.solve().tension("N")
    critical = math.pi ** 2 * E * sec.Iz / L ** 2
    first = math.pi / (2.0 * L * L) * math.sqrt(E * sec.Iz / (RHO * sec.A))
    s = structural_model(f)
    for q in (-0.9, -0.5, 0.0, 1.0, 3.0):
        got = modal_analysis(s.plus(K=f.stiffness_of_tension(q * critical * N)), 2).frequency
        off = got / [first * math.sqrt(1.0 + q), 4.0 * first * math.sqrt(1.0 + 0.25 * q)] - 1.0
        print("VR2", q, off)
        assert np.abs(off).max() < 1e-3
    red = f.reduce(["N"])
    K, G = (red.reduce_matrix(A).toarray() for A in (f.stiffness(), f.stiffness_of_tension(N)))
    load = 1.0 / sla.eigh(G, K, eigvals_only=True)[-1]
    print("VR2 load", load / critical - 1.0)
    assert load == pytest.approx(critical, rel=1e-3)
    space = beam(n, L, Section.rectangle(0.02, 0.03)).fix(0, ["x", "y", "z", "rx"]).fix(n, ["y", "z"])
    got = modal_analysis(structural_model(space).plus(K=space.stiffness_of_tension(np.full(n, critical))), 4).frequency
    assert np.abs(got[1:2] / (first * math.sqrt(2.0)) - 1.0).max() < 1e-3


@pytest.mark.parametrize("ratio", [0.5, 2.0])
def test_vr3_a_mass_at_the_tip(ratio):
    L, a = 1.0, 0.05
    sec, m = Section.rectangle(a, a), RHO * a * a * L

    def zero(x):
        return 1.0 + math.cos(x) * math.cosh(x) + ratio * x * (math.cos(x) * math.sinh(x) - math.sin(x) * math.cosh(x))
    exact = sopt.brentq(zero, 0.5, 1.87) ** 2 / (TAU * L * L) * math.sqrt(E * sec.Iz / (RHO * sec.A))
    f = beam(12, L, sec).fix(0).mass_at(12, ratio * m)
    got = modal_analysis(structural_model(f), 2).frequency[0]
    g = beam(12, L, sec, shear=True).fix(0).mass_at(12, ratio * m)
    slow = modal_analysis(structural_model(g), 2).frequency[0]
    p = ElasticModel(box(16, 1, 1, L, a, a, "T10"), Elastic(E, 0.3, rho=RHO)).fix("left")
    p.remote("P", "right", [L, a / 2, a / 2]).mass_remote("P", ratio * m)
    solid = modal_analysis(structural_model(p), 2).frequency[0]
    print("VR3", ratio, exact, got / exact - 1.0, solid / slow - 1.0)
    assert got == pytest.approx(exact, rel=1e-3)
    assert solid == pytest.approx(slow, rel=0.01)


def assembled():
    """Two blocks with different meshes tied to each other, a point with a mass, an oblique roller."""
    a, b = box(6, 2, 2, 60.0, 20.0, 10.0, "H8"), box(5, 3, 2, 50.0, 20.0, 10.0, "H8")
    X = np.vstack([a.points, b.points + [60.0, 0.0, 0.0]])
    # the end of the second block is cut at an angle, and a roller runs along the cut
    end = X[:, 0] > 60.0 + 1e-9
    X[end, 0] += (X[end, 0] - 60.0) / 50.0 * 0.4 * (X[end, 2] - 5.0)
    mesh = Mesh(X, np.vstack([a.cells, b.cells + a.n_nodes]), "H8")
    m = ElasticModel(mesh, Elastic(210000.0, 0.3, rho=7.85e-9))

    def at(x0):
        return lambda x: np.abs(x[:, 0] - x0) < 1e-6
    m.fix(at(0.0)).tie(m.facets(at(60.0))[m.facets(at(60.0))[:, 0] >= a.n_cells],
                       m.facets(at(60.0))[m.facets(at(60.0))[:, 0] < a.n_cells])
    top = m.facets(lambda x: (np.abs(x[:, 2] - 10.0) < 1e-6) & (x[:, 0] < 21.0))
    m.remote("P", top, [10.0, 10.0, 25.0]).mass_remote("P", 2e-5, [1e-3, 1e-3, 1e-3])
    m.roller(m.facets(lambda x: np.abs(x[:, 0] - 110.0 - 0.4 * (x[:, 2] - 5.0)) < 1e-6))
    m.load_remote("P", force=[0.0, 0.0, 1.0], case="a")
    m.force(m.facets(lambda x: (np.abs(x[:, 2]) < 1e-6) & (x[:, 0] > 85.0)), force=[0.0, 1.0, 2.0], case="b")
    m.pressure(m.facets(lambda x: (np.abs(x[:, 2] - 10.0) < 1e-6) & (x[:, 0] > 61.0)), 2.0, case="press")
    return m


def test_vr4_the_modes_of_the_model():
    m = assembled()
    f = m.modes(6)[0]
    got = modal_analysis(structural_model(m), 6)
    u = m.solve()
    under, there = modes_under(u, "press", 6)[0], modal_analysis(vibrating(u, "press"), 6).frequency
    print("VR4", f, got.frequency[:6] / f - 1.0, under / f, there[:6] / under - 1.0)
    assert np.abs(got.frequency[:6] / f - 1.0).max() < 1e-7
    assert np.abs(there[:6] / under - 1.0).max() < 1e-7
    assert np.abs(under / f - 1.0).max() > 1e-5
    b = ElasticModel(box(4, 4, 4, 20.0, 20.0, 20.0, "H8"), Elastic(210000.0, 0.3, rho=7.85e-9)).fix("bottom")
    b.roller("right")
    assert np.abs(modal_analysis(structural_model(b), 4).frequency[:4] / b.modes(4)[0] - 1.0).max() < 1e-7


def test_vr5_two_forces_two_places():
    m = assembled()
    s = structural_model(m)
    names, F = m.loads()
    B = F[:, [names.index("a"), names.index("b")]]
    fr = FrequencyResponse(s, StructuralLoss(0.03))
    top = modal_analysis(s, 6).frequency[5]
    w = TAU * np.geomspace(0.02 * top, 0.9 * top, 40)
    direct, modal = fr.direct(w, B, B), fr.modal(w, B, B, 6)
    off = np.abs(direct.value - modal.value)
    print("VR5", (off / np.abs(direct.value).max(axis=2, keepdims=True)).max(), (off / modal.bound).max(),
          np.abs(direct.value[0, 1] - direct.value[1, 0]).max() / np.abs(direct.value[0, 1]).max())
    assert (off <= modal.bound * (1.0 + 1e-6) + 1e-12 * np.abs(direct.value).max()).all()
    assert (off / np.abs(direct.value).max(axis=2, keepdims=True)).max() < 0.01
    assert np.abs(direct.value[0, 1] - direct.value[1, 0]).max() < 1e-9 * np.abs(direct.value[0, 1]).max()


@pytest.mark.skipif(CCX is None, reason="ccx (CalculiX) is not installed")
def test_vr6_calculix(tmp_path):
    e, nu, rho = 210000.0, 0.3, 7.85e-9
    mesh = box(12, 2, 2, 120.0, 20.0, 10.0, "T10")
    m = ElasticModel(mesh, Elastic(e, nu, rho=rho)).fix("left")
    tip = int(np.argmin(np.linalg.norm(mesh.points - [120.0, 10.0, 5.0], axis=1)))
    fixed = np.flatnonzero(np.abs(mesh.points[:, 0]) < 1e-9)
    end = np.flatnonzero(np.abs(mesh.points[:, 0] - 120.0) < 1e-9)
    text = (f"*MATERIAL, NAME=M\n*ELASTIC\n{e},{nu}\n*DENSITY\n{rho}\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n"
            f"*NSET, NSET=TIP\n{tip + 1}\n*NSET, NSET=FIX\n" + "\n".join(str(i + 1) for i in fixed)
            + "\n*BOUNDARY\nFIX,1,3\n")
    step = ("*STEP\n*FREQUENCY, STORAGE=YES\n12\n*END STEP\n*STEP\n*STEADY STATE DYNAMICS\n100.,1500.,9,1.\n"
            "*MODAL DAMPING\n1,12,0.02\n*CLOAD\nTIP,3,10.\n*NODE PRINT, NSET=TIP\nU\n*END STEP")
    p = deck(tmp_path, mesh, step, text)
    subprocess.run([CCX, "-i", p.stem], cwd=p.parent, capture_output=True, timeout=600, check=True)
    dat = p.with_suffix(".dat").read_text()
    f = frequencies(dat)
    s = structural_model(m)
    r = modal_analysis(s, 6)
    print("VR6", f[:6], r.frequency[:6] / f[:6] - 1.0)
    assert np.abs(r.frequency[:6] / f[:6] - 1.0).max() < 1e-4
    rows = re.findall(r"for set TIP and time\s+(\S+)\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)", dat)
    at = np.array([float(q[0]) for q in rows[::2]])
    there = np.array([float(a[3]) + 1j * float(b[3]) for a, b in zip(rows[::2], rows[1::2], strict=True)])
    c = 3 * tip + 2
    fr = FrequencyResponse(s, ratios=0.02)
    here = 10.0 * fr.modal(TAU * at, [c], [c], 12, 0).value[0, 0]
    full = 10.0 * fr.modal(TAU * at, [c], [c], 12, 1).value[0, 0]
    print("VR6 response", at, np.abs(here - there).max() / np.abs(there).max(), np.abs(full / there - 1.0).max())
    assert len(at) > 5
    assert np.abs(here - there).max() < 1e-3 * np.abs(there).max()
    pull = "\n".join(f"{i + 1},1,{40000.0 / len(end)}" for i in end)
    step = (f"*STEP, NLGEOM\n*STATIC\n1.,1.\n*CLOAD\n{pull}\n*END STEP\n*STEP, PERTURBATION\n*FREQUENCY\n4\n*END STEP")
    q = deck(tmp_path, mesh, step, text, name="under")
    subprocess.run([CCX, "-i", q.stem], cwd=q.parent, capture_output=True, timeout=600, check=True)
    f = frequencies(q.with_suffix(".dat").read_text())
    F = np.zeros(m.n)
    F[3 * end] = 40000.0 / len(end)
    m._extra_load("pull", 3 * end, F[3 * end])
    got = modal_analysis(vibrating(m.solve(), "pull"), 4).frequency[:4]
    print("VR6 under load", f[:4], got / f[:4] - 1.0, got[0] / r.frequency[0])
    assert np.abs(got / f[:4] - 1.0).max() < 1e-3
    assert got[0] > 1.05 * r.frequency[0]


def frequencies(dat):
    block = dat.split("E I G E N V A L U E   O U T P U T")[-1].split("P A R T I C I P A T I O N")[0]
    return np.array([float(q.split()[3]) for q in block.splitlines() if re.match(r"\s+\d+\s+[-\d.]+E", q)])


@pytest.mark.parametrize("eta", [0.02, 0.2])
def test_vr7_a_mass_that_is_shaken(eta):
    m = ElasticModel(box(2, 2, 2, 10.0, 10.0, 10.0, "H8"), Elastic(1000.0, 0.0, rho=1e-9)).fix("back")
    m.remote("P", "front", [5.0, 5.0, 10.0]).mass_remote("P", 1.0, [1e6, 1e6, 1e6])
    s = structural_model(m)
    w0 = math.sqrt(1000.0 * 100.0 / 10.0 / 1.0)
    c = np.zeros((m.n_total, 1))
    c[m.points["P"].first + 2] = 1.0
    fr = FrequencyResponse(s, StructuralLoss(eta))
    x = np.array([0.1, 0.7, 0.98, 1.0, 1.3, 3.0])
    got = np.abs(fr.base(w0 * x, [0.0, 0.0, 1.0], c).value[0, 0])
    exact = np.abs((1.0 + 1j * eta) / (1.0 + 1j * eta - x * x))
    from toporlogy.fem.resonance import band_peak
    top = band_peak(fr, None, c, 0.2 * w0, 2.0 * w0, "acceleration", base=[0.0, 0.0, 1.0])
    print("VR7", eta, got / exact - 1.0, top.value * eta / math.sqrt(1.0 + eta * eta) - 1.0, top.at / w0)
    assert np.abs(got / exact - 1.0).max() < 1e-3
    assert top.value == pytest.approx(math.sqrt(1.0 + eta * eta) / eta, rel=1e-3)
    assert top.at == pytest.approx(w0, rel=1e-3)


def test_vr8_two_materials():
    mesh = box(12, 2, 4, 120.0, 20.0, 12.0, "H8")
    layer = (mesh.cell_centroids()[:, 2] > 9.0).astype(int)
    mesh = Mesh(mesh.points, mesh.cells, "H8", layer, mesh.facet_sets, mesh.node_sets, {"steel": 0, "soft": 1})
    m = ElasticModel(mesh, {"steel": Elastic(210000.0, 0.3, rho=7.85e-9), "soft": Elastic(2000.0, 0.4, rho=1.2e-9)})
    m.fix("left").force("right", force=[0.0, 0.0, 1.0], case="F")
    s, B = structural_model(m), m.loads()[1]
    fr = FrequencyResponse(s, parts=loss_parts(m, s, {0: 0.001, 1: 0.2}))
    r = modal_analysis(s, 4)
    f1 = r.frequency[0]
    small = fr.reduced(B, B, TAU * 0.5 * f1, TAU * 1.5 * f1)
    w = TAU * f1 * np.array([0.6, 0.95, 1.0, 1.02, 1.4])
    direct = fr.direct(w, B, B).value[0, 0]
    print("VR8", np.abs(small.value(w)[0, 0] / direct - 1.0).max())
    assert np.abs(small.value(w)[0, 0] / direct - 1.0).max() < 1e-4
    with pytest.raises(ValueError, match="couple the modes"):
        fr.modal(w, B, B, 4)
    phi = r.modes[s.free, 0]
    of = [float(phi @ (K @ phi)) for K, _ in fr.parts]
    eta = (0.001 * of[1] + 0.2 * of[2]) / sum(of)
    top = small.largest(0, 1e-3)
    guess = float((B[:, 0] @ r.modes[:, 0]) ** 2 / (eta * r.eigenvalue[0]))
    print("VR8 peak", eta, top.value / guess - 1.0, of[0] / sum(of))
    assert top.value == pytest.approx(guess, rel=0.05)
    assert abs(of[0]) < 1e-9 * sum(of)


def plate(n):
    """Frequencies of bending of a plate on simple supports over those of the plate theory."""
    a, h, nu = 1.0, 0.01, 0.3
    mesh = box(n, n, 1, a, a, h, "H8")
    m = ElasticModel(mesh, Elastic(E, nu, rho=RHO), thin=True)
    X = mesh.points
    rim = np.flatnonzero((X[:, 0] < 1e-9) | (X[:, 1] < 1e-9) | (X[:, 0] > a - 1e-9) | (X[:, 1] > a - 1e-9))
    m.fix(rim, "z").fix(np.flatnonzero(np.linalg.norm(X[:, :2], axis=1) < 1e-9)[:1], "xy")
    m.fix(np.flatnonzero(np.linalg.norm(X[:, :2] - [a, 0.0], axis=1) < 1e-9)[:1], "y")
    r = modal_analysis(structural_model(m), 12)
    D = E * h ** 3 / (12.0 * (1.0 - nu * nu))
    exact = math.pi / 2.0 * np.array([2.0, 5.0, 5.0, 8.0, 10.0]) * math.sqrt(D / (RHO * h)) / a ** 2
    bend = r.frequency[r.effective[:, 2] + (r.modes.reshape(-1, 3, r.modes.shape[1])[:, 2] ** 2).sum(axis=0) > 10.0 * (
        r.modes.reshape(-1, 3, r.modes.shape[1])[:, 0] ** 2).sum(axis=0)]
    return bend[:5] / exact - 1.0


def test_vr9_a_plate_of_thin_cells():
    coarse, fine = plate(16), plate(32)
    print("VR9", coarse, fine, coarse / fine)
    assert np.abs(fine).max() < 0.01
    assert (np.abs(fine) < 0.35 * coarse).all()


FILE = """
name: shaker
units: {length: mm, force: N, mass: t}
part: {type: box, size: [120, 20, 10], cells: [10, 2, 1]}
material: {E: 210000, nu: 0.3, rho: 7.85e-9, alpha: 1.2e-5, yield: 500}
points: {head: {where: right, at: [130, 10, 5]}}
supports: [{type: fixed, where: left}]
loads:
  push: [{type: force, where: right, force: [0, 3, 10]}]
  pull: [{type: force, where: right, force: [20000, 0, 0]}]
  warm: [{type: temperature, change: 20}]
combinations: {both: {push: 2, pull: 0}}
modes: 4
"""
PUSH = "{name: push, load: push, from: 20, to: 6000, damping: 0.02, watch: [{at: [120, 10, 5], along: z, name: tip}]}"


def read(tmp_path, more, name="a.yaml"):
    p = tmp_path / name
    p.write_text(FILE + more)
    return read_analysis(p)


def test_vr10_the_largest_amplitude(tmp_path):
    o = run_analysis(read(tmp_path, f"response:\n  - {PUSH}\n  - {PUSH.replace('name: push, load: push', 'name: twice, load: both')}\n"
                          "limits:\n  - {response: push, watch: tip, upper: 1}\n  - {response: push, stress: von_mises, upper: 10}\n"))
    q, twice = o.summary["response"]
    w = q["watch"][0]
    m = o.model
    fr = FrequencyResponse(structural_model(m), ratios=0.02)
    names, F = m.loads()
    c = np.zeros((m.n_total, 1))
    node = int(np.argmin(np.linalg.norm(m.mesh.points - [120.0, 10.0, 5.0], axis=1)))
    c[3 * node + 2] = 1.0
    sweep = np.abs(fr.modal(TAU * np.geomspace(20.0, 6000.0, 4000), F[:, [names.index("push")]], c, 20).value).max()
    print("VR10", w["value"], sweep / w["value"] - 1.0, w["bounds"], twice["watch"][0]["value"] / w["value"])
    assert sweep <= w["bounds"][1]
    assert sweep > 0.995 * w["value"]
    assert twice["watch"][0]["value"] == pytest.approx(2.0 * w["value"], rel=1e-3)
    # the largest stress lies at the end of the clamped face and has no finite value (FD_T01, held edges); it was FAIL before
    assert [v["verdict"] for v in o.summary["limits"]] == ["PASS", "UNVERIFIED"] and "90 degrees" in o.summary["limits"][1]["why"]
    assert o.summary["modes counted"] and len(o.summary["frequencies"][0]["mass"]) == 3
    assert {"linear_vibration", "one_damping_for_all_modes"} <= {v["name"] for v in o.summary["assumptions"]}


def test_vr11_the_instant_of_the_largest_stress():
    m = ElasticModel(box(6, 2, 2, 60.0, 20.0, 10.0, "T10"), Elastic(210000.0, 0.3, rho=7.85e-9)).fix("left")
    m.force("right", force=[0.0, 0.0, 10.0], case="a").force("right", force=[0.0, 25.0, 0.0], case="b")
    s = structural_model(m)
    f = modal_analysis(s, 2).frequency
    B = m.loads()[1]
    U = FrequencyResponse(s, StructuralLoss(0.05)).field(TAU * f[0] * 1.02, B) @ np.array([[1.0], [1j]])
    state, k, top = worst_instant(m, U, ["x"])
    here = recover_stress(state, "x").largest()[0]
    turns = np.exp(1j * np.linspace(0.0, math.pi, 720, endpoint=False))
    many = at_instant(m, (U * turns).real, [str(i) for i in range(720)])
    each = max(recover_stress(many, str(i)).largest()[0] for i in range(0, 720, 8))
    print("VR11", top, here / top[0] - 1.0, each / top[0] - 1.0)
    assert k == 0
    assert here == pytest.approx(top[0], rel=1e-9)
    assert top[0] * (1.0 - 1e-3) < each <= top[0] * (1.0 + 1e-9)


@pytest.mark.parametrize(("old", "new", "says"), [
    ("damping: 0.02, ", "", "needs one of damping"),
    ("load: push, ", "", "needs one of load"),
    ("load: push", "load: warm", "does not swing with the forces"),
    ("load: push", "load: shove", 'no load case "shove"'),
    ("from: 20", "from: 9000", "must lie above from"),
    ("along: z, name: tip", "along: q", "x | y | z"),
    ("at: [120, 10, 5]", "point: hand", 'no point "hand"'),
    ("damping: 0.02", "loss: {iron: 0.1}", "no material of a region"),
])
def test_vr12_what_it_refuses(tmp_path, old, new, says):
    assert old in PUSH
    with pytest.raises(ConfigError, match=re.escape(says)):
        run_analysis(read(tmp_path, f"response:\n  - {PUSH.replace(old, new)}\n"))


def test_vr12_limits_and_supports(tmp_path):
    base = PUSH.replace("load: push", "base: {along: z, acceleration: 9810}")
    o = run_analysis(read(tmp_path, f"response:\n  - {base.replace('along: z, name', 'along: z, take: acceleration, name')}\n"))
    assert o.summary["response"][0]["watch"][0]["value"] > 9810.0
    assert "supports_move_alike" in {v["name"] for v in o.summary["assumptions"]}
    with pytest.raises(ConfigError, match="needs one of watch"):
        read(tmp_path, f"response:\n  - {PUSH}\nlimits: [{{response: push, upper: 1}}]\n")
    with pytest.raises(ConfigError, match='no response "pul"'):
        read(tmp_path, f"response:\n  - {PUSH}\nlimits: [{{response: pul, watch: tip, upper: 1}}]\n")
    with pytest.raises(ConfigError, match="without a history"):
        read(tmp_path, f"response:\n  - {PUSH}\nhistory: {{step: 1, report: {{end: 1}}, loads: {{push: {{ramp: 1}}, "
                       "pull: {ramp: 1}, warm: {ramp: 1}}}\n")
