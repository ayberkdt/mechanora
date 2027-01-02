"""LP — large plastic strains beside another program, softening on several meshes, and the state of a part on another mesh
(preregistration: docs/foundations/prereg/FD_M05_large_plasticity_and_transfer.md)."""
import math
from dataclasses import replace

import numpy as np
import pytest
from _calculix import CCX, run_history

from toporlogy.core import drawing as dr
from toporlogy.core.creep import NortonCreep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.finite_plasticity import FiniteGTNHencky, FiniteJ2Hencky, FinitePerzynaHencky
from toporlogy.core.finite_viscoelastic import FiniteMaxwellHencky
from toporlogy.core.hyperelastic import MooneyRivlin
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.transfer import move_field, transfer_state

E, NU = 200000.0, 0.3
K, G = E / 3 / (1 - 2 * NU), E / 2 / (1 + NU)
RAMP = Course([0.0, 1.0], [0.0, 1.0])
STEEL = Elastic(E, NU, alpha=1.2e-5)


def j2(large=False):
    return FiniteJ2Hencky(K, G, 250.0, 2000.0) if large else PhysicalJ2(K, G, 250.0, 2000.0)


def off(a, b):
    """Largest difference over the largest value of ``b``."""
    return float(np.abs(np.asarray(a) - np.asarray(b)).max() / max(np.abs(np.asarray(b)).max(), 1e-300))


# ------------------------------------------------------------------------------------------ LP1: a neck
KN, GN = 164206.0, 80193.8                                                            # numbers of a much used steel bar
HARD = (450.0, 715.0, 16.93, 129.24)                                                  # σ0, σ∞, δ, H


def neck(end):
    """Quarter of a strip that is pulled in its plane, 1.8 % thinner in the middle; finer there."""
    m = rectangle(8, 3, 1.0, 1.0, "T6")
    x = m.points[:, 0] ** 1.4
    w = 6.413 * (1.0 - 0.009 * (1.0 + np.cos(np.pi * np.minimum(2.0 * x, 1.0))))
    m = replace(m, points=np.column_stack([26.667 * x, m.points[:, 1] * w]))
    a = ElasticModel(m, Elastic(9 * KN * GN / (3 * KN + GN), (3 * KN - 2 * GN) / (2 * (3 * KN + GN))), plane="strain")
    return a.roller("left").roller("bottom").fix("right", "x", end, case="pull").fix("right", "y")


def seen_of_neck(m, u, f):
    """Width of the neck over its first width, and the force."""
    X = m.mesh.points
    i = int(np.argmax(np.where(X[:, 0] < 1e-9, X[:, 1], -1.0)))
    return np.array([1.0 + u[i, 1] / X[i, 1], f[m.nodes("right"), 0].sum()])


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_lp1_a_neck_in_calculix(tmp_path):
    """The same cells and points; the steps of both are extrapolated, because CalculiX and the exponential map are of first
    order in them."""
    s0, s1, d, h = HARD
    p = np.concatenate([np.linspace(0.0, 0.4, 161), np.linspace(0.42, 3.0, 130)])
    curve = [(float(s0 + h * q + (s1 - s0) * (1.0 - math.exp(-d * q))), float(q)) for q in p]
    m, ours, there = neck(5.0), [], []
    for n in (40, 80):
        s = PartHistory(m, FiniteJ2Hencky(KN, GN, s0, h, s1, d), large=True, dilatation="full").run({"pull": RAMP}, 1.0 / n, {"end": 1.0})
        ours.append(seen_of_neck(m, s.displacement("end"), s.rest[:m.n, 0].reshape(-1, 2)))
    for n in (100, 200):
        folder = tmp_path / str(n)
        folder.mkdir()
        r = run_history(m, folder, "pull", [1.0], n, large=True, plastic=curve)[0]
        there.append(seen_of_neck(m, r["displacement"], r["force"]))
    a, b = 2 * ours[1] - ours[0], 2 * there[1] - there[0]
    print("ours", ours, "->", a, "ccx", there, "->", b, "plastic strain", s.log[-1]["plastic strain"])
    assert a[0] < 0.6 and s.log[-1]["plastic strain"] > 0.5                           # it is a neck
    assert np.abs(a / b - 1.0).max() < 0.02


# ------------------------------------------------------------------------------- LP2: a rotation on top changes nothing
def pulled_and_turned(turn, law, cells=(3, 2, 2), n=20):
    """A block that is stretched by a third, sheared by 0.2 and turned by ``turn`` at the same time: the motion of its two ends is
    x = R(θ(t)) (X + w(t) D X), as four load cases with their own courses, exact at the ends of the steps."""
    m = ElasticModel(perturb(box(*cells, 30.0, 10.0, 10.0, "H8"), 0.1, seed=2), STEEL)
    D = np.array([[0.33, 0.0, 0.0], [0.2, -0.15, 0.0], [0.0, 0.0, -0.15]])
    A = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])                                # about y
    P = np.diag([1.0, 0.0, 1.0])
    t = np.linspace(0.0, 1.0, n + 1)
    c, s = np.cos(turn * t), np.sin(turn * t)
    parts = {"c": (P, c - 1.0), "s": (A, s), "wc": (P @ D, t * c), "ws": (A @ D, t * s),
             "w": ((np.eye(3) - P) @ D, t)}
    for name, (M, _) in parts.items():
        for side in ("left", "right"):
            m.fix(side, "xyz", lambda X, M=M: X @ M.T, case=name)
    return PartHistory(m, law, large=True).run({k: Course(t, v) for k, (_, v) in parts.items()}, 1.0 / n, {"end": 1.0})


@pytest.mark.parametrize("turn", [math.pi / 2, 2.5])
def test_lp2_a_rotation_on_top(turn):
    a, b = (pulled_and_turned(x, j2(True)) for x in (0.0, turn))
    c, s = math.cos(turn), math.sin(turn)
    R = np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])
    X = a.model.mesh.points
    r = {"displacement": off(X + b.displacement("end"), (X + a.displacement("end")) @ R.T),
         "plastic strain": off(b.plastic_strain("end"), a.plastic_strain("end")),
         "stored": abs(b.energy("end") / a.energy("end") - 1.0)}
    va, vb = (q.full_stress("end") for q in (a, b))
    T = np.empty((*va.shape[:-1], 3, 3))
    for k, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))):
        T[..., i, j] = T[..., j, i] = va[..., k]
    T = R @ T @ R.T
    r["stress"] = off(vb, np.stack([T[..., i, j] for i, j in ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))], axis=-1))
    print(turn, {k: f"{v:.1e}" for k, v in r.items()}, "plastic strain", a.log[-1]["plastic strain"])
    assert a.log[-1]["plastic strain"] > 0.2 and max(r.values()) < 1e-7


# ------------------------------------------------------------------------------------------ LP3: the step size
def test_lp3_steps_and_dissipation():
    """A neck with 10, 20 and 40 steps against 320: order of the errors, and what every step dissipates."""
    m, out = neck(4.0), {}
    for n in (10, 20, 40, 320):
        s = PartHistory(m, FiniteJ2Hencky(KN, GN, *[HARD[i] for i in (0, 3, 1, 2)]), large=True).run({"pull": RAMP}, 1.0 / n, {"end": 1.0})
        gone = np.diff([0.0, *(q["dissipated"] for q in s.log)])
        assert len(s.log) == n and gone.min() >= 0.0
        out[n] = np.array([*seen_of_neck(m, s.displacement("end"), s.rest[:m.n, 0].reshape(-1, 2)), s.log[-1]["dissipated"], s.imbalance("end")])
    e = np.array([np.abs(out[n] / out[320] - 1.0)[:3] for n in (10, 20, 40)])
    order = np.log2(e[:-1] / e[1:])
    print("errors", e, "orders", order, "imbalance", {n: v[3] for n, v in out.items()})
    assert order[-1].min() > 0.8
    assert out[320][3] < 0.35 * out[40][3]


# ------------------------------------------------------------------------------------- LP4: softening on several meshes
def softening_bar(nx, band):
    """A bar of 100 × 10 that is torn; the cells in the middle are 5 % weaker. Returns the work of its supports."""
    m = ElasticModel(rectangle(nx, 2, 100.0, 10.0, "Q4"), Elastic(30000.0, 0.0), plane="strain").fix("left", "x").roller("bottom").fix("right", "x", 0.2, case="pull")
    x = m.mesh.cell_centroids()[:, 0]
    strength = np.repeat(np.where(np.abs(x - 50.0) < 50.0 / nx + 1e-9, 2.85, 3.0), 4)
    p = PartHistory(m, IsotropicDamage(1e4, 1.5e4, strength, 0.1, band or 100.0 / nx))
    assert p.hp.nq == 4
    return p.run({"pull": RAMP}, 1.0 / 200, {"end": 1.0}).log[-1]["supports"]


def test_lp4_a_crack_band_keeps_the_work():
    """The work of tearing is G_f times the area with the width of the cells as crack band; with one width for all meshes it
    falls with the cells: that law is not objective, and says so."""
    own, fixed = ([softening_bar(nx, band) for nx in (11, 21, 41)] for band in (None, 10.0))
    print("band of the cells", own, "one band", fixed)
    assert np.abs(np.array(own) - 1.0).max() < 0.005
    assert np.log2(fixed[0] / fixed[1]) > 0.8 and np.log2(fixed[1] / fixed[2]) > 0.8


# ----------------------------------------------------------------------------------- TS1: moving fields
def test_ts1_a_linear_field_and_no_overshoot():
    rng = np.random.default_rng(4)
    own = np.array([[a, b, c] for a in (0.2, 0.8) for b in (0.2, 0.8) for c in (0.2, 0.8)])
    A, b = rng.normal(size=(3, 5, 3)), rng.normal(size=(3, 5))
    v = np.einsum("cmd,qd->cqm", A, own) + b[:, None]
    xi, cell = rng.uniform(size=(50, 3)), rng.integers(0, 3, 50)
    assert off(move_field(v, own, xi, cell), np.einsum("pmd,pd->pm", A[cell], xi) + b[cell]) < 1e-13
    rough = rng.normal(size=(3, 8, 5))
    assert off(move_field(rough, own, own[[6]], np.array([1])), rough[1, 6]) < 1e-13                 # its own points
    step = np.zeros((1, 8))
    step[0, :4] = 1.0
    x = move_field(step, own, xi, np.zeros(50, int))
    fit = np.column_stack([np.ones(8), own])
    line = np.column_stack([np.ones(50), xi]) @ np.linalg.lstsq(fit, step[0], rcond=None)[0]
    left = step[0] - fit @ np.linalg.lstsq(fit, step[0], rcond=None)[0]
    assert (np.abs(x - line) <= np.abs(left).max() + 1e-12).all()


LAWS = {
    "J2": (PhysicalJ2(K, G, 250.0, 2000.0), False, 0.01, {}),
    "Chaboche": (Chaboche(K, G, 250.0, C=[50000.0, 5000.0], gamma=[300.0, 20.0]), False, 0.01, {}),
    "Drucker-Prager": (DruckerPrager(K, G, 0.3, 200.0, 1000.0, 0.2), False, 0.01, {}),
    "Perzyna": (Perzyna(K, G, 250.0, 2000.0, 5.0, 1.0, 100.0), False, 0.01, {}),
    "creep": (NortonCreep(K, G, 0.05, 200.0, 4.0), False, 0.002, {}),
    "J2, plane stress": (PlaneStress(PhysicalJ2(K, G, 250.0, 2000.0)), False, 0.01, {"plane": "stress"}),
    "J2, large": (FiniteJ2Hencky(K, G, 250.0, 2000.0), True, 0.2, {}),
    "J2, large, plane strain": (FiniteJ2Hencky(K, G, 250.0, 2000.0), True, 0.2, {"plane": "strain"}),
    "J2, large, plane stress": (PlaneStress(FiniteJ2Hencky(K, G, 250.0, 2000.0)), True, 0.2, {"plane": "stress"}),
    "Perzyna, large": (FinitePerzynaHencky(K, G, 250.0, 2000.0, 5.0, 1.0, 100.0), True, 0.2, {}),
    "pores, large": (FiniteGTNHencky(K, G, 250.0, 1.5, 1.0, 2.25, 0.02, 1000.0), True, 0.1, {}),
    "viscoelastic, large": (FiniteMaxwellHencky(MooneyRivlin(0.4, 0.1, 50.0), [0.5, 0.2], [0.3, 3.0]), True, 0.3, {}),
}


def evenly(mesh, law, large, size, plane):
    """A block whose whole surface moves with x = X + w S X."""
    dim = mesh.dim
    m = ElasticModel(mesh, STEEL, plane=plane or "strain")
    S = size * (np.array([[1.0, 0.3, 0.1], [0.2, -0.4, 0.2], [0.0, 0.1, -0.5]]) if dim == 3 else np.array([[1.0, 0.3], [0.2, -0.6]]))
    for side in ("left", "right", "bottom", "top", *(("back", "front") if dim == 3 else ())):
        m.fix(side, "xyz"[:dim], lambda X: X @ S.T, case="F")
    return PartHistory(m, law, large=large)


@pytest.mark.parametrize("name", LAWS)
def test_ts2_an_even_state_is_moved_exactly(name):
    """From crooked T10 (T6) to crooked H8 (Q9) cells; then both go on."""
    law, large, size, more = LAWS[name]
    plane = more.get("plane")
    old, new = ((perturb(rectangle(2, 2, 10.0, 10.0, "T6"), 0.1, seed=1), perturb(rectangle(3, 2, 10.0, 10.0, "Q9"), 0.1, seed=2)) if plane
                else (perturb(box(2, 1, 1, 10.0, 10.0, 10.0, "T10"), 0.1, seed=1), perturb(box(2, 2, 2, 10.0, 10.0, 10.0, "H8"), 0.1, seed=2)))
    a, b = (evenly(x, law, large, size, plane) for x in (old, new))
    a.run({"F": RAMP}, 0.1, {"half": 0.5})
    r = transfer_state(a, b)
    known = np.isfinite(r.stored[0])                                                      # the law with pores tells no energy
    e = [abs(r.stored[1] / r.stored[0] - 1.0) if known else 0.0, r.moved, r.residual]
    s, q = a.run({"F": RAMP}, 0.1, {"end": 1.0}), b.run({"F": RAMP}, 0.1, {"end": 1.0})
    x, y = (np.asarray(v.full_stress("end")).reshape(-1, np.shape(v.full_stress("end"))[-1]) for v in (s, q))
    e += [off(y, np.broadcast_to(x[:1], y.shape)), abs(q.energy("end") / s.energy("end") - 1.0) if known else 0.0]
    assert known or name == "pores, large"
    print(name, str(r), [f"{v:.1e}" for v in e])
    assert max(e) < 1e-7


# ----------------------------------------------------------------------------------- TS3: the same mesh
def bracket(n, element="T6", plane="stress"):
    """An L whose foot is held and whose arm is pressed down, with a sharp corner that is loaded far beyond yield."""
    a = rectangle(4 * n, 4 * n, 40.0, 40.0, element)
    c = a.cell_centroids()
    keep = a.cells[~((c[:, 0] > 20.0) & (c[:, 1] < 20.0))]
    used, cells = np.unique(keep, return_inverse=True)
    m = Mesh(a.points[used], cells.reshape(keep.shape), element)
    foot, tip = np.flatnonzero(m.points[:, 1] < 1e-9), np.flatnonzero(m.points[:, 0] > 40.0 - 1e-9)
    return ElasticModel(m, STEEL, plane=plane).fix(foot, "xy").fix(tip, "y", -1.0, case="F")


BENT = Course([0.0, 1.0, 2.0], [0.0, 1.0, 0.0])


@pytest.mark.parametrize("large", [False, True])
def test_ts3_the_same_mesh_changes_nothing(large):
    law = j2(large)
    a, b, c = (PartHistory(bracket(3, plane="strain"), law, large=large) for _ in range(3))
    a.run({"F": BENT}, 0.1, {"half": 0.6})
    r = transfer_state(a, b)
    s = b.run({"F": BENT}, 0.1, {"end": 1.0, "back": 2.0})
    t = c.run({"F": BENT}, 0.1, {"end": 1.0, "back": 2.0})
    e = {"moved": r.moved, "residual": r.residual, **{f"{what} {k}": off(getattr(s, what)(k), getattr(t, what)(k)) for k in ("end", "back")
                                                      for what in ("displacement", "full_stress", "plastic_strain")}}
    print(large, {k: f"{v:.1e}" for k, v in e.items()})
    assert max(e.values()) < 1e-7 and t.log[-1]["plastic strain"] > 0.02


# ----------------------------------------------------------------------------------- TS4: a finer mesh
def seen_of_bracket(p, s, case):
    m = p.model
    tip = np.flatnonzero(m.mesh.points[:, 0] > 40.0 - 1e-9)
    return np.array([s.rest[:m.n, s._c(case)].reshape(-1, 2)[tip, 1].sum(), p.hp.integrate(s.plastic_strain(case)), s.energy(case)])


@pytest.mark.parametrize("what", ["small", "large", "plane stress"])
def test_ts4_a_finer_mesh_goes_on(what):
    """Change of the mesh at 60 % of the way, for two pairs of meshes. Against the fine mesh from the start: right after the change,
    at the end of the way and after the way back."""
    large, plane = what == "large", "stress" if what == "plane stress" else "strain"
    law = PlaneStress(j2()) if plane == "stress" else j2(large)
    after, end, back = [], [], []
    for n in (2, 4):
        a, b, c = (PartHistory(bracket(k, plane=plane), law, large=large) for k in (n, 2 * n, 2 * n))
        a.run({"F": BENT}, 0.1, {"half": 0.6})
        t = c.run({"F": BENT}, 0.1, {"half": 0.6, "end": 1.0, "back": 2.0})
        r = transfer_state(a, b)
        now = np.array([b.hp.integrate(b._plastic()), r.stored[1]])
        s = b.run({"F": BENT}, 0.1, {"end": 1.0, "back": 2.0})
        half = seen_of_bracket(c, t, "half")
        after.append(np.abs(now / half[1:] - 1.0))
        end.append(np.abs(seen_of_bracket(b, s, "end") / seen_of_bracket(c, t, "end") - 1.0))
        back.append(np.abs(seen_of_bracket(b, s, "back") - seen_of_bracket(c, t, "back")) / np.abs([half[0], *seen_of_bracket(c, t, "back")[1:]]))
        coarse = abs(seen_of_bracket(a, a.run({"F": BENT}, 0.1, {"end": 1.0}), "end")[0] / seen_of_bracket(c, t, "end")[0] - 1.0)
        print(what, n, str(r), "after", after[-1], "end", end[-1], "back", back[-1], "coarse mesh to the end", coarse,
              "imbalance", s.imbalance("end"), t.imbalance("end"), "dissipated", r.dissipated)
        assert r.dissipated[0] >= -1e-12 * r.dissipated[1]
    assert after[1].max() < 0.03 and after[1].max() < after[0].max()
    assert end[1].max() < 0.005
    assert back[1].max() < 0.02


# ----------------------------------------------------------------------------------- TS5: everything at once
def flange(n, element, large):
    """Two materials, a temperature, springs and a load through a reference point (large displacements, for which there is neither
    a reference point nor a temperature: a load on the face), in space."""
    m = box(3 * n, n, n, 30.0, 10.0, 10.0, element)
    x = m.cell_centroids()[:, 0]
    m = replace(m, cell_tags=np.where(x < 15.0, 1, 2), regions={"soft": 1, "hard": 2})
    a = ElasticModel(m, {"soft": STEEL, "hard": Elastic(E, NU, alpha=1.2e-5)})
    a.fix("left", "x").springs("left", normal=0.0, tangential=5e3)
    if large:
        a.traction("right", [220.0, 15.0, 0.0], case="F")
    else:
        a.remote("load", "right", at=[30.0, 5.0, 5.0])
        a.load_remote("load", [22000.0, 1500.0, 0.0], [2.0e4, 0.0, 0.0], case="F")
        a.temperature(lambda X: 60.0 * (1.0 - X[:, 0] / 30.0), case="F")
    return a


def settled(n, large):
    """The flange with n and n + 1 cells across: laws, the history that changed the mesh at 80 %, how, and one from the start."""
    laws = {"soft": j2(large), "hard": FiniteJ2Hencky(K, G, 400.0, 1000.0) if large else PhysicalJ2(K, G, 400.0, 1000.0)}
    a, b, c = (PartHistory(flange(k, "T10", large), laws, large=large) for k in (n, n + 1, n + 1))
    a.run({"F": RAMP}, 0.1, {"half": 0.8})
    return transfer_state(a, b), b, c


@pytest.mark.parametrize("large", [False, True])
def test_ts5_materials_heat_springs_and_a_reference_point(large):
    r, b, c = settled(2, large)
    s, t = b.run({"F": RAMP}, 0.1, {"end": 1.0}), c.run({"F": RAMP}, 0.1, {"end": 1.0})
    corner = int(np.argmax(b.model.mesh.points.sum(axis=1)))
    u, v = (q.displacement("end")[corner] if large else q.remote("load", "end") for q in (s, t))
    print(large, str(r), "motion", u, v, "plastic", s.log[-1]["plastic strain"], t.log[-1]["plastic strain"])
    assert t.log[-1]["plastic strain"] > 0.01
    assert np.abs(u - v).max() < 0.01 * np.abs(v).max()


def test_ts5_settling_falls_with_the_cells():
    """A state that comes from another mesh is not in balance on the new one and settles: by 10, 4.9 and 2.0 % of the displacements with 2, 3 and
    4 cells across. The registered 5 % were asked with two cells and hold from three on. ``Transferred.moved`` says it every time."""
    r = [settled(n, False)[0].moved for n in (2, 3, 4)]
    print("settled by", r)
    assert 0.05 <= r[0] <= 0.15 and r[1] < 0.05 and r[0] > 1.5 * r[1] > 1.5 ** 2 * r[2] / 1.2


# ----------------------------------------------------------------------------------- TS6: a curved edge
def test_ts6_points_beside_the_old_cells():
    """A ring drawn with straight sides (T3) and with curved ones (T6): points of the second lie outside of the first."""
    ring = dr.Outline(dr.circle((0.0, 0.0), 20.0)).hole(dr.circle((0.0, 0.0), 10.0))
    parts = []
    for size, element in ((3.0, "T3"), (2.0, "T6")):
        m = mesh_outline(ring, size, element)
        inner = np.flatnonzero(np.linalg.norm(m.points, axis=1) < 10.0 + 1e-6)
        outer = np.flatnonzero(np.linalg.norm(m.points, axis=1) > 20.0 - 1e-6)
        q = ElasticModel(m, STEEL, plane="strain").fix(outer, "xy")
        parts.append(PartHistory(q.fix(inner, "xy", lambda X: 0.05 * X, case="F"), j2()))
    a, b = parts
    a.run({"F": RAMP}, 0.25, {"half": 0.75})
    r = transfer_state(a, b)
    s = b.run({"F": RAMP}, 0.25, {"end": 1.0})
    print(str(r), "beside", r.beside, "plastic strain", s.log[-1]["plastic strain"])
    assert r.beside > 0 and not s.stopped and s.log[-1]["plastic strain"] > 0.02


# ----------------------------------------------------------------------------------- TS7: what is refused, and going on elsewhere
def test_ts7_refusals_and_checkpoints():
    law = j2()
    a, b = (PartHistory(bracket(n, plane="strain"), law) for n in (1, 2))
    with pytest.raises(ModelError, match="has not begun"):
        transfer_state(a, b)
    a.run({"F": RAMP}, 0.5, {"half": 0.5})
    with pytest.raises(ModelError, match="no law like"):
        transfer_state(a, PartHistory(bracket(2, plane="strain"), PhysicalJ2(K, G, 260.0, 2000.0)))
    with pytest.raises(ModelError, match="not of the same part"):
        transfer_state(a, PartHistory(bracket(2, plane="strain"), j2(True), large=True))
    more = bracket(2, plane="strain").temperature(1.0, case="G")
    with pytest.raises(ModelError, match="not of the same part"):
        transfer_state(a, PartHistory(more, law))
    far = bracket(2, plane="strain")
    far = ElasticModel(replace(far.mesh, points=far.mesh.points + [100.0, 0.0]), STEEL, plane="strain")
    far.fix(np.flatnonzero(far.mesh.points[:, 1] < 1e-9), "xy").fix(np.flatnonzero(far.mesh.points[:, 0] > 140.0 - 1e-9), "y", -1.0, case="F")
    with pytest.raises(ModelError, match="not of the same part"):
        transfer_state(a, PartHistory(far, law))
    transfer_state(a, b)
    c = PartHistory(bracket(2, plane="strain"), law).restore(b.checkpoint())
    x, y = (p.run({"F": RAMP}, 0.25, {"end": 1.0}) for p in (b, c))
    assert off(y.displacement("end"), x.displacement("end")) < 1e-12
    assert y.log[-1]["dissipated"] == pytest.approx(x.log[-1]["dissipated"], rel=1e-12)
