"""MO — parts in motion that hit something (preregistration: docs/foundations/prereg/FD_D04_motion.md)."""
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg as sla
import yaml
from scipy.optimize import brentq

from _calculix import CCX, run, states
from test_touching import between, glued, grade
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import analyse, describe, run_analysis
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.motion import Motion, impulses

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "analysis"


def low(x):
    return np.abs(x[:, 1]) < 1e-9


def high(x):
    return np.abs(x[:, 1] - x[:, 1].max()) < 1e-9


def bar(cells, length=1.0, width=0.05, E=1.0, rho=1.0, element="Q9"):
    """A bar along y without lateral contraction: waves as in one dimension, with the speed √(E/ρ)."""
    return ElasticModel(rectangle(1, cells, width, length, element), Elastic(E, 0.0, rho), plane="stress")


def watch(m, *places):
    """Weights (n_total, places) for the displacement of nodes: (x, y, component)."""
    C = np.zeros((m.n_total, len(places)))
    for j, (x, y, k) in enumerate(places):
        C[2 * int(np.argmin(np.hypot(m.mesh.points[:, 0] - x, m.mesh.points[:, 1] - y))) + k, j] = 1.0
    return C


def field(m, f):
    """(n_total,) with the displacement f(x, y) → (u, v) at the nodes."""
    u, (x, y) = np.zeros(m.n_total), m.mesh.points.T
    u[:m.n] = np.stack([np.broadcast_to(v, len(x)) for v in f(x, y)], axis=1).ravel()
    return u


# ------------------------------------------------------------------------------------------------- without contact
def test_mo1_the_steps_are_those_of_the_mean_acceleration():
    m = bar(20).fix(low)
    f, shapes = m.modes(3)
    start = np.zeros(m.n_total)
    start[:m.n] = shapes[:, :, 0].ravel() + 0.5 * shapes[:, :, 2].ravel()
    h, n = 1.0 / f[0] / 60, 180
    r = Motion(m).run(n * h, h, start=start, keep=2 * n)
    k = np.array(r.at)
    turn = [2.0 * np.arctan(math.pi * v * h) for v in f]
    want = np.outer(shapes[:, :, 0].ravel(), np.cos(turn[0] * k)) + 0.5 * np.outer(shapes[:, :, 2].ravel(), np.cos(turn[2] * k))
    assert np.abs(r.U[:m.n] - want).max() < 1e-8 * np.abs(want).max()


def test_mo2_second_order_without_impacts():
    m = bar(20).fix(low)
    start, off = field(m, lambda x, y: (0.0, np.sin(math.pi * y / 2))), []
    for n in (80, 160, 320):
        r = Motion(m).run(8.0, 8.0 / n, start=start, watch=watch(m, (0.0, 1.0, 1)))
        off.append(np.abs(r.watched[0] - np.cos(math.pi * r.t / 2)).max())
    rates = np.log2(np.array(off[:-1]) / off[1:])
    assert np.abs(rates - 2.0).max() < 0.05
    # the known slowness of the scheme: the phase that is lost after the time t is ωt (ωh)²/12
    w, h = math.pi / 2, 8.0 / 320
    late = w * r.t * (w * h) ** 2 / 12 * np.sin(w * r.t)
    assert np.abs(r.watched[0] - np.cos(w * r.t) - late).max() < 0.1 * np.abs(late).max()


def test_mo3_damping_has_the_ratio_of_the_file():
    m, ratio = bar(20).fix(low), 0.05
    w = math.pi / 2
    r = Motion(m, damping=(2 * ratio, 2 * w / (2 * math.pi))).run(             # given at twice the frequency: half of it
        8.0, 0.01, start=field(m, lambda x, y: (0.0, np.sin(math.pi * y / 2))), watch=watch(m, (0.0, 1.0, 1)))
    d = w * math.sqrt(1 - ratio ** 2)
    want = np.exp(-ratio * w * r.t) * (np.cos(d * r.t) + ratio * w / d * np.sin(d * r.t))
    assert np.abs(r.watched[0] - want).max() < 1e-3
    assert np.exp(-ratio * w * 8.0) < 0.54                                                       # it was no small effect
    free = bar(4, element="Q4")
    r = Motion(free, damping=(0.9, 1.0)).run(1.0, 0.01, velocity=[1.0, 2.0])
    assert abs(r.kinetic / r.kinetic[0] - 1.0).max() < 1e-12


# --------------------------------------------------------------------------------------------------------- impacts
def between_two_planes(gap=0.02):
    m = ElasticModel(rectangle(4, 4, 1.0, 1.0, "Q4"), Elastic(1000.0, 0.3, 1.0), plane="stress")
    return m.floor(low, gap=gap, name="ground").floor(high, gap=gap, name="ceiling")


def test_mo4_impacts_that_take_nothing_take_nothing():
    m = between_two_planes()
    M, rng = Motion(m, restitution=1.0), np.random.default_rng(0)
    v = M.velocity_of([0.0, 1.0]) + 0.5 * rng.standard_normal(M.T.shape[1])
    r = M.run(6.0, 0.002, velocity=v)
    total = r.kinetic + r.strain
    assert np.abs(total / total[0] - 1.0).max() < 1e-9 and np.abs(r.lost).max() < 1e-9 * total[0]
    for f in r.press.values():
        assert (np.diff((f > 0.0).astype(int)) == 1).sum() >= 20


@pytest.mark.parametrize("seed", range(12))
def test_mo5_no_impact_adds_energy(seed):
    rng = np.random.default_rng(seed)
    m = between_two_planes(gap=float(rng.uniform(0.0, 0.03)))
    m.gravity([0.0, -10.0], case="weight").force("right", [float(rng.normal()), float(rng.normal())], case="push")
    table, h = rng.normal(size=20), 10.0 ** rng.uniform(-3.5, -2.0)
    e = [0.0, 1.0, float(rng.uniform())][seed % 3]
    M = Motion(m, e, (float(rng.uniform(0, 0.1)), 5.0) if seed % 2 else None)
    v = M.velocity_of(rng.normal(size=2)) + 0.3 * rng.standard_normal(M.T.shape[1])
    loads = {"weight": lambda t: 1.0, "push": lambda t: float(np.interp(t, np.linspace(0, 800 * h, 20), 20 * table))}
    nodes = np.concatenate([m.nodes(low), m.nodes(high)])
    C = np.zeros((m.n_total, len(nodes)))
    C[2 * nodes + 1, np.arange(len(nodes))] = 1.0
    r = M.run(800 * h, h, loads, v, watch=C)
    size = float((r.kinetic + r.strain).max())
    assert any(f.any() for f in r.press.values()) and r.open < 1e-9
    assert np.diff(r.lost).min() > -1e-11 * size and np.diff(r.damped).min() >= 0.0
    assert r.deepest <= h * np.abs(r.speed).max() * (1 + 1e-9) + 1e-12
    # the force of a contact is what changes the momentum
    M_ = m.mass()
    up = field(m, lambda x, y: (0.0, 1.0))
    start = np.asarray(M.T @ v)
    push = (r.press["ground"].sum() - r.press["ceiling"].sum()) * h
    names, F = m.loads()
    mid = (np.arange(800) + 0.5) * h
    given = sum(float(up @ F[:, names.index(k)]) * h * sum(f(t) for t in mid) for k, f in loads.items())
    scale = float(sum(f.sum() for f in r.press.values())) * h + abs(given)
    assert float(up @ (M_ @ (r.v - start))) == pytest.approx(push + given, abs=1e-10 * scale)


@pytest.mark.parametrize("steps", [500, 2000])
def test_mo6_a_body_that_bounces(steps):
    """A cell that moves as something rigid falls from the height H and keeps 0.8 of its speed at every impact."""
    m, e, g, H = ElasticModel(rectangle(1, 1, 1.0, 1.0, "Q4"), Elastic(1.0, 0.3, 1.0), plane="stress"), 0.8, 10.0, 1.0
    m.remote("body", lambda x: np.ones(len(x), bool)).floor(low, gap=H).gravity([0.0, -g], case="weight")
    t0 = math.sqrt(2 * H / g)
    until, h = t0 * (1 + 2 * e + 2 * e ** 2 + 2 * e ** 3 * 0.99), t0 / steps
    r = Motion(m, e).run(until, h, {"weight": lambda t: 1.0}, watch=watch(m, (0.0, 0.0, 1)))
    height = H + r.watched[0]
    top = [height[(r.t > t0 * (1 + 2 * sum(e ** i for i in range(1, k)))) & (r.t < t0 * (1 + 2 * sum(e ** i for i in range(1, k + 1))))].max()
           for k in (1, 2, 3)]
    # an impact is seen up to a step too early or too late: 4 h/tₖ of the height at each
    bound = np.cumsum([4 * h / (t0 * e ** k) for k in range(3)])
    assert (np.abs(np.array(top) / [H * e ** (2 * k) for k in (1, 2, 3)] - 1.0) <= bound).all()


def test_mo7_a_bar_that_hits_a_wall():
    """St Venant: the force is ρcAv for the time 2L/c, then the bar flies back with its speed."""
    m = bar(100, element="Q4").floor(low)
    r = Motion(m).run(2.5, 0.0025, velocity=[0.0, -1.0], watch=watch(m, (0.0, 1.0, 1)))
    f, A = r.press["floor 1"], 0.05
    h = r.t[1]
    middle = (r.t[1:] > 0.2) & (r.t[1:] < 1.8)
    assert f[middle].mean() == pytest.approx(A, rel=0.01)
    assert 0.98 * 2 * A <= f.sum() * h <= 1.005 * 2 * A
    assert 1.98 <= r.t[np.flatnonzero(f)[-1] + 1] <= 2.04
    assert r.lost[-1] < 0.01 * r.kinetic[0]


def test_mo8_a_short_bar_hits_a_long_one():
    """St Venant: the short one comes to rest after 2L/c, the long one has its momentum; force ρcAv/2 in between."""
    a, b = rectangle(1, 200, 0.05, 2.0, "Q4"), rectangle(1, 100, 0.05, 1.0, "Q4")
    mesh, first = glued(a, replace(b, points=b.points + [0.0, 2.0]))
    mesh = replace(mesh, cell_tags=np.repeat([0, 1], np.diff(first)), regions={"long": 0, "short": 1})
    m = ElasticModel(mesh, Elastic(1.0, 0.0, 1.0), plane="stress")
    upper, lower = between(mesh, first[1], None, 2.0)
    m.contact(upper, lower, name="c")
    r = Motion(m).run(3.8, 0.0025, velocity={"short": [0.0, -1.0]})
    f, h, A = r.press["c"], r.t[1], 0.05
    middle = (r.t[1:] > 0.2) & (r.t[1:] < 1.8)
    assert f[middle].mean() == pytest.approx(A / 2, rel=0.01)
    assert f.sum() * h == pytest.approx(A, rel=0.02)                                  # the momentum of the short one: all
    up = field(m, lambda x, y: (0.0, 1.0))
    short = np.zeros(m.n_total)
    short[:m.n].reshape(-1, 2)[np.unique(mesh.cells[first[1]:]), 1] = 1.0
    M_ = m.mass()
    assert abs(float(short @ (M_ @ r.v))) < 0.02 * A
    assert float((up - short) @ (M_ @ r.v)) == pytest.approx(-A, rel=0.02)


def by_events(K, M, N, gap, f, z, v, until):
    """The same matrices followed from event to event with their modes: exact but for the search for the events. What
    meets the wall stays with it as long as it presses (restitution 0). All rows of N move together."""
    t, size, held = 0.0, len(z), False
    A = N @ np.linalg.solve(M, N.T)
    while True:
        P = np.eye(size) if not held else sla.null_space(N)
        lam, Q = sla.eigh(P.T @ K @ P, P.T @ M @ P)
        w, Q = np.sqrt(np.maximum(lam, 0.0)), P @ Q
        base = z.copy()
        a = Q.T @ (f - K @ base)
        b = Q.T @ (M @ v)
        slow = w < 1e-6 * w.max()
        div = np.where(slow, 1.0, w)

        def state(s, a=a, b=b, w=w, Q=Q, base=base, slow=slow, div=div):
            c, d = np.cos(w * s), np.sin(w * s)
            q = np.where(slow, 0.5 * a * s * s + b * s, a * (1 - c) / div ** 2 + b * d / div)
            p = np.where(slow, a * s + b, a * d / div + b * c)
            return base + Q @ q, Q @ p

        def event(s, held=held, state=state):
            x, _ = state(s)
            if held:                                                                            # what the wall gives
                return float((np.linalg.solve(A, N @ np.linalg.solve(M, K @ x - f)))[0])
            return float(gap + (N @ x)[0])
        ds, s = 2 * math.pi / w.max() / 40, 0.0
        s = ds * 1e-6
        while s < until - t and not (event(s) > 0.0 and event(s + ds) <= 0.0):
            s += ds
        if s >= until - t or t + s >= until:
            return state(until - t)[0]
        s = brentq(event, s, s + ds, xtol=1e-15)
        if t + s >= until:
            return state(until - t)[0]
        z, v = state(s)
        t += s
        if not held:
            v = v - np.linalg.solve(M, N.T @ np.linalg.solve(A, N @ v))
        held = not held


def test_mo9_against_the_same_matrices_from_event_to_event():
    m = bar(4, width=0.25, element="Q4").floor(low, gap=0.02).gravity([0.0, -0.05], case="weight")
    M = Motion(m)
    v = M.velocity_of([0.0, -0.2])
    K, Ms, N = M.K.toarray(), M.M.toarray(), M.N.toarray()
    until = 6.0
    want = by_events(K, Ms, N, 0.02, M.F[:, 0], np.zeros(len(v)), v.copy(), until)
    off = []
    for h in (0.02, 0.005, 0.00125):
        r = M.run(until, h, {"weight": lambda t: 1.0}, v)
        got = r.U[:, -1][M.red.masters]
        off.append(np.abs(got - want).max() / np.abs(want).max())
        assert r.press["floor 1"].any()
    assert off[-1] < 0.01 and off[-1] < 0.5 * off[0]


def test_mo10_a_rigid_body_lands_and_stays():
    """Nine places of contact that move as one: the impulses are not unique, what they do is."""
    m = ElasticModel(rectangle(8, 1, 4.0, 1.0, "Q4"), Elastic(1.0, 0.3, 1.0), plane="stress")
    m.remote("body", lambda x: np.ones(len(x), bool)).mass_remote("body", 2.0)
    m.floor(low, gap=0.1, name="ground").gravity([0.0, -10.0], case="weight")
    r = Motion(m).run(1.0, 0.001, {"weight": lambda t: 1.0}, [0.0, -1.0], watch=watch(m, (0.0, 0.0, 1), (4.0, 0.0, 1)))
    f = r.press["ground"]
    assert np.abs(r.speed[:, -1]).max() < 1e-12 and np.abs(r.watched[:, -1] + 0.1).max() <= 0.001 * 2.0
    assert f[-1] == pytest.approx(6.0 * 10.0, rel=1e-9)
    assert f.sum() * r.t[1] == pytest.approx(6.0 * 1.0 + 6.0 * 10.0 * 1.0, rel=1e-9)
    rng = np.random.default_rng(1)
    for _ in range(50):                                                          # singular matrices of any kind
        B = rng.normal(size=(9, 3))
        W, b = B @ B.T, B @ rng.normal(size=3)
        P = impulses(W, b)
        w = W @ P + b
        assert P.min() >= 0.0 and w.min() > -1e-9 * np.abs(b).max() and abs(P @ w) < 1e-9 * np.abs(b).max() * (P.sum() + 1.0)


@pytest.mark.parametrize("rigid", [True, False])
def test_mo11_a_heavy_point_moves_with_its_face(rigid):
    m = ElasticModel(rectangle(6, 4, 3.0, 2.0, "Q9"), Elastic(1000.0, 0.3, 0.5), plane="stress", thickness=2.0)
    m.remote("box", "top", at=[1.0, 2.5], rigid=rigid).mass_remote("box", 3.0)
    M = Motion(m)
    v = M.velocity_of([1.0, -2.0])
    assert 0.5 * float(v @ (M.M @ v)) == pytest.approx(0.5 * 5.0 * (3.0 * 2.0 * 2.0 * 0.5 + 3.0), rel=1e-12)


# --------------------------------------------------------------------------------------------------- the floor at rest
def test_mo12_a_strip_that_is_lifted_from_the_floor():
    """Beam: the end of a strip with the weight q per length comes up over the length s = 2P/q, by q s⁴/(24 E I)."""
    E, q, s = 1000.0, 1e-3, 40.0
    m = ElasticModel(rectangle(100, 2, 100.0, 1.0, "Q9"), Elastic(E, 0.0), plane="stress")
    m.fix(lambda x: np.abs(x[:, 0]) < 1e-9, "x").floor(low, name="ground")
    m.traction(high, [0.0, -q], case="p").force("right", [0.0, q * s / 2], case="p")
    r = m.solve()
    c = r.touch["p"]["ground"]
    end = r.displacement("p")[int(np.argmin(np.hypot(m.mesh.points[:, 0] - 100.0, m.mesh.points[:, 1]))), 1]
    assert end == pytest.approx(q * s ** 4 / (24 * E / 12), rel=0.03)
    pressed = c.places[c.press > 0.0, 0].max()
    assert 60.0 - 1.5 <= pressed <= 60.0 + 1.5
    assert c.press.sum() == pytest.approx(q * 100.0 - q * s / 2, rel=1e-9)


@pytest.mark.parametrize("element", ["Q4", "Q9"])
def test_mo13_a_cylinder_on_the_floor(element):
    """Hertz: a cylinder of radius 50 on a rigid plane, half of it, contact radius 1 by the closed form."""
    E, nu, L, R = 200000.0, 0.3, 25.0, 50.0
    star = E / (1.0 - nu ** 2)
    P, p0 = math.pi * star / (4.0 * R), star / (2.0 * R)
    mesh = rectangle(40, 40, 1.0, 1.0, element)
    x, y = L * grade(mesh.points[:, 0], 6.0), L * grade(mesh.points[:, 1], 6.0)
    mesh = replace(mesh, points=np.column_stack([x, y + x ** 2 / (2.0 * R) * (1.0 - y / L)]))
    m = ElasticModel(mesh, Elastic(E, nu), plane="strain").fix(lambda x: np.abs(x[:, 0]) < 1e-9, "x")
    m.floor(lambda x: (np.abs(x[:, 1] - x[:, 0] ** 2 / (2 * R)) < 1e-9) & (x[:, 0] < 3.5), normal="y", name="ground")
    m.pressure(lambda x: np.abs(x[:, 1] - L) < 1e-5, 0.5 * P / L, case="P")
    c = m.solve().touch["P"]["ground"]
    X = np.sort(c.places[:, 0])
    cell = float(np.diff(X[(X > 0.6) & (X < 1.6)]).max()) * (1 if element == "Q4" else 2)
    assert c.press.sum() == pytest.approx(P / 2.0, rel=1e-3)
    assert c.pressure.max() == pytest.approx(p0, rel=0.02)
    assert abs(c.area[c.status != 0].sum() - 1.0) < cell


def test_mo14_a_block_that_is_pushed_along_the_floor():
    """With friction the floor holds 0.9 μW and the shear forces are the push; a push of 1.1 μW it does not hold."""
    def block(push):
        m = ElasticModel(rectangle(8, 4, 2.0, 1.0, "Q4"), Elastic(1000.0, 0.3), plane="stress")
        m.floor(low, friction=0.4, name="ground")
        m.traction(high, [0.0, -0.5], case="p").force("right", [push * 0.4 * 1.0, 0.0], case="p")
        return m.solve().touch["p"]["ground"]
    c = block(0.9)
    assert c.press.sum() == pytest.approx(1.0, rel=1e-9)
    assert c.friction.sum(axis=0) == pytest.approx([-0.36, 0.0], abs=1e-9)
    with pytest.raises(ModelError):
        block(1.1)


# --------------------------------------------------------------------------------------------------------- CalculiX
@pytest.mark.skipif(CCX is None, reason="needs CalculiX (ccx)")
def test_mo15_a_shaken_cantilever_as_in_calculix(tmp_path):
    """The mean acceleration in another team's code (HHT with α = 0): linear tetrahedra, a load that goes up and down."""
    from toporlogy.execution.calculix import hand_over
    m = ElasticModel(box(10, 2, 2, 10.0, 1.0, 1.0, "T4"), Elastic(1000.0, 0.3, 1e-3))
    m.fix("left").force("right", [0.0, 0.1, 1.0], case="tip")
    f = m.modes(1)[0][0]
    h = 1.0 / f / 40
    table = np.array([[0.0, 0.0], [10 * h, 1.0], [30 * h, -0.5], [60 * h, 0.8], [100 * h, 0.0]])
    p, _ = hand_over(m, tmp_path, "tip")
    text = p.read_text()
    head, step = text.split("*STEP\n", 1)
    body = step.split("*END STEP")[0].splitlines()
    first = next(i for i, line in enumerate(body) if line.startswith("*NODE PRINT"))
    loads = [line.replace("*CLOAD", "*CLOAD, AMPLITUDE=UPDOWN") for line in body[:first] if not line.startswith("*STATIC")]
    curve = "*AMPLITUDE, NAME=UPDOWN\n" + "".join(f"{t:.12e}, {v:.6e}\n" for t, v in table)
    p.write_text("\n".join([head.rstrip("\n"), curve.rstrip("\n"), "*STEP, INC=1000", "*DYNAMIC, DIRECT, ALPHA=0.",
                            f"{h:.12e}, {100 * h:.12e}", *loads, "*NODE PRINT, NSET=NALL", "U", "*END STEP"]) + "\n")
    run(p)
    got = states(p.with_suffix(".dat").read_text())
    r = Motion(m).run(100 * h, h, {"tip": lambda t: float(np.interp(t, *table.T))}, keep=200)
    assert r.at == list(range(101)) and len(got) == 100
    size = np.abs(r.U).max()
    for k, t in enumerate(sorted(got), 1):
        u = next(v for name, v in got[t].items() if name.startswith("displacements"))
        assert np.abs(u[np.argsort(u[:, 0]), 1:4].ravel() - r.U[:m.n, k]).max() < 1e-3 * size


# ------------------------------------------------------------------------------------------------------- from a file
def read(name):
    return yaml.safe_load((EXAMPLES / name).read_text(encoding="utf-8"))


def test_mo16_a_frame_that_falls_from_a_file(tmp_path):
    o, folder, code = analyse(EXAMPLES / "dropped_frame.yaml", tmp_path / "out", lambda s: None)
    q, limits = o.summary["motion"][0], o.summary["limits"]
    mass = 2700e-12 * 20 * (120 * 60 - 104 * 44 - (4 - math.pi) * (16 - 9)) + 0.2e-3
    assert q["energy"]["kinetic at the start"] == pytest.approx(0.5 * mass * 1000.0 ** 2, rel=2e-3)
    assert [v["verdict"] for v in limits] == ["PASS", "PASS"] and code == 0
    assert q["contacts"]["ground"]["impulse"] > mass * 1000.0                                   # it leaves the floor again
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "Motion drop" in page and "Force of ground" in page and "the instant of its largest stress" in page
    assert any("impulse" in line for line in describe(o.summary)) and (folder / "fields.vtu").stat().st_size > 10_000
    raw = read("dropped_frame.yaml")
    raw["limits"] = [{"motion": "drop", "stress": "von_mises", "upper": "50 MPa"}]
    assert run_analysis(read_analysis(raw, ".")).summary["limits"][0]["verdict"] == "FAIL"
    raw["loads"] = {"weight": [{"type": "gravity", "acceleration": [0, "-9.81 m/s^2"]}]}       # nothing holds it sideways
    raw["motion"]["drop"]["loads"] = {"weight": {"hold": True}}
    s = run_analysis(read_analysis(raw, ".")).summary
    assert not s["cases"] and "no_state_at_rest" in [f["code"] for f in s["findings"]]
    assert s["motion"][0]["energy"]["work of the loads"] != 0.0


def test_mo17_a_beam_that_is_let_go():
    """From the state at rest under a load: its strain energy at the start, no more of it later, the first period."""
    raw = {"name": "let_go", "plane": "stress", "part": {"type": "rectangle", "size": [50, 2], "cells": [25, 1]},
           "mesh": {"element": "Q9"}, "material": {"E": 70000, "nu": 0.3, "rho": 2.7e-9},
           "supports": [{"type": "fixed", "where": "left"}],
           "loads": {"pull": [{"type": "force", "where": "right", "force": [0, 1]}]}, "modes": 1,
           "motion": {"go": {"start": "pull", "until": 2e-3, "step": 2e-6,
                             "watch": [{"name": "tip", "at": [50, 0], "along": "y"}]}}}
    s = run_analysis(read_analysis(raw, ".")).summary
    q, f = s["motion"][0], s["frequencies"][0]["frequency"]
    tip = np.array(q["watch"][0]["curve"])
    assert q["energy"]["strain at the start"] == pytest.approx(0.5 * tip[0], rel=1e-3)                 # ½ F u, F = 1
    assert q["energy"]["damped"] == q["energy"]["lost in impacts"] == 0.0
    t = np.array(q["curves"]["time"])
    falls = t[1:][(tip[:-1] > 0.0) & (tip[1:] <= 0.0)]
    assert np.diff(falls).mean() == pytest.approx(1.0 / f, rel=0.02)
    assert q["watch"][0]["value"] < 1.02 * tip[0]


def test_mo18_what_twice_the_step_tells():
    """The change with twice the step is at least half the error that is left, against a run with an eighth of it."""
    raw = read("dropped_frame.yaml")
    told = run_analysis(read_analysis(raw, ".")).summary["motion"][0]
    raw["motion"]["drop"]["step"] = "0.5 us"
    best = run_analysis(read_analysis(raw, ".")).summary["motion"][0]
    a, b = told["watch"][0], best["watch"][0]
    assert abs(a["value"] / b["value"] - 1.0) <= 2.0 * a["step"] + 2e-3
    assert abs(told["stress"]["value"] / best["stress"]["value"] - 1.0) <= 2.0 * told["stress"]["step"] + 5e-3
    a, b = told["contacts"]["ground"], best["contacts"]["ground"]
    assert abs(a["impulse"] / b["impulse"] - 1.0) <= 2.0 * a["step"] + 2e-3


def test_mo19_what_is_refused():
    def m():
        return ElasticModel(rectangle(2, 2, 1.0, 1.0, "Q4"), Elastic(1000.0, 0.3, 1.0), plane="stress")
    with pytest.raises(ModelError, match="friction"):
        Motion(m().floor(low, friction=0.2))
    with pytest.raises(ModelError, match="given way"):
        Motion(m().fix(low, "all", 0.1))
    with pytest.raises(ModelError, match="density"):
        Motion(ElasticModel(rectangle(2, 2, 1.0, 1.0, "Q4"), Elastic(1000.0, 0.3), plane="stress"))
    with pytest.raises(ModelError, match="between 0 and 1"):
        Motion(m(), 1.5)
    with pytest.raises(ModelError, match="in each other"):
        Motion(m().floor(low, gap=-0.1)).run(1.0, 0.1)
    with pytest.raises(ModelError, match="no load case"):
        Motion(m()).run(1.0, 0.1, {"wind": lambda t: 1.0})
    with pytest.raises(ModelError, match="not longer than the motion"):
        Motion(m()).run(1.0, 2.0)
    with pytest.raises(ModelError, match="steeper|looks at the plane"):
        m().floor("left", normal="y")
    raw = read("dropped_frame.yaml")
    raw["motion"]["drop"]["steps"] = 10
    with pytest.raises(ConfigError, match="more than 10"):
        run_analysis(read_analysis(raw, "."))
    raw = read("dropped_frame.yaml")
    raw["motion"]["drop"].pop("velocity")
    with pytest.raises(ConfigError, match="nothing moves"):
        read_analysis(raw, ".")
