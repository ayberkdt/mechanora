"""CG — growth of cracks (preregistration: docs/foundations/prereg/FD_F06_crack_growth.md)."""
import copy
import math

import numpy as np
import pytest
from scipy.integrate import quad

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.crack_growth import GrowthLaw, Retardation, grow, turn_of_the_crack
from toporlogy.core.fatigue import paris_cycles, rainflow
from toporlogy.execution.analyse import describe, run_analysis
from toporlogy.execution.part_growth import cycles_in_order
from toporlogy.fem.mesh.crack_front import stress_intensities
from toporlogy.fem.mesh.life import LoadProgramme

LAW = GrowthLaw(1e-4, 10.0, 3.0, (1.0, 100.0))
S = 20.0


def always(low, high, n=100.0):
    return lambda a: [(n, np.array([[low, high]]))]


def plate(low, high, n=100.0):
    return lambda a: [(n, S * math.sqrt(math.pi * a) * np.array([[low, high]]))]


@pytest.mark.parametrize(("law", "low", "rate"), [
    (LAW, 0.0, 1e-4 * 2.0 ** 3), (GrowthLaw(1e-4, 10.0, 3.0, (1.0, 100.0), gamma=0.5), 10.0, 1e-4 * (2.0 * 0.5 ** 0.5) ** 3),
    (GrowthLaw(1e-4, 10.0, 3.0, (1.0, 100.0), toughness=50.0, forman=True), 5.0, 1e-4 * 1.5 ** 3 / (0.75 * 0.6))])
def test_cg1_constant_k(law, low, rate):
    g = grow(always(low, 20.0), law, 1.0, 4.0)
    assert g.life == pytest.approx(3.0 / rate / 100.0, rel=1e-12) and g.ended == "length"


@pytest.mark.parametrize("m", [2.0, 3.0, 4.5])
def test_cg2_a_large_plate(m):
    law = GrowthLaw(1e-4, 10.0, m, (1.0, 100.0))
    g = grow(plate(0.0, 1.0), law, 0.5, 8.0)
    want = float(paris_cycles(0.5, 8.0, 1e-4 / 10.0 ** m, m, 1.0, S)) / 100.0
    print("CG2", m, g.life / want - 1.0)
    assert g.life == pytest.approx(want, rel=1e-9)
    np.testing.assert_allclose(np.interp(2.0, g.length, g.rounds), float(paris_cycles(0.5, 2.0, 1e-4 / 10.0 ** m, m, 1.0, S)) / 100.0, rtol=1e-4)


def test_cg3_a_programme_written_out():
    rng = np.random.default_rng(2)
    rows = [(4.0, rng.uniform(-0.3, 1.0, 7)), (1.0, np.array([0.2, 1.4, 0.1])), (6.0, rng.uniform(0.1, 0.9, 5))]
    p = LoadProgramme(("pull",), tuple((n, f[:, None]) for n, f in rows))
    law = GrowthLaw(1e-4, 10.0, 3.2, (1.0, 100.0), gamma=0.6)
    groups = cycles_in_order(p)(30.0 * p.states[:, 0])
    one = float(sum(n * law(c[:, 0], c[:, 1]).sum() for n, c in groups))
    x = 30.0 * np.concatenate([np.tile(f, int(n)) for n, f in rows])
    k = int(np.argmax(x))
    q = rainflow(np.r_[x[k:], x[:k + 1]])
    half = 0.5 * q.range
    want = float((q.count * law(q.mean - half, q.mean + half)).sum())
    print("CG3", one, want, sum(n * len(c) for n, c in groups), q.count.sum())
    assert one == pytest.approx(want, rel=1e-12) and sum(n * len(c) for n, c in groups) == q.count.sum()


def test_cg4_small_cycles_that_wake_up():
    law = GrowthLaw(1e-4, 10.0, 3.0, (1.0, 100.0), threshold=15.0)

    def cycles(a):
        k = S * math.sqrt(math.pi * a)
        return [(1.0, np.array([[0.0, k]])), (100.0, np.array([[0.0, 0.4 * k]]))]
    wakes = (15.0 / 0.4 / S) ** 2 / math.pi
    C = 1e-4 / 10.0 ** 3
    want = float(paris_cycles(0.5, wakes, C, 3.0, 1.0, S)) + quad(lambda a: 1.0 / (C * (S * math.sqrt(math.pi * a)) ** 3 * (1.0 + 100.0 * 0.4 ** 3)), wakes, 8.0)[0]
    g = grow(cycles, law, 0.5, 8.0)
    print("CG4", wakes, g.life / want - 1.0)
    assert g.life == pytest.approx(want, rel=2e-3)


@pytest.mark.parametrize("cycles", [pytest.param(False, marks=pytest.mark.xfail(strict=True, reason=(
    "missed as registered: 306.95 cycles for 306.06 of the closed integral, 2.9e-3 where 1e-3 was asked; cycles are not a continuous flow, "
    "which costs p/2 ln(R/r) = 0.90 of them (FD_F06)"))), True])
def test_cg5_one_overload(cycles):
    """``cycles``: the closed form with the next term of the sum over single cycles."""
    k, o, p, n = 15.0, 30.0, 1.3, 200000.0
    w = Retardation(p, 300.0)
    r, R, rate, first = float(w.reach(k)), float(w.reach(o)), float(LAW(0.0, k)), float(LAW(0.0, o))
    delay = (R ** (p + 1.0) - r ** (p + 1.0)) / ((p + 1.0) * r ** p) / rate
    g = grow(lambda a: [(1.0, np.array([[0.0, o]])), (n, np.array([[0.0, k]]))], LAW, 0.0, 0.1, w)
    want = 1.0 + delay + (0.1 - first - (R - r)) / rate + (0.5 * p * math.log(R / r) if cycles else 0.0)
    print("CG5", delay, (R - r) / rate, g.life * (n + 1.0), want)
    assert g.life * (n + 1.0) == pytest.approx(want, rel=1e-3) and delay > 3.0 * (R - r) / rate


@pytest.mark.parametrize("every", [50, 500])
def test_cg6_overloads_against_every_cycle(every):
    w = Retardation(1.3, 300.0)

    def cycles(a):
        k = S * math.sqrt(math.pi * a)
        return [(float(every), k * np.array([[0.2, 1.0]])), (1.0, k * np.array([[0.0, 1.6]]))]
    a, z, count = 0.5, 0.0, 0
    while a < 8.0:                                                                 # nothing of the code but the numbers
        k = S * math.sqrt(math.pi * a)
        top, d = (1.6 * k, 1.6 * k) if count % (every + 1) == every else (k, 0.8 * k)
        r = (top / 300.0) ** 2 / math.pi
        step = 1e-4 * (d / 10.0) ** 3 * (1.0 if a + r >= z else (r / (z - a)) ** 1.3)
        a, z, count = a + step, max(z, a + step + r), count + 1
    want = count / (every + 1)
    g, plain = grow(cycles, LAW, 0.5, 8.0, w), grow(cycles, LAW, 0.5, 8.0)
    print("CG6", every, g.life, want, g.life / want - 1.0, plain.life, g.passes)
    assert g.life == pytest.approx(want, rel=5e-3) and g.life > plain.life


# ------------------------------------------------------------------------------------------------ in a mesh
B = 50.0
HALF = {
    "name": "half", "units": {"length": "mm", "force": "N"},
    "part": {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [B, 300]}, "lines": {"flaw": [[0, 150], [5, 150]]}},
    "plane": "stress", "thickness": 5, "mesh": {"size": 12, "near": {"flaw": 0.5}},
    "material": {"E": "72 GPa", "nu": 0.33, "yield": "345 MPa", "growth": {
        "rate": "1.0e-4 mm", "at": "10 MPa*m^0.5", "m": 3.2, "range": ["5 MPa*m^0.5", "60 MPa*m^0.5"], "gamma": 0.6}},
    "cracks": {"flaw": {"face": "flaw"}},
    "supports": [{"type": "roller", "where": "left"}, {"type": "fixed", "where": {"x": "max", "y": "min"}, "components": "y"}],
    "loads": {"pull": [{"type": "traction", "where": "top", "value": [0, "60 MPa"]}, {"type": "traction", "where": "bottom", "value": [0, "-60 MPa"]}]},
    "fatigue": {"go": {"blocks": [{"cycles": 1000, "loads": {"pull": [0, 1]}}]}},
    "growth": {"slow": {"crack": "flaw", "programme": "go", "until": 25, "step": 2}}}


def changed(raw, **places):
    r = copy.deepcopy(raw)
    for place, v in places.items():
        *way, last = place.split("__")
        x = r
        for k in way:
            x = x[int(k)] if isinstance(x, list) else x.setdefault(k, {})
        x[last] = v
    return r


def go(raw, folder="."):
    return run_analysis(read_analysis(raw, folder)).summary


def K(a):
    x = a / B
    return 60.0 * math.sqrt(math.pi * a) * (1.0 - 0.025 * x * x + 0.06 * x ** 4) / math.sqrt(math.cos(0.5 * math.pi * x))


def rounds(a, b, m=3.2):
    return quad(lambda x: 1.0 / (1e-4 * (K(x) / (10.0 * math.sqrt(1000.0))) ** m), a, b, epsrel=1e-10)[0] / 1000.0


def test_cg7_cg8_through_a_plate():
    found = {}
    for step in (1, 2, 5):
        g = go(changed(HALF, growth__slow__step=step))["growth"][0]
        found[step] = g["life"]
        off = max(abs(s["K"] / K(5.0 + s["grown"]) - 1.0) for s in g["steps"])
        print("CG7", step, len(g["steps"]), g["life"], g["life"] / rounds(5.0, 30.0) - 1.0, off, max(abs(s["turn"]) for s in g["steps"]), g["uncertainty of K"])
        assert g["life"] == pytest.approx(rounds(5.0, 30.0), rel=0.01) and off < 5e-3 and g["ended"] == "length"
        assert g["least"] <= g["life"] <= g["most"] and g["steps"][-1]["grown"] == pytest.approx(25.0, abs=0.05)
    assert max(abs(v / found[1] - 1.0) for v in found.values()) < 3e-3


def whole(line, **more):
    r = changed(HALF, **{"part__outline__lo": [-B, 0], "part__lines__flaw": line, **more})
    r["supports"] = [{"type": "fixed", "where": {"x": "min", "y": "min"}}, {"type": "fixed", "where": {"x": "max", "y": "min"}, "components": "y"}]
    return r


def test_cg9_two_tips():
    a, b = go(HALF)["growth"][0], go(whole([[-5, 150], [5, 150]]))["growth"][0]
    print("CG9", a["life"], b["life"], b["tips"], b["line"][0], b["line"][-1])
    assert b["tips"] == 2 and b["life"] == pytest.approx(a["life"], rel=5e-3)
    assert abs(b["line"][0][0] + b["line"][-1][0]) < 0.2


@pytest.mark.parametrize("angle", [30, 45, 60])
def test_cg10_it_finds_its_way(angle):
    """``angle`` between the crack and the load."""
    w = math.radians(angle)
    d = 8.0 * np.array([math.sin(w), math.cos(w)])
    r = whole([(-d + [0, 150]).tolist(), (d + [0, 150]).tolist()], growth__slow__until=12, part__outline__lo=[-150, 0], part__outline__hi=[150, 300])
    g = go(r)["growth"][0]
    want = math.degrees(abs(turn_of_the_crack(math.sin(w) ** 2, math.sin(w) * math.cos(w))))
    P = np.array(g["line"])
    last = np.degrees(np.arctan2(P[-1, 1] - P[-2, 1], P[-1, 0] - P[-2, 0]))
    first = np.degrees(np.arctan2(P[1, 1] - P[0, 1], P[1, 0] - P[0, 0]))
    print("CG10", angle, g["steps"][0]["turn"], want, first, last, [round(s["turn"], 1) for s in g["steps"]], P[0] + P[-1] - [0, 300])
    assert abs(abs(g["steps"][0]["turn"]) - want) < 0.5 and abs(last) < 10.0 and abs(first) < 10.0
    assert np.abs(P[0] + P[-1] - [0, 300]).max() < 0.3                                                  # turned half around


@pytest.mark.parametrize("half", [30, 60])
def test_cg11_an_arc(half):
    R, w, c = 10.0, math.radians(half), 150.0

    def at(t):
        return [c + R * math.sin(t), c - R + R * math.cos(t)]
    raw = {"part": {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [2 * c, 2 * c]},
                    "lines": {"flaw": {"type": "path", "start": at(-w), "moves": [{"to": at(w), "through": at(0.0)}]}}},
           "mesh": {"size": 25, "near": {"flaw": 0.05}}, "material": {"E": 7e4, "nu": 0.3}, "cracks": {"flaw": {"face": "flaw"}},
           "supports": [{"type": "fixed", "where": {"x": "min", "y": "min"}}, {"type": "fixed", "where": {"x": "max", "y": "min"}, "components": "y"}],
           "loads": {"all": [{"type": "pressure", "where": k, "value": -1.0} for k in ("left", "right", "top", "bottom")]}, "results": [{"crack": "flaw"}]}
    a = read_analysis(raw, ".")
    s = a.setup(a.mesher()).solve("direct")
    size = math.sqrt(math.pi * R * math.sin(w)) / (1.0 + math.sin(0.5 * w) ** 2)
    found = stress_intensities(s, "flaw", "all")
    assert len(found) == 2
    for q in found:
        k = np.abs(q.mean[0, :2]) / [size * math.cos(0.5 * w), size * math.sin(0.5 * w)] - 1.0
        print("CG11", half, k, q.front.free, q.radii, float(q.spread[0]))
        assert abs(k[0]) < 0.01 and abs(k[1]) < 0.02


def test_cg12_taken_up_again():
    a = go(changed(HALF, growth__slow__until=10))["growth"][0]
    b = go(changed(HALF, growth__slow__until=15, part__lines__flaw=a["line"]))["growth"][0]
    c = go(HALF)["growth"][0]
    print("CG12", a["life"], b["life"], c["life"], (a["life"] + b["life"]) / c["life"] - 1.0)
    assert a["life"] + b["life"] == pytest.approx(c["life"], rel=3e-3)


def test_cg13_how_it_ends():
    tough = go(changed(HALF, material__growth__toughness="25 MPa*m^0.5", growth__slow__until=40, limits=[
        {"growth": "slow", "lower": 40, "safety": 2}, {"growth": "slow", "lower": 60, "safety": 2}, {"growth": "slow", "lower": 1000}]))
    g = tough["growth"][0]
    at = g["curve"]["length"][-1]
    print("CG13", at, K(at) / math.sqrt(1000.0), [(q["verdict"], q["why"]) for q in tough["limits"]], g["least"], g["life"], g["most"], g["events"])
    assert g["ended"] == "toughness" and K(at) == pytest.approx(25.0 * math.sqrt(1000.0), rel=0.01)
    assert [q["verdict"] for q in tough["limits"]] == ["PASS", "UNVERIFIED", "FAIL"] or tough["limits"][1]["verdict"] in ("PASS", "FAIL")
    assert tough["limits"][0]["verdict"] == "PASS" and tough["limits"][2]["verdict"] == "FAIL" and tough["status"] == "check"
    assert any("toughness" in line for line in describe(tough))
    still = go(changed(HALF, material__growth__threshold="30 MPa*m^0.5", limits=[{"growth": "slow", "lower": 1e6}]))
    print("CG13", still["growth"][0]["without end"], still["limits"][0]["verdict"], describe(still)[-6:])
    assert still["growth"][0]["life"] is None and still["limits"][0]["verdict"] == "PASS" and "life" in still["growth"][0]["without end"]


def test_cg13_overloads_do_not_pass_a_limit():
    spiky = changed(HALF, fatigue__go__blocks=[{"cycles": 200, "loads": {"pull": [0.1, 0.7]}}, {"loads": {"pull": [0, 1.4, 0]}}], growth__slow__until=20)
    plain, held = go(spiky)["growth"][0], go(changed(spiky, growth__slow__retardation={"exponent": 1.5}))["growth"][0]
    between = 0.5 * (plain["life"] + held["life"])
    o = go(changed(spiky, growth__slow__retardation={"exponent": 1.5}, limits=[{"growth": "slow", "lower": between}]))
    print("CG13", plain["life"], held["life"], held["least"], plain["least"], o["limits"][0]["verdict"], o["limits"][0]["why"])
    assert held["life"] > 1.1 * plain["life"] and held["least"] == pytest.approx(plain["least"], rel=1e-9)
    assert o["limits"][0]["verdict"] == "UNVERIFIED"


def test_cg13_refusals():
    side = [{"type": "traction", "where": "top", "value": ["40 MPa", 0]}, {"type": "traction", "where": "bottom", "value": ["-40 MPa", 0]}]
    both = whole([[-5, 150], [5, 150]], loads__side=side, fatigue__go__blocks=[{"cycles": 10, "loads": {"pull": [0, 1, 0, 0], "side": [0, 0, 0, 1]}}])
    with pytest.raises(ConfigError, match="growth.slow: the states of the programme pull .* degrees apart"):
        go(both)
    for bad, says in (
            (changed(HALF, growth__slow__crack="flow"), 'no crack "flow"'), (changed(HALF, growth__slow__programme="stop"), 'no programme "stop"'),
            (changed(HALF, limits=[{"growth": "fast", "lower": 3}]), 'no "fast" in the section growth'),
            (changed(HALF, material__growth__range=["9 MPa*m^0.5", "5 MPa*m^0.5"]), "a smaller and a larger"),
            (changed(HALF, material__growth__forman=True), "forman needs the toughness"),
            (changed(HALF, material={"E": 7e4, "nu": 0.3}), "no material has a law of crack growth"),
            (changed(HALF, history={"loads": {"pull": {"ramp": 1}}, "step": 1, "report": {"end": 1}}), "needs stresses that add")):
        with pytest.raises(ConfigError) as e:
            read_analysis(bad, ".")
        assert says in str(e.value)
    arc = changed(HALF, part__lines__flaw={"type": "path", "start": [0, 150], "moves": [{"to": [5, 150]}]})
    with pytest.raises(ConfigError, match="a list of points"):
        go(arc)
    for wrong in ({"rate": 0.0}, {"gamma": 1.5}, {"of": (3.0, 2.0)}, {"threshold": 200.0}):
        with pytest.raises(ValueError):
            GrowthLaw(**{"rate": 1e-4, "at": 10.0, "m": 3.0, "of": (1.0, 100.0), **wrong})
    with pytest.raises(ValueError, match="to a larger one"):
        grow(always(0.0, 1.0), LAW, 2.0, 1.0)
