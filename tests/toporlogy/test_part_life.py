"""Lives of parts under programmes of their load cases.
Registered in docs/foundations/prereg/FD_F03_life.md (LP1 to LP14)."""
import copy
import csv
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.critical_plane import worst_plane
from toporlogy.core.fatigue import LifeCurve, closed_cycles, gerber_amplitude, rainflow
from toporlogy.execution.analyse import analyse, check, describe, run_analysis
from toporlogy.fem.mesh.life import LoadProgramme, _bound, _finer_bound, largest_amplitude, part_life, plane_signal

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "analysis"
REASON = "independent count of cycles (oracle extra)"
LINE = {"strength": 200.0, "life": 1.0e6, "k": 6.0, "range": [1.0e2, 1.0e12]}


def table(ranges, means, counts):
    """Counts of equal cycles together, sorted: (range, mean, count)."""
    out = {}
    for r, m, c in zip(ranges, means, counts, strict=True):
        key = (round(float(r), 9), round(float(m), 9))
        out[key] = out.get(key, 0.0) + float(c)
    return {k: v for k, v in sorted(out.items()) if abs(v) > 1e-12}


def closed(x):
    a, b = (v[0] for v in closed_cycles(np.asarray(x, float)[None]))
    a, b = a[a >= 0], b[b >= 0]
    x = np.asarray(x, float)
    return table(np.abs(x[a] - x[b]), 0.5 * (x[a] + x[b]), np.ones(len(a)))


def histories(rng, n):
    for i in range(n):
        T = int(rng.integers(2, 40))
        yield rng.integers(-6, 7, T).astype(float) if i % 2 else rng.normal(size=T) * 10.0 ** rng.integers(-3, 9)


# ------------------------------------------------------------------------------------------------------ LP1
def test_lp1_a_published_count():
    """The first example of the README of the package rainflow 3.3.0 (MIT licence, P. Janiszewski), an implementation of ASTM E1049-85."""
    t = [4.0 * i / 200 for i in range(201)]
    c = rainflow([0.2 + 0.5 * sin(v) + 0.2 * cos(10 * v) + 0.2 * sin(4 * v) for v in t])
    want = [(0.04258965150708488, 0.5), (0.10973439445727551, 1.0), (0.11294628078612906, 0.5), (0.2057106991158965, 1.0),
            (0.21467990941625242, 1.0), (0.4388985979776988, 1.0), (0.48305748051348263, 0.5), (0.5286423866535466, 0.5),
            (0.7809330293159786, 0.5), (1.4343610172143002, 0.5)]
    got = sorted(zip(c.range, c.count, strict=True))
    assert len(got) == len(want) and all(abs(a - b) < 1e-12 and n == m for (a, n), (b, m) in zip(got, want, strict=True))


def test_lp1_against_another_code():
    package = pytest.importorskip("rainflow", reason=REASON)
    for x in histories(np.random.default_rng(11), 300):
        c = rainflow(x)
        other = [r for r in package.extract_cycles(x) if r[0] > 0.0]                 # of a constant history it gives half a cycle of nothing
        scale = np.abs(x).max() or 1.0
        assert table(c.range / scale, c.mean / scale, c.count) == table([r[0] / scale for r in other], [r[1] / scale for r in other], [r[2] for r in other])


# ------------------------------------------------------------------------------------------------------ LP2
def test_lp2_repeated_histories_in_two_other_codes():
    package, fatpack = pytest.importorskip("rainflow", reason=REASON), pytest.importorskip("fatpack", reason=REASON)
    for i, x in enumerate(histories(np.random.default_rng(12), 300)):
        scale = np.abs(x).max() or 1.0
        x = x / scale if not i % 2 else x
        got = closed(x)
        both = [table(*zip(*[(r[0], r[1], r[2]) for r in package.extract_cycles(np.tile(x, n))], strict=True)) if np.ptp(x) else {} for n in (3, 4)]
        added = {k: both[1].get(k, 0.0) - both[0].get(k, 0.0) for k in both[1] | both[0]}
        assert got == {k: v for k, v in added.items() if abs(v) > 1e-12}, x
        if i % 2 and np.ptp(x) > 0:
            r, m = fatpack.find_rainflow_ranges(x, k=int(np.ptp(x)), return_means=True, residue="repeat")
            assert got == table(r, m, np.ones(len(r))), x


# ------------------------------------------------------------------------------------------------------ LP3
def test_lp3_blocks_and_a_written_out_programme():
    rng = np.random.default_rng(13)
    for _ in range(300):
        blocks = [(float(rng.integers(1, 8)), rng.uniform(-1, 1.5, (int(rng.integers(1, 7)), 2))) for _ in range(rng.integers(1, 5))]
        p, load = LoadProgramme(("a", "b"), tuple(blocks)), rng.normal(size=2)
        x = np.concatenate([np.tile(f, (int(n), 1)) for n, f in blocks]) @ load
        k = int(np.argmax(x))
        c = rainflow(np.r_[x[k:], x[:k], x[k]])
        ranges, means, counts = [], [], []
        for w, on in p.passes:
            y = (p.states @ load)[on]
            a, b = (v[0] for v in closed_cycles(y[None]))
            ranges += list(np.abs(y[a[a >= 0]] - y[b[b >= 0]]))
            means += list(0.5 * (y[a[a >= 0]] + y[b[b >= 0]]))
            counts += [w] * int((a >= 0).sum())
        assert table(ranges, means, counts) == table(c.range, c.mean, c.count)


# ------------------------------------------------------------------------------------------------------ LP4 to LP6
def bar(programme, curve, loads=None, limits=None, element="Q9", **more):
    """A bar of 40 x 10 x 1 with an axial stress of 100 (pull) and one that is linear over its height, 50 at the edge (bend)."""
    loads = loads or {"pull": [{"type": "traction", "where": "right", "value": [100.0, 0.0]}], "bend": [{"type": "traction", "where": "right", "field": ["10 * (y - 5)", "0"]}]}
    return {"part": {"type": "rectangle", "size": [40, 10], "cells": [4, 2]}, "mesh": {"element": element},
            "supports": [{"type": "fixed", "where": "left", "components": "x"}, {"type": "fixed", "where": {"x": "min", "y": 5}, "components": "y"}],
            "material": {"E": 200e3, "nu": 0.3, "fatigue": curve}, "loads": loads, "fatigue": {"p": programme}, "limits": limits or [], **more}


def run(spec, folder=None):
    return run_analysis(read_analysis(spec, folder), say=lambda s: None)


@pytest.mark.parametrize("mean", ["none", "goodman", "gerber", "swt"])
@pytest.mark.parametrize("R", [-1.0, 0.0, 0.5, 10.0])
def test_lp4_constant_amplitude(R, mean):
    """R = 10: from −100 to −10, compression only."""
    top, low = (1.8, 1.8 * R) if R < 1 else (-0.1, -1.0)
    curve = {**LINE, "mean": mean, **({"ultimate": 600.0} if mean in ("goodman", "gerber") else {})}
    t = run(bar({"blocks": [{"cycles": 250, "loads": {"pull": [low, top]}}]}, curve)).summary["fatigue"][0]
    a, m = 50.0 * (top - low), 50.0 * (top + low)
    eq = {"none": a, "goodman": a / (1 - max(m, 0) / 600), "gerber": a / (1 - (max(m, 0) / 600) ** 2), "swt": sqrt(max((a + m) * a, 0))}[mean]
    if eq == 0.0:
        assert t["life"] is None and t["least"] is None
        return
    want = 1e6 * (200.0 / eq) ** 6 / 250
    print(R, mean, t["life"], t["life"] / want - 1)
    assert abs(t["life"] / want - 1) < 1e-9 and t["cycles"][0]["count"] == 250 and abs(t["cycles"][0]["amplitude"] - a) < 1e-9
    assert abs(t["least"] / want - 1) < 1e-6 and abs(t["most"] / want - 1) < 1e-6


def test_lp5_a_record_against_another_code(tmp_path):
    """400 states of one load from a table; the other code counts, corrects the mean, reads the line and adds."""
    fatpack = pytest.importorskip("fatpack", reason=REASON)
    x = np.random.default_rng(15).integers(-60, 141, 400)
    with (tmp_path / "record.csv").open("w", newline="") as f:
        csv.writer(f).writerows([["pull"], *([float(v) / 100] for v in x)])
    curve = {**LINE, "mean": "goodman", "ultimate": 700.0}
    t = run(bar({"blocks": [{"cycles": 30, "file": "record.csv"}]}, curve), tmp_path).summary["fatigue"][0]
    S, Sm = fatpack.find_rainflow_ranges(x.astype(float), k=int(np.ptp(x)), return_means=True, residue="repeat")
    line = fatpack.LinearEnduranceCurve(400.0, m=6.0, Nc=1.0e6)                                       # of ranges, twice the amplitudes
    other = 30 * line.find_miner_sum(fatpack.find_goodman_equivalent_stress(S, np.maximum(Sm, 0.0), 700.0))
    print("life", t["life"], "other code", 1 / other, t["life"] * other - 1, "kinds of cycles", t["kinds of cycles"])
    assert abs(t["life"] * other - 1) < 1e-9 and t["states"] == 400 and abs(t["count"] - 30 * len(S)) < 1e-9


def test_lp6_two_loads():
    """Tension stays while the bending alternates: the outer fibre has ±50 around 100, at the top and at the bottom alike."""
    curve = {**LINE, "mean": "goodman", "ultimate": 500.0}
    t = run(bar({"blocks": [{"cycles": 1000, "loads": {"pull": 1, "bend": [-1, 1]}}]}, curve)).summary["fatigue"][0]
    want = 1e6 * (200.0 / (50 / (1 - 100 / 500))) ** 6 / 1000
    print("life", t["life"] / want - 1, t["at"])
    assert abs(t["life"] / want - 1) < 1e-7 and min(abs(t["at"][1]), abs(t["at"][1] - 10)) < 1e-9
    one = run(bar({"blocks": [{"cycles": 1000, "loads": {"pull": 1, "bend": [0, 1]}}]}, curve)).summary["fatigue"][0]
    want = 1e6 * (200.0 / (25 / (1 - 125 / 500))) ** 6 / 1000
    assert abs(one["life"] / want - 1) < 1e-7 and abs(one["at"][1] - 10) < 1e-9


# ------------------------------------------------------------------------------------------------------ LP7
CURVE = LifeCurve.line(200.0, 1.0e6, 6.0, (1.0e2, 1.0e12))


def history(sigma, tau):
    """(cases, 1, 6) for the two loads tension and shear."""
    S = np.zeros((2, 1, 6))
    S[0, 0, 0], S[1, 0, 5] = sigma, tau
    return S


def test_lp7_shear():
    p = LoadProgramme.of([(1.0, {"tension": 0, "shear": [-1, 1]})])
    S = history(0.0, 80.0)
    worst, normal = part_life(S, p, CURVE), part_life(S, p, CURVE, ("normal",))
    assert worst.kind == "shear" and abs(worst.cycles[0].amplitude - 160.0) < 1e-9 and abs(worst.life / (1e6 * (200 / 160) ** 6) - 1) < 1e-9
    assert abs(normal.cycles[0].amplitude - 80.0) < 1e-9 and abs(abs(normal.normal[0] * normal.normal[1]) - 0.5) < 1e-9
    x = plane_signal(S[:, 0], p, "shear", worst.normal, worst.direction)
    assert abs(np.ptp(x) - 320.0) < 1e-9 and abs(worst.normal @ worst.direction) < 1e-12


@pytest.mark.parametrize(("sigma", "tau"), [(100.0, 80.0), (100.0, 40.0), (60.0, 90.0)])
def test_lp7_out_of_phase(sigma, tau):
    """σ sin t with τ cos t: twice the shear has the amplitude max(σ, 2τ); the normal stress of the plane at θ has √(σ² c² + 4τ² c (1 − c)), c = cos² θ."""
    t = np.arange(720) * 2 * pi / 720
    p = LoadProgramme.of([(1.0, {"tension": np.sin(t), "shear": np.cos(t)})])
    c = 2 * tau ** 2 / (4 * tau ** 2 - sigma ** 2) if sigma ** 2 < 2 * tau ** 2 else 1.0
    want = {"shear": max(sigma, 2 * tau), "normal": sqrt(sigma ** 2 * c ** 2 + 4 * tau ** 2 * c * (1 - c))}
    for kind, amplitude in want.items():
        f = part_life(history(sigma, tau), p, CURVE, (kind,))
        got = max(r.amplitude for r in f.cycles)
        print(sigma, tau, kind, got / amplitude - 1)
        assert abs(got / amplitude - 1) < 1e-5


def test_lp7_against_the_older_search():
    rng = np.random.default_rng(17)
    curve = LifeCurve.line(200.0, 1.0e6, 8.0, (1.0, 1.0e14), mean="goodman", ultimate=2000.0)
    for _ in range(10):
        S = rng.normal(size=(2, 1, 6)) * 100
        p = LoadProgramme(("a", "b"), ((1.0, rng.uniform(-1, 1, (6, 2))), (50.0, rng.uniform(-1, 1, (3, 2)))))

        def damage(q, S=S, p=p):
            x, out = plane_signal(S[:, 0], p, "normal", q.normal, q.normal), 0.0
            for w, on in p.passes:
                k = int(np.argmax(x[on]))
                c = rainflow(np.r_[x[on][k:], x[on][:k], x[on][k]])
                out += w * curve.damage(c.amplitude, c.mean, c.count)[1]
            return out
        want = worst_plane(p.states @ S[:, 0], damage, level=10, rounds=25)[0]
        got = part_life(S, p, curve, ("normal",)).damage[1]
        assert got > want * (1 - 1e-6), (got, want)
        assert abs(got / want - 1) < 1e-6 or got > want


# ------------------------------------------------------------------------------------------------------ LP8
def test_lp8_no_place_is_worse():
    rng, looked = np.random.default_rng(18), 0
    curve = LifeCurve.line(200.0, 1.0e6, 6.0, (1.0, 1.0e14), mean="gerber", ultimate=1500.0)
    for _ in range(4):
        S = rng.normal(size=(3, 100, 6)) * rng.uniform(1, 60, 100)[None, :, None]
        p = LoadProgramme(("a", "b", "c"), ((float(rng.integers(1, 1000)), rng.uniform(-1, 1, (4, 3))), (3.0, rng.uniform(-1, 1, (5, 3)))))
        alone = [part_life(S[:, [i]], p, curve) for i in range(100)]
        d = np.array([f.damage[1] for f in alone])
        f = part_life(S, p, curve)
        s = np.einsum("tc,cpv->tpv", p.states, S)
        wide, fine = _bound(s, p, curve), _finer_bound(s, p, curve, ("normal", "shear"))
        assert (wide >= d).all() and (fine >= d).all() and (wide >= fine * (1 - 1e-12)).all()
        assert f.place == int(np.argmax(d)) and abs(f.damage[1] / d.max() - 1) < 1e-6 and f.kind == alone[f.place].kind and f.bound < f.damage[1]
        looked += f.searched
        a = largest_amplitude(S, p)
        assert all(max(r.amplitude for r in q.cycles) <= v * (1 + 1e-9) for q, v in zip(alone, a, strict=True))
    print("looked at", looked, "of 400 places")


# ------------------------------------------------------------------------------------------------------ LP9
def plate(near=0.2, arc=10, size=1.0, k=6.0, **more):
    """A quarter of a plate with a hole of radius 1; Kirsch's field for a pull of 100 along x acts on its outer edge at x, y = 5."""
    q, a, b = "atan2(y, x)", "(x*x + y*y)", "(x*x + y*y)**2"
    xx = f"100*(1 - (1.5*cos(2*{q}) + cos(4*{q}))/{a} + 1.5*cos(4*{q})/{b})"
    yy = f"100*(-(0.5*cos(2*{q}) - cos(4*{q}))/{a} - 1.5*cos(4*{q})/{b})"
    xy = f"100*(-(0.5*sin(2*{q}) + sin(4*{q}))/{a} + 1.5*sin(4*{q})/{b})"
    outline = {"type": "path", "start": [1, 0], "moves": [{"to": [5, 0], "name": "bottom"}, {"to": [5, 5], "name": "right"}, {"to": [0, 5], "name": "top"},
                                                          {"to": [0, 1], "name": "left"}, {"to": [1, 0], "centre": [0, 0], "clockwise": True, "name": "hole"}]}
    return {"part": {"type": "drawing", "outline": outline}, "mesh": {"size": size, "element": "T6", "near": {"hole": near}, "arc": arc},
            "material": {"E": 200e3, "nu": 0.3, "fatigue": {**LINE, "k": k, "mean": "none"}},
            "supports": [{"type": "fixed", "where": "bottom", "components": "y"}, {"type": "fixed", "where": "left", "components": "x"}],
            "loads": {"pull": [{"type": "traction", "where": "right", "field": [xx, xy]}, {"type": "traction", "where": "top", "field": [xy, yy]}]},
            "fatigue": {"p": {"blocks": [{"cycles": 100, "loads": {"pull": [0, 1]}}]}}, "limits": [{"life": "p", "lower": 1000}], **more}


KIRSCH = 1e6 * (200.0 / 150.0) ** 6 / 100


@pytest.mark.xfail(strict=True, reason="missed as registered: 10.4 % shorter in cells of 0.2 of the radius at the hole (limit 10 %); half as large 4 %")
def test_lp9_a_hole():
    o = run(plate())
    t = o.summary["fatigue"][0]
    print("life / Kirsch", t["life"] / KIRSCH, "at", t["at"], "between", t["least"] / KIRSCH, t["most"] / KIRSCH)
    assert abs(t["at"][0]) < 0.05 and abs(t["at"][1] - 1) < 0.01 and o.summary["limits"][0]["verdict"] == "PASS"
    assert abs(t["life"] / KIRSCH - 1) < 0.10


@pytest.mark.parametrize(("near", "arc", "size", "off"), [(1.0, 45, 2.0, 1.0), (0.4, 20, 1.0, 0.3), (0.2, 10, 1.0, 0.12), (0.1, 5, 1.0, 0.05), (0.05, 2.5, 1.0, 0.02)])
def test_lp9_finer_cells_and_the_interval(near, arc, size, off):
    """Post hoc: the life comes nearer with smaller cells, and what the page calls least and most holds the exact one in every mesh."""
    o = run(plate(near, arc, size))
    t = o.summary["fatigue"][0]
    print(near, "life / Kirsch", t["life"] / KIRSCH, "between", t["least"] / KIRSCH, t["most"] / KIRSCH)
    assert t["least"] < KIRSCH < t["most"] and abs(t["life"] / KIRSCH - 1) < off and abs(t["at"][1] - 1) < 0.01


# ------------------------------------------------------------------------------------------------------ LP10
def verdict(curve, factors, lower, cycles=1000.0, **more):
    o = run(bar({"blocks": [{"cycles": cycles, "loads": {"pull": factors}}]}, curve, limits=[{"life": "p", "lower": lower, **more}]))
    return o.summary["limits"][0], o.summary


def test_lp10_the_ends_of_the_data():
    """Amplitude 100, so 6.4e7 cycles by the prolonged line, 64000 programmes; the data end at 1e7 cycles: 10000 programmes at least."""
    curve = {**LINE, "range": [1e4, 1e7], "mean": "none"}
    for lower, want in ((9_999, "PASS"), (10_001, "UNVERIFIED"), (1e9, "UNVERIFIED")):
        q, r = verdict(curve, [-1, 1], lower)
        assert q["verdict"] == want and abs(q["value"] - 64_000) < 1e-3 and ("outside the data" in q["why"]) == (want == "UNVERIFIED")
    assert abs(r["fatigue"][0]["least"] - 1e4) < 1e-3 and r["fatigue"][0]["most"] is None and r["fatigue"][0]["beyond the data"] == 1.0
    assert verdict(curve, [-1, 1], 2_501, safety=4)[0]["verdict"] == "UNVERIFIED" and verdict(curve, [-1, 1], 2_499, safety=4)[0]["verdict"] == "PASS"
    # within the data: amplitude 200, 1e6 cycles, 1000 programmes; the spread of a constant stress is rounding
    assert [verdict(curve, [-2, 2], v)[0]["verdict"] for v in (999, 1001)] == ["PASS", "FAIL"]
    # above the first point (431 at 1e4 cycles): amplitude 800, 244 cycles by the line; between one cycle and 1e4
    for lower, cycles, want in ((1, 1.0, "PASS"), (2, 1.0, "UNVERIFIED"), (10_001, 1.0, "FAIL")):
        q, _ = verdict(curve, [-8, 8], lower, cycles)
        assert q["verdict"] == want, (lower, q)


def test_lp10_measured_points():
    """Straight in logarithmic scales between the points; the last piece goes on."""
    curve = {"cycles": [1e4, 1e5, 1e7], "amplitude": [400.0, 300.0, 200.0], "mean": "none", "source": "three points"}
    t = verdict(curve, [-2.5, 2.5], 1.0)[1]["fatigue"][0]
    x = np.log(250.0 / 300.0) / np.log(200.0 / 300.0)
    assert abs(t["life"] * 1000 / 10 ** (5 + 2 * x) - 1) < 1e-9 and t["curve"]["source"] == "three points"
    c = LifeCurve(tuple(curve["cycles"]), tuple(curve["amplitude"]))
    assert np.allclose(c.cycles([400.0, 300.0, 200.0]), curve["cycles"], rtol=1e-12) and c.cycles(100.0) > 1e7
    assert np.allclose(c.damage([[300.0]], [[0.0]], [[2.0]]), 2e-5)


def test_lp10_an_endurance_limit():
    curve = {**LINE, "mean": "none", "endurance": 120.0}
    q, r = verdict(curve, [-1, 1], 1e12)
    assert q["verdict"] == "PASS" and q["value"] is None and "no cycle does damage" in q["why"] and r["fatigue"][0]["life"] is None
    assert "without end" in "\n".join(describe(r))
    both = {"blocks": [{"cycles": 1000, "loads": {"pull": [-1, 1]}}, {"loads": {"pull": [-2, 2]}}]}
    o = run(bar(both, curve))
    t = o.summary["fatigue"][0]
    want = 999 / 6.4e7 + 1 / 6.4e7 + 1 / 1e6
    assert abs(t["life"] * want - 1) < 1e-9 and any(f["code"] == "endurance" for f in o.summary["findings"])
    assert abs(t["most"] * 1e-6 - 1) < 1e-6                                                       # the small ones may be harmless


def test_lp10_strength_and_compression():
    goodman = {**LINE, "mean": "goodman", "ultimate": 150.0}
    q, r = verdict(goodman, [1.0, 2.2], 1)
    assert q["verdict"] == "FAIL" and q["value"] == 0.0 and r["fatigue"][0]["cycles"][0]["equivalent"] is None and json.dumps(r)
    assert verdict({**LINE, "mean": "swt"}, [-3.0, -0.1], 1e30)[0]["verdict"] == "PASS"
    for mean in ("none", "swt"):
        q, r = verdict({**LINE, "mean": mean}, [1.0, 1.0], 1e30)
        assert q["verdict"] == "PASS" and r["fatigue"][0]["cycles"] == []
    assert abs(gerber_amplitude(50.0, -100.0, 200.0) - 50.0) < 1e-12 and abs(gerber_amplitude(50.0, 100.0, 200.0) - 50.0 / 0.75) < 1e-12
    for wrong in ((50.0, 200.0, 200.0), (-1.0, 0.0, 200.0), (1.0, 0.0, 0.0)):
        with pytest.raises(ValueError, match="fatigue"):
            gerber_amplitude(*wrong)


# ------------------------------------------------------------------------------------------------------ LP11
def test_lp11_units_and_a_table(tmp_path):
    q = {"blocks": [{"cycles": 50, "loads": {"pull": [0.1, 1.2, 0.3], "bend": [0, 1, -1]}}, {"loads": {"pull": [0, 1.5]}}]}
    curve = {**LINE, "mean": "goodman", "ultimate": 500.0}
    a = run(bar(q, curve)).summary["fatigue"][0]
    with (tmp_path / "t.csv").open("w", newline="") as f:
        csv.writer(f).writerows([["bend", "pull"], [0, 0.1], [1, 1.2], [-1, 0.3]])
    b = run(bar({"blocks": [{"cycles": 50, "file": "t.csv"}, q["blocks"][1]]}, curve), tmp_path).summary["fatigue"][0]
    assert a["life"] == b["life"] and a["cycles"] == [{**r, "from": {k: r["from"][k] for k in a["cases"]}, "to": {k: r["to"][k] for k in a["cases"]}} for r in b["cycles"]]
    metres = bar(q, {"strength": 200e6, "life": 1e6, "k": 6.0, "range": [1e2, 1e12], "mean": "goodman", "ultimate": 500e6},
                 {"pull": [{"type": "traction", "where": "right", "value": [100e6, 0.0]}], "bend": [{"type": "traction", "where": "right", "field": ["1e10 * (y - 0.005)", "0"]}]})
    metres["part"] = {"type": "rectangle", "size": [0.04, 0.01], "cells": [4, 2]}
    metres["material"]["E"] = 200e9
    metres["supports"][1]["where"] = {"x": "min", "y": 0.005}
    c = run(metres).summary["fatigue"][0]
    print("metres", c["life"] / a["life"] - 1)
    assert abs(c["life"] / a["life"] - 1) < 1e-9
    united = bar(q, {**curve, "strength": "0.2 GPa", "ultimate": "500 N/mm^2"}, units={"length": "mm", "force": "N"})
    assert abs(run(united).summary["fatigue"][0]["life"] / a["life"] - 1) < 1e-12
    whole = run(bar(q, curve, limits=[{"life": "p", "lower": 1, "where": {"y": 5}}, {"life": "p", "lower": 1}])).summary["limits"]
    assert whole[0]["value"] > whole[1]["value"] and abs(whole[0]["at"][1] - 5) < 1e-9


def test_lp11_two_materials():
    """Two bars side by side with the same strain: the stiffer one has twice the stress, the other one the weaker curve."""
    halves = {"lower": {"type": "rectangle", "size": [40, 5], "cells": [4, 1]}, "upper": {"type": "rectangle", "size": [40, 5], "cells": [4, 1], "origin": [0, 5]}}
    strong, weak = {**LINE, "mean": "none"}, {**LINE, "strength": 60.0, "mean": "none"}

    def two(a, b):
        return {"parts": halves, "mesh": {"element": "Q9"}, "materials": {"lower": {"E": 100e3, "nu": 0.0, "fatigue": a}, "upper": {"E": 200e3, "nu": 0.0, "fatigue": b}},
                "connections": [{"type": "tie", "from": "upper.bottom", "to": "lower.top"}],
                "supports": [{"type": "fixed", "where": ["lower.left", "upper.left"], "components": "x"}, {"type": "fixed", "where": {"x": "min", "y": 0}, "components": "y"}],
                "loads": {"stretch": [{"type": "displacement", "where": ["lower.right", "upper.right"], "components": "x", "value": [0.02]}]},
                "fatigue": {"p": {"blocks": [{"loads": {"stretch": [-1, 1]}}]}}, "limits": [{"life": "p", "lower": 100}]}
    for a, b, name, amplitude, strength in ((strong, strong, "upper", 100.0, 200.0), (weak, strong, "lower", 50.0, 60.0)):
        t = run(two(a, b)).summary["fatigue"][0]
        assert t["material"] == name and abs(t["life"] / (1e6 * (strength / amplitude) ** 6) - 1) < 1e-6
    o = run(two(strong, None))
    q = o.summary["limits"][0]
    assert q["verdict"] == "UNVERIFIED" and "no life curve for upper" in q["why"] and abs(q["value"] / (1e6 * 4.0 ** 6) - 1) < 1e-6
    only = two(strong, None)
    only["limits"][0]["region"] = "lower"
    assert run(only).summary["limits"][0]["verdict"] == "PASS"


# ------------------------------------------------------------------------------------------------------ LP12
def test_lp12_a_sharp_corner():
    a = read_analysis(EXAMPLES / "inner_corner.yaml")
    spec = copy.deepcopy(dict(a.raw))
    case = next(iter(a.spec["loads"]))
    spec["material"] = {**spec["material"], "fatigue": {"strength": 1e6, "life": 1e6, "k": 6, "range": [1, 1e12], "mean": "none"}}
    spec["fatigue"], spec["limits"] = {"p": {"blocks": [{"loads": {case: [0, 1]}}]}}, [{"life": "p", "lower": 1}]
    q = run(spec, a.folder).summary["limits"][0]
    assert q["verdict"] == "UNVERIFIED" and "sharp corner" in q["why"] and q["value"] > 1


def test_lp12_a_coarse_mesh_and_a_yield_stress():
    spec = plate(near=1.0, arc=45, size=2.0)
    spec["material"]["yield"] = 250.0
    o = run(spec)
    t = o.summary["fatigue"][0]
    print("coarse: life", t["life"] / KIRSCH, "between", t["least"] / KIRSCH, t["most"] / KIRSCH, "spread", t["mesh"])
    assert t["least"] < KIRSCH < t["most"]
    assert [f["text"] for f in o.summary["findings"] if f["code"] == "life_yields" and "the yield stress is 250" in f["text"]]


# ------------------------------------------------------------------------------------------------------ LP13
BLOCK = {"blocks": [{"loads": {"pull": [0, 1]}}]}


@pytest.mark.parametrize(("change", "place", "text"), [
    (lambda s: s["material"]["fatigue"].pop("mean"), "material.fatigue.mean", "missing|required"),
    (lambda s: s["material"]["fatigue"].update(mean="goodmann"), "material.fatigue.mean", "goodman"),
    (lambda s: s["material"]["fatigue"].update(mean="goodman"), "material.fatigue", "ultimate"),
    (lambda s: s["material"]["fatigue"].update(cycles=[1e4, 1e5], amplitude=[2, 1]), "material.fatigue", "or the measured points"),
    (lambda s: s["material"].update(fatigue={"cycles": [1e4, 1e5], "amplitude": [100, 200], "mean": "none"}), "material.fatigue", "fall"),
    (lambda s: s["material"].update(fatigue={"cycles": [1e4, 1e5], "amplitude": [100], "mean": "none"}), "material.fatigue", "two points"),
    (lambda s: s["material"]["fatigue"].pop("range"), "material.fatigue.range", "missing"),
    (lambda s: s["material"].pop("fatigue"), "fatigue", "no material has a life curve"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"loads": {"pul": [0, 1]}}]}), "fatigue.p.blocks.0.loads", 'did you mean "pull"'),
    (lambda s: s["fatigue"].update(p={"blocks": [{"loads": {"pull": [0, 1], "bend": [0, 1, 2]}}]}), "fatigue.p", "different lengths"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"loads": {"pull": "up"}}]}), "fatigue.p.blocks.0.loads.pull", "number"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"cycles": 0.5, "loads": {"pull": 1}}]}), "fatigue.p.blocks.0.cycles", "1"),
    (lambda s: s["fatigue"].update(p={"blocks": []}), "fatigue.p.blocks", "no block"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"cycles": 2}]}), "fatigue.p.blocks.0", "one of states, loads and file"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"file": "none.csv"}]}), "fatigue.p.blocks.0.file", "none.csv"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"file": "bad.csv"}]}), "fatigue.p.blocks.0.file", "bad.csv"),
    (lambda s: s["fatigue"].update(p={"blocks": [{"file": "short.csv"}]}), "fatigue.p.blocks.0.file", "has 1 values for 2 names"),
    (lambda s: s["fatigue"].update(p={**BLOCK, "stress": "von_mises"}), "fatigue.p.stress", "worst"),
    (lambda s: s.update(limits=[{"life": "q", "lower": 1}]), "limits.0.life", "no programme"),
    (lambda s: s.update(history={"step": 1, "report": {"end": 1}}), "fatigue.p.blocks.0", "do not add"),
])
def test_lp13_mistakes(change, place, text, tmp_path):
    (tmp_path / "bad.csv").write_text("pull\nmuch\n")
    (tmp_path / "short.csv").write_text("pull,bend\n1\n")
    spec = bar(copy.deepcopy(BLOCK), {**LINE, "mean": "none"})
    change(spec)
    with pytest.raises(ConfigError, match=text) as e:
        read_analysis(spec, tmp_path)
    assert any(p == place for p, _ in e.value.errors), e.value.errors


def test_lp13_programmes_and_curves_in_python():
    for wrong in ((), ((0.5, np.ones((2, 1))),), ((1.0, np.ones((2, 2))),), ((1.0, np.array([[np.nan]])),)):
        with pytest.raises(ValueError, match="block"):
            LoadProgramme(("a",), wrong)
    p = LoadProgramme.of([(2.0, {"a": [0, 1, 2, 1, 0]}), (1.0, {"b": 3.0})])
    assert p.cases == ("a", "b") and p.states.shape == (6, 2) and [list(on) for _, on in p.passes] == [[0, 2, 4], [0, 2, 4, 5]]
    with pytest.raises(ValueError, match="cases, places, 6"):
        part_life(np.zeros((1, 3, 3)), p, CURVE)
    with pytest.raises(ValueError, match="kinds"):
        part_life(np.zeros((2, 3, 6)), p, CURVE, ("von_mises",))
    for kw in ({"life": (1e4,), "amplitude": (1.0,)}, {"life": (0.5, 1e4), "amplitude": (2.0, 1.0)}, {"life": (1.0, 1e4), "amplitude": (2.0, 1.0), "mean": "walker"},
               {"life": (1.0, 1e4), "amplitude": (2.0, 1.0), "endurance": 0.0}):
        with pytest.raises(ValueError, match="life curve|mean|endurance"):
            LifeCurve(**kw)


# ------------------------------------------------------------------------------------------------------ LP14
def test_lp14_the_example(tmp_path):
    o = analyse(EXAMPLES / "rocker_arm.yaml", tmp_path / "out", say=lambda s: None)[0]
    t, text = o.summary["fatigue"][0], "\n".join(describe(o.summary))
    print(text)
    page, saved = (tmp_path / "out" / "report.html").read_text(), json.loads((tmp_path / "out" / "results.json").read_text())
    assert "Life under day" in page and "cycles to failure" in page and "life under day:" in text
    assert saved["fatigue"][0]["life"] == t["life"] and o.summary["limits"][0]["verdict"] == "PASS"
    assert [c["count"] for c in t["cycles"]] == [199.0, 1.0] and t["cycles"][1]["to"] in ({"preload": 0.0, "work": 0.0}, {"preload": 1.0, "work": 1.0})
    assert b"day largest amplitude" in (tmp_path / "out" / "fields.vtu").read_bytes()
    point = o.fields()[0]["day largest amplitude"]
    assert abs(point.max() / max(c["amplitude"] for c in t["cycles"]) - 1) < 0.05


def test_lp14_check_without_a_solution():
    said = []
    assert check(EXAMPLES / "rocker_arm.yaml", said.append) == 0 and any(s.startswith("fatigue: day, 2 block(s), 4 states") for s in said)
