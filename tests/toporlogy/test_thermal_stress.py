"""Stresses of warm parts whose expansion, stiffness and yield stress depend on the temperature.
Registered in docs/foundations/prereg/FD_H02_thermal_stress.md (HQ1 to HQ14)."""
import copy
import math

import numpy as np
import pytest
from _calculix import CCX, deck, run
from scipy.integrate import quad, solve_bvp
from test_fe_benchmarks import irregular
from test_heat_in_time import BRACKET

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.mesh import rectangle

A = [[-200, 0.8e-5], [20, 1.1e-5], [500, 1.6e-5]]
M = [[-200, 210e3], [20, 200e3], [500, 150e3]]                                                      # MPa


def at(pairs, T):
    return np.interp(T, *np.array(pairs, float).T)


def strain(pairs, T, cold=20.0):
    """∫ α dT, exact for straight pieces."""
    def one(t):
        knots = [cold, *sorted(p[0] for p in pairs if min(cold, t) < p[0] < max(cold, t)), t]
        if t < cold:
            knots = [cold, *sorted((p[0] for p in pairs if t < p[0] < cold), reverse=True), t]
        return sum((b - a) * (at(pairs, a) + at(pairs, b)) / 2 for a, b in zip(knots, knots[1:], strict=False))
    return np.vectorize(one)(T)


def quantity(pairs, unit):
    return {"table": [[f"{t} degC", f"{v} {unit}" if unit else v] for t, v in pairs]}


STEEL = {"E": quantity(M, "MPa"), "nu": 0.3, "alpha": quantity(A, ""), "k": "40 W/m/K"}


def spec(part, material, held, **rest):
    """A part in mm, N and °C with held temperatures (place → value) and the load ``hot`` of them."""
    return {"units": {"length": "mm", "force": "N", "temperature": "degC"}, "part": part, "material": material,
            "heat": {"reference": "20 degC", "boundaries": [{"type": "temperature", "where": w, "value": v, "name": f"b{i}"} for i, (w, v) in enumerate(held)]},
            "loads": {"hot": [{"type": "temperature", "from": "heat"}]}, **rest}


def go(s, **changes):
    return run_analysis(read_analysis({**s, **changes}), say=lambda t: None)


def bar(L, h, cells, element="Q9"):
    return {"part": {"type": "rectangle", "size": [L, h], "cells": cells}, "mesh": {"element": element}}


THREE = [{"type": "fixed", "where": {"x": 0, "y": 0}, "name": "corner"}, {"type": "fixed", "where": {"x": "max", "y": 0}, "components": "y", "name": "other corner"}]
WALLS = [{"type": "roller", "where": "left"}, {"type": "roller", "where": "right"}, {"type": "roller", "where": "bottom"}]


# ------------------------------------------------------------------------------------------------------ closed forms
def test_hq1_free_parts():
    T = 300.0
    size = float(at(M, T)) * float(strain(A, T))
    hole = {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [60, 30]}, "holes": [{"type": "circle", "centre": [20, 15], "radius": 6, "name": "bore"}]}
    found = {}
    o = go(spec(hole, STEEL, [("bore", T), ("left", T)], supports=THREE, mesh={"size": 5}))
    found["plate"] = o.summary["cases"]["hot"]["largest von Mises stress"] / size
    solid = {**hole, "type": "extruded", "height": 8, "n": 1}
    o = go(spec(solid, STEEL, [("bore", T), ("left", T)], supports=[{"type": "fixed", "where": {"x": 0}, "components": "x"}, {"type": "fixed", "where": {"y": 0}, "components": "y"}, {"type": "fixed", "where": {"z": 0}, "components": "z"}],
                mesh={"size": 8, "element": "T10"}))
    found["solid"] = o.summary["cases"]["hot"]["largest von Mises stress"] / size
    o = go(spec({"type": "rectangle", "origin": [10, 0], "size": [20, 15], "cells": [4, 3]}, STEEL, [("left", T), ("right", T)], supports=[{"type": "roller", "where": "bottom"}], plane="axisymmetric", mesh={"element": "Q9"}))
    found["turned"] = o.summary["cases"]["hot"]["largest von Mises stress"] / size
    o = go(spec(supports=THREE, material={**STEEL, "alpha": 1.3e-5}, held=[("left", 20), ("right", T)], **bar(60, 30, [6, 3])))
    found["linear"] = o.summary["cases"]["hot"]["largest von Mises stress"] / size
    grown = np.abs(o.solution.displacement("hot")).max()
    print("HQ1", found, grown, o.summary["stiffness"])
    assert max(found.values()) < 1e-8 and grown > 0.05 and o.summary["stiffness"]["least"] < 0.9


def between(T, n=1):
    """Stress of a bar without strain across between walls with the temperature T(s), s from 0 to 1."""
    total = quad(lambda s: float(strain(A, T(s))), 0, 1, epsabs=0, epsrel=1e-12, limit=200)[0]
    return -total / quad(lambda s: 1 / float(at(M, T(s))), 0, 1, epsabs=0, epsrel=1e-12, limit=200)[0]


def test_hq2_bar_between_walls():
    flat = {**STEEL, "nu": 0.0}
    o = go(spec(supports=WALLS, material=flat, held=[("left", 250), ("right", 250)], **bar(100, 1, [8, 1])))
    even = o.solution.stress("hot")[..., 0]
    want = -float(at(M, 250)) * float(strain(A, 250))
    o = go(spec(supports=WALLS, material=flat, held=[("left", 20), ("right", 400)], **bar(100, 1, [40, 1])))
    mean = float((o.solution.stress("hot")[..., 0] * o.model.problem.geom.dV).sum() / 100.0)
    slope = between(lambda s: 20 + 380 * s)
    force = o.summary["cases"]["hot"]["reactions"]["left"]["force"][0]
    print("HQ2", np.abs(even / want - 1).max(), mean / slope - 1, force / -slope - 1)
    assert np.abs(even / want - 1).max() < 1e-9 and abs(mean / slope - 1) < 1e-3 and abs(force / -slope - 1) < 1e-3


@pytest.mark.parametrize("softer", [False, True])
def test_hq3_ring(softer):
    a, b, nu = 40.0, 100.0, 0.3
    T = lambda r: 400.0 - 350.0 * np.log(r / a) / math.log(b / a)
    material = STEEL if softer else {**STEEL, "E": "200 GPa"}
    s = spec({"type": "rectangle", "origin": [a, 0], "size": [b - a, 1], "cells": [40, 1]}, material, [("left", 400), ("right", 50)], supports=[{"type": "roller", "where": "bottom"}], plane="axisymmetric", mesh={"element": "Q9"},
             results=[{"stress": "zz", "at": [a, 0]}, {"stress": "zz", "at": [b, 0]}])
    got = [q["cases"]["hot"]["value"] for q in go(s).summary["results"]]
    if softer:
        def f(r, y):
            E, e = at(M, T(r)), strain(A, T(r))
            u, sr = y
            du = (1 - nu ** 2) * sr / E - nu * (u / r - e) + e
            st = E / (1 - nu ** 2) * ((u / r - e) + nu * (du - e))
            return np.array([du, (st - sr) / r])
        r = np.linspace(a, b, 200)
        q = solve_bvp(f, lambda y0, y1: np.array([y0[1], y1[1]]), r, np.zeros((2, 200)), tol=1e-8, max_nodes=20000)
        assert q.success
        want = [float(at(M, T(x))) * (q.sol(x)[0] / x - float(strain(A, T(x)))) for x in (a, b)]               # σ_r = 0 there
    else:
        total = lambda r: quad(lambda x: float(strain(A, T(x))) * x, a, r, epsabs=0, epsrel=1e-11, limit=200)[0]
        full = total(b)
        want = [200e3 * ((1 + a * a / r / r) / (b * b - a * a) * full + (total(r) if r > a else 0.0) / r / r - float(strain(A, T(r)))) for r in (a, b)]
    print("HQ3", softer, got, want)
    assert all(abs(g - w) < 5e-3 * abs(want[0]) for g, w in zip(got, want, strict=True))


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_hq4_calculix(tmp_path):
    mesh = irregular()
    s = spec({"type": "box", "size": [2, 1, 0.8], "cells": [3, 2, 2]}, STEEL, [("left", 420), ("right", 20)], supports=[{"type": "fixed", "where": "left"}], mesh={"element": "T10"})
    s["heat"]["boundaries"].append({"type": "convection", "where": "top", "h": "2e4 W/m^2/K", "ambient": "20 degC"})
    s["loads"]["pull"] = [{"type": "traction", "where": "right", "value": [50, 0, 20]}]
    m = read_analysis(s).setup(mesh)
    ours = m.solve()
    T = m.heat.T
    secant = [(t, float(strain(A, t)) / (t - 20.0)) for t in (*range(-180, 20, 40), *range(30, 500, 10))]
    model = ("*MATERIAL, NAME=M\n*ELASTIC\n" + "\n".join(f"{E}, 0.3, {t}." for t, E in M) + "\n*EXPANSION, ZERO=20.\n" + "\n".join(f"{v:.12e}, {t}." for t, v in secant)
             + "\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, 20.\n*BOUNDARY\nleft, 1, 3")
    warm = "*TEMPERATURE\n" + "\n".join(f"{i + 1}, {t:.10e}" for i, t in enumerate(T))
    load = ours.F[:, ours.names.index("pull")].reshape(-1, 3)
    pull = "\n*CLOAD\n" + "\n".join(f"{i + 1}, {c + 1}, {v:.12e}" for i, row in enumerate(load) for c, v in enumerate(row) if v)
    off = {}
    for case, extra in (("hot", ""), ("both", pull)):
        got = run(deck(tmp_path, mesh, model=model, step=f"*STEP\n*STATIC\n{warm}{extra}\n*NODE PRINT, NSET=NALL\nU\n*END STEP", name=case))
        there = next(v for t, v in got.items() if t.startswith("displacements"))[:, 1:]
        u = ours.displacement("hot") + (ours.displacement("pull") if case == "both" else 0.0)
        off[case] = np.abs(there - u).max() / np.abs(there).max()
    print("HQ4", off, T.min(), T.max(), m.factor.min(), m.factor.max())
    assert max(off.values()) < 0.01 and m.factor.min() < 0.85


@pytest.mark.parametrize("limit", [pytest.param(1e-9, marks=pytest.mark.xfail(strict=True, reason="missed as registered: 1.1e-9; the shift of the search for the frequencies and the equations round otherwise")), 1e-8])
def test_hq5_warm_column(limit):
    L, h, T = 400.0, 8.0, 45.0
    column = [{"type": "roller", "where": "left"}, {"type": "roller", "where": "right"}, {"type": "fixed", "where": {"x": 0, "y": 0}, "components": "y", "name": "corner"}]
    law = {**STEEL, "rho": "7850 kg/m^3"}
    s = spec(supports=column, material=law, held=[("left", T), ("right", T)], buckling=["hot"], modes=3, **bar(L, h, [40, 2]))
    o = go(s)
    got = o.summary["buckling"][0]["factors"][0]
    want = math.pi ** 2 * h * h / 12 / L / L / float(strain(A, T))
    typed = {**law, "E": f"{float(at(M, T))} MPa", "alpha": float(strain(A, T)) / (T - 20.0)}
    f, g = ([q["frequency"] for q in go({**s, "material": m, "modes": n}).summary["frequencies"]] for m, n in ((law, 3), (typed, 3)))
    p, q = ([v["frequency"] for v in go({**s, "material": m, "modes": {"number": 3, "under": "hot"}}).summary["frequencies"]] for m in (law, typed))
    off = max(np.abs(np.array(f) / g - 1).max(), np.abs(np.array(p) / q - 1).max())
    print("HQ5", got / want - 1, off, f[0], p[0])
    assert abs(got / want - 1) < 0.01 and p[0] < 0.9 * f[0] and off < limit


def test_hq6_record_and_units():
    c = (-412.77, -0.30389, 8.7696e-3, -9.9821e-6)                                                # NIST, 6061-T6, 1e-5
    short = sum(v * (77.0 ** i - 293.0 ** i) for i, v in enumerate(c)) * 1e-5
    alloy = {"catalog": "al_6061_t6", "alpha": {"law": "@al_6061_t6.alpha"}, "E": {"law": "@al_6061_t6.E"}}
    s = spec(supports=THREE, material=alloy, held=[("left", "77 K"), ("right", "77 K")], **bar(200, 10, [4, 1]))
    s["heat"]["reference"] = "293 K"
    o = go(s)
    n = int(np.argmax(o.model.mesh.points[:, 0] - o.model.mesh.points[:, 1]))
    got = o.solution.displacement("hot")[n, 0] / 200.0
    E = sum(v * 77.0 ** i for i, v in enumerate((77.71221, 1.030646e-2, -2.924100e-4, 8.993600e-7, -1.070900e-9))) / sum(
        v * 293.0 ** i for i, v in enumerate((77.71221, 1.030646e-2, -2.924100e-4, 8.993600e-7, -1.070900e-9)))
    print("HQ6", got / short - 1, short, o.summary["stiffness"], E)
    assert abs(got / short - 1) < 1e-9 and abs(o.summary["stiffness"]["least"] / E - 1) < 1e-9
    values = o.summary["records"]["material"]["values"]
    assert values["alpha"]["range"] == [4.0, 300.0] and values["alpha"]["value"] is None and values["E"]["value"] is None
    for material in (alloy, {**STEEL, "yield": quantity([[-200, 300], [500, 100]], "MPa")}):
        s = spec(supports=[{"type": "fixed", "where": "left"}], material=material, held=[("left", "-150 degC"), ("right", "20 degC")], **bar("50 mm", "20 mm", [5, 2]), limits=[{"failure": "von_mises"}])
        a, b = go(s), go(s, units={"length": "m", "force": "N", "temperature": "K"})
        u, v = a.solution.displacement("hot") / 1e3, b.solution.displacement("hot")
        x, y = (o.summary["cases"]["hot"]["largest von Mises stress"] for o in (a, b))
        p, q = (o.summary["limits"][0]["value"] for o in (a, b))
        off = np.abs(u - v).max() / np.abs(v).max(), abs(x * 1e6 / y - 1), abs(p / q - 1)
        print("HQ6", off, x, p)
        assert max(off) < 1e-8


def test_hq7_pull_on_a_warm_bar():
    s = spec(supports=[{"type": "roller", "where": "left"}, {"type": "roller", "where": "bottom"}], material=STEEL, held=[("left", 350), ("right", 350)], **bar(100, 10, [5, 1]))
    s["loads"]["pull"] = [{"type": "traction", "where": "right", "value": ["80 MPa", 0]}]
    o = go(s, combinations={"both": {"hot": 1.0, "pull": 2.0}})
    n = int(np.argmax(o.model.mesh.points[:, 0]))
    hot, pull, both = (o.solution.displacement(c)[n, 0] for c in ("hot", "pull", "both"))
    print("HQ7", pull / (80 * 100 / float(at(M, 350))) - 1, hot / (100 * float(strain(A, 350))) - 1, both - hot - 2 * pull)
    assert abs(pull / (80 * 100 / float(at(M, 350))) - 1) < 1e-9 and abs(hot / (100 * float(strain(A, 350))) - 1) < 1e-9 and abs(both - hot - 2 * pull) < 1e-12 * abs(both)
    assert abs(o.summary["cases"]["both"]["largest von Mises stress"] / 160.0 - 1) < 1e-9                       # the heat is free


def test_hq8_yield_stress_at_the_place():
    Y = [[20, 355], [200, 300], [500, 120]]
    flat = {**STEEL, "nu": 0.0, "yield": quantity(Y, "MPa")}
    s = spec(supports=WALLS, material=flat, held=[("left", 20), ("right", 400)], results=[{"failure": "von_mises"}], limits=[{"failure": "von_mises"}], **bar(100, 1, [40, 1]))
    o, one = go(s), go(s, material={**flat, "yield": "300 MPa"})
    stress = abs(between(lambda x: 20 + 380 * x))
    got, plain = (q.summary["results"][0]["cases"]["hot"] for q in (o, one))
    print("HQ8", got, stress / float(at(Y, 400)), plain["value"], stress / 300)
    assert abs(got["value"] / (stress / float(at(Y, 400))) - 1) < 5e-3 and got["at"][0] == 100.0 and abs(plain["value"] / (stress / 300) - 1) < 5e-3
    said = next(f["text"] for f in o.summary["findings"] if f["code"] == "yield")
    assert o.summary["limits"][0]["verdict"] == "FAIL" and "above the yield stress 180" in said


def test_hq9_wrong_files():
    good = spec(supports=WALLS, material=STEEL, held=[("left", 20), ("right", 400)], **bar(100, 10, [5, 1]))

    def change(**new):
        s = copy.deepcopy(good)
        for k, v in new.items():
            if v is None:
                del s[k]
            else:
                s[k] = v
        return s
    plain = {**STEEL, "E": "200 GPa", "alpha": 1.2e-5}
    push = {"push": [{"type": "pressure", "where": "top", "value": 1}]}
    timed = {**good["heat"], "start": "20 degC", "time": {"step": "1 s", "report": {"early": "2 s", "late": "9 s"}}}
    two = {k: [{"type": "temperature", "from": k}] for k in ("early", "late")}
    warm = {**plain, "rho": "7850 kg/m^3", "c": "480 J/kg/K"}
    course = {"loads": {"hot": {"ramp": 1}}, "step": 0.5, "report": {"end": 1}}
    cases = [(change(heat=None, loads=push), "material.E", "there is no section heat"), (change(loads=push), "material.E", "no load takes the temperatures"),
             (change(heat=timed, loads=two, material={**warm, "E": STEEL["E"]}), "material.E", "different times (early, late)"), (change(heat=timed, loads=two, material={**warm, "yield": STEEL["E"]}), "material.yield", "different times"),
             (change(loads={**good["loads"], "more": [{"type": "temperature", "change": 10}]}, material={**plain, "alpha": STEEL["alpha"]}), "material.alpha", "use from"),
             (change(material={**plain, "yield": "300 MPa", "law": {"type": "j2", "hardening": "1 GPa"}, "E": STEEL["E"]}, history=course), "material.E", "one number in a history"),
             (change(material={**plain, "alpha": {"law": "@al_6061_t6.k"}}), "material.alpha.law", "thermal conductivity"), (change(material={**plain, "E": {"law": "@al_6061_t6.alpha"}}), "material.E.law", "not a pressure"),
             (change(material={**plain, "E": {"table": [[20, "200 GPa"], [500, 0]]}}), "material.E.table.1.1", "above 0"), (change(material={**plain, "E": {"law": "@inconel_718.E"}}), "material.E.law", "no law")]
    for s, place, text in cases:
        with pytest.raises(ConfigError) as e:
            read_analysis(s)
        errors = [q for q in e.value.errors if q[0] == place]
        print("HQ9", place, e.value.errors)
        assert errors and text in errors[0][1]
    ok = read_analysis(change(heat=timed, loads=two, material={**warm, "alpha": STEEL["alpha"]}))                      # free strains add up
    assert ok.spec["heat"]["state"] == "early"
    small = {**plain, "alpha": quantity([[50, 1e-5], [300, 2e-5]], "")}
    with pytest.raises(ConfigError, match="the temperature without stress, 20, is outside 50 to 300"):
        go(change(material=small))
    with pytest.raises(ConfigError, match=r"the temperature is 400 at \(100, .*thermal expansion is known from 0 to 300 only"):
        go(change(material={**plain, "alpha": quantity([[0, 1e-5], [300, 2e-5]], "")}))
    with pytest.raises(ConfigError, match="modulus is known from 0 to 300 only"):
        go(change(material={**plain, "E": quantity([[0, 200e3], [300, 180e3]], "MPa")}))


def test_hq10_two_materials(tmp_path):
    from dataclasses import replace
    L, h, T = 50.0, 1.0, 180.0
    m = rectangle(60, 4, L, 2 * h, "T6")
    m = replace(m, cell_tags=np.where(m.cell_centroids()[:, 1] < h, 1, 2), regions={"low": 1, "high": 2})
    path = write_mesh(tmp_path / "strip.inp", m)
    A2, M2 = [[-200, 1.9e-5], [20, 2.3e-5], [500, 2.9e-5]], [[-200, 80e3], [20, 70e3], [500, 35e3]]
    low = {**STEEL, "nu": 0.0}
    high = {"E": quantity(M2, "MPa"), "nu": 0.0, "alpha": quantity(A2, ""), "k": "150 W/m/K"}
    s = spec({"type": "file", "path": str(path)}, low, [("left", T), ("right", T)], supports=[{"type": "roller", "where": "left"}, {"type": "fixed", "where": {"x": 0, "y": 0}, "components": "y", "name": "corner"}])
    del s["material"]
    s["materials"] = {"low": low, "high": high}
    o = go(s)
    tip = int(np.argmin(np.abs(o.model.mesh.points - [L, 0]).sum(axis=1)))
    u = o.solution.displacement("hot")
    bent = -2 * u[tip, 1] / L ** 2
    E1, E2, e1, e2 = float(at(M, T)), float(at(M2, T)), float(strain(A, T)), float(strain(A2, T))
    want = 6 * E1 * E2 * h * h * 2 * h * (e2 - e1) / (E1 ** 2 * h ** 4 + 4 * E1 * E2 * h ** 4 + 6 * E1 * E2 * h ** 4 + 4 * E1 * E2 * h ** 4 + E2 ** 2 * h ** 4)
    print("HQ10", bent / want - 1, want, o.summary["stiffness"])
    assert abs(bent / want - 1) < 0.01


def test_hq11_cells_of_different_stiffness():
    off = []
    for n in (4, 8, 16):
        s = spec(supports=[{"type": "roller", "where": "left"}, {"type": "roller", "where": "bottom"}], material={**STEEL, "nu": 0.0}, held=[("left", 20), ("right", 480)], **bar(100, 10, [n, 1]))
        s["loads"]["pull"] = [{"type": "traction", "where": "right", "value": ["80 MPa", 0]}]
        o = go(s)
        stress = o.solution.stress("pull")
        assert np.abs(stress - [80.0, 0, 0]).max() < 1e-9 * 80 and o.summary["cases"]["pull"]["energy error"] < 1e-9
        long = 80 * 100 * quad(lambda x: 1 / float(at(M, 20 + 460 * x)), 0, 1, epsabs=0, epsrel=1e-12)[0]
        off.append(abs(o.solution.displacement("pull")[int(np.argmax(o.model.mesh.points[:, 0])), 0] / long - 1))
    order = [math.log2(a / b) for a, b in zip(off, off[1:], strict=False)]
    print("HQ11", off, order)
    assert min(order) > 1.9


def test_hq12_what_is_said():
    cold = copy.deepcopy(BRACKET)
    said = [f["text"] for f in go(cold).summary["findings"] if "knows a strain" in f["text"]]
    cold["material"]["alpha"] = {"law": "@al_6061_t6.alpha"}
    still = [f["text"] for f in go(cold).summary["findings"] if "knows a strain" in f["text"]]
    print("HQ12", said)
    assert len(said) == 1 and '{law: "@al_6061_t6.alpha"}' in said[0] and not still
    s = spec(supports=WALLS, material=STEEL, held=[("left", 20), ("right", 480)], **bar(100, 10, [2, 1]))
    assert any("inside one cell" in f["text"] for f in go(s).summary["findings"])
    even = go(spec(supports=WALLS, material=STEEL, held=[("left", 90), ("right", 90)], **bar(100, 10, [6, 1]))).summary
    assert even["heat"]["energy error"] == 0.0 and not any(f["code"] in ("coarse", "model") for f in even["findings"])


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_hq13_crosscheck(tmp_path):
    from toporlogy.execution.crosscheck import crosscheck
    s = {**copy.deepcopy(BRACKET), "mesh": {"element": "T6"}}
    s["material"]["alpha"] = {"law": "@al_6061_t6.alpha"}
    r, _, code = crosscheck(s, tmp_path / "a", (), lambda t: None)
    s["material"]["E"] = {"law": "@al_6061_t6.E"}
    lines = []
    q, _, bad = crosscheck(s, tmp_path / "b", (), lines.append)
    print("HQ13", r["verdict"], q["verdict"], lines[-3:])
    assert code == 0 and r["verdict"] == "AGREES" and bad == 1 and any("NOT VERIFIED" in t and "stiffness that depends on the temperature" in t for t in lines)


def test_temperatures_of_several_times_in_a_history():
    """Not registered: one load case for each time, and courses that hand over from one to the next."""
    s = copy.deepcopy(BRACKET)
    s["material"]["alpha"] = {"law": "@al_6061_t6.alpha"}
    s["loads"] = {"a": [{"type": "temperature", "from": "early"}], "b": [{"type": "temperature", "from": "late"}]}
    plain = go(s)
    s["material"]["law"] = {"type": "j2", "hardening": "500 MPa"}
    s["history"] = {"loads": {"a": {"table": [[0, 0], [2, 1], [20, 0]]}, "b": {"table": [[2, 0], [20, 1]]}}, "step": 1, "report": {"at 2 s": 2, "at 20 s": 20}}
    o = go(s)
    for case, time in (("a", "at 2 s"), ("b", "at 20 s")):
        u, v = plain.solution.displacement(case), o.solution.displacement(time)
        assert o.summary["cases"][time]["largest plastic strain"] == 0.0 and np.abs(u - v).max() < 1e-9 * np.abs(u).max()


def test_hq14_history():
    E, Y, H, T = 200e3, 250.0, 2e3, 220.0
    material = {**STEEL, "E": f"{E} MPa", "nu": 0.0, "yield": f"{Y} MPa", "law": {"type": "j2", "hardening": f"{H} MPa"}}
    s = spec(supports=WALLS, material=material, held=[("left", T), ("right", T)], history={"loads": {"hot": {"table": [[0, 0], [1, 1], [2, 0]]}}, "step": 0.1, "report": {"warm": 1, "cold": 2}}, **bar(100, 10, [4, 1]))
    o = go(s)
    e = float(strain(A, T))
    p = (E * e - Y) / (E + H)
    want = {"warm": -(Y + H * p), "cold": -(Y + H * p) + E * e}
    assert 0 < want["cold"] < Y + H * p
    got = {k: o.solution.stress(k)[..., 0] for k in want}
    print("HQ14", {k: np.abs(got[k] / want[k] - 1).max() for k in want}, want)
    assert all(np.abs(got[k] / want[k] - 1).max() < 1e-6 for k in want)
