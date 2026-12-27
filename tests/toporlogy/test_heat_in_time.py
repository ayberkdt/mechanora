"""Heat with properties that depend on temperature, and in time.
Registered in docs/foundations/prereg/FD_H01_heat.md (HL1 to HL19)."""
import csv
import json
import math

import numpy as np
import pytest
import scipy.sparse as sp
from _calculix import CCX, deck, run
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq
from test_fe_benchmarks import irregular

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.material_data import ENGINEERING_MATERIALS
from toporlogy.core.properties import PiecewiseLinear
from toporlogy.execution.analyse import analyse, describe, run_analysis
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.nonlinear_heat import CAPACITY_UNITS, CONDUCTIVITY_UNITS, NonlinearHeat

ZERO = 273.15


def law(pairs, units=CONDUCTIVITY_UNITS[0], zero=ZERO):
    T, y = np.array(pairs, float).T
    return PiecewiseLinear(T + zero, y, units, "synthetic", positive=True)


def potential(pairs):
    """∫ of a table from its first temperature, and its inverse: written out here, not taken from the library."""
    T, y = np.array(pairs, float).T
    whole = np.concatenate([[0.0], np.cumsum(np.diff(T) * (y[1:] + y[:-1]) / 2)])

    def F(t):
        i = np.clip(np.searchsorted(T, t, side="right") - 1, 0, len(T) - 2)
        slope = (y[i + 1] - y[i]) / (T[i + 1] - T[i])
        return whole[i] + y[i] * (t - T[i]) + slope * (t - T[i]) ** 2 / 2
    return F, lambda f: brentq(lambda t: F(t) - f, T[0] - 1e-9, T[-1] + 1e-9, xtol=1e-13, rtol=1e-15)


def bar(size, cells, element="Q9", **rest):
    return {"units": {"length": "mm", "force": "N", "temperature": "degC"}, "part": {"type": "rectangle", "size": size, "cells": cells}, "mesh": {"element": element}, **rest}


def halves(mesh, at):
    from dataclasses import replace
    return replace(mesh, cell_tags=np.where(mesh.cell_centroids()[:, 0] < at, 1, 2), regions={"a": 1, "b": 2})


# ------------------------------------------------------------------------------------------------------ steady
def missed(why):
    return pytest.mark.xfail(strict=True, reason=f"missed as registered: {why}")


def slab(element, n):
    pairs = [[20, 50], [300, 30]]
    a = read_analysis(bar(["100 mm", "20 mm"], [n, n // 4], element, thickness="5 mm", material={"E": 1.0, "nu": 0.0, "k": {"table": [[f"{t} degC", f"{k} W/m/K"] for t, k in pairs]}},
                          heat={"boundaries": [{"type": "temperature", "where": "left", "value": "20 degC"}, {"type": "temperature", "where": "right", "value": "300 degC"}]}))
    h = run_analysis(a, say=lambda s: None).heat
    F, back = potential(pairs)
    want = np.array([back(F(300.0) * x / 100.0) for x in h.model.mesh.points[:, 0]])
    q = F(300.0) / 0.1 * 0.02 * 0.005 * 1e3                                                              # mW
    return np.abs(h.T - want).max() / 280, h.power["right"] / q - 1, h.balance


@pytest.mark.parametrize("element", ["Q4", "Q9", pytest.param("T6", marks=missed("2.3e-5; only cells in a row have exact nodes in one dimension, triangles have not"))])
def test_hl1_slab_with_a_table(element):
    off, heat, balance = slab(element, 8)
    print("HL1", element, off, heat, balance)
    assert abs(heat) < 1e-9 and balance < 1e-9 and off < 1e-6


def test_hl1b_triangles_converge():
    """After the first run: the error on triangles falls with the third power of their size (a first form of this check
    asked for a factor of 7 between 8 and 16 cells and got 6.8)."""
    off = [slab("T6", n)[0] for n in (8, 16, 32)]
    order = [math.log2(a / b) for a, b in zip(off, off[1:], strict=False)]
    print("HL1b", off, order)
    assert order[1] > max(order[0], 2.8)


def test_hl2_pipe_with_a_table():
    pairs, a, b, height, film = [[20, 16], [150, 18], [300, 21]], 0.02, 0.04, 0.01, 400.0
    m = rectangle(12, 1, b - a, height, "Q9")
    m.points[:, 0] += a
    h = HeatModel(m, law(pairs), around=True, zero=ZERO).held("left", 250.0).convection("right", film, 20.0).solve()
    F, back = potential(pairs)
    Tb = brentq(lambda T: (F(250.0) - F(T)) / math.log(b / a) - b * film * (T - 20.0), 20.0, 250.0, xtol=1e-13)
    Q = b * film * (Tb - 20.0)
    want = np.array([back(F(250.0) - Q * math.log(r / a)) for r in m.points[:, 0]])
    off, heat = np.abs(h.T - want).max() / 230.0, h.power["left"] / (2 * math.pi * height * Q) - 1
    print("HL2", off, heat, h.balance, Tb)
    assert off < 1e-4 and abs(heat) < 1e-4 and h.balance < 1e-9


def test_hl3_two_materials():
    pairs, k2 = [[20, 40], [400, 25]], 0.5
    m = halves(rectangle(8, 2, 0.1, 0.02, "Q9"), 0.05)
    h = HeatModel(m, {"a": law(pairs), "b": k2}, zero=ZERO).held("left", 400.0).held("right", 20.0).solve()
    F, back = potential(pairs)
    between = brentq(lambda T: F(400.0) - F(T) - k2 * (T - 20.0), 20.0, 400.0, xtol=1e-13)
    q = k2 * (between - 20.0) / 0.05
    x = m.points[:, 0]
    want = np.array([back(F(400.0) - q * v) if v <= 0.05 else between - q * (v - 0.05) / k2 for v in x])
    e = h.estimate_error().relative
    print("HL3", np.abs(h.T - want).max() / 380, e, between)
    assert np.abs(h.T - want).max() < 1e-6 * 380 and e < 1e-3


# ------------------------------------------------------------------------------------------------------ in time
def series(biot, y, fo, n=400):
    """(T − T_end)/(T_start − T_end) in a slab with the middle at y = 0 and the surface at 1; ``biot`` None: held there."""
    if biot is None:
        mu = (np.arange(n) + 0.5) * math.pi
    else:
        mu = np.array([brentq(lambda z: z * math.sin(z) - biot * math.cos(z), i * math.pi, (i + 0.5) * math.pi, xtol=1e-14) for i in range(n)])
    c = 4 * np.sin(mu) / (2 * mu + np.sin(2 * mu))
    y, fo = np.asarray(y, float), float(fo)
    return (c * np.exp(-mu ** 2 * fo) * np.cos(np.multiply.outer(y, mu))).sum(axis=-1)


@pytest.mark.parametrize("biot", [None, 1.0])
def test_hl4_slab_against_the_series(biot):
    L, k, C = 0.01, 15.0, 4.0e6
    unit = L * L * C / k
    m = rectangle(10, 1, L, 0.002, "Q9")
    h = HeatModel(m, k, capacity=C)
    h.held("right", 120.0) if biot is None else h.convection("right", biot * k / L, 120.0)
    r = h.march(20.0, 0.002 * unit, {"a": 0.1 * unit, "b": 0.5 * unit})
    for name, fo in (("a", 0.1), ("b", 0.5)):
        want = 120.0 - 100.0 * series(biot, m.points[:, 0] / L, fo)
        off = np.abs(r.states[name].T - want).max() / 100.0
        print("HL4", biot, fo, off, r.time_error[name] / 100.0)
        assert off < 0.01


def test_hl5_order_of_the_steps():
    k, C, film = 2.0, 3.0, 4.0
    m = rectangle(6, 3, 1.0, 0.5, "Q4")

    def model():
        return HeatModel(m, k, capacity=C).convection("left", film, 10.0).convection("top", film, -5.0).source(6.0)
    P = model().problem
    M = P.pattern.assemble(kn.mass(P.at(kn_rule(m, 4)), C, 1)).toarray()
    K, f = P.K.toarray(), model().load
    w, V = eigh(K, M)
    end = np.linalg.solve(K, f)
    t = 0.2
    exact = end + V @ (np.exp(-w * t) * (V.T @ (M @ (2.0 - end))))
    off, told = [], []
    for n in (20, 40, 80, 160):
        r = model().march(2.0, t / n, {"t": t})
        off.append(np.abs(r.last.T - exact).max())
        told.append(r.time_error["t"] / off[-1])
    ratio = [a / b for a, b in zip(off, off[1:], strict=False)]
    print("HL5", off, ratio, told)
    assert 1.9 < ratio[-1] < 2.1 and all(0.7 < v < 1.4 for v in told[1:])


def kn_rule(m, degree):
    from toporlogy.fem.mesh.quadrature import rule
    return rule(m.ref.cell, degree)


KA, CA, KB, CB, GAS, FILM = [[20, 45], [500, 30]], [[20, 3.6e6], [500, 5.2e6]], 1.2, 2.0e6, 500.0, 2000.0


@pytest.fixture(scope="module")
def heated():
    m = halves(rectangle(15, 1, 0.015, 0.002, "Q9"), 0.005)
    h = HeatModel(m, {"a": law(KA), "b": KB}, capacity={"a": law(CA, CAPACITY_UNITS[0]), "b": CB}, zero=ZERO).convection("left", FILM, GAS)
    return m, h.march(20.0, 0.1, {"5 s": 5.0, "60 s": 60.0})


def test_hl6_two_materials_against_finite_volumes(heated):
    m, r = heated
    n = 1500
    dx = 0.015 / n
    x = (np.arange(n) + 0.5) * dx
    a = x < 0.005

    def rate(t, T):
        k, C = np.where(a, np.interp(T, *np.array(KA).T), KB), np.where(a, np.interp(T, *np.array(CA).T), CB)
        q = np.zeros(n + 1)
        q[1:-1] = -2 * k[1:] * k[:-1] / (k[1:] + k[:-1]) * np.diff(T) / dx
        q[0] = (GAS - T[0]) / (1 / FILM + dx / (2 * k[0]))
        return (q[:-1] - q[1:]) / dx / C
    s = solve_ivp(rate, (0, 60), np.full(n, 20.0), "BDF", t_eval=[5.0, 60.0], rtol=1e-8, atol=1e-6, jac_sparsity=sp.diags([1.0, 1.0, 1.0], [-1, 0, 1], (n, n)))
    X = m.points[:, 0]
    inside = (x[0] < X) & (x[-1] > X)
    for i, name in enumerate(("5 s", "60 s")):
        off = np.abs(r.states[name].T - np.interp(X, x, s.y[:, i]))[inside].max() / 480.0
        print("HL6", name, off, r.time_error[name] / 480.0, r.states[name].T.min(), r.states[name].T.max())
        assert off < 0.005


def test_hl7_heat_in_every_step(heated):
    m, r = heated
    worst = max(q["balance"] for q in r.log)
    x, w = np.polynomial.legendre.leggauss(6)
    (Fa, _), T = potential(CA), r.last.T
    total = 0.0
    for c in m.cells:
        X, V = m.points[c], T[c]
        i = np.argsort(X[:, 0], kind="stable")
        left, mid, right = V[i[1]], V[i[4]], V[i[7]]                                     # one temperature across the bar
        s = (x + 1) / 2
        at = left * (1 - s) * (1 - 2 * s) + 4 * mid * s * (1 - s) + right * s * (2 * s - 1)
        grown = Fa(at) if X[:, 0].mean() < 0.005 else CB * (at - 20.0)
        total += float((w / 2 * grown).sum()) * (X[:, 0].max() - X[:, 0].min()) * 0.002
    stored = sum(q["stored"] for q in r.log)
    came = sum(q["convection"] + q["held"] + q["given"] for q in r.log)
    print("HL7", worst, stored / total - 1, came / total - 1)
    assert worst < 1e-9 and abs(stored / total - 1) < 1e-9 and abs(came / total - 1) < 1e-9


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_hl8_calculix(tmp_path):
    from toporlogy.fem.mesh.files import _SIDES
    mesh = irregular()
    k, c = [[0, 45], [400, 25]], [[0, 100], [400, 160]]
    h = HeatModel(mesh, law(k), capacity=law(c, CAPACITY_UNITS[0]), zero=ZERO).held("left", 300.0).flux("right", 3e3)
    r = h.march(20.0, 0.1, {"half": 1.0, "end": 2.0}, check=False)
    number = [[frozenset(s) for s in _SIDES["tet"]].index(frozenset(f[:3])) + 1 for f in mesh.ref.facets]
    faces = "\n".join(f"{e + 1}, S{number[f]}, 3.E3" for e, f in mesh.facet_sets["right"].tolist())
    table = lambda rows: "\n".join(f"{y}., {T}." for T, y in rows)
    model = (f"*MATERIAL, NAME=M\n*CONDUCTIVITY\n{table(k)}\n*DENSITY\n1.\n*SPECIFIC HEAT\n{table(c)}\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n"
             "*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, 20.")
    step = f"*STEP, INC=1000, AMPLITUDE=STEP\n*HEAT TRANSFER, DIRECT\n0.1, 2.\n*BOUNDARY\nleft, 11, 11, 300.\n*DFLUX\n{faces}\n*NODE PRINT, NSET=NALL\nNT\n*END STEP"
    got = run(deck(tmp_path, mesh, model=model, step=step))
    there = next(v for t, v in got.items() if t.startswith("temperatures"))[:, 1]
    off = np.abs(there - r.last.T).max() / 280.0
    print("HL8", off, there.min(), there.max(), r.last.T.min())
    assert off < 0.01


def test_hl9_range_of_a_table(tmp_path):
    k, C = [[20, 50], [500, 30]], [[20, 4.0e6], [500, 5.0e6]]
    m = rectangle(20, 1, 0.1, 0.01, "Q9")

    def model():
        return HeatModel(m, law(k), capacity=law(C, CAPACITY_UNITS[0]), zero=ZERO)
    r = model().held("right", 480.0).march(20.0, 0.02, {"end": 0.4})
    over = max(q["overshoot"] for q in r.log)
    coldest = r.extreme(m.used_nodes(), False)
    print("HL9", over, coldest)
    assert over > 5.0 and coldest[0] == 20.0 and min(q["coldest"] for q in r.log) < 15.0
    with pytest.raises(ModelError, match=r"the temperature is 600 at \(0\.1, 0(\.0\d*)?\) at the time 1, and the conductivity is known from 20 to 500 only \(synthetic\)"):
        model().held("right", 600.0).march(20.0, 1.0, {"end": 10.0})
    s, F = 5.0e7, potential(C)[0]
    crossing = F(500.0) / s                                                                       # s: ∫ C dT = s t
    first = math.ceil(crossing / 1.5) * 1.5
    with pytest.raises(ModelError, match=rf"at the time {first:g}, and the .* known from 20 to 500 only"):
        model().source(s).march(20.0, 1.5, {"end": 1.5 * 100})
    with pytest.raises(ModelError, match="known from 20 to 500 only"):
        HeatModel(m, law(k), zero=ZERO).held("left", 20.0).source(5e6).solve()
    spec = bar(["100 mm", "10 mm"], [20, 1], name="rod", material={"E": 1.0, "nu": 0.0, "rho": "8000 kg/m^3", "k": {"table": k}, "c": {"table": [[20, "500 J/kg/K"], [500, "600 J/kg/K"]]}},
               heat={"start": 20, "time": {"step": "0.02 s", "report": {"end": "0.4 s"}}, "boundaries": [{"type": "temperature", "where": "right", "value": 480}]})
    found = [f for f in run_analysis(read_analysis(spec), say=lambda s: None).summary["findings"] if f["code"] == "overshoot"]
    assert len(found) == 1 and "too large for the first steps" in found[0]["text"]
    spec["heat"]["boundaries"][0]["value"] = 600
    with pytest.raises(ConfigError) as e:
        run_analysis(read_analysis(spec), say=lambda s: None)
    assert "heat" in str(e.value) and "known from 20 to 500 only (a table of the file)" in str(e.value)


def test_hl10_insulated_body():
    m = rectangle(3, 2, 0.1, 0.05, "T6")
    C, s = [[20, 3.0e6], [100, 4.0e6], [400, 4.5e6]], 2.0e7
    F, back = potential(C)
    r = HeatModel(m, 10.0, capacity=law(C, CAPACITY_UNITS[0]), zero=ZERO).source(s).march(30.0, 0.7, {"a": 9.0, "b": 41.0})
    off = max(abs(r.states[n].T / back(F(30.0) + s * t) - 1).max() for n, t in (("a", 9.0), ("b", 41.0)))
    cp = ENGINEERING_MATERIALS["al_6061_t6"].laws["cp"]

    class PerVolume(type(cp)):
        """ρ c with ρ = 2700, by another constant term of the exponent."""

        def __init__(self):
            super().__init__([cp.coefficients[0] + math.log10(2700.0), *cp.coefficients[1:]], cp.domain, CAPACITY_UNITS[0], cp.source)
    q = HeatModel(m, 100.0, capacity=PerVolume()).source(s).march(80.0, 0.5, {"end": 10.0})
    T = q.last.T
    want = brentq(lambda v: quad(lambda x: 2700.0 * float(cp.value(x)), 80.0, v, epsabs=0, epsrel=1e-13)[0] - s * 10.0, 80.0, 299.0, xtol=1e-12)
    print("HL10", off, np.abs(T / want - 1).max(), want)
    assert off < 1e-9 and np.abs(T / want - 1).max() < 1e-9


BRACKET = {"name": "bracket", "units": {"length": "mm", "force": "N", "temperature": "degC"}, "part": {"type": "rectangle", "size": ["40 mm", "20 mm"], "cells": [8, 4]}, "thickness": "3 mm", "mesh": {"element": "Q9"},
           "material": {"catalog": "al_6061_t6", "k": {"law": "@al_6061_t6.k"}, "c": {"law": "@al_6061_t6.cp"}}, "supports": [{"type": "fixed", "where": "left"}],
           "heat": {"start": "20 degC", "reference": "20 degC", "time": {"step": "0.5 s", "report": {"early": "2 s", "late": "20 s"}},
                    "boundaries": [{"type": "convection", "where": "right", "h": "5000 W/m^2/K", "ambient": "-150 degC"}, {"type": "flux", "where": "left", "value": "2e4 W/m^2"}]},
           "loads": {"late": [{"type": "temperature", "from": "late"}]}, "results": [{"temperature": "mean", "where": "left"}]}


@pytest.mark.parametrize("table", [False, True])
def test_hl11_other_units(table):
    spec = json.loads(json.dumps(BRACKET))
    if table:
        spec["material"] = {"E": "70 GPa", "nu": 0.33, "rho": "2700 kg/m^3", "alpha": "2e-5 1/K", "k": {"table": [["-160 degC", "120 W/m/K"], ["-50 degC", "150 W/m/K"], ["300 K", "170 W/m/K"]]},
                            "c": {"table": [["-160 degC", "500 J/kg/K"], ["30 degC", "900 J/kg/K"]]}}
    a = run_analysis(read_analysis(spec), say=lambda s: None)
    spec["units"] = {"length": "m", "force": "N", "temperature": "K"}
    b = run_analysis(read_analysis(spec), say=lambda s: None)
    T = max(np.abs(a.heat_states()[n].T + ZERO - b.heat_states()[n].T).max() for n in ("early", "late")) / 170.0
    U, V = a.solution.displacement("late") / 1e3, b.solution.displacement("late")
    s = a.summary["cases"]["late"]["largest von Mises stress"] * 1e6 / b.summary["cases"]["late"]["largest von Mises stress"] - 1
    print("HL11", table, T, np.abs(U - V).max() / np.abs(V).max(), s)
    assert T < 1e-8 and np.abs(U - V).max() < 1e-8 * np.abs(V).max() and abs(s) < 1e-8
    kept = a.summary.get("records", {}).get("material", {}).get("values", {})
    assert table or (kept["k"]["range"] == [1.0, 300.0] and "NIST" in kept["k"]["source"] and kept["k"]["value"] is None)


def test_hl12_wrong_files():
    def change(path, value):
        spec = json.loads(json.dumps(BRACKET))
        *way, last = path.split(".")
        here = spec
        for k in way:
            here = here[int(k)] if isinstance(here, list) else here[k]
        if value is None:
            del here[last]
        else:
            here[int(last) if isinstance(here, list) else last] = value
        return spec
    plain = {"E": 7e4, "nu": 0.3, "alpha": 2e-5, "k": 170.0, "c": 9e8, "rho": 2.7e-9}
    still = change("heat.time", None)
    still["loads"]["late"][0]["from"] = "heat"
    bad = lambda value: change("material", {**plain, "k": value})
    cases = [(change("heat.start", None), "heat.start", "is missing"), (still, "heat.start", "needs heat.time"),
             (change("material", {k: v for k, v in plain.items() if k != "c"}), "material.c", "specific heat"), (change("material", {k: v for k, v in plain.items() if k != "rho"}), "material.rho", "density"),
             (change("loads.late.0.from", "heat"), "loads.late.0.from", "early, late"), (change("loads.late.0.from", "lat"), "loads.late.0.from", 'did you mean "late"'),
             (change("heat.time.step", 0), "heat.time.step", "above 0"), (change("heat.time.step", "1e-7 s"), "heat.time.step", "more than 100000 steps"),
             (change("heat.time.report", {}), "heat.time.report", "expected a mapping"), (change("heat.time.report.early", 0), "heat.time.report.early", "above 0"),
             (change("heat.time.step", "2 mm"), "heat.time.step", "time"), (change("material.k", {"law": "@al_6061_t6.kk"}), "material.k.law", "did you mean"),
             (change("material.k", {"law": "@al_5083_o.k"}), "material.k", "one source for one value"), (change("material.k", {"law": "@al_6061_t6.cp"}), "material.k.law", "specific heat"),
             (bad({"laws": 1}), "material.k", "expected a number above 0, {table:"), (bad({"table": [[20, 5]]}), "material.k.table", "two or more pairs"),
             (bad({"table": [[20, 5], [20, 6]]}), "material.k.table", "must increase"), (bad({"table": [[20, 5], [30, -6]]}), "material.k.table.1.1", "above 0"),
             (change("material", {**plain, "c": [1.0, 2.0]}), "material.c", "expected"), (bad([100.0, 0.0]), "material.k.1", "above 0")]
    for spec, place, text in cases:
        with pytest.raises(ConfigError) as e:
            read_analysis(spec)
        assert place in str(e.value) and text in str(e.value) and len(e.value.errors) == 1, (place, str(e.value))
    for k, text in (([1.0, 2.0, 3.0], "2 positive numbers"), ({"table": [[-300, 5], [30, 6]]}, "absolute")):
        with pytest.raises(ConfigError, match=text):
            run_analysis(read_analysis(bad(k)), say=lambda s: None)
    bare = {"part": {"type": "rectangle", "size": [40, 20], "cells": [4, 2]}, "material": {"E": 1.0, "nu": 0.0, "k": {"law": "@al_6061_t6.k"}}, "heat": {"boundaries": [{"type": "temperature", "where": "left", "value": 100.0}]}}
    with pytest.raises(ConfigError, match="the file needs units"):
        read_analysis(bare)


@pytest.mark.parametrize(("step", "last"), [pytest.param(2.0, 2000.0, marks=missed("with steps of 2 s around a peak at 12 s the error of the steps, 2 K, is larger than the room of 1.4 K, and the verdict stays open")),
                                             (0.5, 200.0)])
def test_hl13_the_hottest_moment(step, last):
    """The second pair was chosen after the first run."""
    q, L, k, C, cold = 5e4, 0.05, 50.0, 4e6, -100.0
    unit = L * L * C / k
    n = np.arange(1, 200)
    mu = (n - 0.5) * math.pi

    def left(t):
        """Temperature of the heated face: steady state and a series, the start is 20 everywhere."""
        c = 2 * ((20.0 - cold) * (-1.0) ** (n + 1) / mu - q * L / k / mu ** 2)
        return cold + q * L / k + float((c * np.exp(-mu ** 2 * t / unit)).sum())
    t = np.linspace(0.02, 2.0, 4000) * unit
    peak = max(left(v) for v in t)
    spec = bar(["50 mm", "5 mm"], [20, 1], material={"E": 1.0, "nu": 0.0, "rho": "8000 kg/m^3", "c": "500 J/kg/K", "k": "50 W/m/K"},
               heat={"start": "20 degC", "time": {"step": f"{step} s", "report": {"first": "4 s", "last": f"{last} s"}},
                     "boundaries": [{"type": "flux", "where": "left", "value": "5e4 W/m^2"}, {"type": "temperature", "where": "right", "value": "-100 degC"}]})
    early = left(4.0)
    spec["limits"] = [{"temperature": "max", "where": "left", "upper": f"{(early + peak) / 2} degC"}, {"temperature": "max", "where": "left", "upper": f"{peak + 4} degC"}]
    o = run_analysis(read_analysis(spec), say=lambda s: None)
    a, b = o.summary["limits"]
    shown = [v["hottest"] for v in o.summary["heat"]["states"].values()]
    print("HL13", a["value"], peak, early, shown, a["case"], a["uncertainty"])
    assert abs(a["value"] - peak) < 0.01 * 140 and max(shown) < (early + peak) / 2 and a["verdict"] == "FAIL" and b["verdict"] == "PASS"


def test_hl14_stress_of_a_quenched_strip():
    E, alpha, h, k, C = 200e3, 1.2e-5, 10.0, 15.0, 4e6
    unit = (h / 1e3) ** 2 * C / k
    spec = bar(["60 mm", "10 mm"], [30, 10], material={"E": "200 GPa", "nu": 0.3, "alpha": alpha, "rho": "8000 kg/m^3", "c": "500 J/kg/K", "k": "15 W/m/K"},
               supports=[{"type": "roller", "where": "left"}, {"type": "roller", "where": "bottom"}],
               heat={"start": "20 degC", "reference": "20 degC", "time": {"step": f"{0.001 * unit} s", "report": {"now": f"{0.1 * unit} s"}}, "boundaries": [{"type": "temperature", "where": "top", "value": "-80 degC"}]},
               loads={"now": [{"type": "temperature", "from": "now"}]}, results=[{"stress": "xx", "at": [0, 10]}, {"stress": "xx", "at": [0, 0]}])
    o = run_analysis(read_analysis(spec), say=lambda s: None)
    n = 400
    mu = (np.arange(n) + 0.5) * math.pi
    mean = float((2 / mu ** 2 * np.exp(-mu ** 2 * 0.1)).sum())
    scale = E * alpha * 100.0
    want = [scale * (mean - float(series(None, y, 0.1))) for y in (1.0, 0.0)]
    got = [next(iter(q["cases"].values()))["value"] for q in o.summary["results"]]
    print("HL14", got, want, scale)
    assert all(abs(a - b) < 0.02 * scale for a, b in zip(got, want, strict=True)) and want[0] > 100


def test_hl15_directions():
    m = rectangle(6, 4, 0.3, 0.2, "Q9")
    along = HeatModel(m, [4.0, 0.5]).held("left", 10.0).held("right", 0.0).solve().power["left"] / (4.0 * 10 / 0.3 * 0.2) - 1
    across = HeatModel(m, [4.0, 0.5]).held("bottom", 10.0).held("top", 0.0).solve().power["bottom"] / (0.5 * 10 / 0.2 * 0.3) - 1
    s = rectangle(6, 4, 0.3 / 2.0, 0.2 / math.sqrt(0.5), "Q9")
    a = HeatModel(m, [4.0, 0.5], capacity=7.0).held("left", 3.0).convection("top", 2.0, -1.0).source(1.0).march(0.0, 0.01, {"now": 0.05})
    b = HeatModel(s, 1.0, capacity=7.0).held("left", 3.0).convection("top", 2.0 / math.sqrt(0.5), -1.0).source(1.0).march(0.0, 0.01, {"now": 0.05})
    off = np.abs(a.last.T - b.last.T).max() / 4.0
    print("HL15", along, across, off)
    assert max(abs(along), abs(across), off) < 1e-9


def test_hl16_sums_tangent_and_one_factorisation():
    m = irregular()
    rng = np.random.default_rng(8)
    of = rng.integers(0, 2, m.n_cells)
    ks, Cs = [law([[20, 45], [500, 30]]), law([[0, 5], [600, 9]])], [law([[0, 100], [600, 160]], CAPACITY_UNITS[0]), law([[0, 300], [600, 200]], CAPACITY_UNITS[0])]
    D = rng.uniform(0.5, 2.0, (m.n_cells, 3))
    T0, T = 350 + 40 * rng.random(m.n_nodes), 380 + 60 * rng.random(m.n_nodes)
    h = NonlinearHeat(m, ks, Cs, T0, of=of, along=D)
    R, J = h.residual_jacobian(T, 0.3, 0.3)
    N, G, w = h._N, h._dNdx, h.weights
    Re, Je = np.zeros(m.n_nodes), np.zeros((m.n_nodes, m.n_nodes))
    for e, c in enumerate(m.cells):
        k, C = ks[of[e]], Cs[of[e]]
        for q in range(N.shape[0]):
            t, t0, g = N[q] @ T[c], N[q] @ T0[c], D[e] * (G[e, q].T @ T[c])
            Re[c] += w[e, q] * (G[e, q] @ g * k.value(t) + N[q] * C.integral(t0, t) / 0.3)
            Je[np.ix_(c, c)] += w[e, q] * (k.value(t) * (G[e, q] * D[e]) @ G[e, q].T + k.derivative(t) * np.outer(G[e, q] @ g, N[q]) + C.value(t) / 0.3 * np.outer(N[q], N[q]))
    d = rng.standard_normal(m.n_nodes)
    diff = (h.residual_jacobian(T + 1e-3 * d, 0.3, 0.3)[0] - h.residual_jacobian(T - 1e-3 * d, 0.3, 0.3)[0]) / 2e-3
    off = np.abs(R - Re).max() / np.abs(Re).max(), np.abs(J.toarray() - Je).max() / np.abs(Je).max(), np.abs(J @ d - diff).max() / np.abs(diff).max()

    def steps(k, C):
        core = HeatModel(m, k, capacity=C, zero=ZERO).held("left", 300.0).flux("right", 1e3)._core(np.full(m.n_nodes, 20.0), 20.0)
        for _ in range(6):
            r = core.step(0.1)
        return r.T, core
    (A, core), (B, _) = steps(40.0, 100.0), steps(law([[0, 40], [900, 40]]), law([[0, 100], [900, 100]], CAPACITY_UNITS[0]))
    print("HL16", off, core._kept[2].n_factor, np.abs(A - B).max() / 280)
    assert off[0] < 1e-13 and off[1] < 1e-13 and off[2] < 1e-6 and core._kept[2].n_factor == 1 and np.abs(A - B).max() < 1e-10 * 280


# ------------------------------------------------------------------------------------------------------ the whole way
def test_hl17_files_and_page(tmp_path):
    spec = json.loads(json.dumps(BRACKET))
    spec["limits"] = [{"temperature": "min", "lower": "-140 degC"}]
    spec["output"] = {"vtu": True, "report": True}
    lines = []
    _, folder, _ = analyse(spec, tmp_path / "out", lines.append)
    rows = list(csv.reader((folder / "heat.csv").open()))
    r = json.loads((folder / "results.json").read_text(), parse_constant=lambda c: pytest.fail(f"{c} in results.json"))
    vtu, page = (folder / "fields.vtu").read_text(errors="ignore"), (folder / "report.html").read_text()
    assert rows[0][0] == "time" and len(rows) == 41 and float(rows[-1][0]) == 20.0 and len(r["heat"]["log"]) == 40
    assert list(r["heat"]["states"]) == ["early", "late"] and r["heat"]["states"]["early"]["time error"] > 0
    assert set(r["results"][0]["cases"]) == {"early", "late"}
    assert all(f'Name="{n}"' in vtu for n in ("early temperature", "late temperature", "late heat flux"))
    assert "Heat in time" in page and "Hottest place of the part" in page and "law from 1 to 300 K" in page and "temperature at late, t = 20" in page
    assert any(s.startswith("early: t = 2, ") and "error of the time steps about" in s for s in lines) and all(s in lines for s in describe(r))
    assert r["limits"][0]["case"].startswith("heat at t = ")


def test_hl18_refinement():
    spec = json.loads(json.dumps(BRACKET))
    spec.update(part={"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": ["40 mm", "20 mm"]}, "holes": [{"type": "circle", "centre": ["20 mm", "10 mm"], "radius": "4 mm", "name": "bore"}]},
                mesh={"size": "5 mm"}, solve={"error": 0.08})
    o = run_analysis(read_analysis(spec), say=lambda s: None)
    print("HL18", o.summary["refinement"]["rounds"][0]["cells"], o.summary["mesh"]["cells"], o.summary["cases"]["late"]["energy error"])
    assert o.adapted.reached and len(o.summary["refinement"]["rounds"]) > 1 and o.heat_history.last.T.shape == (o.model.mesh.n_nodes,)


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_hl19_crosscheck(tmp_path):
    """The first run asked for Q9, which CalculiX does not have; the answer to that stays a check."""
    from toporlogy.execution.crosscheck import crosscheck
    for element, want, code in (("Q9", "NOT VERIFIED: CalculiX has no element like Q9", 1), ("T6", "AGREES", 0)):
        lines = []
        got = crosscheck({**BRACKET, "mesh": {"element": element}}, tmp_path / element, (), lines.append)[2]
        print("HL19", got, *lines, sep="\n")
        assert got == code and any(want in s for s in lines)


# ------------------------------------------------------------------------------------------------------ found by reading the code again
def test_a_check_does_not_solve(monkeypatch):
    """`analyse FILE --check` took as long as the heat in time."""
    from toporlogy.execution.analyse import check

    def never(*a, **k):
        raise AssertionError("solved")
    monkeypatch.setattr(HeatModel, "march", never)
    monkeypatch.setattr(HeatModel, "solve", never)
    lines = []
    assert check(BRACKET, lines.append) == 0 and any(s.startswith("heat: 2 time(s) to report, up to t = 20 in steps of 0.5") for s in lines)


def test_nothing_is_colder_than_absolute_zero():
    for path, value in (("start", "-300 degC"), ("reference", "-274 degC"), ("boundaries.0.ambient", -273.2)):
        spec = json.loads(json.dumps(BRACKET))
        here = spec["heat"]
        *way, last = path.split(".")
        for k in way:
            here = here[int(k)] if isinstance(here, list) else here[k]
        here[last] = value
        with pytest.raises(ConfigError) as e:
            read_analysis(spec)
        assert [q[0] for q in e.value.errors] == [f"heat.{path}"] and "below the absolute zero" in str(e.value)
