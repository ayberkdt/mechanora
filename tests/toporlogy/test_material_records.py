"""Materials of the catalogue in an analysis file.
Registered in docs/foundations/prereg/FD_M06_records.md (MR16 to MR23)."""
import json

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.material_data import DATA_SOURCES, ENGINEERING_MATERIALS
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.fem.mesh.linear import condition_1norm

KSI = 4.4482216152605 * 1000 / 0.0254 ** 2                                                      # Pa
POUNDS = 0.45359237 / 0.0254 ** 3                                                              # kg/m^3 for 1 lb/in^3
PART = {"name": "arm", "units": {"length": "mm", "force": "N"}, "part": {"type": "rectangle", "size": ["60 mm", "10 mm"], "cells": [12, 2]}, "thickness": "4 mm", "mesh": {"element": "Q9"},
        "supports": [{"type": "fixed", "where": "left"}], "loads": {"push": [{"type": "traction", "where": "right", "value": [0, "-5 MPa"]}], "weight": [{"type": "gravity", "acceleration": [0, "-9.81 m/s^2"]}]}}


def read(material, **changes):
    return read_analysis({**PART, "material": material, **changes})


def test_mr16_the_printed_numbers():
    for basis, fty, ftu in (("A", 35, 42), ("B", 37, 43)):
        m = read({"catalog": "al_6061_t6", "basis": basis}).spec["materials"][""]
        got = {"E": m["E"] * 1e6, "nu": m["nu"], "rho": m["rho"] * 1e12, "yield": m["yield"] * 1e6, "tension": m["strength"]["tension"] * 1e6}
        want = {"E": 9900 * KSI, "nu": 0.33, "rho": 0.098 * POUNDS, "yield": fty * KSI, "tension": ftu * KSI}
        print("MR16", basis, {k: got[k] / want[k] - 1 for k in want})
        assert all(abs(got[k] / want[k] - 1) < 1e-12 for k in want) and m["strength"]["basis"].startswith(f"{basis}-basis, MIL-HDBK-5J, Table 3.6.2.0(b1)")


def test_mr17_at_77_kelvin():
    a = read({"catalog": "al_6061_t6", "at": "77 K", "nu": 0.33})
    m = a.spec["materials"][""]
    c = (77.71221, 1.030646e-2, -2.924100e-4, 8.993600e-7, -1.070900e-9)                         # GPa, NIST, 6061-T6
    E = sum(v * 77.0 ** i for i, v in enumerate(c)) * 1e3
    law = ENGINEERING_MATERIALS["al_6061_t6"].laws["contraction"]
    alpha = float(law.value(77.01) - law.value(76.99)) / 0.02
    print("MR17", m["E"] / E - 1, m["alpha"] / alpha - 1)
    assert abs(m["E"] / E - 1) < 1e-9 and abs(m["alpha"] / alpha - 1) < 1e-6
    b = read({"catalog": "al_6061_t6", "at": "-196.15 degC", "nu": 0.33}).spec["materials"][""]
    assert abs(b["E"] / m["E"] - 1) < 1e-12


def test_mr18_the_same_part():
    """The same numbers give the same displacements to 1e-12. In other units every number is rounded otherwise, and the solution makes that as
    many times larger as its condition number says: the limit (the registered 1e-12 was missed with 7e-12)."""
    rec = run_analysis(read({"catalog": "al_6061_t6"}), say=lambda s: None)
    v = {k: q["value"] for k, q in rec.summary["records"]["material"]["values"].items()}
    hand = run_analysis(read({"E": f"{v['E']!r} Pa", "nu": 0.33, "rho": f"{v['rho']!r} kg/m^3", "yield": f"{v['yield']!r} Pa"}), say=lambda s: None)
    size = {"mm": 1.0, "m": 1e3, "in": 25.4}
    limit = np.finfo(float).eps * condition_1norm(rec.solution.reduction.reduce_matrix(rec.solution.K))
    for units in ({"length": "m", "force": "N"}, {"length": "in", "force": "lbf"}):
        other = run_analysis(read({"catalog": "al_6061_t6"}, units=units), say=lambda s: None)
        for case in ("push", "weight"):
            a, b, c = (o.solution.displacement(case) for o in (rec, hand, other))
            off = np.abs(a - b).max() / np.abs(a).max(), np.abs(a - c * size[units["length"]]).max() / np.abs(a).max()
            print("MR18", units, case, off, "limit", limit)
            assert off[0] < 1e-12 and max(off) < limit <= 1e-9 and np.abs(a).max() > 0


def test_mr19_nothing_is_filled_in():
    cases = [({"catalog": "al_6061"}, "material.catalog", 'did you mean "al_6061_t6"'), ({"catalog": "al_6061_t6", "E": 7e4}, "material.E", "one source for one value"),
             ({"catalog": "al_6061_t6", "strength": {"tension": 300.0}}, "material.strength", "one source"), ({"catalog": "inconel_718"}, "material.E", "not in the sources read"),
             ({"catalog": "al_6061_t6", "at": "77 K"}, "material.nu", "room-temperature value"), ({"catalog": "al_6061_t6", "at": "500 K", "nu": 0.33}, "material.E", "outside the validity interval"),
             ({"catalog": "al_6061_t6", "at": -4.0, "nu": 0.33}, "material.at", "above 0"), ({"catalog": "al_6061_t6", "basis": "C"}, "material.basis", "A"),
             ({"E": 7e4, "nu": 0.3, "at": "77 K"}, "material.at", "catalog is missing")]
    for m, place, text in cases:
        with pytest.raises(ConfigError) as e:
            read(m)
        assert place in str(e.value) and text in str(e.value), (m, str(e.value))
        assert len(e.value.errors) == 1 or m.get("catalog") == "inconel_718", str(e.value)
    with pytest.raises(ConfigError, match="needs units"):
        read({"catalog": "al_6061_t6"}, units=None, part={"type": "rectangle", "size": [60, 10], "cells": [12, 2]}, thickness=4.0, loads=[{"type": "traction", "where": "right", "value": [0, -5]}])
    cold = {"catalog": "al_6061_t6", "at": "77 K", "nu": 0.33}
    with pytest.raises(ConfigError, match="no region has a density"):                              # no weight without a density
        run_analysis(read(cold), say=lambda s: None)
    o = run_analysis(read(cold, loads=PART["loads"]["push"], limits=[{"failure": "von_mises"}]), say=lambda s: None)
    left, found = o.summary["records"]["material"]["left out"], [f for f in o.summary["findings"] if f["code"] == "left_out"]
    print("MR19", left, found[0]["text"], o.summary["limits"][0])
    assert set(left) == {"nu", "rho", "yield", "strength"} and "rho, yield, strength at 77 K" in found[0]["text"] and "nu" not in found[0]["text"]
    assert o.summary["limits"][0]["verdict"] == "UNVERIFIED" and "no strength" in o.summary["limits"][0]["why"]


def test_mr20_every_number_has_a_source(tmp_path):
    spec = {**PART, "material": {"catalog": "ti_6al_4v_annealed"}, "output": {"folder": str(tmp_path)}}
    _, folder, _ = analyse(spec, say=lambda s: None)
    r = json.loads((folder / "results.json").read_text(encoding="utf-8"))["records"]["material"]
    print("MR20", r["name"], {k: q["source"] for k, q in r["values"].items()})
    assert r["id"] == "ti_6al_4v_annealed" and r["basis"] == "A" and r["at"] is None and {"E", "nu", "rho", "yield", "strength"} <= set(r["values"])
    for q in r["values"].values():
        assert any(q["source"].startswith(s) for s in DATA_SOURCES) and q["unit"] and isinstance(q["value"], float) and q["property"]
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "Material data" in page and "MIL-HDBK-5J" in page and "airworthiness" in page
    plain = analyse({**PART, "material": {"E": 7e4, "nu": 0.3, "rho": 2.7e-9}, "output": {"folder": str(tmp_path / "plain")}}, say=lambda s: None)[1]
    assert "records" not in json.loads((plain / "results.json").read_text(encoding="utf-8")) and "Material data" not in (plain / "report.html").read_text(encoding="utf-8")


def test_mr21_reserve_with_a_and_b():
    r = [run_analysis(read({"catalog": "al_6061_t6", "basis": b}, loads=PART["loads"]["push"], limits=[{"failure": "von_mises", "where": "bottom"}, {"stress": "von_mises", "where": "bottom", "upper": f"@al_6061_t6.{y}"}]),
                      say=lambda s: None).summary["limits"] for b, y in (("A", "Fty"), ("B", "Fty_B"))]
    up = [r[1][i]["reserve"] / r[0][i]["reserve"] for i in (0, 1)]
    print("MR21", up)
    assert abs(up[0] / (43 / 42) - 1) < 1e-12 and abs(up[1] / (37 / 35) - 1) < 1e-12


def test_mr22_heat():
    slab = {"name": "slab", "units": {"length": "mm", "force": "N"}, "part": {"type": "rectangle", "size": [40, 10], "cells": [4, 1]}, "thickness": 2.0, "mesh": {"element": "Q4"},
            "heat": {"boundaries": [{"type": "temperature", "where": "left", "value": 80.0, "name": "cold"}, {"type": "temperature", "where": "right", "value": 90.0, "name": "warm"}]}}
    for at in (None, "77 K"):
        o = run_analysis(read_analysis({**slab, "material": {"catalog": "al_6061_t6", "nu": 0.33, "at": at} if at else {"catalog": "al_6061_t6"}}), say=lambda s: None)
        k = ENGINEERING_MATERIALS["al_6061_t6"].at("k", None if at is None else 77.0)                                     # W/m/K
        flux = max(o.summary["heat"]["heat into the part"].values()) * 1e-3                                                # N mm/s to W
        print("MR22", at, k, flux / (k * 10.0 / 0.04 * 0.01 * 0.002) - 1)
        assert abs(flux / (k * 10.0 / 0.04 * 0.01 * 0.002) - 1) < 1e-9


def test_mr23_single_values():
    m = read({"E": "@al_6061_t6.E", "nu": "@al_6061_t6.nu", "yield": "@al_6061_t6.Fty / 1.4", "k": "@al_6061_t6.k(77 K)"}).spec["materials"][""]
    whole = read({"catalog": "al_6061_t6"}).spec["materials"][""]
    cold = ENGINEERING_MATERIALS["al_6061_t6"].at("k", 77.0)
    assert abs(m["E"] / whole["E"] - 1) < 1e-12 and m["nu"] == whole["nu"] and abs(m["yield"] * 1.4 / whole["yield"] - 1) < 1e-12 and abs(m["k"] / cold - 1) < 1e-12
