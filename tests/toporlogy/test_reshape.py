"""GP_G10d: CAD solids judged by their mechanics (docs/foundations/prereg/GP_G10d_judged_by_mechanics.md). The five
designs were measured by ``_rebuild_cases.py``; the numbers are in ``docs/olcumler/GP_G10d_tasarimlar.json``."""
from __future__ import annotations

import json
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test, here
from _designs import DUTY, NAMES, finished
from _rebuild_cases import AGAIN, CELLS, SIZE, STORE, TRIANGLES, duty, second
from toporlogy.workflow.reshape import Duty, _Motion, corrected, mechanics_of


def stored(name: str) -> dict[str, Any]:
    got: dict[str, Any] = json.loads(STORE.read_text())
    return got[name]


@cad_test
@pytest.mark.slow
def test_mj1_the_motion_is_a_derivative() -> None:
    here("gmsh")
    from toporlogy.workflow.rebuild import rebuild
    r, d = finished("crank"), duty("crank")
    first = rebuild(r, SIZE)
    m = mechanics_of(first, d, CELLS, ())
    mean = float((m.density * m.area).sum() / m.area.sum())
    v = 0.15 * np.clip(m.density / mean - 1.0, -1.0, 1.0)
    band = np.flatnonzero(np.abs(r.phi_free).ravel() < 5.5)
    change = _Motion(r.grid, band).and_(m.places, m.area, v, 0.5 * SIZE)
    now = mechanics_of(rebuild(r, SIZE, change=change, volume=first.volume), d, CELLS, ())
    # what the surface did: the spread motion, and the level that keeps the volume
    moved = -change(m.places)
    moved -= float((moved * m.area).sum() / m.area.sum())
    said = -float((m.density * moved * m.area).sum())
    got = now.total * now.volume / m.volume - m.total
    print("MJ1 predicted", said, "got", got, "of", m.total)
    assert abs(got / said - 1.0) < 0.10


def worth(q: dict[str, Any]) -> float:
    return float(q["total"] * q["volume"])


@pytest.mark.parametrize("name", [n for n in NAMES if n != "bracket"])
def test_mj2_what_patches_cost(name: str) -> None:
    s = stored(name)
    a, b, f = s["without"]["here"], s["patches"]["2.0"], s["field"]
    fine = a["total"] * a["volume"] / (b["total"] * b["volume"]) - 1.0
    field = a["total"] * a["volume"] / (f["total"] * f["volume"]) - 1.0
    print("MJ2", name, "against patches of 2 mm", fine, "against the triangles of the field", field)
    assert abs(fine) < 0.02 and abs(field) < 0.04


def test_mj2c_the_triangles_by_the_size_of_their_cells() -> None:
    """1 January 2027. How far the measure of MJ2 can be trusted: the field of the cantilever changes by 0.2 % between cells of 2 and of 1 mm (it was 4.4 % when the new
    mesh cut off the edges of the design space), that of the stool, whose thinnest walls measure 0.6 mm, by 3 % (21 %)."""
    of = json.loads(TRIANGLES.read_text())
    for name, most in (("cantilever", 0.01), ("stool", 0.05)):
        v = {h: worth(q) for h, q in of[name].items()}
        spread = max(v.values()) / min(v.values()) - 1.0
        print("MJ2c", name, {h: round(q / v["1.5"] - 1.0, 5) for h, q in v.items()}, "spread", spread)
        assert spread < most and v["1.5"] == pytest.approx(worth(stored(name)["field"]), rel=1e-6)


def test_mj2b_a_load_through_a_ring_as_thin_as_a_patch() -> None:
    """31 December 2026, in place of MJ2 for the bracket held along the whole of its holes. It was not made for that: the load goes through the lug around
    the bore alone, a ring of 3 mm, as thin as a patch, and patches of 3 mm are 22 % softer there than patches of 2 mm. Held as it was made for,
    the same limits hold (MJ7). So a part is calculated with two sizes of patches before its stiffness is believed."""
    s = stored("bracket")
    fine = worth(s["without"]["here"]) / worth(s["patches"]["2.0"]) - 1.0
    print("MJ2b bracket, patches of 3 against 2 mm", fine)
    assert 0.1 < fine < 0.35


@pytest.mark.parametrize("name", NAMES)
def test_mj3_the_correction_by_two_programs(name: str) -> None:
    s = stored(name)
    a, b = s["without"], s["with"]
    ours = b["here"]["total"] / a["here"]["total"]
    theirs = sum(b["others"]["compliance"].values()) / sum(a["others"]["compliance"].values())
    print("MJ3", name, "ours", ours, "Netgen and NGSolve", theirs, "volume", b["here"]["volume"] / a["here"]["volume"] - 1)
    assert ours <= 0.99 and theirs <= 0.99
    assert abs(b["here"]["volume"] / a["here"]["volume"] - 1) < 3e-3 and abs(b["others"]["volume"] / a["others"]["volume"] - 1) < 3e-3
    for q in (a, b):
        for c, v in q["here"]["compliance"].items():
            assert abs(v / q["others"]["compliance"][c] - 1) < 0.01, (c, v, q["others"]["compliance"][c])


@pytest.mark.parametrize("name", NAMES)
def test_mj4_frequency_by_two_programs(name: str) -> None:
    s = stored(name)
    for k in ("without", "with"):
        h, o = s[k]["here"], s[k]["others"]
        print("MJ4", name, k, "frequency", h["frequency"], o["frequency"][0], "stress", h["stress"], "buckling", h["buckling"])
        assert abs(h["frequency"] / o["frequency"][0] - 1) < 0.01


@pytest.mark.parametrize("name", NAMES)
def test_mj5_protected_faces_stay(name: str) -> None:
    s = stored(name)
    a, b = s["without"], s["with"]
    assert not [f for f in b["findings"] if f.startswith(("error", "warning"))], b["findings"]
    assert b["report"]["bodies"] == 1 and b["report"]["same topology"]
    held, cases = DUTY[name]
    for q in {*held, *(r for c in cases.values() for r, _ in c)}:
        assert b["regions"][q]["off"] < 1e-9
        if not q.startswith(("bolt", "bore", "shaft")):
            assert abs(b["regions"][q]["area"] / a["regions"][q]["area"] - 1) < 1e-9, q


@pytest.mark.parametrize("name", ["cantilever", "crank"])
def test_mj6_cost_in_patches(name: str) -> None:
    p = stored(name)["patches"]
    fine = p["2.0"]["total"] * p["2.0"]["volume"]
    for k in ("4.0", "3.0"):
        loss = p[k]["total"] * p[k]["volume"] / fine - 1.0
        print("MJ6", name, k, p[k]["patches"], "patches", p[k]["faces"], "faces, loss", loss)
        assert abs(loss) < 0.02
    assert p["4.0"]["patches"] < p["3.0"]["patches"] < p["2.0"]["patches"]


def test_mj7_the_bracket_held_in_its_bosses() -> None:
    """After the first run: the bracket of MJ2 to MJ6 is held along the whole of its holes, which it was not made for."""
    s: dict[str, Any] = json.loads(AGAIN.read_text())
    a, b, p, f = s["without"], s["with"], s["patches"]["2.0"], s["field"]
    fine = a["here"]["total"] * a["here"]["volume"] / (p["total"] * p["volume"]) - 1.0
    field = a["here"]["total"] * a["here"]["volume"] / (f["total"] * f["volume"]) - 1.0
    ours = b["here"]["total"] / a["here"]["total"]
    theirs = sum(b["others"]["compliance"].values()) / sum(a["others"]["compliance"].values())
    print("MJ7 against patches of 2 mm", fine, "against the triangles", field, "corrected here", ours, "by the others", theirs, "over the least", b["here"]["total"] / s["least"])
    for q in (a, b):
        assert q["regions"]["bolt 1"]["area"] == pytest.approx(2 * np.pi * 3 * 6, rel=1e-9)
        for c, v in q["here"]["compliance"].items():
            assert abs(v / q["others"]["compliance"][c] - 1) < 0.01, (c, v, q["others"]["compliance"][c])
    assert b["here"]["total"] > s["least"]
    assert ours <= 0.99 and theirs <= 0.99 and abs(b["here"]["volume"] / a["here"]["volume"] - 1) < 3e-3
    assert abs(fine) < 0.02 and abs(field) < 0.04


@cad_test
@pytest.mark.slow
def test_mj3_again_from_the_start() -> None:
    """Two rounds of the crank, calculated now, by both programs."""
    here("gmsh")
    r, d = finished("crank"), duty("crank")
    c = corrected(r, d, SIZE, CELLS, rounds=2, ask=())
    a, b = second(c.first, d), second(c.best, d)
    print("MJ3 again", [h["compliance"] for h in c.history], a["compliance"], b["compliance"])
    assert c.mechanics[1].total < 0.99 * c.mechanics[0].total and sum(b["compliance"].values()) < 0.99 * sum(a["compliance"].values())
    assert c.best.regions["shaft"].radius < 1e-9 and c.best.regions["shaft"].shift < 1e-9


def test_mj_duties_are_checked() -> None:
    with pytest.raises(ValueError, match="held region"):
        Duty((), {"a": (("x", (0.0, 0.0, 1.0)),)})
    with pytest.raises(ValueError, match="weights"):
        Duty(("x",), {"a": (("y", (0.0, 0.0, 1.0)),)}, weights={"b": 1.0})
    d = Duty(("x",), {"a": (("y", (0.0, 0.0, 1.0)), ("x", (1.0, 0.0, 0.0)))})
    assert d.regions == ("x", "y")
