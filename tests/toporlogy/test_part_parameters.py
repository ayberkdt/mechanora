"""GP_G11a: dimensions that can be asked again (docs/foundations/prereg/GP_G11a_parameters.md)."""
from __future__ import annotations

import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from _cad_samples import cad_test, freecad_test
from _cad_templates import DESIGNS, P, box, named, round_
from toporlogy.cad.findings import examine, sound
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import cad_part
from toporlogy.cad.parameters import CadParameter, DesignHistory, TemplateDesign

AGAIN = """
import json, sys
sys.path[:0] = [{tests!r}, {src!r}]
from _cad_templates import DESIGNS
for line in open(sys.argv[1], encoding="utf-8"):
    r = json.loads(line)
    print(json.dumps([r["digest"], DESIGNS[r["design"]].make(r["values"]).part().fingerprint]))
"""


@cad_test
def test_pm1_the_same_numbers_give_the_same_part(tmp_path: Path) -> None:
    rng, want, f = np.random.default_rng(3), [], tmp_path / "history.jsonl"
    for name, d in DESIGNS.items():
        h = DesignHistory(name, path=f)
        while sum(r["ok"] for r in h.rows) < 10:
            made = d.make({p.name: float(rng.uniform(p.lower, p.upper)) for p in d.parameters if p.lower < p.upper})
            if made.ok:
                want.append([h.add(made)["digest"], made.part().fingerprint])
    here = Path(__file__).resolve()
    out = subprocess.run([sys.executable, "-c", AGAIN.format(tests=str(here.parent), src=str(here.parents[2] / "src")), str(f)],
                         capture_output=True, text=True, check=True, timeout=600)
    got = [json.loads(q) for q in out.stdout.splitlines() if q.startswith("[")]
    print("PM1", len(want), "parts, equal", sum(a == b for a, b in zip(got, want, strict=True)), "different parts", len({b for _, b in want}))
    assert len(want) == 40 and got == want and len({b for _, b in want}) == 40


@cad_test
def test_pm2_what_gives_no_part_is_an_answer() -> None:
    rng, refused, h = np.random.default_rng(4), 0, DesignHistory("wide")
    for k in range(60):
        d = list(DESIGNS.values())[k % 4]
        wide = TemplateDesign(d.draw, [replace(p, lower=0.05 * p.value, upper=3.0 * p.value) for p in d.parameters], name=d.name)
        made = wide.make({p.name: float(rng.uniform(p.lower, p.upper)) for p in wide.parameters})
        row = h.add(made)
        if not made.ok:
            refused += 1
            assert row["why"] and all(row["why"]) and made.shape is None
            with pytest.raises(ValueError, match="no shape"):
                made.part()
        else:
            assert len(made.part().solids) == 1 and sound(examine(made.part())) and made.part().volume > 0.0
    print("PM2 refused", refused, "of 60:", sorted({w.split(":")[0][:60] for r in h.rows for w in r["why"]})[:12])
    assert refused >= 5 and len(h.rows) == 60 and h.last_sound is not None


@cad_test
def test_pm3_units_and_what_follows() -> None:
    def draw(a: float, b: float, t: float, r: float) -> object:
        K = occ()
        s = K.BRepAlgoAPI_Cut(box(K, (0, 0, 0), (a, b, t)), K.BRepPrimAPI_MakeCylinder(
            K.gp_Ax2(K.gp_Pnt(a / 2, b / 2, -1), K.gp_Dir(0, 0, 1)), r, t + 2).Shape()).Shape()
        return named(cad_part(s, "plate"), {"bore": round_(2, (a / 2, b / 2), r)})
    follow = {"b": lambda v: 0.5 * v["a"], "r": lambda v: 0.1 * v["a"]}
    volumes = []
    for unit, a, t in (("mm", 50.8, 6.35), ("inch", 2.0, 0.25), ("cm", 5.08, 0.635), ("m", 0.0508, 0.00635)):
        d = TemplateDesign(draw, [P("a", a, unit), P("t", t, unit)], follow)                                  # type: ignore[arg-type]
        made = d.make()
        volumes.append(made.part().volume)
        assert abs(made.driven["r"] - 5.08) < 1e-12 and made.part().face("bore").form.radius == pytest.approx(5.08, abs=1e-12)
    assert np.ptp(volumes) < 1e-9 * volumes[0]
    a = CadParameter("turn", 90.0, "deg"), CadParameter("turn", np.pi / 2, "rad")
    assert abs(a[0].native[0] - a[1].native[0]) < 1e-12 and a[0].native[1] == a[1].native[1] == "deg"
    whole = CadParameter("ribs", 3.0, "", 1.0, 9.0, whole=True)
    assert whole.at(4.0).value == 4.0
    for bad, p in ((3.5, whole), (12.0, whole), (float("nan"), whole)):
        with pytest.raises(ValueError):
            p.at(bad)
    with pytest.raises(ValueError, match="follows"):
        CadParameter("b", 1.0, driven_by="a/2").at(2.0)
    with pytest.raises(KeyError, match="no such parameters"):
        DESIGNS["hanger"].make({"widht": 40.0})
    with pytest.raises(ValueError, match="twice"):
        TemplateDesign(draw, [P("a", 1.0), P("a", 2.0)])                                                      # type: ignore[arg-type]


@freecad_test
def test_pm4_a_document_by_the_same_door(tmp_path: Path) -> None:
    from toporlogy.cad.freecad import FreeCadDesign, write_freecad
    made = DESIGNS["journal"].make()
    f = tmp_path / "block.FCStd"
    write_freecad(made.part(), f, cells=[("Length", 40.0, "mm", "a cell that somebody will use")])
    d = FreeCadDesign(f)
    assert d.parameters, "a document with a named cell has a parameter"
    a, b = d.make(), d.make(dict.fromkeys([p.name for p in d.parameters][:0], 0.0))
    assert a.ok and a.digest == b.digest and a.part().fingerprint == b.part().fingerprint
    print("PM4", [(p.name, p.value, p.unit) for p in d.parameters], a.part().fingerprint == made.part().fingerprint)
