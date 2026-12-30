"""GD: eight demonstrators from CAD and back (preregistration: docs/foundations/prereg/GP_G17_demonstrators.md;
examples/geometry_program/demos). Their targets are judged in their own reports, which are kept in docs/geometry_program/demos. Here: that no
target was moved after the run, that a missed one is a failed check and not a footnote, that the CAD files are those of the reports, and that
the reduced size gives the same again."""
from __future__ import annotations

import hashlib
import json
import runpy
import sys
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[2]
HERE, KEPT = ROOT / "examples" / "geometry_program" / "demos", ROOT / "docs" / "geometry_program" / "demos"
NAMES = sorted(p.stem for p in HERE.glob("*.yaml"))
sys.path[:0] = [str(HERE), str(ROOT / "examples" / "demonstrators")]
import cad_common  # noqa: E402

MISSED: dict[tuple[str, str], str] = {
    ("d3_bolted_assembly", "C11"): "CalculiX is 3.2 um (6.5 %) apart at four nodes on the rims of the seats when the bolts are only tightened, 0.4 % under the pull"}
"""Targets of the full size that were missed, and why."""
SEARCH = {**dict.fromkeys(("d1_satellite_bracket", "d2_composite_wing", "d4_stiffened_panel"), "thicker by one factor, as by hand"),
          "d5_quiet_sandwich": "three thicknesses", "d7_topology": "densities", "d8_robust_clip": "the lightest clip, without and with tolerances"}
"""The first stage of each that searches. What this stage and the later ones say comes out of a search: the last digit of a dimension gives
another mesh, so the registration allows 5 % there; the numbers before are held to 1e-3."""


def kept(name: str, size: str) -> dict[str, Any]:
    r: dict[str, Any] = json.loads((KEPT / f"{name}.{size}.json").read_text(encoding="utf-8"))
    return r


def test_gd1_eight_of_them_each_from_a_drawing_with_another_judge() -> None:
    assert len(NAMES) == 8
    for name in NAMES:
        r = kept(name, "full")
        by = {v["by"] for v in r["values"].values()}
        said = {t["value"] for t in r["targets"]} | {t.get("against") for t in r["targets"]}
        print("GD1", name, len(r["targets"]), "targets", len(r["stages"]), "stages", round(sum(s["seconds"] for s in r["stages"])), "s", sorted(r["files"]))
        assert "another program" in by and len(r["targets"]) >= 10 and len(r["stages"]) >= 5 and r["open"] and r["assumed"] and said
        assert any(f.endswith((".FCStd", ".step")) for f in r["files"]) and r["machine"]["cores"]
        assert r["verdict"] != "PASS" or all(t["verdict"] == "PASS" for t in r["targets"])


@pytest.mark.parametrize("name", NAMES)
def test_gd2_no_target_was_moved_after_the_run(name: str) -> None:
    now = hashlib.sha256((HERE / f"{name}.yaml").read_text(encoding="utf-8").encode()).hexdigest()[:16]
    for size in ("full", "reduced"):
        r = kept(name, size)
        assert r["digest"] == now and r["reduced"] == (size == "reduced")
    said = (KEPT / f"{name}.md").read_text(encoding="utf-8")
    assert now in said and all(t["what"] in said for t in kept(name, "full")["targets"])


TARGETS = [pytest.param(n, t, marks=pytest.mark.xfail(strict=True, reason=f"GP_G17 {t}: {MISSED[n, t]}") if (n, t) in MISSED else ())
           for n in NAMES if (KEPT / f"{n}.full.json").is_file() for t in (v["id"] for v in kept(n, "full")["targets"])]


@pytest.mark.parametrize("name, target", TARGETS)
def test_gd3_target(name: str, target: str) -> None:
    t = next(v for v in kept(name, "full")["targets"] if v["id"] == target)
    print("GD3", name, target, t["what"], t["value"], t["limit"], t["beside"], t["off"])
    assert t["verdict"] == "PASS", t


@pytest.mark.parametrize("name", NAMES)
def test_gd4_the_cad_files_are_those_of_the_report(name: str) -> None:
    from toporlogy.core.digest import file_digest
    files = {p.name: p for p in (KEPT / "cad").glob(f"{name}__*")}
    assert files, "no CAD file is kept"
    r = kept(name, "full")
    for f, p in files.items():
        assert file_digest(p) == r["files"][f.partition("__")[2]], f


@pytest.mark.slow
@pytest.mark.cad
@pytest.mark.timeout(3600)
@pytest.mark.parametrize("name", NAMES)
def test_gd5_the_reduced_size_again(name: str, tmp_path: Path) -> None:
    from toporlogy.cad.freecad import NoFreeCad, find_freecad
    try:
        find_freecad()
    except NoFreeCad as e:
        pytest.skip(f"the drawings need FreeCAD: {e}")
    before = kept(name, "reduced")
    script = runpy.run_path(str(HERE / f"{name}.py"))
    d = cad_common.CadDemonstrator(name, True, tmp_path)
    script["run"](d)
    r = d.report()
    small = {t["value"] for t in d.frozen["targets"] if isinstance(t.get("upper"), float) and t["upper"] <= 0.01}
    stages = [s["stage"] for s in before["stages"]]
    after = stages[stages.index(SEARCH[name]):] if name in SEARCH else []
    missed, most = [], {False: (0.0, ""), True: (0.0, "")}
    for k, v in before["values"].items():
        if k in small:                                                 # an error is no number to compare; its verdict is, below
            continue
        if k not in r["values"]:
            assert any(s["left out"] for s in r["stages"]), k                                       # a program that is not here
            continue
        a, b, late = v["value"], r["values"][k]["value"], v["stage"] in after
        off = abs(a - b) / max(abs(a), abs(b), 1e-6)
        most[late] = max(most[late], (off, k))
        if off > (0.05 if late else 1e-3):
            missed.append(f"{k}: {a:.6g}, here {b:.6g}")
    verdicts = {t["id"]: t["verdict"] for t in before["targets"]}
    missed += [f"{t['id']} {verdicts[t['id']]}, here {t['verdict']}" for t in r["targets"] if t["verdict"] not in (verdicts[t["id"]], "NOT VERIFIED")]
    print("GD5", name, "largest differences: before a search", most[False], "after it", most[True], "missed", missed)
    assert not missed, missed[:5]
