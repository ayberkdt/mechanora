"""GP_G14b: a CAD part from its drawing to its numbers (docs/foundations/prereg/GP_G14b_part_thread.md)."""
from __future__ import annotations

import json
import shutil
import time
from pathlib import Path
from typing import Any

import pytest

from _cad_samples import cad_test, meshed_by_gmsh
from _cad_templates import P, box, cut, named, rod, rounded
from toporlogy.cad.files import write_cad
from toporlogy.cad.identity import FacesLost
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.parameters import TemplateDesign
from toporlogy.core import code_digest
from toporlogy.fem.mesh.model import Elastic
from toporlogy.workflow.part_thread import part_thread
from toporlogy.workflow.reshape import Duty
from toporlogy.workflow.thread import DigitalThread, value_digest

pytestmark = meshed_by_gmsh


def clip(length: float = 60.0, hole: float = 5.0, small: float = 1.0) -> CadPart:
    """A plate with an upright end, a bore, two small holes, small fillets, and a top that is divided in two faces."""
    K = occ()
    foot = K.BRepAlgoAPI_Fuse(box(K, (0, 0, 0), (length / 2, 24, 6)), box(K, (length / 2, 0, 0), (length, 24, 6))).Shape()
    s = K.BRepAlgoAPI_Fuse(foot, box(K, (length - 8, 0, 6), (length, 24, 30))).Shape()
    s = cut(K, s, rod(K, (length - 9, 12, 20), (1, 0, 0), hole, 12), rod(K, (12, 5, -1), (0, 0, 1), small, 8), rod(K, (12, 19, -1), (0, 0, 1), small, 8))
    s = rounded(K, s, 1.2, lambda p, q: abs(p[2] - 30) < 1e-6 and abs(q[2] - 30) < 1e-6 and abs(p[0] - q[0]) < 1e-6)
    return cad_part(s, "clip")





def roles(length: float = 60.0, hole: float = 5.0) -> dict[str, Any]:
    return {"root": (0.0, 11.0, 3.1), "bore": (length - 4.0, 12.0, 20.0 + hole)}


def duty(F: float = 300.0, E: float = 71e3) -> Duty:
    return Duty(("root",), {"push": (("bore", (0.0, 0.0, -F)),), "pull": (("bore", (4 * F, 0.0, 0.0)),)}, Elastic(E=E, nu=0.33, rho=2.8e-9))


REPAIRS = {"most": 0.01, "unify": True}


def ask(store: Path, drawing: Path, **more: Any) -> DigitalThread:
    said: dict[str, Any] = {"roles": roles(), "duty": duty(), "size": 6.0, "repairs": REPAIRS, "leave_out": ("through hole", "round"), "below": 2.5, "modes": 1,
                            **more}
    return part_thread(store, drawing, said.pop("roles"), said.pop("duty"), said.pop("size"), **said)


@cad_test
@pytest.mark.slow
def test_pt1_pt3_ten_changes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    drawing = write_cad(clip(), tmp_path / "a" / "clip.step")
    longer = write_cad(clip(length=61.0), tmp_path / "b" / "clip.step")
    first = ask(tmp_path / "store", drawing)
    r = first.run("report")
    assert r["simplified"]["features out"] >= 2 and r["repairs"] and all(v.true for v in first.state().values())
    now: dict[str, Any] = {}
    place = drawing
    spent, whole, rows = 0.0, 0.0, []
    change: Any
    for name, change, source in (
            ("size", {"size": 5.0}, "size"), ("load", {"duty": duty(F=350.0)}, "duty"), ("modulus", {"duty": duty(F=350.0, E=70e3)}, "duty"),
            ("modes", {"modes": 2}, "solver"), ("details", {"below": 1.1}, "details"), ("repairs", {"repairs": {"most": 0.02, "unify": True}}, "repairs"),
            ("drawing", longer, "drawing"), ("places", {"roles": {**roles(length=61.0), "root": (0.0, 3.0, 1.0)}}, "places"), ("element", {"element": "T4"}, "mesher"),
            ("code", "toporlogy.fem.mesh.recovery", None)):
        if isinstance(change, Path):
            place, now = change, {**now, "roles": roles(length=61.0)}
        elif isinstance(change, dict):
            now = {**now, **change}
        else:
            look = code_digest._look

            def other(n: str, look: Any = look, who: str = change) -> Any:
                q = look(n)
                return (q[0] + " another text", *q[1:]) if n == who and q else q
            monkeypatch.setattr(code_digest, "_look", other)
        t = ask(tmp_path / "store", place, **now)
        if source is None:                                                       # those that reach the module, and what follows
            start = {n for n in t.steps if change in t.code(n)}
            want = start | t.after(*start)
            assert start and start != set(t.steps)
        else:
            want = t.after(source) | (t.after("places") if source == "drawing" else set())
        wrong = {n for n, s in t.state().items() if not s.true}
        assert wrong == want, (name, sorted(wrong ^ want))
        a = time.perf_counter()
        got = t.run("report"), value_digest(t.run("answers"))
        spent += time.perf_counter() - a
        a = time.perf_counter()
        f = ask(tmp_path / "fresh", place, **now)
        fresh = f.run("report"), value_digest(f.run("answers"))
        whole += time.perf_counter() - a
        rows.append((name, len(wrong), sorted(t.counted)))
        assert value_digest(got[0]) == value_digest(fresh[0]) and got[1] == fresh[1], name
        shutil.rmtree(tmp_path / "fresh")
    for q in rows:
        print("PT1", *q)
    print("PT3 with the store", round(spent, 2), "s, without", round(whole, 2), "s, share", round(spent / whole, 3))
    assert spent < 0.7 * whole


@cad_test
def test_pt2_the_same_part_in_another_file(tmp_path: Path) -> None:
    drawing = write_cad(clip(), tmp_path / "clip.step")
    t = ask(tmp_path / "store", drawing)
    t.run("mesh")
    before = drawing.read_bytes()
    drawing.write_bytes(before.replace(b"FILE_NAME('", b"FILE_NAME('again ", 1))
    assert drawing.read_bytes() != before
    t = ask(tmp_path / "store", drawing)
    s = t.state()
    assert not s["part"].true and s["part"].sure and not s["mesh"].true and not s["mesh"].sure
    t.run("mesh")
    assert t.counted == {"part": 1}


@cad_test
def test_pt4_the_record(tmp_path: Path) -> None:
    drawing = write_cad(clip(), tmp_path / "clip.step")
    kept = []
    for k in range(2):
        t = ask(tmp_path / f"store{k}", drawing)
        report = t.run("report")
        kept.append(json.loads(json.dumps(t.record())))
    a, b = kept
    assert a["sources"] == b["sources"] and {k: v.get("value") for k, v in a["steps"].items()} == {k: v.get("value") for k, v in b["steps"].items()}
    assert "sha256" in a["sources"]["drawing"]["what"] and all(v["true"] for v in a["steps"].values())
    assert {"size", "duty", "repairs", "details", "mesher", "solver", "places"} <= set(a["sources"])
    kept_steps = {k for k, v in a["steps"].items() if "value" in v}
    assert {"part", "findings", "roles", "repaired", "feature list", "simplified", "faces", "mesh", "mesh report", "answers", "checks", "report"} <= kept_steps
    code = a["steps"]["mesh"]["code"]
    assert {"gmsh", "numpy", "python", "OCP"} <= set(code) and "toporlogy.fem.mesh.cad_worker" in code
    assert set(report["calculated"]["roles"]) == {"root", "bore"} and report["mesh"]["every cell certified"]
    flow = t.drawing()
    assert flow.startswith("flowchart TD") and flow.count("-->") >= 20
    design = TemplateDesign(clip, [P("length", 60.0, "mm", 50.0, 80.0), P("hole", 5.0, "mm", 3.0, 9.0), P("small", 1.0, "mm", 0.5, 2.0)])
    d = ask(tmp_path / "store0", design, values={"hole": 5.0})                                                # type: ignore[arg-type]
    drawn = d.run("report")
    assert drawn["calculated"]["volume"] == pytest.approx(report["calculated"]["volume"], rel=1e-9)
    assert drawn["cases"]["pull"]["compliance"] == pytest.approx(report["cases"]["pull"]["compliance"], rel=1e-2)
    d = ask(tmp_path / "store0", design, values={"hole": 6.0}, roles=roles(hole=6.0))                         # type: ignore[arg-type]
    assert not d.state()["part"].true and "dimensions" in d.state()["part"].why[0]


@cad_test
def test_pt5_a_face_that_is_gone(tmp_path: Path) -> None:
    def ring(bore: float) -> CadPart:
        K = occ()
        s = box(K, (0, 0, 0), (40, 20, 6))
        if bore > 0.0:
            s = cut(K, s, rod(K, (28, 10, -1), (0, 0, 1), bore, 8))
        return named(cad_part(s, "ring"), {"root": lambda f: f.kind == "plane" and abs(f.centre[0]) < 1e-6,
                                           "bore": lambda f: f.kind == "cylinder"} if bore > 0.0 else {
                                               "root": lambda f: f.kind == "plane" and abs(f.centre[0]) < 1e-6})
    d = TemplateDesign(ring, [P("bore", 5.0, "mm", 0.0, 8.0)])
    t = part_thread(tmp_path / "s", d, {"root": "root", "bore": "bore"}, duty(), 8.0)                       # by the names of the design
    t.run("faces")
    t.given("dimensions", {"bore": 0.0})
    with pytest.raises((FacesLost, KeyError, ValueError), match="bore"):
        t.run("report")
    assert "mesh" not in t.counted and "answers" not in t.counted
    drawing = write_cad(clip(), tmp_path / "clip.step")
    t = ask(tmp_path / "s2", drawing, roles={**roles(), "root": (0.0, 0.0, 3.0)})                                    # on an edge
    with pytest.raises(FacesLost, match="root: 2 faces"):
        t.run("report")
    t = ask(tmp_path / "s2", drawing, roles={**roles(), "root": (-1.0, 5.0, 3.0)})
    with pytest.raises(FacesLost, match=r"nearest is 1 mm"):
        t.run("report")
    with pytest.raises(ValueError, match="bore"):
        ask(tmp_path / "s2", drawing, roles={"root": roles()["root"]})
