"""The workbench in a real FreeCAD, and its studies without FreeCAD (docs/foundations/prereg/GP_G3_workbench.md)."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _cad_samples import _freecad, needs_cad

HERE = Path(__file__).resolve().parent
ADDON = HERE.parents[1] / "freecad" / "Mechanora"


def _window() -> str | None:
    """FreeCAD with its window, beside the program without one."""
    cmd = _freecad()
    if cmd is None or shutil.which("xvfb-run") is None:
        return None
    f = Path(cmd).with_name("FreeCAD")
    return str(f) if f.is_file() else None


pytestmark = [needs_cad, pytest.mark.cad, pytest.mark.freecad, pytest.mark.gmsh, pytest.mark.slow,
              pytest.mark.skipif(_window() is None, reason="no FreeCAD with a window, or no Xvfb (xvfb-run)")]


@pytest.fixture(scope="module")
def driven(tmp_path_factory: Any) -> Any:
    out = tmp_path_factory.mktemp("workbench")
    (out / "ask.json").write_text(json.dumps({"out": str(out), "python": sys.executable, "pythonpath": str(HERE.parents[1] / "src")}))
    env = {**os.environ, "MECHANORA_DRIVE": str(out / "ask.json"), "OMP_NUM_THREADS": "1"}
    env.pop("PYTHONPATH", None)
    subprocess.run(["xvfb-run", "-a", "-s", "-screen 0 1280x900x24", str(_window()), "--user-cfg", str(out / "user.cfg"), "-M", str(ADDON),
                    str(HERE / "_workbench_drive.py")], env=env, cwd=out, timeout=600, capture_output=True, check=False)
    got = json.loads((out / "drive.json").read_text())
    assert "error" not in got, got["error"]
    return out, got


def test_wb1_a_study_is_set_up(driven: Any) -> None:
    _, g = driven
    assert g["workbench"] == "Mechanora" and len(g["commands"]) == 12
    assert g["study"] == {"part": "Plate", "size": pytest.approx(np.sqrt(100 ** 2 + 20 ** 2 + 10 ** 2) / 15), "group": ["Material"]}
    assert g["steps"][0] == "not complete: Study: nothing holds the part; add a support"
    assert g["steps"][1] == "complete: 1 support(s), 3 load(s) in 3 case(s)"
    assert g["force along the inner normal"] == pytest.approx([-100.0, 0.0, 0.0])
    assert g["solve"]["stop is offered"] and g["solve"]["solve is not"]


def _results(folder: str) -> tuple[dict[str, Any], dict[str, Any]]:
    return tuple(json.loads((Path(folder) / n).read_text()) for n in ("results.json", "surface.json"))      # type: ignore[return-value]


def _tip(surface: dict[str, Any], state: str, x: float) -> float:
    P, u = np.array(surface["points"]), np.array(next(s for s in surface["states"] if s["name"] == state)["displacement"])
    return float(u[np.abs(P[:, 0] - x) < 1e-6, 2].mean())


def _beam(L: float) -> float:
    I, A, G = 20 * 10 ** 3 / 12, 200.0, 200e3 / 2.6
    return -(200 * L ** 3 / (3 * 200e3 * I) + 200 * L / (5 / 6 * G * A))


def test_wb2_the_numbers(driven: Any) -> None:
    from toporlogy.fem.mesh.cad import cad_mesh
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    _, g = driven
    folder = Path(g["folder"])
    r, s = _results(g["folder"])
    assert g["steps"][2].startswith("calculated") and r["name"] == "study"
    mesh, _ = cad_mesh(folder.parent / "part.brep", 6.0, "T10", near={(7,): g["spec"]["mesh"]["near"]["meshsize"]})
    m = ElasticModel(mesh, Elastic(E=200e3, nu=0.3, rho=7.85e-9))
    m.fix("face1").force("face6", (0.0, 0.0, -200.0), case="bend").force("face6", (-100.0, 0.0, 0.0), case="push")
    sol = m.solve()
    end = np.abs(mesh.points[:, 0] - 100.0) < 1e-6
    own = float(sol.displacement("bend")[end & np.isin(np.arange(mesh.n_nodes), np.unique(mesh.facet_nodes(mesh.boundary_facets()))), 2].mean())
    got = _tip(s, "bend", 100.0)
    print("tip", got, own, _beam(100.0))
    assert got == pytest.approx(own, rel=1e-9) and got == pytest.approx(_beam(100.0), rel=0.04)
    f, _ = m.modes(2)
    assert [q["frequency"] for q in s["states"] if q["kind"] == "mode"] == pytest.approx(list(f), rel=1e-6)


def test_wb3_what_is_shown(driven: Any) -> None:
    out, g = driven
    r, s = _results(g["folder"])
    shown = g["shown"]
    assert shown["n"] == 1 and shown["part is hidden"] and shown["states"] == [q["name"] for q in s["states"]]
    assert shown["scene"]["points"] == shown["scene"]["of"] == len(s["points"])
    size = np.linalg.norm(np.ptp(np.array(s["points"]), axis=0))
    U = np.array(s["states"][0]["displacement"])
    move = 0.05 * size / np.linalg.norm(U, axis=1).max() * U[shown["scene"]["point"]]
    assert np.linalg.norm(np.array(shown["scene"]["move"]) - move) < 1e-3 * np.linalg.norm(move)
    v = np.array(s["states"][0]["von_mises"])
    k = int(v.argmax())
    x, y, z = s["points"][k]
    assert shown["largest"] == f"von Mises stress {v[k]:.6g} at ({x:.4g}, {y:.4g}, {z:.4g})"
    tri, face = np.array(s["triangles"]), np.array(s["faces"])
    P = np.array(s["points"])
    X = P[tri]
    area = 0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1)
    assert area[face == 6].sum() == pytest.approx(200.0) and area[face == 7].sum() == pytest.approx(2 * np.pi * 4 * 10, rel=5e-3)
    volume = np.einsum("ei,ei->e", X[:, 0], np.cross(X[:, 1], X[:, 2])).sum() / 6
    assert volume == pytest.approx(20000 - np.pi * 16 * 10, rel=1e-3), "seen from outside"
    for name in ("bend", "mode", "buckling", "old", "stack"):
        assert (out / f"{name}.png").stat().st_size > 5000


def test_wb4_the_window_answers_and_the_solver_can_be_stopped(driven: Any) -> None:
    _, g = driven
    print(g["solve"], g["stop"])
    assert g["solve"]["seconds"] > 2.0 and g["solve"]["beats"] > 20 and g["solve"]["longest gap"] < 0.5
    q = g["stop"]
    assert q["was alive"] and not q["is alive"] and q["seconds"] < 5.0 and q["state"] == "stopped by the user" and q["results kept"]


def test_wb5_wb6_old_results_and_failures_are_said(driven: Any) -> None:
    _, g = driven
    assert g["shown"]["label"] == "Result of Study" and g["old"]["label"] == "Result of Study (out of date)"
    assert g["steps"][3] == "failed: material.nu: expected a number above -1 and below 0.5, got 0.6"
    assert g["steps"][4].startswith("failed: /nowhere/python could not be started") and "preference Python" in g["steps"][4]


def test_wb7_two_blocks(driven: Any) -> None:
    _, g = driven
    assert g["stack"]["state"].startswith("calculated"), g["stack"]
    _, s = _results(g["stack"]["folder"])
    P, u = np.array(s["points"]), np.array(s["states"][0]["displacement"])
    top = np.abs(P[:, 2] - 20.0) < 1e-9
    assert u[top, 2] == pytest.approx(np.full(top.sum(), -50.0 * 20.0 / 210e3), rel=1e-3)
    assert np.array(s["states"][0]["von_mises"]) == pytest.approx(np.full(len(P), 50.0), rel=1e-3)
    r = json.loads((Path(g["stack"]["folder"]) / "results.json").read_text())
    touch = r["contacts"]["load"]["contact"]
    assert touch["largest pressure"] == pytest.approx(50.0, rel=1e-3) and touch["normal force"] == pytest.approx(20000.0, rel=1e-3)
    assert touch["closed"] == pytest.approx(1.0)


def _same(a: Any, b: Any) -> bool:
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b, strict=True))
    if isinstance(a, float) or isinstance(b, float):
        return bool(abs(a - b) <= 1e-12 * max(abs(a), abs(b), 1e-300))
    return bool(a == b)


def _changed(src: Path, to: Path, edit: Any) -> Path:
    with zipfile.ZipFile(src) as a, zipfile.ZipFile(to, "w", zipfile.ZIP_DEFLATED) as b:
        for n in a.namelist():
            b.writestr(n, edit(a.read(n).decode()) if n == "Document.xml" else a.read(n))
    return to


def test_wb8_the_study_without_freecad(driven: Any, tmp_path: Path) -> None:
    from toporlogy.cad.freecad import FreeCadError, open_freecad
    from toporlogy.cad.freecad_studies import StudyError, freecad_studies
    out, g = driven
    doc = out / "bar.FCStd"
    s, = freecad_studies(doc)
    assert s.why_not is None and s.part == "Plate" and not s.others
    assert _same(json.loads(json.dumps(s.specification)), g["spec"])
    gone, = freecad_studies(_changed(doc, tmp_path / "gone.FCStd", lambda t: t.replace('sub="Face6"', 'sub="Face66"', 1)))
    assert gone.specification is None and "Face66 of Plate is no face in the document" in str(gone.why_not)
    with pytest.raises(StudyError, match="Face66"):
        gone.write(tmp_path)
    loose, = freecad_studies(_changed(doc, tmp_path / "loose.FCStd", lambda t: t.replace('<Link value="Support"/>', "")))
    assert "nothing holds the part" in str(loose.why_not)
    planted = '<Object type="Fem::FemAnalysis" name="Analysis" id="99" />'
    fem, = freecad_studies(_changed(doc, tmp_path / "fem.FCStd", lambda t: t.replace("</Objects>", planted + "</Objects>", 1).replace(
        "</ObjectData>", '<Object name="Analysis"><Properties Count="0" TransientCount="0"/></Object></ObjectData>', 1)))
    assert fem.others == ("Analysis (Fem::FemAnalysis)",) and _same(json.loads(json.dumps(fem.specification)), g["spec"])
    assert open_freecad(doc).shape.parts, "our own objects run no code without addons"
    with pytest.raises(FreeCadError, match="other_module.Thing"):
        open_freecad(_changed(doc, tmp_path / "other.FCStd", lambda t: t.replace('module="mechanora_fc.objects"', 'module="other_module"', 1)))


def test_wb9_the_study_follows_the_drawing(driven: Any, tmp_path: Path) -> None:
    from toporlogy.cad.freecad import FreeCadDesign
    from toporlogy.cad.freecad_studies import freecad_studies
    from toporlogy.execution.surface_results import run_for_drawing
    out, g = driven
    d = FreeCadDesign(out / "bar.FCStd", {"length": "Bar.Length"})
    longer = tmp_path / "longer.FCStd"
    made = d.make({"length": 130.0}, save=longer)
    assert made.ok, made.why
    s, = freecad_studies(longer)
    assert s.specification is not None, s.why_not
    part, names = s.bodies["part.brep"], s.specification["part"]["names"]
    assert [part.faces[k - 1].centre[0] for k in names["support"]] == pytest.approx([0.0])
    assert [part.faces[k - 1].centre[0] for k in names["load"]] == pytest.approx([130.0])
    assert all(part.faces[k - 1].kind == "cylinder" for k in names["group"])
    lines: list[str] = []
    assert run_for_drawing([str(s.write(tmp_path / "study")), str(tmp_path / "results")], lines.append) in (0, 1), lines[-3:]
    _, now = _results(str(tmp_path / "results"))
    _, was = _results(g["folder"])
    ratio = _tip(now, "bend", 130.0) / _tip(was, "bend", 100.0)
    print("deflection grows by", ratio, "beam", _beam(130.0) / _beam(100.0))
    assert ratio == pytest.approx(_beam(130.0) / _beam(100.0), rel=0.02)


@pytest.mark.calculix
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) not installed")
def test_wb10_by_another_solver(driven: Any, tmp_path: Path) -> None:
    from toporlogy.execution.calculix import run_calculix, with_its_points
    from toporlogy.fem.mesh.cad import cad_mesh
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    _, g = driven
    mesh, _ = cad_mesh(Path(g["folder"]).parent / "part.brep", 6.0, "T10", near={(7,): g["spec"]["mesh"]["near"]["meshsize"]})
    m = ElasticModel(mesh, Elastic(E=200e3, nu=0.3, rho=7.85e-9)).fix("face1").force("face6", (0.0, 0.0, -200.0), case="bend")
    r = run_calculix(m, tmp_path, "bend")
    end = np.abs(mesh.points[:, 0] - 100.0) < 1e-6
    _, s = _results(g["folder"])
    other = float(r.displacement[end, 2].mean())
    # CalculiX takes four points in every cell; the curved ones at the hole have more here
    own = float(with_its_points(m).solve().displacement("bend")[end, 2].mean())
    print("tip by CalculiX", other, "with its points", own, "in the window", _tip(s, "bend", 100.0))
    assert other == pytest.approx(own, rel=1e-6) and other == pytest.approx(_tip(s, "bend", 100.0), rel=1e-5)
