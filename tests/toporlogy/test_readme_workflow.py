"""The table "From requirements to a checked part" of README.md: every line of YAML in it builds as written ("…" stands
for the keys added here), and the two commands run. The examples of a load history and of a CAD file run as they stand."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml

from _cad_samples import box, cad_test, cut, rod
from toporlogy.configuration.build import build_setup
from toporlogy.core.material_data import ENGINEERING_MATERIALS
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.execution.cli import main
from toporlogy.fem.mesh import rectangle

README = (Path(__file__).resolve().parents[2] / "README.md").read_text(encoding="utf-8")
TABLE = README.split("**From requirements to a checked part.**", 1)[1].split("\n\n", 2)[1]
TIP = {"type": "in_box", "lo": [90, 15], "hi": [100, 25]}
BASE: dict[str, Any] = {
    "units": {"length": "mm", "force": "N"},
    "domain": {"type": "box", "shape": [20, 8], "h": "5 mm", "thickness": "4 mm"},
    "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
    "load_cases": [{"loads": [{"type": "force", "where": TIP, "force": ["0 N", "-100 N"]}]}],
    "chain": [{"type": "density_filter", "rmin": 1.5}], "optimizer": "mma",
    "constraints": [{"response": "volume", "upper": 0.5}]}
HEAT = {"alpha": "@al_6061_t6.alpha(293 K)", "T_ref": "20 degC",
        "heat": {"conductivity": "@al_6061_t6.k(300 K)", "power": "6 W", "source": TIP,
                 "sinks": [{"where": {"type": "plane", "axis": "x", "at": "min"}, "value": "20 degC"}]}}
BOLTS = {"positions": [[0, 10], [0, 30]], "axis": [1, 0], "bolt_E": "205 GPa", "bolt_Ftu": "800 MPa",
         "bolt_Fty": "640 MPa", "bolt_Fsu": "480 MPa", "grip_thickness": ["6 mm", "6 mm"],
         "grip_E": ["68 GPa", "68 GPa"], "bearing": "10 mm", "hole": "6.6 mm", "nut_factor": 0.2,
         "fs_ultimate": 1.4, "fs_yield": 1.25, "fs_separation": 1.0, "friction": 0.2}
MASS = ', added_mass_at: {type: in_box, lo: [90, 15], hi: [100, 25]}'


def snippet(start: str, more: str = "") -> Any:
    """The code span of the table that begins with ``start``; "…" replaced by ``more``."""
    spans = [s for s in TABLE.split("`") if s.startswith(start)]
    assert len(spans) == 1, f"{start!r} is in the README table {len(spans)} times"
    return yaml.safe_load(spans[0].replace(", …", more))


def build(*parts: dict[str, Any]) -> Any:
    cfg = {**BASE, **snippet("material: {catalog")}
    for p in parts:
        cfg.update(p)
    return build_setup(yaml.safe_load(yaml.safe_dump(cfg)))


def test_material_and_strength() -> None:
    s = build({"constraints": [*BASE["constraints"], {"response": snippet("{type: stress")}]})
    fty = ENGINEERING_MATERIALS["al_6061_t6"].at("Fty") / 1e6                            # Pa -> MPa = N/mm^2
    assert s.config["constraints"][1]["response"]["sigma_lim"] == pytest.approx(fty / 1.4)


def test_too_hot() -> None:
    physics = snippet("physics: thermomechanical")["physics"]
    s = build({"physics": {"type": physics, **HEAT},
               "constraints": [*BASE["constraints"], {"response": snippet("{type: peak_temperature")}]})
    assert s.config["constraints"][1]["response"]["T_max"] == pytest.approx(358.15)


def test_a_member_fails() -> None:
    assert build(snippet("objective: {type: fail_safe")).study.objective.name == "fail_safe_compliance"
    assert build(snippet("post: [{type: damage_check")).post[0][0] == "damage_check"


def test_vibration() -> None:
    s = build({"objective": snippet("{type: harmonic_compliance", MASS)})
    assert s.study.objective.name == "harmonic_compliance"
    assert build(snippet("post: [{type: random_vibration", ", [2000, 0.026]")).post[0][0] == "random_vibration"


def test_dynamics() -> None:
    """Modes, the largest vibration of a band and a number of cycles."""
    assert build(snippet("post: [{type: modal_report")).post[0][0] == "modal_report"
    assert build({"objective": snippet("{type: band_peak", MASS)}).study.objective.name == "band_peak"
    more = ', strength: "100 MPa", k: 8, life: 1.0e+6'
    s = build({"constraints": [*BASE["constraints"], {"response": snippet("{type: fatigue", more), "upper": 1.0}]})
    assert s.study.constraints[1].response.name == "fatigue" and len(s.config["constraints"][1]["response"]["blocks"]) == 2


def test_laminated_panel() -> None:
    """The excerpt of the section on laminated shells with the materials, supports and masses of the file it names."""
    text = README.split("## Laminated and sandwich shells", 1)[1].split("```yaml", 1)[1].split("```", 1)[0]
    file = yaml.safe_load((Path(__file__).resolve().parents[2] / "examples/research/laminate_panel.yaml").read_text(encoding="utf-8"))
    s = build_setup({**{k: file[k] for k in ("materials", "supports", "masses")}, **yaml.safe_load(text)})
    assert [k for k, _ in s.post] == ["plies", "imperfect"] and len(s.study.constraints) == 3 + 2 * 4 + 4


def test_bolts_and_optimum() -> None:
    more = ", " + yaml.safe_dump(BOLTS, default_flow_style=True).strip()[1:-1].replace("\n", " ")
    assert build(snippet("post: [{type: bolt_check", more)).post[0][0] == "bolt_check"
    assert build(snippet("post: [michell_reference")).post[0][0] == "michell_reference"


def test_commands(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    assert "`toporlogy materials --rank light_stiff_beam`" in TABLE and "`toporlogy report RUN`" in TABLE
    assert main(["materials", "--rank", "light_stiff_beam"]) == 0
    assert "al_6061_t6" in capsys.readouterr().out
    cfg = tmp_path / "part.yaml"
    cfg.write_text(yaml.safe_dump({**BASE, "run": {"max_iter": 2}}), encoding="utf-8")
    main(["run", str(cfg), "--out", str(tmp_path / "r"), "-q"])
    assert main(["report", str(tmp_path / "r")]) == 0 and (tmp_path / "r" / "report.html").is_file()


def test_the_example_of_a_load_history_runs_as_it_stands() -> None:
    """The Python block of "Load histories on general meshes", with a mesh, a law and loads in front of it."""
    code = next(b for b in re.findall(r"```python\n(.*?)```", README, re.S) if "SolvedHistory" in b)
    mesh = rectangle(6, 2, 2.0, 1.0, element="T6")
    x = mesh.points[:, 0]
    left, end = np.flatnonzero(x < 1e-9), np.flatnonzero(x > 2.0 - 1e-9)
    fixed = np.concatenate([2 * left, 2 * left + 1])
    f = np.zeros(2 * mesh.n_nodes)
    f[2 * end + 1] = -1.0 / len(end)
    given = {"mesh": mesh, "law": PhysicalJ2(160e9, 80e9, 400e6, 5e9), "loads": [1e7 * f, 2e7 * f, 0.0 * f], "fixed": fixed,
             "zeros": np.zeros(len(fixed)), "tip": 2 * end[0] + 1, "scale": np.full(mesh.n_cells, 0.9)}
    exec(code, given)
    work, tip = given["gradients"]
    assert len(given["values"]) == 2 and work.scale.shape == (mesh.n_cells,) and len(tip.loads) == 3
    assert set(work.parameters) >= {"K", "G", "yield_stress"} and np.abs(work.scale).max() > 0.0


@cad_test
def test_the_example_of_a_cad_file(tmp_path, monkeypatch, capsys) -> None:
    """A slender bar with a slot along its side and a hole near its tip, as ``bracket.step``."""
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    shape = cut(K, box(K, 200.0, 12.0, 20.0, (0.0, -6.0, -10.0)), rod(K, 2.0, 30.0, (180.0, 0.0, -15.0)))
    write_cad(cad_part(shape, "bracket"), tmp_path / "bracket.step")
    text = README.split("## From a CAD file and back", 1)[1].split("```python", 1)[1].split("```", 1)[0]
    monkeypatch.chdir(tmp_path)
    found: dict[str, Any] = {}
    exec(compile(text, "README.md", "exec"), found)
    said = capsys.readouterr().out
    c = found["c"]
    print(said, c.kind, c.answer.values, c.answer.within)
    assert "through hole" in said and c.kind == "beam"
    up = 90.0 ** 2 * 200.0 ** 3 / (3.0 * 210e3 * 12.0 * 20.0 ** 3 / 12.0)                          # F·u of the bar without its hole
    lo, hi = c.answer.within["up"]
    assert abs(c.answer.values["up"] / up - 1) < 0.03 and lo < hi
