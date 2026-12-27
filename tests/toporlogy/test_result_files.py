"""What the files of an analysis hold and say of themselves.
Registered in docs/foundations/prereg/FD_C08_results.md (RF1 to RF7)."""
import json

import numpy as np
import pytest

import toporlogy.execution.analyse as module
from toporlogy.core.vtu import read_vtu
from toporlogy.execution.analyse import analyse, made_by


def go(spec, folder, **output):
    return analyse({**spec, "output": {"folder": str(folder), **output}}, say=lambda s: None)[:2]


PLANE = {"name": "plate", "units": {"length": "mm", "force": "N"}, "part": {"type": "rectangle", "size": [40, 10], "cells": [8, 2]},
         "mesh": {"element": "T6"}, "thickness": 3.0, "material": {"E": 210e3, "nu": 0.3}, "supports": [{"type": "fixed", "where": "left"}],
         "loads": {"pull": [{"type": "traction", "where": "right", "value": [50.0, 0.0]}], "bend": [{"type": "traction", "where": "right", "value": [0.0, 5.0]}]},
         "combinations": {"both": {"pull": 1.0, "bend": 2.0}}}
SOLID = {**{k: v for k, v in PLANE.items() if k != "thickness"}, "part": {"type": "box", "size": [40, 10, 6], "cells": [6, 2, 1]}, "mesh": {"element": "T10"},
         "loads": {"pull": [{"type": "traction", "where": "right", "value": [50.0, 0.0, 2.0]}], "bend": [{"type": "traction", "where": "right", "value": [0.0, 5.0, 0.0]}]}}


@pytest.mark.parametrize("spec", [PLANE, {**PLANE, "mesh": {"element": "Q9"}, "plane": "strain"}, SOLID], ids=["T6", "Q9", "T10"])
def test_rf1_nothing_is_lost(spec, tmp_path):
    o, folder = go(spec, tmp_path)
    v, s, m = read_vtu(folder / "fields.vtu"), o.solution, o.model
    assert np.array_equal(v.points[:, :m.dim], m.mesh.points)
    for case in ("pull", "bend", "both"):
        assert np.array_equal(v.point_data[f"{case} displacement"][:, :m.dim], s.displacement(case))
        assert np.array_equal(v.point_data[f"{case} stress"], np.nan_to_num(o.recovered(case).nodal()))
        own, dV = s.full_stress(case), m.problem.geom.dV
        mean = np.einsum("eqk,eq->ek", own, dV) / dV.sum(axis=1)[:, None]
        assert np.array_equal(v.cell_data[f"{case} stress of the cell"], mean)


@pytest.mark.parametrize("spec", [PLANE, {**PLANE, "mesh": {"element": "Q4"}, "plane": "strain"}, SOLID], ids=["T6", "Q4", "T10"])
def test_rf2_the_points(spec, tmp_path):
    o, folder = go(spec, tmp_path, points=True, vtu=False)
    s, m = o.solution, o.model
    assert not (folder / "fields.vtu").exists()
    with np.load(folder / "points.npz") as f:
        got = {k: f[k] for k in f.files}
    assert set(got) == {"x", "dV", "stress pull", "stress bend", "stress both"} and all(v.dtype == np.float64 for v in got.values())
    t = m.thickness if m.dim == 2 else 1.0
    assert np.array_equal(got["stress both"], s.full_stress("both")) and np.array_equal(got["dV"], m.problem.geom.dV * t)
    assert abs(got["dV"].sum() / (40.0 * 10.0 * (3.0 if m.dim == 2 and "thickness" in spec else 6.0)) - 1) < 1e-12
    x = got["x"]
    assert x[..., 0].min() > 0.0 and x[..., 0].max() < 40.0 and x.shape == (*got["dV"].shape, m.dim)
    # ∫ σ_xx dV over a part that is pulled at one end is the force times its length
    assert abs((got["stress pull"][..., 0] * got["dV"]).sum() / (50.0 * 10.0 * (3.0 if m.dim == 2 else 6.0) * 40.0) - 1) < 1e-9


def test_rf3_what_the_file_says(tmp_path):
    ring = {**PLANE, "part": {"type": "rectangle", "origin": [10, 0], "size": [40, 10], "cells": [8, 2]}, "plane": "axisymmetric", "supports": [{"type": "fixed", "where": "bottom", "components": "y"}],
            "loads": {"p": [{"type": "pressure", "where": "left", "value": 5.0}]}, "combinations": {}}
    ring.pop("thickness")
    wanted = {"stress": (PLANE, ["xx", "yy", "xy"], ["xx", "yy", "xy"]), "strain": ({**PLANE, "plane": "strain"}, ["xx", "yy", "xy"], ["xx", "yy", "zz", "xy"]),
              "around": (ring, ["xx", "yy", "zz", "xy"], ["xx", "yy", "zz", "xy"]), "solid": (SOLID, ["xx", "yy", "zz", "yz", "xz", "xy"], ["xx", "yy", "zz", "yz", "xz", "xy"])}
    for name, (spec, nodes, cells) in wanted.items():
        o, folder = go(spec, tmp_path / name, points=True)
        r, v = json.loads((folder / "results.json").read_text(encoding="utf-8")), read_vtu(folder / "fields.vtu")
        case = o.solution.names[0]
        for about in (r["fields"], v.meta["fields"]):
            assert about["stress"]["components"] == nodes and about["stress of the cell"]["components"] == cells
        assert v.point_data[f"{case} stress"].shape[1] == len(nodes) and v.cell_data[f"{case} stress of the cell"].shape[1] == len(cells)
        with np.load(folder / "points.npz") as f:
            assert f[f"stress {case}"].shape[2] == len(cells) == len(r["fields"]["points.npz"]["components"])
        assert v.meta["units"] == r["units"] and r["units"][:2] == ["mm", "N"] and v.meta["digests"] == r["digests"] and v.meta["made by"] == r["made by"]
        assert ("distance from the axis" in r["fields"]["axes"]) == (name == "around")


def test_rf4_smooth_and_calculated(tmp_path):
    o, folder = go({**PLANE, "mesh": {"element": "T3"}}, tmp_path)
    v = read_vtu(folder / "fields.vtu")
    smooth = v.point_data["bend stress"][o.model.mesh.cells].mean(axis=1)[:, 0]
    raw = v.cell_data["bend stress of the cell"][:, 0]
    assert np.abs(smooth - raw).max() > 0.05 * np.abs(raw).max()
    assert "smooth" in v.meta["fields"]["stress"]["what"] and "as calculated" in v.meta["fields"]["stress of the cell"]["what"]


def test_rf5_other_axes(tmp_path):
    """The part lies along y instead of x: σ'xx = σyy, σ'yy = σxx, σ'xy = −σxy, at points that lie where they were."""
    up = {**PLANE, "mesh": {"element": "Q9"}, "part": {"type": "rectangle", "origin": [-10, 0], "size": [10, 40], "cells": [2, 8]}, "supports": [{"type": "fixed", "where": "bottom"}],
          "loads": {"pull": [{"type": "traction", "where": "top", "value": [0.0, 50.0]}], "bend": [{"type": "traction", "where": "top", "value": [-5.0, 0.0]}]}}
    got = []
    for name, spec in (("a", {**PLANE, "mesh": {"element": "Q9"}}), ("b", up)):
        with np.load(go(spec, tmp_path / name, points=True)[1] / "points.npz") as f:
            got.append((f["x"].reshape(-1, 2), f["stress both"].reshape(-1, 3)))
    (x, s), (y, t) = got
    back = np.column_stack([y[:, 1], -y[:, 0]])                                                      # turned back by 90°
    i, j = (np.lexsort(np.round(p, 6).T) for p in (x, back))
    assert np.abs(x[i] - back[j]).max() < 1e-12
    assert np.abs(np.column_stack([t[j, 1], t[j, 0], -t[j, 2]]) - s[i]).max() < 1e-10 * np.abs(s).max()


def test_rf6_which_code(tmp_path, monkeypatch):
    a, b = made_by(), made_by()
    assert a == b and len(a["code"]) >= 16 and a["numpy"] == np.__version__ and set(a) == {"toporlogy", "code", "git", "python", "numpy", "scipy", "platform"}
    # another place without a repository, first with one file and then with one more line in it
    place = tmp_path / "pkg" / "execution"
    place.mkdir(parents=True)
    (place / "analyse.py").write_text("x = 1\n", encoding="utf-8")
    monkeypatch.setattr(module, "__file__", str(place / "analyse.py"))
    one = made_by()["code"]
    (place / "analyse.py").write_text("x = 1\ny = 2\n", encoding="utf-8")
    assert made_by()["code"] != one != a["code"]


def test_rf7_other_kinds(tmp_path):
    metal = {**PLANE, "material": {"E": 210e3, "nu": 0.3, "yield": 40.0, "law": {"type": "j2", "hardening": 5000.0}}, "combinations": {},
             "history": {"loads": {"pull": {"ramp": 1.0}, "bend": {"hold": True}}, "step": 0.5, "report": {"half": 0.5, "all": 1.0}}}
    o, folder = go(metal, tmp_path / "metal", points=True)
    with np.load(folder / "points.npz") as f:
        assert np.array_equal(f["stress all"], o.solution.full_stress("all")) and np.array_equal(f["plastic strain all"], o.history.plastic_strain("all"))
        assert f["plastic strain all"].max() > f["plastic strain half"].max() >= 0.0
    heat = {"name": "slab", "part": PLANE["part"], "mesh": {"element": "Q4"}, "material": {"k": 45.0}, "heat": {"boundaries": [{"type": "temperature", "where": "left", "value": 400.0}, {"type": "temperature", "where": "right", "value": 300.0}]}}
    o, folder = go(heat, tmp_path / "heat", points=True)
    v = read_vtu(folder / "fields.vtu")
    assert "temperature" in v.point_data and json.loads((folder / "results.json").read_text(encoding="utf-8"))["made by"] == v.meta["made by"]
    with np.load(folder / "points.npz") as f:
        assert set(f.files) == {"x", "dV"}
