"""GA12: every shape of ``toporlogy.solids`` in a file (docs/foundations/prereg/GA12_shapes_in_files.md)."""
from __future__ import annotations

import numpy as np
import pytest
import yaml

from toporlogy import solids as S
from toporlogy.configuration.analysis import read_analysis, select
from toporlogy.configuration.components import register_all
from toporlogy.configuration.registry import REGISTRY, BuildContext, ConfigError
from toporlogy.configuration.units import UnitSystem, use
from toporlogy.core.drawing import Outline, circle, path, polygon
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh import ElasticProblem
from toporlogy.geometry import Ball, Box, Cylinder, Union, read_stl, write_stl

register_all()
BOX, BALL = Box([0, 0, 0], [2, 1, 1]), Ball([2, 0.5, 0.5], 0.7)
FBOX, FBALL = {"type": "box", "lo": [0, 0, 0], "hi": [2, 1, 1]}, {"type": "ball", "center": [2, 0.5, 0.5], "radius": 0.7}
L_SHAPE = {"type": "polygon", "points": [[0, 0], [3, 0], [3, 1], [1, 1], [1, 2], [0, 2]], "radii": [0, 0, 0, 0.3, 0, 0]}
HOLE = {"type": "circle", "centre": [0.5, 1.5], "radius": 0.2}


def plate():
    o = Outline(polygon(L_SHAPE["points"], None, L_SHAPE["radii"]))
    o.hole(circle((0.5, 1.5), 0.2))
    return o


WALL = {"type": "path", "start": [1, 0], "moves": [{"to": [2, 0]}, {"to": [2, 3], "spline": [[1.6, 1]]}, {"to": [1, 3]}, {"to": "start"}]}
TURNED = [{"to": [2, 0]}, {"to": [2, 3], "spline": [[1.6, 1]]}, {"to": [1, 3]}, {"to": "start"}]
CASES = {
    "cone": ({"type": "cone", "p0": [0, 0, 0], "p1": [1, 1, 2], "r0": 0.5, "r1": 1.0}, S.Cone([0, 0, 0], [1, 1, 2], 0.5, 1.0)),
    "torus": ({"type": "torus", "center": [1, 0, 0], "ring": 1.0, "tube": 0.3, "axis": "y"}, S.Torus([1, 0, 0], [0, 1, 0], 1.0, 0.3)),
    "drawing": ({"type": "drawing", "outline": L_SHAPE, "holes": [HOLE]}, S.Drawn(plate())),
    "extruded": ({"type": "extruded", "outline": L_SHAPE, "holes": HOLE, "lo": -1, "hi": 1}, S.Extruded(plate(), -1.0, 1.0)),
    "revolved": ({"type": "revolved", "outline": WALL}, S.Revolved(Outline(path((1, 0), *TURNED)))),
    "moved": ({"type": "moved", "shape": FBOX, "by": [1, 2, 3]}, S.moved(BOX, [1, 2, 3])),
    "turned": ({"type": "turned", "shape": FBOX, "degrees": 30, "axis": [1, 1, 0], "about": [1, 0, 0]},
               S.turned(BOX, 30, [1, 1, 0], [1, 0, 0])),
    "mirrored": ({"type": "mirrored", "shape": FBALL, "normal": "x", "point": [1, 0, 0]}, S.mirrored(BALL, [1, 0, 0], [1, 0, 0])),
    "scaled": ({"type": "scaled", "shape": FBALL, "factor": 1.5}, S.scaled(BALL, 1.5)),
    "repeated": ({"type": "repeated", "shape": FBALL, "count": 5, "degrees": 72}, S.pattern(BALL, 5, degrees=72)),
    "row": ({"type": "repeated", "shape": FBALL, "count": 3, "step": [0, 2, 0]}, S.pattern(BALL, 3, [0, 2, 0])),
    "grown": ({"type": "grown", "shape": FBOX, "by": 0.2}, S.Grown(BOX, 0.2)),
    "hollow": ({"type": "hollow", "shape": FBALL, "thickness": 0.2, "outside": 0.05}, S.Hollow(BALL, 0.2, 0.05)),
    "blended": ({"type": "blended", "shapes": [FBOX, FBALL], "width": 0.3, "kind": "difference"}, S.Blended(BOX, BALL, 0.3, "difference")),
    "group": ({"type": "group", "shapes": [FBOX, {**FBALL, "op": "cut"}]}, BOX - BALL),
    "nested": ({"type": "turned", "degrees": 90, "shape": {"type": "moved", "by": [0, 0, 1], "shape": {"type": "group", "shapes": [FBOX, FBALL]}}},
               S.turned(S.moved(Union(BOX, BALL), [0, 0, 1]), 90)),
}


def build(spec, folder="."):
    errors = []
    got = REGISTRY.resolve("shape", spec, "shapes.0", errors)
    if errors:
        raise ConfigError(errors)
    return got, REGISTRY.build("shape", got, BuildContext(extra={"folder": folder}), "shapes.0")


@pytest.mark.parametrize("name", list(CASES))
def test_sf1_same_as_in_python(name):
    spec, want = CASES[name]
    P = np.random.default_rng(12).uniform(-4, 4, (4000, want.dim))
    got, shape = build(spec)
    assert shape.dim == want.dim and shape.op == "add" and np.array_equal(shape.sdf(P), want.sdf(P))
    assert build({**spec, "op": "cut"})[1].op == "cut"
    again = yaml.safe_load(yaml.safe_dump(got))                                                                 # SF6
    assert again == got and np.array_equal(build(again)[1].sdf(P), want.sdf(P))


def test_sf2_lengths_with_units():
    mm = {"type": "extruded", "lo": "-1 mm", "hi": "0.1 cm", "holes": [{**HOLE, "radius": "200 um"}],
          "outline": {**L_SHAPE, "points": [["0 mm", 0], ["3e-3 m", 0], [3, 1], [1, "1 mm"], [1, 2], [0, 2]]}}
    wall = {**WALL, "start": ["1 mm", 0], "moves": [{"to": ["2 mm", 0]}, {"to": [2, 3], "spline": [["1600 um", "1 mm"]]}, *TURNED[2:]]}
    with use(UnitSystem.from_config({"length": "mm", "force": "N"})):
        a, b = build(mm)[1], build({"type": "revolved", "outline": wall})[1]
        c = build({"type": "repeated", "shape": FBALL, "count": 3, "step": [0, "2 mm", 0]})[1]
    P = np.random.default_rng(1).uniform(-4, 4, (4000, 3))
    for got, name in ((a, "extruded"), (b, "revolved"), (c, "row")):
        assert np.abs(got.sdf(P) - CASES[name][1].sdf(P)).max() < 1e-12


FLANGE = """
name: flange
units: {length: mm, force: N}
part:
  type: solid
  shapes:
    - {type: extruded, lo: 0, hi: 1 cm, outline: {type: circle, centre: [0, 0], radius: 40}, holes: [{type: circle, centre: [0, 0], radius: 12}]}
    - {type: cone, p0: [0, 0, 10], p1: [0, 0, 40], r0: 24, r1: 18}
    - {type: cylinder, p0: [0, 0, -1], p1: [0, 0, 41], radius: 12, op: cut}
    - {type: repeated, count: 6, degrees: 60, op: cut, shape: {type: cylinder, p0: [32, 0, -1], p1: [32, 0, 11], radius: 3}}
  faces:
    bore: {type: cylinder, p0: [0, 0, -1], p1: [0, 0, 41], radius: 12}
mesh: {size: 4, element: T4}
material: {E: 210 GPa, nu: 0.3}
supports: [{type: fixed, where: {z: min}, name: floor}]
loads:
  pull: [{type: traction, where: {z: max}, value: [0, 0, 10 MPa]}]
"""


def test_sf3_all_mistakes_at_once():
    raw = yaml.safe_load(FLANGE)
    s = raw["part"]["shapes"]
    s[0]["outline"]["radus"] = s[0]["outline"].pop("radius")
    s[1]["r2"] = 3
    s[3]["shape"]["type"] = "cylindr"
    raw["mesh"]["sise"] = 1
    with pytest.raises(ConfigError) as e:
        read_analysis(raw)
    said = dict(e.value.errors)
    assert {"part.shapes.0.outline.radus", "part.shapes.0.outline.radius", "part.shapes.1.r2", "part.shapes.3.shape.type",
            "mesh.sise"} <= set(said), said
    assert 'did you mean "cylinder"' in said["part.shapes.3.shape.type"]


def test_sf4_flange_from_a_file():
    a = read_analysis(yaml.safe_load(FLANGE))
    o = run_analysis(a)
    m = o.model.mesh
    want = np.pi * ((40 ** 2 - 12 ** 2) * 10 - 6 * 3 ** 2 * 10 + 30 * (24 ** 2 + 24 * 18 + 18 ** 2) / 3 - 30 * 12 ** 2)
    problem = ElasticProblem(m, np.eye(6))
    assert problem.geom.dV.sum() == pytest.approx(want, rel=5e-3)
    loads = o.solution.reaction("floor", "pull")[0]
    top = problem.facet_geometry(select(o.model, {"z": "max"}, True), 2)[0].dS.sum()
    assert loads[2] == pytest.approx(-10.0 * top, rel=1e-9) and top == pytest.approx(np.pi * (18 ** 2 - 12 ** 2), rel=1e-2)
    ring = select(o.model, {"set": "bore", "z": [35, 40]}, True)
    x = m.points[m.facet_nodes(ring)]
    assert len(ring) and (x[..., 2] > 35 - 1e-3).all() and np.abs(np.hypot(x[..., 0], x[..., 1]) - 12).max() < 1e-6 * 80
    nodes = select(o.model, {"set": "bore", "z": "max"}, False)
    assert len(nodes) and np.allclose(m.points[nodes, 2], 40.0) and np.allclose(np.hypot(*m.points[nodes, :2].T), 12.0)


def test_sf5_voxel_domains():
    def volume(shapes, h):
        got = REGISTRY.resolve("domain", {"type": "csg", "h": h, "shapes": shapes}, "domain", errors := [])
        assert not errors
        d = REGISTRY.build("domain", got, BuildContext(), "domain")
        return float(np.asarray(d.frac).sum() * d.h ** d.dim)
    assert volume([CASES["drawing"][0]], 0.05) == pytest.approx(plate().area, rel=0.01)
    holes = {"type": "repeated", "count": 4, "step": [1, 0, 0], "op": "cut",
             "shape": {"type": "cylinder", "p0": [0.5, 0.5, -1], "p1": [0.5, 0.5, 2], "radius": 0.25}}
    got = volume([{"type": "box", "lo": [0, 0, 0], "hi": [4, 1, 1]}, holes], 0.05)
    assert got == pytest.approx(4 - 4 * np.pi * 0.25 ** 2, rel=0.01)


def test_sf7_surface_beside_the_file(tmp_path):
    P = np.array([[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [0, 0, 1], [2, 0, 1], [2, 1, 1], [0, 1, 1]], float)
    F = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5], [2, 3, 7], [2, 7, 6],
                  [3, 0, 4], [3, 4, 7]])
    write_stl(tmp_path / "part.stl", P, F)
    assert len(read_stl(tmp_path / "part.stl")[1]) == 12
    spec = {"part": {"type": "solid", "shapes": [{"type": "surface", "path": "part.stl", "scale": 10}]}, "mesh": {"size": 4, "element": "T4"},
            "material": {"E": 1.0, "nu": 0.3}, "supports": [{"type": "fixed", "where": {"x": "min"}}],
            "loads": {"l": [{"type": "traction", "where": {"x": "max"}, "value": [1, 0, 0]}]}}
    (tmp_path / "a.yaml").write_text(yaml.safe_dump(spec))
    a = read_analysis(tmp_path / "a.yaml")
    X = np.random.default_rng(3).uniform(-2, 22, (2000, 3))
    want = Box([0, 0, 0], [20, 10, 10]).sdf(X)
    assert np.array_equal(np.sign(a.parts[0].shape.sdf(X)), np.sign(want))
    spec["part"]["shapes"][0]["path"] = "other.stl"
    with pytest.raises(ConfigError, match=r"STL file not found: .*other\.stl"):
        read_analysis(spec, tmp_path)
    assert isinstance(Cylinder([0, 0, 0], [0, 0, 1], 1.0) - Ball([0, 0, 0], 0.5), type(BOX - BALL))
