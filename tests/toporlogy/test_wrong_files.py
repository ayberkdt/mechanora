"""WF — analysis files with mistakes (preregistration: docs/foundations/prereg/GA14_wrong_files.md).

Every entry of small files is replaced by wrong values, one at a time and two at a time. What comes back must be a problem
with its place in the file or a calculation, never an exception from somewhere inside."""
import copy
import math
import random
import time
import traceback
import warnings
from pathlib import Path

import numpy as np
import pytest
import yaml

from toporlogy.configuration import analysis as A
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.analysis_reference import keys_text
from toporlogy.configuration.calibration_file import read_calibration_file
from toporlogy.configuration.drawings import LINES, OUTLINES, read_mapping
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.values import Number, Numbers, Rows, Table, Word, Words
from toporlogy.core import drawing as dr
from toporlogy.execution.analyse import describe, run_analysis
from toporlogy.execution.analysis_report import write_analysis_report
from toporlogy.execution.cli import main
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh.constraints import ConstraintError
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.planar import TooManyCells, mesh_outline

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "analysis"

FILES = {
    "plane": """
units: {length: mm, force: N}
part:
  type: drawing
  outline: {type: polygon, points: [[0, 0], [60, 0], [60, 30], [0, 30]], names: [bottom, right, top, left],
            radii: [0, 4, 0, 0], corners: ["", arc, "", ""]}
  holes: [{type: circle, centre: [30, 15], radius: 6, name: hole}]
  marks: {tip: [55, 15]}
  region: part
plane: stress
thickness: 5 mm
mesh: {size: 12, element: T3, near: {hole: 6}, growth: 0.3, arc: 30, layers: 2, min_angle: 25}
materials: {part: {E: 210 GPa, nu: 0.3, rho: 7850 kg/m^3, alpha: 1.2e-5, yield: 355 MPa, k: 45 W/m/K}}
points: {pin: {where: hole, at: [30, 15], rigid: true}}
supports: [{type: fixed, where: left, components: xy, name: wall}, {type: springs, where: bottom, normal: 10, tangential: 1}]
heat:
  boundaries: [{type: temperature, where: left, value: 20}, {type: convection, where: top, h: 80 W/m^2/K, ambient: 300},
               {type: flux, where: bottom, field: "0.1*x"}]
  source: [{value: 0.001, region: part}]
  reference: 20
loads:
  a: [{type: pressure, where: top, value: 3}, {type: gravity, acceleration: [0, -9810]}, {type: temperature, from: heat}]
  b: [{type: traction, where: right, value: [1, 2]}, {type: point, point: pin, force: [10, 0], moment: [5]},
      {type: spin, rate: 100, point: [0, 0]}]
combinations: {both: {a: 1.5, b: 1}}
solve: {method: auto, rounds: 3, max_cells: 2000}
modes: 2
results: [{displacement: x, where: right, take: max, name: tip}, {stress: xx, at: [30, 0]}, {reaction: wall, about: [0, 0]},
          {point: pin}, {temperature: max}]
limits: [{stress: von_mises, upper: 355 MPa, safety: 1.5, where: hole, cases: [a]}, {displacement: size, upper: 1},
         {frequency: 1, lower: 10}, {temperature: max, upper: 500}]
output: {folder: runs, vtu: false, report: false}
assumptions: {small_displacements: the plate is thick, perfect_shape: measured on a coordinate machine}
""",
    "solid": """
part:
  type: solid
  shapes: [{type: box, lo: [0, 0, 0], hi: [30, 20, 10]},
           {type: cylinder, p0: [15, 10, 0], p1: [15, 10, 10], radius: 4, op: cut}]
  faces: {bore: {type: cylinder, p0: [15, 10, 0], p1: [15, 10, 10], radius: 4}}
  sharp: 40
mesh: {size: 6, element: T4}
material: {E: 1000, nu: 0.3}
supports: [{type: roller, where: {x: min}}, {type: fixed, where: {x: min, y: [0, 3]}, components: yz}]
loads: [{type: bearing, where: bore, force: [5, 0, 0]},
        {type: force, where: {x: max}, force: [1, 2, 3], moment: [1, 0, 0], about: [30, 10, 5]}]
""",
    "two": """
parts:
  low: {type: extruded, outline: {type: rectangle, lo: [0, 0], hi: [20, 10]}, height: 4, n: 1, start: 0}
  high: {type: extruded, outline: {type: rectangle, lo: [0, 0], hi: [20, 10], names: [f, r, b, l]},
         layers: [{height: 2, n: 1}, {height: 2, n: 1}], start: 4, mesh: {size: 7}}
mesh: {size: 6, element: H8}
materials: {low: {E: 1000, nu: 0.3}, high: {E: 500, nu: 0.2}}
connections: [{type: tie, from: high.lower, to: low.upper, tol: 0.1, method: mortar}]
supports: [{type: fixed, where: low.left}]
loads:
  p: [{type: hydrostatic, where: high.upper, density: 1.0e-9, level: 50, g: 9810, up: [0, 0, 1]},
      {type: displacement, where: high.r, components: z, value: 0.1, name: lift}]
""",
    "ring": """
part: {type: revolved, outline: {type: path, start: [10, 0], moves: [{to: [20, 0]}, {to: [20, 5], name: out}, {to: [10, 5]},
       {to: start, name: in}]}, angle: 30, n: 2}
mesh: {size: 5, element: H8}
material: {E: 1000, nu: 0.3, rho: 1.0e-9}
connections: [{type: cyclic, low: start, high: end, degrees: 30, axis: z}]
supports: [{type: fixed, where: {z: 0}, components: z}, {type: fixed, where: {set: in, z: 0}, components: xyz}]
loads: {p: {type: spin, rate: 10, axis: z}}
""",
    "grid": """
part: {type: box, size: [10, 10, 20], cells: [2, 2, 4], origin: [0, 0, 0]}
mesh: {element: H8}
material: {E: 1000, nu: 0.3}
supports: [{type: fixed, where: back}]
loads: {p: [{type: pressure, where: right, field: "0.1 * z"}, {type: traction, where: top, field: ["0", "x", "0.1"]}]}
""",
    "flow": """
units: {length: mm, force: N}
plane: stress
part: {type: rectangle, size: [20, 10], cells: [2, 1]}
mesh: {element: Q9}
material:
  E: 205000
  nu: 0.3
  yield: 650 MPa
  law: {type: hill, hardening: 1000, saturation: 800, rate: 20, across: 745, between: 720, angle: 45, axis: [1, 0, 0]}
supports: [{type: fixed, where: left}]
loads: {pull: [{type: traction, where: right, value: [600, 0]}]}
history: {loads: {pull: {table: [[0, 0], [1, 1]]}}, step: 0.5, report: {end: 1}, large: false}
results: [{stress: normal, direction: [0, 1, 0], take: mean}, {strain: plastic}]
limits: [{stress: shear, direction: x, upper: 500, average: 2}]
""",
    "card": """
units: {length: mm, force: N}
part: {type: box, size: [10, 10, 10], cells: [1, 1, 1]}
mesh: {element: H8}
material: {card: ../foundations/materials2/al_6061_t6_handbook.yaml, rho: 2700 kg/m^3}
supports: [{type: fixed, where: left}]
loads: {pull: [{type: force, where: right, force: [100, 0, 0]}]}
history: {loads: {pull: {ramp: 1}}, step: 0.5, report: {end: 1}}
""",
    "plies": """
units: {length: mm, force: N, temperature: K}
part:
  type: wall
  line: {type: circle, centre: [0, 0], radius: 20, name: tube}
  plies: [{thickness: 0.5, angle: 30, n: 1, name: in}, {thickness: 0.5, angle: -30}]
  height: 30
  n: 3
mesh: {size: 12, arc: 45, thin: true}
material: {orthotropic: {E: [100 GPa, 10 GPa, 10 GPa], nu: [0.3, 0.3, 0.4], G: [5 GPa, 5 GPa, 3 GPa], alpha: [1e-6, 2e-5, 2e-5]}, rho: 1.6e-9}
supports: [{type: fixed, where: lower}]
loads: [{type: traction, where: upper, value: [0, 0, 1]}, {type: temperature, change: 10}]
results: [{stress: s11, region: in}, {joint: normal, between: [in, ply2], average: 3, name: peel}]
limits: [{joint: shear, between: [in, ply2], upper: 10 MPa, safety: 1.5, cases: [load]}]
""",
    "crack": """
units: {length: mm, force: N}
part:
  type: drawing
  outline: {type: rectangle, lo: [0, 0], hi: [40, 30]}
  lines: {slit: {type: polyline, points: [[0, 15], [10, 15]]}, scribe: [[20, 5], [30, 5]]}
mesh: {size: 8, near: {slit: 2.5}}
material: {E: 210 GPa, nu: 0.3, yield: 500 MPa}
cracks: {slit: {face: slit, where: {x: [0, 10], y: [10, 20]}, radii: [5, 8]}}
supports: [{type: fixed, where: bottom}]
loads: [{type: traction, where: top, value: [0, 10]}]
results: [{crack: slit, name: K}]
limits: [{crack: slit, upper: 20 MPa*m^0.5, safety: 1.5, cases: [load]}]
""",
    "growth": """
units: {length: mm, force: N}
part: {type: drawing, outline: {type: rectangle, lo: [0, 0], hi: [60, 60]}, lines: {slit: [[0, 30], [12, 30]]}}
plane: stress
thickness: 2
mesh: {size: 14, near: {slit: 2}}
material: {E: 7.0e4, nu: 0.3, yield: 300, growth: {rate: 1.0e-4 mm, at: 316, m: 3, range: [150, 1500], gamma: 0.6, threshold: 60, toughness: 2000, forman: true, source: mine}}
cracks: {slit: {face: slit}}
supports: [{type: fixed, where: bottom}]
loads: {pull: [{type: traction, where: top, value: [0, 60]}], side: [{type: traction, where: right, value: [1, 0]}]}
fatigue: {duty: {blocks: [{cycles: 100, loads: {pull: [0.2, 1], side: [0, 0.1]}}, {loads: {pull: [0, 1.3]}}]}}
growth: {slow: {crack: slit, programme: duty, until: 12, step: 6, retardation: {exponent: 1.3, yield: 300, zone: 0.3}}}
limits: [{growth: slow, lower: 10, safety: 2}]
output: {folder: runs, vtu: false, report: false}
""",
    "dropped": """
units: {length: mm, force: N}
plane: stress
part: {type: rectangle, size: [20, 10], cells: [2, 1]}
mesh: {element: Q4}
material: {E: 70 GPa, nu: 0.3, rho: 2700 kg/m^3}
points: {box: {where: top, mass: 0.1 kg, rigid: false}}
supports: [{type: floor, where: bottom, name: ground, normal: y, gap: 0.01}, {type: fixed, where: left, components: x}]
loads: {weight: [{type: gravity, acceleration: [0, -9.81 m/s^2]}]}
motion:
  drop:
    velocity: [0, -1 m/s]
    loads: {weight: {hold: true}}
    until: 40 us
    step: 2 us
    restitution: 0.5
    damping: {ratio: 0.01, at: 1 kHz}
    watch: [{name: box, point: box, along: y, take: velocity}, {at: [20, 0], along: x}]
    steps: 1000
limits: [{motion: drop, stress: von_mises, upper: 250 MPa}, {motion: drop, watch: box, upper: 2 m/s, safety: 1}]
output: {folder: runs, vtu: false, report: false}
""",
    "tapped": """
units: {length: mm, force: N}
part: {type: extruded, outline: {type: rectangle, lo: [0, 0], hi: [300, 200]}, height: 4}
mesh: {size: 90, element: H8, thin: true}
material: {E: 70 GPa, nu: 0.33, rho: 2700 kg/m^3}
supports: [{type: springs, where: {z: min}, normal: 1, tangential: 1}]
modes: 9
modal_test:
  tapped:
    kind: synthetic
    data: tapped_plate.csv
    time: t
    measures: acceleration
    forces: {hammer: {column: F, at: [10, 10, 4], along: -z, unit: N}}
    sensors: {a1: {at: [10, 10, 4], along: z, unit: m/s^2}, a3: {at: [290, 10, 4], along: [0, 0, 1], unit: m/s^2}}
    taps: {length: 0.25 s, decay: 0.08 s, level: 0.3}
    band: [180, 260]
    most: 3
    hold_out: [a3]
    update: {material.E: 0.1}
    trust: 0.02
    source: a program
limits: [{modal_test: tapped, within: 0.3, mac: 0.5, first: 1}]
output: {folder: runs, vtu: false, report: false}
""",
    "breaking": """
units: {length: mm, force: N}
part: {type: drawing, outline: {type: rectangle, lo: [0, 0], hi: [60, 60]}, lines: {slit: [[0, 30], [20, 30]]}}
plane: stress
thickness: 2
mesh: {size: 14, element: T3, near: {slit: 8}}
material: {E: 3.0e4, nu: 0.2, fracture: {strength: 3, energy: 0.1, source: a guess}}
cracks: {slit: {face: slit}}
supports: [{type: fixed, where: bottom}]
loads: {pull: [{type: traction, where: top, value: [0, 1]}]}
breaking: [{case: pull, width: 12, first: 12, until: 0.8}]
limits: [{breaking: pull, lower: 0.5, safety: 1.2}]
output: {folder: runs, vtu: false, report: false}
""",
    "welded": """
units: {length: mm, force: N}
part: {type: extruded, outline: {type: rectangle, lo: [0, 0], hi: [60, 40]}, layers: [{height: 2, name: root}, {height: 2, name: cap}]}
mesh: {size: 40, element: H8, thin: true}
material: {E: 210 GPa, nu: 0.3, alpha: 1.2e-5, yield: 250 MPa, law: {type: j2, hardening: 1 GPa}}
supports: [{type: fixed, where: left}]
loads:
  push: [{type: displacement, where: right, components: x, value: -0.02}]
  warm: [{type: temperature, change: 10}]
imperfection: [{case: push, size: 0.2}]
residual: [{region: root, xx: 40 MPa, yy: 5}, {region: cap, xx: -40 MPa, factor: 1.1}]
history: {loads: {push: {ramp: 1}, warm: {hold: true}}, step: 1, report: {end: 1}, large: true, beyond: null}
results: [{displacement: z, take: max}]
limits: [{stress: von_mises, upper: 260 MPa}]
""",
    "walls": """
units: {length: mm, force: N}
part:
  type: wall
  line: {type: polyline, points: [[0, 0], [40, 0], [40, 30]], names: [foot, web], radii: 5, corners: [a, bend, b]}
  thickness: 2
  through: 1
  height: 60
  n: 4
  start: 5
  mesh: {size: 15, element: H8, thin: true, arc: 45}
material: {E: 70 GPa, nu: 0.33, yield: 100 MPa}
supports: [{type: fixed, where: lower}]
loads: [{type: pressure, where: web.left, value: 0.01}, {type: traction, where: end, value: [1, 0, 0]}]
buckling: [{case: load, modes: 1}]
"""}
DROP = object()
VALUES = (None, 0, -1, 5, 1e300, math.nan, "text", "", "3 mm", "7 kg", [], [1], ["a", "b"], {}, {"a": 1}, True,
          [[1, 2], [3, 4]], DROP)
UNSEEN = (False, -0.5, 1e-30, 1e99, "all", "x", "min", [0, 0, 0], [[]], {"type": "box"}, {"x": "min"}, "1e5", 3.7, "°",
          [None], [1, 2, 3, 4], "heat", 1_000_000, -273.15, "a b", {"value": {}}, -math.inf, "1/0", [["a"], 1])


def places(tree, at=()):
    """Every entry of a file, as the keys that lead to it."""
    if at:
        yield at
    for k in tree if isinstance(tree, dict) else range(len(tree)) if isinstance(tree, list) else ():
        yield from places(tree[k], (*at, k))


def changed(tree, at, value):
    out = copy.deepcopy(tree)
    q = out
    for k in at[:-1]:
        q = q[k]
    if value is DROP:
        del q[at[-1]]
    else:
        q[at[-1]] = copy.deepcopy(value)
    return out


def outcome(raw, calculate=None):
    """``None``, the problems with their places, or the text of any other exception. ``calculate``: folder for a page."""
    try:
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            a = read_analysis(raw, EXAMPLES)
            a.check_size()
            if calculate is None:
                m = a.setup(a.mesher())
                if a.is_elastic:
                    m.check_constraints()
                    m.check_motions()
            else:
                o = run_analysis(a)
                describe(o.summary)
                o.fields()
                write_analysis_report(calculate / "report.html", o)
    except ConfigError as e:
        return e.errors
    except (MechanismError, ConstraintError) as e:                 # run_analysis turns them into problems of the file
        return [("supports", str(e))]
    except Exception as e:                                                                # noqa: BLE001 - counted
        at = traceback.extract_tb(e.__traceback__)[-1]
        return f"{type(e).__name__}: {str(e)[:80]} ({Path(at.filename).name}:{at.lineno})"
    return None


def sweep(name, values, folder=None):
    tree = yaml.safe_load(FILES[name])
    assert outcome(tree, folder) is None
    for at in places(tree):
        for v in values:
            yield at, v, outcome(changed(tree, at, v), folder)


def wrong_ones(name, values, folder=None, near=None):
    """The changes that end in another exception; ``near`` collects whether a refusal names the changed section."""
    bad = []
    for at, v, got in sweep(name, values, folder):
        if isinstance(got, str):
            bad.append((".".join(map(str, at)), "left out" if v is DROP else v, got))
        elif got and near is not None:
            near.append(any(p.split(".")[0].split(",")[0] == str(at[0]) for p, _ in got))
    return bad


@pytest.mark.parametrize("name", FILES)
def test_wf1_wrong_values(name):
    """A part of the values here; all of them in the slow test."""
    assert not wrong_ones(name, (None, -1, "text", ["a", "b"], DROP) if name in ("plane", "solid", "two") else VALUES)


def test_wf1_wrong_values_of_a_calibration():
    """The file with the tests of a material: a problem with its place, or a file that can be read."""
    folder = EXAMPLES.parent / "calibration"
    tree = yaml.safe_load((folder / "rubber.yaml").read_text(encoding="utf-8"))
    tree.update(bounds={"C10": [0.1, 1.0]}, source={k: "x" for k in ("title", "link", "licence", "read")}, starts=2, seed=1)
    tree["tests"]["wide strip pulled"].update(x="strain", y="stress", strain=True, scatter=0.02)
    assert read_calibration_file(tree, folder).tests
    bad = []
    for at in places(tree):
        for v in (*VALUES, *UNSEEN):
            try:
                with np.errstate(all="ignore"):
                    read_calibration_file(changed(tree, at, v), folder)
            except ConfigError as e:
                assert e.errors and all(isinstance(p, str) for p, _ in e.errors)
            except Exception as e:                                                        # noqa: BLE001 - counted
                bad.append((".".join(map(str, at)), v, f"{type(e).__name__}: {str(e)[:90]}"))
    assert not bad


@pytest.mark.slow
@pytest.mark.parametrize("name", FILES)
def test_wf1_all_wrong_values(name):
    near = []
    assert not wrong_ones(name, VALUES, near=near)
    assert np.mean(near) >= 0.95                                                                                  # WF4


def coarse(name, times):
    """An example with larger cells."""
    raw = yaml.safe_load((EXAMPLES / f"{name}.yaml").read_text(encoding="utf-8"))
    raw["mesh"]["size"] = f"{raw['mesh']['size'] * times} mm" if raw.get("units") else raw["mesh"]["size"] * times
    raw["mesh"].pop("near", None)
    raw.pop("solve", None)
    return raw


@pytest.mark.parametrize(("n", "seed"), [(60, 1), pytest.param(1500, 20261226, marks=pytest.mark.slow)])
def test_wf2_two_changes_at_once(n, seed):
    """Examples as users write them, two entries changed, values that were not used while the checks were written."""
    trees = [coarse("lug", 3), coarse("bracket", 3), coarse("hot_bracket", 3), coarse("bonded_plates", 3), coarse("nozzle", 3)]
    draw, bad = random.Random(seed), []
    for tree in trees:
        assert outcome(tree) is None
    for i in range(n):
        tree = trees[i % len(trees)]
        said = []
        for _ in range(2):
            at, v = draw.choice(list(places(tree))), draw.choice((*UNSEEN, DROP))
            tree = changed(tree, at, v)
            said.append((".".join(map(str, at)), "left out" if v is DROP else v))
        got = outcome(tree)
        if isinstance(got, str):
            bad.append((said, got))
    assert not bad, f"{len(bad)} of {n}: {bad[:5]}"


@pytest.mark.slow
@pytest.mark.parametrize("name", FILES)
def test_wf3_calculated_to_the_page(name, tmp_path):
    """What is let through is calculated, summed up and written; a value may be refused there, with its place."""
    assert not wrong_ones(name, VALUES, tmp_path)


def outside(kind):
    """Values that a kind must refuse."""
    if isinstance(kind, Number):
        bad = [math.nan, math.inf, 1e300, "seven", True, [[1.0]], {}]
        bad += [v for v in (kind.above, kind.below) if v is not None]
        bad += [v - abs(v) - 1 for v in (kind.above, kind.least) if v is not None]
        bad += [v + abs(v) + 1 for v in (kind.below, kind.most) if v is not None]
        return bad + ([1.5] if kind.whole else [])
    if isinstance(kind, Numbers):
        one = 1.0 if kind.item.below is None else 0.5
        n = kind.n if isinstance(kind.n, int) else 2
        return [[], {}, *[[*[one] * (n - 1), v] for v in outside(kind.item)]] + \
            ([[one] * (n + 1)] if isinstance(kind.n, int) else []) + ([[0.0] * n] if kind.some else [])
    if isinstance(kind, Rows):
        return [[], 3.0, *[[v] * kind.least for v in outside(kind.item)]]
    if isinstance(kind, Table):
        return [[], 3.0, {}] + ([] if kind.item is None else [{"a": v} for v in outside(kind.item)])
    if isinstance(kind, Word):
        return ["no such word", 3, None, [], {}]
    if isinstance(kind, Words):
        return [[], [{}], [True]] + ([] if kind.empty else [[None]]) + ([["a"] * (kind.n + 1)] if kind.n else [])
    return []


def test_wf5_ranges():
    """Every number, list and word in the tables: a value outside is refused at its own key."""
    tables = {**{f"{k}.{t}": v for k, rows in A.TABLES.items() for t, v in rows.items()}, **A.SECTIONS,
              **{f"limit.{k}": v for k, v in A.LIMITS.items()}, **{f"result.{k}": v for k, v in A.RESULTS.items()},
              **{f"outline.{k}": v for k, v in OUTLINES.items()}, **{f"line.{k}": v for k, v in LINES.items()}}
    seen = 0
    for name, table in tables.items():
        for key, p in table.items():
            for v in outside(p.type):
                if v is None and p.nullable:
                    continue
                errors = []
                read_mapping({key: v}, table, "", errors)
                hit = [at for at, _ in errors if at == key or at.startswith(key + ".")]
                assert hit, (name, key, v)
                seen += 1
    assert seen > 900
    d = yaml.safe_load(FILES["plane"])
    for at, v, key in ((("material",), {"E": 1.0, "nu": 0.3}, "material"), (("thickness",), 0, "thickness"),
                       (("modes",), 1e6, "modes"), (("modes",), -1, "modes"), (("plane",), "stres", "plane"),
                       (("loads", "a", 1, "acceleration"), [0, 0, -9810], "loads.a.1.acceleration"),
                       (("loads", "b", 1, "moment"), [1, 2, 3], "loads.b.1.moment"),
                       (("supports", 0, "components"), "xz", "supports.0.components"),
                       (("results", 1, "at"), [0, 0, 0], "results.1.at"), (("limits", 0, "region"), "steel", "limits.0"),
                       (("limits", 0, "where"), "holl", "limits.0"), (("results", 2, "reaction"), "wal", "results.2"),
                       (("combinations", "both", "a"), "much", "combinations.both.a"), (("loads", "a"), [], "loads.a"),
                       (("supports", 0, "where"), {"x": [5, 1]}, "supports.0.where.x"),
                       (("supports", 0, "where"), {"tol": 1}, "supports.0.where")):
        got = outcome(changed(d, at, v))
        assert isinstance(got, list) and key in [p for p, _ in got], (at, v, got)


CUBE = """
part: {type: box, size: [10, 10, 10], cells: [2, 2, 2]}
material: {E: 1000, nu: 0.3}
supports: [{type: fixed, where: left, components: x}, {type: fixed, where: bottom, components: y},
           {type: fixed, where: back, components: z}]
loads: [{type: traction, where: right, value: [SX, 0, 0]}, {type: traction, where: top, value: [0, SY, 0]},
        {type: traction, where: front, value: [0, 0, SZ]}]
"""


@pytest.mark.parametrize(("s", "largest", "smallest"), [
    ((-100, -30, 20), (20, "PASS"), (-100, "FAIL")), ((-100, -60, -50), (-50, "PASS"), (-100, "FAIL")),
    ((60, 80, 90), (90, "FAIL"), (60, "PASS")), ((35, -45, 0), (35, "FAIL"), (-45, "FAIL"))])
def test_wf6_tension_and_compression(s, largest, smallest):
    """The same stress everywhere, limits of 30 each: tension for max_principal, compression for min_principal, the
    magnitude for a component."""
    text = CUBE
    for k, v in zip(("SX", "SY", "SZ"), s, strict=True):
        text = text.replace(k, str(v))
    raw = yaml.safe_load(text)
    raw["limits"] = [{"stress": w, "upper": 30} for w in ("max_principal", "min_principal", "xx")]
    top, low, xx = run_analysis(read_analysis(raw)).summary["limits"]
    assert top["value"] == pytest.approx(largest[0], rel=1e-9) and top["verdict"] == largest[1]
    assert low["value"] == pytest.approx(smallest[0], rel=1e-9) and low["verdict"] == smallest[1]
    assert xx["value"] == pytest.approx(s[0], rel=1e-9) and xx["verdict"] == "FAIL"
    assert (top["reserve"] is None) == (largest[0] < 0) and (low["reserve"] is None) == (smallest[0] > 0)


def test_wf7_where_a_drawing_crosses():
    """The place that is named lies where the boundaries meet: circles over the edge of a plate, circles over each other,
    polygons that cross themselves."""
    draw = np.random.default_rng(14)
    plate = dr.polygon([(0, 0), (100, 0), (100, 40), (0, 40)])

    def named(o):
        with pytest.raises(dr.DrawingError, match="crosses or touches") as e:
            o.check()
        return np.array([float(v) for v in str(e.value).split("(")[1].rstrip(")").split(",")])
    for _ in range(40):
        r = draw.uniform(3, 12)
        x, y = draw.uniform(20, 80), 40 - draw.uniform(-0.8, 0.8) * r
        at = named(dr.Outline(plate).hole(dr.circle((x, y), r)))
        half = math.sqrt(r * r - (40 - y) ** 2)
        assert min(np.linalg.norm(at - (x + s * half, 40)) for s in (-1, 1)) < 1.0, (x, y, r, at)
        q = np.array([50 + 0.9 * (x - 50), 20.0])
        t = q + r * draw.uniform(0.3, 1.5) * np.array([math.cos(y), math.sin(y)])
        at = named(dr.Outline(dr.polygon([(-99, -99), (199, -99), (199, 199), (-99, 199)])).hole(
            dr.circle(tuple(q), r)).hole(dr.circle(tuple(t), r)))
        assert abs(np.linalg.norm(at - q) - r) < 1.0 and abs(np.linalg.norm(at - t) - r) < 1.0
    found = 0
    while found < 40:
        P = draw.uniform(0, 100, (5, 2))
        try:
            o = dr.Outline(dr.polygon(P))
            o.check()
        except dr.DrawingError as e:
            at = np.array([float(v) for v in str(e).split("(")[1].rstrip(")").split(",")])
            Q = np.roll(P, -1, axis=0)
            t = np.clip(((at - P) * (Q - P)).sum(1) / ((Q - P) ** 2).sum(1), 0, 1)
            away = np.sort(np.linalg.norm(at - P - t[:, None] * (Q - P), axis=1))
            assert away[1] < 0.05                                                          # four digits are printed
            found += 1


def test_wf8_command_line(tmp_path, capsys):
    """Exit code 2, the place, what to do next, for the commonest mistakes; studies and analyses given to the wrong command;
    the keys in the terminal."""
    good = yaml.safe_load(CUBE.replace("SX", "1").replace("SY", "0").replace("SZ", "0"))

    def said(raw, *more):
        f = tmp_path / "f.yaml"
        f.write_text(raw if isinstance(raw, str) else yaml.safe_dump(raw), encoding="utf-8")
        code = main(["analyse", str(f), "--out", str(tmp_path / "out"), *more])
        got = capsys.readouterr()
        return code, got.out + got.err
    assert said(good)[0] == 0
    for change, words in (
            (lambda d: d.pop("supports"), "supports  the model can move without strain (6 ways)"),
            (lambda d: d["supports"].pop(), "slides along z"),
            (lambda d: [q.update(value=[0, 0, 0]) for q in d["loads"]], "loads  the model has no load"),
            (lambda d: d["loads"].append({"type": "displacement", "where": "left", "components": "x", "value": 1}),
             "two conditions want different displacements"),
            (lambda d: d["material"].update(nu=0.5), "material.nu  expected a number above -1 and below 0.5, got 0.5"),
            (lambda d: d["part"].update(cells=[500, 500, 500]), "asks for about 1.2e+08 cells, more than solve.max_cells"),
            (lambda d: d["part"].update(type="extruded", height=5, outline={"type": "circle", "centre": [0, 0], "radius": 9}),
             "unknown key")):
        d = copy.deepcopy(good)
        change(d)
        code, text = said(d)
        assert code == 2 and words in text and "NEXT" in text and "Traceback" not in text, (words, text)
        assert "analyse" in text.split("NEXT")[1]
    assert "analyse --keys" in text
    code, text = said(CUBE.replace("SX", "1").replace("SY", "0").replace("SZ", "0") + "\nloads: []\n")
    assert code == 2 and "loads" in text                                                             # a key given twice
    study = tmp_path / "study.yaml"
    study.write_text("domain: {type: box}\nload_cases: []\n", encoding="utf-8")
    assert main(["analyse", str(study)]) == 2 and f"run {study}" in capsys.readouterr().err
    assert said(good)[0] == 0
    for command in ("run", "validate"):
        assert main([command, str(tmp_path / "f.yaml")]) == 2 and "analyse" in capsys.readouterr().err
    assert main(["analyse", "--keys"]) == 0
    text = capsys.readouterr().out
    assert text.isascii()
    for tables in (*A.TABLES.values(), A.SECTIONS, A.LIMITS, A.RESULTS, OUTLINES, LINES):
        assert all(f"  {name}\n" in text and all(f"        {k}" in text for k in table) for name, table in tables.items())
    assert keys_text("tie").count("\n") < 12 and main(["analyse", "--keys", "wormhole"]) == 2


def test_wf9_how_many_cells(tmp_path):
    """The number of cells is estimated before the mesh is made; a size in the wrong unit is refused at once."""
    plate = {"outline": {"type": "rectangle", "lo": [0, 0], "hi": [100, 40]},
             "holes": [{"type": "circle", "centre": [30, 20], "radius": 12}]}
    block = [{"type": "box", "lo": [0, 0, 0], "hi": [30, 20, 10]}, {"type": "ball", "center": [15, 10, 10], "radius": 8, "op": "cut"}]
    for part, element, size in (
            ({"type": "drawing", **plate}, "T3", 3), ({"type": "drawing", **plate}, "Q9", 3),
            ({"type": "extruded", "height": 6, "n": 3, **plate}, "T10", 5), ({"type": "extruded", "height": 6, "n": 3, **plate}, "H8", 5),
            ({"type": "extruded", "layers": [{"height": 1, "n": 2}, {"height": 2, "n": 3}], **plate}, "T4", 5),
            ({"type": "wall", "line": [[0, 0], [40, 0], [40, 30]], "thickness": 2, "height": 50, "through": 2}, "H8", 4),
            ({"type": "wall", "line": {"type": "circle", "centre": [0, 0], "radius": 20}, "thickness": 1, "height": 30}, "T10", 6),
            ({"type": "revolved", "n": 6, "angle": 90, "outline": {"type": "rectangle", "lo": [10, 0], "hi": [30, 20]}}, "T4", 4),
            ({"type": "solid", "shapes": block}, "T4", 2.5)):
        a = read_analysis({"part": part, "mesh": {"size": size, "element": element}, "material": {"E": 1.0, "nu": 0.3},
                           "supports": [{"type": "fixed", "where": {"x": "min"}}],
                           "loads": [{"type": "traction", "where": {"x": "max"}, "value": [1.0] * (2 if element in ("T3", "Q9") else 3)}]})
        assert 0.5 < a.parts[0].expected_cells() / a.mesher().n_cells < 1.5, part["type"]
        a.parts[0].mesh["size"] = size / 1000.0
        start = time.perf_counter()
        with pytest.raises(ConfigError, match="more than solve.max_cells"):
            run_analysis(a)
        assert time.perf_counter() - start < 1.0
    endless = {"part": {"type": "solid", "shapes": [{"type": "halfspace", "point": [0, 0, 0], "normal": [0, 0, 1], "op": "add"}]},
               "mesh": {"size": 1}, "material": {"E": 1.0, "nu": 0.3}, "modes": 0,
               "supports": [{"type": "fixed", "where": {"z": "min"}}], "loads": [{"type": "force", "where": {"z": "max"}, "force": [0, 0, 1]}]}
    assert outcome(endless) == [("part", "the shape needs a finite box in space; give bounds")]
    write_mesh(tmp_path / "m.inp", rectangle(8, 8, 1.0, 1.0, "T3"))                       # a mesh that is there is used
    there = {"part": {"type": "file", "path": str(tmp_path / "m.inp")}, "material": {"E": 1.0, "nu": 0.3}, "solve": {"max_cells": 10},
             "supports": [{"type": "fixed", "where": {"x": "min"}}], "loads": [{"type": "traction", "where": {"x": "max"}, "value": [1, 0]}]}
    assert outcome(there) is None


def test_wf10_spellings_and_closed_polygons():
    """``center`` and ``centre`` are one key; a polygon may repeat its first point at the end; a range may be open."""
    base = yaml.safe_load(FILES["plane"])
    other = copy.deepcopy(base)
    hole = other["part"]["holes"][0]
    hole["center"] = hole.pop("centre")
    other["part"]["outline"]["points"].append([0, 0])
    m, n = read_analysis(base).mesher(), read_analysis(other).mesher()
    assert np.array_equal(m.points, n.points) and np.array_equal(m.cells, n.cells)
    solid = yaml.safe_load(FILES["solid"])
    solid["part"]["shapes"][1] = {"type": "ball", "centre": [15, 10, 10], "radius": 4, "op": "cut"}
    solid["part"].pop("faces")
    solid["loads"] = [{"type": "force", "where": {"x": [29, "max"]}, "force": [1, 0, 0]}]
    a = read_analysis(solid)
    mesh = a.mesher()
    assert np.isclose(mesh.points[A.select(a.setup(mesh), {"x": [29, "max"]}, False)][:, 0].max(), 30.0)


def test_wf11_names(tmp_path, capsys):
    """Names with letters that a file system or a page takes for something else; two runs in the same second."""
    odd = 'a </script><img src=x onerror=alert(1)>'
    raw = yaml.safe_load(CUBE.replace("SX", "1").replace("SY", "0").replace("SZ", "0"))
    raw |= {"name": 'v2/3: "final" <b>', "output": {"folder": str(tmp_path / "runs")},
            "results": [{"reaction": odd}, {"displacement": "x", "name": "<script>alert(2)</script>"}]}
    raw["supports"][0]["name"] = odd
    raw["loads"] = {odd: raw["loads"]}
    f = tmp_path / "f.yaml"
    f.write_text(yaml.safe_dump(raw), encoding="utf-8")
    assert [main(["analyse", str(f)]) for _ in range(2)] == [0, 0]
    folders = list((tmp_path / "runs").iterdir())
    assert len(folders) == 2 and all((p / "results.json").is_file() for p in folders)
    assert all(c.isalnum() or c in "._-" for p in folders for c in p.name)
    page = (folders[0] / "report.html").read_text(encoding="utf-8")
    shown = page.split("<script type='application/json'")[0]                            # the rest is data, set as text
    assert "<img src=x" not in shown and "<script>alert" not in shown and "&lt;img src=x" in shown
    assert page.count("</script>") == 2 and all(v[1] == "'" for v in page.split("innerHTML")[1:])         # constants only
    capsys.readouterr()


def test_wf12_more_cells_than_allowed():
    """A mesh that would become too large is refused while it is made, whatever asks for it: the size, a side, an arc, the
    layers of a wall, a growth of nearly nothing. A refinement ends there with a remark."""
    o = dr.Outline(dr.polygon([(0, 0), (100, 0), (100, 40), (0, 40)], ["b", "r", "t", "l"])).hole(dr.circle((50, 20), 10, "hole"))
    assert mesh_outline(o, 10.0, "T3", most=500).n_cells < 500
    for change in ({"size": 1.0}, {"near": {"hole": 0.01}}, {"near": {"b": 1e-9}}, {"arc": 0.2}, {"layers": 200.0},
                   {"near": {"b": 0.5}, "growth": 1e-6}):
        with pytest.raises(TooManyCells, match="more than 500 cells"):
            mesh_outline(o, **{"size": 10.0, "element": "T3", "most": 500, **change})
    with pytest.raises(TooManyCells):
        mesh_outline(o, 3.0, "Q4", most=500)
    raw = coarse("bracket", 1)
    raw["solve"] = {"error": 1e-4, "max_cells": 600}
    r = run_analysis(read_analysis(raw)).summary
    assert not r["refinement"]["reached"] and any("stopped at" in f["text"] and "600" in f["text"] for f in r["findings"])
    raw["mesh"]["near"] = {"fillet": 1e-5}
    raw["solve"] = {}
    assert any(p == "mesh" and "solve.max_cells" in m for p, m in outcome(raw))


@pytest.mark.slow
def test_wf12_a_sliver():
    """The file of WF2 that had filled the memory: a corner of a hundredth of a degree, 100 m long."""
    raw = coarse("hot_bracket", 3)
    raw["part"]["outline"]["points"][1][0], raw["mesh"]["size"] = 1e5, 1e5
    assert outcome(raw) == [("part", "the sides cannot be made edges of the triangulation; the drawing is nearly degenerate")]


def test_wf13_a_density_in_another_system():
    """7850 kg/m³ next to N and mm: the commonest mistake in a file without ``units``. Weight and frequencies would be off
    by a factor of 10^12."""
    raw = yaml.safe_load(CUBE.replace("SX", "1").replace("SY", "0").replace("SZ", "0"))
    for E, rho, warned in ((210000, 7850, True), (210, 7850, True), (2.1e11, 7.85e-9, True), (210000, 7.85e-9, False),
                           (2.1e11, 7850, False), (3e6, 1100, False), (1.05e6, 3.5e-9, False), (210000, 0, False)):
        raw["material"] = {"E": E, "nu": 0.3, "rho": rho}
        found = [f for f in run_analysis(read_analysis(raw)).summary["findings"] if f["code"] == "density"]
        assert len(found) == warned, (E, rho)
    raw |= {"units": {"length": "mm", "force": "N"}, "material": {"E": "210 GPa", "nu": 0.3, "rho": "7850 kg/m^3"}}
    assert not [f for f in run_analysis(read_analysis(raw)).summary["findings"] if f["code"] == "density"]
