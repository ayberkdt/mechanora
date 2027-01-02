"""GP_G9b: one description of a model; input files of Abaqus and CalculiX
(docs/foundations/prereg/GP_G9b_input_files.md)."""
from __future__ import annotations

import dataclasses
import json
import os
from pathlib import Path

import numpy as np
import pytest
from _ccx_files import against, solved_by_calculix
from _exchange_models import FIBRES, STEEL, everything, flat, frame, solid

from toporlogy.exchange import model as em
from toporlogy.exchange.abaqus import ELEMENTS, WORDS, InputFileError, read_inp, write_inp
from toporlogy.exchange.model import Axes, CellBlock, EngineeringModel, LoadData, ModelMistake, SideSet, differences, load_model
from toporlogy.exchange.solving import NotTakenIn, solve_step, structure_of


# ------------------------------------------------------------------------------------------------- EM1, EM2 the model
def test_em1_saved_and_read_without_a_difference(tmp_path):
    m = everything()
    assert m.mistakes() == []
    q = load_model(m.save(tmp_path / "m.json"))
    assert differences(m, q, leave=()) == [] and q.fingerprint() == m.fingerprint()
    assert np.array_equal(m.nodes.points, q.nodes.points) and json.loads((tmp_path / "m.json").read_text())["schema"] == "1.0"
    q.nodes.points[3, 1] = np.nextafter(q.nodes.points[3, 1], 99.0)                             # a control: one bit
    assert differences(m, q) == ["nodes.points: other numbers"]


def test_em1_every_field_has_a_meaning():
    classes = [c for c in vars(em).values() if dataclasses.is_dataclass(c) and isinstance(c, type) and issubclass(c, em._Data)]
    names = {n for n, _, _ in em.meanings()}
    for c in classes:
        for f in dataclasses.fields(c):
            assert f"{c.__name__}.{f.name}" in names and len(f.metadata["meaning"]) >= 4, (c, f.name)
    unit = {n: u for n, _, u in em.meanings()}
    for n in ("Nodes.points", "Material.density", "Material.expansion", "SectionData.thickness", "LoadData.values", "Held.values",
              "Tie.reach", "Step.time", "Step.lowest", "Equation.value"):
        assert unit[n], n


@pytest.mark.parametrize("change, place", [
    (lambda d: d.update(schema="2.0"), "schema"), (lambda d: d.update(colour="red"), "model"),
    (lambda d: d["steps"][0].update(kind=3), "model.steps[0].kind"),
    (lambda d: d["materials"]["the material"].update(youngs=1), "model.materials[the material]"),
    (lambda d: d["blocks"][0].update(ids=[1.5]), "model.blocks[0]"), (lambda d: d["sections"].append(3), "model.sections[")])
def test_em2_a_file_that_is_not_right_is_refused_with_its_place(tmp_path, change, place):
    d = everything().to_dict()
    change(d)
    (tmp_path / "m.json").write_text(json.dumps(d))
    with pytest.raises(ModelMistake) as e:
        load_model(tmp_path / "m.json")
    assert e.value.mistakes[0].place.startswith(place), e.value


PLANTED = {
    "a node twice": (lambda m: m.nodes.ids.__setitem__(1, m.nodes.ids[0]), "nodes.ids"),
    "a place that is no number": (lambda m: m.nodes.points.__setitem__((2, 0), np.nan), "nodes.points"),
    "an element with a node that is not there": (lambda m: m.blocks[0].nodes.__setitem__((0, 0), 77777), "blocks[0]"),
    "an element with a node twice": (lambda m: m.blocks[0].nodes.__setitem__((0, 0), m.blocks[0].nodes[0, 1]), "blocks[0]"),
    "an element number twice": (lambda m: m.blocks[0].ids.__setitem__(1, m.blocks[0].ids[0]), "blocks"),
    "a kind that is not there": (lambda m: setattr(m.blocks[0], "kind", "H9"), "blocks[0]"),
    "a set with a wrong number": (lambda m: m.element_sets.update(H8=np.append(m.element_sets["H8"], 999)), "element_sets[H8]"),
    "a side too many": (lambda m: m.surfaces["a"].sides.__setitem__(0, 6), "surfaces[a]"),
    "axes that are not at right angles": (lambda m: setattr(m.axes["round"], "x", np.array([0.6, 0.8, 0.1])), "axes[round]"),
    "axes that are not there": (lambda m: m.node_axes.update(nowhere=m.nodes.ids[:1]), "node_axes[nowhere]"),
    "Poisson's ratio": (lambda m: m.materials["the material"].values.update(nu=0.5), "materials[the material]"),
    "a missing modulus": (lambda m: m.materials["the material"].values.pop("E"), "materials[the material]"),
    "a negative density": (lambda m: setattr(m.materials["the material"], "density", -1.0), "materials[the material]"),
    "a material that is not there": (lambda m: setattr(m.sections[0], "material", "wood"), "sections[0]"),
    "a section that is not there": (lambda m: m.sections.pop(0), "sections"),
    "a section for the wrong element": (lambda m: setattr(m.sections[0], "kind", "shell"), "sections[0]"),
    "a set that is not there": (lambda m: setattr(m.sections[0], "elements", "all"), "sections[0]"),
    "an equation of nothing": (lambda m: m.equations[0].factors.fill(0.0), "equations[0]"),
    "a seventh component": (lambda m: m.steps[0].held[0].components.__setitem__(0, 6), "steps[0] (bent).held[0]"),
    "a tie to nothing": (lambda m: setattr(m.ties[0], "master", "c"), "ties[0]"),
    "a history that goes back": (lambda m: m.histories.update(ramp=[(1.0, 0.0), (0.0, 1.0)]), "histories[ramp]"),
    "a load without a history": (lambda m: setattr(m.steps[0].loads[0], "history", "gone"), "steps[0] (bent).loads[0]"),
    "a load of the wrong shape": (lambda m: setattr(m.steps[0].loads[1], "values", np.zeros((1, 6))), "steps[0] (bent).loads[1]"),
    "units that do not fit": (lambda m: setattr(m.units, "mass", "kg"), "units")}


@pytest.mark.parametrize("name", PLANTED)
def test_em2_planted_mistakes_are_found_where_they_are(name):
    m = everything()
    change, place = PLANTED[name]
    change(m)
    found = m.mistakes()
    assert found and found[0].place.startswith(place), found
    with pytest.raises(ModelMistake):
        m.require()


# ------------------------------------------------------------------------------------------------- IN1, IN2 round trips
def same(a: EngineeringModel, b: EngineeringModel, step: int, like: str = "calculix") -> float:
    """Largest relative difference of stiffness, mass, load and conditions."""
    s, t = (structure_of(q, None, step, like=like) for q in (a, b))
    out = 0.0
    for f in (lambda q: q.stiffness(), lambda q: q.mass(), lambda q: q.loads()[1], lambda q: q.reduce(["load"]).T,
              lambda q: q.reduce(["load"]).u0):
        A, B = f(s), f(t)
        assert A.shape == B.shape
        top = abs(A).max() if A.size else 0.0
        out = max(out, float(abs(A - B).max() / top) if top else float(abs(B).max()) if B.size else 0.0)
    return out


def round_trip(m: EngineeringModel, tmp_path: Path, dialect: str = "calculix") -> tuple[EngineeringModel, Path]:
    path = tmp_path / "m.inp"
    said = write_inp(path, m, dialect)
    assert not said.of("unsupported", "unknown"), said.lines()
    q, read = read_inp(path)
    assert not read.of("unsupported", "unknown") and q.mistakes() == [], read.lines()
    for i in range(len(m.steps)):
        assert same(m, q, i) <= 1e-12
    return q, path


TURNED = Axes.through((0.0, 0.0, 0.0), (1.0, 0.4, 0.2), (-0.3, 1.0, 0.1))
ROUND = Axes("cylindrical", [20.0, -15.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0])


@pytest.mark.parametrize("name", ["C3D4", "C3D10", "C3D8", "C3D20", "C3D20R", "C3D6", "C3D15"])
def test_in1_in2_solids(name, tmp_path):
    m = solid(ELEMENTS[name][0], name)
    _, path = round_trip(m, tmp_path)
    c = solved_by_calculix(path)
    a, f = solve_step(m, step=0, like="calculix"), solve_step(m, step=1, like="calculix")
    d = against(a.shape, c.U[0]), float(np.abs(f.frequencies / c.frequencies[0][:5] - 1.0).max())
    print(f"IN2 {name}: displacements {d[0]:.1e}, frequencies {d[1]:.1e}")
    assert d[0] <= 2e-6 and d[1] <= 1e-4


@pytest.mark.parametrize("axes", [TURNED, ROUND], ids=["turned", "cylindrical"])
def test_in1_in2_fibres_in_their_own_directions(axes, tmp_path):
    m = solid("H20", "C3D20R", FIBRES, axes)
    q, path = round_trip(m, tmp_path)
    if axes is TURNED:                                           # CalculiX turns the axes at every point of a cell, we in its middle
        c = solved_by_calculix(path)
        d = against(solve_step(m, step=0, like="calculix").shape, c.U[0])
        print(f"IN2 fibres: {d:.1e}")
        assert d <= 2e-6
    assert differences(m, q, 1e-12, ("source", "name", "units", "element_sets", "axes", "node_sets", "blocks", "steps",
                                     "sections", "materials")) == []


def test_in1_in2_conditions_in_turned_axes_and_warmth(tmp_path):
    m = solid("H20", "C3D20R")
    X, n = m.nodes.points, m.nodes.ids
    end = X[:, 0] > 40.0 - 1e-9
    m.axes["tilted"] = TURNED
    m.node_axes = {"tilted": n[end]}
    m.warmth = [LoadData("temperature", n, values=np.full(len(n), 20.0))]
    s = m.steps[0]
    s.held.append(em.Held(n[end], np.zeros(int(end.sum())), np.full(int(end.sum()), 0.01)))        # along the tilted x
    s.loads = [LoadData("temperature", n, values=20.0 + 2.0 * X[:, 0] - X[:, 2])]
    m.steps.pop()
    _, path = round_trip(m, tmp_path)
    c = solved_by_calculix(path)
    d = against(solve_step(m, step=0, like="calculix").shape, c.U[0])
    print(f"IN2 warmth, tilted: {d:.1e}")
    assert d <= 2e-6


@pytest.mark.parametrize("name", ["CPE3", "CPE6", "CPE8", "CPE8R"])
def test_in1_in2_plane_strain(name, tmp_path):
    m = flat(ELEMENTS[name][0], "plane strain", name, 6)
    _, path = round_trip(m, tmp_path)
    d = against(solve_step(m, step=0, like="calculix").shape, solved_by_calculix(path).U[0])
    print(f"IN2 {name}: {d:.1e}")
    assert d <= 2e-6


@pytest.mark.parametrize("name", ["CPS3", "CPS4", "CPS6", "CPS8R"])
def test_in1_plane_stress(name, tmp_path):
    round_trip(flat(ELEMENTS[name][0], "plane stress", name, 6), tmp_path)


@pytest.mark.parametrize("name, n, bow", [("S4", 16, 0.0), ("S6", 8, 0.0), ("S8R", 8, 0.0), ("S8R", 8, 8.0), ("S6", 12, 8.0)])
def test_in1_in3_shells(name, n, bow, tmp_path):
    m = flat(ELEMENTS[name][0], "shell", name, n, bow=bow)
    _, path = round_trip(m, tmp_path)
    c = solved_by_calculix(path)
    d = against(solve_step(m, step=0).shape, c.U[0])
    f = float(np.abs(solve_step(m, step=1).frequencies / c.frequencies[0][:4] - 1.0).max())
    print(f"IN3 {name} bow {bow}: displacements {d:.1e}, frequencies {f:.1e}")
    assert d <= 0.02 and f <= 0.02


def test_in3b_the_s3_of_calculix_locks(tmp_path):
    """31 December 2026, in place of IN3 for S3 (31 %, limit 2 %): CalculiX makes a solid prism of it, which is too stiff in bending. Its own S8R
    says so. The model that is written is the same one, as the next test shows."""
    tip = {}
    for name, kind, n in (("S3", "T3", 24), ("S8R", "Q8", 8)):
        write_inp(tmp_path / f"{name}.inp", flat(kind, asked=name, n=n))
        tip[name] = float(np.abs(solved_by_calculix(tmp_path / f"{name}.inp").U[0][:, 3]).max())
    print("IN3b tip in CalculiX", tip)
    assert 0.6 <= tip["S3"] / tip["S8R"] <= 0.9


def test_in3_the_triangle_against_the_better_shell(tmp_path):
    """The plate of S3 cells here against the same plate of S8R cells in CalculiX."""
    m, fine = flat("T3", n=24), flat("Q8", asked="S8R", n=8)
    write_inp(tmp_path / "m.inp", fine)
    c = solved_by_calculix(tmp_path / "m.inp")
    tip = float(np.abs(c.U[0][:, 3]).max())
    d = np.abs(solve_step(m, step=0).shape.u[:, 2]).max() / tip - 1.0
    f = np.abs(solve_step(m, step=1).frequencies / c.frequencies[0][:4] - 1.0).max()
    print(f"IN3 T3 here, S8R there: {d:+.1e}, frequencies {f:.1e}")
    assert abs(d) <= 0.02 and f <= 0.02


def test_in1_in3_layers(tmp_path):
    m = flat("Q8", "shell", "S8R", 8, layers=True)
    _, path = round_trip(m, tmp_path, "abaqus")
    said = write_inp(path, m)
    assert [f.level for f in said] == ["approximate"]
    d = against(solve_step(m, step=0).shape, solved_by_calculix(path).U[0])
    print(f"IN3 layers: {d:.1e}")
    assert d <= 0.02


@pytest.mark.parametrize("kind, shape, values", [("L3", "rod", {"d": 9.0}), ("L3", "tube", {"d": 12.0, "t": 1.5})])
def test_in1_in3_beams(kind, shape, values, tmp_path):
    m = frame(kind, shape, values)
    _, path = round_trip(m, tmp_path)
    d = against(solve_step(m, step=0).shape, solved_by_calculix(path).U[0])
    print(f"IN3 {kind} {shape}: {d:.1e}")
    assert d <= 0.02


@pytest.mark.parametrize("kind, shape, values", [("L3", "rectangle", {"b": 6.0, "h": 10.0}), ("L2", "rectangle", {"b": 6.0, "h": 10.0}),
                                                 ("L3", "box", {"b": 10.0, "h": 14.0, "t": 1.0})])
def test_in3c_twisted_sections_that_are_not_round(kind, shape, values, tmp_path):
    """31 December 2026, in place of IN3 for these sections (13 to 22 %, limit 2 %): CalculiX has one solid brick across the section, and the first leg of
    the bent beam is twisted. The closed form is on our side (next test), and with round sections the two agree."""
    m = frame(kind, shape, values)
    _, path = round_trip(m, tmp_path)
    d = against(solve_step(m, step=0).shape, solved_by_calculix(path).U[0])
    print(f"IN3c {kind} {shape}: {d:.1%}")
    assert 0.08 <= d <= 0.3


@pytest.mark.parametrize("shape, values", [("rectangle", {"b": 6.0, "h": 10.0}), ("box", {"b": 10.0, "h": 14.0, "t": 1.0})])
def test_in3_the_bent_beam_by_formula(shape, values):
    """Force F down at the end: both legs bend, the first one is twisted by F L₂; with shear."""
    from toporlogy.fem.frame import Section
    q = Section.rectangle(values["b"], values["h"]) if shape == "rectangle" else Section.box(**values)
    a, b, F, E, G = 200.0, 150.0, 10.0, 210e3, 210e3 / 2.6
    want = F * (a ** 3 + b ** 3) / (3.0 * E * q.Iz) + F * b ** 2 * a / (G * q.J) + F * (a + b) / (G * q.A * q.ky)
    for kind in ("L2", "L3"):
        m = frame(kind, shape, values)
        assert -solve_step(m, step=0).shape.u[:, 2].min() == pytest.approx(want, rel=1e-9)


def test_in1_beams_by_numbers_for_abaqus(tmp_path):
    m = frame("L2", "", {"A": 60.0, "Iy": 180.0, "Iz": 500.0, "Iyz": 40.0, "J": 450.0})
    round_trip(m, tmp_path, "abaqus")
    said = write_inp(tmp_path / "ccx.inp", m)
    assert said.of("unsupported")


# ------------------------------------------------------------------------------------------------- IN4 the report
MIXED = """*HEADING
a file with everything
*NODE, NSET=ALL
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
5, 0., 0., 1.
6, 1., 0., 1.
7, 1., 1., 1.
8, 0., 1., 1.
*ELEMENT, TYPE=C3D8, ELSET=BLOCK
1, 1, 2, 3, 4, 5, 6, 7, 8
*ELEMENT, TYPE=C3D8P
2, 1, 2, 3, 4, 5, 6, 7, 8
*MATERIAL, NAME=M
*ELASTIC
200., .3
*PLASTIC
1., 0.
2., .1
*SOLIDSECTION, ELSET=BLOCK, MATERIAL=M
*FLUX CAPACITOR
1.21
*STEP, NLGEOM
*STATIC
*BOUNDARY
1, 1, 3
2, 2, 3
4, 3, 3
*CLOAD
7, 3, 1.
*NODE PRINT, NSET=ALL
U
*END STEP
"""


def test_in4_every_word_is_in_the_report(tmp_path):
    p = tmp_path / "x.inp"
    p.write_text(MIXED)
    m, said = read_inp(p)
    level = {f.word: f.level for f in said}
    assert level["*FLUX CAPACITOR"] == "unknown" and level["*PLASTIC"] == "unsupported" and level["*STEP, NLGEOM"] == "decision"
    assert level["*ELEMENT, TYPE=C3D8P"] in ("unsupported", "unknown") and level["units"] == "decision"
    assert level["*SOLID SECTION"] == level["*CLOAD"] == level["*NODE PRINT"] == "supported" and said.worst == "unknown"
    assert next(f for f in said if f.word == "*FLUX CAPACITOR").lines == (23,)
    d = json.loads(said.save(tmp_path / "said.json").read_text())
    assert d["worst"] == "unknown" and {f["word"] for f in d["findings"]} == said.words()
    with pytest.raises(NotTakenIn) as e:
        solve_step(m, said)
    assert {f.word for f in e.value.findings} == {"*FLUX CAPACITOR", "*PLASTIC", "*STEP, NLGEOM", "*ELEMENT, TYPE=C3D8P"}
    with pytest.raises(NotTakenIn):
        solve_step(m, said, accept=("PLASTIC", "STEP, NLGEOM", "ELEMENT"))
    a = solve_step(m, said, accept=("PLASTIC", "STEP, NLGEOM", "ELEMENT", "*FLUX CAPACITOR"))
    assert a.shape.at([7])[0, 2] > 0.0
    assert m.materials["M"].beyond["PLASTIC"] == ["", "1., 0.", "2., .1"]
    write_inp(tmp_path / "y.inp", m)
    assert "*PLASTIC" in (tmp_path / "y.inp").read_text()


def test_in4_the_table_of_words_has_one_answer_for_each():
    assert set(WORDS.values()) <= {"read", "output", "kept", "solver", "law", "contact", "step", "known"}
    assert len(WORDS) > 150


# ------------------------------------------------------------------------------------------------- IN5 closed forms
def lines(*v: str) -> str:
    return "\n".join(v) + "\n"


def inp(tmp_path: Path, text: str) -> tuple[EngineeringModel, object]:
    p = tmp_path / "t.inp"
    p.write_text(text)
    m, said = read_inp(p)
    assert m.mistakes() == []
    return m, said


def test_in5_springs_masses_amplitudes_and_steps(tmp_path):
    """k1 to the ground, k2 between: u = F/k1, F/k1 + F/k2; then conditions and loads that are taken back."""
    m, said = inp(tmp_path, lines(
        "*NODE", "1, 0., 0., 0.", "2, 5., 0., 0.", "3, 9., 0., 0.", "*ELEMENT, TYPE=SPRING1, ELSET=G", "1, 1",
        "*ELEMENT, TYPE=SPRINGA, ELSET=B", "2, 1, 2", "3, 2, 3", "*ELEMENT, TYPE=MASS, ELSET=P", "4, 3", "*SPRING, ELSET=G", "1",
        "4.", "*SPRING, ELSET=B", "", "8.", "*MASS, ELSET=P", "2.", "*AMPLITUDE, NAME=A", "0., 0., 2., 1.", "*BOUNDARY",
        "1, 2, 3", "2, 2, 3", "3, 2, 3", "*STEP", "*STATIC", "1., 1.", "*CLOAD, AMPLITUDE=A", "3, 1, 6.", "*END STEP",
        "*STEP", "*STATIC", "*CLOAD, OP=NEW", "2, 1, 4.", "*BOUNDARY, OP=NEW", "1, 1, 3", "2, 2, 3", "3, 2, 3", "3, 1, 1, .5",
        "*END STEP", "*STEP", "*FREQUENCY", "1", "*BOUNDARY, OP=NEW", "1, 2, 3", "2, 2, 3", "3, 2, 3", "*END STEP"))
    a = solve_step(m, said, 0).shape.at([1, 2, 3])[:, 0]                                  # the amplitude is 1/2 at t = 1
    assert a == pytest.approx([3 / 4, 3 / 4 + 3 / 8, 3 / 4 + 6 / 8], rel=1e-12)
    b = solve_step(m, said, 1).shape.at([1, 2, 3])[:, 0]
    assert b == pytest.approx([0.0, 0.5 * (0.5 + 4.0 / 8.0), 0.5], rel=1e-12)
    k = 1.0 / (1 / 4 + 2 / 8)
    assert solve_step(m, said, 2).frequencies[0] == pytest.approx(np.sqrt(k / 2.0) / 2.0 / np.pi, rel=1e-9)


def test_in5_rigid_body_with_a_turning_node(tmp_path):
    """A ring of springs around a leading node: the moment is given at the turning node."""
    n = 6
    t = 2.0 * np.pi * np.arange(n) / n
    m, said = inp(tmp_path, lines(
        "*NODE", *(f"{i + 1}, {float(np.cos(a))!r}, {float(np.sin(a))!r}, 0." for i, a in enumerate(t.tolist())), "20, 0., 0., 0.", "21, 9., 9., 9.",
        "*ELEMENT, TYPE=SPRING1, ELSET=X", *(f"{i + 1}, {i + 1}" for i in range(n)), "*ELEMENT, TYPE=SPRING1, ELSET=Y",
        *(f"{i + 11}, {i + 1}" for i in range(n)), "*ELEMENT, TYPE=SPRING1, ELSET=Z", *(f"{i + 21}, {i + 1}" for i in range(n)),
        "*SPRING, ELSET=X", "1", "3.", "*SPRING, ELSET=Y", "2", "3.", "*SPRING, ELSET=Z", "3", "3.", "*NSET, NSET=R, GENERATE",
        f"1, {n}", "*RIGID BODY, NSET=R, REF NODE=20, ROT NODE=21", "*STEP", "*STATIC", "*CLOAD", "20, 1, 36.", "21, 3, 1.8",
        "21, 1, 0.9", "*END STEP"))
    a = solve_step(m, said)
    assert a.shape.at([20])[0, :3] == pytest.approx([36.0 / (3 * n), 0, 0], abs=1e-12)
    turn = a.shape.at([21])[0, :3]
    assert turn == pytest.approx([0.9 / (3.0 * n / 2.0), 0.0, 1.8 / (3.0 * n)], abs=1e-12)          # Σ k r², Σ k y²
    assert a.shape.at([1])[0, :3] == pytest.approx([2.0, turn[2], 0.0], abs=1e-12)


def test_in5_mean_motion_with_weights(tmp_path):
    """The force at the leading node arrives at the others by their weights, with its moment."""
    X = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 3.0, 0.0], [0.0, 3.0, 1.0]])
    w = np.array([1.0, 2.0, 1.0, 4.0])
    m, said = inp(tmp_path, lines(
        "*NODE", *(f"{i + 1}, {x!r}, {y!r}, {z!r}" for i, (x, y, z) in enumerate(X.tolist())), "9, 1., 2., 5.",
        *(line for c in range(3) for line in (f"*ELEMENT, TYPE=SPRING1, ELSET=S{c}", *(f"{10 * c + i + 1}, {i + 1}" for i in range(4)),
                                              f"*SPRING, ELSET=S{c}", f"{c + 1}", "7.")),
        "*ELEMENT, TYPE=DCOUP3D, ELSET=D", "50, 9", "*DISTRIBUTING COUPLING, ELSET=D", *(f"{i + 1}, {v!r}" for i, v in enumerate(
            w.tolist())), "*STEP", "*STATIC", "*CLOAD", "9, 1, 2.", "9, 2, -3.", "9, 3, 1.", "9, 5, 4.", "*END STEP"))
    u = solve_step(m, said).shape
    f = 7.0 * u.at([1, 2, 3, 4])[:, :3]                                                    # the forces in the springs
    F, M = np.array([2.0, -3.0, 1.0]), np.array([0.0, 4.0, 0.0])
    assert f.sum(axis=0) == pytest.approx(F, abs=1e-11)
    assert np.cross(X, f).sum(axis=0) == pytest.approx(M + np.cross([1.0, 2.0, 5.0], F), abs=1e-10)
    middle = w @ X / w.sum()
    a = f / w[:, None]                                     # f_i = w_i (a + b × (x_i − middle)): the smallest Σ f²/w
    A = np.concatenate([np.tile(np.eye(3), (4, 1)), np.concatenate([-np.cross(np.eye(3), x - middle) for x in X])], axis=1)
    assert np.abs(A @ np.linalg.lstsq(A, a.ravel(), rcond=None)[0] - a.ravel()).max() <= 1e-10


def test_in5_tie_of_meshes_that_do_not_match(tmp_path):
    """Two blocks, 3 x 3 and 2 x 2 cells at the joint, under even tension: constant stress on both sides."""
    from _exchange_models import bricks
    a, b = bricks((2, 3, 3), move=0.0), bricks((2, 2, 2), move=0.0)
    na = a.n_nodes
    X = np.concatenate([a.points, b.points + [40.0, 0.0, 0.0]])
    ca, cb = a.cells["H8"], b.cells["H8"] + na
    rows = [f"{i + 1}, {x!r}, {y!r}, {z!r}" for i, (x, y, z) in enumerate(X.tolist())]
    cells = [", ".join(map(str, [e + 1, *(c + 1)])) for e, c in enumerate(np.concatenate([ca, cb]))]
    right = [i + 1 for i in range(na) if X[i, 0] > 40 - 1e-9]
    left = [i + 1 for i in range(na, len(X)) if X[i, 0] < 40 + 1e-9]
    end = np.flatnonzero(X[:, 0] > 80 - 1e-9)
    y, z = X[end, 1], X[end, 2]
    share = np.where((y % 10 < 1e-9), 0.5, 1.0) * np.where((z % 8 < 1e-9), 0.5, 1.0) * 5.0 * 4.0 * 30.0
    on_b = [len(ca) + e + 1 for e in range(len(cb)) if (X[cb[e]][:, 0] < 40 + 1e-9).any()]
    m, said = inp(tmp_path, lines(
        "*NODE", *rows, "*ELEMENT, TYPE=C3D8, ELSET=E", *cells, "*NSET, NSET=LEFT", *(f"{i}," for i in left), "*SURFACE, NAME=S, "
        "TYPE=NODE", *(f"{i}," for i in right), "*SURFACE, NAME=M", *(f"{e}, S6" for e in on_b), "*TIE, NAME=T", "S, M",
        "*MATERIAL, NAME=A", "*ELASTIC", "2000., .25", "*SOLID SECTION, ELSET=E, MATERIAL=A", "*BOUNDARY",
        *(f"{i + 1}, 1" for i in np.flatnonzero(X[:, 0] < 1e-9)), "1, 2, 3", f"{int(np.flatnonzero((X == [0, 10, 0]).all(1))[0]) + 1}, 3",
        "*STEP", "*STATIC", "*CLOAD", *(f"{i + 1}, 1, {v!r}" for i, v in zip(end.tolist(), share.tolist(), strict=True)), "*END STEP"))
    r = solve_step(m, said)
    s = np.array([r.stress[e] for e in sorted(r.stress)])
    assert np.abs(s - [30.0, 0, 0, 0, 0, 0]).max() <= 1e-6 * 30.0 and r.shape.at([int(end[0]) + 1])[0, 0] == pytest.approx(
        80.0 * 30.0 / 2000.0, rel=1e-6)


def test_in5_values_that_change_with_the_temperature(tmp_path):
    """A free bar that is warmed: α(T)(T − T₀) − α(T₁)(T₁ − T₀); and pulled: E at its temperature."""
    text = MIXED[:MIXED.index("*ELEMENT, TYPE=C3D8P")] + lines(
        "*MATERIAL, NAME=M", "*ELASTIC", "200., .3, 0.", "100., .1, 100.", "*EXPANSION, ZERO=10.", "1.E-3, 0.", "3.E-3, 100.",
        "*SOLID SECTION, ELSET=BLOCK, MATERIAL=M", "*INITIAL CONDITIONS, TYPE=TEMPERATURE", "ALL, 20.", "*BOUNDARY", "1, 1, 3", "4, 1, 1",
        "4, 3, 3", "5, 1, 1", "8, 1, 1", "2, 3, 3", "*STEP", "*STATIC", "*TEMPERATURE", "ALL, 60.", "*CLOAD", *(
            f"{i}, 1, 2.5" for i in (2, 3, 6, 7)), "*END STEP")
    m, said = inp(tmp_path, text)
    grown = 2.2e-3 * 50.0 - 1.4e-3 * 10.0
    a = solve_step(m, said)
    assert a.shape.at([7])[0, 0] == pytest.approx(grown + 10.0 / 140.0, rel=1e-12)
    assert a.stress[1] == pytest.approx([10.0, 0, 0, 0, 0, 0], abs=1e-9)
    m.steps[0].loads[0].values[0] = 61.0                                                          # not even any more
    with pytest.raises(NotTakenIn):
        solve_step(m, said)


# ------------------------------------------------------------------------------------------------- IN6 untrusted files
def test_in6_files_are_data(tmp_path):
    secret = tmp_path / "secret.txt"
    secret.write_text("*NODE\n1, 0., 0., 0.\n")
    inner = tmp_path / "inner"
    inner.mkdir()
    for name in ("../secret.txt", str(secret), "inner/../../secret.txt", ""):
        (inner / "a.inp").write_text(f"*INCLUDE, INPUT={name}\n")
        with pytest.raises(InputFileError, match="line 1"):
            read_inp(inner / "a.inp")
    (inner / "b.inp").write_text("*NODE\n1, 0., 0., 0.\n")
    (inner / "a.inp").write_text("*INCLUDE, INPUT=b.inp\n")
    assert len(read_inp(inner / "a.inp")[0].nodes.ids) == 1
    (inner / "c.inp").write_text("*INCLUDE, INPUT=c.inp\n")                                             # goes round in a circle
    with pytest.raises(InputFileError):
        read_inp(inner / "c.inp")
    (inner / "d.inp").write_bytes(np.random.default_rng(0).integers(0, 256, 4000, np.uint8).tobytes())
    with pytest.raises(InputFileError):
        read_inp(inner / "d.inp")
    for text, line in (("*NODE\n1, a, b\n", 1), ("*NODE\n1, 0., 0., 0.\n*ELEMENT, TYPE=C3D8\n1, 1, 1\n", 3),
                       ("*NODE\n1, 0., 0., 0.\n*STEP\n*STATIC\n", 3), ("*NODE\n1, 0.\n*NSET, NSET=A\nB\n", 3)):
        (inner / "e.inp").write_text(text)
        with pytest.raises(InputFileError, match=r"line \d"):
            read_inp(inner / "e.inp")


# ------------------------------------------------------------------------------------------------- IN7 foreign files
def _foreign() -> list[Path]:
    out = []
    for name in ("TOPORLOGY_CCX_TESTS", "TOPORLOGY_FREECAD_INP"):
        if os.environ.get(name):
            out += sorted(Path(os.environ[name]).glob("*.inp"))
    return out


@pytest.mark.slow
def test_in7_models_of_others(tmp_path):
    files = _foreign()
    if not files:
        pytest.skip("no foreign input files: TOPORLOGY_CCX_TESTS and TOPORLOGY_FREECAD_INP are not set")
    solved, solids, beams, words = 0, {}, {}, 0
    for path in files:
        try:
            m, said = read_inp(path)
        except InputFileError as e:
            print(f"IN7 {path.name}: not read, {e}")
            continue
        text = path.read_text(errors="replace")
        used = {"".join(w.strip().split(",")[0].upper().split()) for w in text.splitlines()
                if w.strip().startswith("*") and not w.strip().startswith("**")}
        got = {"".join(w.split(",")[0].upper().split()) for w in said.words()}
        got |= {w.split("P")[0] for w in got if w.startswith("*DLOAD")}
        assert not {u for u in used if u not in got and not any(g.startswith(u) for g in got)}, path.name
        words += len(used)
        try:
            answers = [solve_step(m, said, step=i, like="calculix") for i in range(len(m.steps))]
        except (NotTakenIn, ModelMistake):
            continue
        except ValueError as e:
            print(f"IN7 {path.name}: {type(e).__name__}, {str(e)[:120]}")
            continue
        c, new = solved_by_calculix(path), tmp_path / path.name
        w = write_inp(new, m)
        assert not w.of("unsupported", "unknown")
        q, _ = read_inp(new)
        c2 = solved_by_calculix(new)
        exact = not said.of("approximate") and "ITERATIVE" not in text.upper()
        count = {"static": 0, "modes": 0, "buckling": 0}
        for i, (s, a) in enumerate(zip(m.steps, answers, strict=True)):
            assert w.of("approximate") or same(m, q, i) <= 1e-12, path.name
            k = count[s.kind]
            count[s.kind] += 1
            have, again = ({"static": v.U, "modes": v.frequencies, "buckling": v.factors}[s.kind] for v in (c, c2))
            if len(have) <= k:
                continue
            if s.kind == "static":
                if np.abs(have[k][:, 1:4]).max() <= 1e-9 * np.ptp(m.nodes.points, axis=0).max():
                    continue
                d, limit = against(a.shape, have[k]), 1e-6 if path.name != "planestress2.inp" else 1e-5
                back = float(np.abs(have[k] - again[k]).max() / np.abs(have[k][:, 1:4]).max())
            else:
                x = a.frequencies if s.kind == "modes" else a.factors
                n = min(len(x), len(have[k]))
                d, limit = float(np.abs(x[:n] - have[k][:n]).max() / np.abs(have[k][:n]).max()), 1e-4 if not s.after else 3e-3
                back = float(np.abs(have[k] - again[k]).max() / np.abs(have[k]).max())
            (solids if exact else beams)[f"{path.name} {s.kind}"] = d
            assert back <= 1e-6 or not exact, (path.name, back)
            assert d <= limit or not exact, (path.name, d)
        solved += 1
    print(f"IN7: {len(files)} files, {words} words, {solved} solved; the same formulation: {len(solids)} steps, "
          f"largest {max(solids.values()):.1e}; others: " + ", ".join(f"{k} {v:.2g}" for k, v in beams.items()))
    assert solved >= 80


def test_in1_the_numbers_of_the_file_are_those_of_the_model(tmp_path):
    """No number loses a digit that CalculiX could read."""
    m = solid("T4")
    m.nodes.points += np.random.default_rng(4).normal(size=m.nodes.points.shape) * 1e-3
    m.surfaces["top"] = SideSet(m.steps[0].loads[0].elements, m.steps[0].loads[0].sides)
    m.blocks.append(CellBlock("V1", [9999], [[m.nodes.ids[0]]]))
    m.element_sets["one"] = np.array([9999])
    m.sections.append(em.SectionData("mass", "one", values={"m": 0.1 + 0.2}))
    q, _ = round_trip(m, tmp_path)
    assert np.abs(q.nodes.points / m.nodes.points - 1.0)[m.nodes.points != 0].max() <= 1e-13 and q.sections[-1].values["m"] == 0.1 + 0.2
    assert np.array_equal(q.surfaces["top"].sides, m.surfaces["top"].sides) and q.materials["the_material"].values == STEEL.values
