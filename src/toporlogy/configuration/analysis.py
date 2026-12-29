"""A stress analysis from one file: ``python -m toporlogy analyse FILE``.

The file says what the part is, how it is meshed, what holds it, what loads it and what the user wants to know::

    name: lug
    units: {length: mm, force: N}             # then values may have units: 210 GPa, 5 kN, 7850 kg/m^3
    part:
      type: extruded                          # rectangle, box, drawing, extruded, revolved, solid, file
      outline: {type: rectangle, lo: [0, 0], hi: [80, 40], names: [bottom, right, top, left], radii: 5}
      holes: [{type: circle, centre: [60, 20], radius: 8, name: bore}]
      height: 10
      n: 3
    mesh: {size: 6, element: T10, near: {bore: 2}}
    material: {E: 210 GPa, nu: 0.3, yield: 355 MPa}
    supports: [{type: fixed, where: left}]
    loads:
      pull: [{type: bearing, where: bore, force: [5 kN, 0, 0]}]
      up: [{type: bearing, where: bore, force: [0, 2 kN, 0]}]
    combinations: {ultimate: {pull: 1.5, up: 1.5}}
    solve: {error: 0.05, peak: 0.03}          # refine the mesh until the estimated errors are this small
    limits: [{stress: von_mises, upper: 355 MPa, safety: 1.5}]
    assumptions: {rigid_supports: the wall is 200 mm of concrete}

**Assumptions.** The report says what the calculation takes for granted (:mod:`toporlogy.execution.assumed`). Whether
displacements are small, the material stays elastic and so on is calculated; what the program cannot know is left open,
and ``assumptions`` may give a reason for it.

**Plane parts** (``rectangle``, ``drawing``, plane cells of a file) are in plane stress; ``plane: strain`` and
``plane: axisymmetric`` say otherwise. An axisymmetric part is half of the section of a body of revolution: x is the
distance from the axis x = 0, y runs along it, the stress ``zz`` is around it, and forces are those of the whole turn.

**Fields.** Pressure, traction, temperature and heat flux take ``field: "0.2 * (30 - z)"`` instead of a number: a
formula of the place (:mod:`toporlogy.configuration.formulas`) in the units of the file.

**Cuts and lines.** ``results: [{section: [40, 0, 0], normal: x}]`` gives the force and the moment that pass through a
cut, ``{line: [[50, 0], [58, 0]]}`` the membrane and bending parts of the stress through a wall. A limit on a line
judges these parts, which have a value also beside a sharp corner (:mod:`toporlogy.fem.mesh.sections`).

**Heat.** Conduction, alone or as a load. Faces that are not named are insulated::

    material: {E: 210 GPa, nu: 0.3, alpha: 1.2e-5, k: 45 W/m/K}
    heat:
      boundaries:
        - {type: temperature, where: left, value: 400 K}
        - {type: convection, where: [top, right], h: 80 W/m^2/K, ambient: 293 K}
        - {type: flux, where: bore, value: 2e4 W/m^2}
      reference: 293 K                        # the temperature at which the part has no stress
    loads: {hot: [{type: temperature, from: heat}]}

``k`` may depend on temperature, ``k: {table: [[20 degC, 45 W/m/K], [400 degC, 38 W/m/K]]}`` or
``k: {law: "@al_6061_t6.k"}``; so may ``alpha`` (the free strain is its integral from ``reference``), ``E`` and
``yield``. The part has one stiffness in one analysis, that of the time which its loads name; a cell has the mean of the
modulus over its points. With ``start`` and ``time`` the temperatures are followed in time; the material needs its
density and its specific heat ``c``, and a load names a time of the report
(:mod:`toporlogy.fem.mesh.heat_model`)::

    heat: {boundaries: …, start: 293 K, time: {step: 0.5 s, report: {warm: 10 s, end: 5 min}}, reference: 293 K}
    loads: {warm: [{type: temperature, from: warm}], end: [{type: temperature, from: end}]}

**A material from the catalogue.** ``material: {catalog: al_6061_t6}`` takes E, nu, rho, alpha, k, the yield stress and
the strength of a record with traceable sources (:mod:`toporlogy.core.material_data`; ``basis: B`` for the B-basis
strengths), with ``at: 77 K`` those that have a law at that temperature. What the record does not know is left out and
said, a value that the file gives beside it is refused, and the results repeat every number with its source.

**A material from a card.** ``material: {card: runs/rubber/card.yaml}`` takes the law and its numbers from a material
card (:mod:`toporlogy.optimization.material_cards`), as ``toporlogy calibrate`` writes one from the tests of a material.
The results repeat the numbers with their class and error bar and the digest of the card. A history says where the part
is deformed farther than the tests of the card went.

**A history.** Materials that yield or stretch far, and loads that come and go. Every load case gets a course over
time, results and limits are about the times in ``report``, which take the place of the load cases::

    material: {E: 210 GPa, nu: 0.3, yield: 240 MPa, law: {type: j2, hardening: 1 GPa}}
    loads: {pull: [{type: force, where: right, force: [90 kN, 0]}]}
    history:
      loads: {pull: {table: [[0, 0], [1, 1], [2, 0]]}}       # or {ramp: 1}, {hold: true}
      step: 0.1
      report: {loaded: 1, unloaded: 2}
      large: false                            # true: laws of finite strain, pressures that turn with their faces
    limits: [{strain: plastic, upper: 0.02}, {stress: von_mises, upper: 200 MPa, cases: [unloaded]}]

Time only puts the loads in order. A history that does not converge ends where it is; what comes after that is not
calculated in another way (:mod:`toporlogy.fem.mesh.part_history`), unless the file asks for it: ``beyond: {case: pull,
displacement: 20}`` goes on after the last time with the factor of that load as an unknown, over the limit load and
down behind it, until a node has moved by 20 mm. This gives two more states, ``limit of pull`` and ``beyond, pull``.
The temperatures of heat in time go into a history as one load case for each of its times, with courses that hand over
from one to the next, ``{a: {table: [[0, 0], [2, 1], [20, 0]]}, b: {table: [[2, 0], [20, 1]]}}``.

**Buckling, and vibrations under load.** ``buckling: [{case: push, modes: 3}]`` finds the factors of a load case or a
combination at which the part buckles; ``held: weight`` names a case that is there all the time with its full size. A
limit asks for the smallest one that is allowed: ``{buckling: push, lower: 3}``. ``modes: 4`` gives natural frequencies
of the part without loads, ``modes: {number: 4, under: pull}`` those while a case acts
(:mod:`toporlogy.fem.mesh.stability`).

**Loads that swing.** ``response: [{name: shaker, load: push, from: 10, to: 500, damping: 0.02, watch: [{at: [0, 0,
80], along: z}]}]``: the loads of a case act as F cos(2πft), or with ``base: {along: z, acceleration: 9.81}`` in place
of ``load`` everything that holds the part moves. The largest amplitude of the band is enclosed, not picked from a
sweep, and the stresses at the resonances are calculated (:mod:`toporlogy.execution.vibration`).

**Stresses from its making.** ``residual: [{file: weld.csv}]`` or ``[{region: weld, xx: 250 MPa}]`` gives the part
stresses before the loads of a history (:mod:`toporlogy.configuration.measured_section`). It finds its balance with them
first, and the result says how much of the given field was left.

**A part that is not straight.** ``imperfection: [{case: push, shape: 1, size: 0.5 mm}]`` moves the drawn part by its
first buckling shape under a load case, 0.5 mm where it moves most, before a history with ``large: true`` starts. The
history then ends at the load that the crooked part does not carry any more
(:func:`toporlogy.fem.mesh.stability.deviated`). ``imperfection: [{file: scan.csv, where: outside}]`` moves it to where
it was measured (:mod:`toporlogy.configuration.measured_section`).

**Work that heats the part.** ``history: {…, heating: {share: 0.9}}`` lets the heat of the section ``heat`` go along
with the history: 0.9 of the plastic work becomes heat, a pull makes the part colder and pressure warmer (Kelvin), and
the temperatures strain it in the same step (:mod:`toporlogy.fem.mesh.self_heating`). ``heating: true`` takes what the
law of the material loses, as a viscoelastic one does.

**Heat that shines and heat across joints.** ``heat.boundaries: [{type: radiation, where: outside, emissivity: 0.8,
surroundings: 20 degC}]`` for faces that see only what is around the part. ``{type: room, faces: [{where: heater,
emissivity: 0.9}, {where: wall, emissivity: 0.3}]}`` for faces that see each other, with ``surroundings`` for what their
openings show (:mod:`toporlogy.fem.mesh.radiation`). ``heat.joints: [{from: chip.bottom, to: sink.top, h: 8000
W/m^2/K}]`` lets heat pass between parts that touch.

**Strength.** ``material: {…, strength: {tension: 240 MPa, compression: 820 MPa}}`` and a limit ``{failure:
mohr_coulomb, safety: 2}`` compare every place with the strengths of its own material. The value is the index of
:mod:`toporlogy.optimization.strength`: 1 where the material fails, and its inverse the factor by which the loads may
grow. Without strengths ``von_mises`` and ``tresca`` take ``yield``. A strength that is missing makes the verdict
UNVERIFIED.

**Life.** ``material: {…, fatigue: {strength: 210 MPa, life: 2e6, k: 6, range: [1e4, 1e7], mean: swt}}`` is the life
curve of the material and ``fatigue: {duty: {blocks: [{cycles: 5000, loads: {pull: [0.1, 1]}}, …]}}`` a programme of
factors of the load cases that comes again and again; ``limits: [{life: duty, lower: 400, safety: 4}]`` asks how often
(:mod:`toporlogy.configuration.fatigue_section`).

**Places.** ``where`` is the name of a side, face or set, a list of names, or a mapping: ``{x: min}``, ``{y: 12.5}``,
``{z: [0, 5]}``, ``{x: [80, max]}``, ``{set: bore, z: 5}`` (all given conditions together) or
``{shape: {type: cylinder, …}}`` for the faces on the surface of a shape. Several parts:
``parts: {plate: {…}, pin: {…}}``; their sets are ``plate.left``, ``pin.bore`` and so on, their regions ``plate``,
``pin``; what touches needs a ``tie``.

This module reads and checks the file (every error with its place) and builds meshes and models;
:mod:`toporlogy.execution.analyse` runs them and writes the results.
"""
from __future__ import annotations

import hashlib
import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from toporlogy.configuration import units as units_module
from toporlogy.configuration.assumptions import OF_AN_ANALYSIS
from toporlogy.configuration.drawings import POSITIVE, SIDES, line_of, read_mapping, read_outline, typed
from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.fatigue_section import BLOCK, LIFE_CURVE, PROGRAMME, read_curve, read_programmes
from toporlogy.configuration.growth_section import GROWTH, GROWTH_LAW, RETARDATION, read_growth, read_growth_law
from toporlogy.configuration.motion_section import MOTION, MOTION_DAMPING, MOTION_WATCH, read_motions
from toporlogy.configuration.modal_test_section import (
    MODAL_TEST,
    MODAL_TEST_NOISE,
    MODAL_TEST_POINT,
    MODAL_TEST_TAPS,
    read_modal_tests,
)
from toporlogy.configuration.formulas import Formula
from toporlogy.configuration.measured_section import STRESS_NAMES, Stresses, read_deviation, read_stresses
from toporlogy.configuration.registry import REGISTRY, BuildContext, ConfigError, Param, join, suggest
from toporlogy.configuration.resolve import read_config
from toporlogy.configuration.scatter_section import SCATTER, SCATTER_TABLE, read_scatter
from toporlogy.configuration.values import (
    DIM,
    DIRECTION,
    TURNS,
    Name,
    Number,
    Numbers,
    OfTemperature,
    Rows,
    Table,
    Word,
    Words,
    axis_letters,
    misfits,
)
from toporlogy.core import drawing as dr
from toporlogy.core.bolted_joint import torque_preload
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48, hill48_from_ratios, hill48_from_yields, hill_axes
from toporlogy.core.digest import digest
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.heat_transfer import STEFAN_BOLTZMANN
from toporlogy.core.hyperelastic import ArrudaBoyce, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.material_data import ENGINEERING_MATERIALS, PROPERTY_UNITS
from toporlogy.core.properties import PiecewiseLinear, PropertyFunction
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mechanisms import SolveResidualError
from toporlogy.fem.mesh import goals
from toporlogy.fem.mesh.cad import SHAPES, CadSolid, cad_mesh, cad_solid
from toporlogy.fem.mesh.files import read_mesh, renamed
from toporlogy.fem.mesh.goals import Goal
from toporlogy.fem.mesh.heat_model import HeatModel, HeatSolution
from toporlogy.fem.mesh.kernels import NEARLY_CONSTANT_VOLUME, DegenerateElementError, InvertedElementError
from toporlogy.fem.mesh.mesh import MIDDLE, Mesh, box, bubbled, rectangle
from toporlogy.fem.mesh.model import (DILATATIONS, PLANES, Elastic, ElasticModel, ModelError, OnMesh, cut_open,
                                      interface_facets)
from toporlogy.fem.mesh.nonlinear_heat import CAPACITY_UNITS, CONDUCTIVITY_UNITS
from toporlogy.fem.mesh.part_history import Beyond, Course, HistorySolution, PartHistory
from toporlogy.fem.mesh.nested import halved
from toporlogy.fem.mesh.planar import MeshingError, SizeField, TooManyCells, mesh_outline
from toporlogy.fem.mesh.sections import layer_of, points_through
from toporlogy.fem.mesh.self_heating import SelfHeating
from toporlogy.fem.mesh.crack_front import open_crack
from toporlogy.fem.mesh.directions import fixed_frame, stiffness_of_fibres, wall_frames
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined, revolve
from toporlogy.fem.mesh.wall import wall_along
from toporlogy.fem.resonance import ORDERS
from toporlogy.fem.mesh.stuffing import tetrahedra
from toporlogy.optimization import calibration
from toporlogy.optimization.material_cards import load_material_card
from toporlogy.optimization.strength import CRITERIA

__all__ = ["Analysis", "ANALYSIS_KEYS", "GOALS", "LIMITS", "MODES", "RESULTS", "SECTIONS", "TABLES", "MeshProblem",
           "place_text", "read_analysis", "select", "support_name", "touching"]

_L, _P = "length", "force/length^2"

ANALYSIS_KEYS = ("name", "schema_version", "units", "part", "parts", "plane", "thickness", "mesh", "material",
                 "materials", "cracks", "points", "supports", "connections", "heat", "loads", "combinations", "history",
                 "fatigue", "growth", "solve", "modes", "modal_test", "response", "motion", "buckling", "breaking",
                 "imperfection", "residual", "results", "limits", "scatter", "assumptions", "output")


STRESSES = ("von_mises", "tresca", "max_principal", "min_principal", "mean", "xx", "yy", "zz", "yz", "xz", "xy",
            "normal", "shear", "s11", "s22", "s12")
OWN_STRESSES = STRESSES[-3:]
"""Stresses in the axes of a material that has directions of its own, along its layer; those between layers are of a
``joint``."""
JOINTS = ("shear", "normal")
_TOUGHNESS = "force/length^1.5"
ON_A_PLANE = ("normal", "shear")
"""Stresses that belong to a plane through the point; its normal is ``direction``."""
LINE_STRESSES = ("von_mises", "max_principal", "min_principal", "through", "along", "across")
"""Of a line through a wall; the last three are the normal stresses in its own axes."""
STRAINS = ("plastic",)
"""The equivalent plastic strain, of a law that yields."""
FAILURES = tuple(k for k in CRITERIA if k != "tsai_wu")
"""Criteria of failure for materials that are the same in all directions (:mod:`toporlogy.optimization.strength`)."""
ONE_STRENGTH = ("von_mises", "tresca")
"""Those that do not tell tension from compression."""
COMPONENTS = ("size", "x", "y", "z")
TAKES = ("max", "min", "mean")
YIELDING = ("j2", "chaboche", "hill")
"""Laws with a plastic strain; the others are for large elastic strains."""
MODES = 500
"""Most natural frequencies of one run."""
STEPS = 100_000
"""Most steps of heat in time."""

_ANY, _NOT_NEGATIVE = Number(), Number(least=0.0)
_EMISSIVITY, _PER_KELVIN_4 = Number(above=0.0, most=1.0), (0, 1, -3, -4)                    # of W/(m² K⁴): length, mass
_LOSS = Number(above=0.0, most=2.0)
_COUNT, _SHARE = Number(least=1, most=100_000, whole=True), Number(above=0.0, below=1.0)
_VECTOR, _MOVED, _CASES = Numbers(DIM), Numbers(DIM, some=True), Words()
_TEXT, _LINE = Name(), Rows(Numbers(DIM), 2, 2)
_MOTIONS = ("ux", "uy", "uz", "rx", "ry", "rz")


def _motions(value: Any, path: str) -> list[str] | str:
    """Motions of a reference point: ``all``, one, or a list."""
    return "all" if value == "all" else [Word(_MOTIONS)(v, path) for v in Words()(value, path)]


def _face_numbers(value: Any, path: str) -> dict[str, list[int]]:
    """Name → number of a face, or several."""
    if not isinstance(value, Mapping) or not value:
        raise ConfigError(f"expected a mapping name → number of a face or list of numbers, got {value!r}", path)
    whole = Number(least=1, whole=True)
    return {str(k): [int(whole(n, join(path, str(k)))) for n in (v if isinstance(v, list) else [v])]
            for k, v in value.items()}


_MODULUS, _MODULI = _p("kappa", ..., POSITIVE, _P), Numbers(None, POSITIVE)
TABLES: dict[str, dict[str, dict[str, Param]]] = {
    "part": {
        "rectangle": _table(_p("size", ..., Numbers(2, POSITIVE), _L), _p("cells", ..., Numbers(2, _COUNT)),
                            _p("origin", None, Numbers(2), _L)),
        "box": _table(_p("size", ..., Numbers(3, POSITIVE), _L), _p("cells", ..., Numbers(3, _COUNT)),
                      _p("origin", None, Numbers(3), _L)),
        "drawing": SIDES,
        "extruded": {**SIDES, **_table(_p("height", None, POSITIVE, _L), _p("n", 1, _COUNT), _p("layers", None, list),
                                       _p("start", 0.0, _ANY, _L))},
        "wall": _table(_p("line"), _p("thickness", None, POSITIVE, _L), _p("through", 1, _COUNT),
                       _p("plies", None, list),
                       _p("height", ..., POSITIVE, _L), _p("n", None, _COUNT), _p("start", 0.0, _ANY, _L)),
        "revolved": {**SIDES, **_table(_p("angle", 360.0, Number(above=0.0, most=360.0)), _p("n", 24, _COUNT))},
        "solid": _table(_p("shapes"), _p("faces", None, Table(None, "shape")),
                        _p("bounds", None, Rows(Numbers(3), 2), _L), _p("sharp", 40.0, Number(above=0.0, below=180.0))),
        "file": _table(_p("path", ..., _TEXT), _p("scale", 1.0, POSITIVE), _p("names", None, Table(_TEXT, "new name"))),
        "step": _table(_p("path", ..., _TEXT), _p("scale", 1.0, POSITIVE), _p("names", None, _face_numbers)),
    },
    "support": {
        "fixed": _table(_p("where"), _p("components", "all", axis_letters), _p("name", None, _TEXT)),
        "roller": _table(_p("where"), _p("name", None, _TEXT)),
        "floor": _table(_p("where"), _p("normal", None, DIRECTION), _p("gap", 0.0, Number(least=0.0), _L),
                        _p("friction", 0.0, Number(least=0.0, most=2.0)), _p("name", None, _TEXT)),
        "springs": _table(_p("where"), _p("normal", 0.0, _NOT_NEGATIVE, "force/length^3"),
                          _p("tangential", 0.0, _NOT_NEGATIVE, "force/length^3")),
        "point": _table(_p("point", ..., _TEXT), _p("components", "all", _motions),
                        _p("stiffness", None, Table(POSITIVE, "stiffness")), _p("name", None, _TEXT)),
    },
    "connection": {
        "tie": _table(_p("from"), _p("to"), _p("tol", None, POSITIVE, _L),
                      _p("method", "mortar", Word(("mortar", "nodes")))),
        "cyclic": _table(_p("low"), _p("high"), _p("degrees", ..., _ANY), _p("axis", "z", DIRECTION)),
        "contact": _table(_p("from"), _p("to"), _p("name", None, _TEXT),
                          _p("friction", 0.0, Number(least=0.0, most=2.0)), _p("gap", 0.0, _ANY, _L),
                          _p("within", None, POSITIVE, _L), _p("sliding", "small", Word(("small", "finite")))),
        "bolt": _table(_p("name", ..., _TEXT), _p("between", None, Words(2)), _p("cut", None, _TEXT),
                       _p("force", None, _ANY, "force"),
                       _p("shortening", None, _ANY, _L), _p("case", None, _TEXT),
                       _p("torque", None, POSITIVE, "force*length"), _p("diameter", None, POSITIVE, _L),
                       _p("nut_factor", None, Number(above=0.0, most=1.0))),
        "joint": _table(_p("points", ..., Words(2)), _p("free", [], _motions)),
        "spring": _table(_p("points", ..., Words(2)), _p("stiffness", ..., Table(POSITIVE, "stiffness"))),
    },
    "load": {
        "pressure": _table(_p("where"), _p("value", None, _ANY, _P), _p("field", None, _TEXT)),
        "traction": _table(_p("where"), _p("value", None, _VECTOR, _P), _p("field", None, Words())),
        "force": _table(_p("where"), _p("force", None, _VECTOR, "force"),
                        _p("moment", None, Numbers(TURNS), "force*length"), _p("about", None, _VECTOR, _L)),
        "hydrostatic": _table(_p("where"), _p("density", ..., POSITIVE, "mass/length^3"), _p("level", ..., _ANY, _L),
                              _p("g", ..., POSITIVE, "length/time^2"), _p("up", None, _MOVED)),
        "bearing": _table(_p("where"), _p("force", ..., _MOVED, "force")),
        "gravity": _table(_p("acceleration", ..., _VECTOR, "length/time^2")),
        "spin": _table(_p("rate", ..., _ANY, "1/time"), _p("axis", "z", DIRECTION), _p("point", None, _VECTOR, _L)),
        "temperature": _table(_p("change", None, _ANY, "temperature difference"), _p("field", None, _TEXT),
                              _p("from", None, _TEXT)),
        "displacement": _table(_p("where"), _p("components", "all", axis_letters), _p("value", ..., Numbers(), _L),
                               _p("name", None, _TEXT)),
        "point": _table(_p("point", ..., _TEXT), _p("force", None, _VECTOR, "force"),
                        _p("moment", None, Numbers(TURNS), "force*length")),
    },
    "law": {
        "j2": _table(_p("hardening", 0.0, _NOT_NEGATIVE, _P), _p("saturation", None, POSITIVE, _P),
                     _p("rate", None, POSITIVE)),
        "chaboche": _table(_p("C", ..., Numbers(None, _NOT_NEGATIVE), _P),
                           _p("gamma", ..., Numbers(None, _NOT_NEGATIVE)), _p("Q", 0.0, _ANY, _P),
                           _p("b", 0.0, _NOT_NEGATIVE)),
        "hill": _table(_p("hardening", 0.0, _NOT_NEGATIVE, _P), _p("saturation", None, POSITIVE, _P),
                       _p("rate", None, POSITIVE), _p("across", None, POSITIVE, _P), _p("between", None, POSITIVE, _P),
                       _p("angle", 45.0, Number(above=0.0, below=90.0)), _p("r", None, Numbers(3, POSITIVE)),
                       _p("coefficients", None, Numbers(6)), _p("axis", "x", DIRECTION), _p("normal", None, DIRECTION)),
        "mooney_rivlin": _table(_p("C10", ..., POSITIVE, _P), _p("C01", 0.0, _NOT_NEGATIVE, _P), _MODULUS),
        "yeoh": _table(_p("C10", ..., POSITIVE, _P), _p("C20", 0.0, _ANY, _P), _p("C30", 0.0, _NOT_NEGATIVE, _P),
                       _MODULUS),
        "gent": _table(_p("mu", ..., POSITIVE, _P), _p("Jm", ..., POSITIVE), _MODULUS),
        "arruda_boyce": _table(_p("mu", ..., POSITIVE, _P), _p("N", ..., Number(above=1.0)), _MODULUS),
        "ogden": _table(_p("mu", ..., _MODULI, _P), _p("alpha", ..., Numbers()), _MODULUS),
    },
    "boundary": {
        "temperature": _table(_p("where"), _p("value", None, _ANY, "temperature"), _p("field", None, _TEXT),
                              _p("name", None, _TEXT)),
        "convection": _table(_p("where"), _p("h", ..., POSITIVE, "power/length^2/temperature"),
                             _p("ambient", ..., _ANY, "temperature"), _p("name", None, _TEXT)),
        "flux": _table(_p("where"), _p("value", None, _ANY, "power/length^2"), _p("field", None, _TEXT),
                       _p("name", None, _TEXT)),
        "radiation": _table(_p("where"), _p("emissivity", ..., _EMISSIVITY),
                            _p("surroundings", ..., _ANY, "temperature"), _p("name", None, _TEXT)),
        "room": _table(_p("faces", ..., list), _p("surroundings", None, _ANY, "temperature"), _p("name", None, _TEXT)),
    },
}
ONE_OF = {"pressure": ("value", "field"), "traction": ("value", "field"), "temperature": ("change", "field", "from"),
          "boundary temperature": ("value", "field"), "boundary flux": ("value", "field")}
"""Entries that need exactly one of these keys."""
_HEAT = _table(_p("boundaries", [], list), _p("joints", [], list), _p("source", None),
               _p("reference", None, _ANY, "temperature"), _p("start", None, _ANY, "temperature"), _p("time", None))
_FACE_OF_A_ROOM = _table(_p("where"), _p("emissivity", ..., _EMISSIVITY))
_HEAT_JOINT = _table(_p("from"), _p("to"), _p("h", ..., POSITIVE, "power/length^2/temperature"),
                     _p("name", None, _TEXT))
_TIME = _table(_p("step", ..., POSITIVE, "time"), _p("report", ..., Table(POSITIVE.of("time"), "time")))
_SOURCE = _table(_p("value", None, _ANY, "power/length^3"), _p("field", None, _TEXT), _p("region", None, _TEXT))

_MESH = _table(_p("size", None, POSITIVE, _L), _p("element", None, _TEXT),
               _p("near", None, Table(POSITIVE, "size"), _L),
               _p("growth", 0.3, POSITIVE), _p("arc", None, Number(least=0.5, most=120.0)),
               _p("layers", 2.0, Number(least=0.0, most=100.0)), _p("min_angle", 28.0, Number(least=0.0, most=33.0)),
               _p("program", None, Word(("own", "gmsh"))), _p("thin", False, bool))
_MATERIAL = _table(_p("E", None, OfTemperature(), _P), _p("nu", None, Number(above=-1.0, below=0.5)),
                   _p("rho", 0.0, _NOT_NEGATIVE, "mass/length^3"),
                   _p("alpha", 0.0, OfTemperature(_ANY), "1/temperature"),
                   _p("yield", None, OfTemperature(), _P),
                   _p("k", None, OfTemperature(axes=True), "power/length/temperature"),
                   _p("c", None, OfTemperature(), "energy/mass/temperature"),
                   _p("law", None), _p("orthotropic", None),
                   _p("strength", None), _p("fatigue", None), _p("growth", None), _p("fracture", None),
                   _p("catalog", None, _TEXT),
                   _p("card", None, _TEXT),
                   _p("at", None, POSITIVE, "temperature"), _p("basis", "A", Word(("A", "B"))))
_STRENGTH = _table(_p("tension", None, POSITIVE, _P), _p("compression", None, POSITIVE, _P), _p("basis", None, _TEXT))
_POINT = _table(_p("where"), _p("at", None, _VECTOR, _L), _p("rigid", True, bool), _p("mass", None, POSITIVE, "mass"),
                _p("inertia", None, Numbers(None, _NOT_NEGATIVE), "mass*length^2"))
_SOLVE = _table(_p("method", "auto", Word(("auto", "direct", "iterative"))), _p("error", None, _SHARE),
                _p("peak", None, _SHARE), _p("goal", None), _p("rounds", 12, _COUNT),
                _p("max_cells", 200_000, Number(least=1, whole=True)), _p("dilatation", "auto", Word(DILATATIONS)))
_COURSE = _table(_p("ramp", None, POSITIVE), _p("hold", None, bool), _p("table", None, Rows(Numbers(2))))
_HISTORY = _table(_p("loads", None, Table(None, "course")), _p("step", ..., POSITIVE), _p("smallest", None, POSITIVE),
                  _p("report", ..., Table(POSITIVE, "time")), _p("large", False, bool), _p("beyond", None),
                  _p("heating", None))
_HEATING = _table(_p("share", None), _p("kelvin", True, bool), _p("together", False, bool))
_BEYOND = _table(_p("case", None, _TEXT), _p("displacement", ..., POSITIVE, _L),
                 _p("points", 40, Number(least=5, most=1000, whole=True)))
_MODES = _table(_p("number", ..., Number(least=1, most=MODES, whole=True)), _p("under", None, _TEXT))
_RESPONSE = _table(_p("name", None, _TEXT), _p("load", None, _TEXT), _p("base", None),
                   _p("from", ..., POSITIVE, "1/time"), _p("to", ..., POSITIVE, "1/time"), _p("under", None, _TEXT),
                   _p("damping", None, _SHARE), _p("loss", None), _p("watch", ...),
                   _p("points", 200, Number(least=20, most=5000, whole=True)))
_BASE = _table(_p("along", ..., DIRECTION), _p("acceleration", ..., POSITIVE, "length/time^2"))
_WATCH = _table(_p("name", None, _TEXT), _p("at", None, _VECTOR, _L), _p("point", None, _TEXT),
                _p("along", ..., Word(COMPONENTS[1:])), _p("take", "displacement", Word(tuple(ORDERS))))
_FRACTURE = _table(_p("strength", ..., POSITIVE, _P), _p("energy", ..., POSITIVE, "force/length"),
                   _p("source", None, _TEXT))
_BREAKING = _table(_p("case", None, _TEXT), _p("width", None, POSITIVE, _L), _p("first", None, POSITIVE, _L),
                   _p("until", 0.02, _SHARE))
_BUCKLING = _table(_p("case", None, _TEXT), _p("held", None, _TEXT),
                   _p("modes", 2, Number(least=1, most=100, whole=True)))
_IMPERFECTION = _table(_p("case", None, _TEXT), _p("held", None, _TEXT),
                       _p("shape", 1, Number(least=1, most=50, whole=True)), _p("size", None, _ANY, _L),
                       _p("file", None, _TEXT), _p("where", None), _p("factor", 1.0, _ANY))
_RESIDUAL = _table(_p("file", None, _TEXT), _p("region", None, _TEXT), _p("factor", 1.0, _ANY),
                   *(_p(k, None, _ANY, _P) for k in STRESS_NAMES))
_OUTPUT = _table(_p("folder", "runs", _TEXT), _p("vtu", True, bool), _p("report", True, bool),
                 _p("points", False, bool), _p("store", False, bool))
_CRACK = _table(_p("face", None, _TEXT), _p("between", None, Words(2)),
                _p("where", None, Table(Numbers(2), "x, y or z"), _L),
                _p("radii", None, Numbers(None, POSITIVE), _L))
_LAYER = _table(_p("height", ..., POSITIVE, _L), _p("n", 1, _COUNT), _p("regions", None, Words()),
                _p("angle", None, _ANY), _p("name", "", str))
_PLY = _table(_p("thickness", ..., POSITIVE, _L), _p("angle", 0.0, _ANY), _p("n", 1, _COUNT), _p("name", "", str))
_ORTHOTROPIC = _table(_p("E", ..., Numbers(3, POSITIVE), _P), _p("nu", ..., Numbers(3)),
                      _p("G", ..., Numbers(3, POSITIVE), _P), _p("alpha", None, Numbers(3), "1/temperature"),
                      _p("axis", None, DIRECTION), _p("normal", None, DIRECTION))
LIMITS = {
    "stress": _table(_p("stress", ..., Word(STRESSES)), _p("upper", ..., POSITIVE, _P), _p("safety", 1.0, POSITIVE),
                     _p("average", None, POSITIVE, _L), _p("direction", None, DIRECTION), _p("where", None),
                     _p("region", None, _TEXT),
                     _p("cases", None, _CASES)),
    "strain": _table(_p("strain", ..., Word(STRAINS)), _p("upper", ..., POSITIVE), _p("safety", 1.0, POSITIVE),
                     _p("where", None), _p("region", None, _TEXT), _p("cases", None, _CASES)),
    "failure": _table(_p("failure", ..., Word(FAILURES)), _p("safety", 1.0, POSITIVE), _p("where", None),
                      _p("region", None, _TEXT), _p("cases", None, _CASES)),
    "displacement": _table(_p("displacement", ..., Word(COMPONENTS)), _p("upper", ..., POSITIVE, _L),
                           _p("safety", 1.0, POSITIVE), _p("where", None), _p("cases", None, _CASES)),
    "frequency": _table(_p("frequency", ..., _COUNT), _p("lower", ..., POSITIVE, "1/time")),
    "response": _table(_p("response", ..., _TEXT), _p("watch", None, _TEXT), _p("stress", None, Word(("von_mises",))),
                       _p("upper", ..., POSITIVE), _p("safety", 1.0, POSITIVE)),
    "motion": _table(_p("motion", ..., _TEXT), _p("watch", None, _TEXT), _p("stress", None, Word(("von_mises",))),
                     _p("upper", ..., POSITIVE), _p("safety", 1.0, POSITIVE)),
    "buckling": _table(_p("buckling", ..., _TEXT), _p("lower", ..., POSITIVE)),
    "breaking": _table(_p("breaking", ..., _TEXT), _p("lower", ..., POSITIVE), _p("safety", 1.0, POSITIVE)),
    "life": _table(_p("life", ..., _TEXT), _p("lower", ..., POSITIVE), _p("safety", 1.0, POSITIVE), _p("where", None),
                   _p("region", None, _TEXT)),
    "growth": _table(_p("growth", ..., _TEXT), _p("lower", ..., POSITIVE), _p("safety", 1.0, POSITIVE)),
    "modal_test": _table(_p("modal_test", ..., _TEXT), _p("within", ..., _SHARE), _p("mac", 0.9, _SHARE),
                         _p("first", None, _COUNT)),
    "temperature": _table(_p("temperature", ..., Word(TAKES)), _p("upper", None, _ANY, "temperature"),
                          _p("lower", None, _ANY, "temperature"), _p("where", None)),
    "crack": _table(_p("crack", ..., _TEXT), _p("upper", ..., POSITIVE, _TOUGHNESS), _p("safety", 1.0, POSITIVE),
                    _p("cases", None, _CASES)),
    "joint": _table(_p("joint", ..., Word(JOINTS)), _p("between", ..., Words(2)), _p("upper", ..., POSITIVE, _P),
                    _p("safety", 1.0, POSITIVE), _p("average", None, POSITIVE, _L), _p("cases", None, _CASES)),
    "contact": _table(_p("contact", ..., _TEXT), _p("upper", None, POSITIVE, _P), _p("closed", None, _SHARE),
                      _p("friction_used", None, _SHARE), _p("safety", 1.0, POSITIVE), _p("cases", None, _CASES)),
    "bolt": _table(_p("bolt", ..., _TEXT), _p("tension", ..., POSITIVE, "force"), _p("shear", None, POSITIVE, "force"),
                   _p("safety", 1.0, POSITIVE), _p("cases", None, _CASES)),
    "line": _table(_p("line", ..., _LINE, _L), _p("stress", "von_mises", Word(LINE_STRESSES)),
                   _p("take", "linear", Word(("membrane", "linear"))), _p("upper", ..., POSITIVE, _P),
                   _p("safety", 1.0, POSITIVE), _p("cases", None, _CASES)),
}
RESULTS = {
    "displacement": _table(_p("displacement", ..., Word(COMPONENTS)), _p("where", None), _p("at", None, _VECTOR, _L),
                           _p("take", "max", Word(TAKES)), _p("name", None, _TEXT)),
    "stress": _table(_p("stress", ..., Word(STRESSES)), _p("average", None, POSITIVE, _L),
                     _p("direction", None, DIRECTION), _p("where", None), _p("at", None, _VECTOR, _L),
                     _p("region", None, _TEXT), _p("take", "max", Word(TAKES)), _p("name", None, _TEXT)),
    "strain": _table(_p("strain", ..., Word(STRAINS)), _p("where", None), _p("at", None, _VECTOR, _L),
                     _p("region", None, _TEXT), _p("take", "max", Word(TAKES)), _p("name", None, _TEXT)),
    "failure": _table(_p("failure", ..., Word(FAILURES)), _p("where", None), _p("at", None, _VECTOR, _L),
                      _p("region", None, _TEXT), _p("take", "max", Word(TAKES)), _p("name", None, _TEXT)),
    "reaction": _table(_p("reaction", ..., _TEXT), _p("about", None, _VECTOR, _L), _p("name", None, _TEXT)),
    "point": _table(_p("point", ..., _TEXT), _p("name", None, _TEXT)),
    "temperature": _table(_p("temperature", ..., Word(TAKES)), _p("where", None), _p("at", None, _VECTOR, _L),
                          _p("name", None, _TEXT)),
    "section": _table(_p("section", ..., _VECTOR, _L), _p("normal", ..., DIRECTION), _p("up", None, DIRECTION),
                      _p("about", None, _VECTOR, _L), _p("region", None, _TEXT), _p("name", None, _TEXT)),
    "line": _table(_p("line", ..., _LINE, _L), _p("stress", "von_mises", Word(LINE_STRESSES)), _p("name", None, _TEXT)),
    "joint": _table(_p("joint", ..., Word(JOINTS)), _p("between", ..., Words(2)), _p("average", None, POSITIVE, _L),
                    _p("name", None, _TEXT)),
    "crack": _table(_p("crack", ..., _TEXT), _p("name", None, _TEXT)),
    "contact": _table(_p("contact", ..., _TEXT), _p("name", None, _TEXT)),
    "bolt": _table(_p("bolt", ..., _TEXT), _p("name", None, _TEXT)),
}
SECTIONS = {"mesh": _MESH, "material": _MATERIAL, "strength": _STRENGTH, "life curve": LIFE_CURVE,
            "fatigue": PROGRAMME, "block": BLOCK, "growth law": GROWTH_LAW, "growth": GROWTH,
            "retardation": RETARDATION, "modal test": MODAL_TEST, "taps": MODAL_TEST_TAPS, "noise": MODAL_TEST_NOISE,
            "sensors": MODAL_TEST_POINT, "points": _POINT, "heat": _HEAT,
            "time": _TIME, "joints": _HEAT_JOINT, "source": _SOURCE, "cracks": _CRACK,
            "layers": _LAYER, "plies": _PLY, "orthotropic": _ORTHOTROPIC,
            "history": _HISTORY, "course": _COURSE, "heating": _HEATING,
            "beyond": _BEYOND, "modes": _MODES, "response": _RESPONSE, "base": _BASE, "watch": _WATCH,
            "motion": MOTION, "motion damping": MOTION_DAMPING, "motion watch": MOTION_WATCH,
            "buckling": _BUCKLING, "fracture": _FRACTURE, "breaking": _BREAKING, "imperfection": _IMPERFECTION,
            "residual": _RESIDUAL, "scatter": SCATTER, "specimens": SCATTER_TABLE, "solve": _SOLVE, "output": _OUTPUT}
"""Entries without a type."""


# ------------------------------------------------------------------------------------------------ reading
GOALS = {
    "displacement": _table(_p("displacement", ..., Word(COMPONENTS[1:])), _p("where"), _p("case", None, _TEXT)),
    "reaction": _table(_p("reaction", ..., _TEXT), _p("along", ..., Word(COMPONENTS[1:])), _p("case", None, _TEXT)),
    "point": _table(_p("point", ..., _TEXT), _p("motion", ..., Word(_MOTIONS)), _p("case", None, _TEXT)),
    "stress": _table(_p("stress", ..., Word(STRESSES[5:11])), _p("region", None, _TEXT), _p("case", None, _TEXT)),
}
"""Numbers that a mesh can be made for (:mod:`toporlogy.fem.mesh.goals`)."""


def _by_key(spec: Any, tables: Mapping[str, dict[str, Param]], path: str, errors: list[tuple[str, str]]
            ) -> dict[str, Any]:
    """An entry that is named by its first key, ``{stress: von_mises, …}``. In ``{line: …, stress: along}`` the stress
    belongs to the line."""
    hit = [k for k in tables if isinstance(spec, Mapping) and k in spec]
    hit = [k for k in hit if not any(k in tables[other] for other in hit if other != k)]
    if len(hit) != 1:
        errors.append((path, f"expected one of the keys {', '.join(tables)}"))
        return {}
    return {"kind": hit[0], **read_mapping(spec, tables[hit[0]], path, errors)}


class MeshProblem(ConfigError, ValueError):
    """The mesh of a part cannot be made; with the place of the part in the file."""


@dataclass
class _Part:
    """One part: how it is made for an element size."""

    name: str                                                              # "" for the only part of a file
    spec: dict[str, Any]
    mesh: dict[str, Any]
    outline: dr.Outline | None = None
    line: list[dr.Side] = field(default_factory=list)                      # the middle of a wall
    shape: Any = None
    faces: dict[str, Any] = field(default_factory=dict)
    file: Mesh | None = None
    source: Any = None                                                     # for gmsh: a STEP file or shapes
    factor: float = 1.0                                                    # length of one unit of its kernel
    solid: CadSolid | None = None
    last: Mesh | None = None                                               # the one before, for sizes by place
    found: dict[str, list[int]] = field(default_factory=dict)              # numbers of the faces on named shapes

    @property
    def fixed(self) -> bool:
        """The mesh cannot be made anew."""
        return self.spec["type"] in ("rectangle", "box", "file")

    @property
    def free(self) -> bool:
        """Cells of one size only."""
        return self.spec["type"] == "wall" or (self.spec["type"] == "solid" and self.source is None)

    @property
    def path(self) -> str:
        return f"parts.{self.name}" if self.name else "part"

    @property
    def _swept(self) -> float:
        """Cells of the part for one cell of its drawing."""
        s = self.spec
        rows = sum(v["n"] for v in s["layers"]) if s.get("layers") else s.get("n", 1)
        return rows * (3.0 if self.mesh["element"] in ("T4", "T10") else 1.0)

    def expected_cells(self, size: float | None = None) -> float:
        """About how many cells of this size (default that of the file) fill the part; finer cells near sides are not
        counted. None for a mesh from a file: it is there already."""
        s, element, h = self.spec, self.mesh["element"], size or self.mesh["size"]
        if self.file is not None:
            return 0.0
        if self.solid is not None:
            return 8.5 * sum(self.solid.bodies.values()) / h ** 3
        if s["type"] in ("rectangle", "box"):
            return float(np.prod(s["cells"]))
        if self.shape is not None:
            lo, hi = (np.asarray(v, float) for v in (s["bounds"] or self.shape.bbox()))
            if not (np.isfinite(lo).all() and np.isfinite(hi).all()):                 # the mesher asks for bounds then
                return 0.0
            X = lo + (np.indices((24, 24, 24)).reshape(3, -1).T + 0.5) / 24.0 * (hi - lo)
            return 13.0 * float(np.prod((hi - lo) / h)) * float(np.mean(np.asarray(self.shape.sdf(X)) < 0.0))
        if self.line:
            along = sum(max(v.length / h, np.degrees(v.sweep) / (self.mesh["arc"] or 15.0), 1.0) for v in self.line)
            rows = sum(v["n"] for v in s["plies"]) if s["plies"] else s["through"]
            return along * rows * (s["n"] or max(s["height"] / h, 1.0)) * (1.0 if element == "H8" else 6.0)
        assert self.outline is not None
        return self.outline.area / h ** 2 * (1.8 if element in ("Q4", "Q9", "H8") else 2.2) * self._swept

    def make(self, size: Any, most: float) -> Mesh:
        """The mesh, with at most ``most`` cells (:class:`~toporlogy.fem.mesh.planar.TooManyCells`)."""
        s, m = self.spec, self.mesh
        kind, element = s["type"], m["element"]
        if kind == "file":
            assert self.file is not None
            return self.file
        if kind == "rectangle":
            nx, ny = s["cells"]
            lx, ly = s["size"]
            return rectangle(nx, ny, lx, ly, element, s["origin"])
        if kind == "box":
            (i, j, k), (a, b, c) = s["cells"], s["size"]
            return box(i, j, k, a, b, c, element, s["origin"])
        own = m["size"]
        if isinstance(size, SizeField):
            if self.free:
                raise TypeError("tetrahedra of free shapes and walls have one size")
            h: Any = lambda X: np.minimum(size(X), own)
        else:
            h = min(float(size), own)
        if self.source is not None:
            return self._by_gmsh(h, size if isinstance(size, SizeField) else None, most)
        if kind == "solid":
            if self.expected_cells(h) > 1.5 * most:                                              # it is an estimate
                raise TooManyCells(most, "larger cells help")
            return tetrahedra(self.shape, h, element, named=self.faces or None, sharp=s["sharp"],
                              bounds=None if s["bounds"] is None else tuple(s["bounds"]))
        plane = {"T10": "T6", "T4": "T3", "H8": "Q4"}.get(element, element)
        if self.line:
            if self.expected_cells(h) > most:
                raise TooManyCells(most, "larger cells help")
            strip = self.strip(h, plane)
            return extrude(strip, s["height"], s["n"] or max(1, int(np.ceil(s["height"] / h - 1e-9))), s["start"])
        assert self.outline is not None
        flat = mesh_outline(self.outline, h, plane, near=m["near"], growth=m["growth"], arc=m["arc"],
                            layers=m["layers"], min_angle=m["min_angle"], most=most / self._swept)
        if kind == "drawing":
            return flat
        if kind == "revolved":
            return revolve(flat, s["angle"], s["n"])
        if s["layers"]:
            return extrude(flat, [SweepLayer(v["height"], v["n"], None if v["regions"] is None else
                                             tuple(v["regions"]), v["name"]) for v in s["layers"]], start=s["start"])
        return extrude(flat, s["height"], s["n"], s["start"])

    @property
    def keeps_its_shape(self) -> bool:
        """Dividing the cells does not bring the mesh nearer to the part: its curved faces are not known here."""
        return self.spec["type"] in ("solid", "file") or any(v.curved for v in self.line)

    def divided(self, mesh: Mesh) -> Mesh:
        """The mesh with cells of half the size, on the sides of the drawing (:mod:`toporlogy.fem.mesh.nested`)."""
        how = {"extruded": "extruded", "revolved": "revolved"}.get(self.spec["type"], "plane")
        sides = [] if self.outline is None else [v for loop in self.outline.loops for v in loop.sides]
        return halved(mesh, sides, how)

    def strip(self, h: float, element: str) -> Mesh:
        """The plane mesh of a wall."""
        s, arc = self.spec, self.mesh["arc"] or 15.0
        if s["plies"]:
            t, n, names = zip(*((v["thickness"], v["n"], v["name"]) for v in s["plies"]), strict=True)
            return wall_along(self.line, t, h, n, element, arc, names)
        return wall_along(self.line, s["thickness"], h, s["through"], element, arc)

    @property
    def layup(self) -> dict[str, float]:
        """Name and angle of every ply; empty without plies."""
        rows = self.spec.get("plies") or [v for v in self.spec.get("layers") or [] if v["angle"] is not None]
        drawn = [q.name for q in self.outline.loops if q.kind != "hole"] if self.outline is not None else []
        return {(f"{r}.{v['name']}" if len(drawn) > 1 else v["name"]): float(v["angle"])
                for v in rows for r in ((v.get("regions") or drawn) if len(drawn) > 1 else ("",))}

    def _by_gmsh(self, h: Any, sizes: SizeField | None, most: float) -> Mesh:
        """Tetrahedra by gmsh, with the names of the file on the faces."""
        m = self.mesh
        if sizes is None and self.expected_cells(h) > 1.5 * most:
            raise TooManyCells(most, "larger cells help")

        def make(near: dict[tuple[int, ...], float], size: Any) -> Mesh:
            wished = None if sizes is None or self.last is None else size
            mesh, self.solid = cad_mesh(self.source, m["size"] if sizes is not None else h, m["element"],
                                        factor=self.factor, near=near, growth=m["growth"], arc=m["arc"] or 30.0,
                                        sizes=wished, last=self.last, most=most)
            return mesh
        near = m["near"] or {}
        if self.faces and near and self.last is None:                        # which numbers have the faces of a shape?
            self.last = make({}, h)
            self._named(self.last)
        numbers = self.names_of_faces
        lost = [k for k in near if k not in numbers]
        if lost:
            raise MeshingError(f"mesh.near: there is no face {lost[0]!r}{suggest(str(lost[0]), list(numbers))}")
        self.last = make({tuple(numbers[k]): v for k, v in near.items()}, h)
        return self._named(self.last)

    @property
    def names_of_faces(self) -> dict[str, list[int]]:
        """Numbers of the faces of a CAD solid by name."""
        assert self.solid is not None
        return {f.name: [f.number] for f in self.solid.faces} | (self.spec.get("names") or {}) | self.found

    def _named(self, mesh: Mesh) -> Mesh:
        """The mesh with the names of the file: of numbers of faces, or of the faces that lie on a shape."""
        sets = dict(mesh.facet_sets)
        for name, numbers in (self.spec.get("names") or {}).items():
            sets[name] = np.concatenate([mesh.facet_sets[f"face{n}"] for n in numbers])
        for name, shape in self.faces.items():
            own = []
            for f in self.solid.faces if self.solid is not None else ():
                P = mesh.points[mesh.facet_nodes(mesh.facet_sets[f.name])[:, :3]].reshape(-1, 3)
                if np.abs(shape.sdf(P)).max() <= 1e-5 * float(np.ptp(mesh.points, axis=0).max()):
                    own.append(f.number)
            if not own:
                raise MeshingError(f"no face of the solid lies on {name!r}")
            self.found[name] = own
            sets[name] = np.concatenate([mesh.facet_sets[f"face{n}"] for n in own])
        return replace(mesh, facet_sets=sets, node_sets={**mesh.node_sets, **{
            k: np.unique(mesh.facet_nodes(v)) for k, v in sets.items() if k not in mesh.node_sets}})


@dataclass
class Analysis:
    """A checked file. ``mesher`` and ``setup`` are what :func:`toporlogy.fem.mesh.recovery.adapt` needs."""

    name: str
    folder: Path
    spec: dict[str, Any]
    parts: list[_Part]
    units: units_module.UnitSystem | None
    raw: Mapping[str, Any] = field(default_factory=dict)                                     # the file as it was read
    halvings: int = 0                                              # how often the cells of every mesh are divided
    measured_stresses: Stresses | None = None                                              # of the last part_history

    @property
    def digest(self) -> str:
        """Of the content of the file, whatever its comments and the order of its keys are."""
        def plain(v: Any) -> Any:
            if isinstance(v, Mapping):
                return {str(k): plain(x) for k, x in v.items()}
            if isinstance(v, list | tuple):
                return [plain(x) for x in v]
            known = v is None or isinstance(v, bool | int | str) or (isinstance(v, float) and np.isfinite(v))
            return v if known else str(v)                                          # a date; a name that is not a number
        return digest(plain(self.raw))

    @property
    def dim(self) -> int:
        return 2 if self.parts[0].spec["type"] in ("rectangle", "drawing") else \
            self.parts[0].file.dim if self.parts[0].file is not None else 3

    @property
    def size(self) -> float:
        return max(float(p.mesh["size"] or 0.0) for p in self.parts)

    @property
    def can_refine(self) -> bool:
        return not any(p.fixed for p in self.parts)

    def check_size(self) -> None:
        """Refuse a file whose first mesh would have more cells than ``solve.max_cells``: a size in the wrong unit
        would fill the memory."""
        n, most = sum(p.expected_cells() for p in self.parts), self.spec["solve"]["max_cells"]
        if not n <= most:
            at = "mesh.size" if self.can_refine else "part.cells"
            raise ConfigError(f"asks for about {n:.2g} cells, more than solve.max_cells ({most}); larger cells or a "
                              "higher limit are needed", at)

    def mesher(self, size: Any = None) -> Mesh:
        """The mesh of all parts, bolts cut open; a :class:`MeshProblem` if it cannot be made."""
        size = self.size if size is None else size
        whole: Mesh | None = None
        for p in self.parts:
            try:
                m = p.make(size, self.spec["solve"]["max_cells"])
            except TooManyCells as e:
                if size != self.size:                                          # a round of the refinement deals with it
                    raise
                raise MeshProblem(f"{e}. If they are wanted, raise solve.max_cells", "mesh") from e
            except (ValueError, OverflowError, FloatingPointError) as e:
                raise MeshProblem(str(e), p.path) from e
            for _ in range(self.halvings):
                if m.n_cells * 2 ** m.dim > self.spec["solve"]["max_cells"]:
                    raise MeshProblem(f"{m.n_cells} cells, each divided into {2 ** m.dim}, are more than "
                                      "solve.max_cells", p.path)
                m = p.divided(m)
            if p.name:
                own = {k: (p.name if len(m.regions) <= 1 else f"{p.name}.{k}") for k in m.regions}
                m = replace(m, facet_sets={f"{p.name}.{k}": v for k, v in m.facet_sets.items()},
                            node_sets={f"{p.name}.{k}": v for k, v in m.node_sets.items()},
                            regions={own[k]: v for k, v in m.regions.items()} or {p.name: 0})
            whole = m if whole is None else joined(whole, m, tol=0.0)
        assert whole is not None
        for i, c in enumerate(self.spec["connections"]):
            if c["type"] == "bolt":
                try:
                    if c["cut"] is None:
                        whole = cut_open(whole, interface_facets(whole, *c["between"]), c["name"])
                    elif c["cut"] not in whole.facet_sets:
                        raise ModelError(f"no line or face {c['cut']!r}{suggest(c['cut'], list(whole.facet_sets))}")
                    else:
                        whole = open_crack(whole, whole.facet_sets[c["cut"]], c["name"], below=True)
                except ValueError as e:
                    raise MeshProblem(str(e), f"connections.{i}") from e
        for name, k in self.spec["cracks"].items():
            try:
                whole = open_crack(whole, self._crack_facets(whole, k), name, below=k["face"] is not None)
            except ValueError as e:
                raise MeshProblem(str(e), f"cracks.{name}") from e
        return bubbled(whole) if whole.element in MIDDLE and self.holds_volume else whole

    @staticmethod
    def _crack_facets(mesh: Mesh, k: Mapping[str, Any]) -> np.ndarray:
        """The named facets inside the mesh or those between two regions whose nodes lie in the ranges ``where``."""
        if k["face"] is not None and k["face"] not in mesh.facet_sets:
            raise ModelError(f"no line or face {k['face']!r}{suggest(k['face'], list(mesh.facet_sets))}")
        f = interface_facets(mesh, *k["between"]) if k["face"] is None else mesh.facet_sets[k["face"]]
        X, tol = mesh.points[mesh.facet_nodes(f)], 1e-6 * float(np.ptp(mesh.points, axis=0).max())
        for axis, (lo, hi) in (k["where"] or {}).items():
            on = ((X[..., "xyz".index(axis)] >= lo - tol) & (X[..., "xyz".index(axis)] <= hi + tol)).all(axis=1)
            f, X = f[on], X[on]
        if not len(f):
            raise ModelError("no face of a cell lies there; a mark at the tip makes the cells end there")
        return np.asarray(f)

    @property
    def holds_volume(self) -> bool:
        """A material of the part hardly changes its volume, and its cells may be made for that."""
        s = self.spec
        flat = self.dim == 2 and s["plane"] == "stress"
        return self.is_elastic and s["solve"]["dilatation"] != "full" and not flat and any(
            v["nu"] is not None and v["nu"] >= NEARLY_CONSTANT_VOLUME for v in s["materials"].values())

    def _thin(self, mesh: Mesh) -> bool | list[str]:
        """Which regions have cells that bend like shells: those of the parts with ``mesh.thin``."""
        thin = [p.name for p in self.parts if p.mesh["thin"]]
        if len(self.parts) == 1 or not thin:
            return bool(thin)
        return [r for r in mesh.regions if any(r == k or r.startswith(f"{k}.") for k in thin)]

    def _axes(self, mesh: Mesh) -> np.ndarray | None:
        """The directions of the materials in every cell; None if all are the same in all directions."""
        laws = self.spec["materials"]
        if not any(v["orthotropic"] for v in laws.values()):
            return None
        out = np.tile(np.eye(3), (mesh.n_cells, 1, 1))
        for name, v in laws.items():
            q = v["orthotropic"]
            if q is None:
                continue
            cells = np.arange(mesh.n_cells) if name == "" else mesh.region(name)
            part = next(p for p in self.parts if p.name in ("", name) or name.startswith(f"{p.name}."))
            turned = float(v.get("angle") or 0.0)
            out[cells] = wall_frames(part.line, mesh.cell_centroids()[cells], turned) if part.line and \
                q["axis"] is None and q["normal"] is None else fixed_frame(
                    axis_of(q["axis"] or "x"), axis_of(q["normal"] or "z"), turned)
        return out

    def setup(self, mesh: Mesh, drawn: Mesh | None = None, dry: bool = False) -> ElasticModel:
        """The model on a mesh: materials, supports, connections, loads. ``drawn``: the mesh before a deviation of the
        shape, on which the places of the file are looked up. ``dry``: to check the file only; the heat is set up and
        not solved, and nothing gets warm."""
        s, h, past = self.spec, self.spec["heat"], None
        one = len(s["materials"]) == 1 and "" in s["materials"]
        step = "heat"
        try:
            heat = None if h is None else self.heat_model(mesh)
            if heat is not None and h["time"] is not None and not dry:
                past = heat.march(h["start"], h["time"]["step"], h["time"]["report"])
            warm = past.last if past is not None else None if heat is None or dry or self.heats_itself else heat.solve()
            step = "material" if one else "materials"
            mats = {k: Elastic(E=1.0, nu=0.0) if not self.is_elastic else
                    Elastic(E=v["E"], nu=v["nu"], rho=v["rho"], D=v["orthotropic"]["D"],
                            alpha=tuple(v["orthotropic"]["alpha"] or (0.0, 0.0, 0.0))) if v["orthotropic"] else
                    Elastic(E=self._cold(v["E"]), nu=v["nu"], rho=v["rho"], alpha=self._cold(v["alpha"]) or (
                        1e-5 if isinstance(v["alpha"], Mapping) else 0.0)) for k, v in s["materials"].items()}
            factor, uneven = (None, 0.0) if dry else self._softer(mesh, warm if past is None or h["state"] is None else
                                                                  past.states[h["state"]])
            m = ElasticModel(mesh, mats[""] if one else mats, plane=s["plane"], thickness=s["thickness"], drawn=drawn,
                             factor=factor, dilatation=s["solve"]["dilatation"], thin=self._thin(mesh),
                             axes=self._axes(drawn or mesh) if self.is_elastic else None)
            m.heat, m.heat_history, m.heat_model = warm, past, heat
            if uneven > 0.1:
                m.warnings.append(f"the modulus changes with the temperature by up to {100 * uneven:.0f} % inside one "
                                  "cell, which has one stiffness; smaller cells help where the temperature changes "
                                  "fast")
            for name, p in s["points"].items():
                step = f"points.{name}"
                m.remote(name, select(m, p["where"], True), at=p["at"], rigid=p["rigid"])
                if p["mass"] is not None or p["inertia"] is not None:
                    m.mass_remote(name, p["mass"] or 0.0, 0.0 if p["inertia"] is None else p["inertia"])
            for i, c in enumerate(s["supports"]):
                step = f"supports.{i}"
                self._support(m, c, i)
            for i, c in enumerate(s["connections"]):
                step = f"connections.{i}"
                if c["type"] == "tie":
                    m.tie(select(m, c["from"], True), select(m, c["to"], True), tol=c["tol"], method=c["method"])
                elif c["type"] == "cyclic":
                    m.cyclic(select(m, c["low"], True), select(m, c["high"], True), c["degrees"], c["axis"])
                elif c["type"] == "contact":
                    m.contact(select(m, c["from"], True), select(m, c["to"], True), c["friction"], c["gap"],
                              c["within"], c["name"], c["sliding"] == "finite")
                elif c["type"] == "joint":
                    m.joint(c["points"][0], c["points"][1], c["free"])
                elif c["type"] == "spring":
                    m.spring_between(c["points"][0], c["points"][1], c["stiffness"])
                else:
                    m.pretension(c["name"], torque_preload(c["torque"], c["diameter"], c["nut_factor"])
                                 if c["torque"] is not None else c["force"], c["shortening"],
                                 case=c["case"] or next(iter(s["loads"]), "load"))
            for case, loads in s["loads"].items():
                for i, q in enumerate(loads):
                    step = f"loads.{case}.{i}"
                    self._load(m, q, case)
            for key in ("results", "limits"):                                 # now, not after a long calculation
                for i, q in enumerate(s[key]):
                    step = f"{key}.{i}"
                    self._asks(m, q)
            for i, q in enumerate(s["residual"]):
                step = f"residual.{i}.region"
                if q["region"] is not None:
                    m.mesh.region(q["region"])
            for i, q in enumerate(s["imperfection"]):
                step = f"imperfection.{i}.where"
                if q["where"] is not None:
                    m.facets(select(m, q["where"], True))
            if s["solve"]["goal"] is not None:
                step = "solve.goal"
                self.goal(m)
        except (InvertedElementError, DegenerateElementError) as e:
            raise ConfigError(str(e), "part" if len(self.parts) == 1 else "parts") from e
        except ConfigError:
            raise
        except (ValueError, SolveResidualError) as e:
            raise ConfigError(str(e), step) from e
        return m

    @property
    def is_elastic(self) -> bool:
        """There is something to solve for displacements."""
        s = self.spec
        return bool(s["loads"] or s["modes"] or s["motion"]) or any(c["type"] == "bolt" for c in s["connections"])

    @property
    def heats_itself(self) -> bool:
        """The heat goes along with the history, ``history.heating``."""
        return self.spec["history"] is not None and self.spec["history"]["heating"] is not None

    def heat_per_volume(self, name: str, between: tuple[float, float] | None = None) -> float | None:
        """The least density times specific heat of a material between two temperatures of the file (None: wherever its
        law is valid); None: one of the two is not given."""
        v, zero = self.spec["materials"][name], 0.0 if self.units is None else self.units.temperature_offset
        if not v["rho"] or v.get("c") is None:
            return None
        law = _of_temperature(v["c"], CAPACITY_UNITS[0], self.units, zero, v["rho"])
        if not isinstance(law, PropertyFunction):
            return float(law)
        low, high = law.domain if between is None else np.clip(np.add(between, zero), *law.domain)
        return float(np.min(law.value(np.linspace(low, high, 101))))

    def heated(self, part: PartHistory) -> HistorySolution:
        """``history.heating``: the history with the heat of its own work (:mod:`toporlogy.fem.mesh.self_heating`); the
        model gets the temperatures."""
        h, heat, q = self.spec["history"], self.spec["heat"], self.spec["history"]["heating"]
        m = part.model
        s = SelfHeating(part, m.heat_model, heat["reference"], heat["start"], q["share"], q["kelvin"],
                        "together" if q["together"] else "in turns")
        solid, m.heat_history = s.run(self.courses(), h["step"], h["report"], h["smallest"])
        m.heat = m.heat_history.last
        return solid

    def part_history(self, m: ElasticModel) -> PartHistory:
        """The model with the laws of the materials, ready for the section ``history``."""
        h = self.spec["history"]
        laws: dict[Any, Any] = {}
        for name, v in self.spec["materials"].items():
            if v["law"] is not None:
                at = join(f"materials.{name}" if name else "material", "law")
                try:
                    laws[name or None] = _law(v, h["large"])
                except ValueError as e:
                    raise ConfigError(str(e), at) from e
        within = {}
        for name, v in self.spec["records"].items():
            if v.get("covers"):
                ranges = {k: (lo - 1e-6 * abs(lo), hi + 1e-6 * abs(hi)) for k, (lo, hi) in v["covers"].items()}
                within[name or None] = f"{name or 'the part'}, card {v['id']}", ranges, v["on outside"]
        given = self.measured_stresses = Stresses(self.spec["residual"]) if self.spec["residual"] else None

        def before(x: np.ndarray, cells: np.ndarray) -> np.ndarray:
            """The stresses before the loads at the places ``x`` of some cells."""
            assert given is not None
            here = {q["region"]: np.repeat(np.isin(cells, m.places.region(q["region"])), x.shape[1])
                    for q in given.entries if q["region"] is not None}
            return given.at(x.reshape(-1, x.shape[2]), here).reshape(*x.shape[:2], 6)
        try:
            return PartHistory(m, laws, h["large"], self.spec["solve"]["dilatation"], within,
                               None if given is None else before)
        except ModelError as e:
            raise ConfigError(str(e), "residual" if str(e).startswith("residual") else "history") from e

    def beyond(self) -> Beyond | None:
        """What is asked for after the last time of the history."""
        q = self.spec["history"]["beyond"]
        return None if q is None else Beyond(q["case"], q["displacement"], q["points"])

    def courses(self) -> dict[str, Course]:
        """The factor of every load case over time."""
        out = {}
        for name, c in self.spec["history"]["loads"].items():
            if c["ramp"] is not None:
                out[name] = Course([0.0, c["ramp"]], [0.0, 1.0])
            elif c["hold"] is not None:
                out[name] = Course([0.0], [1.0])
            else:
                out[name] = Course(*zip(*c["table"], strict=True))
        return out

    def _cold(self, v: Any) -> float:
        """A property of the stress analysis at the temperature without stress."""
        if not isinstance(v, Mapping):
            return float(v)
        law, zero = self._stress_law(v)
        T = self.spec["heat"]["reference"] + zero
        lo, hi = law.domain
        if not lo - 1e-9 <= T <= hi + 1e-9:
            raise ConfigError(f"the temperature without stress, {T - zero:g}, is outside {lo - zero:g} to "
                              f"{hi - zero:g}, the range of {law.source}", "heat.reference")
        return float(law.value(min(max(T, lo), hi)))

    def _stress_law(self, v: Mapping[str, Any]) -> tuple[PropertyFunction, float]:
        """The law of a modulus, an expansion or a yield stress; what makes the temperatures of the file absolute."""
        zero = 0.0 if self.units is None else self.units.temperature_offset
        law = _of_temperature(v, "a property of the file", self.units, zero, 1.0)
        assert isinstance(law, PropertyFunction)
        return law, zero

    def _softer(self, mesh: Mesh, warm: HeatSolution | None) -> tuple[np.ndarray | None, float]:
        """How stiff every cell is at the temperatures of a state, in parts of the stiffness without stress: the mean of
        the modulus over the points of the cell. And the largest part by which it changes inside one."""
        if not self.is_elastic or not any(isinstance(v["E"], Mapping) for v in self.spec["materials"].values()):
            return None, 0.0
        assert warm is not None
        g, out, uneven = warm.model.problem.geom, np.ones(mesh.n_cells), 0.0
        for name, v in self.spec["materials"].items():
            if isinstance(v["E"], Mapping):
                cells = np.arange(mesh.n_cells) if name == "" else np.atleast_1d(mesh.region(name))
                law, zero = self._stress_law(v["E"])
                E = warm.model.within(warm.T, law, cells, "modulus", warm.bounds, warm.t).value(
                    warm.T[mesh.cells[cells]] @ g.N.T + zero)
                mean = (E * g.dV[cells]).sum(axis=1) / g.dV[cells].sum(axis=1)
                out[cells], uneven = mean / self._cold(v["E"]), max(uneven, float((np.ptp(E, axis=1) / mean).max()))
        return out, uneven

    def _grown(self, m: ElasticModel, state: HeatSolution) -> np.ndarray:
        """The change of temperature of a load from a state of the heat: at the nodes, and where an expansion depends on
        the temperature its integral from the temperature without stress, over the number of the model."""
        cold, laws = self.spec["heat"]["reference"], self.spec["materials"]
        self._compare(m, state)
        if not any(isinstance(v["alpha"], Mapping) for v in laws.values()):
            return state.T - cold
        out = (state.T - cold)[m.mesh.cells]
        for i, v in enumerate(laws.values()):
            if isinstance(v["alpha"], Mapping):
                cells = np.flatnonzero(m.material_of == i)
                law, zero = self._stress_law(v["alpha"])
                known = state.model.within(state.T, law, cells, "thermal expansion", state.bounds, state.t)
                out[cells] = known.integral(cold + zero, state.T[m.mesh.cells[cells]] + zero) / m.materials[i].alpha
        return out if len(laws) > 1 else _of_nodes(m.mesh, out)

    def _compare(self, m: ElasticModel, state: HeatSolution) -> None:
        """Say where the expansion of a record at one temperature is far from what the record knows of the others."""
        cold = self.spec["heat"]["reference"]
        for i, (name, v) in enumerate(self.spec["materials"].items()):
            record = self.spec["records"].get(name)
            if record is None or isinstance(v["alpha"], Mapping) or not v["alpha"]:
                continue
            law = ENGINEERING_MATERIALS[record["id"]].laws.get("contraction")
            zero = 0.0 if self.units is None else self.units.temperature_offset
            if law is None or not law.domain[0] <= cold + zero <= law.domain[1]:
                continue
            T = state.T[np.unique(m.mesh.cells[m.material_of == i])]
            T = np.clip(T, law.domain[0] - zero, law.domain[1] - zero)
            far = float(T[int(np.argmax(np.abs(T - cold)))])
            real = float(law.value(far + zero) - law.value(cold + zero))
            off = abs(v["alpha"] * (far - cold) - real)
            if off > 0.05 * abs(real):
                text = (f"{name or 'material'}: between {cold:g} and {far:.4g} the record {record['id']} knows a "
                        f"strain of {real:.4g}, and its expansion at one temperature makes "
                        f'{v["alpha"] * (far - cold):.4g} of it; alpha: {{law: "@{record["id"]}.alpha"}} takes the law')
                if text not in m.warnings:
                    m.warnings.append(text)

    def yields(self, m: ElasticModel) -> list[Any]:
        """The yield stress of every material (None: not given); one that depends on the temperature as (n_nodes,)."""
        out: list[Any] = []
        for i, v in enumerate(self.spec["materials"].values()):
            y = v["yield"]
            if isinstance(y, Mapping):
                h = self.spec["heat"]
                state = m.heat if m.heat_history is None else m.heat_history.states[h["state"]]
                cells = np.flatnonzero(m.material_of == i)
                law, zero = self._stress_law(y)
                y = np.asarray(state.model.within(state.T, law, cells, "yield stress", state.bounds, state.t).value(
                    state.T + zero))
            out.append(y)
        return out

    def heat_model(self, mesh: Mesh) -> HeatModel:
        """Conduction on a mesh, from the section ``heat``."""
        s, step = self.spec, "materials"
        zero = 0.0 if self.units is None else self.units.temperature_offset

        def every(key: str, label: str) -> Any:
            """A property of the part, or region by region; the heat capacity per volume."""
            out = {name: _of_temperature(v[key], label, self.units, zero, 1.0 if key == "k" else v["rho"])
                   for name, v in s["materials"].items()}
            return out[""] if len(out) == 1 and "" in out else out
        try:
            m = HeatModel(mesh, every("k", CONDUCTIVITY_UNITS[0]), s["thickness"], s["plane"] == "axisymmetric",
                          every("c", CAPACITY_UNITS[0]) if s["heat"]["time"] is not None or self.heats_itself else
                          None, zero,
                          sigma=STEFAN_BOLTZMANN if self.units is None else self.units.from_si(STEFAN_BOLTZMANN,
                                                                                               _PER_KELVIN_4))
            for i, q in enumerate(s["heat"]["joints"]):
                step = f"heat.joints.{i}"
                m.joint(select(m, q["from"], True), select(m, q["to"], True), q["h"],
                        q["name"] or f"{place_text(q['from'])} to {place_text(q['to'])}")
            for i, b in enumerate(s["heat"]["boundaries"]):
                step = f"heat.boundaries.{i}"
                name = b["name"] or ("room" if b["type"] == "room" else place_text(b["where"]))
                given = b.get("value") if b.get("field") is None else b["field"]
                if b["type"] == "temperature":
                    m.held(select(m, b["where"], False), given, name)
                elif b["type"] == "convection":
                    m.convection(select(m, b["where"], True), b["h"], b["ambient"], name)
                elif b["type"] == "radiation":
                    m.radiation(select(m, b["where"], True), b["emissivity"], b["surroundings"], name)
                elif b["type"] == "room":
                    m.enclosure([(select(m, q["where"], True), q["emissivity"]) for q in b["faces"]], b["surroundings"],
                                name, names=[place_text(q["where"]) for q in b["faces"]])
                else:
                    m.flux(select(m, b["where"], True), given, name)
            for i, q in enumerate(s["heat"]["source"]):
                step = f"heat.source.{i}"
                m.source(q["value"] if q["field"] is None else q["field"], q["region"],
                         "source" if q["region"] is None else f"source in {q['region']}")
        except (InvertedElementError, DegenerateElementError):
            raise
        except ValueError as e:
            raise ConfigError(str(e), step) from e
        return m

    @staticmethod
    def _asks(m: ElasticModel, q: Mapping[str, Any]) -> None:
        """Refuse a result or a limit at a place, in a region or of a support that the model does not have."""
        if q.get("where") is not None:
            select(m, q["where"], False)
        if q.get("region"):
            m.mesh.region(q["region"])
        if q["kind"] == "joint":
            if m.dim != 3:
                raise ModelError("the stress of a joint is one of a solid")
            for name in q["between"]:
                if name not in m.mesh.regions:
                    raise ModelError(f"no region {name!r}; the mesh has {', '.join(m.mesh.regions) or 'none'}")
            interface_facets(m.mesh, *q["between"])
        if q["kind"] == "line":
            points_through(m.mesh, *q["line"])
        if q["kind"] == "section":
            layer_of(m, q["section"], q["normal"], q["region"], q["up"])
        known = m.supports()
        if q["kind"] == "reaction" and q["reaction"] not in known:
            raise ModelError(f"no support {q['reaction']!r}{suggest(q['reaction'], known)}; there are "
                             f"{', '.join(known) or 'none'}")

    def goal(self, m: ElasticModel) -> Goal:
        """``solve.goal`` on a mesh."""
        q = self.spec["solve"]["goal"]
        try:
            if q["kind"] == "displacement":
                got = goals.mean_displacement(m, select(m, q["where"], True), q["displacement"], q["case"])
                return replace(got, name=f"mean displacement {q['displacement']} of {place_text(q['where'])}")
            if q["kind"] == "reaction":
                return goals.force_of_support(m, q["reaction"], q["along"], q["case"])
            if q["kind"] == "point":
                return goals.motion_of_point(m, q["point"], q["motion"], q["case"])
            return goals.mean_stress(m, q["stress"][0], q["stress"][1], q["region"], q["case"])
        except (ModelError, ValueError) as e:
            raise ConfigError(str(e), "solve.goal") from e

    def _support(self, m: ElasticModel, c: dict[str, Any], i: int) -> None:
        kind = c["type"]
        if kind == "point":
            if c["stiffness"] is not None:
                m.spring_remote(c["point"], c["stiffness"])
                return
            m.fix_remote(c["point"], c["components"])
        elif kind == "springs":
            m.springs(select(m, c["where"], True), c["normal"], c["tangential"])
            return
        elif kind == "floor":
            way = None if c["normal"] is None else axis_of(c["normal"])
            if way is not None and np.any(way[m.dim:]):
                raise ModelError("the normal of the floor of a plane part lies in its plane")
            m.floor(select(m, c["where"], True), None if way is None else way[:m.dim], c["gap"], c["friction"],
                    c["name"])
            return
        elif kind == "fixed":
            m.fix(select(m, c["where"], False), c["components"])
        else:
            m.roller(select(m, c["where"], True))
        m.rows[-1].label = support_name(c, i)

    def _load(self, m: ElasticModel, q: dict[str, Any], case: str) -> None:
        kind = q["type"]
        if kind == "gravity":
            m.gravity(q["acceleration"], case=case)
        elif kind == "spin":
            m.spin(q["rate"], q["axis"], q["point"], case=case)
        elif kind == "temperature":
            state = m.heat if m.heat_history is None else m.heat_history.states.get(q["from"])
            m.temperature(np.zeros(m.mesh.n_nodes) if q["from"] is not None and state is None else
                          self._grown(m, state) if q["from"] is not None else
                          q["change"] if q["field"] is None else q["field"], case=case)
        elif kind == "point":
            m.load_remote(q["point"], q["force"], q["moment"], case=case)
        elif kind == "displacement":
            v = q["value"]
            m.fix(select(m, q["where"], False), q["components"], v[0] if len(v) == 1 else v, case=case)
            m.rows[-1].label = q["name"] or f"displacement {place_text(q['where'])}"
        else:
            f = select(m, q["where"], True)
            if kind == "pressure":
                m.pressure(f, q["value"] if q["field"] is None else q["field"], case=case)
            elif kind == "traction":
                parts = q["field"]
                m.traction(f, np.asarray(q["value"], float) if parts is None else
                           lambda x: np.stack([p(x) for p in parts], axis=1), case=case)
            elif kind == "force":
                m.force(f, q["force"], q["moment"], q["about"], case=case)
            elif kind == "hydrostatic":
                m.hydrostatic(f, q["density"], q["g"], q["level"], up=q["up"], case=case)
            else:
                m.bearing(f, q["force"], case=case)


def axis_of(v: Any) -> np.ndarray:
    """The unit vector of an axis that is a letter or three numbers."""
    a = np.eye(3)["xyz".index(v)] if isinstance(v, str) else np.asarray(v, float)
    return np.asarray(a / np.linalg.norm(a))


def _law(v: Mapping[str, Any], large: bool) -> Any:
    """The law of a material of the file."""
    q = v["law"]
    kind = q["type"]
    if kind in YIELDING:
        K, G = v["E"] / (3.0 * (1.0 - 2.0 * v["nu"])), v["E"] / (2.0 * (1.0 + v["nu"]))
        if kind == "chaboche":
            return Chaboche(K, G, v["yield"], q["C"], q["gamma"], q["Q"], q["b"])
        if kind == "hill":
            round_ = q["across"] is not None                                          # the same all around its axis
            c = hill48_from_yields(v["yield"], q["between"], q["across"], q["angle"]) if round_ else \
                hill48_from_ratios(*q["r"]) if q["r"] is not None else q["coefficients"]
            return Hill48(K, G, v["yield"], c, q["hardening"], q["saturation"], q["rate"] or 0.0,
                          hill_axes(axis_of(q["axis"]), None if round_ else axis_of(q["normal"] or "z")))
        return (FiniteJ2Hencky if large else PhysicalJ2)(K, G, v["yield"], q["hardening"], q["saturation"],
                                                         q["rate"] or 0.0)
    if kind == "mooney_rivlin":
        return MooneyRivlin(q["C10"], q["C01"], q["kappa"])
    if kind == "yeoh":
        return Yeoh(q["C10"], q["C20"], q["C30"], q["kappa"])
    if kind == "ogden":
        return Ogden(q["mu"], q["alpha"], q["kappa"])
    return Gent(q["mu"], q["Jm"], q["kappa"]) if kind == "gent" else ArrudaBoyce(q["mu"], q["N"], q["kappa"])


def _of_nodes(mesh: Mesh, values: np.ndarray) -> np.ndarray:
    """(n_nodes,) of values (n_cells, nodes) that are the same in every cell around a node."""
    out = np.zeros(mesh.n_nodes)
    out[mesh.cells] = values
    return out


class _Expansion(PropertyFunction):
    """The thermal expansion of a record, which has the contraction since 293 K: its derivative, and exactly its
    difference as the integral."""

    def __init__(self, contraction: PropertyFunction) -> None:
        super().__init__("1/K", contraction.source, contraction.domain, "error", False, "K")
        self.contraction = contraction

    def _value(self, T: np.ndarray) -> np.ndarray:
        return np.asarray(self.contraction.derivative(T))

    def _integral(self, T0: np.ndarray, T1: np.ndarray) -> np.ndarray:
        return np.asarray(self.contraction.value(T1)) - np.asarray(self.contraction.value(T0))


class _Scaled(PropertyFunction):
    """A law of a record in the units of a file: ``factor`` times it."""

    def __init__(self, law: PropertyFunction, factor: float, units: str) -> None:
        super().__init__(units, law.source, law.domain, "error", True, "K")
        self.law, self.factor = law, factor

    def _value(self, T: np.ndarray) -> np.ndarray:
        return np.asarray(self.factor * np.asarray(self.law.value(T)))

    def _derivative(self, T: np.ndarray) -> np.ndarray:
        return np.asarray(self.factor * np.asarray(self.law.derivative(T)))

    def _integral(self, T0: np.ndarray, T1: np.ndarray) -> np.ndarray:
        return np.asarray(self.factor * np.asarray(self.law.integral(T0, T1)))


def _of_temperature(v: Any, label: str, units: units_module.UnitSystem | None, zero: float, times: float) -> Any:
    """A number or a law of the file, ``times`` a number, as :class:`~toporlogy.fem.mesh.heat_model.HeatModel` wants it:
    laws of the absolute temperature with values in the units of the file."""
    if isinstance(v, list):
        return [x * times for x in v]
    if not isinstance(v, Mapping):
        return v * times
    if "table" in v:
        T, y = np.array(v["table"], float).T
        return PiecewiseLinear(T + zero, y * times, label, "a table of the file", positive=bool((y > 0.0).all()))
    name, _, key = v["law"][1:].partition(".")
    assert units is not None
    if key == "alpha":
        return _Expansion(ENGINEERING_MATERIALS[name].laws["contraction"])
    return _Scaled(ENGINEERING_MATERIALS[name].laws[key], times * units.from_si(1.0, units_module.parse_quantity(
        f"1 {PROPERTY_UNITS[key]}")[1]), label)


def support_name(c: Mapping[str, Any], i: int) -> str:
    """Name of a support in the results."""
    if c.get("name"):
        return str(c["name"])
    return f"point {c['point']}" if c["type"] == "point" else place_text(c["where"]) or f"support {i}"


def place_text(on: Any) -> str:
    """A place in words."""
    if isinstance(on, str):
        return on
    if isinstance(on, list):
        return " + ".join(place_text(v) for v in on)
    if not isinstance(on, Mapping):
        return ""

    def one(v: Any) -> str:
        return v if isinstance(v, str) else f"{v:g}" if isinstance(v, int | float) else type(v).__name__.lower()
    return ", ".join(f"{k}: " + (" to ".join(map(one, v)) if isinstance(v, list | tuple) else one(v))
                     for k, v in on.items() if k != "tol")


def select(model: OnMesh, on: Any, faces: bool) -> Any:
    """Facets (nf, 2) or, with ``faces`` False, nodes of a place (module notes)."""
    mesh = model.places
    if isinstance(on, str):
        return model.facets(on) if faces else model.nodes(on)
    if isinstance(on, list | tuple):
        got = [select(model, v, faces) for v in on]
        return np.unique(np.concatenate(got), axis=0)
    size = float(np.ptp(mesh.points, axis=0).max())
    tol = float(on.get("tol", 1e-6 * size))
    used = mesh.points[mesh.used_nodes()]

    def inside(X: np.ndarray) -> np.ndarray:
        ok = np.ones(len(X), bool)
        for key, v in on.items():
            if key in ("tol", "set"):
                continue
            if key == "shape":
                ok &= np.abs(v.sdf(X)) < max(tol, 1e-4 * size)
                continue
            i = "xyz".index(key)
            ends = [used[:, i].min() if c == "min" else used[:, i].max() if c == "max" else float(c)
                    for c in (v if isinstance(v, list | tuple) else (v, v))]
            ok &= (X[:, i] >= ends[0] - tol) & (X[:, i] <= ends[1] + tol)
        return ok
    try:
        if "set" not in on:
            return model.facets(inside) if faces else model.nodes(inside)
        if faces:
            f = model.facets(on["set"])
            f = f[np.array([inside(x).all() for x in mesh.points[mesh.facet_nodes(f)]], bool)]
        else:
            f = model.nodes(on["set"])
            f = f[inside(mesh.points[f])]
    except ModelError as e:
        if "chosen" not in str(e):
            raise
        f = np.zeros(0, int)
    if not len(f):
        raise ModelError(f"no {'face' if faces else 'node'} is at {place_text(on)}")
    return f


def _coordinate(v: Any, path: str) -> Any:
    """``min``, ``max`` or a length."""
    return v if isinstance(v, str) and v in ("min", "max") else _ANY.of(_L)(v, path)


def _place(on: Any, dim: int, path: str, errors: list[tuple[str, str]], context: BuildContext) -> Any:
    """``on`` with numbers instead of values with units, shapes built."""
    if isinstance(on, str) and on:
        return on
    if isinstance(on, list) and on:
        return [_place(v, dim, f"{path}.{i}", errors, context) for i, v in enumerate(on)]
    if not isinstance(on, Mapping) or not on:
        errors.append((path, "expected a name, a list of names, or {x: min | max | number | [from, to], set: name, "
                       f"shape: {{…}}}}, got {on!r}"))
        return ""
    out: dict[str, Any] = {}
    axes = "xyz"[:dim]
    for k, v in on.items():
        at = join(path, str(k))
        try:
            if k == "shape":
                before = len(errors)
                spec = REGISTRY.resolve("shape", v, at, errors)
                if spec is not None and len(errors) == before:
                    out[k] = REGISTRY.build("shape", spec, context, at)
            elif k == "set":
                out[k] = _TEXT(v, at)
            elif k == "tol":
                out[k] = POSITIVE.of(_L)(v, at)
            elif k in tuple(axes) and isinstance(v, list | tuple):
                if len(v) != 2:
                    raise ConfigError(f"expected [from, to], got {v!r}", at)
                out[k] = lo, hi = [_coordinate(w, at) for w in v]
                if not isinstance(lo, str) and not isinstance(hi, str) and lo > hi:
                    raise ConfigError(f"expected [from, to] with from <= to, got {v!r}", at)
            elif k in tuple(axes):
                out[k] = _coordinate(v, at)
            else:
                raise ConfigError(f'unknown key "{k}"; there are {", ".join(axes)}, set, shape, tol', at)
        except ConfigError as e:
            errors.extend(e.errors)
    if not set(out) - {"tol"} and set(on) <= {"tol"}:
        errors.append((path, "a tolerance alone chooses nothing"))
    return out


def _parts(raw: Mapping[str, Any], folder: Path, errors: list[tuple[str, str]], context: BuildContext) -> list[_Part]:
    if ("part" in raw) == ("parts" in raw):
        errors.append(("part", "one of part and parts is needed"))
        return []
    many = raw.get("parts") if "parts" in raw else {"": raw["part"]}
    if not isinstance(many, Mapping) or not many:
        errors.append(("parts", "expected a mapping name → part"))
        return []
    out = []
    for name, spec in many.items():
        path = f"parts.{name}" if name else "part"
        own = dict(spec) if isinstance(spec, Mapping) else spec
        mesh_spec = own.pop("mesh", None) if isinstance(own, dict) else None
        s = typed(own, TABLES["part"], "part", path, errors)
        common = raw.get("mesh") or {}
        odd = [(at, v) for at, v in (("mesh", common), (join(path, "mesh"), mesh_spec or {}))
               if not isinstance(v, Mapping)]
        if odd:
            errors += [(at, f"expected a mapping with {', '.join(_MESH)}; got {v!r}") for at, v in odd]
            continue
        at = "mesh" if mesh_spec is None else join(path, "mesh")
        m = {k: p.default for k, p in _MESH.items()}
        m.update(read_mapping({**common, **(mesh_spec or {})}, _MESH, at, errors))
        if not s:
            continue
        part = _Part(str(name), s, m)
        if not any(p == path or p.startswith(path + ".") for p, _ in errors):
            _prepare(part, path, folder, errors, context)
        out.append(part)
    return out


def _prepare(p: _Part, path: str, folder: Path, errors: list[tuple[str, str]], context: BuildContext) -> None:
    """Drawings, shapes and files of a part; the element that goes with it."""
    s, m = p.spec, p.mesh
    kind = s["type"]
    flat = kind in ("rectangle", "drawing")
    allowed = ("T3", "T6", "Q4", "Q9") if flat else ("T4", "T10") if kind in ("solid", "step") else (
        "T4", "T10", "H8")
    if kind == "file":
        where = Path(s["path"])
        where = where if where.is_absolute() else folder / where
        try:
            p.file = read_mesh(where, s["scale"])
            if s["names"]:
                p.file = renamed(p.file, {str(k): str(v) for k, v in s["names"].items()})
        except (OSError, ValueError) as e:
            errors.append((join(path, "path"), str(e)))
        if m["thin"] and p.file is not None and p.file.element != "H8":
            errors.append(("mesh.thin", f"is for H8 cells; the file has {p.file.element}"))
        return
    m["element"] = m["element"] or ("T6" if flat else "H8" if m["thin"] else "T10")
    if m["element"] not in allowed:
        errors.append(("mesh.element", f"{m['element']} is not possible for {kind}; there are {', '.join(allowed)}"))
    if m["thin"] and m["element"] != "H8":
        errors.append(("mesh.thin", "is for H8 cells, which box, extruded, wall and revolved parts can have"))
    if kind in ("rectangle", "box"):
        return
    if m["size"] is None and not any(at.endswith("mesh.size") for at, _ in errors):
        errors.append(("mesh.size", "is missing: the length of the cells"))
    if m["program"] is not None and kind not in ("solid", "step") or m["program"] == "own" and kind == "step":
        errors.append(("mesh.program", "a STEP file is read by gmsh" if kind == "step" else
                       f"is for parts of the type solid; {kind} has a mesher of its own"))
    if kind == "step":
        _read_step(p, path, folder, errors)
        return
    if kind == "solid":
        before = len(errors)
        shapes = _shapes(s["shapes"], join(path, "shapes"), errors)
        if len(errors) > before:
            return
        from toporlogy.configuration.helpers import _combine
        try:
            p.shape = _combine([REGISTRY.build("shape", v, context, f"{path}.shapes.{i}")
                                for i, v in enumerate(shapes)])
        except ValueError as e:
            errors.append((join(path, "shapes"), str(e)))
            return
        for name, v in (s["faces"] or {}).items():
            before = len(errors)
            got = _shapes([v], f"{path}.faces.{name}", errors)
            if got and len(errors) == before:
                p.faces[str(name)] = REGISTRY.build("shape", got[0], context, f"{path}.faces.{name}")
        if m["program"] == "gmsh":
            _for_gmsh(p, shapes, path, errors)
        elif m["near"] and not p.name:
            errors.append(("mesh.near", "the cells of a free solid have one size; with program: gmsh they need not"))
        return
    if kind == "wall":
        p.line = line_of(s["line"], join(path, "line"), errors)
        if (s["thickness"] is None) == (s["plies"] is None):
            errors.append((join(path, "thickness"), "one of thickness and plies is needed"))
            return
        if s["plies"] is not None:
            s["plies"] = [read_mapping(v, _PLY, f"{path}.plies.{i}", errors) for i, v in enumerate(s["plies"])]
            if not s["plies"]:
                errors.append((join(path, "plies"), "is an empty list"))
            if not all(s["plies"]):
                return
            _name_plies(s["plies"], join(path, "plies"), errors)
        if p.line and m["size"] and not any(at.startswith(path) for at, _ in errors):
            try:
                p.strip(m["size"], "Q4")
            except ValueError as e:
                errors.append((join(path, "line"), str(e)))
        return
    p.outline = read_outline(s, path, errors)
    if kind == "extruded":
        if (s["height"] is None) == (s["layers"] is None):
            errors.append((join(path, "height"), "one of height and layers is needed"))
        elif s["layers"] == []:
            errors.append((join(path, "layers"), "is an empty list"))
        elif s["layers"] is not None:
            s["layers"] = [read_mapping(v, _LAYER, f"{path}.layers.{i}", errors) for i, v in enumerate(s["layers"])]
            if all(s["layers"]):
                _name_plies([v for v in s["layers"] if v["angle"] is not None], join(path, "layers"), errors)


def _name_plies(plies: list[dict[str, Any]], path: str, errors: list[tuple[str, str]]) -> None:
    """A name for every ply without one; one name, one angle."""
    angles: dict[str, float] = {}
    if any(at.startswith(path) for at, _ in errors):
        return
    for i, v in enumerate(plies):
        v["name"] = v["name"] or f"ply{i + 1}"
        if angles.setdefault(v["name"], v["angle"]) != v["angle"]:
            errors.append((path, f"two plies are called {v['name']!r} and have different angles: a name stands for one "
                           "region with one direction"))


def _read_step(p: _Part, path: str, folder: Path, errors: list[tuple[str, str]]) -> None:
    """The faces and bodies of a STEP file. Its millimetres become the unit of the analysis file."""
    s, where = p.spec, Path(p.spec["path"])
    p.source = where if where.is_absolute() else folder / where
    p.factor = s["scale"] * (1.0 if units_module.active() is None else POSITIVE.of(_L)("1 mm", path))
    try:
        p.solid = cad_solid(p.source, p.factor)
    except ValueError as e:
        errors.append((join(path, "path"), str(e)))
        return
    n = len(p.solid.faces)
    for name, numbers in (s["names"] or {}).items():
        at = join(path, f"names.{name}")
        errors += [(at, f"there is no face {k}; the solid has {n}, and analyse FILE --check lists them")
                   for k in numbers if k > n]
        if re.fullmatch(r"face\d+", name):
            errors.append((at, "is a name that the faces have already"))
    known = {f.name for f in p.solid.faces} | set(s["names"] or {})
    errors += [(f"mesh.near.{k}", f"there is no face {k!r}{suggest(str(k), sorted(known))}")
               for k in p.mesh["near"] or {} if k not in known]


def _for_gmsh(p: _Part, shapes: list[dict[str, Any]], path: str, errors: list[tuple[str, str]]) -> None:
    """The shapes of a solid in the words of the kernel."""
    out = []
    for i, v in enumerate(shapes):
        if v["type"] not in SHAPES:
            errors.append((f"{path}.shapes.{i}", f"gmsh is asked to build {', '.join(SHAPES)} only; without "
                           f"mesh.program this library makes the mesh, also of {v['type']}"))
            continue
        values = {k: x for k, x in v.items() if k not in ("type", "op")}
        if v["type"] == "torus" and isinstance(values["axis"], str):
            values["axis"] = np.eye(3)["xyz".index(values["axis"])].tolist()
        out.append({"kind": v["type"], "op": v["op"], "values": values})
    if len(out) < len(shapes):
        return
    lo, hi = (np.asarray(b, float) for b in p.shape.bbox())
    p.source, p.factor = out, float(np.max(hi - lo)) / 100.0
    try:
        p.solid = cad_solid(out, p.factor)
    except ValueError as e:
        errors.append((join(path, "shapes"), str(e)))


def _shapes(specs: Any, path: str, errors: list[tuple[str, str]]) -> list[dict[str, Any]]:
    specs = specs if isinstance(specs, list) else [specs]
    out = [REGISTRY.resolve("shape", v, f"{path}.{i}", errors) for i, v in enumerate(specs)]
    return [v for v in out if v is not None]


def read_analysis(source: str | Path | Mapping[str, Any], folder: str | Path | None = None) -> Analysis:
    """Read and check a file (or its content as a mapping, with the ``folder`` for relative paths). Raises
    :class:`~toporlogy.configuration.registry.ConfigError` with all problems and their places."""
    from toporlogy.configuration.components import register_all
    register_all()
    if isinstance(source, Mapping):
        raw, base, stem = dict(source), Path(folder or "."), "analysis"
    else:
        path = Path(source)
        raw = read_config(path)                                               # a key given twice is an error, too
        base, stem = Path(folder) if folder is not None else path.parent, path.stem
    errors: list[tuple[str, str]] = []
    for k in raw:
        if k not in ANALYSIS_KEYS:
            errors.append((str(k), f'unknown key "{k}"{suggest(str(k), ANALYSIS_KEYS)}'))
    try:
        units_module.check_schema_version(raw.get("schema_version"))
        system = None if raw.get("units") is None else units_module.UnitSystem.from_config(raw["units"])
    except units_module.UnitError as e:
        raise ConfigError(str(e), "units") from e
    context = BuildContext(extra={"folder": base})
    with units_module.use(system):
        a = Analysis(str(raw.get("name") or stem), base, {}, _parts(raw, base, errors, context), system, raw)
        a.spec = _rest(raw, a, errors, context)
    if errors and "material" in raw:                             # the plies share it: said once, where it stands
        plies = [f"materials.{k}" for k in a.spec["materials"] if k]
        errors = list(dict.fromkeys((next((f"material{at[len(k):]}" for k in plies if at.startswith(k)), at), text)
                                    for at, text in errors))
    if errors:
        raise ConfigError(errors)
    return a


def _rest(raw: Mapping[str, Any], a: Analysis, errors: list[tuple[str, str]], context: BuildContext) -> dict[str, Any]:
    """Everything but the parts. Problems of the parts are in ``errors`` already; all of them are told at once."""
    known = bool(a.parts) and all(p.spec["type"] != "file" or p.file is not None for p in a.parts)
    dim = a.dim if known else 3
    dims = {2 if p.spec["type"] in ("rectangle", "drawing") else p.file.dim if p.file is not None else 3
            for p in a.parts}
    if known and len(dims) > 1:
        errors.append(("parts", "plane and solid parts do not go into one model"))

    def section(key: str, what: str) -> dict[str, Any]:
        """A mapping of the file; nothing if it is missing."""
        v = raw.get(key)
        if v is None:
            return {}
        if not isinstance(v, Mapping):
            errors.append((key, f"expected a mapping {what}, got {v!r}"))
            return {}
        return {str(k): x for k, x in v.items()}

    def alone(name: str, default: Any, kind: Any) -> Any:
        """A key without a section."""
        try:
            return default if raw.get(name) is None else kind(raw[name], name)
        except ConfigError as e:
            errors.extend(e.errors)
            return default
    out: dict[str, Any] = {"plane": alone("plane", "stress", Word(PLANES)),
                           "thickness": alone("thickness", 1.0, POSITIVE.of(_L))}
    if known and dim == 3:
        errors += [(k, "is for plane parts only") for k in ("thickness", "plane") if k in raw]
    elif out["plane"] == "axisymmetric" and "thickness" in raw:
        errors.append(("thickness", "an axisymmetric part goes once around its axis x = 0 and has none"))
    if ("material" in raw) == ("materials" in raw):
        errors.append(("material", "one of material and materials (region → material) is needed"))
        out["materials"] = {}
    elif "material" in raw:
        out["materials"] = {"": raw["material"]}
    else:
        out["materials"] = section("materials", "region → {E, nu, …}")
        if not out["materials"]:
            errors.append(("materials", "expected a mapping region → {E, nu, …}"))
    out["records"] = {}
    for k, v in out["materials"].items():
        path = f"materials.{k}" if k else "material"
        full, record = _from_card(v, path, a.folder, errors) if isinstance(v, Mapping) and v.get("card") is not None \
            else _from_catalog(v, path, errors)
        out["materials"][k] = read_mapping(full, _MATERIAL, path, errors)
        if record is not None:
            out["records"][k] = record
    _spread_plies(a, out, errors)
    for k, m in out["materials"].items():
        _read_law(m, join(f"materials.{k}" if k else "material", "law"), errors)
        if m and m.get("orthotropic") is not None:
            _read_orthotropic(m, f"materials.{k}" if k else "material", dim, "history" in raw, errors)
        if m and m.get("strength") is not None:
            at = join(f"materials.{k}" if k else "material", "strength")
            m["strength"] = read_mapping(m["strength"], _STRENGTH, at, errors)
        if m and m.get("fatigue") is not None:
            m["fatigue"] = read_curve(m["fatigue"], join(f"materials.{k}" if k else "material", "fatigue"), errors)
        if m and m.get("fracture") is not None:
            m["fracture"] = read_mapping(m["fracture"], _FRACTURE, join(f"materials.{k}" if k else "material",
                                                                        "fracture"), errors)
        if m and m.get("growth") is not None:
            m["growth"] = read_growth_law(m["growth"], join(f"materials.{k}" if k else "material", "growth"), errors)

    def entries(key: str) -> list[Any]:
        v = raw.get(key) or []
        return v if isinstance(v, list) else [v]

    def fitting(spec: dict[str, Any], table: Mapping[str, Param], path: str) -> dict[str, Any]:
        if spec and known:
            errors.extend(misfits(spec, table, dim, path))
        return spec

    def entry(spec: Any, kind: str, path: str) -> dict[str, Any]:
        out = typed(spec, TABLES[kind], kind, path, errors)
        if out:
            fitting(out, TABLES[kind][out["type"]], path)
        if not out or kind not in ("load", "boundary"):
            return out
        return formulas(out, ONE_OF.get(("boundary " if kind == "boundary" else "") + out["type"], ()), path)

    def formulas(spec: dict[str, Any], keys: tuple[str, ...], path: str) -> dict[str, Any]:
        given = [k for k in keys if spec.get(k) is not None]
        if keys and len(given) != 1 and all(k in spec for k in keys):
            errors.append((path, f"needs one of {', '.join(keys)}" + (f", got {' and '.join(given)}" if given else "")))
        elif spec.get("field") is not None:
            many = isinstance(spec["field"], list)
            texts = spec["field"] if many else [spec["field"]]
            try:
                if many and len(texts) != dim:
                    raise ConfigError(f"needs {dim} formulas, one for each direction", join(path, "field"))
                f = [Formula(str(t), dim, join(path, "field"), out["plane"] == "axisymmetric") for t in texts]
                spec["field"] = f if many else f[0]
            except ConfigError as e:
                errors.extend(e.errors)
        return spec

    def places(spec: dict[str, Any], path: str) -> dict[str, Any]:
        for k in ("where", "to", "low", "high") + (("from",) if "to" in spec else ()):
            if k in spec and (spec[k] is not None or k != "where" or "kind" not in spec):
                spec[k] = _place(spec[k], dim, join(path, k), errors, context)
        return spec
    out["cracks"] = {str(k): read_mapping(v, _CRACK, f"cracks.{k}", errors)
                     for k, v in section("cracks", "name → {face: line of the drawing}").items()}
    for k, v in out["cracks"].items():
        if v and (v.get("face") is None) == (v.get("between") is None):
            errors.append((f"cracks.{k}", "one of face (a line of the drawing) and between (two regions) is needed"))
        for q, (lo, hi) in ((v or {}).get("where") or {}).items():
            if q not in "xyz"[:dim or 3]:
                errors.append((f"cracks.{k}.where.{q}", "is no axis of this part; there are "
                               + ", ".join("xyz"[:dim or 3])))
            elif not lo < hi:
                errors.append((f"cracks.{k}.where.{q}", "needs a smaller and a larger number"))
    if out["cracks"] and out["plane"] == "axisymmetric":
        errors.append(("cracks", "in a section of a body of revolution are rings, which are not supported; make a "
                       "solid of it (revolved)"))
    pts = section("points", "name → {where: face, at: place}")
    out["points"] = {k: places(fitting(read_mapping(v, _POINT, f"points.{k}", errors), _POINT, f"points.{k}"),
                               f"points.{k}") for k, v in pts.items()}
    for k, v in out["points"].items():
        if v.get("inertia") is not None and len(v["inertia"]) != (3 if dim == 3 else 1):
            errors.append((f"points.{k}.inertia", "is one number for each axis: three in space, one in the plane"))
    out["supports"] = [places(entry(v, "support", f"supports.{i}"), f"supports.{i}")
                       for i, v in enumerate(entries("supports"))]
    out["connections"] = [places(entry(v, "connection", f"connections.{i}"), f"connections.{i}")
                          for i, v in enumerate(entries("connections"))]
    loads = raw.get("loads") or {}
    loads = loads if isinstance(loads, Mapping) else {"load": loads}
    out["loads"] = {}
    for case, items in loads.items():
        items = items if isinstance(items, list) else [items]
        if not items:
            errors.append((f"loads.{case}", "is an empty load case"))
        out["loads"][str(case)] = [places(entry(v, "load", f"loads.{case}.{i}"), f"loads.{case}.{i}")
                                   for i, v in enumerate(items)]
    for case, items in out["loads"].items():
        for i, q in enumerate(items):
            n = (dim if q["components"] == "all" else len(q["components"])) if q.get("type") == "displacement" and \
                q.get("value") and q.get("components") else 1
            if n > 1 and len(q["value"]) not in (1, n):
                errors.append((f"loads.{case}.{i}.value", f"needs one number or {n}, got {len(q['value'])}"))
    errors += _connections(out)
    bolts = [c for c in out["connections"] if c.get("type") == "bolt"]
    for c in bolts:
        if c.get("case") and c["case"] not in out["loads"]:
            out["loads"][c["case"]] = []
    if not out["loads"] and not bolts and not (raw.get("modes") or 0) and not {"heat", "response", "motion"} & set(raw):
        errors.append(("loads", "are missing (or modes: the number of natural frequencies, response, motion, or heat)"))
    out["heat"] = _heat(raw, out, entry, places, formulas, errors)
    _laws_of_stress(raw, out, errors)
    cases = list(out["loads"]) or (["load"] if bolts else [])
    out["combinations"] = {}
    for name, f in section("combinations", "name → {case: factor}").items():
        at = f"combinations.{name}"
        try:
            factors = Table(_ANY, "factor of a load case")(f, at)
        except ConfigError as e:
            errors.extend(e.errors)
            continue
        errors += [(f"{at}.{k}", f'no load case "{k}"{suggest(k, cases)}') for k in factors if k not in cases]
        if name in cases:
            errors.append((at, "is the name of a load case already"))
        out["combinations"][name] = factors
    out["solve"] = read_mapping(raw.get("solve") or {}, _SOLVE, "solve", errors)
    if out["solve"].get("error") is not None and a.parts and not a.can_refine:
        errors.append(("solve.error", "a mesh from a file, a rectangle or a box cannot be refined; without this key "
                       "the error is estimated only"))
    if out["solve"].get("error") is not None and not out["loads"] and not bolts:
        errors.append(("solve.error", "refines for stresses and needs loads"))
    if out["solve"].get("peak") is not None and out["solve"].get("error") is None:
        errors.append(("solve.peak", "needs solve.error as well"))
    if out["solve"].get("goal") is not None:
        out["solve"]["goal"] = _read_goal(out, cases, places, errors)
    both = [*cases, *out["combinations"]]
    out["modes_under"] = None
    if isinstance(raw.get("modes"), Mapping):
        q = read_mapping(raw["modes"], _MODES, "modes", errors)
        out["modes"], out["modes_under"] = q.get("number") or 0, q.get("under")
        if q.get("under") is not None and q["under"] not in both:
            errors.append(("modes.under", f'no load case "{q["under"]}"{suggest(q["under"], both)}'))
        elif q.get("under") is not None and out["plane"] == "axisymmetric":
            errors.append(("modes.under", "a body of revolution vibrates in waves around its axis too, which its "
                           "section does not have; make a solid of it (revolved)"))
    else:
        out["modes"] = alone("modes", 0, Number(least=0, most=MODES, whole=True))
    if out["modes"] and any(not m.get("rho") for m in out["materials"].values()):
        errors.append(("modes", "every material needs a density (rho)"))
    out["response"] = _read_response(entries("response"), out, both, dim, errors)
    out["buckling"] = _read_buckling(entries("buckling"), out["plane"], both, errors)
    out["breaking"] = _read_breaking(entries("breaking"), out, cases, raw, errors)
    if touching(out):
        errors += [(k, "is that of parts whose contacts do not open or close, which are ties; a file with contact is a "
                    "static one") for k in ("modes", "response", "buckling") if out[k]]
        if raw.get("history") is not None:
            errors.append(("history", "does not know contact yet"))
        if out["solve"].get("goal") is not None:
            errors.append(("solve.goal", "needs answers that are proportional to the loads; with contact they are not"))
    out["history"] = _read_history(raw, out, cases, errors)
    adds = "the stresses of the times of a history do not add" if out["history"] is not None else \
        "stresses with contact do not add" if touching(out) else ""
    out["fatigue"] = read_programmes(raw.get("fatigue"), both if out["history"] is None else
                                     list(out["history"].get("report") or []), a.folder, errors, adds)
    out["growth"] = read_growth(raw.get("growth"), out, errors)
    out["scatter"] = read_scatter(raw.get("scatter"), raw, a.folder, errors)
    out["modal_test"] = read_modal_tests(raw.get("modal_test"), raw, out, dim, a.folder, errors)
    bodies = raw.get("parts") or raw.get("materials")
    out["motion"] = read_motions(raw.get("motion"), out, cases, [str(k) for k in bodies] if isinstance(
        bodies, Mapping) else [], dim, _read_course, errors)
    if out["motion"] and out["history"] is not None:
        errors.append(("motion", "is that of an elastic part; it does not go together with a history"))
    if out["fatigue"] and not raw.get("growth") and all((m or {}).get("fatigue") is None for m in
                                                        out["materials"].values()):
        errors.append(("fatigue", "no material has a life curve (material.fatigue)"))
    out["imperfection"] = _read_imperfection(entries("imperfection"), out, cases, a.folder, dim, errors)
    out["residual"] = []
    for i, v in enumerate(entries("residual")):
        path = f"residual.{i}"
        q = read_mapping(v, _RESIDUAL, path, errors)
        r = read_stresses(q, path, a.folder, dim, out["plane"], errors) if q else None
        out["residual"] += [] if r is None else [r]
    if out["residual"] and out["history"] is None:
        errors.append(("residual", "needs a section history: the part finds its balance with these stresses first, and "
                       "then the loads come"))
    out["assumptions"] = {}
    for k, v in section("assumptions", "assumption → why it holds here").items():
        if k not in OF_AN_ANALYSIS:
            errors.append((f"assumptions.{k}", f'no assumption "{k}" of an analysis{suggest(k, OF_AN_ANALYSIS)}'))
        elif not isinstance(v, str) or not v.strip():
            errors.append((f"assumptions.{k}", f"needs a sentence that says why it holds here, got {v!r}"))
        else:
            out["assumptions"][k] = v.strip()
    names = both if out["history"] is None else list(out["history"].get("report") or [])
    if out["loads"] or bolts or out["modes"]:
        for name, m in out["materials"].items():
            at = f"materials.{name}" if name else "material"
            errors += [(join(at, key), "is missing") for key in ("E", "nu") if key in m and m[key] is None]
    for key, tables in (("results", RESULTS), ("limits", LIMITS)):
        out[key] = []
        for i, v in enumerate(entries(key)):
            path = f"{key}.{i}"
            q = _by_key(v, _with_unit(v, tables, out), path, errors)
            out[key].append(places(fitting(q, tables[q["kind"]], path), path) if q else q)
            errors += _asked(q, key, path, out, names, bolts)
            if out["history"] is not None and out["history"].get("large") and q and q["kind"] in ("section", "line"):
                errors.append((path, "a cut or a line through a wall is one of the part before the deformation; it is "
                               "not supported with history.large"))
    for i, c in enumerate(out["supports"]):
        if c.get("type") == "point" and c.get("point") not in out["points"]:
            errors.append((f"supports.{i}.point", f'no point "{c.get("point")}"'
                           + suggest(str(c.get("point")), list(out["points"]))))
    for case, items in out["loads"].items():
        for i, q in enumerate(items):
            if q.get("type") == "point" and q.get("point") not in out["points"]:
                errors.append((f"loads.{case}.{i}.point", f'no point "{q.get("point")}"'
                               + suggest(str(q.get("point")), list(out["points"]))))
    out["output"] = read_mapping(raw.get("output") or {}, _OUTPUT, "output", errors)
    return out


def _with_unit(v: Any, tables: Mapping[str, dict[str, Param]], out: Mapping[str, Any]
               ) -> Mapping[str, dict[str, Param]]:
    """The tables, the one of a limit on a ``response`` or a ``motion`` with the unit of the quantity that it is about.
    """
    kind = next((k for k in ("response", "motion") if isinstance(v, Mapping) and k in v and k in tables), "")
    if not kind:
        return tables
    of = out["response"] if kind == "response" else out["motion"].values()
    unit = _P if v.get("stress") else next((
        ("length", "length/time", "length/time^2")[ORDERS[w["take"]]] for r in of
        if r["name"] == v[kind] for w in r["watch"] if w["name"] == v.get("watch")), "")
    return {**tables, kind: {**tables[kind], **_table(_p("upper", ..., POSITIVE, unit))}}


def _read_goal(out: Mapping[str, Any], cases: list[str], places: Callable[..., dict[str, Any]],
               errors: list[tuple[str, str]]) -> dict[str, Any] | None:
    """``solve.goal``: the number that the mesh is refined for."""
    at, before = "solve.goal", len(errors)
    q = _by_key(out["solve"]["goal"], GOALS, at, errors)
    if not q or len(errors) > before:
        return None
    if out["solve"].get("error") is None:
        errors.append((at, "needs solve.error: the wanted relative error of this number"))
    if out["solve"].get("peak") is not None:
        errors.append((at, "one of goal and peak: the mesh is refined for a mean or for the largest stress"))
    if q["case"] is not None and q["case"] not in cases:
        errors.append((f"{at}.case", f'no load case "{q["case"]}"{suggest(q["case"], cases)}'))
    if q["kind"] == "point" and q["point"] not in out["points"]:
        errors.append((f"{at}.point", f'no point "{q["point"]}"{suggest(q["point"], list(out["points"]))}'))
    return places(q, at)


def _asked(v: Mapping[str, Any], key: str, path: str, out: Mapping[str, Any], names: list[str], bolts: list[Any]
           ) -> list[tuple[str, str]]:
    """Problems of a result or a limit with the rest of the file."""
    kind, wrong = v.get("kind"), []
    if kind == "temperature" and out["heat"] is None:
        wrong.append((path, "there is no section heat"))
    if kind == "temperature" and key == "limits" and (v.get("upper") is None) == (v.get("lower") is None):
        wrong.append((path, "needs one of upper and lower"))
    if kind == "crack":
        if v.get("crack") not in out["cracks"]:
            wrong.append((join(path, "crack"), f'no crack "{v.get("crack")}"'
                          + suggest(str(v.get("crack")), list(out["cracks"]))))
        if out["history"] is not None:
            wrong.append((path, "stress intensities are those of an elastic part without a history"))
    if kind in ("contact", "bolt"):
        known = touching(out) if kind == "contact" else [str(c.get("name")) for c in out["connections"] if c.get(
            "type") == kind]
        if v.get(kind) not in known:
            wrong.append((join(path, kind), f'no {kind} "{v.get(kind)}"{suggest(str(v.get(kind)), known)}'))
        if out["history"] is not None:
            wrong.append((path, "is for linear parts without a history"))
    if kind == "contact" and key == "limits" and sum(v.get(k) is not None for k in (
            "upper", "closed", "friction_used")) != 1:
        wrong.append((path, "needs one of upper (the largest pressure), closed (the least share of the area that "
                      "touches) and friction_used (the largest share of the friction)"))
    if kind == "joint" and out["history"] is not None:
        wrong.append((path, "the stress of a joint is one of an elastic solid without a history"))
    if kind in ("stress", "failure", "displacement", "reaction", "point", "section", "line", "strain",
                "joint", "crack") and not (out["loads"] or bolts):
        wrong.append((path, "there are no loads"))
    if kind == "stress" and (v.get("stress") in ON_A_PLANE) != (v.get("direction") is not None):
        wrong.append((join(path, "direction"), "is the normal of the plane on which the stresses normal and shear act; "
                      "it belongs to these two, and they need it"))
    if kind == "stress" and v.get("stress") in OWN_STRESSES and not any(
            (m or {}).get("orthotropic") for m in out["materials"].values()):
        wrong.append((join(path, "stress"), "is one in the axes of a material with orthotropic, and none has them"))
    if v.get("average") is not None and v.get("take") == "mean":
        wrong.append((join(path, "take"), "with average: max or min of the means"))
    if kind == "strain" and not (out["history"] is not None and any(
            (m.get("law") or {}).get("type") in YIELDING for m in out["materials"].values())):
        wrong.append((path, f"a plastic strain needs a section history and a law that yields: {', '.join(YIELDING)}"))
    if kind == "failure" and any((m or {}).get("orthotropic") for m in out["materials"].values()) and not v.get(
            "region"):
        wrong.append((path, "the criteria are for materials that are the same in all directions; with region the one "
                      "that is"))
    if kind == "failure" and v.get("failure") in ONE_STRENGTH:
        for name, m in out["materials"].items():
            q = (m or {}).get("strength") or {}
            if q.get("tension") and q.get("compression") and q["tension"] != q["compression"]:
                wrong.append((join(path, "failure"), f"{v['failure']} knows one strength; "
                              + (f"{name} has" if name else "the material has") + " another one in compression: "
                              + ", ".join(k for k in FAILURES if k not in ONE_STRENGTH)))
    what = "load case" if out["history"] is None else "time in history.report"
    wrong += [(join(path, "cases"), f'no {what} "{k}"{suggest(k, names)}') for k in v.get("cases") or []
              if k not in names]
    if kind == "response":
        of = next((r for r in out["response"] if r.get("name") == v.get("response")), None)
        names = [r.get("name") for r in out["response"]]
        if of is None:
            wrong.append((join(path, "response"), f'no response "{v.get("response")}"'
                          + suggest(str(v.get("response")), [n for n in names if n])))
        elif (v.get("watch") is None) == (v.get("stress") is None):
            wrong.append((path, "needs one of watch (the name of a watched place) and stress"))
        elif v.get("watch") is not None and v["watch"] not in (known := [w["name"] for w in of["watch"]]):
            wrong.append((join(path, "watch"), f'nothing is watched under the name "{v["watch"]}"'
                          + suggest(v["watch"], known)))
    if kind == "frequency" and not 1 <= v.get("frequency", 0) <= out["modes"]:
        wrong.append((join(path, "frequency"), f"the number of a mode, 1 to modes ({out['modes']})"))
    if kind == "buckling" and v.get("buckling") not in (known := [q.get("case") for q in out["buckling"]]):
        wrong.append((join(path, "buckling"), f'no buckling is asked for the load case "{v.get("buckling")}"'
                      + suggest(str(v.get("buckling")), [k for k in known if k])))
    if kind == "breaking" and v.get("breaking") not in (known := [q.get("case") for q in out["breaking"]]):
        wrong.append((join(path, "breaking"), f'the section breaking has no case "{v.get("breaking")}"'
                      + suggest(str(v.get("breaking")), [k for k in known if k])))
    if kind == "life" and v.get("life") not in out["fatigue"]:
        wrong.append((join(path, "life"), f'no programme "{v.get("life")}" in the section fatigue'
                      + suggest(str(v.get("life")), list(out["fatigue"]))))
    if kind == "growth" and v.get("growth") not in (known := list(out["growth"])):
        wrong.append((join(path, "growth"), f'no "{v.get("growth")}" in the section growth'
                      + suggest(str(v.get("growth")), known)))
    if kind == "motion":
        of_ = out["motion"].get(str(v.get("motion")))
        if of_ is None:
            wrong.append((join(path, "motion"), f'no "{v.get("motion")}" in the section motion'
                          + suggest(str(v.get("motion")), list(out["motion"]))))
        elif (v.get("watch") is None) == (v.get("stress") is None):
            wrong.append((path, "needs one of watch (the name of a watched place) and stress"))
        elif v.get("watch") is not None and v["watch"] not in (known := [w["name"] for w in of_["watch"]]):
            wrong.append((join(path, "watch"), f'nothing is watched under the name "{v["watch"]}"'
                          + suggest(v["watch"], known)))
    if kind == "modal_test" and v.get("modal_test") not in out["modal_test"]:
        wrong.append((join(path, "modal_test"), f'no test "{v.get("modal_test")}" in the section modal_test'
                      + suggest(str(v.get("modal_test")), list(out["modal_test"]))))
    if kind == "point" and v.get("point") not in out["points"]:
        hint = suggest(str(v.get("point")), list(out["points"]))
        wrong.append((join(path, "point"), f'no point "{v.get("point")}"{hint}'))
    if v.get("where") is not None and v.get("at") is not None:
        wrong.append((path, "one of where and at"))
    return wrong


def _from_card(v: Mapping[str, Any], path: str, folder: Path, errors: list[tuple[str, str]]
               ) -> tuple[Any, dict[str, Any] | None]:
    """A material that names a card (a file of :mod:`toporlogy.optimization.material_cards`, as ``toporlogy calibrate``
    writes it): the law with the numbers of the card in its units, and what the card says about them."""
    own, before = {str(k): x for k, x in v.items() if k != "card"}, len(errors)
    at = join(path, "card")
    for k in ("catalog", "law"):
        if k in own:
            errors.append((join(path, k), "is given by the card already: one source for one law"))
    errors += [(join(path, k), "belongs to a record of the catalogue, not to a card") for k in ("at", "basis")
               if k in own]
    if units_module.active() is None:
        errors.append((at, "a card has units; the file needs them too, for example {length: mm, force: N}"))
    card = None
    try:
        data = (folder / str(v["card"])).read_bytes()
        card = load_material_card(yaml.safe_load(data.decode("utf-8")))
    except (OSError, ValueError, yaml.YAMLError) as e:
        errors.append((at, f"{v['card']}: {e}"))
    names = {"physical_j2": "j2", "finite_j2": "j2"}
    law = "" if card is None else names.get(card.kind, card.kind)
    if card is not None and law not in calibration.LAWS:
        errors.append((at, f"{v['card']} " + (f"is a card of the model {card.kind!r}, which an analysis of a part does "
                                              "not know" if card.kind else "has no law")
                       + f"; an analysis takes {', '.join(calibration.LAWS)} from a card"))
    p = {} if card is None else dict(card.to_dict().get("parameters") or {})
    if any(isinstance(x, Mapping) for k, y in p.items() for x in (
            y.values() if k == "elasticity" and isinstance(y, Mapping) else [y])):
        errors.append((at, f"{v['card']} has numbers that depend on the temperature; an analysis of a part does not "
                           "take them from a card"))
    if len(errors) > before or card is None:
        return {"E": 1.0, "nu": 0.0, **{k: x for k, x in own.items() if k not in ("catalog", "law")}}, None
    unit = card.units["stress"]

    def said(value: Any, kind: str) -> Any:
        if isinstance(value, (list, tuple)):
            return [said(x, kind) for x in value]
        return f"{float(value)!r} {unit}" if kind == "stress" else float(value)
    full: dict[str, Any] = {}
    if law in YIELDING:
        full = {"E": said(p["elasticity"]["E"], "stress"), "nu": said(p["elasticity"]["nu"], "1"),
                "yield": said(p["yield_stress"], "stress")}
    of = {"saturation": "saturation_stress", "rate": "saturation_rate"} if law == "j2" else {}
    full["law"] = {"type": law, **{k: said(p[of.get(k, k)], kind) for k, kind in (
        (k.removesuffix("[]"), kind) for k, kind in calibration.LAWS[law].parameters.items())
        if k not in ("E", "nu", "yield") and of.get(k, k) in p}}
    errors += [(join(path, k), "is given by the card already: one source for one value") for k in full if k in own]
    kinds = {of.get(k.removesuffix("[]"), k.removesuffix("[]")): v for k, v in calibration.LAWS[law].parameters.items()}
    values: dict[str, Any] = {}
    for k, x in p.items():
        for name, y in x.items() if isinstance(x, Mapping) else [(k, x)]:
            d = card.datum(f"{k}.{name}" if isinstance(x, Mapping) else k)
            text = "not recorded" if d is None else d.kind + ("" if d.std is None else f", ± {d.std:.2g}")
            for i, z in enumerate(y if isinstance(y, list) else [y]):
                one = name + (f"[{i}]" if isinstance(y, list) else "")
                stress = kinds.get("yield" if name == "yield_stress" else str(name)) == "stress"
                values[one] = {"property": one, "value": float(z), "unit": unit if stress else "1", "source": text}
    system = units_module.active()
    assert system is not None
    covers = {k: [float(x) if k != "stress" else units_module.convert(f"{float(x)!r} Pa", "force/length^2", system)
                  for x in box] for k, box in card.validity.ranges.items()
              if k in ("strain", "stretch", "volume", "stress")}
    return {**own, **full}, {"id": str(v["card"]), "name": card.name, "condition": f"{law}, {card.label}", "note": "",
                             "at": None, "basis": None, "values": values, "left out": {},
                             "digest": hashlib.sha256(data).hexdigest(), "covers": covers,
                             "on outside": card.on_outside, "validation": card.record()["validation"]}


def _from_catalog(v: Any, path: str, errors: list[tuple[str, str]]) -> tuple[Any, dict[str, Any] | None]:
    """A material that names a record of :mod:`toporlogy.core.material_data`: the mapping with the numbers of the
    record in SI units, and what they are and where they come from. Without ``at`` the values at room temperature; with
    it those that have a law there, and no value of another temperature in place of the others. ``k`` and ``c`` may be
    asked for as the laws of the same record."""
    if not isinstance(v, Mapping) or v.get("catalog") is None:
        if isinstance(v, Mapping):
            errors += [(join(path, k), "belongs to a record: catalog is missing") for k in ("at", "basis") if k in v]
        return v, None
    own = {str(k): x for k, x in v.items() if k not in ("catalog", "at", "basis")}
    name, before = str(v["catalog"]), len(errors)
    asked = read_mapping({k: v[k] for k in ("at", "basis") if v.get(k) is not None},
                         {k: _MATERIAL[k] for k in ("at", "basis")}, path, errors)
    T, basis = asked.get("at"), asked.get("basis")
    if name not in ENGINEERING_MATERIALS:
        errors.append((join(path, "catalog"), f'no record "{name}"{suggest(name, list(ENGINEERING_MATERIALS))}; '
                       "python -m toporlogy materials lists them"))
    if units_module.active() is None:
        errors.append((join(path, "catalog"), "a record is in SI units; the file needs units, for example "
                       "{length: mm, force: N}"))
    if len(errors) > before:
        return {"E": 1.0, "nu": 0.0, **own}, None                                      # said once, not again below
    m, left = ENGINEERING_MATERIALS[name], {}
    values: dict[str, dict[str, Any]] = {}
    for key, prop in (("E", "E"), ("nu", "nu"), ("rho", "rho"), ("alpha", "alpha"), ("k", "k"), ("c", "cp"),
                      ("yield", "Fty"), ("strength", "Ftu")):
        what = prop + ("_B" if basis == "B" and prop in ("Fty", "Ftu") else "")
        asks = own.get(key)
        if isinstance(asks, Mapping) and str(asks.get("law")).strip().startswith(f"@{name}."):    # read with the others
            law = m.laws.get("contraction" if prop == "alpha" else prop)
            if str(asks["law"]).strip() == f"@{name}.{prop}" and law is not None:
                values[key] = {"property": prop, "value": None, "range": list(law.domain), "unit": PROPERTY_UNITS[prop],
                               "source": law.source}
            continue
        try:
            value = m.at(what, T)
        except KeyError:
            left[key] = "not in the sources read" + (f" for the basis {basis}" if what != prop else "")
        except ValueError as e:
            left[key] = str(e).removeprefix(f"{name}.{prop} ").removeprefix(f"{name}: ")
        else:
            values[key] = {"property": what, "value": value, "unit": PROPERTY_UNITS[what],
                           "source": m.source_of(what, T)}
    errors += [(join(path, k), f"is given by the record {name} already: one source for one value") for k, q in
               values.items() if k in own and q["value"] is not None]
    if "E" in left and "E" not in own:
        errors.append((join(path, "E"), f"{name}: {left['E']}"))
    if "nu" in left and "nu" not in own:
        errors.append((join(path, "nu"), f"{name}: {left['nu']}; give the one you mean"))
    full = {k: f"{q['value']!r} {q['unit']}" if q["unit"] != "1" else q["value"] for k, q in values.items()
            if q["value"] is not None}
    if "strength" in full:
        full["strength"] = {"tension": full["strength"], "basis": f"{basis}-basis, {values['strength']['source']}"}
    if len(errors) > before:
        return {"E": 1.0, "nu": 0.0, **own}, None
    return {**own, **full}, {"id": name, "name": m.name, "condition": m.condition, "note": m.note, "at": T,
                             "basis": basis, "values": values, "left out": left}


def _read_breaking(given: list[Any], out: Mapping[str, Any], cases: list[str], raw: Mapping[str, Any],
                   errors: list[tuple[str, str]]) -> list[dict[str, Any]]:
    """The section ``breaking``: every entry with its case."""
    if not given:
        return []
    found: list[dict[str, Any]] = []
    for i, v in enumerate(given):
        path = f"breaking.{i}"
        q = read_mapping({"case": v} if isinstance(v, str) else v, _BREAKING, path, errors)
        if not q:
            continue
        if q.get("case") is None and len(cases) == 1:
            q["case"] = cases[0]
        if q.get("case") not in cases:
            errors.append((join(path, "case"), f"a load case is needed: {', '.join(cases) or 'there is none'}"))
        found.append(q)
    laws = [m for m in out["materials"].values() if m]
    if len(laws) != 1:
        errors.append(("breaking", "is for a part of one material"))
    elif laws[0].get("fracture") is None:
        errors.append(("breaking", "needs material.fracture: {strength: ..., energy: ...}"))
    no = [k for k in ("history", "heat") if raw.get(k) is not None] + [
        "mesh.thin"] * any(bool((p.get("mesh") or {}).get("thin")) for p in [raw, *(raw.get("parts") or {}).values()]
                           if isinstance(p, Mapping) and isinstance(p.get("mesh"), Mapping)) + [
        "material.law"] * any(m.get("law") is not None for m in laws) + [
        "material.orthotropic"] * any(m.get("orthotropic") is not None for m in laws) + [
        "plane: axisymmetric"] * (out["plane"] == "axisymmetric") + [
        "contact"] * bool(touching(out))
    errors += [("breaking", f"does not go together with {k}") for k in no]
    return found


def _read_buckling(given: list[Any], plane: str, cases: list[str], errors: list[tuple[str, str]]
                   ) -> list[dict[str, Any]]:
    """The section ``buckling``: every entry with its case."""
    out: list[dict[str, Any]] = []
    if given and plane == "axisymmetric":
        errors.append(("buckling", "a body of revolution buckles in waves around its axis, which its section does not "
                       "have; make a solid of it (revolved)"))
    if given and not cases:
        errors.append(("buckling", "there are no loads"))
        return out
    for i, v in enumerate(given):
        path = f"buckling.{i}"
        q = read_mapping({"case": v} if isinstance(v, str) else v, _BUCKLING, path, errors)
        if not q:
            continue
        if q.get("case") is None and len(cases) == 1:
            q["case"] = cases[0]
        elif q.get("case") is None:
            errors.append((join(path, "case"), f"is missing; there are {', '.join(cases)}"))
        errors += [(join(path, k), f'no load case "{q[k]}"{suggest(q[k], cases)}') for k in ("case", "held")
                   if q.get(k) is not None and q[k] not in cases]
        if q.get("held") is not None and q["held"] == q.get("case"):
            errors.append((join(path, "held"), "a load case cannot grow and be held at the same time"))
        if q.get("case") in [o.get("case") for o in out]:
            errors.append((join(path, "case"), f'"{q["case"]}" is asked for twice; a combination gives it a second '
                           "name"))
        out.append(q)
    return out


def touching(out: Mapping[str, Any]) -> list[str]:
    """Names of the faces that press where they touch and leave: contacts, then floors."""
    return [str(c.get("name")) for k, kind in (("connections", "contact"), ("supports", "floor"))
            for c in out[k] if c.get("type") == kind]


def _connections(out: dict[str, Any]) -> list[tuple[str, str]]:
    """What is wrong with the connections, and names for the contacts and floors."""
    wrong: list[tuple[str, str]] = []
    names: list[str] = []
    for i, c in enumerate(out["connections"]):
        at, kind = f"connections.{i}", c.get("type")
        if kind == "contact":
            c["name"] = c.get("name") or f"contact {len(names) + 1}"
            if c["name"] in names:
                wrong.append((join(at, "name"), f'"{c["name"]}" is given twice'))
            names.append(c["name"])
        for p in (c.get("points") or []) if kind in ("joint", "spring") else []:
            if p not in out["points"]:
                wrong.append((join(at, "points"), f'no point "{p}"{suggest(str(p), list(out["points"]))}'))
        if kind == "bolt":
            given = [k for k in ("force", "shortening", "torque") if c.get(k) is not None]
            if len(given) != 1:
                wrong.append((at, "needs one of force, shortening and torque"))
            if (c.get("between") is None) == (c.get("cut") is None):
                wrong.append((at, "needs one of between (two regions) and cut (a line of the drawing across it)"))
            if ("torque" in given) != (c.get("nut_factor") is not None and c.get("diameter") is not None):
                wrong.append((join(at, "torque"), "needs diameter and nut_factor, force = torque / (nut_factor · "
                              "diameter); the factor depends on the finish and the grease and has to be measured"))
    for i, c in enumerate(out["supports"]):
        if c.get("type") == "floor":
            c["name"] = c.get("name") or f"floor {i + 1}"
            if c["name"] in names:
                wrong.append((f"supports.{i}.name", f'"{c["name"]}" is given twice'))
            names.append(c["name"])
    return wrong


def _read_course(value: Any, path: str, errors: list[tuple[str, str]]) -> dict[str, Any] | None:
    """The factor of a load over the time: one of ramp, hold and table."""
    q = read_mapping(value, _COURSE, path, errors)
    if not q:
        return None
    if sum(q.get(k) not in (None, False) for k in _COURSE) != 1:
        errors.append((path, "needs one of ramp: time, hold: true, table: [[time, factor], ...]"))
    elif q.get("table") is not None:
        t = [row[0] for row in q["table"]]
        if t[0] < 0.0 or any(b <= a for a, b in zip(t, t[1:], strict=False)):
            errors.append((join(path, "table"), "the times grow from 0 on"))
    return q


def _read_response(given: list[Any], out: Mapping[str, Any], cases: list[str], dim: int, errors: list[tuple[str, str]]
                   ) -> list[dict[str, Any]]:
    """The section ``response``: loads or supports that swing."""
    got: list[dict[str, Any]] = []
    if given and out["plane"] == "axisymmetric":
        errors.append(("response", "a body of revolution vibrates in waves around its axis too, which its section does "
                       "not have; make a solid of it (revolved)"))
    if given and any(not (m or {}).get("rho") for m in out["materials"].values()):
        errors.append(("response", "every material needs a density (rho)"))
    for i, v in enumerate(given):
        path = f"response.{i}"
        q = read_mapping(v, _RESPONSE, path, errors)
        if not q or not {"from", "to", "watch"} <= {k for k in q if q[k] is not None}:
            continue
        q["name"] = q["name"] or f"response {i + 1}"
        if q["name"] in [r["name"] for r in got]:
            errors.append((join(path, "name"), f'"{q["name"]}" is given twice'))
        if not q["from"] < q["to"]:
            errors.append((join(path, "to"), "must lie above from"))
        if (q["load"] is None) == (q["base"] is None):
            errors.append((path, "needs one of load (a case that swings) and base (the supports move together)"))
        errors += [(join(path, k), f'no load case "{q[k]}"{suggest(q[k], cases)}') for k in ("load", "under")
                   if q[k] is not None and q[k] not in cases]
        if q["base"] is not None:
            q["base"] = read_mapping(q["base"], _BASE, join(path, "base"), errors) or None
        if (q["damping"] is None) == (q["loss"] is None):
            errors.append((path, "needs one of damping (the part of critical damping of every mode, such as 0.02) and "
                           "loss (the loss factor of the material); without damping a resonance has no height"))
        q["materials"] = list(out["materials"])
        q["loss"] = _read_loss(q["loss"], q["materials"], join(path, "loss"), errors)
        watch: list[dict[str, Any]] = []
        for j, w in enumerate(q["watch"] if isinstance(q["watch"], list) else [q["watch"]]):
            at = f"{path}.watch.{j}"
            r = read_mapping(w, _WATCH, at, errors)
            if not r or r.get("along") is None:
                continue
            if (r["at"] is None) == (r["point"] is None):
                errors.append((at, "needs one of at (the nearest node) and point"))
            elif r["point"] is not None and r["point"] not in out["points"]:
                errors.append((join(at, "point"), f'no point "{r["point"]}"{suggest(r["point"], list(out["points"]))}'))
            elif r["at"] is not None and len(r["at"]) != dim:
                errors.append((join(at, "at"), f"needs {dim} numbers"))
            if "xyz".index(r["along"]) >= dim:
                errors.append((join(at, "along"), "a plane part has the axes x and y"))
            r["name"] = r["name"] or f"{r['take']} {r['along']} {j + 1}"
            if r["name"] in [o["name"] for o in watch]:
                errors.append((join(at, "name"), f'"{r["name"]}" is given twice'))
            watch.append(r)
        q["watch"] = watch
        got.append(q)
    return got


def _read_loss(v: Any, materials: list[Any], path: str, errors: list[tuple[str, str]]) -> Any:
    """One loss factor, or material → loss factor (the others have none)."""
    if v is None:
        return None
    try:
        q = Table(_LOSS)(v, path) if isinstance(v, Mapping) else _LOSS(v, path)
    except ConfigError as e:
        errors.extend(e.errors)
        return None
    if isinstance(q, Mapping):
        known = [str(m) for m in materials if m]
        errors += [(join(path, k), f'no material of a region "{k}"{suggest(k, known)}') for k in q if k not in known]
        return dict(q) if all(k in known for k in q) else None
    return q


def _read_imperfection(given: list[Any], out: Mapping[str, Any], cases: list[str], folder: Path, dim: int,
                       errors: list[tuple[str, str]]) -> list[dict[str, Any]]:
    """The section ``imperfection``: deviations from the drawn shape in the form of buckling shapes or as they were
    measured."""
    got: list[dict[str, Any]] = []
    if given and not (out["history"] and out["history"].get("large")):
        errors.append(("imperfection", "needs a history with large: true; small displacements do not feel it"))
    for i, v in enumerate(given):
        path = f"imperfection.{i}"
        q = read_mapping(v, _IMPERFECTION, path, errors)
        if not q:
            continue
        if q.get("file") is not None:
            errors += [(join(path, k), "belongs to a buckling shape, not to a measured one") for k in
                       ("case", "held", "shape", "size") if isinstance(v, Mapping) and k in v]
            q["measured"] = read_deviation(q, path, folder, dim, errors)
            got.append(q)
            continue
        errors += [(join(path, k), "belongs to a measured deviation (file)") for k in ("where", "factor")
                   if isinstance(v, Mapping) and k in v]
        if q.get("size") is None and not any(p.startswith(path) for p, _ in errors):
            errors.append((join(path, "size"), "is missing: how far the place moves that moves most (or a file with "
                           "measured deviations)"))
        if q.get("case") is None and len(cases) == 1:
            q["case"] = cases[0]
        elif q.get("case") is None:
            errors.append((join(path, "case"), f"is missing; there are {', '.join(cases) or 'no loads'}"))
        errors += [(join(path, k), f'no load case "{q[k]}"{suggest(q[k], cases)}') for k in ("case", "held")
                   if q.get(k) is not None and q[k] not in cases]
        if q.get("held") is not None and q["held"] == q.get("case"):
            errors.append((join(path, "held"), "a load case cannot grow and be held at the same time"))
        if q.get("size") == 0.0:
            errors.append((join(path, "size"), "is zero"))
        got.append(q)
    return got


def _spread_plies(a: Analysis, out: dict[str, Any], errors: list[tuple[str, str]]) -> None:
    """A material for every ply: the same one, turned by the angle of the ply (``angle``)."""
    if any(at.startswith("part") for at, _ in errors):
        return
    of = {(f"{p.name}.{k}" if p.name else k): v for p in a.parts for k, v in p.layup.items()}
    if not of:
        return
    if "" in out["materials"]:
        if len(a.parts) > 1:
            errors.append(("material", "of several parts, one of them with plies, needs materials: region → material"))
            return
        out["materials"] = {k: dict(out["materials"][""]) for k in of}
    for k, angle in of.items():
        if k in out["materials"] and out["materials"][k]:
            out["materials"][k]["angle"] = angle
            if angle and out["materials"][k].get("orthotropic") is None:
                errors.append((f"materials.{k}" if k else "material", f"the ply {k!r} has an angle, and its material "
                               "no directions (orthotropic)"))


def _read_orthotropic(m: dict[str, Any], path: str, dim: int, history: bool, errors: list[tuple[str, str]]
                      ) -> None:
    """A material with directions of its own: its matrix ``D`` in them."""
    n, at = len(errors), join(path, "orthotropic")
    v = m["orthotropic"] = read_mapping(m["orthotropic"], _ORTHOTROPIC, at, errors)
    errors += [(join(path, k), "belongs to a material that is the same in all directions; this is orthotropic")
               for k in ("E", "nu", "law") if m.get(k) is not None]
    if m.get("alpha"):
        errors.append((join(path, "alpha"), "of an orthotropic material stands with its moduli: three numbers"))
    if dim != 3 or history:
        errors.append((at, "is for solids and shells without a history" if history else "is for solids and shells"))
    if len(errors) > n:
        return
    try:
        v["D"] = stiffness_of_fibres(v["E"], v["nu"], v["G"])
        if v["normal"] is not None or v["axis"] is not None:
            fixed_frame(axis_of(v["axis"] or "x"), axis_of(v["normal"] or "z"))
    except ValueError as e:
        errors.append((at, str(e)))
    m["E"], m["nu"] = float(max(v["E"])), 0.3                                    # for what asks for one number


def _read_law(m: dict[str, Any], path: str, errors: list[tuple[str, str]]) -> None:
    """The key ``law`` of a material, and what it takes from the others or gives them."""
    if not m or m.get("law") is None:
        return
    before = len(errors)
    q = m["law"] = typed(m["law"], TABLES["law"], "law", path, errors) or None
    if q is None:
        return
    if q["type"] in YIELDING:
        if m.get("yield") is None:
            errors.append((f"{path.rpartition('.')[0]}.yield", f"is missing: the law {q['type']} yields from there on"))
        if q["type"] in ("j2", "hill") and (q.get("saturation") is None) != (q.get("rate") is None):
            errors.append((path, "saturation and rate belong together: stress = yield + hardening p + (saturation - "
                           "yield) (1 - exp(-rate p))"))
        if q["type"] == "chaboche" and q.get("C") and q.get("gamma") and len(q["C"]) != len(q["gamma"]):
            errors.append((path, "C and gamma need one number for every backstress"))
        if q["type"] == "hill" and len(errors) == before:
            ways = [k for k in ("across", "r", "coefficients") if q[k] is not None]
            if len(ways) != 1 or (q["between"] is None) != (q["across"] is None):
                errors.append((path, "how the yield stress depends on the direction: across and between (yield stress "
                               "across the axis and at angle degrees from it), r (three r-values of a sheet) or "
                               "coefficients (F, G, H, L, M, N), one of them"))
            elif q["normal"] is not None and ways == ["across"]:
                errors.append((join(path, "normal"), "belongs to a sheet; with across the material is the same all "
                               "around its axis"))
            elif m.get("E") and m.get("nu") is not None and not isinstance(m["E"], Mapping) and not isinstance(
                    m.get("yield"), Mapping) and m.get("yield"):
                try:
                    _law(m, False)
                except ValueError as e:
                    errors.append((path, str(e)))
        return
    for k in ("E", "nu", "yield"):
        if m.get(k) is not None:
            errors.append((f"{path.rpartition('.')[0]}.{k}", f"the law {q['type']} has its own stiffness and no yield "
                           "stress"))
    m["E"], m["nu"] = 1.0, 0.0
    if len(q) <= len(TABLES["law"][q["type"]]):                                       # its errors are there already
        return
    try:
        law = _law({**m, "law": q}, True)
    except ValueError as e:
        errors.append((path, str(e)))
        return
    G, K = float(law.mu0), float(law.kappa)
    m["E"], m["nu"] = 9.0 * K * G / (3.0 * K + G), (3.0 * K - 2.0 * G) / (2.0 * (3.0 * K + G))
    if not m["nu"] > -1.0:
        errors.append((path, "kappa is too small for this shear modulus"))


def _read_history(raw: Mapping[str, Any], out: dict[str, Any], cases: list[str], errors: list[tuple[str, str]]
                  ) -> dict[str, Any] | None:
    """The section ``history``, and what does not go together with it."""
    laws = {k: m["law"]["type"] for k, m in out["materials"].items() if m and m.get("law")}

    def at(k: str, *keys: str) -> str:
        return join(f"materials.{k}" if k else "material", ".".join(keys))
    if raw.get("history") is None:
        errors += [(at(k, "law"), "a law needs a section history; a linear calculation knows E and nu only")
                   for k in laws]
        return None
    h = read_mapping(raw["history"], _HISTORY, "history", errors)
    if not h:
        return None
    h["heating"] = _heating(h, raw, out, errors)
    if not cases:
        errors.append(("history", "there are no loads"))
    given = h.get("loads")
    if given is None:
        end = max((h.get("report") or {"": 1.0}).values())
        given = {cases[0]: {"ramp": end}} if len(cases) == 1 else {}
    h["loads"] = {}
    for name, c in given.items():
        path = join("history.loads", str(name))
        q = _read_course(c, path, errors) or {}
        if name not in cases:
            errors.append((path, f'no load case "{name}"{suggest(str(name), cases)}'))
        h["loads"][str(name)] = q
    errors += [(f"history.loads.{c}", "is missing: a course for this load case, for example {ramp: 1}")
               for c in cases if c not in h["loads"]]
    if h.get("beyond") is not None:
        q = read_mapping(h["beyond"], _BEYOND, "history.beyond", errors)
        h["beyond"] = q or None
        if q and q.get("case") is None and len(cases) == 1:
            q["case"] = cases[0]
        elif q and q.get("case") is None:
            errors.append(("history.beyond.case", f"is missing; there are {', '.join(cases) or 'no loads'}"))
        elif q and q["case"] not in cases:
            errors.append(("history.beyond.case", f'no load case "{q["case"]}"{suggest(str(q["case"]), cases)}'))
    if out["combinations"]:
        errors.append(("combinations", "states of a history do not add up; give the load cases their courses together"))
    if out["modes"]:
        errors.append(("modes", "are those of the unloaded part; ask for them in a file without a history"))
    if out["response"]:
        errors.append(("response", "is that of an elastic part; ask for it in a file without a history"))
    if out["buckling"]:
        errors.append(("buckling", "starts from a linear solution; a history says by itself whether its states are "
                       "stable"))
    for k in ("goal", "peak"):
        if out["solve"].get(k) is not None:
            errors.append((f"solve.{k}", "is for linear calculations; a history refines for the error of its states, "
                           "solve.error"))
    if out["solve"].get("method") == "iterative":
        errors.append(("solve.method", "a history is solved directly"))
    large = bool(h.get("large"))
    for k, name in laws.items():
        if name not in YIELDING and not large:
            errors.append((at(k, "law"), f"{name} is a law of large strains; it needs history.large: true"))
        if name in ("chaboche", "hill") and large:
            errors.append((at(k, "law"), f"{name} is a law of small strains; with history.large there is j2"))
    if large:
        no = "does not go with history.large"
        if out["plane"] == "axisymmetric":
            errors.append(("plane", f"an axisymmetric part {no}"))
        errors += [(f"points.{k}", f"a face that moves with a point {no}: it holds for small rotations") for k in
                   out["points"]]
        errors += [(f"connections.{i}", f"a bolt {no}: it holds for small rotations")
                   for i, c in enumerate(out["connections"]) if c.get("type") == "bolt"]
        errors += [(f"loads.{case}.{i}", f"{q['type']} {no}") for case, items in out["loads"].items()
                   for i, q in enumerate(items) if q.get("type") == "spin"]
    return h


def _heat(raw: Mapping[str, Any], out: dict[str, Any], entry: Any, places: Any, formulas: Any,
          errors: list[tuple[str, str]]) -> dict[str, Any] | None:
    """The section ``heat``, and the loads that need it."""
    wants = {f"loads.{case}.{i}.from": q["from"] for case, items in out["loads"].items()
             for i, q in enumerate(items) if q.get("from") is not None}
    if raw.get("heat") is None:
        errors += [(p, "there is no section heat") for p in wants]
        return None
    h = read_mapping(raw["heat"], _HEAT, "heat", errors)
    if not h:
        return None
    h["boundaries"] = [places(entry(v, "boundary", f"heat.boundaries.{i}"), f"heat.boundaries.{i}")
                       for i, v in enumerate(h.get("boundaries") or [])]
    given = h.get("source")
    given = [] if given is None else given if isinstance(given, list) else [given]
    h["source"] = [formulas(read_mapping(v if isinstance(v, Mapping) else {"value": v}, _SOURCE, f"heat.source.{i}",
                                         errors), ("value", "field"), f"heat.source.{i}") for i, v in enumerate(given)]
    for i, b in enumerate(h["boundaries"]):
        if b.get("type") == "room":
            at = f"heat.boundaries.{i}.faces"
            b["faces"] = [places(read_mapping(v, _FACE_OF_A_ROOM, f"{at}.{j}", errors), f"{at}.{j}")
                          for j, v in enumerate(b.get("faces") or [])]
            if not b["faces"]:
                errors.append((at, "needs a list of faces: [{where: face, emissivity: 0.8}, …]"))
    h["joints"] = [places(read_mapping(v, _HEAT_JOINT, f"heat.joints.{i}", errors), f"heat.joints.{i}")
                   for i, v in enumerate(h.get("joints") or [])]
    goes = isinstance(raw.get("history"), Mapping) and bool(raw["history"].get("heating"))
    if goes:                                                                   # the heat goes along with the history
        if h.get("time") is not None:
            errors.append(("heat.time", "the times are those of the history, whose work heats the part; leave it out"))
            h["time"] = None
        if h.get("reference") is None:
            errors.append(("heat.reference", "is missing: the temperature at which the part has no stress"))
        _heat_start(h, out, errors)
    elif h.get("time") is None:
        if not any(b.get("type") in ("temperature", "convection") or b.get("surroundings") is not None
                   for b in h["boundaries"]):
            errors.append(("heat.boundaries", "need a temperature, a convection or surroundings, else no temperature "
                           "is defined"))
        if h.get("start") is not None:
            errors.append(("heat.start", "is the temperature at the time 0 and needs heat.time"))
    else:
        h["time"] = _heat_time(h, out, errors)
    names = ["heat"] if h["time"] is None else list(h["time"].get("report") or {})
    for path, name in wants.items():
        if name not in names and (names or not errors):
            errors.append((path, f'"{name}" is no temperature of the section heat{suggest(name, names)}; there is '
                           + ("" if h["time"] is None else "heat.time.report with ") + ", ".join(names)))
    if wants and h.get("reference") is None:
        errors.append(("heat.reference", "is missing: the temperature at which the part has no stress"))
    system = units_module.active()
    if system is not None:
        given = [(f"heat.{k}", h.get(k)) for k in ("start", "reference")] + [
            (f"heat.boundaries.{i}.{k}", b.get(k)) for i, b in enumerate(h["boundaries"])
            for k in ("value", "ambient", "surroundings") if b.get("type") != "flux"]
        errors += [(path, f"{v:g} is below the absolute zero") for path, v in given
                   if v is not None and v + system.temperature_offset < 0.0]
    h["state"] = next(iter(wants.values()), None) if h["time"] is not None else None
    if system is None and any(b.get("type") in ("radiation", "room") for b in h["boundaries"]):
        errors.append(("heat.boundaries", "radiation needs the section units: the constant of Stefan and Boltzmann is "
                       "a number of the units"))
    kinds = {str(c.get("type")) for c in out["connections"]}
    if kinds - {"tie", "contact"} or (kinds and not h["joints"]):
        errors.append(("heat", "does not cross ties and contacts unless heat.joints says how well, and bolts and "
                       "cyclic faces not at all yet; or draw the parts as regions of one"))
    for name, m in out["materials"].items():
        if "k" in m and m["k"] is None:
            errors.append((join(f"materials.{name}" if name else "material", "k"), "is missing: the conductivity"))
    return h


def _laws_of_stress(raw: Mapping[str, Any], out: Mapping[str, Any], errors: list[tuple[str, str]]) -> None:
    """Stiffness, expansion and yield stress that depend on temperature: is it known which one the part has?"""
    loads = [q for items in out["loads"].values() for q in items if q.get("type") == "temperature"]
    states = sorted({str(q["from"]) for q in loads if q.get("from") is not None})
    for name, m in out["materials"].items():
        for key in ("E", "alpha", "yield"):
            if not isinstance(m.get(key), Mapping):
                continue
            path = join(f"materials.{name}" if name else "material", key)
            if raw.get("heat") is None:
                errors.append((path, "depends on the temperature, and there is no section heat to say what that is"))
            elif key != "alpha" and raw.get("history") is not None:
                errors.append((path, "is one number in a history; only the expansion may depend on the temperature"))
            elif not states:
                errors.append((path, "depends on the temperature, and no load takes the temperatures of the section "
                               "heat: {type: temperature, from: …}"))
            elif key == "alpha" and any(q.get("from") is None for q in loads):
                errors.append((path, "depends on the temperature, and a load gives a change of temperature without the "
                               "temperature: use from"))
            elif key != "alpha" and len(states) > 1:
                errors.append((path, "depends on the temperature, and the loads are about different times ("
                               + ", ".join(states) + "): the part has one stiffness in one analysis, one file for "
                               "every time"))


def _heating(h: Mapping[str, Any], raw: Mapping[str, Any], out: Mapping[str, Any], errors: list[tuple[str, str]]
             ) -> dict[str, Any] | None:
    """``history.heating``: the work of the part heats it."""
    given = h.get("heating")
    if given is None or given is False:
        return None
    q = read_mapping({} if given is True else given, _HEATING, "history.heating", errors)
    share, names = q.get("share"), list(out["materials"])
    many = share if isinstance(share, Mapping) else {"": share}
    for name, v in many.items():
        at = "history.heating.share" + (f".{name}" if name else "")
        if name and name not in names:
            errors.append((at, f"no material {name!r}{suggest(str(name), names)}"))
        if v is not None and not (isinstance(v, int | float) and not isinstance(v, bool) and 0.0 <= v <= 1.0):
            errors.append((at, f"expected a number from 0 to 1, the part of the plastic work that becomes heat; got "
                           f"{v!r}"))
    if raw.get("heat") is None:
        errors.append(("history.heating", "needs the section heat: what cools the part, and its temperature at the "
                       "start"))
    for key in ("large", "beyond"):
        if h.get(key):
            errors.append((f"history.{key}", "does not go with heating yet"))
    errors += [(f"loads.{case}.{i}", "with history.heating the temperatures come from the heat of the part")
               for case, items in out["loads"].items() for i, v in enumerate(items) if v.get("type") == "temperature"]
    errors += [(join(f"materials.{name}" if name else "material", "alpha"), "is one number with history.heating")
               for name, m in out["materials"].items() if isinstance(m.get("alpha"), Mapping)]
    return {**q, "share": dict(share) if isinstance(share, Mapping) else share}


def _heat_time(h: Mapping[str, Any], out: Mapping[str, Any], errors: list[tuple[str, str]]) -> dict[str, Any]:
    """The part ``time`` of the section ``heat``: what a history of temperatures needs."""
    t = read_mapping(h["time"], _TIME, "heat.time", errors)
    if t.get("report") and t.get("step") and max(t["report"].values()) > STEPS * t["step"]:
        errors.append(("heat.time.step", f"makes more than {STEPS} steps to the last time"))
    _heat_start(h, out, errors)
    return t


def _heat_start(h: Mapping[str, Any], out: Mapping[str, Any], errors: list[tuple[str, str]]) -> None:
    """What temperatures that change with time need beside their times."""
    if h.get("start") is None:
        errors.append(("heat.start", "is missing: the temperature of the part at the time 0"))
    for name, m in out["materials"].items():
        path = f"materials.{name}" if name else "material"
        if any(p.startswith(path) for p, _ in errors):                         # wrong already: not two errors for one
            continue
        errors += [(join(path, k), f"is missing: heat in time needs the {what}") for k, what in (
            ("c", "specific heat"), ("rho", "density")) if not m.get(k)]
