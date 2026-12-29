"""Input files of Abaqus and CalculiX (``docs/foundations/prereg/GP_G9b_input_files.md``).

    m, said = read_inp("bracket.inp")          # the model, and what of the file was understood
    said.worst, said.lines()
    write_inp("again.inp", m)                  # for CalculiX; dialect="abaqus" for the other one

The two programs share a language of keywords, of which each has its own part. Read are meshes, sets, surfaces,
coordinate systems, elastic materials, sections of solids, shells, bars and beams, equations, rigid bodies, couplings,
ties, and steps of statics, modes and buckling with their loads; the table :data:`WORDS` says for every keyword what
becomes of it. **This is a part of the two languages, not all of them.** A keyword that is known and not taken in is a
line of the report, and so is one that is not known. Contact, plasticity and the like are kept in the model as text, so
that they are written out again, but nothing here calculates with them.

What the two programs do and this library does not say in the same way is resolved while reading: conditions and loads
of a step stay for the next one (``OP=MOD``) unless they are taken back, a value with an amplitude is the one at the end
of its step, and forces at nodes with ``*TRANSFORM`` have the directions of that system.

Files are data: ``*INCLUDE`` follows a file beside the first one only, and nothing in a file is executed.
"""
from __future__ import annotations

import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.core.digest import file_digest
from toporlogy.exchange.compatibility import Compatibility
from toporlogy.exchange.model import (Axes, Block, Contact, EngineeringModel, Equation, Held, Layer, Load, Material,
                                      Nodes, Rigid, Section, Side, Step, Tie, Units)
from toporlogy.fem.mesh.cells import CELL_FACES, cell_kind
from toporlogy.fem.mesh.files import inp_words

__all__ = ["ELEMENTS", "WORDS", "WRITTEN", "InputFileError", "read_inp", "write_inp"]


class InputFileError(ValueError):
    """A file that cannot be read as it is, with the line."""


_OUTPUT = ("NODE PRINT", "EL PRINT", "NODE FILE", "EL FILE", "NODE OUTPUT", "ELEMENT OUTPUT", "OUTPUT", "CONTACT PRINT",
           "CONTACT FILE", "SECTION PRINT", "FACE PRINT", "PRINT", "FILE FORMAT", "MONITOR", "PREPRINT", "RESTART",
           "ENERGY PRINT", "ENERGY FILE", "CONTACT OUTPUT", "TIME POINTS", "MODAL FILE", "ENERGY OUTPUT", "FILTER",
           "INTEGRATED OUTPUT", "RADIATION PRINT", "RADIATION FILE")
_LAWS = ("PLASTIC", "CYCLIC HARDENING", "CREEP", "HYPERELASTIC", "HYPERFOAM", "VISCOELASTIC", "USER MATERIAL", "DEPVAR",
         "DAMPING", "DEFORMATION PLASTICITY", "FLUID CONSTANTS", "SPECIFIC GAS CONSTANT", "MAGNETIC PERMEABILITY",
         "ELECTRICAL CONDUCTIVITY", "COMBINED TEST DATA", "DAMAGE INITIATION", "DAMAGE EVOLUTION", "POTENTIAL",
         "RATE DEPENDENT", "NO COMPRESSION", "NO TENSION", "MOHR COULOMB", "MOHR COULOMB HARDENING", "DRUCKER PRAGER",
         "CONCRETE", "JOINT ELASTICITY", "FAIL STRESS", "FAIL STRAIN", "MULLINS EFFECT")
_HEAT = ("CONDUCTIVITY", "SPECIFIC HEAT", "LATENT HEAT")
_CONTACT = ("CONTACT PAIR", "SURFACE INTERACTION", "SURFACE BEHAVIOR", "FRICTION", "GAP", "GAP CONDUCTANCE",
            "GAP HEAT GENERATION", "CONTACT DAMPING", "CHANGE FRICTION", "CHANGE SURFACE BEHAVIOR", "CLEARANCE",
            "CONTACT", "CONTACT INCLUSIONS", "CONTACT PROPERTY ASSIGNMENT", "CONTACT CONTROLS", "CONTACT EXCLUSIONS",
            "COHESIVE BEHAVIOR", "SURFACE SMOOTHING", "CONTACT INITIALIZATION DATA")
_OTHER_STEPS = ("HEAT TRANSFER", "DYNAMIC", "MODAL DYNAMIC", "STEADY STATE DYNAMICS", "VISCO", "COMPLEX FREQUENCY",
                "COUPLED TEMPERATURE-DISPLACEMENT", "UNCOUPLED TEMPERATURE-DISPLACEMENT", "ELECTROMAGNETICS", "GREEN",
                "CFD", "SENSITIVITY", "SUBSTRUCTURE GENERATE", "NO ANALYSIS", "CRACK PROPAGATION", "FEASIBLE DIRECTION",
                "RANDOM RESPONSE", "RESPONSE SPECTRUM", "ANNEAL", "GEOSTATIC", "SOILS", "ROBUST DESIGN", "REFINE MESH")
_KNOWN = ("MEMBRANE SECTION", "NODAL THICKNESS", "NORMAL", "FLUID SECTION", "FLUID SECTIONS", "GAP SECTION", "DASHPOT",
          "PRE-TENSION SECTION", "CYCLIC SYMMETRY MODEL", "SELECT CYCLIC SYMMETRY MODES", "MODEL CHANGE",
          "MODAL DAMPING",
          "BASE MOTION", "FILM", "RADIATE", "CFLUX", "DFLUX", "VIEWFACTOR", "SUBMODEL", "MASS FLOW", "BOUNDARYF",
          "TRANSFORMF",
          "EQUATIONF", "MPC", "RETAINED NODAL DOFS", "SUBSTRUCTURE MATRIX OUTPUT", "DESIGNVARIABLES",
          "DESIGN VARIABLES",
          "OBJECTIVE", "CHANGE MATERIAL", "CHANGE PLASTIC", "CHANGE SOLID SECTION", "CONSTRAINT", "CORRELATION LENGTH",
          "DAMPING CONTROLS", "DEFINE", "INITIAL STRAIN INCREASE", "TURBULENCE MODEL", "VALUES AT INFINITY",
          "IMPERFECTION",
          "MATRIX ASSEMBLE", "GEOMETRIC TOLERANCES", "FILTER", "USER ELEMENT", "UEL PROPERTY", "VALUES", "BASIS",
          "CONNECTOR SECTION", "CONNECTOR BEHAVIOR", "INERTIA RELIEF", "ROTARY INERTIA", "NONSTRUCTURAL MASS",
          "COHESIVE SECTION", "GASKET SECTION", "EMBEDDED ELEMENT", "SHELL TO SOLID COUPLING", "SHELL GENERAL SECTION",
          "PRE-TENSION", "NODE TO NODE", "CONSTRAINT CONTROLS", "FIELD", "BODY FORCE", "DISTRIBUTION", "PERIODIC",
          "RELEASE",
          "MPC USER", "SURFACE SECTION", "RIGID SURFACE", "DECHARGE", "CECHARGE", "ELECTRIC CONDUCTIVITY", "IMPEDANCE",
          "INCIDENT WAVE", "ACOUSTIC MEDIUM", "SOLUBILITY", "DIFFUSIVITY", "WEAR", "FASTENER", "BOLT LOAD",
          "SECTION CONTROLS")
WORDS: dict[str, str] = {
    **dict.fromkeys(("HEADING", "NODE", "ELEMENT", "NSET", "ELSET", "SURFACE", "MATERIAL", "ELASTIC", "DENSITY",
                     "EXPANSION",
                     "SOLID SECTION", "SHELL SECTION", "BEAM SECTION", "BEAM GENERAL SECTION", "ORIENTATION",
                     "TRANSFORM",
                     "EQUATION", "RIGID BODY", "KINEMATIC COUPLING", "COUPLING", "KINEMATIC", "DISTRIBUTING",
                     "DISTRIBUTING COUPLING", "TIE", "BOUNDARY", "SPRING", "MASS", "AMPLITUDE", "INITIAL CONDITIONS",
                     "STEP",
                     "END STEP", "STATIC", "FREQUENCY", "BUCKLE", "CLOAD", "DLOAD", "DSLOAD", "TEMPERATURE", "INCLUDE",
                     "PART", "END PART", "ASSEMBLY", "END ASSEMBLY", "INSTANCE", "END INSTANCE", "ORIENTATION",
                     "TRUSS SECTION"), "read"),
    **dict.fromkeys(_OUTPUT, "output"), **dict.fromkeys(_HEAT, "kept"), "PHYSICAL CONSTANTS": "kept",
    "CONTROLS": "solver", **dict.fromkeys(_LAWS, "law"), **dict.fromkeys(_CONTACT, "contact"),
    **dict.fromkeys(_OTHER_STEPS, "step"), **dict.fromkeys(_KNOWN, "known")}
"""What becomes of a keyword: read; output (asks for results, no part of the model); kept (a property that no mechanical
step uses); solver (settings of the other program); law, contact, step, known: recognised and not taken in."""

_WITHOUT_BLANKS = {w.replace(" ", ""): w for w in WORDS}
_C3D = {"C3D4": "T4", "C3D10": "T10", "C3D6": "W6", "C3D15": "W15", "C3D8": "H8", "C3D20": "H20", "C3D5": "P5",
        "C3D13": "P13"}
_FLAT = {"3": "T3", "4": "Q4", "6": "T6", "8": "Q8"}
ELEMENTS: dict[str, tuple[str, str, str]] = {
    # name: (kind of cell, what it is, what is different here; empty: the same formulation)
    **{k: (v, "solid", "") for k, v in _C3D.items()},
    "C3D20R": ("H20", "solid", ""), "C3D10T": ("T10", "solid", ""), "C3D20RT": ("H20", "solid", ""),
    "C3D8R": ("H8", "solid", "one point of integration and stiffness against hourglasses there, eight points here"),
    "C3D8I": ("H8", "solid", "the incompatible modes of Taylor, Beresford and Wilson here"),
    "C3D8IH": ("H8", "solid", "hybrid there"), "C3D8H": ("H8", "solid", "hybrid there"),
    "C3D8T": ("H8", "solid", ""), "C3D20RI": ("H20", "solid", "without locking of volume there"),
    "C3D20RB": ("H20", "solid", "averaged shear strains there"),
    "C3D10M": ("T10", "solid", "a modified tetrahedron there"), "C3D10HS": ("T10", "solid", "another one there"),
    "C3D10I": ("T10", "solid", "another integration there"), "C3D10H": ("T10", "solid", "hybrid there"),
    "C3D20H": ("H20", "solid", "hybrid there"), "C3D20RH": ("H20", "solid", "hybrid there"),
    "C3D4H": ("T4", "solid", "hybrid there"), "C3D15H": ("W15", "solid", "hybrid there"),
    **{f"CPS{n}{r}": (k, "plane stress", ("reduced integration there" if r else "incompatible modes there")
                      if n == "4" else "") for n,
       k in _FLAT.items()
       for r in ("", "R")},
    **{f"CPE{n}{r}": (k, "plane strain", "reduced integration there" if r and n == "4" else "") for n,
       k in _FLAT.items()
       for r in ("", "R")},
    **{f"CAX{n}{r}": (k, "axisymmetric", "reduced integration there" if r and n == "4" else "") for n,
       k in _FLAT.items()
       for r in ("", "R")},
    **{n: (k, "shell", why) for k, why, names in (
        ("T3", "MITC3+ here", ("S3", "S3R", "STRI3")),
        ("Q4", "MITC4 with an enhanced membrane here", ("S4", "S4R", "S4R5", "S4RS")),
        ("T6", "bends as four triangles here", ("S6", "STRI65")),
        ("Q8", "cut into four quadrilaterals here", ("S8", "S8R", "S8R5"))) for n in names},
    **{n: (k, "membrane", "") for k, names in (("T3", ("M3D3",)), ("Q4", ("M3D4", "M3D4R")), ("T6", ("M3D6",)),
                                               ("Q8", ("M3D8", "M3D8R"))) for n in names},
    **{n: (k, "beam", why) for k, why, names in (
        ("L2", "exact for the beam theory here", ("B31", "B31R", "B33", "B31H", "B31OS")),
        ("L3", "two straight beams here", ("B32", "B32R", "B32H", "B32OS"))) for n in names},
    "T3D2": ("L2", "bar", ""), "T2D2": ("L2", "bar", ""), "T3D3": ("L3", "bar", ""), "T2D3": ("L3", "bar", ""),
    "SPRINGA": ("L2", "spring", ""), "SPRING2": ("L2", "spring", ""), "SPRING1": ("V1", "spring", ""),
    "MASS": ("V1", "mass", ""), "DCOUP3D": ("V1", "none", "")}
"""Names of elements that are read."""
WRITTEN = {("solid", "T4"): "C3D4", ("solid", "T10"): "C3D10", ("solid", "H8"): "C3D8", ("solid", "H20"): "C3D20",
          ("solid", "W6"): "C3D6", ("solid", "W15"): "C3D15", ("solid", "P5"): "C3D5", ("solid", "P13"): "C3D13",
          **{(r, k): p + n for r, p in (("plane stress", "CPS"), ("plane strain", "CPE"), ("axisymmetric", "CAX"),
                                       ("shell", "S"), ("membrane", "M3D")) for n, k in _FLAT.items()},
          ("beam", "L2"): "B31", ("beam", "L3"): "B32", ("bar", "L2"): "T3D2", ("bar", "L3"): "T3D3",
          ("spring", "L2"): "SPRINGA", ("spring", "V1"): "SPRING1", ("mass", "V1"): "MASS", ("none", "V1"): "DCOUP3D"}
"""{(what it is, kind of cell): the name that is written where the model has none}."""
_ORDER = {"T10": [0, 1, 2, 3, 4, 5, 6, 7, 9, 8], "L3": [0, 2, 1],
          "H20": [*range(8), 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15],
          "W15": [*range(6), 6, 9, 7, 12, 14, 13, 8, 10, 11],
          "P13": [*range(5), 5, 8, 10, 6, 7, 9, 11, 12]}
"""Their node i is our node _ORDER[kind][i]."""
_FACES = {"tet": ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0)),
          "hex": ((0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)),
          "wedge": ((0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)),
          "pyramid": ((0, 1, 2, 3), (0, 4, 1), (1, 4, 2), (2, 4, 3), (3, 4, 0))}
_VOIGT = [0, 1, 2, 5, 4, 3]                                                     # 11 22 33 12 13 23 of xx yy zz yz xz xy
_UPPER = [(r, c) for c in range(6) for r in range(c + 1)]


def _side_tables() -> dict[str, list[int]]:
    """{cell: our face for every face of theirs}."""
    return {cell: [next(j for j, g in enumerate(CELL_FACES[cell]) if set(g) == set(f)) for f in theirs]
            for cell, theirs in _FACES.items()}


_SIDE = _side_tables()


def _number(text: str) -> float:
    t = text.strip()
    if not t:
        return 0.0
    try:
        return float(t)
    except ValueError:
        return float(re.sub(r"[dD]", "e", t))


class _Reader:
    """Reads one file into a model; ``said`` collects what was understood."""

    def __init__(self, path: Path, units: Units | None) -> None:
        self.path = path
        self.said = Compatibility(path.name, "Abaqus or CalculiX input file")
        self.ids: list[np.ndarray] = []
        self.X: list[np.ndarray] = []
        self.blocks: list[Block] = []
        self.kind_of: dict[int, str] = {}                                                 # element -> name in the file
        self.sets: dict[str, dict[str, list[np.ndarray]]] = {"NSET": {}, "ELSET": {}}
        self.label: dict[str, str] = {}
        self.m = EngineeringModel(Nodes(np.zeros(0), np.zeros((0, 3))), units=units or Units())
        self.material: Material | None = None
        self.transforms: list[tuple[str, np.ndarray]] = []
        self.coupling: dict[str, Any] = {}
        self.base: list[Held] = []                                                       # conditions outside of steps
        self.held: list[Held] = []
        self.loads: list[Load] = []
        self.warm: list[Load] = []
        self.step: Step | None = None
        self.given: dict[str, bool] = {}                                              # OP=NEW was seen in this step
        self.line = 0
        self.contact: Contact | None = None
        self.interactions: dict[str, dict[str, list[str]]] = {}
        self.interaction = ""
        self.last_static = False
        self.instances = 0
        self.left_out: set[int] = set()                                                    # elements that are not read
        self.perturbation = False

    # ------------------------------------------------------------------------------------------ small things
    def say(self, word: str, level: str, why: str = "", times: int = 1) -> None:
        self.said.add("*" + word if not word.startswith("*") else word, level, why, self.line, times)

    def error(self, text: str) -> InputFileError:
        return InputFileError(f"{self.path.name}, line {self.line}: {text}")

    def _name(self, name: str) -> str:
        """The first spelling of a name."""
        return self.label.setdefault(name.upper(), name)

    def members(self, text: str, kind: str) -> np.ndarray:
        """Numbers of a number or of a set."""
        t = text.strip().strip('"')
        if re.fullmatch(r"\d+", t):
            return np.array([int(t)])
        key = t.upper()
        if "." in key and key not in self.sets[kind]:                                         # instance.name or .number
            key = key.rpartition(".")[2]
            if key.isdigit():
                return np.array([int(key)])
        if key not in self.sets[kind]:
            raise self.error(f"no set {t!r} of {'nodes' if kind == 'NSET' else 'elements'}")
        return np.unique(np.concatenate(self.sets[kind][key]))

    def _add(self, kind: str, name: str, ids: np.ndarray) -> None:
        self._name(name)
        self.sets[kind].setdefault(name.upper(), []).append(np.asarray(ids, np.int64))

    # ------------------------------------------------------------------------------------------ mesh
    def heading(self, p: dict[str, str], data: list[str]) -> None:
        self.m.name = " ".join(data)[:200]
        self.say("HEADING", "supported")

    def node(self, p: dict[str, str], data: list[str]) -> None:
        rows = [[_number(x) for x in line.rstrip(",").split(",")] for line in data]
        N = np.array([(r + [0.0] * 3)[:4] for r in rows]) if rows else np.zeros((0, 4))
        X = N[:, 1:].copy()
        if p.get("SYSTEM", "R").upper().startswith("C"):
            a = np.radians(N[:, 2])
            X[:, 0], X[:, 1] = N[:, 1] * np.cos(a), N[:, 1] * np.sin(a)
        elif p.get("SYSTEM", "R").upper().startswith("S"):
            raise self.error("nodes in spherical coordinates are not read")
        self.ids.append(N[:, 0].astype(np.int64))
        self.X.append(X)
        if p.get("NSET"):
            self._add("NSET", p["NSET"], self.ids[-1])
        self.say("NODE", "supported")

    def element(self, p: dict[str, str], data: list[str]) -> None:
        name = p.get("TYPE", "").upper()
        if name not in ELEMENTS:
            n = sum(1 for _ in data)
            self.say(f"ELEMENT, TYPE={name or '?'}", "unsupported" if re.match(
                r"^(C3D|CPS|CPE|CAX|S\d|M3D|B\d|T\dD|SPRING|DASHPOT|GAP|D|F3D|FC3D|AC|R3D|RB|CONN|COH|SC|U\d|CGAX|INTER|DC|MASS|"
                r"ROTARY|HEAT|ITT|PIPE)", name) else "unknown",
                "this library has no such element; it is not in the model", n)
            ids = np.array([int(line.split(",")[0]) for line in data if line.split(",")[0].strip().isdigit()], np.int64)
            self.left_out.update(ids.tolist())
            if p.get("ELSET"):
                self._add("ELSET", p["ELSET"], ids)
            return
        kind, role, why = ELEMENTS[name]
        k = 1 if kind == "V1" else cell_kind(kind).n_nodes
        rows: list[list[int]] = []
        open_row: list[int] = []
        try:
            for line in data:                        # a line may have more numbers than nodes; the programs do not mind
                open_row += [int(float(x)) for x in line.split(",") if x.strip()]
                if len(open_row) > k:
                    rows.append(open_row[:k + 1])
                    open_row = []
        except ValueError:
            raise self.error(f"elements of type {name} with something that is no number") from None
        if open_row:
            raise self.error(f"elements of type {name} have {k} nodes; the last one has {len(open_row) - 1}")
        V = np.array(rows, np.int64).reshape(-1, k + 1)
        nodes = V[:, 1:]
        if kind in _ORDER:
            theirs = nodes.copy()
            nodes = np.empty_like(theirs)
            nodes[:, _ORDER[kind]] = theirs
        self.blocks.append(Block(kind, V[:, 0], nodes, name))
        self.kind_of.update(dict.fromkeys(V[:, 0].tolist(), name))
        if p.get("ELSET"):
            self._add("ELSET", p["ELSET"], V[:, 0])
        self.say(f"ELEMENT, TYPE={name}", "approximate" if why else "supported", why, len(V))

    def _set(self, kind: str, p: dict[str, str], data: list[str]) -> None:
        name, out = p.get(kind, ""), []
        if not name:
            raise self.error(f"*{kind} without a name")
        for line in data:
            v = [x.strip() for x in line.split(",") if x.strip()]
            if "GENERATE" in p:
                a, b, s = int(v[0]), int(v[1]), int(v[2]) if len(v) > 2 else 1
                out.append(np.arange(a, b + 1, s))
            else:
                out += [self.members(x, kind) for x in v]
        if "ELSET" in p and kind == "NSET":                                                    # the nodes of elements
            on = self.members(p["ELSET"], "ELSET")
            out += [b.nodes[np.isin(b.ids, on)].ravel() for b in self.blocks]
        self._add(kind, name, np.concatenate(out) if out else np.zeros(0, np.int64))
        self.say(kind, "supported")

    def nset(self, p: dict[str, str], data: list[str]) -> None:
        self._set("NSET", p, data)

    def elset(self, p: dict[str, str], data: list[str]) -> None:
        self._set("ELSET", p, data)

    def _sides(self, elements: np.ndarray, label: str) -> np.ndarray:
        """Our sides of the elements for a side with the name of the file (S3, P3, SPOS, …)."""
        t = label.upper()
        out = np.zeros(len(elements), np.int64)
        for i, e in enumerate(elements.tolist()):
            name = self.kind_of.get(e)
            if e in self.left_out:
                out[i] = -1
                continue
            if name is None:
                raise self.error(f"no element {e}")
            kind, role, _ = ELEMENTS[name]
            m = re.fullmatch(r"[SP]?(\d|POS|NEG)", t) if t not in ("SPOS", "SNEG") else re.fullmatch(r"S(POS|NEG)", t)
            if not m:
                raise self.error(f"no side {label!r}")
            j = m[1]
            if role in ("shell", "membrane"):
                side = {"POS": 0, "NEG": 1, "1": 1, "2": 0}.get(j, int(j) - 1 if j.isdigit() else -1)
                out[i] = side                                                      # S3 … S6: the edges, ours from 2 on
            elif role == "solid":
                cell = cell_kind(kind).cell
                if not j.isdigit() or not 1 <= int(j) <= len(_SIDE[cell]):
                    raise self.error(f"a {name} has no side {label!r}")
                out[i] = _SIDE[cell][int(j) - 1]
            elif role in ("plane stress", "plane strain", "axisymmetric") and j.isdigit():
                out[i] = 2 + int(j) - 1                                           # edges of a plane cell in their order
            else:
                raise self.error(f"a {name} has no side {label!r}")
        return out

    def surface(self, p: dict[str, str], data: list[str]) -> None:
        name, kind = p.get("NAME", "surface"), p.get("TYPE", "ELEMENT").upper()
        s = self.m.surfaces.setdefault(self._name(name), Side())
        if kind == "NODE":
            s.nodes = np.unique(np.concatenate([s.nodes, *(self.members(line.split(",")[0], "NSET") for line in data)]))
        elif kind == "ELEMENT":
            e, f = [s.elements], [s.sides]
            for line in data:
                who, _, side = (x.strip() for x in line.rstrip(", ").partition(","))
                if not side:
                    raise self.error(f"the surface {name!r} has a line without a side")
                on = self.members(who, "ELSET")
                if any(ELEMENTS[self.kind_of[i]][1] in ("beam", "bar", "spring", "mass", "none") for i in on.tolist()
                       if i in self.kind_of):
                    self.say("SURFACE", "unsupported", "sides of beams and bars")
                    continue
                e.append(on)
                f.append(self._sides(e[-1], side))
            s.elements, s.sides = np.concatenate(e), np.concatenate(f)
            s.elements, s.sides = s.elements[s.sides >= 0], s.sides[s.sides >= 0]
        else:
            self.say(f"SURFACE, TYPE={kind}", "unsupported", "surfaces of elements or nodes are read")
            return
        self.say("SURFACE", "supported")

    # ------------------------------------------------------------------------------------------ materials
    def new_material(self, p: dict[str, str], data: list[str]) -> None:
        name = self._name(p.get("NAME", "material"))
        self.material = self.m.materials.setdefault(name, Material("none"))
        self.say("MATERIAL", "supported")

    def _own(self) -> Material:
        if self.material is None:
            raise self.error("a property outside of a *MATERIAL")
        return self.material

    def _table(self, data: list[str], n: int, name: str) -> np.ndarray:
        """(rows, n) of a table over temperature: ``n`` numbers and then the temperature, on lines of eight."""
        lines, rows = [[_number(x) for x in line.rstrip(", ").split(",")] for line in data], []
        each = max((n + 7) // 8, 1)
        for i in range(0, len(lines), each):
            flat = [x for line in lines[i:i + each] for x in line]
            rows.append((flat + [0.0] * (n + 1))[:n + 1] if len(flat) > n or len(lines) == each else None)
        got = [r for r in rows if r is not None]
        if len(got) > 1:
            t = np.array(got)
            self._own().tables[name] = np.column_stack([t[:, n], t[:, :n]])[np.argsort(t[:, n], kind="stable")]
        return np.array(got)[:, :n]

    def elastic(self, p: dict[str, str], data: list[str]) -> None:
        m, kind = self._own(), p.get("TYPE", "ISO").upper()
        kind = {"ISOTROPIC": "ISO", "ORTHOTROPIC": "ORTHO", "ANISOTROPIC": "ANISO"}.get(kind, kind)
        names = {"ISO": ("isotropic", ("E", "nu")), "LAMINA": ("lamina", ("E1", "E2", "nu12", "G12", "G13", "G23")),
                 "ENGINEERING CONSTANTS": ("orthotropic", ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13",
                                                           "G23"))}
        if kind in names:
            m.kind, words = names[kind]
            v = self._table(data, len(words), "elastic")
            m.values = dict(zip(words, v[0].tolist(), strict=True))
        elif kind in ("ORTHO", "ANISO"):
            v = self._table(data, 9 if kind == "ORTHO" else 21, "elastic")
            if len(v) > 1:
                self.say(f"ELASTIC, TYPE={kind}", "unsupported", "a table over temperature")
                m.tables.pop("elastic")
            D = np.zeros((6, 6))
            if kind == "ORTHO":
                D[0, 0], D[0, 1], D[1, 1], D[0, 2], D[1, 2], D[2, 2] = v[0, :6]
                D[3, 3], D[4, 4], D[5, 5] = v[0, 6:9]
            else:
                for (r, c), x in zip(_UPPER, v[0], strict=True):
                    D[r, c] = x
            D = np.triu(D) + np.triu(D, 1).T
            m.kind, m.values, m.matrix = "anisotropic", {}, D[np.ix_(_VOIGT, _VOIGT)]
        else:
            self.say(f"ELASTIC, TYPE={kind}", "unsupported",
                     "isotropic, orthotropic and anisotropic materials are read")
            return
        self.say("ELASTIC", "supported")

    def density(self, p: dict[str, str], data: list[str]) -> None:
        self._own().density = _number(data[0].split(",")[0])
        if len(data) > 1:
            self.say("DENSITY", "approximate", "a table over temperature, of which the first row is taken")
        self.say("DENSITY", "supported")

    def expansion(self, p: dict[str, str], data: list[str]) -> None:
        m, kind = self._own(), p.get("TYPE", "ISO").upper()
        n = {"ISO": 1, "ORTHO": 3}.get(kind)
        m.reference = _number(p.get("ZERO", "0"))
        if n is None:
            self.say("EXPANSION, TYPE=" + kind, "unsupported", "shear strains by temperature are not read")
            return
        if data:
            v = self._table(data, n, "expansion")
            m.expansion = np.broadcast_to(v[0], (3,)).copy()
            if "expansion" in m.tables:
                t = m.tables["expansion"]
                m.tables["expansion"] = np.column_stack([t[:, 0], np.broadcast_to(t[:, 1:], (len(t), 3))])
        self.say("EXPANSION", "supported")

    # ------------------------------------------------------------------------------------------ sections and axes
    def _material_name(self, p: dict[str, str]) -> str:
        return self._name(p["MATERIAL"]) if p.get("MATERIAL") else ""

    def _roles(self, name: str) -> dict[str, np.ndarray]:
        """{what they are: elements} of a set."""
        out: dict[str, list[int]] = {}
        for e in self.members(name, "ELSET").tolist():
            if e in self.kind_of:
                out.setdefault(ELEMENTS[self.kind_of[e]][1], []).append(e)
        return {k: np.array(v) for k, v in out.items()}

    def _section(self, s: Section, roles: Iterable[str], word: str) -> None:
        """One section for the elements of its set that are of these kinds."""
        have = self._roles(s.elements)
        for role, ids in have.items():
            if role not in roles:
                if role != "none":
                    self.say(word, "unsupported", f"for elements of the kind {role}")
                continue
            q = s
            if len(have) > 1:
                name = f"{s.elements}__{role.replace(' ', '_')}"
                self._add("ELSET", name, ids)
                q = replace(s, elements=name)
            self.m.sections.append(replace(q, kind=role, elements=self._name(q.elements)))
        self.say(word, "supported")

    def solid_section(self, p: dict[str, str], data: list[str]) -> None:
        if "COMPOSITE" in p:
            self.say("SOLID SECTION, COMPOSITE", "unsupported", "layers in solids are not read")
            return
        v = _number(data[0].split(",")[0]) if data else 0.0
        s = Section("solid", p["ELSET"], self._material_name(p), axes=self._name(p["ORIENTATION"])
                    if p.get("ORIENTATION")
                    else "")
        roles = self._roles(p["ELSET"])
        if "bar" in roles:
            s.values = {"A": v or 1.0}
        elif "solid" not in roles:
            s.thickness = v or 1.0
        self._section(s, ("solid", "plane stress", "plane strain", "axisymmetric", "bar"), "SOLID SECTION")

    def shell_section(self, p: dict[str, str], data: list[str]) -> None:
        o = p.get("OFFSET", "0").upper()
        offset = {"SPOS": 0.5, "SNEG": -0.5, "MIDDLE SURFACE": 0.0}.get(o)
        offset = _number(o) if offset is None else offset
        s = Section("shell", p["ELSET"], self._material_name(p), axes=self._name(p["ORIENTATION"])
                    if p.get("ORIENTATION")
                    else "")
        if "COMPOSITE" in p:
            for line in data:
                v = [x.strip() for x in line.split(",")] + [""] * 4
                turn = 0.0
                if v[3]:
                    try:
                        turn = float(v[3])
                    except ValueError:
                        if s.axes and self._name(v[3]) != s.axes:
                            self.say("SHELL SECTION, COMPOSITE", "unsupported",
                                     "layers with coordinate systems of their own")
                        s.axes = s.axes or self._name(v[3])
                s.layers.append(Layer(self._name(v[2]), _number(v[0]), turn))
            s.material = ""
            t = sum(y.thickness for y in s.layers)
        else:
            t = s.thickness = _number(data[0].split(",")[0]) if data else 0.0
        s.offset = -offset * t                                            # theirs: from the middle to the nodes, over t
        self._section(s, ("shell",), "SHELL SECTION")

    def membrane_section(self, p: dict[str, str], data: list[str]) -> None:
        s = Section("membrane", p["ELSET"], self._material_name(p), _number(data[0].split(",")[0]) if data else 0.0)
        self._section(s, ("membrane",), "MEMBRANE SECTION")

    def beam_section(self, p: dict[str, str], data: list[str]) -> None:
        kind = p.get("SECTION", "GENERAL").upper()
        v = [_number(x) for x in data[0].rstrip(", ").split(",")] if data else []
        n1 = [_number(x) for x in data[1].rstrip(", ").split(",")][:3] if len(data) > 1 else [0.0, 0.0, -1.0]
        s = Section("beam", p["ELSET"], self._material_name(p), up=np.array((n1 + [0.0] * 3)[:3]))
        if _number(p.get("OFFSET1", "0")) or _number(p.get("OFFSET2", "0")):
            self.say("BEAM SECTION", "unsupported", "an offset of the axis")
        if kind == "RECT":
            s.shape, s.values = "rectangle", {"h": v[0], "b": v[1] if len(v) > 1 else v[0]}
        elif kind == "CIRC" and (len(v) < 2 or v[1] == v[0]):
            s.shape, s.values = "rod", {"d": v[0]}
        elif kind == "PIPE":
            s.shape, s.values = "tube", {"d": 2.0 * v[0], "t": v[1]}
        elif kind == "BOX" and len({round(x, 12) for x in v[2:6]}) == 1:
            s.shape, s.values = "box", {"h": v[0], "b": v[1], "t": v[2]}
        elif kind == "GENERAL" and len(v) >= 5:
            s.values = {"A": v[0], "Iy": v[1], "Iyz": v[2], "Iz": v[3], "J": v[4]}
        else:
            self.say(f"BEAM SECTION, SECTION={kind}", "unsupported",
                     "rectangles, rods, tubes, boxes with one wall and general "
                     "ones are read")
            return
        self._section(s, ("beam",), "BEAM SECTION")

    def orientation(self, p: dict[str, str], data: list[str]) -> None:
        name, kind = self._name(p.get("NAME", "")), p.get("SYSTEM", "RECTANGULAR").upper()
        v = [_number(x) for x in data[0].rstrip(", ").split(",")]
        if kind.startswith("R"):
            a = Axes.through((0, 0, 0), v[:3], v[3:6]) if len(v) <= 6 else Axes.through(v[6:9], v[:3], v[3:6])
        elif kind.startswith("C"):
            a = _around(v[:3], v[3:6])
        else:
            self.say(f"ORIENTATION, SYSTEM={kind}", "unsupported", "rectangular and cylindrical systems are read")
            return
        if len(data) > 1:
            q = data[1].split(",")
            a.about, a.angle = int(_number(q[0])) - 1, _number(q[1]) if len(q) > 1 else 0.0
        self.m.axes[name] = a
        self.say("ORIENTATION", "supported")

    def transform(self, p: dict[str, str], data: list[str]) -> None:
        kind = p.get("TYPE", "R").upper()
        v = [_number(x) for x in data[0].rstrip(", ").split(",")]
        if kind == "S":
            self.say("TRANSFORM, TYPE=S", "unsupported", "spherical directions")
            return
        name = f"transform {len(self.transforms) + 1}"
        self.m.axes[name] = _around(v[:3], v[3:6]) if kind == "C" else Axes.through((0, 0, 0), v[:3], v[3:6])
        self.transforms.append((name, self.members(p["NSET"], "NSET")))
        self.say("TRANSFORM", "supported")

    # ------------------------------------------------------------------------------------------ constraints
    def equation(self, p: dict[str, str], data: list[str]) -> None:
        if "REMOVE" in p or "REMOVEALL" in p:
            self.say("EQUATION, REMOVE", "unsupported", "equations that a step takes back")
            return
        flat = [x for line in data for x in line.rstrip(", ").split(",")]
        i = 0
        while i < len(flat):
            n = int(_number(flat[i]))
            t = flat[i + 1:i + 1 + 3 * n]
            if len(t) < 3 * n:
                raise self.error(f"an equation of {n} terms has only {len(t) // 3}")
            who = [self.members(x, "NSET") for x in t[0::3]]
            c = np.array([int(_number(x)) - 1 for x in t[1::3]])
            f = np.array([_number(x) for x in t[2::3]])
            size = max(len(w) for w in who)
            if c.max() > 5:
                self.say("EQUATION", "unsupported", "between other quantities than displacements")
            else:
                for k in range(size):                                                               # sets: term by term
                    self.m.equations.append(Equation(np.array([w[k if len(w) > 1 else 0] for w in who]), c, f))
            i += 1 + 3 * n
        self.say("EQUATION", "supported")

    def rigid_body(self, p: dict[str, str], data: list[str]) -> None:
        if "NSET" in p:
            n = self.members(p["NSET"], "NSET")
        elif "ELSET" in p:
            on = self.members(p["ELSET"], "ELSET")
            n = np.unique(np.concatenate([b.nodes[np.isin(b.ids, on)].ravel() for b in self.blocks]))
        else:
            raise self.error("*RIGID BODY needs NSET or ELSET")
        if "REFNODE" not in p:
            self.say("RIGID BODY", "unsupported", "a rigid body without a node that leads it")
            return
        lead, turn = int(self.members(p["REFNODE"], "NSET")[0]), p.get("ROTNODE")
        self.m.rigid.append(Rigid(lead, n[n != lead], turning=int(self.members(turn, "NSET")[0]) if turn else 0))
        self.say("RIGID BODY", "supported")

    def kinematic_coupling(self, p: dict[str, str], data: list[str]) -> None:
        lead = int(self.members(p["REFNODE"], "NSET")[0])
        for line in data:
            v = [x.strip() for x in line.split(",")] + ["", ""]
            a = int(v[1] or 1)
            b = int(v[2] or v[1] or 6)
            n = self.members(v[0], "NSET")
            self.m.rigid.append(Rigid(lead, n[n != lead], tuple(range(a - 1, b))))
        self.say("KINEMATIC COUPLING", "supported")

    def start_coupling(self, p: dict[str, str], data: list[str]) -> None:
        self.coupling = {"lead": int(self.members(p["REFNODE"], "NSET")[0]), "surface": self._name(p.get("SURFACE",
                                                                                                          ""))}
        if p.get("ORIENTATION"):
            self.say("COUPLING", "unsupported", "directions of its own")
        self.say("COUPLING", "supported")

    def kinematic(self, p: dict[str, str], data: list[str]) -> None:
        self._couple("rigid", data, "KINEMATIC")

    def distributing(self, p: dict[str, str], data: list[str]) -> None:
        self._couple("mean", data, "DISTRIBUTING")

    def _couple(self, kind: str, data: list[str], word: str) -> None:
        if not self.coupling:
            raise self.error(f"*{word} outside of a *COUPLING")
        c: set[int] = set()
        for line in data:
            v = [int(x) for x in line.replace(" ", "").split(",") if x]
            c |= set(range(v[0] - 1, v[-1])) if v else set()
        s = self.m.surfaces.get(self.coupling["surface"])
        if s is None:
            raise self.error(f"no surface {self.coupling['surface']!r}")
        n = self._nodes_of(s)
        lead = self.coupling["lead"]
        self.m.rigid.append(Rigid(lead, n[n != lead], tuple(sorted(c)) or tuple(range(6)), kind))
        self.say(word, "supported")

    def _nodes_of(self, s: Side) -> np.ndarray:
        if len(s.nodes):
            return s.nodes
        got = []
        for b in self.blocks:
            at = {int(e): i for i, e in enumerate(b.ids)}
            for e, f in zip(s.elements.tolist(), s.sides.tolist(), strict=True):
                if e in at:
                    got.append(b.nodes[at[e]][_nodes_on_side(b.kind, f, ELEMENTS[b.asked][1])])
        return np.unique(np.concatenate(got))

    def distributing_coupling(self, p: dict[str, str], data: list[str]) -> None:
        e = self.members(p["ELSET"], "ELSET")
        lead = next(int(b.nodes[list(b.ids).index(e[0]), 0]) for b in self.blocks if e[0] in b.ids)
        who, w = [], []
        for line in data:
            v = [x.strip() for x in line.split(",")] + [""]
            n = self.members(v[0], "NSET")
            who.append(n)
            w.append(np.full(len(n), _number(v[1]) if v[1] else 1.0))
        self.m.rigid.append(Rigid(lead, np.concatenate(who), kind="mean", weights=np.concatenate(w)))
        self.say("DISTRIBUTING COUPLING", "approximate",
                 "a force beside the middle of the nodes brings its moment along "
                 "here, as in Abaqus; CalculiX leaves the moment out")

    def tie(self, p: dict[str, str], data: list[str]) -> None:
        if "CYCLICSYMMETRY" in p or "FLUIDPERIODIC" in p or "MULTISTAGE" in p:
            self.say("TIE, CYCLIC SYMMETRY", "unsupported", "sectors of a wheel")
            return
        for line in data:
            a, b = (self._name(x.strip()) for x in line.rstrip(", ").split(",")[:2])
            self.m.ties.append(Tie(a, b, _number(p["POSITIONTOLERANCE"]) if p.get("POSITIONTOLERANCE") else -1.0))
        self.say("TIE", "supported")

    def contact_word(self, key: str, p: dict[str, str], data: list[str]) -> None:
        if key == "CONTACT PAIR":
            for line in data:
                a, b = (self._name(x.strip()) for x in line.rstrip(", ").split(",")[:2])
                law = {"CONTACT PAIR": [_params(p)]}
                law.update(self.interactions.setdefault(p.get("INTERACTION", "").upper(), {}))
                self.m.contacts.append(Contact(a, b, law))
        elif key == "SURFACE INTERACTION":
            self.interaction = p.get("NAME", "").upper()
            self.interactions.setdefault(self.interaction, {})[key] = [_params(p), *data]
        else:
            self.interactions.setdefault(self.interaction, {})[key] = [_params(p), *data]
        self.say(key, "unsupported", "contact is kept with the model and not calculated")

    # ------------------------------------------------------------------------------------------ conditions and loads
    def amplitude(self, p: dict[str, str], data: list[str]) -> None:
        if p.get("DEFINITION", "TABULAR").upper() != "TABULAR" or "USER" in p:
            self.say("AMPLITUDE", "unsupported", "only tables are read")
            return
        v = [_number(x) for line in data for x in line.rstrip(", ").split(",")]
        self.m.histories[self._name(p["NAME"])] = [(v[i], v[i + 1]) for i in range(0, len(v) - 1, 2)]
        self.say("AMPLITUDE", "supported")

    _SETS = {"ENCASTRE": range(6), "PINNED": range(3), "XSYMM": (0, 4, 5), "YSYMM": (1, 3, 5), "ZSYMM": (2, 3, 4),
             "XASYMM": (1, 2, 3), "YASYMM": (0, 2, 4), "ZASYMM": (0, 1, 5)}

    def boundary(self, p: dict[str, str], data: list[str]) -> None:
        if "SUBMODEL" in p or p.get("TYPE", "DISPLACEMENT").upper() != "DISPLACEMENT" or "USER" in p:
            self.say("BOUNDARY", "unsupported", "only displacements that the file gives are read")
            return
        if self.step is not None and p.get("OP", "MOD").upper() == "NEW" and not self.given.get("BOUNDARY"):
            self.held = []
        self.given["BOUNDARY"] = True
        n, c, v = [], [], []
        for line in data:
            q = [x.strip() for x in line.split(",")]
            who = self.members(q[0], "NSET")
            if len(q) > 1 and q[1].upper() in self._SETS:
                comps, value = list(self._SETS[q[1].upper()]), 0.0
            else:
                a = int(_number(q[1])) if len(q) > 1 and q[1] else 1
                b = int(_number(q[2])) if len(q) > 2 and q[2] else a
                value = _number(q[3]) if len(q) > 3 else 0.0
                comps = [k - 1 for k in range(a, b + 1) if 1 <= k <= 6]
                if a > 6 or a == 0:
                    self.say("BOUNDARY", "unsupported", "a given temperature or another quantity than displacements")
                    continue
            for k in comps:
                n.append(who)
                c.append(np.full(len(who), k))
                v.append(np.full(len(who), value))
        if not n:
            return
        h = Held(np.concatenate(n), np.concatenate(c), np.concatenate(v), self._name(p["AMPLITUDE"])
                 if p.get("AMPLITUDE")
                 else "")
        if "FIXED" in p:
            self.say("BOUNDARY, FIXED", "unsupported", "holding nodes where the step before left them")
        (self.base if self.step is None else self.held).append(h)
        self.say("BOUNDARY", "supported")

    def _start(self, word: str, p: dict[str, str]) -> str:
        """Loads of a kind that are taken back, and the name of the history."""
        if p.get("OP", "MOD").upper() == "NEW" and not self.given.get(word):
            kinds = {"CLOAD": ("force",), "TEMPERATURE": ("temperature",)}.get(word, ("pressure", "traction", "gravity",
                                                                                     "spin"))
            self.loads = [w for w in self.loads if w.kind not in kinds]
        self.given[word] = True
        return self._name(p["AMPLITUDE"]) if p.get("AMPLITUDE") else ""

    def cload(self, p: dict[str, str], data: list[str]) -> None:
        if "USER" in p or "SUBMODEL" in p or "SECTOR" in p or p.get("LOADCASE", "1") != "1":
            self.say("CLOAD", "unsupported", "loads of a user routine, of sectors or of a second case")
            return
        history, n, F = self._start("CLOAD", p), [], []
        for line in data:
            q = line.split(",")
            who, c = self.members(q[0], "NSET"), int(_number(q[1])) - 1
            if not 0 <= c < 6:
                self.say("CLOAD", "unsupported", "another quantity than forces and moments")
                continue
            f = np.zeros((len(who), 6))
            f[:, c] = _number(q[2])
            n.append(who)
            F.append(f)
        if n:
            nodes, at = np.unique(np.concatenate(n), return_inverse=True)
            total = np.zeros((len(nodes), 6))
            np.add.at(total, at.reshape(-1), np.concatenate(F))
            self._once(Load("force", nodes, values=total, history=history))
        self.say("CLOAD", "supported")

    def _once(self, w: Load) -> None:
        """A force of a step replaces the one that the step before put on the same node and direction."""
        if self.last_static:
            for old in self.loads:
                if old.kind == "force" and not getattr(old, "_new", False):
                    on, at = np.isin(old.nodes, w.nodes), np.searchsorted(w.nodes, old.nodes)
                    for i in np.flatnonzero(on).tolist():
                        old.values[i][w.values[at[i]] != 0.0] = 0.0
        w._new = True                                                                          # type: ignore[attr-defined]
        self.loads.append(w)

    def dload(self, p: dict[str, str], data: list[str]) -> None:
        history = self._start("DLOAD", p)
        for line in data:
            q = [x.strip() for x in line.split(",")] + [""] * 8
            on, label = self.members(q[0], "ELSET"), q[1].upper()
            on = on[np.array([int(e) in self.kind_of for e in on.tolist()], bool)]
            if label == "GRAV":
                g = np.array([_number(x) for x in q[3:6]])
                self.loads.append(Load("gravity", elements=on, values=(_number(q[2]) * g)[None], history=history))
            elif label == "CENTRIF":
                self.loads.append(Load("spin", elements=on, values=np.array([[_number(x) for x in q[2:9]]]),
                                       history=history))
            elif re.fullmatch(r"P\d?", label):
                roles = {ELEMENTS[self.kind_of[int(e)]][1] for e in on.tolist()}
                if roles & {"beam", "bar"}:
                    self.say(f"DLOAD {label}", "unsupported", "a load along a beam in its own directions")
                    continue
                if label == "P":
                    if not roles <= {"shell", "membrane"}:
                        raise self.error("a pressure on a solid needs its side, P1 … P6")
                    sides = np.ones(len(on),
                                    np.int64)                        # pushes along the normal: on the side below
                else:
                    sides = self._sides(on, label)
                self.loads.append(Load("pressure", elements=on, sides=sides, values=np.full(len(on), _number(q[2])),
                                       history=history))
            elif re.fullmatch(r"B[XYZ]", label):
                self.loads.append(Load("gravity", elements=on, values=_number(q[2]) *
                                       np.eye(3)["XYZ".index(label[1])][None],
                                       history=history))
                self.say(f"DLOAD {label}", "unsupported", "a force per volume; it was read as one per mass")
                self.loads.pop()
            elif re.fullmatch(r"ED(NOR|SHR|TRA|MOM)\d", label):
                self._edge(on, label, _number(q[2]), history)
            else:
                self.say(f"DLOAD {label or '?'}", "unsupported" if label else "unknown",
                         "pressures, weight, rotation and loads "
                         "across the edges of shells are read")
                continue
            self.say("DLOAD", "supported")

    def _edge(self, on: np.ndarray, label: str, q: float, history: str) -> None:
        """A load per length across the edge of a shell in its plane, positive inwards."""
        if not label.startswith("EDNOR"):
            self.say(f"DLOAD {label}", "unsupported", "only loads across an edge in the plane of the shell are read")
            return
        e = int(label[-1]) - 1
        values = np.zeros((len(on), 3))
        for i, k in enumerate(on.tolist()):
            b = next(b for b in self.blocks if k in b.ids)
            X = self._places(b.nodes[list(b.ids).index(k)])
            nv = cell_kind(b.kind).n_vertices
            normal = np.cross(X[1] - X[0], X[nv - 1] - X[0])
            out = np.cross(X[(e + 1) % nv] - X[e], normal)
            values[i] = -q * out / np.linalg.norm(out)
        self.loads.append(Load("traction", elements=on, sides=np.full(len(on), 2 + e), values=values, history=history))

    def _places(self, ids: np.ndarray) -> np.ndarray:
        own, X = np.concatenate(self.ids), np.concatenate(self.X)
        order = np.argsort(own)
        return np.asarray(X[order[np.searchsorted(own[order], ids)]])

    def dsload(self, p: dict[str, str], data: list[str]) -> None:
        history = self._start("DSLOAD", p)
        for line in data:
            q = [x.strip() for x in line.split(",")] + [""] * 6
            s = self.m.surfaces.get(self._name(q[0]))
            if s is None or not len(s.elements):
                raise self.error(f"no surface of elements {q[0]!r}")
            if q[1].upper() == "P":
                self.loads.append(Load("pressure", elements=s.elements, sides=s.sides, values=np.full(len(s.elements),
                                                                                                    _number(q[2])),
                                       history=history))
            elif q[1].upper() == "TRVEC":
                d = np.array([_number(x) for x in q[3:6]])
                self.loads.append(Load("traction", elements=s.elements, sides=s.sides, values=np.tile(
                    _number(q[2]) * d / np.linalg.norm(d), (len(s.elements), 1)), history=history))
            else:
                self.say(f"DSLOAD {q[1]}", "unsupported", "pressures and tractions along a vector are read")
                continue
            self.say("DSLOAD", "supported")

    def _warm(self, p: dict[str, str], data: list[str], history: str = "") -> Load:
        n, T = [], []
        for line in data:
            q = line.split(",")
            n.append(self.members(q[0], "NSET"))
            T.append(np.full(len(n[-1]), _number(q[1])))
        nodes, values = np.concatenate(n), np.concatenate(T)
        u, first = np.unique(nodes[::-1],
                             return_index=True)                                         # the last one counts
        return Load("temperature", u, values=values[::-1][first], history=history)

    def temperature(self, p: dict[str, str], data: list[str]) -> None:
        if "FILE" in p or "USER" in p or "SUBMODEL" in p:
            self.say("TEMPERATURE", "unsupported", "temperatures of another file")
            return
        history = self._start("TEMPERATURE", p)
        w = self._warm(p, data, history)
        self.loads.append(w)
        self.say("TEMPERATURE", "supported")

    def initial_conditions(self, p: dict[str, str], data: list[str]) -> None:
        kind = p.get("TYPE", "").upper()
        if kind != "TEMPERATURE":
            self.say(f"INITIAL CONDITIONS, TYPE={kind}", "unsupported", "only temperatures are read")
            return
        self.m.warmth.append(self._warm(p, data))
        self.say("INITIAL CONDITIONS", "supported")

    # ------------------------------------------------------------------------------------------ springs, masses
    def spring(self, p: dict[str, str], data: list[str]) -> None:
        if "NONLINEAR" in p:
            self.say("SPRING, NONLINEAR", "unsupported", "only a constant stiffness is read")
            return
        first = [int(_number(x)) for x in data[0].split(",") if x.strip()] if len(data) > 1 else []
        k = _number(data[-1].split(",")[0])
        s = Section("spring", p["ELSET"], values={"k": k})
        if first:
            s.values["component"] = float(first[0] - 1)
            if len(first) > 1 and first[1] != first[0]:
                s.values["other"] = float(first[1] - 1)
        self._section(s, ("spring",), "SPRING")

    def mass(self, p: dict[str, str], data: list[str]) -> None:
        self._section(Section("mass", p["ELSET"], values={"m": _number(data[0].split(",")[0])}), ("mass",), "MASS")

    # ------------------------------------------------------------------------------------------ steps
    def begin_step(self, p: dict[str, str], data: list[str]) -> None:
        if self.step is not None:
            raise self.error("a *STEP inside of another one")
        if not self.m.steps:
            self.held = list(self.base)
        self.step = Step(p.get("NAME", f"step {len(self.m.steps) + 1}"), "other")
        self.given = {}
        self.perturbation = "PERTURBATION" in p
        for w in self.loads:
            w._new = False                                                                    # type: ignore[attr-defined]
        nl = p.get("NLGEOM", "NO" if "NLGEOM" not in p else "YES").upper()
        if "NLGEOM" in p and nl != "NO":
            self.step.large = True
            self.say("STEP, NLGEOM", "decision",
                     "large displacements were asked for; this package solves the linear problem")
        self.say("STEP", "supported")

    def _in_step(self, word: str) -> Step:
        if self.step is None:
            raise self.error(f"*{word} outside of a step")
        return self.step

    def static(self, p: dict[str, str], data: list[str]) -> None:
        s = self._in_step("STATIC")
        s.kind = "static"
        v = [_number(x) for x in data[0].split(",")] if data else []
        s.time = v[1] if len(v) > 1 and v[1] else 1.0
        self.say("STATIC", "supported")

    def frequency(self, p: dict[str, str], data: list[str]) -> None:
        s = self._in_step("FREQUENCY")
        v = data[0].split(",") if data else ["1"]
        s.kind, s.count = "modes", int(_number(v[0])) or 1
        s.lowest, s.highest = (_number(x) for x in (v + ["", ""])[1:3])
        if self.perturbation and self.last_static:
            s.after = [q.name for q in self.m.steps if q.kind == "static"][-1]
        self.say("FREQUENCY", "supported")

    def buckle(self, p: dict[str, str], data: list[str]) -> None:
        s = self._in_step("BUCKLE")
        s.kind, s.count = "buckling", int(_number(data[0].split(",")[0])) if data else 1
        if self.perturbation and self.last_static:
            s.after = [q.name for q in self.m.steps if q.kind == "static"][-1]
        self.say("BUCKLE", "supported")

    def end_step(self, p: dict[str, str], data: list[str]) -> None:
        s = self._in_step("END STEP")
        s.held = [replace(h) for h in self.held]
        s.loads = [replace(w, values=w.values.copy()) for w in self.loads if w.kind != "force" or w.values.any()]
        self.m.steps.append(s)
        self.last_static = s.kind == "static" or self.last_static
        self.step = None
        self.say("END STEP", "supported")

    # ------------------------------------------------------------------------------------------ all of it
    def _there(self, kind: str, ids: np.ndarray, every: np.ndarray) -> np.ndarray:
        """Those numbers of a set that exist; the programs do not mind the others."""
        on = np.isin(ids, every)
        if not on.all():
            self.said.add("*" + kind, "supported", "numbers in sets that no node or element has are left out", None,
                          int((~on).sum()))
        return ids[on]

    def _flat_parts(self, key: str, p: dict[str, str], data: list[str]) -> None:
        if key == "INSTANCE":
            self.instances += 1
            if self.instances > 1:
                raise self.error("an assembly of several instances; export it flat")
            if any(_number(x) for line in data for x in line.split(",")):
                raise self.error("an instance that is moved; export it flat")
        self.say(key, "supported")

    def run(self, text: str, depth: int = 0) -> None:
        table: dict[str, Callable[[dict[str, str], list[str]], None]] = {
            "HEADING": self.heading, "NODE": self.node, "ELEMENT": self.element, "NSET": self.nset, "ELSET": self.elset,
            "SURFACE": self.surface, "MATERIAL": self.new_material, "ELASTIC": self.elastic, "DENSITY": self.density,
            "EXPANSION": self.expansion, "SOLID SECTION": self.solid_section, "TRUSS SECTION": self.solid_section,
            "SHELL SECTION": self.shell_section, "MEMBRANE SECTION": self.membrane_section,
            "BEAM SECTION": self.beam_section, "BEAM GENERAL SECTION": self.beam_section,
            "ORIENTATION": self.orientation,
            "TRANSFORM": self.transform, "EQUATION": self.equation, "RIGID BODY": self.rigid_body,
            "KINEMATIC COUPLING": self.kinematic_coupling, "COUPLING": self.start_coupling, "KINEMATIC": self.kinematic,
            "DISTRIBUTING": self.distributing, "DISTRIBUTING COUPLING": self.distributing_coupling, "TIE": self.tie,
            "BOUNDARY": self.boundary, "SPRING": self.spring, "MASS": self.mass, "AMPLITUDE": self.amplitude,
            "INITIAL CONDITIONS": self.initial_conditions, "STEP": self.begin_step, "END STEP": self.end_step,
            "STATIC": self.static, "FREQUENCY": self.frequency, "BUCKLE": self.buckle, "CLOAD": self.cload,
            "DLOAD": self.dload, "DSLOAD": self.dsload, "TEMPERATURE": self.temperature}
        words = [(_WITHOUT_BLANKS.get(k.replace(" ", ""), k), {q.replace(" ", ""): v for q, v in p.items()}, d, n)
                 for k, p, d, n in inp_words(text)]
        first = ("NODE", "ELEMENT", "NSET", "ELSET",
                 "INCLUDE")                  # a set may be used before it is defined
        words = [w for w in words if w[0] in first] + [w for w in words if w[0] not in first]
        for key, p, data, line in words:
            self.line = line
            word = key
            what = WORDS.get(word, "")
            if word == "INCLUDE":
                name = p.get("INPUT", "")
                q = self.path.parent / name
                if depth > 3 or not name or Path(name).name != name or not q.is_file():
                    raise self.error(f"*INCLUDE of {name!r}: only files beside this one are followed")
                self.say("INCLUDE", "supported")
                self.run(q.read_text(encoding="utf-8", errors="replace"), depth + 1)
            elif word in ("PART", "END PART", "ASSEMBLY", "END ASSEMBLY", "INSTANCE", "END INSTANCE"):
                self._flat_parts(word, p, data)
            elif word in table:
                try:
                    table[word](p, data)
                except (IndexError, KeyError) as e:
                    raise self.error(f"*{word} is not complete ({e})") from None
                except ValueError as e:
                    if isinstance(e, InputFileError):
                        raise
                    raise self.error(f"*{word}: {e}") from None
            elif what == "output":
                self.say(word, "supported", "asks for results; no part of the model")
            elif what == "kept":
                if self.material is not None and word != "PHYSICAL CONSTANTS":
                    self.material.beyond[word] = [_params(p), *data]
                self.say(word, "supported", "kept; no mechanical step uses it")
            elif what == "solver":
                self.say(word, "supported", "settings of the other program")
            elif what == "law":
                if self.material is not None:
                    self.material.beyond[word] = [_params(p), *data]
                self.say(word, "unsupported", "kept with the material; this package calculates the elastic part only")
            elif what == "contact":
                self.contact_word(word, p, data)
            elif what == "step":
                if self.step is not None:
                    self.step.kind, self.step.settings[word] = "other", [_params(p), *data]
                self.say(word, "unsupported", "a kind of step that is not calculated here")
            elif what == "known":
                self.say(word, "unsupported", "not read")
            else:
                self.say(word, "unknown", "a word that this reader does not know")

    def finish(self) -> EngineeringModel:
        if not self.ids:
            raise InputFileError(f"{self.path.name}: no *NODE")
        if self.step is not None and (self.step.kind != "other" or self.step.settings):
            raise self.error("the last step has no *END STEP")
        m = self.m
        ids, X = np.concatenate(self.ids), np.concatenate(self.X)
        _, last = np.unique(ids[::-1],
                            return_index=True)                     # a node that is given again takes the last place
        keep = np.sort(len(ids) - 1 - last)
        m.nodes, m.blocks = Nodes(ids[keep], X[keep]), self.blocks
        m.node_sets = {self.label[k]: self._there("NSET", np.unique(np.concatenate(v)), m.nodes.ids)
                       for k, v in self.sets["NSET"].items()}
        every = np.concatenate([b.ids for b in self.blocks]) if self.blocks else np.zeros(0, np.int64)
        out = np.array(sorted(self.left_out), np.int64)
        m.element_sets = {self.label[k]: self._there("ELSET", np.setdiff1d(np.concatenate(v), out), every)
                          for k, v in self.sets["ELSET"].items()}
        m.node_axes = {}
        done: dict[int, str] = {}
        for name, nodes in self.transforms:                                                            # the last counts
            done.update(dict.fromkeys(nodes.tolist(), name))
        for name, _ in self.transforms:
            on = np.array([n for n, v in done.items() if v == name], np.int64)
            if len(on):
                m.node_axes[name] = np.sort(on)
        for name in [n for n, _ in self.transforms if n not in m.node_axes]:
            m.axes.pop(name)
        has = {i for s in m.sections for i in m.element_sets.get(s.elements, np.zeros(0)).tolist()}
        bare = [e for e in every.tolist() if e not in has]
        if bare:
            m.element_sets["elements without a section"] = np.array(bare)
            m.sections.append(Section("none", "elements without a section"))
            self.said.add("elements without a section", "supported" if all(
                ELEMENTS[self.kind_of[e]][1] == "none" for e in bare) else "approximate", "they are left out", None,
                len(bare))
        m.source = {"file": self.path.name, "program": self.said.program, "sha256": file_digest(self.path)}
        if not m.units.known:
            self.said.add("units", "decision",
                          "the file does not say them; pass units=Units('mm', 'N', 't', 's', 'K') or "
                                               "others")
        return m


def _around(a: Sequence[float], b: Sequence[float]) -> Axes:
    """A cylindrical system about the line from a to b."""
    p, q = np.asarray(a, float), np.asarray(b, float)
    z = (q - p) / np.linalg.norm(q - p)
    x = np.eye(3)[int(np.abs(z).argmin())]
    x = x - (x @ z) * z
    return Axes("cylindrical", p, x / np.linalg.norm(x), z)


def _params(p: dict[str, str]) -> str:
    return ", ".join(k if not v else f"{k}={v}" for k, v in p.items())


def _nodes_on_side(kind: str, side: int, role: str) -> list[int]:
    """Local nodes on a side."""
    from toporlogy.fem.mesh.cells import faces
    if role == "solid":
        return list(faces(kind)[side][1])
    n = cell_kind(kind).n_vertices
    if role in ("shell", "membrane") and side < 2:
        return list(range(cell_kind(kind).n_nodes))
    e = side - 2
    return [e, (e + 1) % n] + ([n + e] if cell_kind(kind).degree == 2 else [])


def read_inp(path: str | Path, units: Units | None = None) -> tuple[EngineeringModel, Compatibility]:
    """The model of an input file and the report on what was understood. ``units``: those of its numbers, which the file
    does not say."""
    p = Path(path)
    r = _Reader(p, units)
    r.run(p.read_text(encoding="utf-8", errors="replace"))
    return r.finish(), r.said


# ------------------------------------------------------------------------------------------------ writing
def _f(v: float) -> str:
    """Shortest text of at most 20 characters, which is what CalculiX reads."""
    t = repr(float(v))
    if len(t) <= 20:
        return t
    for n in range(16, 5, -1):
        t = f"{float(v):.{n}g}"
        if len(t) <= 20:
            return t
    return f"{float(v):.12e}"


def _rows(words: Iterable[Any], n: int) -> list[str]:
    w = [str(v) for v in words]
    return [", ".join(w[i:i + n]) for i in range(0, len(w), n)]


_LOAD_WORDS = {"force": "CLOAD", "temperature": "TEMPERATURE", "pressure": "DLOAD", "traction": "DLOAD",
               "gravity": "DLOAD",
               "spin": "DLOAD"}


def _said(held: Sequence[Held]) -> list[Any]:
    """Conditions as plain data, to be compared."""
    return [[h.nodes.tolist(), h.components.tolist(), h.values.tolist(), h.history] for h in held]


def _set_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


class _Writer:
    def __init__(self, m: EngineeringModel, dialect: str) -> None:
        if dialect not in ("calculix", "abaqus"):
            raise ValueError(f"dialect: calculix or abaqus, got {dialect!r}")
        self.m, self.dialect = m, dialect
        self.out: list[str] = []
        self.before = 0
        self.said = Compatibility(m.source.get("file", ""), f"written for {dialect}")
        self.names: dict[str, str] = {}
        self.kind = {int(e): b for b in m.blocks for e in b.ids.tolist()}
        self.role = m.section_kinds()

    def name(self, text: str) -> str:
        if text not in self.names:
            n, base, i = _set_name(text), _set_name(text), 2
            while n.upper() in {v.upper() for v in self.names.values()}:
                n, i = f"{base}_{i}", i + 1
            self.names[text] = n
        return self.names[text]

    def add(self, *lines: str) -> None:
        self.out += lines

    def ids(self, word: str, name: str, ids: np.ndarray) -> None:
        self.add(f"*{word}, {word}={self.name(name)}", *_rows(ids.tolist(), 12))

    def mesh(self) -> None:
        m = self.m
        self.add("*NODE", *(f"{i}, {_f(x)}, {_f(y)}, {_f(z)}" for i, (x, y, z) in
                            zip(m.nodes.ids.tolist(), m.nodes.points.tolist(), strict=True)))
        for b in m.blocks:
            roles = [self.role.get(int(e), "none") for e in b.ids.tolist()]
            for role in dict.fromkeys(roles):
                on = np.array([r == role for r in roles])
                asked = b.asked if b.asked in ELEMENTS and ELEMENTS[b.asked][0] == b.kind else \
                    WRITTEN.get((role, b.kind), "")
                if role == "beam" and b.kind == "L3" and self.dialect == "calculix" and any(
                        self.section(int(e)).shape in ("tube", "box") for e in b.ids[on][:1]):
                    asked = "B32R"                                              # the only one that has these sections
                if role == "spring" and b.kind == "L2" and not b.asked:
                    asked = "SPRING2" if "component" in self.section(int(b.ids[on][0])).values else "SPRINGA"
                if not asked or (self.dialect == "calculix" and b.kind[0] == "P"):
                    self.said.add(f"{role} of {b.kind}", "unsupported", f"no such element in {self.dialect}", None,
                                  int(on.sum()))
                    continue
                c = b.nodes[on]
                c = c[:, _ORDER[b.kind]] if b.kind in _ORDER else c
                self.add(f"*ELEMENT, TYPE={asked}")
                for e, row in zip(b.ids[on].tolist(), c.tolist(), strict=True):
                    text = _rows([e, *row], 15)
                    self.add(*(t + "," for t in text[:-1]), text[-1])
        for n, v in m.node_sets.items():
            if len(v):
                self.ids("NSET", n, v)
        for n, v in m.element_sets.items():
            if len(v):
                self.ids("ELSET", n, v)
        for n, s in m.surfaces.items():
            if len(s.nodes):
                self.add(f"*SURFACE, NAME={self.name(n)}, TYPE=NODE", *(f"{i}," for i in s.nodes.tolist()))
            else:
                self.add(f"*SURFACE, NAME={self.name(n)}, TYPE=ELEMENT", *(
                    f"{e}, {self.side(e, f, 'S')}" for e, f in zip(s.elements.tolist(), s.sides.tolist(), strict=True)))

    def section(self, e: int) -> Section:
        return next(s for s in self.m.sections if e in self.m.element_sets[s.elements])

    def side(self, e: int, f: int, letter: str) -> str:
        role, kind = self.role.get(e, "none"), self.kind[e].kind
        if role == "solid":
            return f"{letter}{_SIDE[cell_kind(kind).cell].index(f) + 1}"
        if role in ("shell", "membrane"):
            return ("SPOS" if f == 0 else "SNEG" if f == 1 else f"S{f + 1}") if letter == "S" else f"EDNOR{f - 1}"
        return f"{letter}{f - 1}"

    def materials(self) -> None:
        for n, q in self.m.materials.items():
            self.add(f"*MATERIAL, NAME={self.name(n)}")
            v = q.values
            if q.kind == "isotropic":
                rows = q.tables.get("elastic", np.array([[np.nan, v["E"], v["nu"]]]))
                self.add("*ELASTIC", *(", ".join(_f(x) for x in ((E, nu) if np.isnan(T) else (E, nu, T)))
                                       for T, E, nu in rows))
            elif q.kind == "orthotropic":
                w = [_f(v[k]) for k in ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13", "G23")]
                self.add("*ELASTIC, TYPE=ENGINEERING CONSTANTS", ", ".join(w[:8]) + ",", w[8])
            elif q.kind == "anisotropic":
                D = q.matrix[np.ix_(_VOIGT, _VOIGT)]
                w = [_f(D[r, c]) for r, c in _UPPER]
                self.add("*ELASTIC, TYPE=ANISO", ", ".join(w[:8]) + ",", ", ".join(w[8:16]) + ",", ", ".join(w[16:]))
            elif q.kind == "lamina":
                if self.dialect != "abaqus":
                    self.said.add("lamina", "approximate",
                                  "written in space with E3 = E2, nu13 = nu12 and nu23 from G23")
                w = [_f(v[k]) for k in ("E1", "E2", "nu12", "G12", "G13", "G23")]
                if self.dialect == "abaqus":
                    self.add("*ELASTIC, TYPE=LAMINA", ", ".join(w))
                else:
                    nu23 = min(max(v["E2"] / (2.0 * v["G23"]) - 1.0, 0.0), 0.45)
                    self.add("*ELASTIC, TYPE=ENGINEERING CONSTANTS", ", ".join(
                        [w[0], w[1], w[1], w[2], w[2], _f(nu23), w[3], w[4]]) + ",", w[5])
            if q.density:
                self.add("*DENSITY", _f(q.density))
            if len(q.expansion):
                same = np.ptp(q.expansion) == 0.0
                rows = q.tables.get("expansion", np.concatenate([[np.nan], q.expansion])[None])
                self.add(f"*EXPANSION, ZERO={_f(q.reference)}" + ("" if same else ", TYPE=ORTHO"), *(
                    ", ".join(_f(x) for x in [*(r[1:2] if same else r[1:]), *([] if np.isnan(r[0]) else [r[0]])])
                    for r in rows))
            for word, lines in q.beyond.items():
                self.add(f"*{word}" + (f", {lines[0]}" if lines and lines[0] else ""), *lines[1:])

    def axes(self) -> None:
        used = {s.axes for s in self.m.sections if s.axes}
        for n in used:
            a = self.m.axes[n]
            o, y = a.origin, np.cross(a.z, a.x)
            if a.kind == "cylindrical":
                self.add(f"*ORIENTATION, NAME={self.name(n)}, SYSTEM=CYLINDRICAL", ", ".join(_f(v)
                                                                                             for v in (*o, *(o + a.z))))
            else:
                self.add(f"*ORIENTATION, NAME={self.name(n)}", ", ".join(_f(v) for v in (*a.x, *y)))
            if a.angle:
                self.add(f"{a.about + 1}, {_f(a.angle)}")
        for i, (n, nodes) in enumerate(self.m.node_axes.items()):
            a = self.m.axes[n]
            self.ids("NSET", f"nodes of system {i + 1}", nodes)
            v = (*a.origin, *(a.origin + a.z)) if a.kind == "cylindrical" else (*a.x, *np.cross(a.z, a.x))
            kind = "C" if a.kind == "cylindrical" else "R"
            self.add(f"*TRANSFORM, NSET={self.name(f'nodes of system {i + 1}')}, TYPE={kind}", ", ".join(_f(x)
                                                                                                         for x in v))

    def sections(self) -> None:
        for s in self.m.sections:
            head = f", ELSET={self.name(s.elements)}"
            mat = f", MATERIAL={self.name(s.material)}" if s.material else ""
            axes = f", ORIENTATION={self.name(s.axes)}" if s.axes else ""
            v = s.values
            if s.kind == "none" or not len(self.m.element_sets[s.elements]):
                continue
            if s.kind == "solid":
                self.add(f"*SOLID SECTION{head}{mat}{axes}")
            elif s.kind in ("plane stress", "plane strain", "axisymmetric"):
                self.add(f"*SOLID SECTION{head}{mat}{axes}", *([_f(s.thickness)] if s.thickness else []))
            elif s.kind == "bar":
                self.add(f"*SOLID SECTION{head}{mat}", _f(v["A"]))
            elif s.kind == "membrane":
                self.add(f"*MEMBRANE SECTION{head}{mat}", _f(s.thickness))
            elif s.kind == "shell":
                t = s.thickness or sum(y.thickness for y in s.layers)
                off = f", OFFSET={_f(-s.offset / t)}" if s.offset else ""
                if s.layers:
                    self.add(f"*SHELL SECTION{head}, COMPOSITE{axes}{off}", *self.layers(s))
                else:
                    self.add(f"*SHELL SECTION{head}{mat}{axes}{off}", _f(s.thickness))
            elif s.kind == "beam":
                self.beam(s, head, mat)
            elif s.kind == "spring":
                c = v.get("component")
                first = "" if c is None else f"{int(c) + 1}" + (f", {int(v.get('other', c)) + 1}")
                self.add(f"*SPRING{head}", first, _f(v["k"]))
            elif s.kind == "mass":
                if set(v) - {"m"}:
                    self.said.add("mass", "approximate", "its moments of inertia are left out")
                self.add(f"*MASS{head}", _f(v["m"]))

    def layers(self, s: Section) -> list[str]:
        out = []
        for y in s.layers:
            turn = ""
            if y.angle:
                if self.dialect == "abaqus":
                    turn = _f(y.angle)
                else:
                    a = self.m.axes.get(s.axes, Axes())
                    n = f"{s.axes or 'global'} turned by {y.angle:g}"
                    if n not in self.names:
                        self.said.add("layers with angles", "approximate",
                                      "as coordinate systems turned about the third axis")
                        i = 2
                        text = [f"*ORIENTATION, NAME={self.name(n)}", ", ".join(_f(x) for x in (*a.x, *np.cross(a.z,
                                                                                                                a.x))),
                                f"{i + 1}, {_f(y.angle)}"]
                        self.out[self.before:self.before] = text
                    turn = self.name(n)
            out.append(f"{_f(y.thickness)}, , {self.name(y.material)}" + (f", {turn}" if turn else ""))
        return out

    def beam(self, s: Section, head: str, mat: str) -> None:
        v = s.values
        dims: tuple[float, ...]
        up = ", ".join(_f(x) for x in (s.up if len(s.up) else (0.0, 0.0, -1.0)))
        if s.shape == "rectangle":
            kind, dims = "RECT", (v["h"], v["b"])
        elif s.shape == "rod":
            kind, dims = "CIRC", (v["d"], v["d"]) if self.dialect == "calculix" else (0.5 * v["d"],)
        elif s.shape == "tube":
            kind, dims = "PIPE", (0.5 * v["d"], v["t"])
        elif s.shape == "box":
            kind, dims = "BOX", (v["h"], v["b"], v["t"], v["t"], v["t"], v["t"])
        elif self.dialect == "abaqus":
            kind, dims = "GENERAL", (v["A"], v["Iy"], v.get("Iyz", 0.0), v["Iz"], v.get("J", 0.0))
        else:
            self.said.add("beam", "unsupported", f"CalculiX takes no section by its numbers ({s.elements})")
            return
        self.add(f"*BEAM SECTION{head}{mat}, SECTION={kind}", ", ".join(_f(x) for x in dims), up)

    def constraints(self) -> None:
        for e in self.m.equations:
            if e.value:
                self.said.add("equation", "unsupported", "with a right-hand side")
            terms = [f"{n}, {c + 1}, {_f(f)}" for n, c, f in zip(e.nodes.tolist(), e.components.tolist(),
                                                             e.factors.tolist(),
                                                             strict=True)]
            self.add("*EQUATION", str(len(terms)), *(", ".join(terms[i:i + 4]) for i in range(0, len(terms), 4)))
        for i, r in enumerate(self.m.rigid):
            n = f"followers {i + 1}"
            self.ids("NSET", n, r.nodes)
            if r.kind == "mean":
                self.mean(r)
            elif tuple(r.components) in ((0, 1, 2), (0, 1, 2, 3, 4, 5)):
                self.add(f"*RIGID BODY, NSET={self.name(n)}, REF NODE={r.lead}" + (f", ROT NODE={r.turning}"
                                                                                   if r.turning
                                                                                 else ""))
            else:
                self.add(f"*KINEMATIC COUPLING, REF NODE={r.lead}", *(f"{self.name(n)}, {c + 1}, {c + 1}" for c in
                                                                      r.components))
        for i, t in enumerate(self.m.ties):
            reach = f", POSITION TOLERANCE={_f(t.reach)}" if t.reach >= 0 else ""
            self.add(f"*TIE, NAME=tie{i + 1}{reach}", f"{self.name(t.slave)}, {self.name(t.master)}")
        done: set[str] = set()
        for pair in self.m.contacts:
            for word, lines in pair.law.items():
                if word != "CONTACT PAIR" and word + lines[0] not in done:
                    done.add(word + lines[0])
                    self.add(f"*{word}" + (f", {lines[0]}" if lines[0] else ""), *lines[1:])
            self.add(f"*CONTACT PAIR, {pair.law.get('CONTACT PAIR', [''])[0]}",
                     f"{self.name(pair.slave)}, {self.name(pair.master)}")

    def mean(self, r: Rigid) -> None:
        """A mean motion as equations: neither program takes any weights and any nodes for it."""
        X, m = self.m.nodes.points, self.m
        rows = m.rows(r.nodes)
        move, spin = r.mean(X[rows], X[m.rows([r.lead])[0]])
        used = {(int(n), int(c)) for s in m.steps for h in s.held for n, c in zip(h.nodes, h.components, strict=True)}
        used |= {(int(n), int(c)) for s in m.steps for w in s.loads if w.kind == "force" for n, v in zip(
            w.nodes, w.values, strict=True) for c in np.flatnonzero(v)}
        used |= {(int(n), int(c)) for e in m.equations for n, c in zip(e.nodes, e.components, strict=True)}
        for c in r.components:
            own = (r.lead, c + 1)
            if c > 2 and not r.turning and (r.lead, c) not in used:
                self.said.add("mean motion", "approximate",
                              f"the rotation of node {r.lead}, on which nothing depends, is "
                                                            "not written")
                continue
            if c > 2 and r.turning:
                own = (r.turning, c - 2)
            v = (move if c < 3 else spin)[:, c % 3]
            t = [f"{own[0]}, {own[1]}, 1."] + [f"{n}, {j + 1}, {_f(-v[i, j])}" for i, n in enumerate(r.nodes.tolist())
                                              for j in range(3) if abs(v[i, j]) > 1e-14]
            self.add("*EQUATION", str(len(t)), *(", ".join(t[i:i + 4]) for i in range(0, len(t), 4)))

    def held(self, s: Step, op: str) -> None:
        for h in s.held:
            self.add(f"*BOUNDARY{op}" + (f", AMPLITUDE={self.name(h.history)}" if h.history else ""), *(
                f"{n}, {c + 1}, {c + 1}, {_f(v)}" for n, c, v in zip(h.nodes.tolist(), h.components.tolist(),
                                                                     h.values.tolist(), strict=True)))

    def steps(self) -> None:
        for n, h in self.m.histories.items():
            self.add(f"*AMPLITUDE, NAME={self.name(n)}", *(f"{_f(t)}, {_f(a)}" for t, a in h))
        if self.m.warmth:
            self.add("*INITIAL CONDITIONS, TYPE=TEMPERATURE")
            for w in self.m.warmth:
                self.add(*(f"{k}, {_f(v)}" for k, v in zip(w.nodes.tolist(), w.values.tolist(), strict=True)))
        if self.m.steps:                                     # those of the first step hold until another step says else
            self.held(self.m.steps[0], "")
        for i, s in enumerate(self.m.steps):
            self.add("*STEP" + (", NLGEOM" if s.large else "") + (", PERTURBATION" if s.after else ""))
            if s.kind == "static":
                self.add("*STATIC", f"{_f(s.time)}, {_f(s.time)}")
            elif s.kind == "modes":
                limits = f", {_f(s.lowest)}" + (f", {_f(s.highest)}" if s.highest
                                                else "") if s.lowest or s.highest else ""
                self.add("*FREQUENCY", f"{s.count}{limits}")
            elif s.kind == "buckling":
                self.add("*BUCKLE", str(s.count))
            else:
                self.said.add(s.name or "step", "unsupported", "a kind of step that is written back as it was read")
                for word, lines in s.settings.items():
                    self.add(f"*{word}" + (f", {lines[0]}" if lines and lines[0] else ""), *lines[1:])
            if i and _said(s.held) != _said(self.m.steps[i - 1].held):
                self.held(s, ", OP=NEW")
            before = {_LOAD_WORDS[w.kind] for w in self.m.steps[i - 1].loads} if i else set()
            for word in sorted(before - {_LOAD_WORDS[w.kind] for w in s.loads}):
                self.add(f"*{word}, OP=NEW")                                        # what acted before and does not now
            for w in s.loads:
                self.load(w)
            self.add("*NODE FILE", "U", "*END STEP")

    def load(self, w: Load) -> None:
        amp = f", AMPLITUDE={self.name(w.history)}" if w.history else ""
        if w.kind == "force":
            r, c = np.nonzero(w.values)
            if len(r):
                self.add(f"*CLOAD, OP=NEW{amp}", *(f"{w.nodes[i]}, {j + 1}, {_f(w.values[i, j])}" for i, j in
                                                   zip(r.tolist(), c.tolist(), strict=True)))
        elif w.kind == "temperature":
            self.add(f"*TEMPERATURE, OP=NEW{amp}", *(f"{n}, {_f(v)}" for n, v in zip(w.nodes.tolist(),
                                                                                     w.values.tolist(),
                                                                                    strict=True)))
        elif w.kind in ("gravity", "spin"):
            on = w.elements if len(w.elements) else np.concatenate([b.ids for b in self.m.blocks])
            n = f"loaded {len(self.names)}"
            self.out[self.before:self.before] = [f"*ELSET, ELSET={self.name(n)}", *_rows(on.tolist(), 12)]
            if w.kind == "gravity":
                g = float(np.linalg.norm(w.values[0]))
                v = [f"{self.name(n)}, GRAV, {_f(g)}, " + ", ".join(_f(x) for x in w.values[0] / g)] if g else []
            else:
                v = [f"{self.name(n)}, CENTRIF, " + ", ".join(_f(x) for x in w.values[0])]
            if v:
                self.add(f"*DLOAD, OP=NEW{amp}", *v)
        elif w.kind == "pressure":
            rows = []
            for e, f, v in zip(w.elements.tolist(), w.sides.tolist(), w.values.tolist(), strict=True):
                if self.role.get(e) in ("shell", "membrane"):
                    rows.append(f"{e}, P, {_f(v if f == 1 else -v)}")
                else:
                    rows.append(f"{e}, {self.side(e, f, 'P')}, {_f(v)}")
            self.add(f"*DLOAD, OP=NEW{amp}", *rows)
        else:
            self.traction(w, amp)

    def traction(self, w: Load, amp: str) -> None:
        """Across the edges of shells as such, everything else is said."""
        own = {int(i): k for k, i in enumerate(self.m.nodes.ids)}
        rows = []
        for e, f, t in zip(w.elements.tolist(), w.sides.tolist(), w.values, strict=True):
            b = self.kind[e]
            if self.role.get(e) != "shell" or f < 2:
                self.said.add("traction", "unsupported", f"on a side of a {self.role.get(e)}")
                continue
            X = self.m.nodes.points[[own[int(k)] for k in b.nodes[list(b.ids).index(e)]]]
            nv, j = cell_kind(b.kind).n_vertices, f - 2
            out = np.cross(X[(j + 1) % nv] - X[j], np.cross(X[1] - X[0], X[nv - 1] - X[0]))
            out /= np.linalg.norm(out)
            q = float(t @ out)
            if np.linalg.norm(t - q * out) > 1e-9 * np.linalg.norm(t):
                self.said.add("traction", "unsupported", "along the edge of a shell or across its plane")
            rows.append(f"{e}, EDNOR{j + 1}, {_f(-q)}")
        if rows:
            self.add(f"*DLOAD, OP=NEW{amp}", *rows)

    def text(self) -> str:
        self.add("*HEADING", (self.m.name or "model").replace("\n", " ")[:80])
        self.mesh()
        self.materials()
        self.axes()
        self.before = len(self.out)
        self.sections()
        self.constraints()
        self.steps()
        return "\n".join(self.out) + "\n"


def write_inp(path: str | Path, m: EngineeringModel, dialect: str = "calculix") -> Compatibility:
    """Write the model as an input file; the report says what the other program does not take. ``dialect``: calculix
    (numbers of at most 20 characters, its own names of elements and sections) or abaqus."""
    w = _Writer(m.require(), dialect)
    Path(path).write_text(w.text(), encoding="utf-8", newline="\n")
    if not w.said.findings:
        w.said.add("model", "supported")
    return w.said
