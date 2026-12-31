"""A model of another program as a structure of this library (``docs/foundations/prereg/GP_G9b_input_files.md``).

    s = structure_of(model, said, step=0)              # a LinearStructure over all nodes of the file
    a = solve_step(model, said, step=0)                # displacements, forces of the supports, frequencies, stresses

All elements are put into one system over the nodes of the file with their displacements and, where shells, beams,
springs or rigid bodies have them, their rotations. The parts are those of this library: solids
:class:`~toporlogy.fem.mesh.blocks.BlockModel`, plane parts :class:`~toporlogy.fem.mesh.blocks.FlatModel`, shells
:class:`~toporlogy.fem.laminated_shell.LaminatedShell` and :class:`~toporlogy.fem.shell_triangles.TriangleShell`, beams
and bars :class:`~toporlogy.fem.frame.Frame`. Everything between nodes is a linear equation that is eliminated.

What the model says and this package cannot do, or what only the user can decide, stops it: :class:`NotTakenIn` lists
the findings, and ``accept`` names those with which the user goes on. The solution is linear; the loads are those at the
end of the step.

* ``like``: "calculix" takes its points of integration, so that solids are the same formulation down to the numbers, and
  ties nodes to faces as it does. Without it ties hold in the mean over both meshes where that is possible. "nastran"
  puts the mass of the elements on their nodes, as that program does unless PARAM, COUPMASS is given: no inertia of
  rotation, but that of a CBEAM about its own axis, half at each end.
* Shells of eight nodes are cut into four of four nodes, with one more node in the middle; those of six nodes keep their
  quadratic field in the plane of the wall. Beams with three nodes become two straight ones. They converge to the same
  shells and beams as the elements of the other program and are not equal to them on a given mesh.
* Rotations about the normal of a shell, and those of a node that has solids only, are no unknowns of the other
  programs in the same sense; conditions on rotations that do not exist here are left out, and :attr:`StepAnswer.notes`
  counts them.
"""
from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.digest import digest
from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.exchange.abaqus import WRITTEN
from toporlogy.exchange.compatibility import Compatibility, WordFinding
from toporlogy.exchange.model import Axes, EngineeringModel, LoadData, Material, SectionData, Step
from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.frame import Frame
from toporlogy.fem.frame import Section
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.blocks import BlockMesh, BlockModel, FlatModel
from toporlogy.fem.mesh.cells import cell_kind, faces
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.mortar import mortar_weights, nearest_on_facets
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.shell import ShellMesh
from toporlogy.fem.shell_triangles import SixNodeShell, TriangleShell, smooth_directors
from toporlogy.fem.structure import ShellStructure, StaticSolution, Unknowns, static_solution

__all__ = ["StepAnswer", "NotTakenIn", "ShapeOfNodes", "solve_step", "rules_of", "structure_of"]

_STOP = ("unknown", "unsupported", "decision")
_SHELLS = ("ShellStructure", "TriangleShell", "SixNodeShell")


class NotTakenIn(ValueError):
    """The model has parts that this package does not calculate; ``findings`` lists them."""

    def __init__(self, findings: Sequence[WordFinding]) -> None:
        self.findings = tuple(findings)
        super().__init__("not calculated: " + "; ".join(map(str, findings[:6])) + (
            f"; and {len(findings) - 6} more" if len(findings) > 6 else "")
            + ". Name the words in `accept` to go on without them")


def _stops(said: Compatibility | None, accept: Iterable[str]) -> list[WordFinding]:
    ok = {a.upper().lstrip("*") for a in accept}
    out = []
    for f in said.of(*_STOP) if said is not None else ():
        word = f.word.upper().lstrip("*")
        if word == "UNITS" or word in ok or word.split(",")[0] in ok or word.split(" ")[0] in ok:
            continue
        out.append(f)
    return out


def rules_of(program: str) -> dict[str, QuadratureRule]:
    """{name of an element: its points of integration} where they are not the usual ones here."""
    if program != "calculix":
        return {}
    g2, g3 = rule("line", 3), rule("line", 5)
    three, one = rule("tri", 2), rule("tri", 1)

    def prism(t: QuadratureRule, g: QuadratureRule, name: str) -> QuadratureRule:
        e = cell_kind("W6").nodes[:, 2]
        lo, hi = float(e.min()), float(e.max())
        z = lo + (hi - lo) * (g.points[:, 0] - _ends(g)[0]) / (_ends(g)[1] - _ends(g)[0])
        w = g.weights * (hi - lo) / g.weights.sum()
        P = np.concatenate([np.column_stack([t.points, np.full(len(t.points), v)]) for v in z])
        return QuadratureRule("wedge", P, np.concatenate([t.weights * v for v in w]), 1, name)

    def _ends(g: QuadratureRule) -> tuple[float, float]:
        e = cell_kind("L2").nodes[:, 0]
        return float(e.min()), float(e.max())
    return {"C3D10": rule("tet", 2), "C3D10T": rule("tet", 2), "C3D4": rule("tet", 1), "C3D20R": rule("hex", 3),
            "C3D20RT": rule("hex", 3), "C3D20": rule("hex", 5), "C3D6": prism(one, g2, "prism, 1 x 2 points"),
            "C3D15": prism(three, g3, "prism, 3 x 3 points"),
            **{f"{p}8R": rule("quad", 3) for p in ("CPS", "CPE", "CAX")},
            **{f"{p}8": rule("quad", 5) for p in ("CPS", "CPE", "CAX")},
            **{f"{p}6": three for p in ("CPS", "CPE", "CAX")}, **{f"{p}3": one for p in ("CPS", "CPE", "CAX")}}


@dataclass
class ShapeOfNodes:
    """Displacements ``u`` (n, 3) and rotations ``turn`` (n, 3) of the nodes ``ids``."""

    ids: np.ndarray
    u: np.ndarray
    turn: np.ndarray

    def at(self, ids: Any) -> np.ndarray:
        """(m, 6) of some nodes."""
        order = np.argsort(self.ids)
        i = order[np.searchsorted(self.ids[order], np.asarray(ids, np.int64))]
        return np.concatenate([self.u[i], self.turn[i]], axis=1)


@dataclass
class StepAnswer:
    """``shape``: displacements of a static step; ``held``: force and moment of all supports about the origin;
    ``frequencies`` (Hz) or ``factors`` of buckling with ``modes``; ``stress``: {number of a solid element: (6,)} at its
    middle; ``energy`` ½ uᵀ K u; ``notes``: what was left out."""

    step: str
    kind: str
    shape: ShapeOfNodes | None = None
    held: tuple[np.ndarray, np.ndarray] | None = None
    reactions: ShapeOfNodes | None = None
    frequencies: np.ndarray = field(default_factory=lambda: np.zeros(0))
    factors: np.ndarray = field(default_factory=lambda: np.zeros(0))
    modes: list[ShapeOfNodes] = field(default_factory=list)
    stress: dict[int, np.ndarray] = field(default_factory=dict)
    energy: float = 0.0
    unknowns: int = 0
    notes: tuple[str, ...] = ()


def _elastic(m: Material, plane: bool = False) -> Elastic:
    alpha: Any = tuple(m.expansion.tolist()) if len(m.expansion) else 0.0
    if m.kind == "isotropic":
        return Elastic(m.values["E"], m.values["nu"], m.density, alpha)
    if plane:
        D = m.stiffness()
        S = np.linalg.inv(D)
        return Elastic(rho=m.density, D=np.linalg.inv(S[np.ix_([0, 1, 5], [0, 1, 5])]))
    return Elastic(rho=m.density, alpha=alpha, D=m.stiffness())


def _ply(m: Material) -> ElasticTensor:
    v = m.values
    if m.kind == "isotropic":
        return ElasticTensor.isotropic(v["E"], v["nu"])
    if m.kind == "lamina":
        E3, nu23 = v["E2"], min(max(v["E2"] / (2.0 * v["G23"]) - 1.0, 0.0), 0.45)
        return ElasticTensor.orthotropic(v["E1"], v["E2"], E3, v["G12"], v["G13"], v["G23"], v["nu12"], v["nu12"], nu23)
    if m.kind == "orthotropic":
        return ElasticTensor.orthotropic(*(v[k] for k in ("E1", "E2", "E3", "G12", "G13", "G23", "nu12", "nu13",
                                                          "nu23")))
    raise NotTakenIn([WordFinding("shell", "unsupported", f"of a {m.kind} material")])


def _beam(s: SectionData) -> Section:
    v = s.values
    if s.shape == "rectangle":
        return Section.rectangle(v["b"], v["h"])
    if s.shape in ("tube", "rod"):
        return Section.tube(v["d"], v.get("t") or None)
    if s.shape == "box":
        return Section.box(v["b"], v["h"], v["t"])
    return Section(v["A"], v.get("Iz", 0.0), v.get("Iy", 0.0), v.get("J", 0.0), v.get("Iyz", 0.0),
                       v.get("ky") or 5.0 / 6.0, v.get("kz") or 5.0 / 6.0)


class _Whole:
    """The assembled model: a :class:`~toporlogy.fem.structure.LinearStructure`, six numbers per node, of which those
    count that some part has."""

    kind = "spd"

    def __init__(self, m: EngineeringModel, step: Step, like: str, folded: bool = False) -> None:
        self.m, self.step, self.like, self.folded = m, step, like, folded
        self.X = [m.nodes.points]
        self.n_nodes = len(m.nodes.ids)
        self.K: list[sp.spmatrix] = []
        self.M: list[sp.spmatrix] = []
        self.used: list[np.ndarray] = []
        self.notes: list[str] = []
        self.row = {int(k): i for i, k in enumerate(m.nodes.ids)}
        self.grounded = False
        self.added: sp.csr_matrix | None = None                           # stiffness by stresses that are there already
        self.F: np.ndarray = np.zeros(0)
        self.solids: BlockModel | None = None
        self.solid_ids: dict[str, np.ndarray] = {}
        self.where: dict[int, tuple[str, str, int]] = {}               # element -> what it is in, kind of cell, row
        self.shells: dict[str, Any] = {}
        self.pieces: dict[int, tuple[str,
                                     np.ndarray]] = {}                       # shell element -> kind, rows of pieces
        self.change: dict[str, np.ndarray] | None = None
        self.warm = self._temperatures()
        self.elements = {int(e): (b, i) for b in m.blocks for i, e in enumerate(b.ids.tolist())}
        self.sections = {int(e): s for s in m.sections for e in m.element_sets[s.elements].tolist()}
        self._parts: list[tuple[str, Any, Any]] = []
        self.turning: list[tuple[int, np.ndarray]] = []        # row of a node, inertia (3, 3) of a CBEAM about its axis
        self.masses: list[tuple[int, int,
                                float]] = []                                   # element, row of its node, mass
        self._build()

    # ------------------------------------------------------------------------------------------ temperature
    def _temperatures(self) -> tuple[np.ndarray, np.ndarray] | None:
        """(at the beginning, now) at every node, if the model has any."""
        w = [q for q in self.step.loads if q.kind == "temperature"]
        if not w and not self.m.warmth:
            return None
        start = np.zeros(self.n_nodes)
        for q in self.m.warmth:
            start[self.m.rows(q.nodes)] = q.values
        now = start.copy()
        for q in w:
            now[self.m.rows(q.nodes)] = self._factor(q.history) * q.values
        return start, now

    def material(self, name: str, elements: np.ndarray) -> Material:
        """The material of some elements at their temperature. One whose values change with the temperature is taken
        where it is even."""
        q = self.m.materials[name]
        if not q.tables:
            return q
        T = np.zeros(1)
        if self.warm is not None:
            T = self.warm[1][np.concatenate([self.m.rows(b.nodes[np.isin(b.ids, elements)]).ravel()
                                             for b in self.m.blocks])]
        if np.ptp(T) > 1e-9 * max(float(np.abs(T).max()), 1.0):
            raise NotTakenIn([WordFinding("table over temperature", "unsupported",
                                      f"{name} is not equally warm everywhere")])
        return q.at(float(T.mean()))

    # ------------------------------------------------------------------------------------------ the parts
    def _by_kind(self, kinds: Sequence[str]) -> list[tuple[SectionData, dict[str, tuple[np.ndarray, np.ndarray, str]]]]:
        """[(section, {name of element: (numbers, rows of nodes, kind of cell)})]."""
        out = []
        for s in self.m.sections:
            if s.kind not in kinds:
                continue
            ids = self.m.element_sets[s.elements]
            got: dict[str, tuple[np.ndarray, np.ndarray, str]] = {}
            for b in self.m.blocks:
                on = np.isin(b.ids, ids)
                if on.any():
                    rows = self.m.rows(b.nodes[on])
                    key = f"{b.asked or WRITTEN.get((s.kind, b.kind), b.kind)}/{len(got)}"
                    got[key] = (b.ids[on], rows, b.kind)
            if got:
                out.append((s, got))
        return out

    def _axes(self, s: SectionData) -> Axes | None:
        return self.m.axes[s.axes] if s.axes else None

    def _build(self) -> None:
        self._solids()
        self._plane()
        self._shells()
        self._frames()
        self._points()

    def _solids(self) -> None:
        got = self._by_kind(("solid",))
        if not got:
            return
        cells: dict[str, list[np.ndarray]] = {}
        tags: dict[str, list[np.ndarray]] = {}
        ids: dict[str, list[np.ndarray]] = {}
        frames: dict[str, list[np.ndarray]] = {}
        names: dict[str, set[str]] = {}
        materials, regions = {}, {}
        turned = any(s.axes for s, _ in got)
        for i, (s, table) in enumerate(got, 1):
            regions[f"section {i}"] = i
            materials[f"section {i}"] = _elastic(self.material(s.material, self.m.element_sets[s.elements]))
            a = self._axes(s)
            for name, (e, rows, kind) in table.items():
                cells.setdefault(kind, []).append(rows)
                tags.setdefault(kind, []).append(np.full(len(e), i))
                ids.setdefault(kind, []).append(e)
                names.setdefault(kind, set()).add(name.split("/")[0])
                mid = self.X[0][rows[:, :cell_kind(kind).n_vertices]].mean(axis=1)
                frames.setdefault(kind, []).append(np.broadcast_to(np.eye(3), (len(e), 3, 3)) if a is None
                                                   else a.at(mid))
        rules = rules_of(self.like)
        points = {k: rules[next(iter(v))] for k, v in names.items() if len(v) == 1 and next(iter(v)) in rules}
        soft = [k for k, v in names.items() if k == "H8" and v <= {"C3D8I", "CHEXA8"}]
        mesh = BlockMesh(self.X[0], {k: np.concatenate(v) for k, v in cells.items()},
                         {k: np.concatenate(v) for k, v in tags.items()}, regions)
        self.solid_ids = {k: np.concatenate(v) for k, v in ids.items()}
        self.solids = BlockModel(mesh, materials, axes={k: np.concatenate(v) for k, v in frames.items()} if turned
                                 else None, points=points, incompatible=soft, folded=self.folded)
        for k, e in self.solid_ids.items():
            self.where.update({int(v): ("solid", k, i) for i, v in enumerate(e)})
        n = np.unique(np.concatenate([c.ravel() for c in mesh.cells.values()]))
        self._add(self.solids, (6 * np.arange(self.n_nodes)[:, None] + np.arange(3)).ravel(), n, 3)

    def _add(self, part: Any, numbers: np.ndarray, nodes: np.ndarray, each: int) -> None:
        """A part whose unknown i is ``numbers[i]`` of the whole; ``nodes`` that have ``each`` unknowns through it."""
        self._parts.append((type(part).__name__, part, numbers))
        self.used.append((6 * nodes[:, None] + np.arange(each)).ravel())

    def _plane(self) -> None:
        for s, table in self._by_kind(("plane stress", "plane strain", "axisymmetric")):
            rules, points = rules_of(self.like), {}
            cells: dict[str, list[np.ndarray]] = {}
            for name, (e, rows, kind) in table.items():
                first = sum(len(c) for c in cells.get(kind, []))
                cells.setdefault(kind, []).append(rows)
                self.where.update({int(v): (f"plane {len(self._parts)}", kind, first + i) for i, v in enumerate(e)})
                if name.split("/")[0] in rules:
                    points[kind] = rules[name.split("/")[0]]
            C = {k: np.concatenate(v) for k, v in cells.items()}
            used = np.unique(np.concatenate([c.ravel() for c in C.values()]))
            mesh = BlockMesh(self.X[0][used], {k: np.searchsorted(used, c) for k, c in C.items()})
            q = self.material(s.material, self.m.element_sets[s.elements])
            part = FlatModel(mesh, _elastic(q, True), s.kind.split()[-1], s.thickness or 1.0, points)
            self._add(part, (6 * used[:, None] + np.arange(2)).ravel(), used, 2)

    def _wall(self, s: SectionData) -> LaminateSection:
        if s.layers:
            plies = [Ply(_ply(self.m.materials[y.material]), y.angle, y.thickness, None,
                         self.m.materials[y.material].density) for y in s.layers]
            return LaminateSection(Laminate(tuple(plies)), offset=s.offset)
        q = self.m.materials[s.material]
        if q.kind == "isotropic":
            return LaminateSection.isotropic(q.values["E"], q.values["nu"], s.thickness, rho=q.density, offset=s.offset)
        return LaminateSection(Laminate((Ply(_ply(q), 0.0, s.thickness, None, q.density),)), offset=s.offset)

    def _shells(self) -> None:
        got = self._by_kind(("shell",))
        if any(s.kind == "membrane" for s in self.m.sections):
            raise NotTakenIn([WordFinding("membrane", "unsupported", "membranes are not calculated")])
        if not got:
            return
        X, n, more = self.X[0], self.n_nodes, []
        table: dict[str, list[tuple[np.ndarray, int, Axes | None]]] = {"T3": [], "T6": [], "Q4": []}
        for i, (s, named) in enumerate(got):
            for e, rows, kind in named.values():
                each = 1
                if kind == "Q8":                                           # four of the first degree and a node between
                    P, mid = X[rows], np.arange(n, n + len(rows))
                    more.append(0.5 * P[:, 4:].sum(axis=1) - 0.25 * P[:, :4].sum(axis=1))
                    n, each = n + len(rows), 4
                    rows = np.stack([np.stack([rows[:, c], rows[:, 4 + c], mid, rows[:, 4 + (c + 3) % 4]], axis=1)
                                     for c in range(4)], axis=1).reshape(-1, 4)
                    kind = "Q4"
                first = sum(len(c) for c, _, _ in table[kind])
                table[kind].append((rows, i, self._axes(s)))
                for j, v in enumerate(e.tolist()):
                    self.pieces[v] = (kind, np.arange(first + each * j, first + each * (j + 1)))
        if more:
            self.X.append(np.concatenate(more))
        P = np.concatenate(self.X)
        cells = {k: np.concatenate([c for c, _, _ in v]) for k, v in table.items() if v}
        small = {k: c for k, c in cells.items() if k != "T6"}
        if "T6" in cells:
            six = cells["T6"][:, np.array(SixNodeShell.PIECES)]
            small["T3"] = np.concatenate([*([small["T3"]] if "T3" in small else []), six.reshape(-1, 3)])
        d = smooth_directors(P, small)
        sections = [self._wall(s) for s, _ in got]
        for k, c in cells.items():
            of = np.concatenate([np.full(len(q), i) for q, i, _ in table[k]])
            way = np.concatenate([self._first_axis(P[q], a) for q, _, a in table[k]])
            part: Any
            if k == "Q4":
                shell = LaminatedShell(ShellMesh(P, c), sections, section_of=of, axis=way, directors=d[k],
                                       membrane="enhanced")
                self.shells[k], part = shell, ShellStructure(shell)
            elif k == "T3":
                part = self.shells[k] = TriangleShell(P, c, sections, of, way, d[k][:len(c)])
            else:
                own = d["T3"][len(cells.get("T3", ())):].reshape(-1, 4, 3, 3)
                part = self.shells[k] = SixNodeShell(P, c, sections, of, way, _at_six(own))
            self._add(part, np.arange(6 * len(P)), np.unique(c), 6)

    @staticmethod
    def _first_axis(P: np.ndarray, a: Axes | None) -> np.ndarray:
        """(m, 3) the vector whose projection is direction 1 of a shell: that of its system, or the global x, or the
        global z where x is normal to the shell to 0.1 degrees."""
        if a is not None:
            return a.at(P.mean(axis=1))[:, 0]
        normal = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        return np.where(np.abs(normal[:, :1]) > math.cos(math.radians(0.1)), [[0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0]])

    def _frames(self) -> None:
        got = self._by_kind(("beam", "bar"))
        if not got:
            return
        sections, materials, of, up, bars = [], [], [], [], []
        members: list[np.ndarray] = []
        for i, (s, table) in enumerate(got):
            sections.append(Section(s.values["A"]) if s.kind == "bar" else _beam(s))
            materials.append(_elastic(self.material(s.material, self.m.element_sets[s.elements])))
            for name, (e, rows, kind) in table.items():
                if kind == "L3" and s.kind == "bar":
                    raise NotTakenIn([WordFinding(name.split("/")[0], "unsupported",
                                                  "a bar with a node in its middle")])
                q = np.stack([rows[:, [0, 2]], rows[:, [2, 1]]], axis=1) if kind == "L3" else rows[:, None]
                first = sum(len(a) for a in members)
                members.append(q.reshape(-1, 2))
                of.append(np.full(len(members[-1]), i))
                d = self.X[0][members[-1][:, 1]] - self.X[0][members[-1][:, 0]]
                d /= np.linalg.norm(d, axis=1)[:, None]
                u = np.broadcast_to(s.up if len(s.up) else np.array([0.0, 0.0, 1.0]), d.shape).copy()
                along = np.linalg.norm(np.cross(u, d), axis=1) < 1e-6 * np.linalg.norm(u, axis=1)
                u[along] = np.eye(3)[np.abs(d[along]).argmin(axis=1)]
                up.append(u)
                if s.kind == "bar":
                    bars.append(np.arange(first, first + len(members[-1])))
                elif name.split("/")[0] == "CBEAM":
                    sec, L = sections[-1], np.linalg.norm(np.diff(self.X[0][members[-1]], axis=1)[:, 0], axis=1)
                    own = 0.5 * materials[-1].rho * (sec.Iy + sec.Iz) * L
                    for ends, a, half in zip(members[-1], d, own, strict=True):
                        self.turning += [(int(k), half * np.outer(a, a)) for k in ends]
                each = q.shape[1]
                self.where.update({int(v): ("frame", kind, first + each * j) for j, v in enumerate(e)})
        M = np.concatenate(members)
        used, at = np.unique(M, return_inverse=True)
        frame = Frame(self.X[0][used], at.reshape(-1, 2), sections, materials, np.concatenate(of), np.concatenate(of),
                      np.concatenate(up), np.concatenate(bars) if bars else ())
        self.frame, self.frame_nodes = frame, used
        numbers = (6 * used[:, None] + np.arange(6)).ravel()
        self._parts.append(("Frame", frame, numbers))
        bent = np.setdiff1d(np.arange(len(M)), np.concatenate(bars) if bars else [])
        self.used.append((6 * used[:, None] + np.arange(3)).ravel())
        self.used.append((6 * np.unique(M[bent])[:, None] + np.arange(6)).ravel())

    def _component(self, r: int, c: int, turn: dict[int, np.ndarray], own: Axes | None = None
                   ) -> tuple[np.ndarray, np.ndarray]:
        """Component c of a node (row r) in a system, or in the directions of the node: global unknowns and factors."""
        R = turn.get(r) if own is None else own.at(self.X[0][r])[0]
        if R is None:
            return np.array([6 * r + c]), np.ones(1)
        on = np.abs(R[c % 3]) > 1e-14
        return 6 * r + 3 * (c // 3) + np.flatnonzero(on), R[c % 3][on]

    def _points(self) -> None:
        r, c, v, w, on = [], [], [], [], []                                                     # type: ignore[var-annotated]
        turn = self._turns()
        for s, table in self._by_kind(("spring", "mass")):
            q = s.values
            for name, (numbers, rows, _) in table.items():
                if s.kind == "mass":
                    self.masses += [(int(e), k, q["m"]) for e, k in zip(numbers.tolist(), rows[:, 0].tolist(),
                                                                        strict=True)]
                    I = np.zeros((6, 6))
                    I[range(3), range(3)] = q["m"]
                    J = np.array([[q.get("Ixx", 0.0), q.get("Ixy", 0.0), q.get("Ixz", 0.0)],
                                  [q.get("Ixy", 0.0), q.get("Iyy", 0.0), q.get("Iyz", 0.0)],
                                  [q.get("Ixz", 0.0), q.get("Iyz", 0.0), q.get("Izz", 0.0)]])
                    I[3:, 3:] = J
                    for k in rows[:, 0].tolist():
                        a, b = np.nonzero(I)
                        w += [(6 * k + i, 6 * k + j, I[i, j]) for i, j in zip(a.tolist(), b.tolist(), strict=True)]
                    continue
                each = {i: q[f"k{i}"] for i in range(6) if q.get(f"k{i}")}
                if "component" in q:
                    each = {int(q["component"]): q["k"]}
                own = self._axes(s)
                for row in rows.tolist():
                    if each:
                        for i, k in each.items():
                            pair = [self._component(b, int(a), turn, own)
                                    for b, a in zip(row, (i, q.get("other", i)), strict=False)]
                            self.grounded |= len(row) == 1
                            ends = np.concatenate([a for a, _ in pair])
                            g = np.concatenate([f * w for f, (_, w) in zip((1.0, -1.0), pair, strict=False)])
                            self._stiff(r, c, v, ends, k * np.outer(g, g))
                            on.append(ends)
                    else:
                        d = self.X[0][row[1]] - self.X[0][row[0]]
                        size = float(np.linalg.norm(d))
                        if not size > 0.0:
                            raise ValueError(f"a spring of {s.elements} ({name.split('/')[0]}) has no length and no "
                                             "direction")
                        g = np.concatenate([-d, d]) / size
                        ends = (6 * np.array(row)[:, None] + np.arange(3)).ravel()
                        self._stiff(r, c, v, ends, q["k"] * np.outer(g, g))
                        on.append(ends)
        n = 6 * self.size
        if r:
            self.K.append(sp.coo_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), (n, n)).tocsr())
            self.used.append(np.unique(np.concatenate(on)))
        if w:
            a = np.array(w)
            self.M.append(sp.coo_matrix((a[:, 2], (a[:, 0].astype(int), a[:, 1].astype(int))), (n, n)).tocsr())
            self.massive = np.unique(a[:, 0].astype(int))

    @staticmethod
    def _stiff(r: list[np.ndarray], c: list[np.ndarray], v: list[np.ndarray], ends: np.ndarray, k: np.ndarray) -> None:
        r.append(np.repeat(ends, len(ends)))
        c.append(np.tile(ends, len(ends)))
        v.append(k.ravel())

    @property
    def size(self) -> int:
        return sum(len(x) for x in self.X)

    # ------------------------------------------------------------------------------------------ the structure
    def _gather(self, what: str) -> sp.csr_matrix:
        n = 6 * self.size
        out = sp.csr_matrix((n, n))
        for _, part, numbers in self._parts:
            A = sp.coo_matrix(getattr(part, what)())
            out = out + sp.coo_matrix((A.data, (numbers[A.row], numbers[A.col])), (n, n)).tocsr()
        for A in self.K if what == "stiffness" else self.M:
            out = out + A
        return sp.csr_matrix(out)

    def stiffness(self) -> sp.csr_matrix:
        K = self._gather("stiffness")
        return K if self.added is None else sp.csr_matrix(K + self.added)

    def mass(self) -> sp.csr_matrix:
        if self.like != "nastran":
            return self._gather("mass")
        n = 6 * self.size
        share = np.zeros(n)                                       # ∫ ρ N_i dV at the nodes, for the three motions alone
        for _, part, numbers in self._parts:
            A = sp.coo_matrix(part.mass())
            r, c = numbers[A.row], numbers[A.col]
            on = (r % 6 < 3) & (r % 6 == c % 6)
            share += np.bincount(r[on], A.data[on], minlength=len(share))
        out = sp.csr_matrix(sum(self.M, sp.csr_matrix(sp.diags(share))))
        if self.turning:
            k = np.array([3 + 6 * r + np.arange(3) for r, _ in self.turning])
            out = out + sp.coo_matrix((np.array([J for _, J in self.turning]).ravel(), (
                np.repeat(k, 3, axis=1).ravel(), np.tile(k, 3).ravel())), (n, n)).tocsr()
        return sp.csr_matrix(out)

    def unknowns(self) -> tuple[Unknowns, ...]:
        X = np.concatenate(self.X)
        return (Unknowns("displacement", ("x", "y", "z"), "length", X, 0, 6),
                Unknowns("rotation", ("x", "y", "z"), "1", X, 3, 6))

    def loads(self) -> tuple[list[str], np.ndarray]:
        if not len(self.F):
            self.F = self._forces()
        return ["load"], self.F[:, None]

    def fingerprint(self) -> str:
        return digest({"model": self.m.fingerprint(), "step": self.step.name, "like": self.like})

    # ------------------------------------------------------------------------------------------ loads
    def _factor(self, history: str) -> float:
        if not history:
            return 1.0
        h = np.array(self.m.histories[history])
        return float(np.interp(self.step.time, h[:, 0], h[:, 1]))

    def _turns(self) -> dict[int, np.ndarray]:
        """{row of a node: its directions as rows}."""
        out = {}
        for name, ids in self.m.node_axes.items():
            rows = self.m.rows(ids)
            for r, R in zip(rows.tolist(), self.m.axes[name].at(self.X[0][rows]), strict=True):
                out[r] = R
        return out

    def _forces(self) -> np.ndarray:
        F = np.zeros(6 * self.size)
        turn = self._turns()
        for w in self.step.loads:
            f = self._factor(w.history)
            if w.kind == "force":
                rows = self.m.rows(w.nodes)
                for r, v in zip(rows.tolist(), f * w.values, strict=True):
                    R = turn.get(r)
                    F[6 * r:6 * r + 6] += v if R is None else np.concatenate([R.T @ v[:3], R.T @ v[3:]])
            elif w.kind == "temperature":
                continue
            elif w.kind in ("gravity", "spin"):
                self._body(w, f, F)
            else:
                self._surface(w, f, F)
        if any(w.kind == "temperature" for w in self.step.loads):
            self._warmth(F)
        lost = np.setdiff1d(np.flatnonzero(F), self.universe)
        if len(lost):
            self.notes.append(f"{len(lost)} loads act on unknowns that no element has; they are left out")
            F[lost] = 0.0
        return F

    def _onto(self, part: Any, f: np.ndarray, F: np.ndarray) -> None:
        numbers = next(n for _, p, n in self._parts if p is part)
        np.add.at(F, numbers, f)

    def _warmth(self, F: np.ndarray) -> None:
        """The strain α(T) (T − T₀) − α(T₁) (T₁ − T₀) from the temperature T₁ at the beginning to T."""
        if self.solids is None or len(self._parts) > 1:
            raise NotTakenIn([WordFinding("temperature", "unsupported", "only in solids")])
        assert self.warm is not None
        change, (start, now) = {}, self.warm
        for i, (s, table) in enumerate(self._by_kind(("solid",)), 1):
            q, name = self.m.materials[s.material], f"section {i}"
            change[name] = now - start
            if "expansion" in q.tables:
                on = np.unique(np.concatenate([r.ravel() for _, r, _ in table.values()]))
                T, T1 = float(now[on].mean()), float(start[on].mean())
                if np.ptp(start[on]) > 1e-9 * max(abs(T1), 1.0):
                    raise NotTakenIn([WordFinding("table over temperature", "unsupported", "uneven at the beginning")])
                strain = q.at(T).expansion * (T - q.reference) - q.at(T1).expansion * (T1 - q.reference)
                self.solids.expand(name, tuple(strain.tolist()))
                change[name] = np.ones(self.n_nodes)
        self.change = change
        self.solids._cases.clear()
        self._onto(self.solids, self.solids.warmth(change, "t")._cases["t"], F)
        self.solids._cases.clear()

    def _body(self, w: LoadData, f: float, F: np.ndarray) -> None:
        v = w.values[0]
        if w.kind == "gravity":
            field: Any = f * v
        else:
            axis = v[4:7] / np.linalg.norm(v[4:7])

            def field(x: np.ndarray) -> np.ndarray:
                d = x - v[1:4]
                return f * v[0] * (d - (d @ axis)[..., None] * axis)
        ids = w.elements if len(w.elements) else np.array(sorted(self.elements), np.int64)
        chosen = set(ids.tolist())
        if self.solids is not None:
            cells = {k: np.flatnonzero(np.isin(e, ids)) for k, e in self.solid_ids.items()}
            self.solids._cases.clear()
            self._onto(self.solids, self.solids.acceleration(field, "b", cells)._cases["b"], F)
            self.solids._cases.clear()
        X = np.concatenate(self.X)
        at = np.zeros((self.size, 6))
        at[:, :3] = np.broadcast_to(field(X) if callable(field) else field, X.shape)
        for e, r, mass in self.masses:
            if e in chosen:
                F[6 * r:6 * r + 3] += mass * at[r, :3]
        for i, (name, part, numbers) in enumerate(self._parts):
            if part is self.solids:
                continue
            if name == "FlatModel":
                inside: dict[str, list[int]] = {}
                for e, (a, k, r) in self.where.items():
                    if a == f"plane {i}" and e in chosen:
                        inside.setdefault(k, []).append(r)
                part._cases.clear()
                part.acceleration((lambda x: field(np.concatenate([x, 0.0 * x[..., :1]], axis=-1))[..., :2])
                                  if callable(
                    field) else field[:2], "b", {k: np.array(v) for k, v in inside.items()})
                self._onto(part, part._cases.pop("b"), F)
                continue
            if name == "Frame":                                       # M a, for a field that is linear over an element
                own = [e in chosen for e, (a, _, _) in self.where.items() if a == "frame"]
                if any(own) and not all(own):
                    raise NotTakenIn([WordFinding(w.kind, "unsupported", "on some of the beams only")])
                M = part.mass() if any(own) else None
            else:
                kind = {"ShellStructure": "Q4", "TriangleShell": "T3", "SixNodeShell": "T6"}[name]
                on = np.zeros(len(part.shell.mesh.facets if kind == "Q4" else part.cells))
                for e, (k, rows) in self.pieces.items():
                    if k == kind and e in chosen:
                        on[rows] = 1.0
                M = part.shell.mass_matrix(on) if kind == "Q4" else part.mass(on)
            if M is not None:
                self._onto(part, np.asarray(M @ at.ravel()[numbers]), F)

    def _surface(self, w: LoadData, f: float, F: np.ndarray) -> None:
        solid: dict[str, list[tuple[int, int, float]]] = {}
        X = np.concatenate(self.X)
        for i, (e, side) in enumerate(zip(w.elements.tolist(), w.sides.tolist(), strict=True)):
            if e in self.where and self.where[e][0] == "solid":
                _, k, row = self.where[e]
                if w.kind == "pressure":
                    solid.setdefault(k, []).append((row, side, f * float(w.values[i])))
                else:
                    assert self.solids is not None
                    self.solids._cases.clear()
                    self.solids.traction({k: np.array([[row, side]])}, f * w.values[i], "t")
                    self._onto(self.solids, self.solids._cases["t"], F)
                    self.solids._cases.clear()
            elif e in self.pieces and side < 2:
                k, rows = self.pieces[e]
                shell = self.shells[k]
                if k == "Q4":
                    for q in shell.mesh.facets[rows]:
                        self._quad(X[q], q, w, f, i, side, F)
                    continue
                shell._cases.clear()
                if w.kind == "pressure":
                    shell.pressure(f * float(w.values[i]) * (-1.0 if side == 0 else 1.0), "s", rows)
                else:
                    shell.traction(f * w.values[i], "s", rows)
                F += shell._cases.pop("s")
            elif e in self.pieces and side >= 2 and w.kind == "traction":
                b, r = self.elements[e]
                n = cell_kind(b.kind).n_vertices
                nodes = self.m.rows(b.nodes[r])
                j = side - 2
                line = [nodes[j], *([nodes[n + j]] if cell_kind(b.kind).degree == 2 else []), nodes[(j + 1) % n]]
                for a, c in zip(line, line[1:], strict=False):
                    half = 0.5 * np.linalg.norm(X[c] - X[a]) * f * w.values[i]
                    F[6 * a:6 * a + 3] += half
                    F[6 * c:6 * c + 3] += half
            elif e in self.where and self.where[e][0] == "frame" and w.kind == "traction":
                _, kind, first = self.where[e]
                for j in range(2 if kind == "L3" else 1):
                    self.frame.lines.clear()
                    self.frame.line_load([first + j], f * w.values[i], case="q")
                    names, G = self.frame.loads()
                    self._onto(self.frame, G[:, names.index("q")], F)
                    self.frame.lines.clear()
            elif e in self.where and self.where[e][0].startswith("plane") and w.kind == "pressure":
                part = self._parts[int(self.where[e][0].split()[1])][1]
                part._cases.clear()
                part.pressure({self.where[e][1]: np.array([[self.where[e][2], side - 2]])}, f * float(w.values[i]), "p")
                self._onto(part, part._cases.pop("p"), F)
            else:
                raise NotTakenIn([WordFinding(w.kind, "unsupported", f"on side {side} of element {e}")])
        if solid:
            assert self.solids is not None
            facets = {k: np.array([[a, b] for a, b, _ in v]) for k, v in solid.items()}
            self.solids._cases.clear()
            self.solids.pressure(facets, {k: np.array([p for _, _, p in v]) for k, v in solid.items()}, "p")
            self._onto(self.solids, self.solids._cases["p"], F)
            self.solids._cases.clear()

    @staticmethod
    def _quad(P: np.ndarray, q: np.ndarray, w: LoadData, f: float, i: int, side: int, F: np.ndarray) -> None:
        g = 1.0 / math.sqrt(3.0)
        for a in (-g, g):
            for b in (-g, g):
                N = 0.25 * np.array([(1 - a) * (1 - b), (1 + a) * (1 - b), (1 + a) * (1 + b), (1 - a) * (1 + b)])
                da = 0.25 * np.array([-(1 - b), 1 - b, 1 + b, -(1 + b)]) @ P
                db = 0.25 * np.array([-(1 - a), -(1 + a), 1 + a, 1 - a]) @ P
                n = np.cross(da, db)
                t = -n * f * float(w.values[i]) * (1.0 if side == 0 else -1.0) if w.kind == "pressure" else \
                    np.linalg.norm(n) * f * w.values[i]
                for k, c in enumerate(q.tolist()):
                    F[6 * c:6 * c + 3] += N[k] * t

    def stress_stiffness(self, U: np.ndarray) -> sp.csr_matrix:
        """What the stresses under the displacements U (n,) add: solids, quadrilaterals of shells, beams and bars."""
        n = 6 * self.size
        out = sp.csr_matrix((n, n))
        for name, part, numbers in self._parts:
            u = U[numbers]
            if name == "BlockModel":
                A = part.stress_stiffness(u, self.change)
            elif name == "ShellStructure":
                shell = part.shell
                e = np.asarray(shell.strains(u, "gauss"))
                A = shell.geometric_matrix(np.einsum("eij,eqj->eqi", shell.C[:, :3], e))
            elif name == "Frame":
                part.nodal.clear()
                A = part.stiffness_of_tension(self._tension(u))
            else:
                raise NotTakenIn([WordFinding("stresses that are there", "unsupported", f"in a {name}")])
            A = sp.coo_matrix(A)
            out = out + sp.coo_matrix((A.data, (numbers[A.row], numbers[A.col])), (n, n)).tocsr()
        return sp.csr_matrix(0.5 * (out + out.T))

    def _tension(self, u: np.ndarray) -> np.ndarray:
        """Axial force of the members of the frame; loads along them are at their ends."""
        f = self.frame
        d = u.reshape(-1, 6)[f.members]
        stretch = np.einsum("mi,mi->m", f.T[:, 0], d[:, 1, :3] - d[:, 0, :3])
        EA = np.array([f.materials[m].E * f.sections[s].A for m, s in zip(f.material_of, f.section_of, strict=True)])
        return np.asarray(EA * stretch / f.L)

    # ------------------------------------------------------------------------------------------ conditions
    @property
    def universe(self) -> np.ndarray:
        """The unknowns that exist: those of the parts, and those of nodes that only lead others."""
        on = [*self.used, *([self.massive] if hasattr(self, "massive") else [])]
        for r in self.m.rigid:
            lead = self.row[r.lead]
            on.append(6 * lead + np.arange(3 if r.turning else 6))
            if r.turning:
                on.append(6 * self.row[r.turning] + np.arange(3))
        for e in self.m.equations:
            on.append(6 * self.m.rows(e.nodes) + e.components)
        return np.unique(np.concatenate(on)) if on else np.zeros(0, np.int64)

    def reduce(self, cases: Sequence[str]) -> Reduction:
        n, uni = 6 * self.size, self.universe
        exists = np.zeros(n, bool)
        exists[uni] = True
        turn = self._turns()
        rows: list[tuple[np.ndarray, np.ndarray, float, str]] = []

        held: dict[tuple[int, int], float] = {}
        for h in self.step.held:
            f = self._factor(h.history)
            for r, c, v in zip(self.m.rows(h.nodes).tolist(), h.components.tolist(), h.values.tolist(), strict=True):
                held[r, c] = f * v
        missing = 0
        still = self.step.kind != "static"
        partly: dict[tuple[int, int], list[tuple[int, float]]] = {}
        for (r, c), v in held.items():
            at, w = self._component(r, c, turn)
            if exists[at].all():
                rows.append((at, w, 0.0 if still else v, "support"))
            elif exists[at].any():
                partly.setdefault((r, c // 3), []).append((c, 0.0 if still else v))
            else:
                missing += 1
        for (r, half), some in partly.items():             # what they say about the unknowns that there are, alone
            A = turn[r][[c % 3 for c, _ in some]]
            there = exists[6 * r + 3 * half + np.arange(3)]
            _, size, Vt = np.linalg.svd(A[:, ~there].T)
            for y in Vt[int((size > 1e-12).sum()):]:
                w = y @ A[:, there]
                if np.abs(w).max() > 1e-12:
                    rows.append((6 * r + 3 * half + np.flatnonzero(there), w, float(y @ [v for _, v in some]),
                                 "support"))
            missing += 1
        if missing:
            self.notes.append(f"{missing} conditions on unknowns that no element has are left out")
        for e in self.m.equations:
            both = [self._component(r, c, turn) for r, c in zip(self.m.rows(e.nodes).tolist(), e.components.tolist(),
                                                                strict=True)]
            at = np.concatenate([a for a, _ in both])
            w = np.concatenate([f * b for (_, b), f in zip(both, e.factors.tolist(), strict=True)])
            rows.append((at, w, e.value, "equation"))
        for g in self.m.rigid:
            self._rigid(g, rows, exists)
        for t in self.m.ties:
            self._tie(t, rows)
        if not rows:
            return LinearConstraints.empty(n).eliminate(uni)
        ptr = np.cumsum([0, *(len(a) for a, _, _, _ in rows)])
        C = sp.csr_matrix((np.concatenate([w for _, w, _, _ in rows]), np.concatenate([a for a, _, _, _ in rows]), ptr),
                          (len(rows), n))
        d = np.array([v for _, _, v, _ in rows])
        return LinearConstraints(C, d, [s for _, _, _, s in rows]).eliminate(uni, redundant="drop")

    def _rigid(self, g: Any, rows: list[tuple[np.ndarray, np.ndarray, float, str]], exists: np.ndarray) -> None:
        X, lead = self.X[0], self.row[g.lead]
        turns = 6 * self.row[g.turning] + np.arange(3) if g.turning else 6 * lead + 3 + np.arange(3)
        follow = self.m.rows(g.nodes)
        if g.kind == "rigid":
            for r in follow.tolist():
                d = X[r] - X[lead]
                A = np.array([[0.0, d[2], -d[1]], [-d[2], 0.0, d[0]], [d[1], -d[0], 0.0]])                      # θ × d
                for c in g.components:
                    if not exists[6 * r + c]:
                        continue
                    if c < 3:
                        on = np.flatnonzero(A[c])
                        rows.append((np.concatenate([[6 * r + c, 6 * lead + c], turns[on]]),
                                     np.concatenate([[1.0, -1.0], -A[c][on]]), 0.0, "rigid"))
                    else:
                        rows.append((np.array([6 * r + c, turns[c - 3]]), np.array([1.0, -1.0]), 0.0, "rigid"))
            return
        move, spin = g.mean(X[follow], X[lead])
        for c in g.components:
            v = (move if c < 3 else spin)[:, c % 3]                                                             # (m, 3)
            at = (6 * follow[:, None] + np.arange(3)).ravel()
            on = np.abs(v.ravel()) > 1e-14
            own = 6 * lead + c if c < 3 or not g.turning else int(turns[c - 3])
            rows.append((np.concatenate([[own], at[on]]), np.concatenate([[1.0], -v.ravel()[on]]), 0.0, "mean"))

    def _faces_of(self, name: str) -> dict[str, np.ndarray]:
        """{kind of face: (m, nodes) rows} of a surface; for one of nodes the free faces of solids that have no
        other."""
        s, out = self.m.surfaces[name], {}                                                       # type: ignore[var-annotated]
        for e, f in zip(s.elements.tolist(), s.sides.tolist(), strict=True):
            q, i = self.elements[e]
            solid = cell_kind(q.kind).dim == 3
            kind, local = faces(q.kind)[f] if solid else (q.kind, range(cell_kind(q.kind).n_nodes))
            out.setdefault(kind, []).append(self.m.rows(q.nodes[i][list(local)]))
        if len(s.nodes) and self.solids is not None:
            on = np.zeros(self.n_nodes, bool)
            on[self.m.rows(s.nodes)] = True
            for k, f in self.solids.mesh.boundary.items():
                for kind, _, nodes in self.solids.mesh.facet_nodes(k, f):
                    out.setdefault(kind, []).extend(nodes[on[nodes].all(axis=1)])
        return {k: np.stack(v) for k, v in out.items() if len(v)}

    def _tie(self, t: Any, rows: list[tuple[np.ndarray, np.ndarray, float, str]]) -> None:
        """The displacement of the slave is that of the master in the mean over both meshes (mortar) where their faces
        are of one kind and touch, so that an even stress passes; like the other programs, and where that is not so,
        each node of the slave follows the point of the master next to it."""
        master, X = self._faces_of(t.master), self.X[0]
        if not master:
            raise NotTakenIn([WordFinding("tie", "unsupported", f"{t.master} has no faces")])
        own = self._faces_of(t.slave)
        a = self.m.surfaces[t.slave]
        slave = self.m.rows(a.nodes) if len(a.nodes) else np.unique(np.concatenate([f.ravel() for f in own.values()]))
        inside = np.unique(np.concatenate([f.ravel() for f in master.values()]))
        slave = np.setdiff1d(slave, inside)
        if not len(slave):
            return
        if not self.like and len(own) == len(master) == 1 and own.keys() == master.keys() and next(iter(own)) != "Q8":
            kind = next(iter(own))
            F, G = own[kind], master[kind]
            size = float(np.linalg.norm(np.ptp(X[F[:, :3]], axis=1), axis=1).max())
            nodes, i, j, w, gap, _ = mortar_weights(kind, X, F, X, G, t.reach if t.reach >= 0 else 0.05 * size)
            if len(np.intersect1d(nodes, slave)) == len(slave) and gap <= 1e-6 * size:
                for k in np.flatnonzero(~np.isin(nodes, inside)).tolist():
                    on = i == k
                    for c in range(3):
                        rows.append((np.concatenate([[6 * nodes[k] + c], 6 * j[on] + c]), np.concatenate([[1.0],
                                                                                                          -w[on]]),
                                     0.0, "tie"))
                return
        best = np.full(len(slave), np.inf)
        found: list[Any] = [None] * len(slave)
        for name, F in master.items():
            P = X[F]
            if name == "Q8":                       # the serendipity functions: nine nodes, that in the middle dependent
                P = np.concatenate([P, 0.5 * P[:, 4:].sum(axis=1, keepdims=True) - 0.25 * P[:, :4].sum(
                    axis=1, keepdims=True)], axis=1)
            which, N, d, sizes = nearest_on_facets("Q9" if name == "Q8" else name, P, X[slave])
            if name == "Q8":
                N = N[:, :8] + N[:, 8:] * np.array([-0.25] * 4 + [0.5] * 4)
            for s in np.flatnonzero(d < best).tolist():
                best[s], found[s] = d[s], (F[which[s]], N[s], sizes[s])
        far = 0
        for row, away, (near, share, size) in zip(slave.tolist(), best.tolist(), found, strict=True):
            if away > (t.reach if t.reach >= 0 else 0.05 * size):
                far += 1
                continue
            on = np.abs(share) > 1e-13
            for c in range(3):
                rows.append((np.concatenate([[6 * row + c], 6 * near[on] + c]), np.concatenate([[1.0], -share[on]]),
                             0.0,
                             "tie"))
        if far:
            self.notes.append(f"{far} nodes of {t.slave} are farther from {t.master} than the tolerance and are free")


def _at_six(d: np.ndarray) -> np.ndarray:
    """(m, 6, 3) from the directors (m, 4, 3, 3) of the four small triangles: at each node the mean of the pieces."""
    out = np.zeros((len(d), 6, 3))
    for k, p in enumerate(SixNodeShell.PIECES):
        for i, n in enumerate(p):
            out[:, n] += d[:, k, i]
    return np.asarray(out / np.linalg.norm(out, axis=2)[:, :, None])


def structure_of(model: EngineeringModel, said: Compatibility | None = None, step: int | str = 0,
                 accept: Iterable[str] = (), like: str = "") -> Any:
    """The model with the loads and conditions of a step as a :class:`~toporlogy.fem.structure.LinearStructure`. Raises
    :class:`NotTakenIn` where the report has findings that nobody has accepted, and
    :class:`~toporlogy.exchange.model.ModelMistake` for a model with a mistake. ``accept`` may also have "folded cells":
    cells that fold over at a node are then taken as the other programs do."""
    accept = tuple(accept)
    found = _stops(said, accept)
    if found:
        raise NotTakenIn(found)
    model.require()
    if not model.steps:
        raise ValueError("the model has no step")
    return _Whole(model, model.step(step), like, "folded cells" in accept)


def _at_rest(s: Any, method: str) -> StaticSolution:
    """The static solution; without any load it is zero, which :func:`static_solution` would not say."""
    names, F = s.loads()
    red = s.reduce(names)
    if F.any() or red.u0.any():
        return static_solution(s, method)
    s.notes.append("the step has no load")
    zero = np.zeros_like(F)
    return StaticSolution(s.unknowns(), tuple(names), zero, F, zero.copy(), red, s.fingerprint())


def solve_step(model: EngineeringModel, said: Compatibility | None = None, step: int | str = 0,
               accept: Iterable[str] = (),
           like: str = "", method: str = "auto") -> StepAnswer:
    """Solve one step: ``static``, ``modes`` (also with the stresses of a static step before), ``buckling``."""
    s = structure_of(model, said, step, accept, like)
    q = model.step(step)
    ids, n = model.nodes.ids, len(model.nodes.ids)

    def shape(v: np.ndarray) -> ShapeOfNodes:
        a = np.asarray(v).reshape(-1, 6)[:n]
        return ShapeOfNodes(ids, a[:, :3].copy(), a[:, 3:].copy())
    if q.kind == "static":
        r = _at_rest(s, method)
        out = StepAnswer(q.name, q.kind, shape(r.U[:, 0]), r.held(about=np.zeros(3)), shape(r.conditions[:, 0]),
                     energy=r.energy(), unknowns=len(r.reduction.masters))
        if s.solids is not None:
            u = r.U[:, 0].reshape(-1, 6)[:n, :3].ravel()
            for k, v in s.solids.stresses(u, s.change).items():
                out.stress.update({int(e): x for e, x in zip(s.solid_ids[k], v, strict=True)})
    elif q.kind == "modes":
        if q.after:
            before = structure_of(model, said, q.after, accept, like)
            s.added = before.stress_stiffness(_at_rest(before, method).U[:, 0])
        dynamic = structural_model(s)
        massive = int(np.count_nonzero(np.asarray(abs(dynamic.M).sum(axis=0)).ravel()))
        k = min(q.count + (6 if q.lowest > 0.0 else 0), int(dynamic.K.shape[0]) - 2, massive)
        report = modal_analysis(dynamic, k)
        on = (report.frequency >= (q.lowest or -np.inf)) & (report.frequency <= (q.highest or np.inf))
        on &= np.cumsum(on) <= q.count
        out = StepAnswer(q.name, q.kind, frequencies=np.asarray(report.frequency)[on], modes=[
            shape(v) for v in np.asarray(report.modes)[:, on].T], unknowns=int(dynamic.K.shape[0]))
    elif q.kind == "buckling" and not q.after:
        r = static_solution(s, method)
        K = sp.csr_matrix(r.reduction.reduce_matrix(s.stiffness()))
        G = sp.csr_matrix(r.reduction.reduce_matrix(s.stress_stiffness(r.U[:, 0])))
        fact = Factorization(K)
        mu, phi = largest_inverse_factors(K, G, lambda b: np.asarray(fact.solve(b)).reshape(-1),
                                          min(q.count, K.shape[0] - 2))
        on = mu > 1e-12 * max(float(np.abs(mu).max(initial=0.0)), 1e-300)
        out = StepAnswer(q.name, q.kind, factors=1.0 / mu[on], unknowns=K.shape[0],
                     modes=[shape(np.asarray(r.reduction.T @ v)) for v in phi[:, on].T])
    else:
        raise NotTakenIn([WordFinding(q.kind, "unsupported", "a kind of step that is not calculated here"
                                  if not q.after else
                                  "buckling with stresses that are there already")])
    out.notes = tuple(dict.fromkeys(s.notes))
    return out
