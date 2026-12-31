"""One description of an engineering model, for the files of many programs
(``docs/foundations/prereg/GP_G9b_input_files.md``).

    m = EngineeringModel(nodes=Nodes([1, 2, …], X), blocks=[Block("H8", [1, …], C)], …)
    m.require()                       # refuses a model with a mistake and says where it is
    m.save("bracket.json")            # schema 1.0; load_model gives the same numbers back
    differences(a, b)                 # where two models say something else

The parts of the description are plain data: numbers and names, no functions. Nodes and elements have the numbers that
they have in the file, sets are lists of them, and everything else points to sets by name. Every field has a meaning
and a unit in its metadata; :func:`meanings` lists them. A quantity is given in the ``units`` of the model, which are
those of the user: files of the usual programs do not say what theirs are.

**Conventions.** Components 0 to 5 are the displacements along x, y, z and the rotations about them. The nodes of a cell
are in the order of :mod:`toporlogy.fem.mesh.cells`; ``Block.asked`` keeps the name that the element had in its file.
Sides of solid cells are counted from 0 in the order of :func:`~toporlogy.fem.mesh.cells.faces`; a shell has the sides 0
(where its normal points to) and 1, and its edges from 2 on. Stresses and strains are written xx yy zz yz xz xy with
engineering shear strains. A **step** holds everything that acts in it: what a file carries over from the step before is
written out.
"""
from __future__ import annotations

import dataclasses
import json
import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, get_args, get_origin, get_type_hints

import numpy as np

from toporlogy.configuration.units import UnitError, parse_quantity
from toporlogy.core.digest import digest
from toporlogy.fem.mesh.cells import cell_kind, cell_kinds, faces

__all__ = ["LOADS", "PROCEDURES", "SCHEMA", "SECTIONS", "SHAPES", "Axes", "CellBlock", "Contact", "EngineeringModel",
           "Equation",
           "Held", "PlyData", "LoadData", "Material", "Mistake", "ModelMistake", "Nodes", "ForeignResult", "Rigid",
           "SectionData",
           "SideSet", "Step", "Tie", "Units", "differences", "load_model", "meanings"]

SCHEMA = "1.0"
SECTIONS = {"solid": (), "plane stress": (), "plane strain": (), "axisymmetric": (), "shell": (), "membrane": (),
            "beam": ("A", "Iy", "Iz"), "bar": ("A",), "spring": (), "mass": (), "none": ()}
"""Kinds of sections and the values that each must have."""
SHAPES = {"rectangle": ("b", "h"), "rod": ("d",), "tube": ("d", "t"), "box": ("b", "h", "t")}
"""Shapes of beams and their dimensions, which stand for the values."""
LOADS = ("force", "pressure", "traction", "gravity", "spin", "temperature")
PROCEDURES = ("static", "modes", "buckling", "other")
_ELASTIC = {"isotropic": ("E", "nu"),
            "orthotropic": ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13", "G23"),
            "lamina": ("E1", "E2", "nu12", "G12", "G13", "G23"), "anisotropic": (), "none": ()}


def _is(meaning: str, unit: str = "", default: Any = dataclasses.MISSING, factory: Any = dataclasses.MISSING,
        of: type | None = None) -> Any:
    """A field with its meaning and unit; ``of``: int or float for an array."""
    meta = {"meaning": meaning, "unit": unit, "of": of}
    if factory is not dataclasses.MISSING:
        return field(default_factory=factory, metadata=meta)
    if default is not dataclasses.MISSING:
        return field(default=default, metadata=meta)
    return field(metadata=meta)


def _no_ints() -> np.ndarray:
    return np.zeros(0, np.int64)


def _no_floats() -> np.ndarray:
    return np.zeros(0)


class _Data:
    """Arrays in the type that their field asks for."""

    def __post_init__(self) -> None:
        for f in dataclasses.fields(self):                                                    # type: ignore[arg-type]
            kind = f.metadata["of"]
            if kind is not None:
                a = np.asarray(getattr(self, f.name))
                if kind is int and a.dtype.kind == "f" and a.size and not (a == np.rint(a)).all():
                    raise ValueError(f"{type(self).__name__}.{f.name}: whole numbers")
                object.__setattr__(self, f.name, a.astype(np.int64 if kind is int else float))


@dataclass(eq=False)
class Units(_Data):
    """Names as in :mod:`toporlogy.configuration.units`; an empty one is not known."""

    length: str = _is("unit of length", default="")
    force: str = _is("unit of force", default="")
    mass: str = _is("unit of mass", default="")
    time: str = _is("unit of time", default="")
    temperature: str = _is("unit of temperature", default="")

    @property
    def known(self) -> bool:
        return all((self.length, self.force, self.mass, self.time))

    def mistake(self) -> str:
        """Why the units do not fit together, or an empty text. Force has to be mass × length / time²."""
        size, want = {}, {"length": (1, 0, 0, 0), "force": (1, 1, -2, 0), "mass": (0, 1, 0, 0), "time": (0, 0, 1, 0)}
        for k, d in want.items():
            name = getattr(self, k)
            if name:
                try:
                    value, dim, _ = parse_quantity(f"1 {name}")
                except UnitError as e:
                    return f"{k}: {e}"
                if tuple(dim) != d:
                    return f"{k}: {name} is no unit of {k}"
                size[k] = value
        if len(size) == 4 and not math.isclose(size["force"], size["mass"] * size["length"] / size["time"] ** 2,
                                               rel_tol=1e-6):
            return (f"force is not mass x length / time^2: 1 {self.mass} {self.length}/{self.time}^2 is "
                    f"{size['mass'] * size['length'] / size['time'] ** 2 / size['force']:.6g} {self.force}")
        return ""


@dataclass(eq=False)
class Nodes(_Data):
    ids: np.ndarray = _is("numbers of the nodes, (n,)", of=int)
    points: np.ndarray = _is("their places in global axes, (n, 3)", "length", of=float)


@dataclass(eq=False)
class CellBlock(_Data):
    """Elements of one kind."""

    kind: str = _is("kind of cell: V1 (a point), L2, L3, T3, T6, Q4, Q8, Q9, T4, T10, H8, H20, H27, W6, W15, W18, P5, "
                    "P13, P14")
    ids: np.ndarray = _is("numbers of the elements, (m,)", of=int)
    nodes: np.ndarray = _is("numbers of their nodes, (m, k)", of=int)
    asked: str = _is("name of the element in its file, which stands for a formulation", default="")


@dataclass(eq=False)
class SideSet(_Data):
    """A surface: sides of elements, or nodes."""

    elements: np.ndarray = _is("numbers of elements, (m,)", factory=_no_ints, of=int)
    sides: np.ndarray = _is("their sides, counted from 0 (notes of the module), (m,)", factory=_no_ints, of=int)
    nodes: np.ndarray = _is("numbers of nodes, for a surface of nodes", factory=_no_ints, of=int)


@dataclass(eq=False)
class Axes(_Data):
    """A coordinate system; ``x`` and ``z`` are unit vectors at right angles."""

    kind: str = _is("rectangular or cylindrical (directions r, θ, z)", default="rectangular")
    origin: np.ndarray = _is("its origin", "length", factory=lambda: np.zeros(3), of=float)
    x: np.ndarray = _is("direction of x, or of θ = 0", factory=lambda: np.array([1.0, 0.0, 0.0]), of=float)
    z: np.ndarray = _is("direction of z", factory=lambda: np.array([0.0, 0.0, 1.0]), of=float)
    angle: float = _is("further turn about the axis of ``about``", "degree", default=0.0)
    about: int = _is("axis of that turn: 0, 1 or 2", default=2)

    @classmethod
    def through(cls, origin: Any, on_x: Any, in_xy: Any, kind: str = "rectangular", **kw: Any) -> Axes:
        """From three points: the origin, one on the x axis and one in the plane of x and y."""
        o, a, b = (np.asarray(v, float) for v in (origin, on_x, in_xy))
        x = (a - o) / np.linalg.norm(a - o)
        n = np.cross(x, b - o)
        size = float(np.linalg.norm(n))
        if not size > 1e-12 * float(np.linalg.norm(b - o)):
            raise ValueError("the three points of a coordinate system lie on a line")
        return cls(kind, o, x, n / size, **kw)

    def at(self, points: Any) -> np.ndarray:
        """(n, 3, 3): the directions 1, 2, 3 as rows at the points."""
        X = np.atleast_2d(np.asarray(points, float))
        y = np.cross(self.z, self.x)
        if self.kind == "cylindrical":
            d = X - self.origin
            r = d - (d @ self.z)[:, None] * self.z
            size = np.linalg.norm(r, axis=1)
            on = size <= 1e-9 * max(float(np.abs(d).max(initial=0.0)), 1e-300)
            r = np.where(on[:, None], self.x, r / np.where(on, 1.0, size)[:, None])
            R = np.stack([r, np.cross(self.z, r), np.broadcast_to(self.z, r.shape)], axis=1)
        else:
            R = np.broadcast_to(np.stack([self.x, y, self.z]), (len(X), 3, 3)).copy()
        if self.angle:
            c, s = math.cos(math.radians(self.angle)), math.sin(math.radians(self.angle))
            i, j = (self.about + 1) % 3, (self.about + 2) % 3
            a, b = R[:, i].copy(), R[:, j].copy()
            R[:, i], R[:, j] = c * a + s * b, c * b - s * a
        return np.asarray(R)


@dataclass(eq=False)
class Material(_Data):
    kind: str = _is("isotropic, orthotropic, lamina (plane stress), anisotropic, none", default="isotropic")
    values: dict[str, float] = _is("E, nu; or E1 E2 E3 nu12 nu13 nu23 G12 G13 G23; or E1 E2 nu12 G12 G13 G23",
                                   "force/length^2 or 1", factory=dict)
    matrix: np.ndarray = _is("6 × 6 stiffness of an anisotropic material (xx yy zz yz xz xy)", "force/length^2",
                             factory=lambda: np.zeros((0, 0)), of=float)
    density: float = _is("mass per volume", "mass/length^3", default=0.0)
    expansion: np.ndarray = _is("thermal expansion along 1, 2, 3; empty: none", "1/temperature", factory=_no_floats,
                                of=float)
    reference: float = _is("temperature without thermal strain", "temperature", default=0.0)
    tables: dict[str, np.ndarray] = _is(
        "elastic, expansion: rows of a temperature and the values there, in the order of ``values`` or for 1, 2, 3; "
        "the fields above are the first row of the file", factory=dict)
    beyond: dict[str, list[str]] = _is("laws of the file that are not in this description: word and its lines",
                                       factory=dict)

    def at(self, temperature: float) -> Material:
        """The material at a temperature: its tables between their rows, the last value beyond them."""
        v, a = dict(self.values), self.expansion
        if "elastic" in self.tables:
            t = self.tables["elastic"]
            v = {k: float(np.interp(temperature, t[:, 0], t[:, 1 + i])) for i, k in enumerate(self.values)}
        if "expansion" in self.tables:
            t = self.tables["expansion"]
            a = np.array([np.interp(temperature, t[:, 0], t[:, 1 + i]) for i in range(3)])
        return dataclasses.replace(self, values=v, expansion=a, tables={})

    def stiffness(self) -> np.ndarray:
        """(6, 6) in its own axes, xx yy zz yz xz xy."""
        v = self.values
        if self.kind == "anisotropic":
            return self.matrix
        if self.kind == "isotropic":
            E, nu = v["E"], v["nu"]
            g = E / (2.0 * (1.0 + nu))
            lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
            D = np.zeros((6, 6))
            D[:3, :3] = lam
            D[range(6), range(6)] = [lam + 2 * g] * 3 + [g] * 3
            return D
        if self.kind == "orthotropic":
            S = np.zeros((6, 6))
            for i, a in enumerate("123"):
                S[i, i] = 1.0 / v[f"E{a}"]
            for i, j in ((0, 1), (0, 2), (1, 2)):
                S[i, j] = S[j, i] = -v[f"nu{i + 1}{j + 1}"] / v[f"E{i + 1}"]
            S[3, 3], S[4, 4], S[5, 5] = 1.0 / v["G23"], 1.0 / v["G13"], 1.0 / v["G12"]
            return np.asarray(np.linalg.inv(S))
        raise ValueError(f"a {self.kind} material has no stiffness in space")


@dataclass(eq=False)
class PlyData(_Data):
    material: str = _is("name of its material")
    thickness: float = _is("its thickness", "length")
    angle: float = _is("direction 1 from the first axis of the section, about the normal", "degree", default=0.0)


@dataclass(eq=False)
class SectionData(_Data):
    """What the elements of a set are."""

    kind: str = _is(" | ".join(SECTIONS))
    elements: str = _is("name of a set of elements")
    material: str = _is("name of a material", default="")
    thickness: float = _is("thickness of a shell, a membrane or a plane part", "length", default=0.0)
    offset: float = _is("from the nodes to the middle of the wall, along the normal", "length", default=0.0)
    layers: list[PlyData] = _is("plies from the side 1 to the side 0", factory=list)
    axes: str = _is("name of a coordinate system for the directions of the material", default="")
    values: dict[str, float] = _is(
        "beam: A, Iy = ∫z², Iz = ∫y², Iyz, J, ky, kz (shear areas over A), and shape with its dimensions; bar: A; "
        "spring: k and component, from 0, or k0 … k5; mass: m, and Ixx … Iyz", "length, force/length or mass",
        factory=dict)
    shape: str = _is("beam: rectangle (b along z, h along y), tube (d, t), rod (d), box (b, h, t); or empty",
                     default="")
    up: np.ndarray = _is("beam: a vector whose part across the member is its y axis", factory=_no_floats, of=float)


@dataclass(eq=False)
class Held(_Data):
    """Displacements and rotations that are given."""

    nodes: np.ndarray = _is("numbers of nodes, (m,)", of=int)
    components: np.ndarray = _is("0 … 5, (m,)", of=int)
    values: np.ndarray = _is("displacement or rotation, (m,)", "length or 1", of=float)
    history: str = _is("name of the history that multiplies them, or empty", default="")


@dataclass(eq=False)
class LoadData(_Data):
    """force: ``nodes``, ``values`` (m, 6) force and moment. pressure: ``elements``, ``sides``, ``values`` (m,),
    positive against the side. traction: (m, 3) force per area of a side, per length for an edge of a shell, or for a
    beam with the side 0. gravity: ``elements``, ``values`` (1, 3) acceleration. spin: ``values`` (1, 7): ω², a point of
    the axis, its direction. temperature: ``nodes``, ``values`` (m,)."""

    kind: str = _is(" | ".join(LOADS))
    nodes: np.ndarray = _is("numbers of nodes, (m,)", factory=_no_ints, of=int)
    elements: np.ndarray = _is("numbers of elements, (m,); none for a body force: all", factory=_no_ints, of=int)
    sides: np.ndarray = _is("sides of the elements, (m,)", factory=_no_ints, of=int)
    values: np.ndarray = _is("see the notes", "force, force/length^2, length/time^2, 1/time^2 or temperature",
                             factory=_no_floats, of=float)
    history: str = _is("name of the history that multiplies them, or empty", default="")


@dataclass(eq=False)
class Equation(_Data):
    """Σ factor × component of node = value."""

    nodes: np.ndarray = _is("numbers of nodes, (m,)", of=int)
    components: np.ndarray = _is("0 … 5, (m,)", of=int)
    factors: np.ndarray = _is("(m,)", "1, length or 1/length", of=float)
    value: float = _is("right-hand side", "length or 1", default=0.0)


@dataclass(eq=False)
class Rigid(_Data):
    """Nodes that move with a leading one, or a leading one that moves with the mean of the others."""

    lead: int = _is("number of the leading node")
    nodes: np.ndarray = _is("numbers of the other nodes, (m,)", of=int)
    components: tuple[int, ...] = _is("components of the nodes that follow (rigid), or of the leading one (mean)",
                                      default=(0, 1, 2, 3, 4, 5))
    kind: str = _is("rigid or mean", default="rigid")
    weights: np.ndarray = _is("mean: weight of every node, (m,); empty: all equal", factory=_no_floats, of=float)
    turning: int = _is("node whose displacements stand for the rotations of the body, 0: the rotations of the leading "
                       "node", default=0)

    def mean(self, points: np.ndarray, lead: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Displacement and rotation of the leading node at ``lead`` by the displacements u_i of the others at
        ``points`` (m, 3), as A_i u_i with matrices (m, 3, 3) each: the rigid motion nearest to them in the weighted
        mean of squares."""
        w = self.weights / self.weights.sum() if len(self.weights) else np.full(len(points), 1.0 / len(points))
        middle = w @ points
        r = points - middle
        T = np.einsum("i,ijk->jk", w, np.einsum("ij,ij->i", r, r)[:, None, None] * np.eye(3) - r[:, :, None] * r[:,
                                                                                                                 None])
        cross = np.zeros((len(r), 3, 3))                                                                   # u → r × u
        cross[:, 0, 1], cross[:, 0, 2] = -r[:, 2], r[:, 1]
        cross[:, 1, 0], cross[:, 1, 2] = r[:, 2], -r[:, 0]
        cross[:, 2, 0], cross[:, 2, 1] = -r[:, 1], r[:, 0]
        spin = np.einsum("jk,ikl->ijl", np.linalg.pinv(T, rcond=1e-10), w[:, None, None] * cross)
        d = lead - middle
        arm = np.array([[0.0, d[2], -d[1]], [-d[2], 0.0, d[0]], [d[1], -d[0],
                                                                 0.0]])                                # θ × d
        return w[:, None, None] * np.eye(3) + np.einsum("jk,ikl->ijl", arm, spin), spin


@dataclass(eq=False)
class Tie(_Data):
    """Two surfaces that are glued."""

    slave: str = _is("name of the surface whose nodes follow")
    master: str = _is("name of the other one")
    reach: float = _is("largest distance of a node that is still tied; negative: the default of the program", "length",
                       default=-1.0)


@dataclass(eq=False)
class Contact(_Data):
    """Two surfaces that may touch. Described, not calculated by this package."""

    slave: str = _is("name of a surface")
    master: str = _is("name of the other one")
    law: dict[str, list[str]] = _is("what the file says about the contact: word and its lines", factory=dict)


@dataclass(eq=False)
class Step(_Data):
    """One analysis with everything that acts in it."""

    name: str = _is("its name", default="")
    kind: str = _is(" | ".join(PROCEDURES), default="static")
    held: list[Held] = _is("displacements that are given", factory=list)
    loads: list[LoadData] = _is("loads", factory=list)
    count: int = _is("number of modes or of factors", default=0)
    after: str = _is("name of the static step before whose stresses are there already, or empty", default="")
    lowest: float = _is("modes below this frequency are not counted", "1/time", default=0.0)
    highest: float = _is("modes above this frequency are not asked for; 0: no limit", "1/time", default=0.0)
    large: bool = _is("large displacements were asked for", default=False)
    time: float = _is("its length", "time", default=1.0)
    settings: dict[str, list[str]] = _is("further words of the file and their lines", factory=dict)


@dataclass(eq=False)
class ForeignResult(_Data):
    """Numbers of a program for one step."""

    step: str = _is("name of the step")
    quantity: str = _is("displacement, rotation, force, stress, frequency, factor, …")
    at: str = _is("nodes, elements or modes")
    ids: np.ndarray = _is("numbers of nodes, elements or modes, (m,)", of=int)
    values: np.ndarray = _is("(m,) or (m, components)", "that of the quantity in the units of the model", of=float)
    components: tuple[str, ...] = _is("names of the components", default=())
    program: str = _is("who calculated them", default="")


@dataclass(frozen=True)
class Mistake:
    """``place``: which part of the description; ``text``: what is wrong with it."""

    place: str
    text: str

    def __str__(self) -> str:
        return f"{self.place}: {self.text}"


class ModelMistake(ValueError):
    """A model that is not complete or contradicts itself; ``mistakes`` has all of them."""

    def __init__(self, mistakes: Sequence[Mistake]) -> None:
        self.mistakes = tuple(mistakes)
        more = f" (and {len(mistakes) - 5} more)" if len(mistakes) > 5 else ""
        super().__init__("; ".join(map(str, mistakes[:5])) + more)


@dataclass(eq=False)
class EngineeringModel(_Data):
    """See the notes of the module."""

    nodes: Nodes = _is("the nodes")
    blocks: list[CellBlock] = _is("the elements", factory=list)
    name: str = _is("title", default="")
    source: dict[str, str] = _is("file, program, sha256 of the file", factory=dict)
    geometry: dict[str, str] = _is("CAD file that the mesh belongs to, and its sha256", factory=dict)
    units: Units = _is("units of all numbers", factory=Units)
    node_sets: dict[str, np.ndarray] = _is("name and numbers of nodes", factory=dict)
    element_sets: dict[str, np.ndarray] = _is("name and numbers of elements", factory=dict)
    surfaces: dict[str, SideSet] = _is("name and sides", factory=dict)
    axes: dict[str, Axes] = _is("coordinate systems", factory=dict)
    node_axes: dict[str, np.ndarray] = _is(
        "name of a coordinate system and the nodes whose conditions, forces and equations are given in it",
        factory=dict)
    materials: dict[str, Material] = _is("materials", factory=dict)
    sections: list[SectionData] = _is("what the elements are", factory=list)
    equations: list[Equation] = _is("linear equations between displacements", factory=list)
    rigid: list[Rigid] = _is("rigid bodies and mean motions", factory=list)
    ties: list[Tie] = _is("glued surfaces", factory=list)
    contacts: list[Contact] = _is("surfaces that may touch", factory=list)
    histories: dict[str, list[tuple[float, float]]] = _is("name, times and factors", "time, 1", factory=dict)
    warmth: list[LoadData] = _is("temperatures at the beginning", "temperature", factory=list)
    steps: list[Step] = _is("the analyses, one after another", factory=list)
    results: list[ForeignResult] = _is("results that came with the model", factory=list)

    # ------------------------------------------------------------------------------------------ finding things
    def rows(self, ids: Any) -> np.ndarray:
        """Rows of the nodes with these numbers."""
        own = self.nodes.ids
        order = np.argsort(own, kind="stable")
        q = np.asarray(ids, np.int64)
        at = np.minimum(np.searchsorted(own[order], q), max(len(own) - 1, 0))
        if len(own) == 0 or (own[order][at] != q).any():
            bad = q.ravel()[(own[order][at] != q).ravel()] if len(own) else q.ravel()
            raise ValueError(f"there is no node {int(bad[0])}")
        return np.asarray(order[at])

    def elements_of(self, name: str) -> np.ndarray:
        if name not in self.element_sets:
            raise ValueError(f"no set of elements {name!r}; there are {', '.join(self.element_sets) or 'none'}")
        return self.element_sets[name]

    def section_kinds(self) -> dict[int, str]:
        """{number of element: kind of its section}."""
        return {i: s.kind for s in self.sections for i in self.elements_of(s.elements).tolist()}

    def step(self, which: int | str = 0) -> Step:
        if isinstance(which, str):
            found = [s for s in self.steps if s.name == which]
            if not found:
                raise ValueError(f"no step {which!r}; there are {', '.join(s.name for s in self.steps) or 'none'}")
            return found[0]
        return self.steps[which]

    # ------------------------------------------------------------------------------------------ checking
    def mistakes(self) -> list[Mistake]:
        """Everything that is missing or contradicts itself, in the words of the user."""
        out: list[Mistake] = []

        def bad(place: str, text: str) -> None:
            out.append(Mistake(place, text))
        N, X = self.nodes.ids, self.nodes.points
        if X.shape != (len(N), 3) or not np.isfinite(X).all():
            bad("nodes.points", f"{len(N)} finite places in space are needed, got {X.shape}")
        if len(np.unique(N)) < len(N):
            u, n = np.unique(N, return_counts=True)
            bad("nodes.ids", f"node {int(u[n > 1][0])} occurs {int(n.max())} times")
        nodes = np.unique(N)

        def known(ids: np.ndarray, among: np.ndarray, place: str, what: str) -> None:
            gone = ids[~np.isin(ids, among)]
            if len(gone):
                bad(place, f"{what} {int(gone[0])} does not exist" + (f" (and {len(gone) - 1} more)" if len(gone) > 1
                                                                    else ""))
        every, kind_of = [], {}
        for i, b in enumerate(self.blocks):
            place = f"blocks[{i}] ({b.asked or b.kind})"
            if b.kind != "V1" and b.kind not in cell_kinds():
                bad(place, f"no kind of cell {b.kind!r}")
                continue
            k = 1 if b.kind == "V1" else cell_kind(b.kind).n_nodes
            if b.nodes.shape != (len(b.ids), k):
                bad(place, f"{k} nodes per element are needed, got {b.nodes.shape} for {len(b.ids)} elements")
                continue
            known(b.nodes.ravel(), nodes, place, "node")
            twice = np.flatnonzero([len(set(r)) < k for r in b.nodes.tolist()])
            if len(twice):
                bad(place, f"element {int(b.ids[twice[0]])} has a node twice")
            every.append(b.ids)
            kind_of.update(dict.fromkeys(b.ids.tolist(), b.kind))
        ids = np.concatenate(every) if every else _no_ints()
        if len(np.unique(ids)) < len(ids):
            u, n = np.unique(ids, return_counts=True)
            bad("blocks", f"element {int(u[n > 1][0])} occurs {int(n.max())} times")
        for name, v in self.node_sets.items():
            known(v, nodes, f"node_sets[{name}]", "node")
        for name, v in self.element_sets.items():
            known(v, ids, f"element_sets[{name}]", "element")
        for name, f in self.surfaces.items():
            known(f.elements, ids, f"surfaces[{name}]", "element")
            known(f.nodes, nodes, f"surfaces[{name}]", "node")
            self._sides(f"surfaces[{name}]", f.elements, f.sides, kind_of, bad)
        for name, a in self.axes.items():
            if a.kind not in ("rectangular", "cylindrical"):
                bad(f"axes[{name}]", f"rectangular or cylindrical, got {a.kind!r}")
            if not (np.allclose([a.x @ a.x, a.z @ a.z, a.x @ a.z], [1.0, 1.0, 0.0], atol=1e-9)):
                bad(f"axes[{name}]", "x and z have to be unit vectors at right angles")
        for name, v in self.node_axes.items():
            if name not in self.axes:
                bad(f"node_axes[{name}]", "there is no such coordinate system")
            known(v, nodes, f"node_axes[{name}]", "node")
        for name, material in self.materials.items():
            for text in _wrong_material(material):
                bad(f"materials[{name}]", text)
        seen: dict[int, int] = {}
        for i, q in enumerate(self.sections):
            place = f"sections[{i}] ({q.kind}, {q.elements})"
            if q.kind not in SECTIONS:
                bad(place, f"kind: {' | '.join(SECTIONS)}")
                continue
            if q.elements not in self.element_sets:
                bad(place, f"there is no set of elements {q.elements!r}")
                continue
            for name in [y.material for y in q.layers] or ([q.material] if q.kind not in ("spring", "mass", "none")
                                                           else []):
                if name not in self.materials:
                    bad(place, f"there is no material {name!r}")
            if q.axes and q.axes not in self.axes:
                bad(place, f"there is no coordinate system {q.axes!r}")
            if q.kind in ("shell", "membrane") and not (q.thickness > 0.0 or q.layers) or \
                    any(not y.thickness > 0.0 for y in q.layers):
                bad(place, "a thickness above zero is needed")
            if q.shape and q.shape not in SHAPES:
                bad(place, f"shape: {' | '.join(SHAPES)}, got {q.shape!r}")
                continue
            missing = [v for v in (SHAPES[q.shape] if q.shape else SECTIONS[q.kind]) if not q.values.get(v, 0.0) > 0.0]
            if missing:
                bad(place, f"{', '.join(missing)} above zero are needed")
            dims = {"solid": "THWP", "shell": "TQ", "membrane": "TQ", "plane stress": "TQ", "plane strain": "TQ",
                    "axisymmetric": "TQ", "beam": "L", "bar": "L", "spring": "LV", "mass": "V"}.get(q.kind)
            for e in self.element_sets[q.elements].tolist():
                cell = kind_of.get(e, "")
                plane = cell in ("T3", "T6", "Q4", "Q8", "Q9")
                if cell and dims and (cell[0] not in dims or (q.kind == "solid") == plane and cell[0] in "TQ"):
                    bad(place, f"element {e} is a {cell}, no {q.kind}")
                    break
                if e in seen:
                    bad(place, f"element {e} belongs to sections[{seen[e]}] already")
                    break
                seen[e] = i
        left = [e for e in ids.tolist() if e not in seen]
        if left and self.sections:
            bad("sections", f"element {left[0]} has no section" + (f" (and {len(left) - 1} more)" if len(left) > 1
                                                                  else ""))
        elif left:
            bad("sections", "there is none")
        for i, row in enumerate(self.equations):
            place, m = f"equations[{i}]", len(row.nodes)
            known(row.nodes, nodes, place, "node")
            if not m or not (m == len(row.components) == len(row.factors)) or not row.factors.any():
                bad(place, "as many nodes, components and factors, not all zero, are needed")
            _in_range(row.components, place, bad)
        for i, r in enumerate(self.rigid):
            place = f"rigid[{i}]"
            known(np.append(r.nodes, [r.lead, *([r.turning] if r.turning else [])]), nodes, place, "node")
            _in_range(np.asarray(r.components), place, bad)
            if r.kind not in ("rigid", "mean") or not len(r.nodes):
                bad(place, "rigid or mean, with at least one node")
            if len(r.weights) and (len(r.weights) != len(r.nodes) or not (r.weights >= 0).all() or
                                   not r.weights.any()):
                bad(place, "one weight per node, not negative and not all zero")
        named = [(f"ties[{i}]", (p.slave, p.master)) for i, p in enumerate(self.ties)]
        for place, two in [*named, *((f"contacts[{i}]", (p.slave, p.master)) for i, p in enumerate(self.contacts))]:
            for name in two:
                if name not in self.surfaces:
                    bad(place, f"there is no surface {name!r}")
        for name, history in self.histories.items():
            times = [p[0] for p in history]
            if not history or any(b < a for a, b in zip(times, times[1:], strict=False)):
                bad(f"histories[{name}]", "times that grow are needed")
        for i, w in enumerate(self.warmth):
            self._load(f"warmth[{i}]", w, nodes, ids, kind_of, bad, known)
        for i, s in enumerate(self.steps):
            place = f"steps[{i}]" + (f" ({s.name})" if s.name else "")
            if s.kind not in PROCEDURES:
                bad(place, f"kind: {' | '.join(PROCEDURES)}, got {s.kind!r}")
            if s.after and s.after not in [q.name for q in self.steps[:i] if q.kind == "static"]:
                bad(place, f"no static step {s.after!r} before it")
            if s.kind in ("modes", "buckling") and s.count < 1:
                bad(place, "how many modes or factors?")
            for j, h in enumerate(s.held):
                known(h.nodes, nodes, f"{place}.held[{j}]", "node")
                _in_range(h.components, f"{place}.held[{j}]", bad)
                if not (len(h.nodes) == len(h.components) == len(h.values)) or not np.isfinite(h.values).all():
                    bad(f"{place}.held[{j}]", "as many nodes, components and finite values are needed")
                if h.history and h.history not in self.histories:
                    bad(f"{place}.held[{j}]", f"there is no history {h.history!r}")
            for j, w in enumerate(s.loads):
                self._load(f"{place}.loads[{j}]", w, nodes, ids, kind_of, bad, known)
        text = self.units.mistake()
        if text:
            bad("units", text)
        return out

    @staticmethod
    def _sides(place: str, elements: np.ndarray, sides: np.ndarray, kind_of: dict[int, str], bad: Any) -> None:
        if len(sides) != len(elements):
            bad(place, "one side per element is needed")
            return
        for e, s in zip(elements.tolist(), sides.tolist(), strict=True):
            k = kind_of.get(e)
            if k is None:
                continue
            flat = k[0] in "Q" or k in ("T3", "T6")
            n = 1 if k[0] in "LV" else (2 + int(cell_kind(k).n_vertices) if flat else len(faces(k)))
            if not 0 <= s < n:
                bad(place, f"element {e} ({k}) has the sides 0 to {n - 1}, not {s}")
                return

    def _load(self, place: str, w: LoadData, nodes: np.ndarray, ids: np.ndarray, kind_of: dict[int, str], bad: Any,
              known: Any) -> None:
        shape = {"force": (len(w.nodes), 6), "pressure": (len(w.elements),), "traction": (len(w.elements), 3),
                 "gravity": (1, 3), "spin": (1, 7), "temperature": (len(w.nodes),)}
        if w.kind not in LOADS:
            bad(place, f"kind: {' | '.join(LOADS)}, got {w.kind!r}")
            return
        if w.values.shape != shape[w.kind] or not np.isfinite(w.values).all():
            bad(place, f"finite values of the shape {shape[w.kind]} are needed for {w.kind}, got {w.values.shape}")
        known(w.nodes, nodes, place, "node")
        known(w.elements, ids, place, "element")
        if w.kind in ("pressure", "traction"):
            self._sides(place, w.elements, w.sides, kind_of, bad)
        if w.history and w.history not in self.histories:
            bad(place, f"there is no history {w.history!r}")

    def require(self) -> EngineeringModel:
        """Itself, or :class:`ModelMistake`."""
        found = self.mistakes()
        if found:
            raise ModelMistake(found)
        return self

    # ------------------------------------------------------------------------------------------ keeping
    def to_dict(self) -> dict[str, Any]:
        return {"schema": SCHEMA, **_plain(self)}

    def save(self, path: str | Path) -> Path:
        """As JSON, every number as it is."""
        p = Path(path)
        p.write_text(json.dumps(self.to_dict(), ensure_ascii=False) + "\n", encoding="utf-8")
        return p

    def fingerprint(self) -> str:
        """Digest of everything but the title, the source and the results."""
        d = self.to_dict()
        for k in ("name", "source", "results"):
            d.pop(k)
        return digest(d)


def _in_range(components: np.ndarray, place: str, bad: Any) -> None:
    c = np.asarray(components)
    if c.size and (c.min() < 0 or c.max() > 5):
        bad(place, f"components are 0 to 5, got {int(c[(c < 0) | (c > 5)][0])}")


def _wrong_material(m: Material) -> list[str]:
    if m.kind not in _ELASTIC:
        return [f"kind: {' | '.join(_ELASTIC)}, got {m.kind!r}"]
    out = []
    missing = [v for v in _ELASTIC[m.kind] if v not in m.values]
    if missing:
        return [f"{', '.join(missing)} missing"]
    if m.kind == "isotropic" and not (m.values["E"] > 0.0 and -1.0 < m.values["nu"] < 0.5):
        out.append(f"E above 0 and nu between -1 and 0.5 are needed, got {m.values['E']:g} and {m.values['nu']:g}")
    if m.kind in ("orthotropic", "lamina") and min(m.values[v] for v in _ELASTIC[m.kind] if v[0] in "EG") <= 0.0:
        out.append("moduli above zero are needed")
    elif m.kind in ("orthotropic", "anisotropic"):
        if m.kind == "anisotropic" and m.matrix.shape != (6, 6):
            return [*out, f"a 6 x 6 matrix is needed, got {m.matrix.shape}"]
        D = m.stiffness()
        if not np.isfinite(D).all() or np.linalg.eigvalsh(0.5 * (D + D.T)).min() <= 0.0:
            out.append("its stiffness is not positive definite")
    if not m.density >= 0.0:
        out.append("a density of zero or more is needed")
    if len(m.expansion) not in (0, 3):
        out.append("three numbers for the expansion are needed")
    return out


# ------------------------------------------------------------------------------------------------ plain data and back
_TYPES: dict[str, type] = {c.__name__: c for c in (Units, Nodes, CellBlock, SideSet, Axes, Material, PlyData,
                                                   SectionData, Held,
                                                   LoadData,
                                                   Equation, Rigid, Tie, Contact, Step, ForeignResult,
                                                   EngineeringModel)}


def _plain(v: Any) -> Any:
    if dataclasses.is_dataclass(v) and not isinstance(v, type):
        return {f.name: _plain(getattr(v, f.name)) for f in dataclasses.fields(v)}
    if isinstance(v, np.ndarray):
        return v.tolist() if v.ndim < 2 or v.size else {"shape": list(v.shape)}
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, list | tuple):
        return [_plain(x) for x in v]
    return v.item() if isinstance(v, np.generic) else v


def _back(kind: Any, v: Any, place: str, of: type | None = None) -> Any:
    """``v`` as the annotated type; strict."""
    if isinstance(kind, type) and dataclasses.is_dataclass(kind):
        if not isinstance(v, dict):
            raise ModelMistake([Mistake(place, "a table is needed")])
        fields = {f.name: f for f in dataclasses.fields(kind)}
        odd = [k for k in v if k not in fields]
        if odd:
            raise ModelMistake([Mistake(place, f"no field {odd[0]!r}; there are {', '.join(fields)}")])
        hints = get_type_hints(kind)
        try:
            return kind(**{k: _back(hints[k], x, f"{place}.{k}", fields[k].metadata["of"]) for k, x in v.items()})
        except (TypeError, ValueError) as e:
            if isinstance(e, ModelMistake):
                raise
            raise ModelMistake([Mistake(place, str(e))]) from None
    origin, args = get_origin(kind), get_args(kind)
    if kind is np.ndarray:
        a = np.zeros(v["shape"]) if isinstance(v, dict) else np.asarray(v)
        return a.astype(np.int64) if of is None and a.dtype.kind in "iuf" and "sets" in place else a
    if origin is dict:
        return {str(k): _back(args[1], x, f"{place}[{k}]") for k, x in v.items()}
    if origin is list:
        return [_back(args[0], x, f"{place}[{i}]") for i, x in enumerate(v)]
    if origin is tuple:
        each = args[:1] * len(v) if len(args) == 2 and args[1] is Ellipsis else args
        return tuple(_back(t, x, place) for t, x in zip(each, v, strict=True))
    if kind in (int, float, str, bool):
        if not isinstance(v, kind) and not (kind is float and isinstance(v, int)):
            raise ModelMistake([Mistake(place, f"{kind.__name__} is needed, got {v!r}")])
        return kind(v)
    raise TypeError(f"{place}: {kind}")


def load_model(path: str | Path) -> EngineeringModel:
    """The model that :meth:`EngineeringModel.save` wrote. Another version of the schema, a field that does not exist or
    a wrong type is refused with its place."""
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(d, dict) or d.get("schema") != SCHEMA:
        raise ModelMistake([Mistake("schema", f"version {SCHEMA} is read here, the file has "
                                    f"{d.get('schema') if isinstance(d, dict) else None!r}")])
    d.pop("schema")
    out = _back(EngineeringModel, d, "model")
    assert isinstance(out, EngineeringModel)
    return out


def meanings() -> list[tuple[str, str, str]]:
    """(field, meaning, unit) of the whole description."""
    return [(f"{n}.{f.name}", f.metadata["meaning"], f.metadata["unit"]) for n, c in _TYPES.items()
            for f in dataclasses.fields(c)]


def differences(a: EngineeringModel, b: EngineeringModel, rtol: float = 0.0, leave: Iterable[str] = ("source", "name")
                ) -> list[str]:
    """Places where two models differ. Numbers may differ by ``rtol`` of the largest one of their list; names in
    capitals and small letters are the same; ``leave``: parts that are not compared."""
    out: list[str] = []
    skip = set(leave)

    def compare(p: Any, q: Any, place: str) -> None:
        if isinstance(p, dict) and isinstance(q, dict):
            P, Q = ({k.upper(): v for k, v in d.items()} for d in (p, q))
            for k in sorted(P.keys() | Q.keys()):
                if k.lower() in skip and place == "":
                    continue
                if k not in P or k not in Q:
                    out.append(f"{place}[{k}] is only in the {'second' if k not in P else 'first'}")
                else:
                    compare(P[k], Q[k], f"{place}.{k.lower()}" if place else k.lower())
        elif isinstance(p, list) and isinstance(q, list):
            if len(p) != len(q):
                out.append(f"{place}: {len(p)} and {len(q)} entries")
            elif p and not isinstance(p[0], dict | str):
                try:
                    x, y = np.asarray(p, float), np.asarray(q, float)
                except (TypeError, ValueError):
                    for i, (v, w) in enumerate(zip(p, q, strict=True)):
                        compare(v, w, f"{place}[{i}]")
                    return
                if x.shape != y.shape or (np.abs(x - y) > rtol * max(float(np.abs(x).max(initial=0.0)), 1e-300)).any():
                    out.append(f"{place}: other numbers")
            else:
                for i, (v, w) in enumerate(zip(p, q, strict=True)):
                    compare(v, w, f"{place}[{i}]")
        elif isinstance(p, float | int) and isinstance(q, float | int) and not isinstance(p, bool):
            if abs(p - q) > rtol * max(abs(p), abs(q)):
                out.append(f"{place}: {p!r} and {q!r}")
        elif (p.upper() != q.upper()) if isinstance(p, str) and isinstance(q, str) else p != q:
            out.append(f"{place}: {p!r} and {q!r}")
    compare(_plain(a), _plain(b), "")
    return out
