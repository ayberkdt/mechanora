"""The topology of a CAD part as plain data: vertices, edges, wires, faces, shells and solids with their relations.

    vertex -> edge -> wire -> face -> shell -> solid          (part; assemblies: :mod:`toporlogy.cad.assembly`)

:func:`cad_part` reads them out of an object of the kernel. Every entity is a small frozen record; numbers of others in
it are positions in the tuples of the :class:`CadPart`. Lengths are in millimetres, angles in radians. The kernel's
object stays in :attr:`CadPart.shape` for the queries of :mod:`toporlogy.cad.queries`; nothing outside this package
touches it. Triangles are a different thing and live elsewhere (:mod:`toporlogy.cad.tessellation`).

**Senses.** An edge runs from ``start`` to ``end`` along its curve; a wire uses it forwards (+1) or backwards (-1). A
face has the normal of its surface (+1) or the opposite one (-1) as seen from its part, so that in a solid of positive
volume the normals point out. A closed solid uses each edge twice, in opposite senses; a seam (the line where a cylinder
closes) is used twice by the same face.

**Counts.** With V vertices, E edges without the degenerate ones (the pole of a ball), F faces, L wires, S shells and G
handles: V - E + F - (L - F) - 2 (S - G) = 0 (Euler and Poincaré, in the form that solid modellers use, Mäntylä 1988).
:meth:`CadPart.handles` turns it round."""
from __future__ import annotations

import math
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.measures import agreed, face_integrals, plain, solid_moments, splines_on
from toporlogy.core.digest import digest
from toporlogy.core.mass_properties import MassDistribution
from toporlogy.references import cite

__all__ = ["BrepEdge", "BrepFace", "BrepShell", "BrepSolid", "BrepVertex", "BrepWire", "CadPart", "CurveForm",
           "SurfaceForm", "cad_part", "placement", "placement_error"]

Point = tuple[float, float, float]
SURFACES = ("plane", "cylinder", "cone", "sphere", "torus", "bezier", "bspline", "revolution", "extrusion", "offset",
            "other")
CURVES = ("line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "offset", "other")
ANALYTIC = frozenset(SURFACES[:5])


@dataclass(frozen=True)
class SurfaceForm:
    """The formula behind a face. ``origin``: a point of the plane, of the axis, the tip of a cone, the centre of a ball
    or of a ring; ``axis``: normal of the plane as the surface has it, axis of the others, for a cone from the tip into
    the opening; ``radius`` and ``minor`` of a ring: of its centre line and of its tube; ``angle``: half the opening of
    a cone. Splines: ``degrees`` and ``poles`` in both directions."""

    kind: str
    origin: Point | None = None
    axis: Point | None = None
    radius: float | None = None
    minor: float | None = None
    angle: float | None = None
    degrees: tuple[int, int] | None = None
    poles: tuple[int, int] | None = None


@dataclass(frozen=True)
class CurveForm:
    """The formula behind an edge; ``origin`` and ``axis``: a point and the direction of a line, the centre and the
    normal of a circle."""

    kind: str
    origin: Point | None = None
    axis: Point | None = None
    radius: float | None = None
    minor: float | None = None
    degree: int | None = None
    poles: int | None = None


@dataclass(frozen=True)
class BrepVertex:
    id: int
    point: Point
    tolerance: float


@dataclass(frozen=True)
class BrepEdge:
    """``degenerate``: a point that the kernel keeps as an edge without length (pole of a ball, tip of a cone)."""

    id: int
    form: CurveForm
    start: int | None
    end: int | None
    length: float
    range: tuple[float, float]
    degenerate: bool
    tolerance: float

    @property
    def closed(self) -> bool:
        return self.start is not None and self.start == self.end


@dataclass(frozen=True)
class BrepWire:
    """``edges``: number and sense of each use, in the order of travel where the kernel knows one."""

    id: int
    edges: tuple[tuple[int, int], ...]
    closed: bool


@dataclass(frozen=True)
class BrepFace:
    """``wires[0]`` is the outer one, the others are the borders of openings. ``inside``: on the side of the axis (of
    the centre, of the tube) is material, as for a shaft; ``False`` for a hole; ``None`` for planes and free surfaces.
    ``uv``: the range of the surface's own coordinates; for a cylinder the angle and the way along the axis.
    ``wire_senses``: how the face uses each wire; :meth:`CadPart.loops` puts the senses together."""

    id: int
    form: SurfaceForm
    wires: tuple[int, ...]
    wire_senses: tuple[int, ...]
    sense: int
    area: float
    area_error: float
    centre: Point
    uv: tuple[float, float, float, float]
    inside: bool | None
    tolerance: float
    name: str | None = None
    colour: tuple[float, float, float] | None = None

    @property
    def kind(self) -> str:
        return self.form.kind

    @property
    def turn(self) -> float | None:
        """How far a surface of revolution goes round its axis (2π: all the way)."""
        return self.uv[1] - self.uv[0] if self.form.kind in ("cylinder", "cone", "sphere", "torus") else None


@dataclass(frozen=True)
class BrepShell:
    id: int
    faces: tuple[tuple[int, int], ...]
    closed: bool


@dataclass(frozen=True)
class BrepSolid:
    """``shells[0]`` is the outer one, the others are cavities."""

    id: int
    shells: tuple[int, ...]
    name: str | None = None


@dataclass(frozen=True, eq=False)
class CadPart:
    """One part of a drawing. ``material`` and ``density`` (kg/m³) are what the file says, or nothing."""

    name: str
    vertices: tuple[BrepVertex, ...]
    edges: tuple[BrepEdge, ...]
    wires: tuple[BrepWire, ...]
    faces: tuple[BrepFace, ...]
    shells: tuple[BrepShell, ...]
    solids: tuple[BrepSolid, ...]
    shape: Any = field(repr=False)
    colour: tuple[float, float, float] | None = None
    material: str | None = None
    density: float | None = None
    parts_of_shape: Any = field(default=None, repr=False)               # kernel objects of the entities, by kind

    # ------------------------------------------------------------------------------------------ relations
    @cached_property
    def edge_faces(self) -> tuple[tuple[int, ...], ...]:
        """Faces at each edge, once for every use: a seam names its face twice."""
        out: list[list[int]] = [[] for _ in self.edges]
        for f in self.faces:
            for w in f.wires:
                for e, _ in self.wires[w].edges:
                    out[e].append(f.id)
        return tuple(tuple(x) for x in out)

    @cached_property
    def face_edges(self) -> tuple[tuple[int, ...], ...]:
        return tuple(tuple(dict.fromkeys(e for w in f.wires for e, _ in self.wires[w].edges)) for f in self.faces)

    @cached_property
    def vertex_edges(self) -> tuple[tuple[int, ...], ...]:
        out: list[list[int]] = [[] for _ in self.vertices]
        for e in self.edges:
            for v in dict.fromkeys((e.start, e.end)):
                if v is not None:
                    out[v].append(e.id)
        return tuple(tuple(x) for x in out)

    @cached_property
    def face_solids(self) -> tuple[tuple[int, ...], ...]:
        """The solids of each face: one, two where solids share it, none for a loose face."""
        out: list[list[int]] = [[] for _ in self.faces]
        for s in self.solids:
            for h in s.shells:
                for f, _ in self.shells[h].faces:
                    out[f].append(s.id)
        return tuple(tuple(x) for x in out)

    def loops(self, face: int) -> tuple[tuple[tuple[int, int], ...], ...]:
        """The borders of a face as they are seen from outside the material: edges in the order of travel, each with +1
        when it is walked along its own direction, the face always on the left. The first one is the outer border."""
        f, out = self.faces[face], []
        for w, s in zip(f.wires, f.wire_senses, strict=True):
            turn = s * f.sense
            uses = [(e, k * turn) for e, k in self.wires[w].edges]
            out.append(tuple(uses if turn > 0 else uses[::-1]))
        return tuple(out)

    def neighbours(self, face: int) -> tuple[int, ...]:
        """Faces that share an edge with this one."""
        return tuple(sorted({g for e in self.face_edges[face] for g in self.edge_faces[e] if g != face}))

    def common_edges(self, a: int, b: int) -> tuple[int, ...]:
        return tuple(e for e in self.face_edges[a] if a != b and b in self.edge_faces[e])

    def solid_faces(self, solid: int) -> tuple[int, ...]:
        return tuple(f for h in self.solids[solid].shells for f, _ in self.shells[h].faces)

    # ------------------------------------------------------------------------------------------ counts
    @property
    def counts(self) -> dict[str, int]:
        lengths = {k: len(getattr(self, k)) for k in ("vertices", "wires", "faces", "shells", "solids")}
        return {**lengths, "edges": sum(not e.degenerate for e in self.edges)}

    @property
    def closed(self) -> bool:
        """There is a solid, no loose face, and every edge is used twice."""
        return bool(self.solids) and all(self.face_solids) and all(h.closed for h in self.shells) \
            and all(len(f) == 2 for e, f in zip(self.edges, self.edge_faces, strict=True) if not e.degenerate)

    @cite("mantyla_1988", note="Euler and Poincaré with loops, shells and handles")
    def handles(self) -> int:
        """G of the formula of Euler and Poincaré: how many tunnels go through the part. Wires of a face that meet at a
        vertex, such as a circle that touches the outline, are one border of it."""
        n = self.counts

        def borders(f: BrepFace) -> int:
            groups: list[set[int]] = []
            for w in f.wires:
                here = {v for e, _ in self.wires[w].edges for v in (self.edges[e].start, self.edges[e].end)
                        if v is not None}
                groups = [here.union(*(g for g in groups if g & here)), *(g for g in groups if not g & here)]
            return len(groups)
        inner = sum(borders(f) - 1 for f in self.faces if len(f.wires) > 1)
        twice = 2 * n["shells"] - (n["vertices"] - n["edges"] + n["faces"] - inner)
        if not self.closed or twice % 2:
            raise ValueError("handles are counted on closed solids whose shells have no edge or vertex in common")
        return twice // 2

    # ------------------------------------------------------------------------------------------ measures
    @property
    def area(self) -> float:
        return math.fsum(f.area for f in self.faces)

    @cached_property
    def _solids(self) -> tuple[tuple[MassDistribution, float], ...]:
        return tuple(self._measured(s.id) for s in self.solids)

    @property
    def solid_volumes(self) -> tuple[MassDistribution, ...]:
        """Volume, centre and second moments of each solid for the density 1 (mm³, mm, mm⁵). A solid that is turned
        inside out has a negative volume."""
        return tuple(m for m, _ in self._solids)

    @property
    def volume(self) -> float:
        return math.fsum(m.mass for m in self.solid_volumes)

    @cached_property
    def errors(self) -> dict[str, float]:
        """How far ``area`` (mm²) and ``volume`` (mm³) can be off: the error of the integration, and what the faces
        leave open or cover twice where they meet, which is the tolerance of an edge times its length on each of its
        faces."""
        open_strip = math.fsum(e.tolerance * e.length * len(f)
                               for e, f in zip(self.edges, self.edge_faces, strict=True))
        half = 0.5 * float(np.linalg.norm(self.box[1] - self.box[0]))
        return {"area": math.fsum(f.area_error for f in self.faces) + open_strip,
                "volume": math.fsum(e for _, e in self._solids) + open_strip * half / 3.0}

    def _measured(self, solid: int) -> tuple[MassDistribution, float]:
        uses = [u for h in self.solids[solid].shells for u in self.shells[h].faces]
        shape = self.parts_of_shape["solids"][solid]
        if all(plain(self.faces[f].kind, self._edge_kinds(f)) for f, _ in uses):
            m = _volume(shape)
            return m, 1e-13 * abs(m.mass)
        if all(agreed(self.faces[f].kind) or plain(self.faces[f].kind, self._edge_kinds(f)) for f, _ in uses):
            m, n = _volume(shape), _volume(shape, 1e-10)
            apart = np.abs(m.second - n.second).max() / max(abs(np.trace(m.second)), 1e-300)
            if max(abs(m.mass - n.mass) / abs(m.mass), apart) <= 1e-9:
                return n, abs(m.mass - n.mass) + 1e-13 * abs(m.mass)
        o = 0.5 * (self.box[0] + self.box[1])
        V, first, second, error = solid_moments([self.parts_of_shape["faces"][f] for f, _ in uses],
                                                [self.faces[f].sense for f, _ in uses], o)
        c = first / V
        return MassDistribution(V, o + c, second - V * np.outer(c, c)), error

    def _edge_kinds(self, face: int) -> set[str]:
        own = {self.edges[e].form.kind for e in self.face_edges[face] if not self.edges[e].degenerate}
        shape = self.parts_of_shape["faces"][face]
        if self.faces[face].kind in ROUND and own <= {"line", "circle"} and splines_on(shape):
            own.add("fitted")
        return own

    def mass(self, density: float = 1.0) -> MassDistribution:
        """Mass, centre and second moments of all solids together; ``density``: mass per mm³."""
        if not self.solids:
            raise ValueError(f"{self.name}: a part without a solid has no mass")
        total = self.solid_volumes[0]
        for m in self.solid_volumes[1:]:
            total = total + m
        return MassDistribution(total.mass * density, total.centre, total.second * density)

    @cached_property
    def box(self) -> tuple[np.ndarray, np.ndarray]:
        """Corners of the smallest box along the axes, to the kernel's tolerance."""
        K = occ()
        b = K.Bnd_Box()
        K.BRepBndLib.AddOptimal_s(self.shape, b, False, False)
        if b.IsVoid():
            raise ValueError(f"{self.name}: nothing is in this part")
        lo, hi = b.CornerMin(), b.CornerMax()
        gap = b.GetGap()
        return (np.array([lo.X(), lo.Y(), lo.Z()]) + gap, np.array([hi.X(), hi.Y(), hi.Z()]) - gap)

    @cached_property
    def fingerprint(self) -> str:
        """A short name for the geometry, the same for equal measures to nine digits, whatever file it came from."""
        def r(x: Any) -> Any:
            return None if x is None else [float(f"{v:.8e}") if abs(v) > 1e-9 else 0.0 for v in np.ravel(x)]
        rows = sorted([[f.kind, *r(f.area), *r(f.centre), *(r(f.form.radius) or [])] for f in self.faces], key=str)
        return digest(self.counts, rows, r(sorted(e.length for e in self.edges)))

    # ------------------------------------------------------------------------------------------ copies
    def moved(self, T: Any) -> CadPart:
        """The part under the rigid motion x -> R x + t, given as a 4 × 4 matrix."""
        K = occ()
        shape = K.BRepBuilderAPI_Transform(self.shape, _trsf(T), True).Shape()
        return self._again(shape)

    def _again(self, shape: Any) -> CadPart:
        """The same part with another object of the kernel that has the same entities in the same order."""
        new = cad_part(shape, self.name)
        if new.counts != self.counts:
            raise ValueError(f"{self.name}: the entities changed with the shape")
        faces = tuple(replace(f, name=o.name, colour=o.colour) for f, o in zip(new.faces, self.faces, strict=True))
        solids = tuple(replace(s, name=o.name) for s, o in zip(new.solids, self.solids, strict=True))
        return replace(new, faces=faces, solids=solids, colour=self.colour, material=self.material,
                       density=self.density)

    def named(self, names: dict[int, str]) -> CadPart:
        """The same part with names on some faces."""
        bad = [k for k in names if not 0 <= k < len(self.faces)]
        if bad or len(set(names.values())) != len(names):
            raise ValueError(f"no such faces: {bad}" if bad else "a name is given twice")
        return replace(self, faces=tuple(replace(f, name=names.get(f.id, f.name)) for f in self.faces))

    def faces_called(self, name: str) -> tuple[int, ...]:
        """The faces with a name, or with the name and a number, "top (1)", "top (2)", where one came out in pieces."""
        return tuple(f.id for f in self.faces if f.name is not None and (
            f.name == name or f.name[:len(name) + 2] == f"{name} (" and f.name[-1] == ")"))

    def face(self, name: str | int) -> BrepFace:
        if isinstance(name, int):
            return self.faces[name]
        found = [f for f in self.faces if f.name == name]
        if len(found) != 1:
            raise KeyError(f"{self.name} has {len(found)} faces called {name!r}")
        return found[0]


# ------------------------------------------------------------------------------------------------ rigid motions
def placement(R: Any = None, t: Any = (0.0, 0.0, 0.0)) -> np.ndarray:
    """The 4 × 4 matrix of x -> R x + t."""
    T = np.eye(4)
    T[:3, :3] = np.eye(3) if R is None else np.asarray(R, float)
    T[:3, 3] = np.asarray(t, float)
    if placement_error(T) > 1e-9:
        raise ValueError("R must be a rotation")
    return T


def placement_error(T: Any) -> float:
    """How far a 4 × 4 matrix is from a rigid motion."""
    T = np.asarray(T, float)
    if T.shape != (4, 4) or not np.isfinite(T).all():
        return math.inf
    R = T[:3, :3]
    return float(max(np.abs(R @ R.T - np.eye(3)).max(), abs(np.linalg.det(R) - 1.0), np.abs(T[3] - (0, 0, 0, 1)).max()))


def _trsf(T: Any) -> Any:
    if placement_error(T) > 1e-9:
        raise ValueError("a rigid motion is a 4 × 4 matrix with a rotation in it")
    K, T = occ(), np.asarray(T, float)
    out = K.gp_Trsf()
    out.SetValues(*(float(v) for v in T[:3].ravel()))
    return out


# ------------------------------------------------------------------------------------------------ out of the kernel
def _xyz(p: Any) -> Point:
    return (p.X(), p.Y(), p.Z())


def _walk(shape: Any, kind: Any, avoid: Any = None) -> Iterator[Any]:
    K = occ()
    e = K.TopExp_Explorer(shape, kind) if avoid is None else K.TopExp_Explorer(shape, kind, avoid)
    while e.More():
        yield e.Current()
        e.Next()


def _children(shape: Any) -> Iterator[Any]:
    it = occ().TopoDS_Iterator(shape)
    while it.More():
        yield it.Value()
        it.Next()


class _Numbers:
    """Entities in the order in which they are met. The kernel shares them; two are the same when it says so."""

    def __init__(self, shapes: Iterator[Any]) -> None:
        self.shapes: list[Any] = []
        self._by_hash: dict[int, list[int]] = {}
        for s in shapes:
            if self.find(s) is None:
                self._by_hash.setdefault(hash(s), []).append(len(self.shapes))
                self.shapes.append(s)

    def find(self, shape: Any) -> int | None:
        return next((i for i in self._by_hash.get(hash(shape), ()) if self.shapes[i].IsSame(shape)), None)

    def __getitem__(self, shape: Any) -> int:
        i = self.find(shape)
        if i is None:
            raise KeyError("this entity does not belong to the part")
        return i


def _volume(solid: Any, adaptive: float | None = None) -> MassDistribution:
    """By the kernel's plain or its adaptive rule (:mod:`toporlogy.cad.measures` says where they can be believed)."""
    K = occ()
    p = K.GProp_GProps()
    if adaptive is None:
        K.BRepGProp.VolumeProperties_s(solid, p)
    else:
        K.BRepGProp.VolumeProperties_s(solid, p, adaptive, False, False)
    m = p.MatrixOfInertia()                                                                       # about the centre
    J = np.array([[m.Value(i, j) for j in (1, 2, 3)] for i in (1, 2, 3)])
    return MassDistribution.from_inertia(p.Mass(), np.array(_xyz(p.CentreOfMass())), 0.5 * (J + J.T))


ROUND = ("cylinder", "cone", "sphere", "torus")
_CURVE_NAME = {"beziercurve": "bezier", "bsplinecurve": "bspline", "offsetcurve": "offset", "othercurve": "other"}
_SURFACE_NAME = {"beziersurface": "bezier", "bsplinesurface": "bspline", "surfaceofrevolution": "revolution",
                 "surfaceofextrusion": "extrusion", "offsetsurface": "offset", "othersurface": "other"}


def _curve_form(c: Any) -> CurveForm:
    raw = str(c.GetType()).rsplit("_", 1)[-1].lower()
    kind = _CURVE_NAME.get(raw, raw)
    if kind == "line":
        g = c.Line()
        return CurveForm(kind, _xyz(g.Location()), _xyz(g.Direction()))
    if kind == "circle":
        g = c.Circle()
        return CurveForm(kind, _xyz(g.Location()), _xyz(g.Axis().Direction()), g.Radius())
    if kind == "ellipse":
        g = c.Ellipse()
        return CurveForm(kind, _xyz(g.Location()), _xyz(g.Axis().Direction()), g.MajorRadius(), g.MinorRadius())
    if kind in ("bezier", "bspline"):
        return CurveForm(kind, degree=c.Degree(), poles=c.NbPoles())
    return CurveForm(kind)


def _foot(origin: Any, axis: Any, p: Any) -> Point:
    """The point of an axis that is nearest to p."""
    o, a = np.asarray(origin, float), np.asarray(axis, float)
    q = o + ((np.asarray(p, float) - o) @ a) * a
    return (float(q[0]), float(q[1]), float(q[2]))


def _surface_kind(s: Any) -> str:
    raw = str(s.GetType()).rsplit("_", 1)[-1].lower()
    return _SURFACE_NAME.get(raw, raw)


def _area(face: Any, kind: str, border: set[str]) -> tuple[float, float, Point]:
    """Area, its error and the centre of a face."""
    K, g, h = occ(), None, None
    if plain(kind, border) or agreed(kind):
        g = K.GProp_GProps()
        K.BRepGProp.SurfaceProperties_s(face, g)
        if agreed(kind):
            h = K.GProp_GProps()
            K.BRepGProp.SurfaceProperties_s(face, h, 1e-10, False)
            g = h if abs(g.Mass() - h.Mass()) <= 1e-9 * abs(h.Mass()) else None
    if g is not None:
        area, error, c = abs(g.Mass()), (1e-13 if h is None else 1e-9) * abs(g.Mass()), np.array(_xyz(g.CentreOfMass()))
    else:
        m = face_integrals(face)
        area, error, c = m.area, m.error[0], m.origin + m.area_first / (m.area or 1.0)
    b = K.Bnd_Box()
    K.BRepBndLib.Add_s(face, b, False)
    if not b.IsVoid():                                                # an area near zero has no centre worth its name
        lo, hi = np.array(_xyz(b.CornerMin())), np.array(_xyz(b.CornerMax()))
        c = np.clip(c, lo, hi) if area > 1e-12 * float((hi - lo) @ (hi - lo)) else 0.5 * (lo + hi)
    return area, error, (float(c[0]), float(c[1]), float(c[2]))


def _surface_form(s: Any, centre: Point) -> SurfaceForm:
    kind = _surface_kind(s)
    if kind == "plane":
        g = s.Plane()
        n = np.array(_xyz(g.Axis().Direction())) * (1.0 if g.Position().Direct() else -1.0)
        c = np.asarray(centre)
        q = c - ((c - np.array(_xyz(g.Location()))) @ n) * n
        return SurfaceForm(kind, (float(q[0]), float(q[1]), float(q[2])), (float(n[0]), float(n[1]), float(n[2])))
    if kind == "cylinder":
        g = s.Cylinder()
        a = _xyz(g.Axis().Direction())
        return SurfaceForm(kind, _foot(_xyz(g.Location()), a, centre), a, g.Radius())
    if kind == "cone":
        g = s.Cone()
        w, d = g.SemiAngle(), _xyz(g.Axis().Direction())
        return SurfaceForm(kind, _xyz(g.Apex()), d if w > 0.0 else (-d[0], -d[1], -d[2]), angle=abs(w))
    if kind == "sphere":
        g = s.Sphere()
        return SurfaceForm(kind, _xyz(g.Location()), radius=g.Radius())
    if kind == "torus":
        g = s.Torus()
        return SurfaceForm(kind, _xyz(g.Location()), _xyz(g.Axis().Direction()), g.MajorRadius(), g.MinorRadius())
    if kind in ("bezier", "bspline"):
        return SurfaceForm(kind, degrees=(s.UDegree(), s.VDegree()), poles=(s.NbUPoles(), s.NbVPoles()))
    return SurfaceForm(kind)


def _from_axis(form: SurfaceForm, p: np.ndarray) -> np.ndarray:
    """From the axis, the centre or the middle of the tube to p."""
    o = np.asarray(form.origin, float)
    if form.kind == "sphere":
        return p - o
    a = np.asarray(form.axis, float)
    r = (p - o) - ((p - o) @ a) * a
    if form.kind != "torus":
        return r
    n = np.linalg.norm(r)
    return p - (o + (form.radius or 0.0) * r / n) if n > 0.0 else r


def _inside(s: Any, form: SurfaceForm, uv: tuple[float, ...], sense: int) -> bool | None:
    if form.kind not in ("cylinder", "cone", "sphere", "torus"):
        return None
    K = occ()
    p = K.BRepLProp_SLProps(s, 0.5 * (uv[0] + uv[1]), 0.5 * (uv[2] + uv[3]), 1, 1e-9)
    if not p.IsNormalDefined():
        return None
    n = np.array(_xyz(p.Normal())) * sense
    return bool(n @ _from_axis(form, np.array(_xyz(p.Value()))) > 0.0)


def cad_part(shape: Any, name: str = "part") -> CadPart:
    """The entities of an object of the kernel and their relations."""
    K = occ()
    E, forward = K.TopAbs_ShapeEnum, K.TopAbs_Orientation.TopAbs_FORWARD
    back, straight = K.TopAbs_Orientation.TopAbs_REVERSED, (forward, K.TopAbs_Orientation.TopAbs_REVERSED)
    if shape is None or shape.IsNull():
        raise ValueError(f"{name}: there is no shape")
    kinds = {"vertices": E.TopAbs_VERTEX, "edges": E.TopAbs_EDGE, "wires": E.TopAbs_WIRE, "faces": E.TopAbs_FACE,
             "shells": E.TopAbs_SHELL, "solids": E.TopAbs_SOLID}
    index = {k: _Numbers(_walk(shape, e)) for k, e in kinds.items()}

    def sense(s: Any) -> int:
        return -1 if s.Orientation() == back else 1
    vertices = tuple(BrepVertex(i, _xyz(K.BRep_Tool.Pnt_s(v)), K.BRep_Tool.Tolerance_s(v))
                     for i, v in enumerate(map(K.as_vertex, index["vertices"].shapes)))
    edges = []
    for i, raw in enumerate(index["edges"].shapes):
        e = K.as_edge(raw.Oriented(forward))
        first, last = K.TopExp.FirstVertex_s(e, True), K.TopExp.LastVertex_s(e, True)
        ends = tuple(None if v.IsNull() else index["vertices"][v] for v in (first, last))
        tol = K.BRep_Tool.Tolerance_s(e)
        if K.BRep_Tool.Degenerated_s(e):
            edges.append(BrepEdge(i, CurveForm("other"), ends[0], ends[1], 0.0, (0.0, 0.0), True, tol))
            continue
        c = K.BRepAdaptor_Curve(e)
        rng = (c.FirstParameter(), c.LastParameter())
        form = _curve_form(c)
        length = K.GCPnts_AbscissaPoint.Length_s(c, 1e-10) if form.kind not in ("line", "circle") else \
            abs(rng[1] - rng[0]) * (1.0 if form.kind == "line" else form.radius or 0.0)
        edges.append(BrepEdge(i, form, ends[0], ends[1], length, rng, False, tol))
    wires, wire_of = [], index["wires"]
    for i, w in enumerate(wire_of.shapes):
        uses = [(index["edges"][e], sense(e)) for e in _children(w.Oriented(forward)) if e.Orientation() in straight]
        wires.append(BrepWire(i, _in_order(uses, edges), bool(K.BRep_Tool.IsClosed_s(w))))
    faces = []
    for i, raw in enumerate(index["faces"].shapes):
        f = K.as_face(raw)
        surface = K.BRepAdaptor_Surface(f, True)
        uv = tuple(float(v) for v in K.BRepTools.UVBounds_s(f))
        outer = K.BRepTools.OuterWire_s(f)
        used = [(wire_of[w], sense(w)) for w in _children(f.Oriented(forward)) if w.ShapeType() == E.TopAbs_WIRE]
        used.sort(key=lambda w: outer.IsNull() or w[0] != wire_of.find(outer))
        border = {edges[e].form.kind for w, _ in used for e, _ in wires[w].edges if not edges[e].degenerate}
        if _surface_kind(surface) in ROUND and border <= {"line", "circle"} and splines_on(f):
            border.add("fitted")
        area, error, centre = _area(f, _surface_kind(surface), border)
        shaped = _surface_form(surface, centre)
        faces.append(BrepFace(i, shaped, tuple(w for w, _ in used), tuple(s for _, s in used), sense(raw), area,
                              error, centre, (uv[0], uv[1], uv[2], uv[3]),
                              _inside(surface, shaped, uv, sense(raw)), K.BRep_Tool.Tolerance_s(f)))
    shells = [BrepShell(i, tuple((index["faces"][f], sense(f)) for f in _children(h) if f.ShapeType() == E.TopAbs_FACE),
                        bool(K.BRep_Tool.IsClosed_s(h))) for i, h in enumerate(index["shells"].shapes)]
    solids = []
    for i, s in enumerate(index["solids"].shapes):
        own = [index["shells"][h] for h in _children(s) if h.ShapeType() == E.TopAbs_SHELL]
        outer = K.BRepClass3d.OuterShell_s(K.as_solid(s)) if len(own) > 1 else None
        own.sort(key=lambda h: outer is not None and not outer.IsNull() and h != index["shells"].find(outer))
        solids.append(BrepSolid(i, tuple(own)))
    return CadPart(name, vertices, tuple(edges), tuple(wires), tuple(faces), tuple(shells), tuple(solids), shape,
                   parts_of_shape={k: tuple(v.shapes) for k, v in index.items()})


def _in_order(uses: Sequence[tuple[int, int]], edges: Sequence[BrepEdge]) -> tuple[tuple[int, int], ...]:
    """The uses of a wire so that each begins where the one before ended, if they can be put so."""
    left, out = list(uses), []
    if len(left) < 3:
        return tuple(left)
    def ends(u: tuple[int, int]) -> tuple[int | None, int | None]:
        e = edges[u[0]]
        return (e.start, e.end) if u[1] > 0 else (e.end, e.start)
    out.append(left.pop(0))
    while left:
        at = ends(out[-1])[1]
        k = next((i for i, u in enumerate(left) if at is not None and ends(u)[0] == at), None)
        if k is None:
            return tuple(uses)
        out.append(left.pop(k))
    return tuple(out)
