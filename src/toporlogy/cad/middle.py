"""The middle surface of a thin part: one sheet for each wall, trimmed by the part and joined where walls meet.

    m = middle_of(part)
    m.surface                                    # a CadPart of faces that hang together along their edges
    m.at(3, points)                              # thickness and offset of the wall behind face 3, at places on it
    m.rest, m.notes                              # what is no wall, and what was left open

**Walls** are pairs of surfaces back to back (:mod:`toporlogy.cad.walls`) that are thin and have a middle by formula:
planes, also with a small angle between them; cylinders and cones about one axis, also of different opening; balls
about one centre; rings about one circle. Free-form skins have none and are named in ``notes``.

**The sheet of a wall.** Its middle surface is drawn far beyond the wall and cut with the solid, so that the middle of a
web runs through the plate it stands on up to where that ends. All sheets are then cut with each other. A piece is
kept when, from most of its places, the surface of the part lies as far above as below on the two sides of its wall.
What sticks out beyond the middle of another wall fails this and goes; the piece between the plate's surface and its
middle belongs to the web and stays, so that the two hang together.

**Walls that go over into each other** without an edge, as the flat and the bent part of a folded sheet, have middles
that touch along a line instead of crossing. They are cut there first, across the wall.

**Walls of different thickness with one common side** would have middles beside each other. They get one sheet, the
middle of the thinnest, and the others stand off it: ``at`` gives the offset of their middle, along the normal of the
sheet, for the section of a shell.

**What is not a wall stays solid** and is not in the sheet: ``rest`` is its share of the volume. Round inner corners
count there too."""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from functools import cached_property
from itertools import combinations
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, SurfaceForm, cad_part
from toporlogy.cad.queries import at_edge, at_face
from toporlogy.cad.sheets import Sheet, Surfaces
from toporlogy.cad.tessellation import triangles_of
from toporlogy.cad.walls import Wall, places_on, walls, ways_through

__all__ = ["MiddleSurface", "MiddleWall", "NotThin", "middle_of"]

TAPER = math.radians(15.0)
"""Largest angle between the two sides of a wall."""
STEP = 3.0
"""A wall that is up to this many times as thick as its neighbour with one side in common lies in the same sheet."""
WIDE = 10.0
"""A wall that is less than this many times as wide as thick is named in the notes."""
BAR = 1.3
"""What is less than this many times as wide as thick is no wall."""
_KEPT = 0.25


class NotThin(ValueError):
    """There is no wall that has a middle surface."""


@dataclass(frozen=True, eq=False)
class MiddleWall:
    """A wall of the part: ``above`` and ``below``, the forms of its two sides seen along the normal of the sheet;
    ``faces`` of the solid there; ``wall``: as :func:`~toporlogy.cad.walls.walls` found it."""

    wall: Wall
    above: SurfaceForm
    below: SurfaceForm
    faces: tuple[tuple[int, ...], tuple[int, ...]]
    form: SurfaceForm
    up: int


@dataclass(frozen=True, eq=False)
class AtMiddle:
    """At places on the sheet: ``thickness`` across it; ``offset`` of the middle of the wall along ``normal``;
    ``stretch``: area of the wall's middle over that of the sheet, 1 where the two are the same; ``sides`` (n, 2): the
    same for the side above and the one below."""

    thickness: np.ndarray
    offset: np.ndarray
    normal: np.ndarray
    stretch: np.ndarray
    sides: np.ndarray


@dataclass(frozen=True, eq=False)
class MiddleSurface:
    """``surface``: the sheet; ``wall_of[face]``: number in ``walls`` of the wall behind each of its faces; ``rest``:
    the share of the volume of the part that is in no wall, negative when walls overlap more than that at their joints;
    ``notes``: what is left open; ``fillets[a, b]`` (a < b): radii of the round inner corners between two walls, which
    are not in the sheet."""

    part: CadPart
    surface: CadPart
    walls: tuple[MiddleWall, ...]
    wall_of: tuple[int, ...]
    rest: float
    notes: tuple[str, ...]
    fillets: dict[tuple[int, int], tuple[float, ...]]

    def at(self, face: int, points: Any) -> AtMiddle:
        w = self.walls[self.wall_of[face]]
        P = np.atleast_2d(np.asarray(points, float))
        n = w.up * _normal(w.form, P)
        a, b = _way(w.above, P, n), _way(w.below, P, -n)
        e = 0.5 * (a - b)
        bend = w.up * _bends(w.form, P)

        def area(d: np.ndarray) -> np.ndarray:
            return np.asarray((1.0 + bend[:, 0] * d) * (1.0 + bend[:, 1] * d))
        return AtMiddle(a + b, e, n, area(e), np.stack([area(a), area(-b)], axis=1))

    @cached_property
    def widths(self) -> tuple[float, ...]:
        """How wide the wall behind each face is: twice the area over its border, flat and bent parts together."""
        return tuple(_widths(self.surface, [self.walls[w].form for w in self.wall_of]).tolist())

    def bends(self, face: int) -> np.ndarray:
        """(2,) the principal curvatures at the middle of a face."""
        q = at_face(self.surface, face, np.asarray(self.surface.faces[face].centre)[None]).point
        return _bends(self.walls[self.wall_of[face]].form, q)[0]

    @property
    def joints(self) -> dict[int, tuple[int, ...]]:
        """The edges where three or more faces of the sheet meet, or two at an angle, and their faces."""
        return {e: f for e, f in enumerate(self.surface.edge_faces) if len(set(f)) > 1}


# ------------------------------------------------------------------------------------------------ forms
def _unit(v: np.ndarray) -> np.ndarray:
    return np.asarray(v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-300))


def _vec(v: Any) -> np.ndarray:
    return np.asarray(v if v is not None else (0.0, 0.0, 1.0), float)


def _triple(v: np.ndarray) -> tuple[float, float, float]:
    return float(v[0]), float(v[1]), float(v[2])


def _normal(f: SurfaceForm, P: np.ndarray) -> np.ndarray:
    """The normal of the surface through P: along the axis of a plane, away from the axis or the centre otherwise."""
    o, a = _vec(f.origin), _vec(f.axis)
    if f.kind == "plane":
        return np.tile(a, (len(P), 1))
    d = P - o
    if f.kind == "sphere":
        return _unit(d)
    e = _unit(d - (d @ a)[:, None] * a)
    if f.kind == "cylinder":
        return e
    if f.kind == "cone":
        return math.cos(f.angle or 0.0) * e - math.sin(f.angle or 0.0) * a
    return _unit(d - (f.radius or 0.0) * e)


def _bends(f: SurfaceForm, P: np.ndarray) -> np.ndarray:
    """The two curvatures, positive where the surface bends away from :func:`_normal`."""
    out = np.zeros((len(P), 2))
    if f.kind == "plane":
        return out
    if f.kind == "sphere":
        return out + 1.0 / (f.radius or 1.0)
    o, a = _vec(f.origin), _vec(f.axis)
    d = P - o
    r = np.linalg.norm(d - (d @ a)[:, None] * a, axis=1)
    if f.kind == "torus":
        out[:, 0], out[:, 1] = 1.0 / (f.minor or 1.0), (r - (f.radius or 0.0)) / (f.minor or 1.0) / r
    else:
        out[:, 0] = math.cos(f.angle or 0.0) / r
    return out


def _way(f: SurfaceForm, P: np.ndarray, n: np.ndarray) -> np.ndarray:
    """How far it is from P along n to the surface; the nearest crossing."""
    o, a = _vec(f.origin), _vec(f.axis)
    d = P - o
    if f.kind == "plane":
        return np.asarray(-(d @ a) / (n @ a))
    if f.kind == "torus":
        e = _unit(d - (d @ a)[:, None] * a)
        r = d - (f.radius or 0.0) * e
        return np.abs(np.linalg.norm(r, axis=1) - (f.minor or 0.0))               # n runs along the radius of the tube
    if f.kind == "sphere":
        A, B, C = np.ones(len(P)), np.einsum("ni,ni->n", d, n), np.einsum("ni,ni->n", d, d) - (f.radius or 0.0) ** 2
    else:
        k = 0.0 if f.kind == "cylinder" else math.tan(f.angle or 0.0) ** 2
        da, na = d @ a, n @ a
        dp, np_ = d - da[:, None] * a, n - na[:, None] * a
        A = np.einsum("ni,ni->n", np_, np_) - k * na ** 2
        B = np.einsum("ni,ni->n", dp, np_) - k * da * na
        C = np.einsum("ni,ni->n", dp, dp) - k * da ** 2 - (0.0 if k else (f.radius or 0.0) ** 2)
    root = np.sqrt(np.maximum(B * B - A * C, 0.0))
    flat = np.abs(A) < 1e-14
    s = np.where(flat, -C / np.where(np.abs(B) < 1e-300, 1e-300, 2 * B), 0.0)
    q = np.stack([(-B - root) / np.where(flat, 1.0, A), (-B + root) / np.where(flat, 1.0, A)])
    q = np.where(q < -1e-9 * np.linalg.norm(d, axis=1), np.inf, q)
    return np.asarray(np.where(flat, s, q.min(axis=0)))


def _meridian(s: Sheet, o: np.ndarray, a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A surface about the axis (o, a) as a line in the half plane (z, r): a point and a direction."""
    z = float((s.origin - o) @ a)
    if s.kind == "plane":
        return np.array([z, 0.0]), np.array([0.0, 1.0])
    if s.kind == "cylinder":
        return np.array([z, s.form.radius or 0.0]), np.array([1.0, 0.0])
    w, way = s.form.angle or 0.0, 1.0 if float(s.axis @ a) > 0 else -1.0
    return np.array([z, 0.0]), np.array([way * math.cos(w), math.sin(w)])


def _middle_form(s: Surfaces, a: Sheet, b: Sheet) -> SurfaceForm | None:
    """The surface halfway between two sheets back to back, None when no formula has it."""
    tol = s.tolerance
    if a.normal is not None and b.normal is not None:
        m = _unit(a.normal - b.normal)
        if float(m @ a.normal) < math.cos(TAPER / 2):
            return None
        x = a.points.mean(axis=0) if len(a.points) else a.origin
        x = x - float((x - a.origin) @ a.normal) * a.normal
        t = float((b.origin - x) @ b.normal) / float(-m @ b.normal)
        return SurfaceForm("plane", _triple(x - 0.5 * t * m), _triple(m))
    if a.kind == b.kind == "sphere":
        if float(np.linalg.norm(a.origin - b.origin)) > tol:
            return None
        return replace(a.form, radius=0.5 * ((a.form.radius or 0.0) + (b.form.radius or 0.0)))
    turned = [q for q in (a, b) if q.kind in ("cylinder", "cone", "torus")]
    if not turned:
        return None
    o, w = turned[0].origin, turned[0].axis
    for q in (a, b):
        d = q.origin - o
        off = 0.0 if q.kind == "plane" else float(np.linalg.norm(d - (d @ w) * w))
        if q.kind not in ("plane", "cylinder", "cone", "torus") or off > tol or float(np.linalg.norm(np.cross(
                q.axis if q.normal is None else q.normal, w))) > 1e-7:
            return None
    if "torus" in (a.kind, b.kind):
        one = a.kind == b.kind and abs(float((a.origin - b.origin) @ w)) < tol and abs(
            (a.form.radius or 0.0) - (b.form.radius or 0.0)) < tol
        return replace(a.form, minor=0.5 * ((a.form.minor or 0.0) + (b.form.minor or 0.0))) if one else None
    (p, u), (q0, v) = _meridian(a, o, w), _meridian(b, o, w)
    v = v if float(u @ v) > 0 else -v
    m = _unit(u + v)
    if float(m @ u) < math.cos(TAPER / 2):
        return None
    # a place of the wall: the middle of the points of its rims, on the first line; across to the second one
    P = a.points if len(a.points) else b.points
    at = np.stack([(P - o) @ w, np.linalg.norm(P - o - ((P - o) @ w)[:, None] * w, axis=1)], axis=1).mean(axis=0)
    x = p + float((at - p) @ u) * u
    c = np.array([-m[1], m[0]])
    # x + s c = q0 + r v
    k = np.linalg.solve(np.stack([c, -v], axis=1), q0 - x)[0]
    x = x + 0.5 * k * c
    if abs(m[1]) < 1e-12:
        return SurfaceForm("cylinder", _triple(o + x[0] * w), _triple(w), radius=float(x[1]))
    if abs(m[0]) < 1e-12:
        return SurfaceForm("plane", _triple(o + x[0] * w), _triple(w))
    tip, way = x[0] - x[1] * m[0] / m[1], 1.0 if m[0] * m[1] > 0 else -1.0
    return SurfaceForm("cone", _triple(o + tip * w), _triple(way * w), angle=math.atan(abs(m[1] / m[0])))


def _same_form(a: SurfaceForm, b: SurfaceForm, tol: float) -> bool:
    if a.kind != b.kind:
        return False
    o, q, u, v = _vec(a.origin), _vec(b.origin), _vec(a.axis), _vec(b.axis)
    for x, y in ((a.radius, b.radius), (a.minor, b.minor)):
        if (x is None) != (y is None) or (x is not None and y is not None and abs(x - y) > tol):
            return False
    if a.kind == "sphere":
        return float(np.linalg.norm(o - q)) < tol
    if float(np.linalg.norm(np.cross(u, v))) > 1e-9 or abs((a.angle or 0.0) - (b.angle or 0.0)) > 1e-9:
        return False
    d = q - o
    if a.kind == "plane":
        return abs(float(d @ u)) < tol
    if a.kind == "cylinder":
        return float(np.linalg.norm(d - (d @ u) * u)) < tol
    return float(np.linalg.norm(d)) < tol and (a.kind == "torus" or float(u @ v) > 0)


def _drawn(part: CadPart, f: SurfaceForm, towards: np.ndarray) -> list[Any]:
    """The surface as faces that reach beyond the part. One that closes on itself comes in halves, the first one around
    ``towards``: no face of the sheet has a seam, and a bend of less than half a turn stays whole."""
    K = occ()
    lo, hi = part.box
    size, half = float(np.linalg.norm(hi - lo)), math.pi
    o, a = _vec(f.origin), _vec(f.axis)
    d = towards - o
    e = d - (d @ a) * a
    e = e / np.linalg.norm(e) if float(np.linalg.norm(e)) > 1e-6 * size else _unit(np.cross(a, np.eye(3)[np.abs(
        a).argmin()]))
    x = np.cross(e, a)                                                     # e lies in the middle of the first half turn
    box = np.array([[(lo, hi)[i >> k & 1][k] for k in range(3)] for i in range(8)])
    z = (box - o) @ a
    z0, z1 = float(z.min()) - 0.1 * size, float(z.max()) + 0.1 * size

    def axes(at: np.ndarray) -> Any:
        return K.gp_Ax3(K.gp_Pnt(*at.tolist()), K.gp_Dir(*a.tolist()), K.gp_Dir(*x.tolist()))

    def face(form: Any, *bounds: float) -> Any:
        return K.BRepBuilderAPI_MakeFace(form, *bounds).Face()
    if f.kind == "plane":
        c = 0.5 * (lo + hi)
        return [face(K.gp_Pln(axes(c - float((c - o) @ a) * a)), -size, size, -size, size)]
    turns = ((0.0, half), (half, 2 * half))
    if f.kind == "cylinder":
        return [face(K.gp_Cylinder(axes(o), f.radius), *u, z0, z1) for u in turns]
    if f.kind == "cone":
        w = f.angle or 0.0
        v0, v1 = max(z0, 1e-3 * size * math.cos(w)) / math.cos(w), max(z1, 2e-3 * size) / math.cos(w)
        form = K.gp_Cone(axes(o + v0 * math.cos(w) * a), w, v0 * math.sin(w))
        return [face(form, *u, 0.0, v1 - v0) for u in turns]
    if f.kind == "sphere":
        return [face(K.gp_Sphere(axes(o), f.radius), *u, -half / 2, half / 2) for u in turns]
    return [face(K.gp_Torus(axes(o), f.radius, f.minor), *u, *v) for u in turns for v in turns]


# ------------------------------------------------------------------------------------------------ cutting
def _faces_in(shape: Any) -> list[Any]:
    K, out = occ(), []
    walk = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_FACE)
    while walk.More():
        out.append(K.as_face(walk.Current()))
        walk.Next()
    return out


def _split(faces: Sequence[Any], tools: Sequence[Any]) -> list[Any]:
    if not faces or not tools:
        return list(faces)
    K = occ()
    s = K.BRepAlgoAPI_Splitter()
    s.SetArguments(K.shape_list(faces))
    s.SetTools(K.shape_list(tools))
    s.Build()
    if not s.IsDone():
        raise RuntimeError("the kernel could not cut the middle of a wall at its neighbour")
    return _faces_in(s.Shape())


def _together(faces: Sequence[Any]) -> list[Any]:
    """Faces cut with each other, their common edges shared."""
    if len(faces) < 2:
        return list(faces)
    K = occ()
    b = K.BRepAlgoAPI_BuilderAlgo()
    b.SetArguments(K.shape_list(faces))
    b.Build()
    if not b.IsDone():
        raise RuntimeError("the kernel could not join the middles of the walls")
    return _faces_in(b.Shape())


def _strip(part: CadPart, edge: int, face: int, depth: float) -> Any | None:
    """The face that an edge sweeps when it moves into the material by ``depth`` along the normals of ``face``."""
    K, e = occ(), part.edges[edge]
    q = at_edge(part, edge, np.linspace(0.0, 1.0, 17))
    N = at_face(part, face, q.point).normal
    shape = part.parts_of_shape["edges"][edge]
    if float(np.abs(N - N[0]).max()) < 1e-9:
        return K.BRepPrimAPI_MakePrism(shape, K.gp_Vec(*(-depth * N[0]).tolist())).Shape()
    if e.form.kind != "circle":
        return None
    c, a = _vec(e.form.origin), _vec(e.form.axis)
    r = _unit(q.point - c)
    if max(float(np.ptp(N @ a)), float(np.ptp(np.einsum("ni,ni->n", N, r)))) > 1e-7:
        return None
    p, end = q.point[0], q.point[0] - depth * N[0]
    line = K.BRepBuilderAPI_MakeEdge(K.gp_Pnt(*p.tolist()), K.gp_Pnt(*end.tolist())).Edge()
    way = float(np.sign(np.cross(r[0], r[1]) @ a)) * a
    turn = e.length / (e.form.radius or 1.0)
    axis = K.gp_Ax1(K.gp_Pnt(*c.tolist()), K.gp_Dir(*way.tolist()))
    return K.BRepPrimAPI_MakeRevol(line, axis, min(turn, 2 * math.pi)).Shape()


# ------------------------------------------------------------------------------------------------ the whole
@dataclass(eq=False)
class _Layer:
    """Walls that share one sheet."""

    form: SurfaceForm
    walls: list[int]
    up: dict[int, int]


def _smooth(s: Surfaces, a: int, b: int) -> bool:
    return any(x.to == b and x.kind == "smooth" for x in s.links(a))


def _upright(s: Surfaces, w: Wall, form: SurfaceForm, places: int = 16) -> bool:
    """Whether a pair of surfaces is no wall but one seen from its edge, as the upper and lower side of a long box are
    where a spar stands between them: half a thickness to the left or to the right the material ends or another surface
    lies behind it."""
    P = (w.places + 0.5 * w.ways)[:: math.ceil(len(w.places) / places)]
    n = _normal(form, P)
    a = _unit(np.cross(n, np.eye(3)[np.abs(n).argmin(axis=1)]))
    b = np.cross(n, a)
    pair, inside = tuple(sorted(w.sheets)), np.zeros((len(P), 4, 2), bool)
    for i, turn in enumerate(np.arange(4) * math.pi / 4.0):
        for j, side in enumerate((-0.5, 0.5)):
            Q = P + side * w.thickness * (math.cos(turn) * a + math.sin(turn) * b)
            up, down = ways_through(s.part, Q, n), ways_through(s.part, Q, -n)
            inside[:, i, j] = [f >= 0 and g >= 0 and tuple(sorted((s.of[int(f)], s.of[int(g)]))) == pair
                               for f, g in zip(up.face, down.face, strict=True)]
    return bool((~inside).any(axis=(1, 2)).mean() > 1.0 / BAR)


def _chosen(s: Surfaces, found: Sequence[Wall], least: float) -> tuple[list[int], dict[int, SurfaceForm]]:
    """The thin walls that have a middle, bends between them, and thicker neighbours with one side in common."""
    forms = {}
    for i, w in enumerate(found):
        if w.sheets[0] != w.sheets[1]:
            f = _middle_form(s, s.sheets[w.sheets[0]], s.sheets[w.sheets[1]])
            if f is not None:
                forms[i] = f
    # what is much longer than thick can have a large area and be narrow; far above ``least`` it would be very long
    good = [i for i, f in forms.items() if found[i].reach >= least
            and (found[i].reach >= 4.0 * least or not _upright(s, found[i], f))]
    while True:
        more = []
        for i in forms:
            if i in good or i in more:
                continue
            a, b = found[i].sheets
            for j in good:
                c, d = found[j].sheets
                bend = (_smooth(s, a, c) and _smooth(s, b, d)) or (_smooth(s, a, d) and _smooth(s, b, c))
                if bend and found[i].thickness < 1.5 * found[j].thickness:
                    more.append(i)
                    break
                common = {a, b} & {c, d}
                if len(common) == 1 and found[j].thickness < found[i].thickness <= STEP * found[j].thickness:
                    x, y = ({a, b} - common).pop(), ({c, d} - common).pop()
                    if _step_between(s, x, y):
                        more.append(i)
                        break
        if not more:
            return sorted(good), forms
        good += more


def _step_between(s: Surfaces, x: int, y: int) -> bool:
    """One sheet stands between two others."""
    return bool({q.to for q in s.links(x)} & {q.to for q in s.links(y)} - {-1})


def _layers(s: Surfaces, found: Sequence[Wall], good: Sequence[int], forms: dict[int, SurfaceForm]) -> list[_Layer]:
    """One sheet for walls with the same middle, and for steps the middle of the thinnest."""
    root = {i: i for i in good}

    def top(i: int) -> int:
        while root[i] != i:
            i = root[i]
        return i
    for i, j in combinations(good, 2):
        common = set(found[i].sheets) & set(found[j].sheets)
        thin, thick = sorted((i, j), key=lambda k: found[k].thickness)
        step = False
        if len(common) == 1 and found[thick].thickness <= STEP * found[thin].thickness:
            x, y = (set(found[i].sheets) - common).pop(), (set(found[j].sheets) - common).pop()
            step = _step_between(s, x, y) and forms[i].kind == forms[j].kind
        if step or _same_form(forms[i], forms[j], s.tolerance):
            root[top(i)] = top(j)
    out = []
    for r in dict.fromkeys(top(i) for i in good):
        own = [i for i in good if top(i) == r]
        lead = min(own, key=lambda k: (round(found[k].thickness, 9), -found[k].area))
        out.append(_Layer(forms[lead], own, {}))
    return out


def middle_of(part: CadPart, least: float = 5.0, rays: int = 60, seed: int = 0) -> MiddleSurface:
    """The middle surface of a part with thin walls (notes of the module). ``least``: a wall is taken when the root of
    its area is at least this many times its thickness; bends and thicker neighbours come with the walls they join."""
    s = Surfaces(part)
    found = walls(part, rays, s, seed)
    good, forms = _chosen(s, found, least)
    if not good:
        raise NotThin(f"{part.name}: no two surfaces lie back to back that make a thin wall with a middle by formula")
    layers = _layers(s, found, good, forms)
    K, notes = occ(), []
    seen: dict[tuple[int, int], int] = {found[i].sheets: i for i in good}
    cuts = _cuts(s, found, good)
    parts: list[Any] = []
    for layer in layers:
        P = np.concatenate([s.sheets[k].points for i in layer.walls for k in found[i].sheets if len(s.sheets[k].points)]
                           or [np.zeros((1, 3))])
        pieces = []
        for face in _drawn(part, layer.form, P.mean(axis=0)):
            got = K.BRepAlgoAPI_Common(part.shape, face)
            pieces += _faces_in(got.Shape()) if got.IsDone() and not got.Shape().IsNull() else []
        pieces = _split(pieces, [q for i in layer.walls for q in cuts.get(i, [])])
        parts += [p for p, w in zip(pieces, _behind(s, pieces, layer.form, seen, rays, seed), strict=True)
                  if w is not None]
    parts = _together(parts)
    bars = 0
    for turn in range(4):
        if not parts:
            raise NotThin(f"{part.name}: no piece of a middle surface lies between the two sides of a wall")
        whole = _sheet(part, parts)
        own = _own(s, whole, layers, seen, rays, seed)
        keep = [i for i, (w, share) in enumerate(own) if w is not None and share >= _KEPT]
        if len(keep) == len(own):
            # what is no wider than thick is a bar: it would be found once as a wall upright and once lying down
            wide = _widths(whole, [layers[w[1]].form for w, _ in own if w is not None])
            keep = [i for i, (w, _) in enumerate(own) if w is not None and wide[i] >= BAR * found[w[0]].thickness]
            bars += len(own) - len(keep)
        if len(keep) == len(own) or turn == 3:
            break
        parts = [whole.parts_of_shape["faces"][i] for i in keep]
    out: list[MiddleWall] = []
    wall_of = []
    numbers: dict[tuple[int, int], int] = {}
    for w, _ in own:
        assert w is not None
        i, k = w
        if (i, k) not in numbers:
            numbers[i, k] = len(out)
            out.append(_seen_from(s, found[i], layers[k].form))
        wall_of.append(numbers[i, k])
    m = MiddleSurface(part, whole, tuple(out), tuple(wall_of), 0.0, (), _fillets(s, out))
    notes += _open(s, found, layers, m) + _thick(m)
    if bars:
        notes.append(f"{bars} pieces are hardly wider than thick and were left out: bars, not walls")
    lost = [str(w) for i, w in enumerate(found) if w.thin and i not in good and w.sheets[0] != w.sheets[1]
            and not set(w.sheets) & set(s.blends)
            and w.area > 0.05 * min(s.sheets[k].area for k in w.sheets)]                # and not just a sharp edge
    notes += [f"no middle by formula: {q}" for q in lost]
    return replace(m, rest=1.0 - _volume(m) / part.volume, notes=tuple(notes))


def _fillets(s: Surfaces, walled: Sequence[MiddleWall]) -> dict[tuple[int, int], tuple[float, ...]]:
    out: dict[tuple[int, int], tuple[float, ...]] = {}
    bends = {k for w in walled for k in w.wall.sheets}
    for sheet, b in s.blends.items():
        if b.kind != "fillet" or sheet in bends:                               # the inside of a bend is in the sheet
            continue
        for i, j in combinations(range(len(walled)), 2):
            p, q = walled[i].wall.sheets, walled[j].wall.sheets
            if (b.between[0] in p and b.between[1] in q) or (b.between[1] in p and b.between[0] in q):
                out[i, j] = (*out.get((i, j), ()), float(b.size))
    return out


def _cuts(s: Surfaces, found: Sequence[Wall], good: Sequence[int]) -> dict[int, list[Any]]:
    """Cuts across the walls: where one goes over into another without an edge, at the steps of the thinner one, and
    where a wall ends at a body that is no wall."""
    part = s.part
    out: dict[int, list[Any]] = {}
    walled = {k for i in good for k in found[i].sheets}
    for i in good:
        w = found[i]
        mine: list[Any] = []
        for k in w.sheets:
            for x in s.links(k):
                if x.to < 0:
                    continue
                if x.over is not None and x.to in walled:                       # a round corner between two walls
                    continue
                body = x.kind == "concave" and x.to not in walled
                bend = x.kind == "smooth" and any(j != i and x.to in found[j].sheets for j in good)
                other = {q.to for q in s.links(x.to)} - {k}
                step = x.kind != "smooth" and any(
                    j != i and len(set(found[j].sheets) & set(w.sheets) - {k}) == 1 and set(found[j].sheets) & other
                    and w.thickness < found[j].thickness for j in good)
                if bend or step or body:
                    face = next(f for f in s.sheets[k].faces if x.edge in part.face_edges[f])
                    got = _strip(part, x.edge, face, w.thickness)
                    if got is not None:
                        mine.append(got)
        out[i] = mine
    # the thick neighbour is cut by the same strips
    for i in good:
        for j in good:
            if i != j and set(found[i].sheets) & set(found[j].sheets):
                out[i] = [*out[i], *(q for q in out[j] if not any(q is r for r in out[i]))]
    return out


def _sheet(part: CadPart, faces: Sequence[Any]) -> CadPart:
    K = occ()
    b, c = K.BRep_Builder(), K.TopoDS_Compound()
    b.MakeCompound(c)
    for f in faces:
        b.Add(c, f)
    return cad_part(c, f"middle of {part.name}")


def _behind(s: Surfaces, pieces: Sequence[Any], form: SurfaceForm, seen: dict[tuple[int, int], int], rays: int,
            seed: int) -> list[int | None]:
    if not pieces:
        return []
    whole = _sheet(s.part, pieces)
    return [w if share >= _KEPT else None for w, share in (
        _votes(s, at_face(whole, f, P).point, form, seen) for f, P in enumerate(places_on(whole, rays, seed)))]


def _votes(s: Surfaces, P: np.ndarray, form: SurfaceForm, seen: dict[tuple[int, int], int]) -> tuple[int | None, float]:
    """The wall that most of the places lie in, and the share of the places that lie in any."""
    n = _normal(form, P)
    up, down = ways_through(s.part, P, n), ways_through(s.part, P, -n)
    count: dict[int, int] = {}
    for f, g in zip(up.face, down.face, strict=True):
        if f >= 0 and g >= 0:
            a, b = s.of[int(f)], s.of[int(g)]
            i = seen.get((min(a, b), max(a, b)))
            if i is not None:
                count[i] = count.get(i, 0) + 1
    if not count:
        return None, 0.0
    return max(count, key=lambda k: count[k]), sum(count.values()) / len(P)


def _own(s: Surfaces, whole: CadPart, layers: Sequence[_Layer], seen: dict[tuple[int, int], int], rays: int, seed: int
         ) -> list[tuple[tuple[int, int] | None, float]]:
    """For every face of the sheet its wall and its layer, and the share of its places that lie in that wall."""
    out: list[tuple[tuple[int, int] | None, float]] = []
    tol = 1e-5 * s.size
    for f, Q in enumerate(places_on(whole, rays, seed)):
        P = at_face(whole, f, Q).point
        best: tuple[tuple[int, int] | None, float] = (None, 0.0)
        for k, layer in enumerate(layers):
            if float(np.abs(_height(layer.form, P)).max()) > tol:
                continue
            i, share = _votes(s, P, layer.form, {q: j for q, j in seen.items() if j in layer.walls})
            if i is not None and share > best[1]:
                best = ((i, k), share)
        out.append(best)
    return out


def _height(f: SurfaceForm, P: np.ndarray) -> np.ndarray:
    """Distance of places from a surface."""
    o, a = _vec(f.origin), _vec(f.axis)
    d = P - o
    z = d @ a
    if f.kind == "plane":
        return z
    if f.kind == "sphere":
        return np.asarray(np.linalg.norm(d, axis=1) - (f.radius or 0.0))
    r = np.linalg.norm(d - z[:, None] * a, axis=1)
    if f.kind == "cylinder":
        return np.asarray(r - (f.radius or 0.0))
    if f.kind == "cone":
        w = f.angle or 0.0
        return np.asarray(r * math.cos(w) - z * math.sin(w))
    return np.asarray(np.hypot(r - (f.radius or 0.0), z) - (f.minor or 0.0))


def _seen_from(s: Surfaces, w: Wall, form: SurfaceForm) -> MiddleWall:
    """Which side is above: the one whose outward normal goes with that of the sheet."""
    a, b = (s.sheets[k] for k in w.sheets)
    face = a.faces[0]
    p = np.asarray(s.part.faces[face].centre, float)[None]
    q = at_face(s.part, face, p)
    up = 1 if float(_normal(form, q.point)[0] @ q.normal[0]) > 0 else -1
    # the normal of the sheet itself: along the axis, or outwards
    above, below = (a, b) if up > 0 else (b, a)
    return MiddleWall(w, above.form, below.form, (above.faces, below.faces), form, 1)


def _volume(m: MiddleSurface) -> float:
    t = triangles_of(m.surface, 2e-3 * float(np.linalg.norm(m.surface.box[1] - m.surface.box[0])))
    X = t.points[t.cells]
    area = 0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1)
    total = 0.0
    for f in range(len(m.surface.faces)):
        on = t.face == f
        scale = m.surface.faces[f].area / float(area[on].sum())                     # chords are shorter than the arcs
        q = m.at(f, at_face(m.surface, f, X[on].mean(axis=1)).point)
        total += scale * float(area[on] @ (q.thickness * q.stretch))
    return total


def _widths(q: CadPart, forms: Sequence[SurfaceForm]) -> np.ndarray:
    """(faces,) twice the area over the length of the border: how wide a wall is. Flat and bent parts that go over into
    each other without an edge count together."""
    root = list(range(len(q.faces)))

    def top(i: int) -> int:
        while root[i] != i:
            i = root[i]
        return i
    inner = set()
    for e, f in enumerate(q.edge_faces):                                       # flat and bent parts count together
        if len(f) == 2 and f[0] != f[1]:
            P = at_edge(q, e, [0.3, 0.7]).point
            n = [_normal(forms[k], P) for k in f]
            if float(np.abs(np.einsum("ni,ni->n", *n)).min()) > math.cos(math.radians(1.0)):
                root[top(f[0])] = top(f[1])
                inner.add(e)
    out = np.zeros(len(q.faces))
    for r in dict.fromkeys(top(i) for i in range(len(q.faces))):
        own = [i for i in range(len(q.faces)) if top(i) == r]
        rim = sum(q.edges[e].length for i in own for e in q.face_edges[i] if e not in inner)
        out[own] = 2.0 * sum(q.faces[i].area for i in own) / rim if rim else math.inf
    return out


def _thick(m: MiddleSurface) -> list[str]:
    """Walls for which a shell is a rough model: hardly wider than thick, or far from their sheet on a curve."""
    q, out = m.surface, []
    wide = m.widths
    for v in dict.fromkeys(wide):
        own = [i for i in range(len(q.faces)) if wide[i] == v]
        area = sum(q.faces[i].area for i in own)
        t = sum(q.faces[i].area * m.walls[m.wall_of[i]].wall.thickness for i in own) / area
        if v < WIDE * t:
            out.append(f"{m.walls[m.wall_of[own[0]]].wall} is {v / t:.2g} times as wide as it is thick; below "
                       f"{WIDE:g} a shell is a rough model of it")
    for i in range(len(q.faces)):
        at = m.at(i, at_face(q, i, np.asarray(q.faces[i].centre)[None]).point)
        if abs(float(at.stretch[0]) - 1.0) > 0.005:
            out.append(f"{m.walls[m.wall_of[i]].wall} lies {abs(float(at.offset[0])):.4g} off its sheet, whose area is "
                       f"{abs(float(at.stretch[0]) - 1.0):.1%} {'smaller' if at.stretch[0] > 1 else 'larger'}")
    large = {(a, b): max(r) for (a, b), r in m.fillets.items()
             if max(r) > 1.5 * min(m.walls[a].wall.thickness, m.walls[b].wall.thickness)}
    if large:
        out.append(f"round inner corners up to radius {max(large.values()):.4g} at {len(large)} pairs of walls are not "
                   "in the sheet; walls between them are stiffer than those of a shell")
    return list(dict.fromkeys(out))


def _open(s: Surfaces, found: Sequence[Wall], layers: Sequence[_Layer], m: MiddleSurface) -> list[str]:
    """Walls without a sheet, and sheets that do not meet although their walls touch in the solid."""
    there = {q.wall.sheets for q in m.walls}
    out = [f"no sheet for this wall: {found[i]}" for q in layers for i in q.walls if found[i].sheets not in there]
    of = {found[i].sheets: k for k, q in enumerate(layers) for i in q.walls}
    layer = [of[m.walls[w].wall.sheets] for w in m.wall_of]
    meet = {(layer[a], layer[b]) for f in m.surface.edge_faces for a in f for b in f}
    for j, k in combinations(range(len(layers)), 2):
        a, b = ({x for i in layers[q].walls for x in found[i].sheets} for q in (j, k))
        edge = next((x.edge for i in a for x in s.links(i) if x.to in b and x.over is None), None)
        if edge is None and a & b:                                                 # one common side and a step between
            edge = next((x.edge for i in a - b for x in s.links(i) if x.to >= 0
                         and {q.to for q in s.links(x.to)} & (b - a)), None)
        if edge is not None and (j, k) not in meet and j in layer and k in layer:
            at = ", ".join(f"{v:.4g}" for v in at_edge(s.part, edge, 0.5).point[0])
            out.append(f"two walls touch at ({at}), and their sheets do not: {found[layers[j].walls[0]]}; "
                       f"{found[layers[k].walls[0]]}")
    return out
