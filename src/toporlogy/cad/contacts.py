"""Which faces of an assembly may touch, how far apart they are and how much of them.

    for c in contact_candidates(assembly, within=0.2):
        print(c)          # shaft in bore: "shaft" face 0, "hub" face 6, gap 0.0125 mm over 1884 mm2; may be: hinge, …

A candidate says what the drawing says: two faces that look at each other, their distance along the normal, the area
over which they do. It does **not** say what holds them together. Two plates with the gap 0 can be glued, welded,
screwed or just lying there, and no drawing tells. ``may_be`` lists what engineers build in this way, nothing is chosen,
and nothing in this package turns a candidate into a condition by itself.

**The gap** is positive where there is space and negative where the parts overlap (a press fit is drawn like this).
Planes that face each other and cylinders about one axis have it by formula. For other pairs places are spread over the
smaller face and the nearest point of the other is looked for; ``spread`` holds the smallest and the largest value.
``overlap`` is the volume that two parts have in common, by the kernel.

**The area** of two planes is that of the figure that they share, by the kernel; of all others it is counted at places
and has an error like every count.

Parts whose boxes are farther apart than ``within`` are never compared, of the others only faces whose boxes are
near."""
from __future__ import annotations

import math
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.cad.assembly import CadAssembly
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart
from toporlogy.cad.nearness import near_faces
from toporlogy.cad.queries import at_face, nearest_on
from toporlogy.cad.walls import places_on

__all__ = ["ContactCandidate", "PinCandidate", "StackCandidate", "contact_candidates", "pin_candidates",
           "stack_candidates"]

FACING = math.cos(math.radians(10.0))
"""Normals that differ from opposite by less than this belong to faces that look at each other."""
Places = list[np.ndarray]
"""(rays, 3) on every face of a part."""


@dataclass(frozen=True, eq=False)
class ContactCandidate:
    """``parts``: paths of the two instances; ``faces``: their numbers in the parts; ``gap``: smallest distance along
    the normal, negative where the parts overlap; ``exact``: by formula; ``spread``: smallest and largest gap over the
    area; ``place`` and ``normal``: in the middle of it, out of the first part; ``overlap``: volume that the two parts
    share."""

    parts: tuple[str, str]
    faces: tuple[int, int]
    kind: str
    gap: float
    exact: bool
    spread: tuple[float, float]
    area: float
    area_error: float
    place: np.ndarray
    normal: np.ndarray
    overlap: float
    may_be: tuple[str, ...]

    def __str__(self) -> str:
        a, b = self.parts
        size = f"{self.area:.4g} mm2" if self.area > 0 else "a line or a point"
        what = f"gap {self.gap:.4g} mm" if self.gap >= 0 else f"overlap of {-self.gap:.4g} mm"
        return (f"{self.kind}: {a!r} face {self.faces[0]}, {b!r} face {self.faces[1]}, {what} over {size}; may be: "
                + ", ".join(self.may_be))


@dataclass(frozen=True, eq=False)
class PinCandidate:
    """A round part that goes through holes of others: a bolt, a rivet, a pin, a shaft. ``pin``: path; ``holes``: (path,
    face) of every bore about its axis, in the order along it; ``radius`` of the pin; ``clearance`` of each hole;
    ``head``: faces of the pin that sit on one of these parts."""

    pin: str
    holes: tuple[tuple[str, int], ...]
    radius: float
    clearance: tuple[float, ...]
    head: tuple[int, ...]
    axis: np.ndarray
    may_be: tuple[str, ...]


@dataclass(frozen=True, eq=False)
class StackCandidate:
    """Flat parts that lie on each other with their whole faces: a sandwich, a laminate, glued plates. ``parts``: paths
    from one side to the other along ``axis``; ``thickness`` of each; ``joints``: the candidates between them;
    ``outer``: the two faces outside, (path, face)."""

    parts: tuple[str, ...]
    thickness: tuple[float, ...]
    joints: tuple[ContactCandidate, ...]
    outer: tuple[tuple[str, int], tuple[str, int]]
    axis: np.ndarray
    may_be: tuple[str, ...] = ("sandwich", "laminate", "glued plates")


def _boxes_near(boxes: np.ndarray, within: float) -> Iterator[tuple[int, int]]:
    """Pairs of boxes (n, 2, 3) nearer than ``within``: swept along the longest direction."""
    k = int(np.argmax(np.ptp(boxes.reshape(-1, 3), axis=0)))
    order = np.argsort(boxes[:, 0, k], kind="stable")
    active: list[int] = []
    for i in order.tolist():
        active = [j for j in active if boxes[j, 1, k] >= boxes[i, 0, k] - within]
        for j in active:
            away = np.maximum(np.maximum(boxes[i, 0] - boxes[j, 1], boxes[j, 0] - boxes[i, 1]), 0.0)
            if float(np.linalg.norm(away)) <= within:
                yield (min(i, j), max(i, j))
        active.append(i)


def _words(kind: str, gap: float, tol: float, thin: float) -> tuple[str, ...]:
    if kind == "shaft in bore":
        if gap < -tol:
            return ("press fit",)
        if gap <= tol:
            return ("fit", "bonded", "hinge", "bearing")
        return ("hinge", "bearing", "bolt in its hole", "sliding", "adhesive")
    if gap < -tol:
        return ("overlap in the drawing",)
    if kind in ("line", "point"):
        return ("rolling contact", "weld at a line" if kind == "line" else "contact at a point")
    if gap <= tol:
        return ("bonded", "welded", "bolted", "sliding", "spring in between")
    return ("adhesive", "contact after closing", "sliding", "free") if gap <= thin else ("free",)


def _common_area(part: CadPart, i: int, other: CadPart, j: int, shift: np.ndarray) -> tuple[float, np.ndarray]:
    """Area and centre of what two plane faces share, the second one moved by ``shift`` into the plane of the first."""
    K = occ()
    t = K.gp_Trsf()
    t.SetTranslation(K.gp_Vec(*shift.tolist()))
    b = K.BRepBuilderAPI_Transform(other.parts_of_shape["faces"][j], t, True).Shape()
    c = K.BRepAlgoAPI_Common(part.parts_of_shape["faces"][i], b)
    g = K.GProp_GProps()
    if not c.IsDone() or c.Shape().IsNull():
        return 0.0, np.zeros(3)
    K.BRepGProp.SurfaceProperties_s(c.Shape(), g)
    p = g.CentreOfMass()
    return float(g.Mass()), np.array([p.X(), p.Y(), p.Z()])


def _overlap(a: CadPart, b: CadPart) -> float:
    K = occ()
    c = K.BRepAlgoAPI_Common(a.shape, b.shape)
    if not c.IsDone() or c.Shape().IsNull():
        return 0.0
    g = K.GProp_GProps()
    K.BRepGProp.VolumeProperties_s(c.Shape(), g)
    return max(0.0, float(g.Mass()))


def _coaxial(a: Any, b: Any, tol: float) -> tuple[float, float, float] | None:
    """For a shaft and a bore: difference of the radii, distance of the axes, their angle; None for others."""
    if a.kind != "cylinder" or b.kind != "cylinder" or a.inside is b.inside:
        return None
    u, v = np.asarray(a.form.axis), np.asarray(b.form.axis)
    turn = float(np.linalg.norm(np.cross(u, v)))
    if turn > 1e-3:
        return None
    d = np.asarray(b.form.origin) - np.asarray(a.form.origin)
    off = float(np.linalg.norm(d - (d @ u) * u))
    shaft, bore = (a, b) if a.inside else (b, a)
    play = float(bore.form.radius - shaft.form.radius)
    return (play, off, turn) if off <= max(abs(play), tol) + tol else None


def _pair(a: CadPart, i: int, b: CadPart, j: int, within: float, tol: float, places: Callable[[CadPart], Places]
          ) -> tuple[str, float, bool, tuple[float, float], float, float, np.ndarray, np.ndarray] | None:
    """Kind, gap, exact, spread, area with its error, place and normal of two faces that look at each other."""
    f, g = a.faces[i], b.faces[j]
    if f.kind == g.kind == "plane":
        n, m = (np.asarray(q.form.axis, float) * q.sense for q in (f, g))
        if float(n @ m) < -1.0 + 1e-12:
            gap = float((np.asarray(g.form.origin) - np.asarray(f.form.origin)) @ n)
            area, middle = _common_area(a, i, b, j, -gap * n)
            if area <= 1e-9 * min(f.area, g.area):
                return None
            return "plane on plane", gap, True, (gap, gap), area, 0.0, middle, n
        if float(n @ m) > -FACING:                                                      # planes have one normal each
            return None
    same = _coaxial(f, g, tol)
    small, large, turned = (a, b, False) if f.area <= g.area else (b, a, True)
    si, li = (i, j) if not turned else (j, i)
    X = places(small)[si]
    rays = len(X)
    q = at_face(small, si, X)
    if same is not None:                                                   # by the axes: what lies opposite in the bore
        near = at_face(large, li, q.point)
        inside = _in_face(large, li, near.point)
        play, off, turn = same
        gaps = ((near.point - q.point) * q.normal).sum(axis=1)[inside]
        exact, low = turn < 1e-12, play - off
        share = float(inside.mean())
        kind = "shaft in bore"
    else:
        near_ = nearest_on(large, q.point, signed=False)
        inside = near_.face == li
        way = near_.point - q.point
        d = np.linalg.norm(way, axis=1)
        m = at_face(large, li, near_.point).normal
        facing = (m * q.normal).sum(axis=1) < -FACING
        inside &= facing & (d <= within)
        gaps = (way * q.normal).sum(axis=1)[inside]
        share, exact = float(inside.mean()), False
        # the kernel's own nearest points decide whether the faces look at each other at all
        K = occ()
        ex = K.BRepExtrema_DistShapeShape(a.parts_of_shape["faces"][i], b.parts_of_shape["faces"][j])
        p, r = ex.PointOnShape1(1), ex.PointOnShape2(1)
        P, Q = np.array([[p.X(), p.Y(), p.Z()]]), np.array([[r.X(), r.Y(), r.Z()]])
        n0, m0 = at_face(a, i, P).normal[0], at_face(b, j, Q).normal[0]
        if float(n0 @ m0) > -FACING:
            return None
        low = float(((Q - P) @ n0)[0])
        kind = "surface on surface"
        if share == 0.0 or {f.kind, g.kind} <= {"plane", "cylinder", "sphere", "cone", "torus"}:
            kind = "point" if "sphere" in (f.kind, g.kind) or "torus" in (f.kind, g.kind) else "line"
        if share == 0.0:
            return kind, low, True, (low, low), 0.0, 0.0, 0.5 * (P + Q)[0], n0
    if share == 0.0:
        return None
    A = small.faces[si].area
    on = q.point[inside]
    k = int(np.linalg.norm(on - on.mean(axis=0), axis=1).argmin())
    n = q.normal[inside][k] * (1.0 if not turned else -1.0)
    return (kind, low, exact, (min(low, float(gaps.min())), max(low, float(gaps.max()))), share * A,
            A * math.sqrt(max(share * (1 - share), 0.25 / rays) / rays), on[k], n)


def _in_face(part: CadPart, face: int, P: np.ndarray) -> np.ndarray:
    """Which places of a surface belong to the face with its borders."""
    K = occ()
    out = np.zeros(len(P), bool)
    shape = part.parts_of_shape["faces"][face]
    for i, p in enumerate(P):
        ex = K.BRepExtrema_DistShapeShape(K.BRepBuilderAPI_MakeVertex(K.gp_Pnt(*p.tolist())).Vertex(), shape)
        out[i] = ex.IsDone() and ex.Value() < 1e-6
    return out


def contact_candidates(assembly: CadAssembly, within: float, tol: float = 1e-6, rays: int = 200
                       ) -> tuple[ContactCandidate, ...]:
    """All pairs of faces of different instances that look at each other over at most ``within`` (mm), or overlap by at
    most as much; the smallest gap first. ``tol``: what counts as touching."""
    if not within > 0:
        raise ValueError("a distance above 0")
    inst = assembly.instances
    parts = [assembly.placed(i.path) for i in inst]
    boxes = np.array([p.box for p in parts])
    out: list[ContactCandidate] = []
    known: dict[int, Places] = {}

    def places(p: CadPart) -> Places:
        """Once for a part and not once for every pair of its faces."""
        if id(p) not in known:
            known[id(p)] = places_on(p, rays, 0)
        return known[id(p)]
    for x, y in sorted(_boxes_near(boxes, within)):
        a, b = parts[x], parts[y]
        found = []
        pairs = {n.faces for n in near_faces(a, within, b)}
        for i, j in sorted(pairs):
            got = _pair(a, i, b, j, within, tol, places)
            if got is not None and got[1] <= within:
                found.append((i, j, got))
        if not found:
            continue
        shared = _overlap(a, b) if any(g[1] < -tol for *_, g in found) else 0.0
        for i, j, (kind, gap, exact, spread, area, error, place, normal) in found:
            out.append(ContactCandidate((inst[x].path, inst[y].path), (i, j), kind, gap, exact, spread, area, error,
                                        place, normal, shared, _words(kind, gap, tol, within)))
    return tuple(sorted(out, key=lambda c: (c.gap, c.parts, c.faces)))


def pin_candidates(assembly: CadAssembly, found: tuple[ContactCandidate, ...]) -> tuple[PinCandidate, ...]:
    """Round parts that go through bores of two or more others, from the candidates of :func:`contact_candidates`."""
    parts = {i.path: assembly.placed(i.path) for i in assembly.instances}
    out = []
    for path, p in parts.items():
        by: dict[int, list[tuple[float, str, int, float]]] = {}
        for c in found:
            if c.kind != "shaft in bore" or path not in c.parts:
                continue
            k = c.parts.index(path)
            f = p.faces[c.faces[k]]
            if f.inside:
                axis = np.asarray(f.form.axis)
                by.setdefault(c.faces[k], []).append((float(c.place @ axis), c.parts[1 - k], c.faces[1 - k], c.gap))
        for face, holes in by.items():
            if len({h[1] for h in holes}) < 2:
                continue
            holes.sort()
            f = p.faces[face]
            seats = tuple(sorted({c.faces[c.parts.index(path)] for c in found if path in c.parts and
                                  c.kind == "plane on plane" and
                                  abs(float(np.asarray(f.form.axis) @ c.normal)) > 1 - 1e-9}))
            out.append(PinCandidate(path, tuple((h[1], h[2]) for h in holes), float(f.form.radius or 0.0),
                                    tuple(h[3] for h in holes), seats, np.asarray(f.form.axis),
                                    ("bolt", "rivet") if seats else ("pin", "shaft", "hinge")))
    return tuple(out)


def stack_candidates(assembly: CadAssembly, found: tuple[ContactCandidate, ...], whole: float = 0.999, tol: float = 1e-6
                     ) -> tuple[StackCandidate, ...]:
    """Plates on each other, from the candidates of :func:`contact_candidates`. Two of them belong together where they
    touch over the share ``whole`` of both faces; a plate has a face of the same size on its other side and is not
    thicker than that face is wide (four times its area over its circumference), so that bars end to end are none. What
    touches a third part besides, or only with a part of a face, is no stack."""
    parts = {i.path: assembly.placed(i.path) for i in assembly.instances}
    low, high = assembly.box()
    size = float(np.linalg.norm(high - low))

    def other_side(path: str, face: int) -> int | None:
        """The parallel face of the same area that looks the other way, not farther away than the face is wide."""
        p, f = parts[path], parts[path].faces[face]
        a = np.asarray(f.form.axis)
        same = [g.id for g in p.faces if g.kind == "plane" and g.id != face and
                abs(abs(float(np.asarray(g.form.axis) @ a)) - 1.0) < 1e-9 and abs(g.area / f.area - 1.0) < tol]
        across = np.asarray(f.centre) - a * float(np.asarray(f.centre) @ a)
        same = [g for g in same if np.linalg.norm(np.asarray(p.faces[g].centre) - a * float(
            np.asarray(p.faces[g].centre) @ a) - across) < tol * size]
        rim = sum(p.edges[e].length for e, _ in p.wires[f.wires[0]].edges)
        same = [g for g in same if abs(float((np.asarray(p.faces[g].centre) - np.asarray(f.centre)) @ a))
                <= 4.0 * f.area / rim]
        return same[0] if len(same) == 1 else None
    next_to: dict[tuple[str, int], list[tuple[str, int, ContactCandidate]]] = {}
    for c in found:
        if c.kind != "plane on plane" or abs(c.gap) > tol * size:
            continue
        (a, b), (i, j) = c.parts, c.faces
        if c.area >= whole * max(parts[a].faces[i].area, parts[b].faces[j].area):
            next_to.setdefault((a, i), []).append((b, j, c))
            next_to.setdefault((b, j), []).append((a, i, c))
    out, done = [], set()
    for path, p in parts.items():
        for f in p.faces:
            back = other_side(path, f.id) if (path, f.id) in next_to and path not in done else None
            if back is None or (path, back) in next_to or len(next_to[path, f.id]) != 1:
                continue                                                                       # not an end of a stack
            row, joints, sides = [path], [], [back, f.id]
            ends = [(path, back)]
            here: tuple[str, int] | None = (path, f.id)
            thick = [abs(float((np.asarray(f.centre) - np.asarray(p.faces[back].centre)) @ np.asarray(f.form.axis)))]
            while here is not None and len(next_to.get(here, ())) == 1:
                q, j, c = next_to[here][0]
                far = other_side(q, j)
                if far is None or q in row:
                    row = []
                    break
                g, h = parts[q].faces[j], parts[q].faces[far]
                row.append(q)
                joints.append(c)
                thick.append(abs(float((np.asarray(h.centre) - np.asarray(g.centre)) @ np.asarray(g.form.axis))))
                here = (q, far)
                sides.append(far)
            if len(row) < 2 or here is None or here in next_to:
                continue
            ends.append(here)
            way = np.asarray(parts[row[-1]].faces[sides[-1]].centre) - np.asarray(p.faces[back].centre)
            done.update(row)
            out.append(StackCandidate(tuple(row), tuple(thick), tuple(joints), (ends[0], ends[1]),
                                      way / np.linalg.norm(way)))
    return tuple(out)
