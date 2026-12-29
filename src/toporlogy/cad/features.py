"""Features of a part: holes, shafts, pockets, slots, roundings, chamfers, bosses, ribs, flanges, cavities.

    found = find_features(part)
    print(found.text())                                           # one line for each
    found.of("through hole"), found.at(face=7)

**What is seen, not what it means.** "Two aligned holes of 9 mm" is seen; "a screw M8" is a guess, and guesses are made
in :mod:`toporlogy.cad.suggestions` only. A cylinder is not a hole because it is a cylinder: it must go all the way
round, have its material outside, and end somewhere.

**How.** Faces are put together to surfaces, and roundings and chamfers are stepped over
(:mod:`toporlogy.cad.sheets`). Then:

* *Surfaces about one axis* that follow each other rim by rim are one chain: with the material outside a hole, with the
  material inside a shaft or a boss. A flat ring between two of them is a step of the chain, a flat face that reaches
  further is where it ends. Radii along the chain tell a countersink from a counterbore.
* *An opening* in a face whose edges are all outer edges leads into a pocket, a slot or a window; the walls and floors
  behind it are found by following inner corners.
* *A floor between two walls that face each other* is a groove when nothing else stands around it, a notch when a third
  wall shuts one of its ends, and a recess, without sizes, when there is more to it.
* *Two parallel planes back to back* that stand on one and the same face are a rib. A thin plate that meets another one
  in an inner corner on one side and an outer one on the other is a flange.

**Confidence** is a margin and not a probability. Where counting decides (does the rim go round, is there a floor), it
is 1. Where a proportion decides (how wide is a countersink, how long is a slot), it is the distance of that number from
the one at which the answer would change, as a share of it and at most 1; ``why`` names the number.

**What is not found:** steps and shoulders of flat parts, threads, holes that are open along their side, features on
free surfaces except roundings, tapered pockets."""
from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
from scipy.spatial import ConvexHull, QhullError

from toporlogy.cad.measures import face_integrals
from toporlogy.cad.model import CadPart
from toporlogy.cad.queries import inside_part
from toporlogy.cad.sheets import Blend, Surfaces, _angle, _area, _frame, _unit

__all__ = ["Feature", "PartFeatures", "find_features"]

SINK, LONG, COLLAR, SLENDER, HOLLOW, THIN = 0.35, 3.0, 1.3, 1.5, 0.25, 0.2
"""Where the names change: width of a countersink over the radius of its hole; length over width of a slot; radius of a
flange over that of its neighbour; length over width of a hollow section; its open share; thickness over reach of a
plate."""
Point = tuple[float, float, float]


@dataclass(frozen=True)
class Feature:
    """``faces``: numbers in the part; ``place``: on its axis or in its middle, where it opens or stands; ``way``: into
    the material for openings, away from it for what stands out; ``measures``: lengths in mm, angles in radians;
    ``through``: for openings; ``part_of``: the number of the feature that this one belongs to; ``why``: what was seen;
    ``confidence``: see the module."""

    kind: str
    faces: tuple[int, ...]
    place: Point
    way: Point
    measures: Mapping[str, float]
    through: bool | None = None
    confidence: float = 1.0
    why: tuple[str, ...] = ()
    part_of: int | None = None

    def __str__(self) -> str:
        m = [f"{k.replace('_', ' ')} {math.degrees(v):.5g} deg" if k.endswith("angle") else
             f"{k.replace('_', ' ')} {v:.6g}" for k, v in self.measures.items()]
        sure = "" if self.confidence > 0.995 else f" (confidence {self.confidence:.2f})"
        return f"{self.kind}{sure}: {', '.join(m)}; faces {' '.join(map(str, self.faces))}"


@dataclass(frozen=True, eq=False)
class PartFeatures:
    """``items``: the features; a feature's number is its place in this list."""

    part: CadPart
    items: tuple[Feature, ...]
    surfaces: Surfaces = field(repr=False)

    def __iter__(self) -> Iterator[Feature]:
        return iter(self.items)

    def __len__(self) -> int:
        return len(self.items)

    def of(self, *kinds: str) -> tuple[Feature, ...]:
        return tuple(f for f in self.items if f.kind in kinds)

    def at(self, face: int) -> tuple[Feature, ...]:
        return tuple(f for f in self.items if face in f.faces)

    @property
    def count(self) -> Counter[str]:
        return Counter(f.kind for f in self.items)

    @property
    def rest(self) -> tuple[int, ...]:
        """Faces that belong to no feature."""
        taken = {i for f in self.items for i in f.faces}
        return tuple(f.id for f in self.part.faces if f.id not in taken)

    def text(self) -> str:
        return "\n".join(f"{i:4d}  {f}" for i, f in enumerate(self.items))


def find_features(part: CadPart) -> PartFeatures:
    """The features of a part; nothing of the part is changed."""
    s = Surfaces(part)
    find = _Finder(s)
    find.chains()
    find.openings()
    find.grooves()
    find.standing()
    find.plates()
    find.cavities()
    find.hollow()
    find.blends()
    return PartFeatures(part, tuple(find.items), s)


@dataclass(frozen=True)
class _Piece:
    """One surface of a chain from its near to its far rim: ``r`` and ``z`` there."""

    sheet: int
    role: str                                                     # wall, step, blend
    r: tuple[float, float]
    z: tuple[float, float]

    def turned(self) -> _Piece:
        return replace(self, r=self.r[::-1], z=self.z[::-1])


@dataclass(frozen=True)
class _End:
    """``kind``: "floor" (a flat face inside the rim), "tip", "face" (one that reaches further), "other"; ``solid``:
    the material goes on beyond it, so that a hole is shut there and a bar stands on something; ``z``: lowest and
    highest place of the rim."""

    kind: str
    solid: bool
    sheet: int | None
    z: tuple[float, float]


@dataclass(frozen=True)
class _Chain:
    origin: np.ndarray
    axis: np.ndarray
    side: bool
    pieces: tuple[_Piece, ...]
    ends: tuple[_End, _End]

    def turned(self) -> _Chain:
        return replace(self, pieces=tuple(p.turned() for p in reversed(self.pieces)), ends=self.ends[::-1])


def _margin(x: float, limit: float) -> float:
    return min(1.0, abs(x / limit - 1.0))


class _Finder:
    def __init__(self, s: Surfaces) -> None:
        self.s, self.tol = s, s.tolerance
        self.items: list[Feature] = []
        self.pairs: list[tuple[int, int, float]] = []                                    # planes back to back
        self.holes: set[int] = set()                                                     # sheets that a hole has taken
        self.shafts: set[int] = set()
        self.used: set[int] = set()                                                      # walls and floors of openings

    def add(self, kind: str, sheets: Sequence[int], place: np.ndarray, way: np.ndarray, measures: Mapping[str, float],
            **more: Any) -> int:
        faces = tuple(sorted({f for i in sheets for f in self.s.sheets[i].faces}))
        self.items.append(Feature(kind, faces, _point(place), _point(way), {k: float(v) for k, v in measures.items()},
                                  **more))
        return len(self.items) - 1

    # ------------------------------------------------------------------------------------------ about an axis
    def chains(self) -> None:
        seen: set[int] = set()
        for q in self.s.sheets:
            if q.kind not in ("cylinder", "cone") or q.id in seen or q.side is None or q.id in self.s.blends:
                continue
            c = self._chain(q.id)
            if c is None:
                continue
            sheets = {p.sheet for p in c.pieces}
            seen |= sheets
            (self._shaft if c.side else self._hole)(c)

    def _chain(self, i: int) -> _Chain | None:
        q = self.s.sheets[i]
        o, a = q.origin, q.axis
        rims = self.s.round_rims(i, o, a)
        if not rims or len(rims) > 2:
            return None
        assert q.side is not None
        walks = [self._walk(i, k, o, a, q.side, {i}) for k in rims]
        if len(rims) == 1:                                                               # a cone that ends in its tip
            if q.kind != "cone":
                return None
            z = float((q.origin - o) @ a)
            walks.append(([], _End("tip", not q.side, i, (z, z))))
            near, far = self._at(i, rims[0], o, a), (0.0, z)
        else:
            near, far = self._at(i, rims[0], o, a), self._at(i, rims[1], o, a)
        own = _Piece(i, "wall", (near[0], far[0]), (near[1], far[1]))
        pieces = [p.turned() for p in reversed(walks[0][0])] + [own] + walks[1][0]
        return _Chain(o, a, q.side, tuple(pieces), (walks[0][1], walks[1][1]))

    def _at(self, i: int, k: int, o: np.ndarray, a: np.ndarray) -> tuple[float, float]:
        r = self.s.sheets[i].rims[k]
        lo, hi = r.along(o, a)
        q = self.s.sheets[i]
        return q.form.radius if q.kind == "cylinder" and q.form.radius else r.radius(o, a), 0.5 * (lo + hi)

    def _walk(self, i: int, k: int, o: np.ndarray, a: np.ndarray, side: bool, seen: set[int]
              ) -> tuple[list[_Piece], _End]:
        """From sheet i over its rim k on along the axis, until the chain ends."""
        out: list[_Piece] = []
        s = self.s
        while True:
            rim = s.sheets[i].rims[k]
            z = rim.along(o, a)
            solid = all(x == "concave" for x in rim.kinds)
            got = s.across(i, k)
            if got is None or got[0] in seen:
                return out, _End("other", solid, None, z)
            t, q = got
            T, about = s.sheets[t], s.about(t, o, a)
            rest = [j for j in s.round_rims(t, o, a) if j != q] if about else []
            if about == "turned" and (T.side is side or t in s.blends) and len(rest) <= 1:
                near = self._at(t, q, o, a)
                if not rest:                                                             # the tip of a cone, a ball
                    c = float((T.origin - o) @ a)
                    if T.kind == "sphere" and T.form.radius:
                        c += math.copysign(T.form.radius, c - near[1] if c != near[1] else near[1] - 0.5 * sum(z))
                    out.append(_Piece(t, "wall", (near[0], 0.0), (near[1], c)))
                    return out, _End("tip", not side, t, (c, c))
                far = self._at(t, rest[0], o, a)
                out.append(_Piece(t, "blend" if t in s.blends else "wall", (near[0], far[0]), (near[1], far[1])))
            elif about == "flat":
                level = float((T.origin - o) @ a)
                inside = T.outer == q                                                    # the plane lies within the rim
                rest = [j for j in rest if j != T.outer] if inside else [j for j in rest if j == T.outer]
                on = s.across(t, rest[0]) if rest else None
                if on is None or s.about(on[0], o, a) != "turned" or not (
                        s.sheets[on[0]].side is side or on[0] in s.blends) or on[0] in seen:
                    kind = "floor" if inside else "face"
                    return out, _End(kind, inside != side, t, (level, level))
                far = self._at(t, rest[0], o, a)
                out.append(_Piece(t, "step", (self._at(t, q, o, a)[0], far[0]), (level, level)))
            else:
                if T.outer is not None:
                    solid = (T.outer == q) != side                                       # a plane that is not square
                elif t in s.blends:
                    solid = s.blends[t].kind == "fillet"
                return out, _End("other", solid, t, z)
            seen.add(t)
            i, k = t, rest[0]

    def _cylinders(self, c: _Chain) -> list[tuple[float, float, float, list[int]]]:
        """Radius, first and last place, and sheets of the cylinders of a chain; equal ones that touch are one."""
        out: list[tuple[float, float, float, list[int]]] = []
        for p in c.pieces:
            if self.s.sheets[p.sheet].kind != "cylinder" or p.role != "wall":
                continue
            if out and abs(out[-1][0] - p.r[0]) < self.tol and abs(out[-1][2] - p.z[0]) < self.tol:
                r, z0, _, ids = out[-1]
                out[-1] = (r, z0, p.z[1], [*ids, p.sheet])
            else:
                out.append((p.r[0], p.z[0], p.z[1], [p.sheet]))
        return out

    def _hole(self, c: _Chain) -> None:
        s = self.s
        shut = [e.solid for e in c.ends]
        if all(shut):
            self.holes |= {p.sheet for p in c.pieces}                                    # the wall of a cavity
            return
        first, last = (max(p.r) for p in (c.pieces[0], c.pieces[-1]))
        if shut[0] or not any(shut) and last > first + self.tol:
            c = c.turned()
        mouth, end = c.ends
        through = not end.solid
        z0, z1 = 0.5 * sum(mouth.z), 0.5 * sum(end.z)
        way = c.axis * (1.0 if z1 > z0 else -1.0)
        deepest = max(mouth.z + end.z) - min(mouth.z + end.z)
        cyl, walls = self._cylinders(c), [p for p in c.pieces if p.role == "wall"]
        m: dict[str, float] = {}
        why, sure = [], 1.0
        sheets = [p.sheet for p in c.pieces]
        if end.kind == "floor" and end.sheet is not None:
            sheets.append(end.sheet)
        lead = walls[0] if s.sheets[walls[0].sheet].kind == "cone" and walls[0].r[0] > walls[0].r[1] else None
        if not cyl:
            kind = "tapered hole" if walls[0].r[1] > self.tol or through else "dimple"
            m |= {"diameter": 2 * max(walls[0].r), "least_diameter": 2 * min(p.r[1] for p in walls), "depth": deepest,
                  "angle": 2 * (s.sheets[walls[0].sheet].form.angle or 0.0)}
        else:
            r = min(x[0] for x in cyl)
            m["diameter"] = 2 * r
            wide = lead.r[0] / lead.r[1] - 1.0 if lead is not None else 0.0
            tail = walls[-1] if end.kind == "tip" and s.sheets[walls[-1].sheet].kind == "cone" else None
            m["depth"] = abs(cyl[-1][2] - z0) if tail is not None or end.kind == "tip" else deepest
            if len(cyl) == 1 and lead is not None and wide >= SINK:
                kind = "countersunk hole"
                m |= {"sink_diameter": 2 * lead.r[0], "sink_angle": 2 * (s.sheets[lead.sheet].form.angle or 0.0)}
            elif len(cyl) == 1:
                kind = "through hole" if through else "blind hole"
            elif len(cyl) == 2 and cyl[0][0] > cyl[1][0] and any(p.role == "step" for p in c.pieces):
                kind = "counterbored hole"
                m |= {"bore_diameter": 2 * cyl[0][0], "bore_depth": abs(cyl[0][2] - z0)}
            else:
                kind = "stepped hole"
                m |= {"largest_diameter": 2 * max(x[0] for x in cyl), "steps": len(cyl)}
            if lead is not None and len(cyl) == 1:
                sure = _margin(wide, SINK)
                why.append(f"the cone at the mouth is {wide:.3g} times as wide as the radius; from {SINK:g} on it is "
                           "called a countersink")
            if lead is not None and kind != "countersunk hole":
                m |= {"chamfer": lead.r[0] - lead.r[1], "chamfer_angle": 2 * (s.sheets[lead.sheet].form.angle or 0.0)}
            if tail is not None:
                m["tip_angle"] = 2 * (s.sheets[tail.sheet].form.angle or 0.0)
            if through and s.sheets[walls[-1].sheet].kind == "cone" and walls[-1].r[1] > walls[-1].r[0]:
                m["far_chamfer"] = walls[-1].r[1] - walls[-1].r[0]
        why.insert(0, "surfaces with the material outside go all the way round one axis; "
                   + ("both ends are open" if through else f"one end is open, the other is shut by a {end.kind}"))
        at = c.origin + z0 * c.axis
        n = self.add(kind, sheets, at, way, m, through=through, confidence=sure, why=tuple(why))
        self.holes |= set(sheets)
        for x, y, z in zip(cyl, cyl[1:], cyl[2:], strict=False):
            if y[0] > max(x[0], z[0]) + self.tol and abs(y[2] - y[1]) <= y[0]:
                self.add("ring groove", y[3], c.origin + 0.5 * (y[1] + y[2]) * c.axis, way,
                         {"diameter": 2 * y[0], "width": abs(y[2] - y[1]), "depth": y[0] - max(x[0], z[0])},
                         confidence=_margin(abs(y[2] - y[1]), y[0]), part_of=n,
                         why=("a short piece of larger radius between two others",))

    def _shaft(self, c: _Chain) -> None:
        stands = [e.solid for e in c.ends]
        if stands[1] and not stands[0]:
            c, stands = c.turned(), stands[::-1]
        a, b = c.ends
        cyl, walls = self._cylinders(c), [p for p in c.pieces if p.role == "wall"]
        z0, z1 = 0.5 * sum(a.z), 0.5 * sum(b.z)
        way = c.axis * (1.0 if z1 > z0 else -1.0)
        length = max(a.z + b.z) - min(a.z + b.z)
        most = 2 * max(max(p.r) for p in walls)
        m = {"diameter": most, "length": length}
        if len(cyl) > 1:
            m |= {"least_diameter": 2 * min(x[0] for x in cyl), "steps": len(cyl)}
        sheets = [p.sheet for p in c.pieces]
        sheets += [e.sheet for e in c.ends if e.kind == "floor" and e.sheet is not None]
        sure, why = 1.0, ["surfaces with the material inside go all the way round one axis"]
        if all(stands):
            kind = "column"
            why.append("both ends stand on faces that reach further")
        elif stands[0]:
            kind = "boss"
            m["height"] = m.pop("length")
            why.append("one end stands on a face that reaches further, the other is free")
        elif length < most and any(self._carries(e) for e in c.ends):
            kind, m = "flange", {"diameter": most, "thickness": length}
            sure = _margin(length, most)
            why.append(f"flat, {length / most:.3g} times as long as wide (below 1), and something stands on its end")
        else:
            kind = "shaft" if length >= most else "disc"
            sure = _margin(length, most)
            why.append(f"both ends are free; length over diameter is {length / most:.3g}, from 1 on it is a shaft")
        n = self.add(kind, sheets, c.origin + z0 * c.axis, way, m, confidence=sure, why=tuple(why))
        self.shafts |= set(sheets)
        for j, (r, u, v, ids) in enumerate(cyl):
            near = [cyl[i][0] for i in (j - 1, j + 1) if 0 <= i < len(cyl)]
            wide = abs(v - u)
            if near and r >= COLLAR * max(near) and wide <= r:
                self.add("flange", ids, c.origin + 0.5 * (u + v) * c.axis, way,
                         {"diameter": 2 * r, "thickness": wide, "neck_diameter": 2 * max(near)}, part_of=n,
                         confidence=min(_margin(r / max(near), COLLAR), _margin(wide, r)),
                         why=(f"radius {r / max(near):.3g} times that of the neighbour (from {COLLAR:g} on), thickness "
                              f"{wide / r:.3g} of the radius (up to 1)",))
            if len(near) == 2 and r < min(near) - self.tol and wide <= r:
                self.add("ring groove", ids, c.origin + 0.5 * (u + v) * c.axis, way,
                         {"diameter": 2 * r, "width": wide, "depth": min(near) - r}, part_of=n,
                         confidence=_margin(wide, r), why=("a short piece of smaller radius between two others",))

    def _carries(self, e: _End) -> bool:
        """Whether something stands on the flat end of a bar."""
        if e.kind != "floor" or e.sheet is None:
            return False
        s = self.s
        rims = [k for k in range(len(s.sheets[e.sheet].rims)) if k != s.sheets[e.sheet].outer]
        return any(x and all(y.kind == "concave" for y in x) for k in rims for x in [s.links(e.sheet, k)])

    # ------------------------------------------------------------------------------------------ openings
    def _inner(self, i: int) -> list[int]:
        """Rims of a plane or a cylinder that enclose something within it."""
        q = self.s.sheets[i]
        if q.normal is not None:
            return [k for k in range(len(q.rims)) if k != q.outer]
        if q.kind != "cylinder" or q.side is None or not q.form.radius:
            return []
        x, y = _frame(q.axis)
        out = []
        for k, r in enumerate(q.rims):
            if r.turns(q.origin, q.axis):
                continue
            P = r.points - q.origin
            angle = np.unwrap(np.arctan2(P @ y, P @ x))
            flat = np.stack([q.form.radius * angle, P @ q.axis, np.zeros(len(P))], axis=1)
            if _area(flat, np.array([0.0, 0.0, 1.0 if q.side else -1.0])) < 0.0:
                out.append(k)
        # a cylinder that is no more than a patch has an outer rim that does not go round either: it has another sign
        return out

    def openings(self) -> None:
        s = self.s
        for q in s.sheets:
            if q.id in s.blends:
                continue
            for k in self._inner(q.id):
                links = s.links(q.id, k)
                if not links or any(x.kind != "convex" for x in links):
                    continue
                walls = {x.to for x in links}
                if walls & self.holes or walls & self.used or walls & self.shafts:
                    continue
                self._opening(q.id, k, walls)

    def _behind(self, walls: set[int], front: int) -> set[int]:
        """All sheets that hang together with these across inner corners and smooth edges."""
        seen, todo = set(walls), list(walls)
        while todo:
            for x in self.s.links(todo.pop()):
                if x.kind in ("concave", "smooth") and x.to >= 0 and x.to not in seen and x.to != front:
                    seen.add(x.to)
                    todo.append(x.to)
        return seen

    def _opening(self, front: int, rim: int, walls: set[int]) -> None:
        s = self.s
        F = s.sheets[front]
        behind = self._behind(walls, front)
        planes = [s.sheets[i] for i in behind if s.sheets[i].normal is not None]
        floors = [p for p in planes if p.id not in walls and p.outer is not None and all(
            x.kind != "convex" for x in s.links(p.id, p.outer))]
        if F.normal is not None:
            way = -F.normal
            floors = [p for p in floors if p.normal is not None and float(p.normal @ way) < -1.0 + 1e-9]
        elif floors:
            way = -floors[0].normal                                                               # type: ignore[operator]
        else:
            got = self._common_way([s.sheets[i] for i in walls])
            if got is None:
                return
            way = got * (1.0 if float(got @ (s.sheets[next(iter(walls))].points.mean(axis=0)
                                             - F.rims[rim].points.mean(axis=0))) > 0 else -1.0)
        top = float((F.rims[rim].points @ way).min())
        other = [(i, k) for i in behind for k in range(len(s.sheets[i].rims))
                 for x in s.links(i, k) if x.kind == "convex" and x.to not in behind and x.to != front]
        if floors:
            through = False
            depth = max(float(p.origin @ way) for p in floors) - top
        elif other:
            through = True
            depth = max(float((s.sheets[i].rims[k].points @ way).max()) for i, k in other) - top
        else:
            return
        ring = [s.sheets[i] for i in walls]
        fillets = [b for i in behind for x in s.links(i) if x.over is not None for b in [x.over]
                   if s.blends[x.over].kind == "fillet" and x.to in behind]
        corners = [b for b in set(fillets) if s.sheets[b].kind == "cylinder"
                   and float(np.linalg.norm(np.cross(s.sheets[b].axis, way))) < 1e-6]
        shape, m, middle = self._outline(ring, way, facing=True)
        why = [f"an opening in face {F.faces[0]} whose edges are all outer edges; "
               + ("no floor behind it" if through else f"floors behind it: {len(floors)}")]
        sure = 1.0
        radii = sorted({round(s.blends[b].size, 9) for b in corners})
        if radii:
            m["corner_radius"] = s.blends[corners[0]].size if len(radii) == 1 else radii[0]
        if shape == "obround":
            kind = "slot"
            m["area"] = m["width"] * (m["length"] - m["width"]) + math.pi / 4 * m["width"] ** 2
            why.append("two parallel walls and two half cylinders of one radius")
        elif shape == "rectangle":
            ratio = m["length"] / m["width"]
            m["area"] = m["width"] * m["length"] - (4.0 - math.pi) * sum(s.blends[b].size ** 2 for b in corners) / 4.0
            kind = "slot" if ratio >= LONG else "window" if through else "pocket"
            sure = _margin(ratio, LONG)
            why.append(f"four walls in two parallel pairs; length over width is {ratio:.3g}, from {LONG:g} on it is "
                       "called a slot")
        else:
            kind = "window" if through else "pocket"
            normal = F.normal if F.normal is not None else -way
            m["area"] = abs(_area(F.rims[rim].points, normal))
            why.append("walls of another outline")
        if middle is None:
            P = F.rims[rim].points
            middle = 0.5 * (P.min(axis=0) + P.max(axis=0))
        middle = middle + (top - float(middle @ way)) * way
        m["depth"] = depth
        bottom = sorted({round(s.blends[b].size, 9) for b in set(fillets) - set(corners)})
        if bottom and not through:
            m["floor_radius"] = bottom[0]
        if len(floors) > 1:
            m["levels"] = len(floors)
        self.used |= behind
        # smaller holes in the floor are features of their own; what a hole has taken stays with it
        self.add(kind, sorted(behind - self.holes), middle, way, m, through=through, confidence=sure, why=tuple(why))

    def _common_way(self, walls: Sequence[Any]) -> np.ndarray | None:
        """The direction that all walls are parallel to."""
        across = [w.normal for w in walls if w.normal is not None]
        along = [w.axis for w in walls if w.kind == "cylinder"]
        if along:
            a = along[0]
        else:
            pairs = [np.cross(x, y) for i, x in enumerate(across) for y in across[i + 1:]]
            a = max(pairs, key=lambda v: float(np.linalg.norm(v)), default=np.zeros(3))
            if float(np.linalg.norm(a)) < 1e-6:
                return None
            a = _unit(a)
        ok = all(abs(float(n @ a)) < 1e-6 for n in across) and all(
            float(np.linalg.norm(np.cross(b, a))) < 1e-6 for b in along)
        return np.asarray(a) if ok else None

    def _outline(self, walls: Sequence[Any], way: np.ndarray, facing: bool
                 ) -> tuple[str, dict[str, float], np.ndarray | None]:
        """Form and size of a ring of walls; ``facing``: they face each other (an opening) or not (a boss)."""
        flat = [w for w in walls if w.normal is not None and abs(float(w.normal @ way)) < 1e-6]
        ends = [w for w in walls if w.kind == "cylinder" and float(np.linalg.norm(np.cross(w.axis, way))) < 1e-6]
        if len(flat) + len(ends) != len(walls):
            return "other", {}, None
        sign = 1.0 if facing else -1.0
        pairs = []
        for i, a in enumerate(flat):
            for b in flat[i + 1:]:
                gap = float((b.origin - a.origin) @ a.normal) * sign
                if float(a.normal @ b.normal) < -1.0 + 1e-9 and gap > self.tol:
                    pairs.append((gap, a, b))
        if len(flat) == 2 and len(ends) == 2 and len(pairs) == 1:
            (gap, a, _), (p, q) = pairs[0], ends
            r = p.form.radius
            if abs(r - q.form.radius) < self.tol and abs(gap - 2 * r) < self.tol:
                d = q.origin - p.origin
                d = d - float(d @ way) * way
                return "obround", {"width": gap, "length": float(np.linalg.norm(d)) + 2 * r}, p.origin + 0.5 * d
        if len(flat) == 4 and not ends and len(pairs) == 2:
            (g1, a1, b1), (g2, a2, b2) = sorted(pairs, key=lambda t: t[0])
            if abs(float(a1.normal @ a2.normal)) < 1e-6:
                p = a1.origin - float(a1.origin @ way) * way
                p = p + (0.5 * float((a1.origin + b1.origin) @ a1.normal) - float(p @ a1.normal)) * a1.normal
                p = p + (0.5 * float((a2.origin + b2.origin) @ a2.normal) - float(p @ a2.normal)) * a2.normal
                return "rectangle", {"width": g1, "length": g2}, p
        return "other", {}, None

    # ------------------------------------------------------------------------------------------ grooves
    def grooves(self) -> None:
        """A floor between two walls that face each other: a groove when nothing else stands around it, a notch when a
        third wall shuts one end, a recess when there is more to it; one feature for one hollow."""
        s = self.s
        seen: set[frozenset[int]] = set()
        for f in s.sheets:
            if f.normal is None or f.outer is None or f.id in self.used | self.holes | self.shafts or f.id in s.blends:
                continue
            links = s.links(f.id, f.outer)
            if not any(x.kind == "convex" for x in links):
                continue
            around = {x.to for x in links if x.kind == "concave" and x.to >= 0 and x.to not in self.holes}
            walls = sorted(w for w in around if s.sheets[w].normal is not None
                           and abs(float(self._normal(w) @ f.normal)) < 1e-6)
            facing = [(a, b, g) for k, a in enumerate(walls) for b in walls[k + 1:]
                      for g in [float((s.sheets[b].origin - s.sheets[a].origin) @ self._normal(a))]
                      if float(self._normal(a) @ self._normal(b)) < -1.0 + 1e-9 and g > self.tol]
            if not facing:
                continue
            a, b, gap = facing[0]
            n = self._normal(a)
            along = _unit(np.cross(f.normal, n))
            back = sorted(around - {a, b})
            plain = not back or len(back) == 1 and back[0] in walls and abs(
                float(self._normal(back[0]) @ along)) > 1 - 1e-6
            if not plain:
                self._recess(f.id, len(facing))
                continue
            z = float(f.origin @ f.normal)
            deep = min(float((s.sheets[w].points @ f.normal).max()) - z for w in (a, b))
            x = f.points @ along
            middle = f.origin + (0.5 * gap - float((f.origin - s.sheets[a].origin) @ n)) * n
            if not back:
                middle = middle + (0.5 * float(x.min() + x.max()) - float(middle @ along)) * along
                self.used |= {a, b}
                self.add("groove", (f.id, a, b), middle + deep * f.normal, -f.normal,
                         {"width": gap, "length": float(np.ptp(x)), "depth": deep}, through=False,
                         why=("a floor between two walls that face each other, open at both ends",))
            elif frozenset((f.id, a, b, *back)) not in seen:
                seen.add(frozenset((f.id, a, b, *back)))
                corner = float(s.sheets[back[0]].origin @ along)
                middle = middle + (corner - float(middle @ along)) * along
                legs = sorted((deep, float(np.ptp(x))))
                self.used |= {a, b}
                self.add("notch", (f.id, a, b, *back), middle, _unit(-f.normal - self._normal(back[0])),
                         {"width": gap, "leg": legs[0], "other_leg": legs[1]}, through=False,
                         why=("two walls that face each other, an inner corner between them, open to two sides",))

    def _recess(self, floor: int, pairs: int) -> None:
        behind = self._behind({floor}, -1)
        P = np.concatenate([self.s.sheets[i].points for i in behind])
        self.used |= behind
        self.add("recess", sorted(behind - self.holes), 0.5 * (P.min(axis=0) + P.max(axis=0)), -self._normal(floor),
                 {"surfaces": len(behind), "floor_area": self.s.sheets[floor].area}, through=False,
                 why=(f"a hollow of {len(behind)} surfaces that hang together in inner corners; {pairs} pairs of walls "
                      "face each other over one floor, and it has no simple form",))

    def _normal(self, i: int) -> np.ndarray:
        n = self.s.sheets[i].normal
        assert n is not None
        return n

    # ------------------------------------------------------------------------------------------ what stands out
    def _back_to_back(self) -> list[tuple[int, int, float]]:
        """Pairs of parallel planes with nothing but material between them at one place at least, and their distance."""
        s = self.s
        flat = [q for q in s.sheets if q.normal is not None and s.blends.get(q.id) is None]
        if len(flat) < 2:
            return []
        N = np.array([q.normal for q in flat])
        O = np.array([q.origin for q in flat])
        i, j = np.nonzero(np.triu(N @ N.T < -1.0 + 1e-9, 1))
        t = np.einsum("ij,ij->i", O[i] - O[j], N[i])
        ok = t > self.tol
        return [(flat[a].id, flat[b].id, float(d)) for a, b, d in zip(i[ok], j[ok], t[ok], strict=True)]

    def _behind_it(self, a: int, b: int, t: float) -> bool:
        """Whether some place of sheet a has sheet b behind it, with material all the way."""
        from toporlogy.cad.adjacency import _places
        s = self.s
        A = s.sheets[a]
        assert A.normal is not None
        B = s.sheets[b].points
        P = np.concatenate([_places(s.part, f, 60) for f in A.faces])
        x, y = _frame(A.normal)
        lo, hi = np.array([B @ x, B @ y]).min(axis=1), np.array([B @ x, B @ y]).max(axis=1)
        here = np.stack([P @ x, P @ y], axis=1)
        P = P[((here >= lo) & (here <= hi)).all(axis=1)]
        if not len(P):
            return False
        P = P[np.linspace(0, len(P) - 1, min(len(P), 6)).astype(int)]
        e = 1e-3 * t
        ways = np.concatenate([P - A.normal * (x_ * t) for x_ in (0.25, 0.5, 0.75)] + [P - A.normal * (t - e),
                                                                                        P - A.normal * (t + e)])
        got = inside_part(s.part, ways).reshape(5, -1)
        return bool(((got[:4] > 0).all(axis=0) & (got[4] < 0)).any())

    def standing(self) -> None:
        """Ribs: thin, with both sides on one face; and bosses that are not round."""
        s = self.s
        pairs = self._back_to_back()
        self.pairs = pairs
        base: dict[int, dict[int, None]] = {}
        for a, b, _ in pairs:
            for i in (a, b):
                if i not in base:
                    base[i] = dict.fromkeys(x.to for x in s.links(i) if x.kind == "concave" and x.to >= 0
                                            and s.sheets[x.to].normal is not None)
        ribs: set[int] = set()
        for a, b, t in sorted(pairs, key=lambda p: p[2]):
            if a in ribs or b in ribs:
                continue
            A = s.sheets[a]
            assert A.normal is not None
            floors = [c for c in base[a] if abs(float(self._normal(c) @ A.normal)) < 1e-6
                      and any(self._one_plane(c, d) for d in base[b])]
            if not floors:
                continue
            c = floors[0]
            n = self._normal(c)
            z = float(s.sheets[c].origin @ n)
            high = min(float((s.sheets[i].points @ n).max()) - z for i in (a, b))
            e = np.cross(A.normal, n)
            x = np.concatenate([s.sheets[i].points @ e for i in (a, b)])
            long = float(np.ptp(x))
            if t > high or LONG * t > long or not self._behind_it(a, b, t):
                continue
            ribs |= {a, b}
            edge = [{y.to for y in s.links(i) if y.kind in ("convex", "smooth") and y.to >= 0} for i in (a, b)]
            both = sorted(edge[0] & edge[1])
            middle = A.origin - 0.5 * t * A.normal
            middle = middle + (z - float(middle @ n)) * n + (0.5 * float(x.min() + x.max()) - float(middle @ e)) * e
            self.add("rib", (a, b, *both), middle, n, {"thickness": t, "height": high, "length": long,
                                                       "bases": len({c for c in floors})},
                     confidence=min(_margin(high, t), _margin(long, LONG * t)),
                     why=(f"two parallel planes back to back on one face; height {high / t:.3g} and length "
                          f"{long / t:.3g} times the thickness (from 1 and {LONG:g} on)",))
        for q in s.sheets:
            up = q.normal
            if up is None or q.id in s.blends:
                continue
            for k in self._inner(q.id):
                links = s.links(q.id, k)
                walls = {x.to for x in links}
                if not links or any(x.kind != "concave" for x in links) or walls & (self.shafts | ribs | self.used):
                    continue
                shape, m, centre = self._outline([s.sheets[i] for i in walls], up, facing=False)
                if shape == "other":
                    m["area"] = abs(_area(q.rims[k].points, up))
                if centre is None:
                    P = q.rims[k].points
                    centre = 0.5 * (P.min(axis=0) + P.max(axis=0))
                z = float(q.origin @ up)
                m["height"] = max(float((s.sheets[i].points @ up).max()) for i in walls) - z
                tops = {x.to for i in walls for x in s.links(i) if x.kind == "convex" and x.to >= 0
                        and s.about(x.to, q.origin, up) == "flat" and float(self._normal(x.to) @ up) > 0.0}
                self.add("boss", (*sorted(walls), *sorted(tops)), centre + (z - float(centre @ up)) * up, up, m,
                         why=("it stands on one face, all round in inner corners",))

    def _one_plane(self, c: int, d: int) -> bool:
        n = self._normal(c)
        apart = float((self.s.sheets[d].origin - self.s.sheets[c].origin) @ n)
        return float(self._normal(d) @ n) > 1.0 - 1e-9 and abs(apart) < self.tol

    # ------------------------------------------------------------------------------------------ plates and tubes
    def plates(self) -> None:
        """Flanges: a thin plate that turns off from another one along an edge."""
        s = self.s
        inner: dict[int, set[int]] = {}
        outer: dict[int, set[int]] = {}
        for a, b, _ in self.pairs:
            for i in (a, b):
                if i not in inner:
                    ls = s.links(i)
                    inner[i] = {x.to for x in ls if x.kind == "concave"}
                    outer[i] = {x.to for x in ls if x.kind == "convex"}
        done: set[frozenset[int]] = set()
        thin: dict[tuple[int, int], float] = {}
        for a, b, t in self.pairs:
            thin[a, b] = thin[b, a] = t

        def free(i: int, e: np.ndarray) -> bool:
            """No second inner corner along the direction e: the plate ends there."""
            return sum(1 for j in inner[i] if s.sheets[j].normal is not None
                       and abs(float(self._normal(j) @ e)) < 1e-6) == 1
        for (a, b), t in thin.items():                                  # a: the side in the inner corner, b: behind it
            for c in inner[a]:
                for d in outer[b]:
                    if (c, d) not in thin or frozenset((a, b, c, d)) in done:
                        continue
                    A, C = s.sheets[a], s.sheets[c]
                    assert A.normal is not None and C.normal is not None
                    turn = _angle(A.normal, C.normal)
                    if turn < math.radians(10) or turn > math.radians(170):
                        continue
                    u = thin[c, d]
                    e = _unit(np.cross(A.normal, C.normal))
                    # how far each plate reaches from the corner, along itself
                    corner = _meet(A, C)
                    va, vc = np.cross(e, A.normal), np.cross(e, C.normal)
                    ra = np.abs((A.points - corner) @ va).max()
                    rc = np.abs((C.points - corner) @ vc).max()
                    if t > THIN * ra or u > THIN * rc:
                        continue
                    done.add(frozenset((a, b, c, d)))
                    if not (self._behind_it(a, b, t) and self._behind_it(c, d, u)):
                        continue
                    ends = free(a, e), free(c, e)
                    if not any(ends):                                                    # both go on: a closed section
                        continue
                    first = ends[0] and (ra <= rc or not ends[1])
                    P, plate, reach, thick, v = ((A, (a, b), ra, t, va) if first else (C, (c, d), rc, u, vc))
                    apart = _margin(max(ra, rc) / min(ra, rc), 1.0) if all(ends) else 1.0
                    if float((P.points.mean(axis=0) - corner) @ v) < 0:
                        v = -v
                    x = P.points @ e
                    self.add("flange", plate, corner + (0.5 * float(x.min() + x.max()) - float(corner @ e)) * e, v,
                             {"thickness": thick, "height": float(reach), "length": float(np.ptp(x)),
                              "corner_angle": math.pi - turn},
                             confidence=min(apart, _margin(t / ra, THIN), _margin(u / rc, THIN)),
                             why=("two thin plates meet in an inner corner on one side and an outer one on the other; "
                                  f"this one reaches {float(reach):.3g} from it, "
                                  f"the other {float(rc if first else ra):.3g}",))

    def cavities(self) -> None:
        part = self.s.part
        for solid in part.solids:
            for k in solid.shells[1:]:
                faces = tuple(sorted(f for f, _ in part.shells[k].faces))
                raw = part.parts_of_shape["faces"]
                o = np.asarray(part.faces[faces[0]].centre)
                got = [(face_integrals(raw[f], o), part.faces[f].sense) for f in faces]
                volume = -math.fsum(g.volume * s for g, s in got)
                first = -sum(g.first * s for g, s in got)
                self.items.append(Feature("cavity", faces, _point(o + first / volume), (0.0, 0.0, 0.0),
                                          {"volume": volume, "area": math.fsum(part.faces[f].area for f in faces)},
                                          through=False, why=("a closed surface inside the solid",)))

    def hollow(self) -> None:
        """An opening along the whole of a part that is longer than wide."""
        s, part = self.s, self.s.part
        if not part.solids:
            return
        P = np.concatenate([q.points for q in s.sheets if len(q.points)] or [np.empty((0, 3))])
        for n, f in enumerate(tuple(self.items)):
            if not f.through or f.part_of is not None or f.kind == "groove" or not len(P):
                continue
            a = np.asarray(f.way)
            x, y = _frame(a)
            long = float(np.ptp(P @ a))
            wide = max([_widest(np.stack([P @ x, P @ y], axis=1)),
                        *(2 * (q.form.radius or 0.0) for q in s.sheets if q.id in self.shafts and q.kind == "cylinder"
                          and s.about(q.id, np.asarray(f.place), a) == "turned")])
            m = f.measures
            if m["depth"] < 0.999 * long or long < SLENDER * wide:
                continue
            hole = math.pi / 4 * m["diameter"] ** 2 if "diameter" in m else m["area"]
            share = hole / (hole + part.volume / long)
            if share < HOLLOW:
                continue
            self.items.append(Feature("hollow section", f.faces, f.place, f.way,
                                      {"length": long, "width": wide, "opening_area": hole,
                                       "wall_area": part.volume / long}, through=True, part_of=n,
                                      confidence=min(_margin(long / wide, SLENDER), _margin(share, HOLLOW)),
                                      why=(f"an opening from end to end of a part {long / wide:.3g} times as long as "
                                           f"wide (from {SLENDER:g} on); it takes {share:.0%} of the section (from "
                                           f"{HOLLOW:.0%} on)",)))

    # ------------------------------------------------------------------------------------------ blends
    def blends(self) -> None:
        """Roundings and chamfers; those of one size that hang together are one."""
        s = self.s
        root = {i: i for i, b in s.blends.items() if b.kind != "corner"}

        def find(i: int) -> int:
            while root[i] != i:
                i = root[i]
            return i
        near: dict[int, set[int]] = {}
        for i in s.blends:
            near[i] = {b for r in s.sheets[i].rims for b in r.beyond if b in s.blends}
            if s.blends[i].kind == "corner":
                continue
            step = set(near[i])
            for c in near[i]:                                                           # across a corner to the next
                if s.blends[c].kind == "corner":
                    step |= {b for r in s.sheets[c].rims for b in r.beyond if b in root}
            for j in step & root.keys():
                x, y = s.blends[i], s.blends[j]
                same = abs(x.size - y.size) < self.tol if x.kind != "chamfer" else all(
                    abs(p - q) < self.tol for p, q in zip(sorted(x.legs), sorted(y.legs), strict=True))
                if x.kind == y.kind and same:
                    root[find(i)] = find(j)
        groups: dict[int, list[int]] = {}
        for i in root:
            groups.setdefault(find(i), []).append(i)
        owner = {face: n for n, f in enumerate(self.items) if f.kind in ("pocket", "slot", "window")
                 for face in f.faces}
        for ids in groups.values():
            b: Blend = s.blends[ids[0]]
            corners = sorted({c for i in ids for c in near[i] if s.blends[c].kind == "corner"})
            length = 0.0
            for i in ids:
                for r in s.sheets[i].rims:
                    for (e, _), t in zip(r.uses, r.beyond, strict=True):
                        if t in s.blends[i].between:
                            length += 0.5 * s.part.edges[e].length
            q = s.sheets[ids[0]]
            at = q.points.mean(axis=0)
            tangent = q.axis if q.kind in ("cylinder", "torus") else np.zeros(3)
            m = {"radius": b.size, "length": length} if b.kind != "chamfer" else {
                "width": b.size, "leg": min(b.legs), "other_leg": max(b.legs), "length": length}
            ratio = max(s.blends[i].ratio for i in ids)
            sure = 1.0 - ratio if b.kind != "chamfer" else min(_margin(ratio, 1.0 / 3.0), length / b.size)
            sides = {owner[f] for i in ids for t in s.blends[i].between for f in s.sheets[t].faces if f in owner}
            inside = all(any(f in owner for f in s.sheets[t].faces) for i in ids for t in s.blends[i].between)
            self.add(b.kind, [*ids, *corners], at, tangent, m, confidence=max(0.0, min(1.0, sure)),
                     part_of=next(iter(sides)) if len(sides) == 1 and inside and b.kind == "fillet" else None,
                     why=(f"it runs smoothly into two faces; the longer leg is {ratio:.3g} of the narrower one"
                          if b.kind != "chamfer" else f"a plane {ratio:.3g} times as wide as the narrower of the two "
                          "that it joins (below 1/3)",))


def _widest(P: np.ndarray) -> float:
    """The largest distance of two points of a plane."""
    try:
        H = P[ConvexHull(P).vertices]
    except QhullError:                                                                   # all on one line
        H = P[[int(i) for x in (P[:, 0], P[:, 1]) for i in (x.argmin(), x.argmax())]]
    return float(np.linalg.norm(H[:, None] - H[None], axis=2).max())


def _meet(A: Any, C: Any) -> np.ndarray:
    """A point on the line in which two planes meet."""
    e = _unit(np.cross(A.normal, C.normal))
    M = np.stack([A.normal, C.normal, e])
    return np.asarray(np.linalg.solve(M, np.array([A.normal @ A.origin, C.normal @ C.origin, e @ A.origin])))


def _point(v: Any) -> Point:
    return float(v[0]), float(v[1]), float(v[2])
