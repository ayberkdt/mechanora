"""Leaving features of a part out: holes closed, roundings made sharp again, bosses and ribs taken off.

    found = find_features(part)
    s = simplify(found, [3, 7], protect=["bearing seat"])
    s.part, s.removed, s.kept                                   # what is left; what went; what stayed and why

Leaving a detail out is a decision about a calculation and not about its size: the smallest rounding of a part can be
the place where it breaks. This module only carries out what it is told; which details may go is asked in
:mod:`toporlogy.workflow.details`, with the stresses at hand.

**How.** The faces of a feature go, and the faces around it are extended until they meet [the kernel's defeaturing]. Its
roundings and chamfers and the features that belong to it go with it. A cavity is left out by leaving out its surface.

**What is checked.** The result must be a sound solid. Where the feature's own measures say what its volume is
(:func:`feature_volume`), the volume of the part must have changed by just that, to a millionth of the feature's volume.
A feature that fails either stays, with the reason in ``kept``. So does one that would remove or change a protected
face."""
from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any


from toporlogy.cad.features import Feature, PartFeatures
from toporlogy.cad.findings import examine
from toporlogy.cad.healing import CadChange, _carried, _put_together, change_of, without_faces
from toporlogy.cad.model import CadPart, cad_part

__all__ = ["Simplified", "feature_volume", "pick_features", "simplify"]

INWARD = ("through hole", "blind hole", "countersunk hole", "counterbored hole", "stepped hole", "tapered hole",
          "slot", "pocket", "window", "groove", "notch", "recess", "cavity", "fillet", "ring groove")
"""Features whose removal does not cut into the part: they are filled. A fillet is material, and its removal takes it
away; it stands here because it lies in an inner corner."""


@dataclass(frozen=True)
class Simplified:
    """``removed``: numbers of the features that went; ``kept``: number to the reason for those that were asked for and
    stayed; ``change``: from the old part to the new one; ``volumes``: of the removed features where their measures give
    it, positive where material came in; ``names``: what became of the named faces."""

    part: CadPart
    removed: tuple[int, ...]
    kept: Mapping[int, str]
    change: CadChange
    volumes: Mapping[int, float]
    names: Mapping[str, str] = field(default_factory=dict)


def pick_features(found: PartFeatures, *kinds: str, below: float | None = None) -> tuple[int, ...]:
    """Numbers of the features of some kinds (all, if none is named), with their main size below a length: the diameter
    of a hole or a boss, the radius of a rounding, the width of the rest. A size is no reason to leave something out."""
    out = []
    for i, f in enumerate(found.items):
        if kinds and f.kind not in kinds:
            continue
        m = f.measures
        size = next((m[k] for k in ("diameter", "radius", "leg", "width", "thickness") if k in m), math.inf)
        if below is None or size < below:
            out.append(i)
    return tuple(out)


def feature_volume(f: Feature) -> float | None:
    """The volume that the part gains when the feature is left out, from its measures alone; None where they do not say
    it (a mouth that is not flat, a floor with roundings, faces that meet at other angles)."""
    m = f.measures
    if f.kind == "cavity":
        return m["volume"]
    round_ = math.pi / 4.0
    if f.kind in ("through hole", "blind hole", "countersunk hole", "counterbored hole"):
        if "far_chamfer" in m:
            return None
        r, depth = m["diameter"] / 2, m["depth"]
        v = math.pi * r * r * depth
        wide = m.get("sink_diameter", 0.0) / 2 - r if "sink_diameter" in m else m.get("chamfer", 0.0)
        angle = m.get("sink_angle", m.get("chamfer_angle"))
        if wide > 0.0 and angle:
            h = wide / math.tan(angle / 2)
            v += math.pi * h / 3 * (r * r + r * (r + wide) + (r + wide) ** 2) - math.pi * r * r * h
        if "tip_angle" in m:
            v += math.pi / 3 * r ** 3 / math.tan(m["tip_angle"] / 2)
        if "bore_diameter" in m:
            v += round_ * (m["bore_diameter"] ** 2 - m["diameter"] ** 2) * m["bore_depth"]
        return v
    if f.kind in ("slot", "pocket", "window") and "floor_radius" not in m and "levels" not in m:
        return m["area"] * m["depth"]
    if f.kind == "notch":
        return m["width"] * m["leg"] * m["other_leg"]
    if f.kind == "boss":
        return -(round_ * m["diameter"] ** 2 if "diameter" in m else m.get("area", m.get("width", 0.0)
                                                                           * m.get("length", 0.0))) * m["height"]
    if f.kind == "rib":
        return -m["thickness"] * m["height"] * m["length"]
    return None


def _with_it(found: PartFeatures, i: int) -> set[int]:
    """Faces of a feature with those of all that belongs to it: its parts, and the blends at its surfaces."""
    s = found.surfaces
    faces = set(found.items[i].faces)
    todo = [i]
    while todo:
        k = todo.pop()
        for j, f in enumerate(found.items):
            if f.part_of == k and f.kind not in ("hollow section", "flange") and not set(f.faces) <= faces:
                faces |= set(f.faces)
                todo.append(j)
    if found.items[i].kind in ("fillet", "round", "chamfer"):
        return faces
    sheets = {s.of[f] for f in faces}
    near = {b for b, w in s.blends.items() if w.kind != "corner" and set(w.between) & sheets}
    corners = {b for b, w in s.blends.items() if w.kind == "corner"
               and any(x in near | sheets for r in s.sheets[b].rims for x in r.beyond)}
    return faces | {f for b in near | corners for f in s.sheets[b].faces}


def simplify(found: PartFeatures, leave_out: Iterable[int], protect: Sequence[int | str] = ()) -> Simplified:
    """The part without some of its features. ``protect``: numbers or names of faces that must stay exactly as they
    are."""
    part = found.part
    safe = {part.face(f).id for f in protect}
    wanted = list(dict.fromkeys(leave_out))
    bad = [i for i in wanted if not 0 <= i < len(found.items)]
    if bad:
        raise ValueError(f"there is no feature {bad[0]}; there are {len(found.items)}")
    kept: dict[int, str] = {}
    groups: dict[int, set[int]] = {}
    for i in wanted:
        f = found.items[i]
        if f.kind in ("shaft", "disc", "column", "hollow section", "recess", "flange", "ring groove"):
            kept[i] = f"a {f.kind} is not a detail that can be left out here"
            continue
        faces = _with_it(found, i)
        touched = safe & ({g for x in faces for g in part.neighbours(x)} | faces)
        if touched:
            word = next(part.faces[t].name or str(t) for t in sorted(touched))
            kept[i] = f"the protected face {word} would be changed"
            continue
        groups[i] = faces
    removed: list[int] = []
    volumes: dict[int, float] = {}
    now = part
    ids = {f.id: part.parts_of_shape["faces"][f.id] for f in part.faces}

    def attempt(which: Sequence[int]) -> CadPart | str:
        """The present part without the features, or why not."""
        raw = now.parts_of_shape["faces"]
        at = {hash(x): k for k, x in enumerate(raw)}
        own: list[int] = []
        for i in which:
            for f in groups[i]:
                k = at.get(hash(ids[f]))
                if k is None or not raw[k].IsSame(ids[f]):
                    return "one of its faces was changed when another feature was left out"
                own.append(k)
        if all(found.items[i].kind == "cavity" for i in which):
            shape: Any = _without_shells(now, set(own))
        else:
            shape = without_faces(now, own)
        if shape is None:
            return "the faces around it do not meet when it is left out"
        new = cad_part(shape, part.name)
        if not new.solids or len(new.solids) != len(now.solids):
            return "the part does not stay a solid without it"
        wrong = [x for x in examine(new, deep=False) if x.level == "error"]
        if wrong:
            return f"the part would have an error without it: {wrong[0].text}"
        want = [feature_volume(found.items[i]) for i in which]
        if all(v is not None for v in want) and all(not _mixed(found, i) for i in which):
            total = math.fsum(v for v in want if v is not None)
            grown = new.volume - now.volume
            # a hole or a boss on a curved face ends in that face and not in a plane: its measures say the size only
            near = 1e-6 if all(_flat(found, i) for i in which) else 0.5
            if abs(grown - total) > near * math.fsum(abs(v) for v in want if v is not None) + 1e-12 * now.volume:
                return f"the volume changed by {grown:.6g} mm3 and not by {total:.6g}, which its measures say"
        return new
    cavities = [i for i in groups if found.items[i].kind == "cavity"]
    others = [i for i in groups if i not in cavities]
    for together in (cavities, others):
        if not together:
            continue
        got = attempt(together)
        if isinstance(got, CadPart):
            now, removed = got, removed + together
            continue
        for i in together:                                                               # one by one, to know which
            one = attempt([i])
            if isinstance(one, CadPart):
                now = one
                removed.append(i)
            else:
                kept[i] = one
    for i in removed:
        v = feature_volume(found.items[i])
        if v is not None:
            volumes[i] = v
    names = {f.name: f.id for f in part.faces if f.name is not None}
    states: dict[str, str] = {}
    if names and removed:
        now, states = _carried(part, now, names)
    return Simplified(now, tuple(removed), kept, change_of(part, now), volumes, states)


def _mixed(found: PartFeatures, i: int) -> bool:
    """Whether something else stands at the feature that its own measures do not count: a rounding, a crossing hole."""
    f = found.items[i]
    more = _with_it(found, i) - set(f.faces)
    inner = {x for g in found.items if g.part_of == i for x in g.faces}
    if more - inner:
        return True
    s = found.surfaces
    rims = [r for x in {s.of[a] for a in f.faces} for r in s.sheets[x].rims]
    others = {s.of[x] for j, g in enumerate(found.items) if j != i and g.part_of != i and f.part_of != j
              and g.kind not in ("shaft", "disc", "hollow section") for x in g.faces} - {s.of[a] for a in f.faces}
    return any(b in others for r in rims for b in r.beyond)


def _flat(found: PartFeatures, i: int) -> bool:
    """Whether the faces around the mouth of a feature are planes."""
    s = found.surfaces
    own = {s.of[f] for f in _with_it(found, i)}
    return all(s.sheets[b].kind == "plane" for x in own for r in s.sheets[x].rims for b in r.beyond if b not in own)


def _without_shells(part: CadPart, faces: set[int]) -> Any:
    from toporlogy.cad.kernel import occ
    K = occ()
    out = []
    for solid in part.solids:
        stay = [h for h in solid.shells if not {f for f, _ in part.shells[h].faces} <= faces]
        b = K.BRepBuilderAPI_MakeSolid()
        for h in stay:
            b.Add(K.as_shell(part.parts_of_shape["shells"][h]))
        out.append(b.Solid())
    return _put_together(out)
