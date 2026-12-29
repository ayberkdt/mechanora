"""What the features of a part may mean: guesses that name what they rest on. None is carried out here.

    for s in suggestions_for(find_features(part)): print(s)
    #   screw (0.8): faces 12 13 may take a screw M8: a through hole of 9 mm, the medium clearance hole of M8

:mod:`toporlogy.cad.features` says what is there. This module says what somebody may want to do about it: smaller cells
where the stress will rise, screws, pins, places where two parts may touch. Every suggestion holds the numbers of the
features that it comes from (``because``), and it is data and nothing else: it changes no part, no mesh and no model.
Whoever takes it up decides.

**Confidence** here is not that of the observation. It is what the kind of guess deserves at most, times the confidence
of the features behind it: 0.9 where the reason is mechanics (stress rises at an inner rounding), 0.8 where the size
fits a standard and the place a pattern, 0.5 where only a size fits. These three numbers are set and not measured."""
from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from toporlogy.cad.features import Feature, PartFeatures
from toporlogy.cad.patterns import FeaturePattern, patterns
from toporlogy.core.bolted_joint import COARSE_PITCH
from toporlogy.references import cite

__all__ = ["CLEARANCE", "Suggestion", "fastener", "suggestions_for"]

CLEARANCE = {"M3": (3.2, 3.4, 3.6), "M4": (4.3, 4.5, 4.8), "M5": (5.3, 5.5, 5.8), "M6": (6.4, 6.6, 7.0),
             "M8": (8.4, 9.0, 10.0), "M10": (10.5, 11.0, 12.0), "M12": (13.0, 13.5, 14.5), "M16": (17.0, 17.5, 18.5),
             "M20": (21.0, 22.0, 24.0), "M24": (25.0, 26.0, 28.0)}
"""Diameters of clearance holes in mm: fine, medium, coarse [iso_273]."""
HOLES = ("through hole", "blind hole", "countersunk hole", "counterbored hole", "stepped hole")
MECHANICS, STANDARD, SIZE = 0.9, 0.8, 0.5


@dataclass(frozen=True)
class Suggestion:
    """``kind``: "cells" (``value``: edge length in mm), "sharp corner" (``value``: angle of the material, radians),
    "screw" and "tapped hole" (``name``: the thread), "pin" (``value``: diameter); ``because``: numbers of the
    features; ``faces``: where."""

    kind: str
    faces: tuple[int, ...]
    because: tuple[int, ...]
    text: str
    confidence: float
    value: float | None = None
    name: str | None = None

    def __str__(self) -> str:
        return f"{self.kind} ({self.confidence:.2g}): faces {' '.join(map(str, self.faces))}: {self.text}"


@cite("iso_273", note="diameters of clearance holes, from memory")
def fastener(diameter: float, through: bool, tolerance: float = 0.05) -> tuple[str, str] | None:
    """Thread that a hole of this diameter fits, and how: a clearance hole when it goes through, else the core hole of
    a coarse thread, whose diameter is the nominal one less the pitch."""
    if through:
        for name, sizes in CLEARANCE.items():
            for d, word in zip(sizes, ("fine", "medium", "coarse"), strict=True):
                if abs(diameter - d) <= tolerance:
                    return name, f"the {word} clearance hole of {name}"
        return None
    for name, pitch in COARSE_PITCH.items():
        if name in CLEARANCE and abs(diameter - (float(name[1:]) - pitch)) <= 0.05 + tolerance:
            return name, f"the core hole of {name}"
    return None


def suggestions_for(found: PartFeatures, cells: int = 4,
                    repeated: Sequence[FeaturePattern] | None = None) -> tuple[Suggestion, ...]:
    """Guesses about a part. ``cells``: how many a quarter of a circle shall have where the stress rises."""
    items = found.items
    groups = patterns(found) if repeated is None else repeated
    grouped = {i: p for p in groups for i in p.members}
    out: list[Suggestion] = []
    for i, f in enumerate(items):
        r = f.measures["radius"] if f.kind == "fillet" else f.measures["diameter"] / 2 if f.kind in HOLES else None
        if r is not None:
            word = "an inner rounding" if f.kind == "fillet" else f"a {f.kind}"
            out.append(Suggestion("cells", f.faces, (i,), f"{word} of radius {r:.4g} mm, where the stress rises: "
                                  f"{cells} cells for a quarter of the circle", MECHANICS * f.confidence,
                                  value=0.5 * math.pi * r / cells))
        if f.kind in HOLES:
            out += _screw(i, f, grouped.get(i))
    out += _corners(found)
    out += _pins(items)
    return tuple(out)


def _screw(i: int, f: Feature, p: FeaturePattern | None) -> list[Suggestion]:
    d = f.measures["diameter"]
    got = fastener(d, bool(f.through))
    if got is None:
        return []
    more = p is not None or f.kind in ("countersunk hole", "counterbored hole")
    where = f", one of {len(p.members)} in a {p.kind}" if p is not None else ""
    return [Suggestion("screw" if f.through else "tapped hole", f.faces, (i,),
                       f"may take a screw {got[0]}: a {f.kind} of {d:.4g} mm{where}, {got[1]}",
                       (STANDARD if more else SIZE) * f.confidence, name=got[0])]


def _corners(found: PartFeatures) -> list[Suggestion]:
    """Inner corners without a rounding: linear elasticity has no finite stress there. One entry for every chain."""
    part = found.part
    sharp = {k: e for k, e in found.surfaces.graph.edges.items() if e.kind == "concave"}
    left, out = set(sharp), []
    while left:
        todo, chain = [min(left)], []
        left.discard(todo[0])
        while todo:
            k = todo.pop()
            chain.append(k)
            for v in (part.edges[k].start, part.edges[k].end):
                for m in part.vertex_edges[v] if v is not None else ():
                    if m in left:
                        left.discard(m)
                        todo.append(m)
        faces = tuple(sorted({f for k in chain for f in sharp[k].faces}))
        here = tuple(i for i, f in enumerate(found.items) if len(set(f.faces) & set(faces)) > 1)
        most, length = max(sharp[k].high for k in chain), math.fsum(part.edges[k].length for k in chain)
        out.append(Suggestion("sharp corner", faces, here, f"the material turns by up to {math.degrees(most):.4g} deg "
                              f"along {len(chain)} edges of {length:.4g} mm without a rounding; the stress of linear "
                              "elasticity has no finite value there and grows with every finer mesh", MECHANICS,
                              value=most))
    return out


def _pins(items: Sequence[Feature]) -> list[Suggestion]:
    """Holes of one diameter in line, with a gap between them."""
    out = []
    holes = [(i, f) for i, f in enumerate(items) if f.kind in HOLES and f.through and f.part_of is None]
    for (i, f), (j, g) in itertools.combinations(holes, 2):
        d, e = f.measures["diameter"], g.measures["diameter"]
        a, b = np.asarray(f.way), np.asarray(g.way)
        apart = np.subtract(g.place, f.place)
        if abs(d - e) > 1e-6 * d or float(np.linalg.norm(np.cross(a, b))) > 1e-6 or float(
                np.linalg.norm(np.cross(apart, a))) > 1e-6 * d:
            continue
        gap = abs(float(apart @ a)) - max(f.measures["depth"], g.measures["depth"])
        out.append(Suggestion("pin", (*f.faces, *g.faces), (i, j), f"may take a pin or a screw through both: two "
                              f"through holes of {d:.4g} mm in line, about {max(gap, 0.0):.3g} mm between them",
                              STANDARD * min(f.confidence, g.confidence), value=d))
    return out
