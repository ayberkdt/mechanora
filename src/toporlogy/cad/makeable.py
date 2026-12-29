"""Whether a part can be made, by the rules of a shop (``docs/foundations/prereg/GP_G12c_makeable.md``).

    for f in shop_findings(part, Milling(least_radius=2.0, reach=4.0)): print(f)
    u = under_a_part(part, build=(0, 0, 1), angle=45.0)                    # printing: what hangs over, and how much
    support better = to_standard_sizes(design, values, {"hole": DRILLS, "thickness": SHEETS})

**Milling.** *Inner corners*: a sharp edge between two faces that look at each other can only be cut by a flat end mill
that stands along one of the faces and across the edge, and only if it can get there; the kernel's rays say whether the
way is free. A vertical corner of a pocket needs a radius. *Radii*: a concave rounding needs a tool that is not
larger, and a long tool of that size bends: ``reach`` is the depth over the diameter that is allowed. *Holes*: their
diameter in the list of drills, their depth over the diameter. *Walls*: the thinnest places that
:func:`~toporlogy.cad.walls.walls` finds.

**Printing.** Faces whose normal points down within ``angle`` of the direction of gravity hang over; what stands on the
plate does not. The support is the space from there straight down to the next surface or the plate.

The numbers in the rules are those of the shop. The defaults are common ones and no advice.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np

from toporlogy.cad.adjacency import FaceGraph
from toporlogy.cad.features import PartFeatures, find_features
from toporlogy.cad.findings import CadFinding
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart
from toporlogy.cad.parameters import CadDesign
from toporlogy.cad.queries import at_edge, at_face
from toporlogy.cad.tessellation import triangles_of
from toporlogy.cad.walls import walls
from toporlogy.core.limits_and_fits import DRILLS, next_size

__all__ = ["Milling", "UnderPart", "shop_findings", "to_standard_sizes", "under_a_part"]


@dataclass(frozen=True)
class Milling:
    """``least_radius`` of an inner rounding; ``reach``: depth over diameter of a mill; ``deep_hole``: the same for a
    drill; ``drills``: diameters that there are, within ``fit``; ``least_wall``. Lengths in mm."""

    least_radius: float = 1.0
    reach: float = 5.0
    deep_hole: float = 10.0
    least_wall: float = 1.0
    drills: tuple[float, ...] = DRILLS
    fit: float = 1e-3


def _hits(part: CadPart, points: np.ndarray, ways: np.ndarray) -> np.ndarray:
    """Distance to the first face along each ray, inf without one."""
    K = occ()
    r = K.IntCurvesFace_ShapeIntersector()
    r.Load(part.shape, 1e-7)
    out = np.full(len(points), np.inf)
    for i, (p, d) in enumerate(zip(points, ways, strict=True)):
        r.PerformNearest(K.gp_Lin(K.gp_Pnt(*p.tolist()), K.gp_Dir(*d.tolist())), 0.0, 1e9)
        if r.IsDone() and r.NbPnt() > 0:
            out[i] = r.WParameter(1)
    return out


def shop_findings(part: CadPart, rules: Milling | None = None, found: PartFeatures | None = None, rays: int = 60
                  ) -> tuple[CadFinding, ...]:
    """What the rules do not allow, as findings of the level "warning"; "note" for a hole without a drill of its size,
    which can be bored."""
    q = rules or Milling()
    f = found or find_features(part)
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    out: list[CadFinding] = []

    def say(level: str, code: str, text: str, place: np.ndarray, value: float, faces: Sequence[int]) -> None:
        out.append(CadFinding(level, code, text, (float(place[0]), float(place[1]), float(place[2])), value,
                              tuple(f"face {i}" for i in faces)))
    for e in FaceGraph(part).edges.values():
        if e.kind != "concave":
            continue
        at = at_edge(part, e.edge, np.array([0.5]))
        p, t = at.point[0], at.tangent[0]
        n = [at_face(part, i, at.point).normal[0] for i in e.faces]
        ways = [w for a, b in ((n[0], n[1]), (n[1], n[0])) for w in (b - (b @ a) * a - (b @ t) * t,)
                if np.linalg.norm(w) > 0.3]                                    # along one face, away from the other
        start = p + 1e-4 * size * (n[0] + n[1])
        free = [w / np.linalg.norm(w) for w in ways]
        far = _hits(part, np.tile(start, (len(free), 1)), np.array(free)) if free else np.zeros(0)
        if not np.isinf(far).any():
            say("warning", "sharp_inner_corner", f"the inner corner between the faces {e.faces[0]} and {e.faces[1]} is "
                "sharp, and no end mill can stand across it", p, 0.0, e.faces)
    for g in f.items:
        if g.kind == "fillet" and g.measures.get("radius", math.inf) < q.least_radius - 1e-9:
            say("warning", "small_radius", f"an inner radius of {g.measures['radius']:.4g} is below "
                f"{q.least_radius:.4g}", np.asarray(g.place), g.measures["radius"], g.faces)
        d, h = g.measures.get("diameter"), g.measures.get("depth")
        if g.kind in ("through hole", "blind hole") and d is not None and h is not None:
            if h / d > q.deep_hole + 1e-9:
                say("warning", "deep_hole", f"a hole of {d:.4g} is {h / d:.3g} times as deep as wide",
                    np.asarray(g.place),
                    h / d, g.faces)
            if min((abs(d - v) for v in q.drills), default=math.inf) > q.fit:
                say("note", "no_drill", f"there is no drill of {d:.5g}", np.asarray(g.place), d, g.faces)
    for face in part.faces:                                                        # corners of pockets, by their depth
        if face.kind == "cylinder" and face.inside is False and face.turn is not None and face.turn < 1.9 * math.pi:
            r, depth = face.form.radius or 0.0, abs(face.uv[3] - face.uv[2])
            if depth / (2.0 * r) > q.reach + 1e-9:
                say("warning", "long_tool",
                    f"a corner of the radius {r:.4g} is {depth:.4g} deep: {depth / (2 * r):.3g} "
                    "diameters of the largest tool", np.asarray(face.centre), depth / (2 * r), (face.id,))
    for w in walls(part, rays):
        low = w.thickness if w.exact else w.low
        if low < q.least_wall - 1e-9:
            say("warning", "thin_wall", f"a wall of {low:.4g}", np.asarray(part.faces[w.faces[0][0]].centre), low,
                sorted({*w.faces[0], *w.faces[1]}))
    return tuple(out)


@dataclass(frozen=True, eq=False)
class UnderPart:
    """``area`` that hangs over and its share of the surface; ``support``: volume below it down to the next surface or
    the plate; ``faces`` that hang over; ``height`` of the part along the build; ``standing``: area on the plate."""

    area: float
    share: float
    support: float
    faces: tuple[int, ...]
    height: float
    standing: float


def under_a_part(part: CadPart, build: Sequence[float] = (0.0, 0.0, 1.0), angle: float = 45.0,
                 deviation: float | None = None) -> UnderPart:
    """What needs support when the part is printed along ``build``. ``angle`` in degrees between the normal of a face
    and the way down; a wall at exactly this angle stands by itself. ``deviation``: of the triangles that are asked."""
    b = np.asarray(build, float) / np.linalg.norm(build)
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    dev = 1e-3 * size if deviation is None else float(deviation)
    t = triangles_of(part, dev)
    P = t.points[t.cells]
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    a = 0.5 * np.linalg.norm(n, axis=1)
    n = n / np.maximum(2.0 * a, 1e-300)[:, None]
    h = P @ b
    low = float(h.min())
    plate = (h.max(axis=1) - low < 1e-6 * size) & (n @ b < -0.999)
    over = (n @ b < -math.cos(math.radians(angle)) - 1e-9) & ~plate
    c = P[over].mean(axis=1)
    off = 2.0 * dev + 1e-6 * size                                        # triangles of a ball lie inside of the ball
    start = c + off * n[over]
    down = np.minimum(_hits(part, start, np.tile(-b, (len(c), 1))), start @ b - low) + off * np.abs(n[over] @ b)
    support = float((a[over] * np.abs(n[over] @ b) * down).sum())
    return UnderPart(float(a[over].sum()), float(a[over].sum() / a.sum()), support,
                     tuple(sorted(set(t.face[over].tolist()))), float(h.max()) - low, float(a[plate].sum()))


def to_standard_sizes(design: CadDesign, values: Mapping[str, float], lists: Mapping[str, Sequence[float]]
                      ) -> list[dict[str, float]]:
    """All designs in which every dimension of ``lists`` has the next size above or below in its list, within the bounds
    of the design, the nearest first. Which of them keeps the limits has to be calculated."""
    bounds = {p.name: (p.lower, p.upper) for p in design.parameters}
    out = [dict(values)]
    for name, sizes in lists.items():
        lo, hi = bounds[name]
        near = set()
        for up in (True, False):
            try:
                v = next_size(values[name], sizes, up)
            except ValueError:
                continue
            if lo - 1e-9 <= v <= hi + 1e-9:
                near.add(v)
        if not near:
            raise ValueError(f"{name}: no size of the list lies next to {values[name]:g} within {lo:g} to {hi:g}")
        out = [{**d, name: v} for d in out for v in sorted(near)]
    scale = {k: max(abs(values[k]), 1e-9) for k in lists}
    return sorted(out, key=lambda d: sum(((d[k] - values[k]) / scale[k]) ** 2 for k in lists))
