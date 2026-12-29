"""Thin parts whose middle surfaces have closed forms (test_cad_middle.py, test_workflow_thin.py)."""
from __future__ import annotations

from dataclasses import dataclass
from math import atan, cos, hypot, pi, sqrt
from typing import Any

import numpy as np
from _cad_samples import box, cut, fuse, prism, rod, shifted

S = sqrt(0.5)


@dataclass(frozen=True)
class Thin:
    """``area`` of the middle surface; ``thick``: {thickness: area}; ``rest``: share of the volume in no wall;
    ``joints``: length of the edges where three or more faces meet; ``free``: length of its free edges."""

    name: str
    shape: Any
    area: float
    thick: dict[float, float]
    rest: float
    joints: float
    free: float
    ends: tuple[int, float, float] | None = None                            # axis, and the places of its two ends


def outline(K: Any, points: Any) -> Any:
    """A flat face from points and arcs ("a", through, to)."""
    w, at = K.BRepBuilderAPI_MakeWire(), points[0]
    for q in points[1:]:
        if isinstance(q[0], str):
            arc = K.GC_MakeArcOfCircle(K.gp_Pnt(*at, 0.0), K.gp_Pnt(*q[1], 0.0), K.gp_Pnt(*q[2], 0.0)).Value()
            w.Add(K.BRepBuilderAPI_MakeEdge(arc).Edge())
            at = q[2]
        else:
            w.Add(K.BRepBuilderAPI_MakeEdge(K.gp_Pnt(*at, 0.0), K.gp_Pnt(*q, 0.0)).Edge())
            at = q
    return K.BRepBuilderAPI_MakeFace(w.Wire()).Face()


def drawn_out(K: Any, points: Any, h: float) -> Any:
    return K.BRepPrimAPI_MakePrism(outline(K, points), K.gp_Vec(0.0, 0.0, h)).Shape()


def ball(K: Any, r: float, at: Any = (0.0, 0.0, 0.0)) -> Any:
    return K.BRepPrimAPI_MakeSphere(K.gp_Pnt(*at), r).Shape()


def cone(K: Any, r0: float, r1: float, h: float) -> Any:
    return K.BRepPrimAPI_MakeCone(r0, r1, h).Shape()


def bent(ri: float, t: float, a: float, b: float) -> list[Any]:
    """A sheet with legs of a and b (outside, from the corner) and a bend of the inner radius ri."""
    c = ro = ri + t
    return [(a, 0.0), (ro, 0.0), ("a", (c - ro * S, c - ro * S), (0.0, ro)), (0.0, b), (t, b), (t, ro), ("a", (c - ri * S, c - ri * S), (ro, t)), (a, t), (a, 0.0)]


def i_beam(b: float, H: float, tf: float, tw: float, r: float) -> list[Any]:
    x, y, q = tw / 2, H / 2 - tf, r - r * S
    right = [(b / 2, -H / 2), (b / 2, -y), (x + r, -y), ("a", (x + q, -y + q), (x, -y + r)), (x, y - r), ("a", (x + q, y - q), (x + r, y)), (b / 2, y), (b / 2, H / 2)]
    left = [(-b / 2, H / 2), (-b / 2, y), (-x - r, y), ("a", (-x - q, y - q), (-x, y - r)), (-x, -y + r), ("a", (-x - q, -y + q), (-x - r, -y)), (-b / 2, -y), (-b / 2, -H / 2)]
    return [*right, *left, right[0]]


def thin_parts(K: Any) -> list[Thin]:
    out = []

    def add(name: str, shape: Any, thick: dict[float, float], volume: float, joints: float, free: float, ends: Any = None) -> None:
        own = sum(t * a for t, a in thick.items())
        out.append(Thin(name, shape, sum(thick.values()), thick, 1 - own / volume, joints, free, ends))
    x = (1.0, 0.0, 0.0)
    add("plate", box(K, 100, 60, 4), {4.0: 6000}, 24000, 0, 320, (0, 0.0, 100.0))
    add("plate with a hole", cut(K, box(K, 100, 60, 4), rod(K, 8.0, 10.0, (30, 30, -2))), {4.0: 6000 - 64 * pi}, 4 * (6000 - 64 * pi), 0, 320 + 16 * pi, (0, 0.0, 100.0))
    add("tube", cut(K, rod(K, 30.0, 100.0), rod(K, 27.0, 100.0)), {3.0: 5700 * pi}, 100 * pi * (900 - 729), 0, 114 * pi, (2, 0.0, 100.0))
    w = atan(15 / 60)
    side = hypot(15, 60)
    # the middle of a cone cut by two flat ends: from (28.5, 0) to (13.5, 60) in the half plane
    add("cone", cut(K, cone(K, 30.0, 15.0, 60.0), cone(K, 27.0, 12.0, 60.0)), {3 * cos(w): pi * 42 * side}, pi * 60 / 3 * (900 + 450 + 225 - 729 - 324 - 144), 0, 84 * pi, (2, 0.0, 60.0))
    add("ball", cut(K, ball(K, 40.0), ball(K, 38.0)), {2.0: 4 * pi * 39 ** 2}, 4 / 3 * pi * (40 ** 3 - 38 ** 3), 0, 0)
    add("ring", cut(K, K.BRepPrimAPI_MakeTorus(50.0, 10.0).Shape(), K.BRepPrimAPI_MakeTorus(50.0, 8.5).Shape()), {1.5: 4 * pi ** 2 * 50 * 9.25}, 2 * pi ** 2 * 50 * (100 - 8.5 ** 2), 0, 0)
    add("angle", prism(K, [(0, 0), (40, 0), (40, 3), (3, 3), (3, 30), (0, 30)], 120.0), {3.0: 67 * 120}, 3 * 67 * 120, 0, 2 * 67 + 240, (2, 0.0, 120.0))
    add("box tube", cut(K, box(K, 50, 30, 150), box(K, 44, 24, 150, (3, 3, 0))), {3.0: 148 * 150}, 3 * 148 * 150, 0, 296, (2, 0.0, 150.0))
    add("tee panel", fuse(K, box(K, 200, 120, 3), box(K, 200, 2, 20, (0, 59, 3))), {3.0: 24000, 2.0: 4300}, 200 * 400, 200, 2 * 200 + 2 * 120 + 200 + 43, (0, 0.0, 200.0))
    ribs = [box(K, 200, 2, 15, (0, y, 3)) for y in (29, 59, 89)] + [box(K, 2, 120, 15, (q, 0, 3)) for q in (49, 99, 149)]
    add("grid panel", fuse(K, box(K, 200, 120, 3), *ribs), {3.0: 24000, 2.0: 16.5 * 960}, 72000 + 15 * (2 * 960 - 9 * 4), 960 + 9 * 16.5, 640 + 960 + 12 * 16.5, (0, 0.0, 200.0))
    r = 5.0
    add("I beam", drawn_out(K, i_beam(60.0, 80.0, 4.0, 3.0, r), 300.0), {4.0: 36000, 3.0: 76 * 300}, 300 * (480 + 72 * 3 + (4 - pi) * r * r), 600, 1200 + 2 * 196, (2, 0.0, 300.0))
    add("vessel", cut(K, fuse(K, rod(K, 40.0, 100.0), ball(K, 40.0), ball(K, 40.0, (0, 0, 100))), fuse(K, rod(K, 38.0, 100.0), ball(K, 38.0), ball(K, 38.0, (0, 0, 100)))), {2.0: 4 * pi * 39 ** 2 + 7800 * pi}, 4 / 3 * pi * (40 ** 3 - 38 ** 3) + 100 * pi * (1600 - 38 ** 2), 0, 0)
    add("flanged pipe", cut(K, fuse(K, rod(K, 20.0, 80.0), rod(K, 45.0, 4.0)), rod(K, 17.0, 100.0, (0, 0, -5))), {3.0: 37 * pi * 78, 4.0: pi * (45 ** 2 - 18.5 ** 2)}, pi * (80 * (400 - 289) + 4 * (45 ** 2 - 400)), 0, 127 * pi, None)
    add("bent sheet", K.BRepPrimAPI_MakePrism(outline(K, bent(4.0, 2.0, 60.0, 50.0)), K.gp_Vec(0, 0, 80.0)).Shape(), {2.0: 80 * (54 + 44 + 2.5 * pi)}, 160 * (98 + 2.5 * pi), 0, 160 + 2 * (98 + 2.5 * pi), (2, 0.0, 80.0))
    add("hat", prism(K, [(0, 0), (20, 0), (20, 30), (60, 30), (60, 0), (80, 0), (80, 2), (62, 2), (62, 32), (18, 32), (18, 2), (0, 2)], 150.0), {2.0: 21000}, 42000, 0, 300 + 280, (2, 0.0, 150.0))
    add("stepped plate", fuse(K, box(K, 50, 60, 2), box(K, 50, 60, 4, (50, 0, 0))), {2.0: 3000, 4.0: 3000}, 18000, 0, 320, (0, 0.0, 100.0))
    add("plate with a pad", fuse(K, box(K, 100, 60, 2), rod(K, 12.0, 4.0, (50, 30, 0))), {2.0: 6000 - 144 * pi, 4.0: 144 * pi}, 12000 + 288 * pi, 0, 320, (0, 0.0, 100.0))
    a, b = 28.0, 15.0
    # two pipes: the length of the joint and the area that the branch takes from the wall, by integrals over its circle
    g = np.linspace(0, 2 * pi, 20001)[:-1]
    R1, R2 = 29.0, 14.0
    z = np.sqrt(R1 ** 2 - (R2 * np.sin(g)) ** 2)
    dg = g[1] - g[0]
    window = R1 * 2 * R2 * float(np.sum(np.abs(np.cos(g)) * R2 * np.abs(np.cos(g)) / z) * dg) / 2
    leg = R2 * float(np.sum(60.0 - z) * dg)
    curve = float(np.sum(np.sqrt(R2 ** 2 + (R2 ** 2 * np.sin(g) * np.cos(g) / z) ** 2)) * dg)
    tee = cut(K, fuse(K, rod(K, 30.0, 160.0), rod(K, b, 60.0, (0, 0, 80.0), x)), rod(K, a, 160.0), rod(K, b - 2, 60.0, (0, 0, 80.0), x))
    add("pipe tee", tee, {2.0: 2 * pi * R1 * 160 - window + leg}, float("nan"), 0, 2 * 2 * pi * R1 + 2 * pi * R2, None)
    out[-1] = Thin(out[-1].name, tee, out[-1].area, out[-1].thick, float("nan"), curve, out[-1].free)
    return out


def tapered_plate(K: Any) -> Any:
    """100 x 80, from 6 to 2 thick, one side flat."""
    return prism(K, [(0, 0), (100, 0), (100, 2), (0, 6)], 80.0)


def pocket(K: Any, x: float, y: float, a: float, b: float, r: float, floor: float) -> Any:
    q = r - r * S
    e = [(x + r, y), (x + a - r, y), ("a", (x + a - q, y + q), (x + a, y + r)), (x + a, y + b - r), ("a", (x + a - q, y + b - q), (x + a - r, y + b)), (x + r, y + b),
         ("a", (x + q, y + b - q), (x, y + b - r)), (x, y + r), ("a", (x + q, y + q), (x + r, y))]
    return shifted(K, drawn_out(K, e, 50.0), 0, 0, floor)


__all__ = ["Thin", "ball", "bent", "cone", "drawn_out", "i_beam", "outline", "pocket", "tapered_plate", "thin_parts"]
