"""CAD parts whose volume, area, centre, second moments, handles and inside are known in closed form, and files with known
content. The parts are drawn with the kernel; the closed forms next to them come from no kernel."""
from __future__ import annotations

import importlib.util
import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import pytest

from toporlogy.core.mass_properties import MassDistribution

pi = math.pi
needs_cad = pytest.mark.skipif(importlib.util.find_spec("OCP") is None, reason="cadquery-ocp-novtk not installed (extra cad)")


def cad_test(f: Any) -> Any:
    """A test that needs the exact kernel."""
    return pytest.mark.cad(needs_cad(f))


# ------------------------------------------------------------------------------------------------ closed forms
def box_body(a: float, b: float, c: float, at: Any = (0.0, 0.0, 0.0)) -> MassDistribution:
    """A box with sides a, b, c and its centre at ``at``; density 1."""
    m = a * b * c
    return MassDistribution(m, np.asarray(at, float), m / 12.0 * np.diag([a * a, b * b, c * c]))


def rod_body(r: float, h: float, at: Any = (0.0, 0.0, 0.0)) -> MassDistribution:
    """A cylinder along z."""
    m = pi * r * r * h
    return MassDistribution(m, np.asarray(at, float), m * np.diag([r * r / 4.0, r * r / 4.0, h * h / 12.0]))


def ball_body(r: float, at: Any = (0.0, 0.0, 0.0)) -> MassDistribution:
    m = 4.0 / 3.0 * pi * r ** 3
    return MassDistribution(m, np.asarray(at, float), m * r * r / 5.0 * np.eye(3))


def ring_body(R: float, r: float) -> MassDistribution:
    """A torus about z: ∫x² = m (R²/2 + 3r²/8), ∫z² = m r²/4."""
    m = 2.0 * pi * pi * R * r * r
    return MassDistribution(m, np.zeros(3), m * np.diag([R * R / 2.0 + 3.0 * r * r / 8.0] * 2 + [r * r / 4.0]))


def cone_body(r0: float, r1: float, h: float) -> MassDistribution:
    """A frustum on z = 0: discs of radius r(z) = r0 + (r1 - r0) z/h, integrated exactly (polynomials of degree 6 at most)."""
    z, w = np.polynomial.legendre.leggauss(8)
    z, w = 0.5 * h * (z + 1.0), 0.5 * h * w
    r = r0 + (r1 - r0) * z / h
    m = float((w * pi * r * r).sum())
    c = float((w * pi * r * r * z).sum()) / m
    xx = float((w * pi * r ** 4 / 4.0).sum())
    return MassDistribution(m, np.array([0.0, 0.0, c]), np.diag([xx, xx, float((w * pi * r * r * (z - c) ** 2).sum())]))


@dataclass(frozen=True)
class Known:
    """A part and what is known of it. ``inside``: closed form of being in it; ``distance``: signed, where there is a
    formula; ``counts``: vertices, edges, faces, wires."""

    name: str
    shape: Any
    volume: float
    area: float
    handles: int
    body: MassDistribution | None
    inside: Callable[[np.ndarray], np.ndarray]
    distance: Callable[[np.ndarray], np.ndarray] | None = None
    solids: int = 1
    counts: tuple[int, int, int, int] | None = None


def _box_distance(P: np.ndarray, half: Any, at: Any = (0.0, 0.0, 0.0)) -> np.ndarray:
    q = np.abs(P - np.asarray(at, float)) - np.asarray(half, float)
    return np.linalg.norm(np.maximum(q, 0.0), axis=1) + np.minimum(q.max(axis=1), 0.0)


def _tube_distance(P: np.ndarray, r0: float, r1: float, h: float) -> np.ndarray:
    """A tube between the radii r0 and r1, 0 <= z <= h: a rectangle turned about z."""
    q = np.stack([np.abs(np.hypot(P[:, 0], P[:, 1]) - 0.5 * (r0 + r1)) - 0.5 * (r1 - r0), np.abs(P[:, 2] - 0.5 * h) - 0.5 * h], 1)
    return np.linalg.norm(np.maximum(q, 0.0), axis=1) + np.minimum(q.max(axis=1), 0.0)


def _at(K: Any, x: float, y: float, z: float, d: Any = (0.0, 0.0, 1.0)) -> Any:
    return K.gp_Ax2(K.gp_Pnt(x, y, z), K.gp_Dir(*d))


def cut(K: Any, a: Any, *tools: Any) -> Any:
    for t in tools:
        a = K.BRepAlgoAPI_Cut(a, t).Shape()
    return a


def fuse(K: Any, a: Any, *more: Any) -> Any:
    for t in more:
        a = K.BRepAlgoAPI_Fuse(a, t).Shape()
    u = K.ShapeUpgrade_UnifySameDomain(a, True, True, False)
    u.Build()
    return u.Shape()


def compound(K: Any, *shapes: Any) -> Any:
    out, b = K.TopoDS_Compound(), K.TopoDS_Builder()
    b.MakeCompound(out)
    for s in shapes:
        b.Add(out, s)
    return out


def box(K: Any, a: float, b: float, c: float, at: Any = (0.0, 0.0, 0.0)) -> Any:
    """Sides a, b, c with one corner at ``at``."""
    return K.BRepPrimAPI_MakeBox(K.gp_Pnt(*(float(v) for v in at)), float(a), float(b), float(c)).Shape()


def rod(K: Any, r: float, h: float, at: Any = (0.0, 0.0, 0.0), d: Any = (0.0, 0.0, 1.0)) -> Any:
    return K.BRepPrimAPI_MakeCylinder(_at(K, *(float(v) for v in at), d), float(r), float(h)).Shape()


def edges_of(K: Any, shape: Any) -> list[Any]:
    e, out = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_EDGE), []
    while e.More():
        if not any(e.Current().IsSame(s) for s in out):
            out.append(e.Current())
        e.Next()
    return [K.as_edge(s) for s in out]


def rounded_box(K: Any, a: float, b: float, c: float, r: float) -> Any:
    s = box(K, a, b, c)
    f = K.BRepFilletAPI_MakeFillet(s)
    for e in edges_of(K, s):
        f.Add(float(r), e)
    return f.Shape()


def known_parts(K: Any) -> list[Known]:
    """Fourteen parts; ``K``: the names of the kernel (:func:`toporlogy.cad.kernel.occ`)."""
    out = []
    out.append(Known("box", box(K, 40, 30, 10), 12000.0, 3800.0, 0, box_body(40, 30, 10, (20, 15, 5)), lambda P: _box_distance(P, (20, 15, 5), (20, 15, 5)) < 0,
                     lambda P: _box_distance(P, (20, 15, 5), (20, 15, 5)), counts=(8, 12, 6, 6)))
    plate = cut(K, box(K, 40, 30, 10), rod(K, 5, 20, (20, 15, -5)))
    out.append(Known("plate with a hole", plate, 12000 - 250 * pi, 3800 - 50 * pi + 100 * pi, 1, MassDistribution.without(box_body(40, 30, 10, (20, 15, 5)), rod_body(5, 10, (20, 15, 5))),
                     lambda P: (_box_distance(P, (20, 15, 5), (20, 15, 5)) < 0) & (np.hypot(P[:, 0] - 20, P[:, 1] - 15) > 5), counts=(10, 15, 7, 9)))
    out.append(Known("ball", K.BRepPrimAPI_MakeSphere(3.0).Shape(), 36 * pi, 36 * pi, 0, ball_body(3), lambda P: np.linalg.norm(P, axis=1) < 3,
                     lambda P: np.linalg.norm(P, axis=1) - 3, counts=(2, 1, 1, 1)))
    out.append(Known("ring", K.BRepPrimAPI_MakeTorus(5.0, 2.0).Shape(), 40 * pi ** 2, 40 * pi ** 2, 1, ring_body(5, 2),
                     lambda P: np.hypot(np.hypot(P[:, 0], P[:, 1]) - 5, P[:, 2]) < 2, lambda P: np.hypot(np.hypot(P[:, 0], P[:, 1]) - 5, P[:, 2]) - 2, counts=(1, 2, 1, 1)))
    out.append(Known("frustum", K.BRepPrimAPI_MakeCone(3.0, 1.0, 7.0).Shape(), pi * 7 / 3 * 13, pi * 4 * math.hypot(2, 7) + 10 * pi, 0, cone_body(3, 1, 7),
                     lambda P: (P[:, 2] > 0) & (P[:, 2] < 7) & (np.hypot(P[:, 0], P[:, 1]) < 3 - 2 * P[:, 2] / 7), counts=(2, 3, 3, 3)))
    out.append(Known("cone with a tip", K.BRepPrimAPI_MakeCone(3.0, 0.0, 7.0).Shape(), 21 * pi, 3 * pi * math.hypot(3, 7) + 9 * pi, 0, cone_body(3, 0, 7),
                     lambda P: (P[:, 2] > 0) & (P[:, 2] < 7) & (np.hypot(P[:, 0], P[:, 1]) < 3 - 3 * P[:, 2] / 7), counts=(2, 2, 2, 2)))
    out.append(Known("hollow ball", cut(K, K.BRepPrimAPI_MakeSphere(10.0).Shape(), K.BRepPrimAPI_MakeSphere(6.0).Shape()), 4 / 3 * pi * 784, 544 * pi, 0,
                     MassDistribution.without(ball_body(10), ball_body(6)), lambda P: np.abs(np.linalg.norm(P, axis=1) - 8) < 2, lambda P: np.abs(np.linalg.norm(P, axis=1) - 8) - 2))
    out.append(Known("tube", cut(K, rod(K, 6, 20), rod(K, 4, 30, (0, 0, -5))), 400 * pi, 400 * pi + 40 * pi, 1, MassDistribution.without(rod_body(6, 20, (0, 0, 10)), rod_body(4, 20, (0, 0, 10))),
                     lambda P: _tube_distance(P, 4, 6, 20) < 0, lambda P: _tube_distance(P, 4, 6, 20), counts=(4, 6, 4, 6)))
    cross = K.BRepAlgoAPI_Common(rod(K, 2, 10, (0, 0, -5)), rod(K, 2, 10, (-5, 0, 0), (1, 0, 0))).Shape()
    out.append(Known("two crossed rods", cross, 128 / 3, 64.0, 0, None, lambda P: (np.hypot(P[:, 0], P[:, 1]) < 2) & (np.hypot(P[:, 1], P[:, 2]) < 2)))
    a, b, c, r = 16.0, 12.0, 6.0, 2.0                                                   # sides without the rounding
    out.append(Known("rounded box", rounded_box(K, a + 2 * r, b + 2 * r, c + 2 * r, r), a * b * c + 2 * r * (a * b + b * c + c * a) + pi * r * r * (a + b + c) + 4 / 3 * pi * r ** 3,
                     2 * (a * b + b * c + c * a) + 2 * pi * r * (a + b + c) + 4 * pi * r * r, 0, None,
                     lambda P: _box_distance(P, (a / 2, b / 2, c / 2), (a / 2 + r, b / 2 + r, c / 2 + r)) < r,
                     lambda P: _box_distance(P, (a / 2, b / 2, c / 2), (a / 2 + r, b / 2 + r, c / 2 + r)) - r, counts=(24, 48, 26, 26)))
    from scipy.special import ellipe
    e = K.gp_Elips(_at(K, 0, 0, 0), 8.0, 5.0)
    wire = K.BRepBuilderAPI_MakeWire(K.BRepBuilderAPI_MakeEdge(e).Edge()).Wire()
    prism = K.BRepPrimAPI_MakePrism(K.BRepBuilderAPI_MakeFace(wire).Face(), K.gp_Vec(0, 0, 12)).Shape()
    m = 480 * pi
    out.append(Known("elliptic prism", prism, m, 80 * pi + 12 * 4 * 8 * float(ellipe(1 - 25 / 64)), 0, MassDistribution(m, np.array([0.0, 0.0, 6.0]), m * np.diag([16.0, 6.25, 12.0])),
                     lambda P: ((P[:, 0] / 8) ** 2 + (P[:, 1] / 5) ** 2 < 1) & (P[:, 2] > 0) & (P[:, 2] < 12)))
    spline = K.BRepBuilderAPI_NurbsConvert(K.BRepPrimAPI_MakeSphere(3.0).Shape(), True).Shape()
    out.append(Known("ball of splines", spline, 36 * pi, 36 * pi, 0, ball_body(3), lambda P: np.linalg.norm(P, axis=1) < 3, lambda P: np.linalg.norm(P, axis=1) - 3))
    holes = cut(K, box(K, 60, 40, 8), *(rod(K, 3, 20, (x, y, -5)) for x in (12, 48) for y in (10, 30)), rod(K, 7, 20, (30, 20, -5)))
    body = box_body(60, 40, 8, (30, 20, 4))
    for x in (12, 48):
        for y in (10, 30):
            body = MassDistribution.without(body, rod_body(3, 8, (x, y, 4)))
    body = MassDistribution.without(body, rod_body(7, 8, (30, 20, 4)))

    def in_holes(P: np.ndarray) -> np.ndarray:
        free = np.hypot(P[:, 0] - 30, P[:, 1] - 20) > 7
        for x in (12, 48):
            for y in (10, 30):
                free &= np.hypot(P[:, 0] - x, P[:, 1] - y) > 3
        return free & (_box_distance(P, (30, 20, 4), (30, 20, 4)) < 0)
    out.append(Known("plate with five holes", holes, body.mass, 2 * 2400 + 2 * 8 * 100 - 2 * pi * (4 * 9 + 49) + 16 * pi * (4 * 3 + 7), 5, body, in_holes))
    two = compound(K, box(K, 5, 5, 5), box(K, 5, 5, 5, (20, 0, 0)))
    out.append(Known("two boxes", two, 250.0, 300.0, 0, box_body(5, 5, 5, (2.5, 2.5, 2.5)) + box_body(5, 5, 5, (22.5, 2.5, 2.5)),
                     lambda P: np.minimum(_box_distance(P, (2.5,) * 3, (2.5,) * 3), _box_distance(P, (2.5,) * 3, (22.5, 2.5, 2.5))) < 0,
                     lambda P: np.minimum(_box_distance(P, (2.5,) * 3, (2.5,) * 3), _box_distance(P, (2.5,) * 3, (22.5, 2.5, 2.5))), solids=2))
    return out
