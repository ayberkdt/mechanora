"""Axes and sections of slender parts (docs/foundations/prereg/GP_G6_sections.md)."""
from __future__ import annotations

import contextlib
import json
import math
from dataclasses import replace
from math import pi, sqrt
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _cad_samples import box, cut, faces_of, fuse, needs_cad, prism, rod

from toporlogy.core.drawing import Outline, Side, circle, ellipse, polygon
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.cross_section import cross_section, section_of
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import extrude

ELSEWHERE = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G6_sections_elsewhere.json"


# ---------------------------------------------------------------------------------------------------- the constants
def rectangle_j(b: float, h: float) -> float:
    w, s, n = min(b, h), max(b, h), np.arange(1, 200, 2)
    return float(s * w ** 3 / 3 * (1 - 192 / pi ** 5 * w / s * np.sum(np.tanh(n * pi * s / 2 / w) / n ** 5)))


def right_triangle_j(a: float) -> float:
    n = np.arange(1, 60, 2)
    return float(a ** 4 * (1 / 12 - 16 / pi ** 5 * np.sum(1 / np.tanh(n * pi / 2) / n ** 5)))


def hexagon_j(h: float) -> float:
    """Of a regular hexagon with the distance h from its middle to its sides: φ = −r²/2 + Σ a_k r^(6k) cos 6kθ, fitted
    to zero on a side; the integral over one of twelve equal triangles."""
    n = 26
    t = h / sqrt(3) * np.sin(np.linspace(0.0, pi / 2, 400))
    r, g = np.hypot(h, t), np.arctan2(t, h)

    def terms(r: Any, g: Any) -> np.ndarray:
        big = 2 * h / sqrt(3)
        return np.stack([(r / big) ** (6 * k) * np.cos(6 * k * g) for k in range(n)], axis=-1)
    a = np.linalg.lstsq(terms(r, g), r ** 2 / 2, rcond=None)[0]
    u, w = np.polynomial.legendre.leggauss(60)
    u, w = (u + 1) / 2, w / 2
    X, S = np.meshgrid(h * u, u, indexing="ij")                                  # y = x s tan 30
    Y = X * S / sqrt(3)
    R, G = np.hypot(X, Y), np.arctan2(Y, X)
    return float(2 * 12 * np.sum(np.outer(h * w, w) * X / sqrt(3) * (terms(R, G) @ a - R ** 2 / 2)))


def open_ring(r: float, t: float, gap: float) -> dict[str, float]:
    """A thin arc that leaves ``gap`` of a full turn open, the opening at (r, 0): shear centre and warping constant."""
    a = pi - gap / 2
    e = 2 * r * (math.sin(a) - a * math.cos(a)) / (a - math.sin(a) * math.cos(a))
    return {"ys": -e, "zs": 0.0, "Cw": 2 / 3 * t * r ** 5 * (a ** 3 - 6 * (math.sin(a) - a * math.cos(a)) ** 2 / (a - math.sin(a) * math.cos(a)))}


def slit(r: float, t: float, gap: float) -> Outline:
    """A thin ring of mean radius r with a slit at (r, 0)."""
    a, b = r - t / 2, r + t / 2
    p = [(x * math.cos(g), x * math.sin(g)) for x, g in ((b, gap / 2), (b, -gap / 2), (a, -gap / 2), (a, gap / 2))]
    q = [(-b, 0.0), (-a, 0.0)]
    turn = pi - gap / 2
    return Outline([Side(p[0], q[0], "", (0.0, 0.0), turn), Side(q[0], p[1], "", (0.0, 0.0), turn), Side(p[1], p[2]),
                    Side(p[2], q[1], "", (0.0, 0.0), -turn), Side(q[1], p[3], "", (0.0, 0.0), -turn), Side(p[3], p[0])])


def rect(b: float, h: float) -> Outline:
    return Outline(polygon([(0, 0), (h, 0), (h, b), (0, b)]))


def drawn() -> dict[str, tuple[Outline, dict[str, float]]]:
    m, r, t = 0.6, 10.0, 0.2
    half = Outline([Side((-r, 0.0), (r, 0.0)), Side((r, 0.0), (0.0, r), "", (0.0, 0.0), pi / 2), Side((0.0, r), (-r, 0.0), "", (0.0, 0.0), pi / 2)])
    c = [(2 / sqrt(3) * 10 * math.cos(k * pi / 3), 2 / sqrt(3) * 10 * math.sin(k * pi / 3)) for k in range(6)]
    a, b = 12.0, 5.0
    ring = 2 * pi * r
    return {
        "circle": (Outline(circle((0, 0), r)), {"J": pi * r ** 4 / 2, "ky": 6 / 7, "Cw": 0.0}),
        "tube": (Outline(circle((3, 1), r)).hole(circle((3, 1), 6.0)), {"J": pi * (r ** 4 - 6.0 ** 4) / 2, "ky": 6 * (1 + m * m) ** 2 / (7 * (1 + m * m) ** 2 + 20 * m * m), "ys": 3.0, "zs": 1.0}),
        "ellipse": (Outline(ellipse((0, 0), a, b)), {"J": pi * a ** 3 * b ** 3 / (a * a + b * b), "Cw": pi * a ** 3 * b ** 3 / 24 * ((a * a - b * b) / (a * a + b * b)) ** 2}),
        "square": (rect(10, 10), {"J": rectangle_j(10, 10), "ky": 5 / 6, "kz": 5 / 6}),
        "rectangle 1:2": (rect(5, 10), {"J": rectangle_j(5, 10), "ky": 5 / 6}),
        "rectangle 1:5": (rect(2, 10), {"J": rectangle_j(2, 10), "ky": 5 / 6}),
        "equilateral triangle": (Outline(polygon([(0, 0), (r, 0), (r / 2, r * sqrt(3) / 2)])), {"J": sqrt(3) * r ** 4 / 80, "ys": r / 2, "zs": r * sqrt(3) / 6}),
        "right triangle": (Outline(polygon([(0, 0), (r, 0), (0, r)])), {"J": right_triangle_j(r)}),
        "hexagon": (Outline(polygon(c)), {"J": hexagon_j(10.0), "ys": 0.0, "zs": 0.0}),
        "half circle": (half, {"J": (pi / 2 - 4 / pi) * r ** 4, "zs": 8 / (5 * pi) * r, "ys": 0.0}),
        "slit tube": (slit(r, t, 1e-3), {"J": ring * t ** 3 / 3 * (1 - 0.63 * t / ring)} | open_ring(r, t, 1e-3)),
        # held back until the method was changed after the first run
        "flat ellipse": (Outline(ellipse((2, 1), 9.0, 2.0, 25.0)), {"J": pi * 9.0 ** 3 * 8 / 85, "Cw": pi * 9.0 ** 3 * 8 / 24 * (77 / 85) ** 2, "ys": 2.0, "zs": 1.0}),
        "open ring": (slit(r, 0.15, 0.9), open_ring(r, 0.15, 0.9)),
    }


STRAIGHT = ("square", "rectangle 1:2", "rectangle 1:5", "equilateral triangle", "right triangle", "hexagon")


@pytest.mark.parametrize("name", list(drawn()))
def test_sc1_sc2_closed_forms(name: str) -> None:
    o, want = drawn()[name]
    c = section_of(o, 4e-4)
    s = c.section
    got = {"J": s.J, "ky": s.ky, "kz": s.kz, "ys": s.shear_centre[0], "zs": s.shear_centre[1], "Cw": c.Cw}
    P = np.concatenate([[q.a for q in loop.sides] for loop in o.loops])
    size = float(np.ptp(P, axis=0).max())
    print(name, {k: f"{got[k]:.6g} ({got[k] / v - 1:+.1e})" if v else f"{got[k]:.2e}" for k, v in want.items()}, "bounds", [f"{b / s.J - 1:+.1e}" for b in c.torsion], "cells", c.mesh.n_cells)
    for k, v in want.items():
        scale = size if k in ("ys", "zs") else size ** 6 if k == "Cw" and v == 0.0 else abs(v)
        assert abs(got[k] - v) <= 1e-3 * scale, k
    low, high = c.torsion
    if name in STRAIGHT:
        assert low < want["J"] < high
    assert high <= c.polar * (1 + 1e-12)
    assert (abs(s.J / c.polar - 1) < 1e-3) == (name in ("circle", "tube"))
    if name == "slit tube":
        assert c.polar > 5000 * s.J


def test_sc3_six_sections_by_another_program() -> None:
    other = json.loads(ELSEWHERE.read_text(encoding="utf-8"))
    for name, loops in other["shapes"].items():
        o = Outline(polygon(loops[0]))
        for inner in loops[1:]:
            o.hole(polygon(inner))
        c = section_of(o, 2e-4)
        s = c.section
        rough, fine = other["sections"][name]
        size = float(np.ptp(np.array(loops[0]), axis=0).max())
        for k, mine in (("A", s.A), ("Iz", s.Iz), ("Iy", s.Iy), ("J", s.J), ("Cw", c.Cw), ("ky", s.ky), ("kz", s.kz)):
            print(f"{name:17s} {k:3s} {mine:12.6g} other {fine[k]:12.6g} {mine / fine[k] - 1:+.1e}, its finer mesh changed {fine[k] / rough[k] - 1:+.1e}")
            assert abs(mine - fine[k]) <= 1e-3 * abs(fine[k]) + abs(fine[k] - rough[k]), (name, k)
        assert abs(s.Iyz - fine["Iyz"]) <= 1e-9 * (s.Iy + s.Iz)
        for mine, k in ((s.centroid, "centroid"), (s.shear_centre, "shear_centre")):
            assert np.abs(np.subtract(mine, fine[k])).max() <= 1e-3 * size + np.abs(np.subtract(fine[k], rough[k])).max(), (name, k)
        assert not s.Wt and c.sharp


def test_sc4_stresses() -> None:
    b, h = 6.0, 10.0
    c = section_of(rect(b, h), 1e-4)
    y, z = c.mesh.points.T
    n = c.mesh.used_nodes()
    s = c.stress([0, 100.0, 0, -100.0 * b / 2, 0, 0])             # through the middle; the origin is a corner
    want = 1.5 * 100.0 / (b * h) * (1 - ((y - h / 2) / (h / 2)) ** 2)
    assert np.abs(s[n, 1] - want[n]).max() < 0.01 * 2.5 and np.abs(s[n, 2]).max() < 0.025
    q = Section.rectangle(b, h)
    t = c.stress([0, 0, 0, 1000.0, 0, 0])
    assert np.linalg.norm(t[n, 1:], axis=1).max() == pytest.approx(1000.0 / q.Wt, rel=0.01) and c.section.Wt == pytest.approx(q.Wt, rel=0.01)
    # the resultants about the origin of the drawing, which is a corner
    from toporlogy.fem.mesh.problem import HeatProblem
    g = HeatProblem(c.mesh).geom
    N = c.mesh.ref.shape(g.rule.points)
    rng = np.random.default_rng(3)
    for _ in range(5):
        want6 = rng.uniform(-1, 1, 6) * np.array([1e3, 1e2, 1e2, 1e3, 1e3, 1e3])
        f = np.einsum("qn,enc->eqc", N, c.stress(want6)[c.mesh.cells])
        yy, zz = g.x[..., 0], g.x[..., 1]
        got = np.array([np.sum(v * g.dV) for v in (f[..., 0], f[..., 1], f[..., 2], yy * f[..., 2] - zz * f[..., 1], zz * f[..., 0], -yy * f[..., 0])])
        assert np.abs(got - want6).max() < 2e-3 * np.abs(want6).max()


# ------------------------------------------------------------------------------------------------- planes and axes
def _turned(rng: Any) -> tuple[np.ndarray, np.ndarray]:
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    return q * np.sign(np.linalg.det(q)), rng.uniform(-50, 50, 3)


@needs_cad
@pytest.mark.cad
def test_sc5_planes_through_solids() -> None:
    from toporlogy.cad.cross_sections import cut_through
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part, placement
    from toporlogy.core.drawing import enclosed_area
    K = occ()
    x, z = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    tube = cut(K, rod(K, 15.0, 150.0, d=x), rod(K, 12.0, 160.0, (-5, 0, 0), x))
    plate = cut(K, box(K, 60, 40, 6), rod(K, 5.0, 20, (20, 20, -5)), rod(K, 3.0, 20, (45, 15, -5)))
    cone = K.BRepPrimAPI_MakeCone(20.0, 5.0, 30.0).Shape()
    ball = K.BRepPrimAPI_MakeSphere(10.0).Shape()
    ring = K.BRepPrimAPI_MakeTorus(30.0, 8.0).Shape()
    # (solid, point, normal, areas, centroid of the first piece in space or None, limit)
    cases = [
        (tube, (50, 0, 0), x, [pi * (225 - 144)], (50, 0, 0), 1e-9),
        (tube, (50, 0, 0), (1, 0, 1), [pi * (225 - 144) * sqrt(2)], (50, 0, 0), 1e-6),
        (plate, (0, 0, 3), z, [2400 - pi * 34], None, 1e-9),
        (plate, (20, 0, 0), x, [15 * 6.0, 15 * 6.0], None, 1e-9),
        (plate, (0, 0, 9), z, [], None, 1e-9),
        (cone, (0, 0, 10), z, [pi * 15 ** 2], (0, 0, 10), 1e-9),
        (cone, (0, 0, 10), (0.2, 0, 1), None, None, 1e-6),
        (ball, (0, 0, 6), z, [pi * 64], (0, 0, 6), 1e-9),
        (ring, (0, 0, 0), z, [pi * (38 ** 2 - 22 ** 2)], (0, 0, 0), 1e-9),
        (ring, (0, 0, 0), (0, 1, 0), [pi * 64, pi * 64], None, 1e-9),
        (box(K, 10, 20, 30), (5, 10, 15), (1, 2, 3), None, (5, 10, 15), 1e-9),
        (rod(K, 5.0, 40.0), (3, 0, 0), x, [40 * 8.0], (3, 0, 20), 1e-9),
    ]
    # an oblique plane cuts an ellipse from a cone: semi-axes from its two ends on the generators
    m = 15.0 / 30.0
    s = 0.2
    ends = [(20 - 10 * m) / (1 + s * m * -1), -(20 - 10 * m) / (1 + s * m)]                                  # x where 20 − m z = ±x, z = 10 − s x
    a = 0.5 * (ends[0] - ends[1]) * sqrt(1 + s * s)
    mid = 0.5 * (ends[0] + ends[1])
    b = sqrt((20 - m * (10 - s * mid)) ** 2 - mid ** 2)
    rng = np.random.default_rng(11)
    for shape, o, n, areas, centre, limit in cases:
        R, t = _turned(rng)
        part = cad_part(shape, "p").moved(placement(R, t))
        c = cut_through(part, R @ np.array(o, float) + t, R @ np.array(n, float))
        want = areas if areas is not None else [pi * a * b] if shape is cone else [_hexagon((10, 20, 30), (1, 2, 3))]
        assert len(c.areas) == len(want)
        for k, (got, w) in enumerate(zip(c.areas, want, strict=True)):
            own = enclosed_area(c.outlines[k].loops[0].sides) + sum(-abs(enclosed_area(q.sides)) for q in c.outlines[k].loops[1:])
            assert got == pytest.approx(w, rel=1e-9 if limit < 1e-6 else 1e-6) and own == pytest.approx(w, rel=limit), (o, n)
        if centre is not None:
            assert np.abs(c.place(0) - R @ np.array(centre, float) - t).max() < 1e-7


def _hexagon(size: Any, n: Any) -> float:
    """Area of the section of a box through its centre: by the corners where the plane cuts the edges."""
    size, n = np.array(size, float), np.array(n, float) / np.linalg.norm(n)
    P = []
    for k in range(3):
        for u in (-0.5, 0.5):
            for v in (-0.5, 0.5):
                p = np.zeros(3)
                p[(k + 1) % 3], p[(k + 2) % 3] = u * size[(k + 1) % 3], v * size[(k + 2) % 3]
                x = -(p @ n) / n[k]
                if abs(x) <= size[k] / 2 + 1e-12:
                    p[k] = x
                    P.append(p)
    X = np.array(P)
    e = np.linalg.svd(np.eye(3) - np.outer(n, n))[0][:, :2]
    Y = X @ e
    Y = Y[np.argsort(np.arctan2(Y[:, 1], Y[:, 0]))]
    return float(abs(0.5 * np.sum(Y[:, 0] * np.roll(Y[:, 1], -1) - Y[:, 1] * np.roll(Y[:, 0], -1))))


def swept(K: Any, points: list[Any], profile: Any) -> Any:
    """A face pushed along lines and arcs: ("arc", through, to) or a point."""
    from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipe
    from OCP.GC import GC_MakeArcOfCircle
    w = K.BRepBuilderAPI_MakeWire()
    at = points[0]
    for q in points[1:]:
        if isinstance(q[0], str):
            w.Add(K.BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(K.gp_Pnt(*at), K.gp_Pnt(*q[1]), K.gp_Pnt(*q[2])).Value()).Edge())
            at = q[2]
        else:
            w.Add(K.BRepBuilderAPI_MakeEdge(K.gp_Pnt(*at), K.gp_Pnt(*q)).Edge())
            at = q
    return BRepOffsetAPI_MakePipe(w.Wire(), profile).Shape()


def face_across_x(K: Any, points: Any) -> Any:
    """A flat face in the plane x = 0 from (y, z)."""
    w = K.BRepBuilderAPI_MakePolygon()
    for y, z in points:
        w.Add(K.gp_Pnt(0.0, float(y), float(z)))
    w.Close()
    return K.BRepBuilderAPI_MakeFace(w.Wire()).Face()


def s_bar(K: Any, a: float, b: float, R: float = 120.0, turn: float = pi / 3) -> Any:
    """A bar of a x b along two arcs of radius R, bent up and down again."""
    s, c = math.sin(turn), math.cos(turn)
    m, q = (R * math.sin(turn / 2), 0.0, R * (1 - math.cos(turn / 2))), (R * s, 0.0, R * (1 - c))
    end = (2 * R * s, 0.0, 2 * R * (1 - c))
    other = (end[0] - m[0], 0.0, end[2] - m[2])
    return swept(K, [(0.0, 0.0, 0.0), ("arc", m, q), ("arc", other, end)], face_across_x(K, [(-a / 2, -b / 2), (a / 2, -b / 2), (a / 2, b / 2), (-a / 2, b / 2)]))


@needs_cad
@pytest.mark.cad
def test_sc6_axes() -> None:
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt

    from toporlogy.cad.cross_sections import NoAxis, part_axis, end_caps
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    face = next(f for f in faces_of(K, prism(K, [(30, 0), (50, 0), (50, 3), (33, 3), (33, 17), (50, 17), (50, 20), (30, 20)], 1.0))
                if abs(cad_part(f, "f").faces[0].centre[2]) < 1e-9 and cad_part(f, "f").faces[0].area > 100)
    ring = cad_part(BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), pi / 2).Shape(), "ring")
    assert len(end_caps(ring)) >= 2
    a = part_axis(ring, 7)
    r = 30 + (20 * 20 * 10 - 17 * 14 * 11.5) / 162
    assert a.length == pytest.approx(r * pi / 2, rel=1e-8) and np.hypot(a.points[:, 0], a.points[:, 2]) == pytest.approx(np.full(7, r), rel=1e-8)
    assert a.points[:, 1] == pytest.approx(np.full(7, 10.0), rel=1e-8) and a.even < 1e-6
    bar = cad_part(s_bar(K, 10.0, 14.0), "S")
    a = part_axis(bar, 9)
    assert a.length == pytest.approx(2 * 120 * pi / 3, rel=1e-8)
    s = a.way - a.length / 2
    way = np.where(s < 0, 0, 1)
    own = np.array([[120 * math.sin(w / 120), 0, 120 * (1 - math.cos(w / 120))] if k == 0 else
                    [2 * 120 * math.sin(pi / 3) - 120 * math.sin((a.length - w) / 120), 0, 2 * 120 * (1 - math.cos(pi / 3)) - 120 * (1 - math.cos((a.length - w) / 120))]
                    for w, k in zip(a.way, way, strict=True)])
    if np.linalg.norm(a.points[0] - own[0]) > 1.0:
        own = own[::-1]
    assert np.abs(a.points - own).max() < 1e-6 * a.length
    # held back until the steps were changed after the first run: straight, an arc in one plane, an arc in another
    R1, R2 = 60.0, 90.0
    p1 = (40 + R1 * math.sin(0.5), 0.0, R1 * (1 - math.cos(0.5)))
    d1, up = np.array([math.cos(1.0), 0, math.sin(1.0)]), np.array([0.0, 1.0, 0.0])
    p2 = np.array([40 + R1 * math.sin(1.0), 0.0, R1 * (1 - math.cos(1.0))])
    arc = [tuple((p2 + R2 * math.sin(g) * d1 + R2 * (1 - math.cos(g)) * up).tolist()) for g in (0.4, 0.8)]
    K_ = swept(K, [(0.0, 0.0, 0.0), (40.0, 0.0, 0.0), ("arc", p1, tuple(p2.tolist())), ("arc", *arc)], face_across_x(K, [(-4, -4), (4, -4), (4, 4), (-4, 4)]))
    a = part_axis(cad_part(K_, "two bends"), 9)
    assert a.length == pytest.approx(40 + R1 + 0.8 * R2, rel=1e-8)
    # a helix: one turn, rise 60 on a radius of 80
    from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipe
    from OCP.GeomAPI import GeomAPI_PointsToBSpline
    try:
        from OCP.collections import Array1_gp_Pnt as Points
    except ImportError:
        from OCP.TColgp import TColgp_Array1OfPnt as Points
    n, R, rise = 33, 80.0, 60.0
    P = Points(1, n)
    for k in range(n):
        g = 2 * pi * 0.8 * k / (n - 1)
        P.SetValue(k + 1, gp_Pnt(R * math.sin(g), R * (1 - math.cos(g)), rise * g / (2 * pi)))
    spine = K.BRepBuilderAPI_MakeWire(K.BRepBuilderAPI_MakeEdge(GeomAPI_PointsToBSpline(P).Curve()).Edge()).Wire()
    way0 = np.array([R, 0.0, rise / (2 * pi)])
    disc = K.BRepBuilderAPI_MakeFace(K.BRepBuilderAPI_MakeWire(K.BRepBuilderAPI_MakeEdge(K.gp_Circ(K.gp_Ax2(K.gp_Pnt(0, 0, 0), K.gp_Dir(*way0.tolist())), 5.0)).Edge()).Wire()).Face()
    helix = cad_part(BRepOffsetAPI_MakePipe(spine, disc).Shape(), "helix")
    a = part_axis(helix, 17)
    assert a.length == pytest.approx(0.8 * math.hypot(2 * pi * R, rise), rel=1e-3)
    assert np.hypot(a.points[:, 0], a.points[:, 1] - R) == pytest.approx(np.full(17, R), abs=1e-3 * a.length)
    # two legs side by side, a plane through one cap cuts both
    hoop = [(0.0, 0.0, 0.0), (90.0, 0.0, 0.0), ("arc", (130.0, 0.0, 40.0), (90.0, 0.0, 80.0)), (0.0, 0.0, 80.0)]
    u_bar = cad_part(swept(K, hoop, face_across_x(K, [(-5, -3), (5, -3), (5, 3), (-5, 3)])), "U")
    assert part_axis(u_bar, 9).length == pytest.approx(180 + 40 * pi, rel=1e-8)
    # three ends, and a lump
    tee = cad_part(fuse(K, box(K, 100, 8, 8), box(K, 8, 60, 8, (46, 0, 0))), "tee")
    with pytest.raises(NoAxis):
        part_axis(tee, 5)
    from toporlogy.workflow.slender import beam_of
    b = beam_of(cad_part(box(K, 20, 20, 20), "cube"), Elastic(E=210e3, nu=0.3), 2)
    assert any("below ten" in q for q in b.notes) and not any("volume" in q for q in b.notes)
    fork = cad_part(fuse(K, box(K, 60, 10, 10), box(K, 140, 10, 10, (60, 0, 0)), box(K, 10, 40, 10, (50, 10, 0)), box(K, 100, 10, 10, (60, 40, 0))), "fork")
    two = [k for k, f in enumerate(fork.faces) if abs(f.centre[0]) < 1e-9 or abs(f.centre[0] - 200) < 1e-9]
    with contextlib.suppress(NoAxis):
        assert any("volume" in q for q in beam_of(fork, Elastic(E=210e3, nu=0.3), 8, caps=(two[0], two[1])).notes)


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
@pytest.mark.slow
@pytest.mark.parametrize("name", ["hexagon with a bore", "S bar", "conical tube", "Z bar"])
def test_sc7_beams_and_solids(name: str) -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import field_at, mesh_part
    from toporlogy.workflow.slender import beam_of
    K = occ()
    steel = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
    if name == "hexagon with a bore":
        c = [(2 / sqrt(3) * 12 * math.cos(k * pi / 3), 2 / sqrt(3) * 12 * math.sin(k * pi / 3)) for k in range(6)]
        shape, h, members = cut(K, prism(K, c, 330.0), rod(K, 6.0, 400.0, (0, 0, -10))), 5.0, 4
    elif name == "S bar":
        shape, h, members = s_bar(K, 10.0, 14.0), 3.6, 24
    elif name == "conical tube":
        shape = cut(K, K.BRepPrimAPI_MakeCone(20.0, 12.0, 400.0).Shape(), K.BRepPrimAPI_MakeCone(16.0, 8.0, 400.0).Shape())
        h, members = 5.0, 16
    else:
        shape, h, members = prism(K, [(0, 0), (40, 0), (40, 5), (5, 5), (5, 65), (-35, 65), (-35, 60), (0, 60)], 900.0), 9.0, 4
    part = cad_part(shape, name)
    b = beam_of(part, steel, members)
    m = ElasticModel(mesh_part(part.named({b.axis.caps[0]: "root", b.axis.caps[1]: "tip"}), h).mesh, steel)
    end, A = b.axis.points[-1], b.axis.cuts[-1].axes
    at = end + np.array(b.sections[-1].section.shear_centre) @ A[1:]
    m.fix("root").remote("load", "tip", at=at, rigid=False)
    f = b.frame.fix(0)
    for case, F, M in (("y", 100 * A[1], None), ("z", 100 * A[2], None), ("x", 1000 * A[0], None), ("twist", np.zeros(3), 1000 * A[0])):
        m.load_remote("load", F, M, case=case)
        f.force(b.end, F, np.cross(at - end, F) + (0 if M is None else M), case=case)
    s, q = m.solve(), f.solve()
    off = {}
    for case, d in (("y", A[1]), ("z", A[2]), ("x", A[0])):
        beam = q.displacement(case)[-1] + np.cross(q.rotation(case)[-1], at - end)
        off[case] = float(beam @ d) / float(s.remote("load", case)[:3] @ d) - 1
    if name != "Z bar":                                               # one cell through its walls is too few for torsion: SC7b
        way, turned, mean = b.axis.way, [], []
        for k in (len(way) // 4, 3 * len(way) // 4):
            mesh = b.sections[(k - 1) // 2].mesh
            X = b.axis.points[k] + (mesh.points[mesh.used_nodes()] - b.sections[(k - 1) // 2].section.centroid) @ b.axis.cuts[k].axes[1:]
            u = field_at(m.mesh, s.displacement("twist"), X)
            ok = np.isfinite(u).all(axis=1)
            r = X[ok] - X[ok].mean(axis=0)
            R = np.zeros((ok.sum(), 3, 6))
            R[:, :, :3] = np.eye(3)
            for j in range(3):
                R[:, :, 3 + j] = np.cross(np.eye(3)[j], r)
            w = np.linalg.lstsq(R.reshape(-1, 6), u[ok].ravel(), rcond=None)[0][3:]
            turned.append(w)
            mean.append(q.rotation("twist")[k // 2])
        off["twist"] = float(np.linalg.norm(mean[1] - mean[0]) / np.linalg.norm(turned[1] - turned[0])) - 1
    off |= {f"f{i + 1}": x / y - 1 for i, (x, y) in enumerate(zip(f.modes(2)[0], m.modes(2)[0], strict=True))}
    print(name, "slenderness", round(b.axis.slenderness, 1), "cells", m.mesh.n_cells, {k: f"{v:+.2%}" for k, v in off.items()}, b.notes)
    assert max(abs(v) for v in off.values()) < 0.01, off


@pytest.mark.slow
def test_sc7b_the_twist_of_an_open_section() -> None:
    """31 December 2026. The Z bar of SC7 under a torque, its root held, so that it cannot warp there: the beam against T10 cells, two through the
    walls. With one, as SC7 has them, the solid is 2 % too stiff in torsion."""
    drawn, L, steel = Outline(polygon([(0, 0), (40, 0), (40, 5), (5, 5), (5, 65), (-35, 65), (-35, 60), (0, 60)])), 900.0, Elastic(E=210e3, nu=0.3)
    s = section_of(drawn).section
    f = Frame([[0.0, 0.0, L / 4 * i] for i in range(5)], [[i, i + 1] for i in range(4)], s, steel, up=(1.0, 0.0, 0.0)).fix(0)
    beam = f.force(4, moment=(0.0, 0.0, 1000.0)).solve().rotation()[:, 2]
    even = Frame(f.X, f.members, replace(s, Cw=0.0), steel, up=(1.0, 0.0, 0.0)).fix(0).force(4, moment=(0.0, 0.0, 1000.0)).solve().rotation()[:, 2]
    mesh = extrude(mesh_outline(drawn, 5.0, "T6", layers=2.0), L, 36)
    m = ElasticModel(mesh, steel).fix("lower").remote("load", "upper", at=(*s.shear_centre, L), rigid=False)
    u = m.load_remote("load", np.zeros(3), np.array([0.0, 0.0, 1000.0])).solve().displacement()
    solid = []
    for z in (L / 4, L / 2, 3 * L / 4):
        k = np.flatnonzero(np.abs(mesh.points[:, 2] - z) < 1e-6)
        x, y = (mesh.points[k, :2] - mesh.points[k, :2].mean(axis=0)).T
        solid.append(float(np.sum(x * u[k, 1] - y * u[k, 0]) / np.sum(x * x + y * y)))
    print("SC7b beam over solid", beam[1:4] / solid - 1, "with an even twist", even[1:4] / solid - 1)
    assert np.abs(beam[1:4] / solid - 1).max() < 0.02 and abs(beam[2] / solid[1] - 1) < 0.01 and abs((beam[3] - beam[1]) / (solid[2] - solid[0]) - 1) < 0.01
    assert (even[1:4] / solid - 1 > 0.25).all()


@pytest.mark.slow
@pytest.mark.parametrize("name", ["rectangle", "box", "I", "channel"])
def test_sc7c_bars_between_plates_that_twist(name: str) -> None:
    """31 December 2026. Short bars whose ends can neither warp nor lose their shape, twice and four times as long as their section is large:
    the end turns as that of T10 cells does. Without the shear of the warping (J_s) the bars are 6 to 30 % too stiff at the shorter length, and
    without warping at all the open ones turn twenty times too far."""
    def rect(a: float, b: float, at: float = 0.0) -> Any:
        return polygon([(at, at), (a - at, at), (a - at, b - at), (at, b - at)])
    drawn, h, layers = {"rectangle": (Outline(rect(20, 30)), 4.8, 1.7), "box": (Outline(rect(40, 20)), 4.0, 2.0),
                        "I": (Outline(polygon([(0, 0), (40, 0), (40, 4), (22, 4), (22, 56), (40, 56), (40, 60), (0, 60), (0, 56), (18, 56), (18, 4), (0, 4)])), 5.0, 2.0),
                        "channel": (Outline(polygon([(0, 0), (40, 0), (40, 4), (4, 4), (4, 56), (40, 56), (40, 60), (0, 60)])), 5.0, 2.0)}[name]
    if name == "box":
        drawn.hole(rect(40, 20, 2.0))
    s, steel, d = section_of(drawn).section, Elastic(E=210e3, nu=0.3), 40.0 if name == "box" else 30.0 if name == "rectangle" else 60.0
    T, off = np.array([0.0, 0.0, 1000.0]), {}
    for r in (2, 4):
        L = r * d
        mesh = extrude(mesh_outline(drawn, h, "T6", layers=layers), L, max(round(L / h), 8))
        m = ElasticModel(mesh, steel).fix("lower").remote("load", "upper", at=(*s.shear_centre, L), rigid=True)
        k = np.flatnonzero(np.abs(mesh.points[:, 2] - L) < 1e-6)
        u = m.load_remote("load", np.zeros(3), T).solve("direct").displacement()[k]
        x, y = (mesh.points[k, :2] - mesh.points[k, :2].mean(axis=0)).T
        solid = float(np.sum(x * u[:, 1] - y * u[:, 0]) / np.sum(x * x + y * y))
        for what, q in (("even", replace(s, Cw=0.0)), ("no shear", replace(s, Js=0.0)), ("whole", s)):
            f = Frame([[0.0, 0.0, 0.0], [0.0, 0.0, L]], [[0, 1]], q, steel, up=(1.0, 0.0, 0.0)).fix(0).fix(1, "z", warping=True)
            off[r, what] = float(f.force(1, moment=T).solve().rotation()[1, 2]) / solid - 1
    print("SC7c", name, {k: round(v, 4) for k, v in off.items()})
    assert abs(off[2, "whole"]) < 0.04 and abs(off[4, "whole"]) < 0.02 and off[2, "no shear"] < -0.05
    assert off[2, "even"] > (10.0 if name in ("I", "channel") else 0.03)


@needs_cad
@pytest.mark.cad
def test_sc8_struts() -> None:
    from toporlogy.cad.cross_sections import struts_of
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.slender import truss_of
    K = occ()

    def bar(p: Any, q: Any, r: float, hole: float = 0.0) -> Any:
        p, q = np.array(p, float), np.array(q, float)
        d = q - p
        s = rod(K, r, float(np.linalg.norm(d)), p.tolist(), (d / np.linalg.norm(d)).tolist())
        return s if not hole else cut(K, s, rod(K, hole, float(np.linalg.norm(d)) + 2, (p - d / np.linalg.norm(d)).tolist(), (d / np.linalg.norm(d)).tolist()))
    # a Warren truss: two chords and diagonals; the chords go through
    X = {0: (0, 0, 0), 1: (100, 0, 0), 2: (200, 0, 0), 3: (50, 0, 80), 4: (150, 0, 80)}
    web = [(0, 3), (3, 1), (1, 4), (4, 2)]
    chords = [((0, 0, 0), (200, 0, 0)), ((50, 0, 80), (150, 0, 80))]
    shape = fuse(K, bar(*chords[0], 5.0), bar(*chords[1], 5.0), *(bar(X[a], X[b], 3.0) for a, b in web))
    s = struts_of(cad_part(shape, "truss"))
    where = [int(np.argmin([np.linalg.norm(np.subtract(p, q)) for q in X.values()])) for p in s.nodes]
    assert sorted(where) == [0, 1, 2, 3, 4] and all(np.linalg.norm(np.subtract(p, X[k])) < 1e-6 for p, k in zip(s.nodes, where, strict=True))
    got = {(frozenset((where[a], where[b])), round(float(r), 9)) for (a, b), r in zip(s.members, s.radius, strict=True)}
    assert got == {(frozenset(q), 3.0) for q in web} | {(frozenset(q), 5.0) for q in ((0, 1), (1, 2), (3, 4))}
    f = truss_of(cad_part(shape, "truss"), Elastic(E=210e3, nu=0.3))
    assert isinstance(f, Frame) and sorted(round(q.A, 6) for q in f.sections) == [round(pi * 9, 6), round(pi * 25, 6)]
    # a cube of tubes with a diagonal rod
    C = [(x, y, z) for x in (0, 60) for y in (0, 60) for z in (0, 60)]
    edges = [(i, j) for i in range(8) for j in range(i) if sum(a != b for a, b in zip(C[i], C[j], strict=True)) == 1]
    solid = fuse(K, *(bar(C[i], C[j], 4.0) for i, j in edges), bar(C[0], C[7], 2.5))
    s = struts_of(cad_part(solid, "cell"))
    assert len(s.nodes) == 8 and len(s.members) == 13 and sorted(np.round(s.radius, 9)) == [2.5] + [4.0] * 12
    near = [min(np.linalg.norm(np.subtract(p, q)) for q in C) for p in s.nodes]
    assert max(near) < 1e-6
    pipe = struts_of(cad_part(bar((0, 0, 0), (90, 0, 0), 6.0, 4.0), "pipe"))
    assert pipe.hole == pytest.approx([4.0]) and abs(pipe.rest) < 1e-9


def test_sc9_a_drawing_has_no_direction_of_its_own() -> None:
    P = np.array([(0, 0), (40, 0), (40, 5), (5, 5), (5, 65), (-35, 65), (-35, 60), (0, 60)], float)
    steel = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
    seen = []
    for turn in (0.0, 0.7, 2.2):
        R = np.array([[math.cos(turn), -math.sin(turn)], [math.sin(turn), math.cos(turn)]])
        c = section_of(Outline(polygon([(float(a), float(b)) for a, b in P @ R.T])), 5e-5)
        # the axis of the member stays where the first corner is; its y turns back
        f = Frame([(0, 0, 0), (400, 0, 0)], [(0, 1)], c.section, steel, up=(0.0, math.cos(turn), -math.sin(turn))).fix(0)
        f.force(1, (10.0, 20.0, 30.0), (500.0, 0.0, 0.0))
        u = f.solve()
        seen.append(np.concatenate([u.displacement()[1], u.rotation()[1], f.modes(3)[0]]))
    for q in seen[1:]:
        assert np.abs(q / seen[0] - 1).max() < 1e-3, q / seen[0] - 1
    assert abs(section_of(Outline(polygon([(float(a), float(b)) for a, b in P]))).section.kyz) > 0.1


def test_sc10_what_is_no_section() -> None:
    from dataclasses import replace

    from toporlogy.fem.mesh.mesh import box as cube
    from toporlogy.fem.mesh.mesh import rectangle
    from toporlogy.fem.mesh.model import ModelError
    with pytest.raises(ValueError, match="in the plane"):
        cross_section(cube(1, 1, 1))
    m = rectangle(4, 1, 4.0, 1.0, "Q4")
    with pytest.raises(ValueError, match="several pieces"):
        cross_section(replace(m, cells=m.cells[[0, 3]], cell_tags=m.cell_tags[[0, 3]], facet_sets={}))
    with pytest.raises(ModelError, match="kyz"):
        Section(1.0, 1.0, 1.0, 1.0, kyz=2.0)


@pytest.mark.parametrize(("a", "b"), [(9.0, 2.0), (6.0, 5.0)])
def test_sc9_the_shear_of_the_warping_of_an_ellipse(a: float, b: float) -> None:
    """ω = c y z, and χ = y z (α + β y² + γ z²) has −∇²χ = ω and no slope across the edge for β (3 + a²/b²) = γ (3 + b²/a²) =
    −α (1/a² + 1/b²), β + γ = −c/6. J_s = C_w²/∫ω χ."""
    c = (b * b - a * a) / (a * a + b * b)
    p, q = 3 + a * a / (b * b), 3 + b * b / (a * a)
    beta = -c / 6 * q / (p + q)
    gamma, alpha = -c / 6 - beta, -beta * p / (1 / (a * a) + 1 / (b * b))
    Cw = c * c * pi * (a * b) ** 3 / 24
    energy = c * pi * (a * b) ** 3 * (alpha / 24 + (beta * a * a + gamma * b * b) / 64)
    s = section_of(Outline(ellipse((1.0, -2.0), a, b, 20.0))).section
    print("SC9 ellipse", a, b, s.Js, "closed form", Cw * Cw / energy, "J", s.J)
    assert s.Js == pytest.approx(Cw * Cw / energy, rel=1e-3) and s.Cw == pytest.approx(Cw, rel=1e-3)


def test_sc9_the_shear_of_the_warping_of_an_i_section() -> None:
    """Thin flanges at the distance h bend in their planes against each other: a force T/h with the shear area 5/6 b t in each, J_s = 5/12 h² b t.
    A circle and a tube do not warp."""
    off = []
    for t in (1.0, 0.5):
        H, b = 60.0, 40.0
        w = [(0, 0), (b, 0), (b, t), (b / 2 + t / 2, t), (b / 2 + t / 2, H - t), (b, H - t), (b, H), (0, H), (0, H - t), (b / 2 - t / 2, H - t), (b / 2 - t / 2, t), (0, t)]
        s = section_of(Outline(polygon(w))).section
        off.append(s.Js / (5 / 12 * (H - t) ** 2 * b * t) - 1)
    print("SC9 I section", off)
    assert 0 < off[1] < 0.6 * off[0] < 0.02 and section_of(Outline(circle((0, 0), 10.0))).section.Js == 0.0
