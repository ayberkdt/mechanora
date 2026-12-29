"""Parts drawn from dimensions (GP_G11): each function draws with the kernel and names the faces that are held or loaded."""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import BrepFace, CadPart, cad_part
from toporlogy.cad.parameters import CadParameter, TemplateDesign

Rule = Callable[[BrepFace], bool]


def named(part: CadPart, rules: Mapping[str, Rule]) -> CadPart:
    names: dict[int, str] = {}
    for name, rule in rules.items():
        got = [f.id for f in part.faces if rule(f)]
        assert got, (part.name, name)
        names.update({k: name if len(got) == 1 else f"{name} ({i + 1})" for i, k in enumerate(got)})
    return part.named(names)


def flat(axis: int, at: float) -> Rule:
    """A plane face across an axis at a place."""
    return lambda f: f.kind == "plane" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and abs(f.centre[axis] - at) < 1e-6


def round_(axis: int, at: tuple[float, float], r: float) -> Rule:
    """A cylinder along an axis through a point of the other two coordinates."""
    o = [i for i in range(3) if i != axis]
    return lambda f: f.kind == "cylinder" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and abs(f.form.radius - r) < 1e-6 \
        and math.hypot(f.form.origin[o[0]] - at[0], f.form.origin[o[1]] - at[1]) < 1e-6


def box(K: Any, lo: Any, hi: Any) -> Any:
    return K.BRepPrimAPI_MakeBox(K.gp_Pnt(*map(float, lo)), K.gp_Pnt(*map(float, hi))).Shape()


def rod(K: Any, at: Any, axis: Any, r: float, h: float) -> Any:
    return K.BRepPrimAPI_MakeCylinder(K.gp_Ax2(K.gp_Pnt(*map(float, at)), K.gp_Dir(*map(float, axis))), float(r), float(h)).Shape()


def prism(K: Any, points: Any, way: Any) -> Any:
    """A plane polygon pulled along a way."""
    m = K.BRepBuilderAPI_MakePolygon()
    for p in points:
        m.Add(K.gp_Pnt(*map(float, p)))
    m.Close()
    return K.BRepPrimAPI_MakePrism(K.BRepBuilderAPI_MakeFace(m.Wire()).Face(), K.gp_Vec(*map(float, way))).Shape()


def cut(K: Any, a: Any, *b: Any) -> Any:
    for s in b:
        a = K.BRepAlgoAPI_Cut(a, s).Shape()
    return a


def fuse(K: Any, a: Any, *b: Any) -> Any:
    for s in b:
        a = K.BRepAlgoAPI_Fuse(a, s).Shape()
    return K.ShapeUpgrade_UnifySameDomain(a, True, True, False), a


def joined(K: Any, a: Any, *b: Any) -> Any:
    for s in b:
        a = K.BRepAlgoAPI_Fuse(a, s).Shape()
    u = K.ShapeUpgrade_UnifySameDomain(a, True, True, False)
    u.Build()
    return u.Shape()


def rounded(K: Any, shape: Any, r: float, where: Callable[[np.ndarray, np.ndarray], bool]) -> Any:
    """Fillets at the edges whose two ends fulfil ``where``."""
    f, seen = K.BRepFilletAPI_MakeFillet(shape), []
    e = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_EDGE)
    while e.More():
        edge = K.as_edge(e.Current())
        c = K.BRepAdaptor_Curve(edge)
        p, q = (np.array([v.X(), v.Y(), v.Z()]) for v in (c.Value(c.FirstParameter()), c.Value(c.LastParameter())))
        if where(p, q) and not any(edge.IsSame(s) for s in seen):
            f.Add(float(r), edge)
            seen.append(edge)
        e.Next()
    assert seen
    f.Build()
    return f.Shape()


def hanger(length: float, width: float, thickness: float, hole: float, at: float, bore: float) -> CadPart:
    """A flat arm held at one end, with a hole that saves mass and a bore for the load."""
    K = occ()
    s = box(K, (0, -width / 2, 0), (length, width / 2, thickness))
    s = cut(K, s, rod(K, (at, 0, -1), (0, 0, 1), hole, thickness + 2), rod(K, (length - 18.0, 0, -1), (0, 0, 1), bore, thickness + 2))
    s = rounded(K, s, 12.0, lambda p, q: abs(p[0] - length) < 1e-6 and abs(q[0] - length) < 1e-6 and abs(p[2] - q[2]) > 1e-6)
    return named(cad_part(s, "hanger"), {"root": flat(0, 0.0), "bore": round_(2, (length - 18.0, 0.0), bore)})


def bracket(base: float, wall: float, rib: float, reach: float, corner: float) -> CadPart:
    """A foot with two bolt holes, a wall with a bore, and a rib between them."""
    K = occ()
    s = joined(K, box(K, (0, -25, 0), (60, 25, base)), box(K, (0, -25, 0), (wall, 25, 60)),
               prism(K, [(wall / 2, -rib / 2, base / 2), (wall + reach, -rib / 2, base / 2), (wall + reach, -rib / 2, base),
                         (wall, -rib / 2, 42.0), (wall / 2, -rib / 2, 42.0)], (0, rib, 0)))
    s = rounded(K, s, corner, lambda p, q: all(abs(v[0] - wall) < 1e-6 and abs(v[2] - base) < 1e-6 for v in (p, q)))
    s = cut(K, s, *[rod(K, (46, y, -1), (0, 0, 1), 4.0, base + 2) for y in (-16, 16)], rod(K, (-1, 0, 50), (1, 0, 0), 5.0, wall + 2))
    return named(cad_part(s, "bracket"), {"bolts": lambda f: round_(2, (46.0, -16.0), 4.0)(f) or round_(2, (46.0, 16.0), 4.0)(f),
                                          "bore": round_(0, (0.0, 50.0), 5.0), "foot": flat(2, 0.0)})


def column(height: float, width: float, depth: float, flange: float, web: float) -> CadPart:
    """An I-section that stands on its foot."""
    K = occ()
    a, b, t, w = width / 2, depth / 2, flange, web / 2
    p = [(-a, -b), (a, -b), (a, -b + t), (w, -b + t), (w, b - t), (a, b - t), (a, b), (-a, b), (-a, b - t), (-w, b - t), (-w, -b + t),
         (-a, -b + t)]
    s = prism(K, [(x, y, 0.0) for x, y in p], (0, 0, height))
    return named(cad_part(s, "column"), {"foot": flat(2, 0.0), "head": flat(2, height)})


def journal(large: float, small: float, corner: float, shoulder: float) -> CadPart:
    """A shaft end with a shoulder and a rounding, held at its large end."""
    K = occ()
    L, R, r = 100.0, large / 2, small / 2
    s = joined(K, rod(K, (0, 0, 0), (0, 0, 1), R, shoulder), rod(K, (0, 0, 0), (0, 0, 1), r, L))
    s = rounded(K, s, corner, lambda p, q: all(abs(v[2] - shoulder) < 1e-6 and abs(math.hypot(v[0], v[1]) - r) < 1e-6 for v in (p, q)))
    return named(cad_part(s, "journal"), {"root": flat(2, 0.0), "end": flat(2, L)})


def patch_pair(length: float, thick: float, cover: float, overlap: float) -> CadPart:
    """An aluminium strip with a steel cover on its first part: two solids with a common face."""
    K = occ()
    a = box(K, (0, 0, 0), (length, 20, thick))
    b = box(K, (0, 0, thick), (overlap, 20, thick + cover))
    g = K.BRepAlgoAPI_Splitter()
    g.SetArguments(K.shape_list([a, b]))
    g.SetTools(K.shape_list([a, b]))
    g.Build()
    p = cad_part(g.Shape(), "covered strip")
    return p


P = CadParameter
DESIGNS: dict[str, TemplateDesign] = {
    "hanger": TemplateDesign(hanger, [P("length", 110.0, "mm", 110.0, 110.0), P("width", 44.0, "mm", 34.0, 60.0),
                                      P("thickness", 8.0, "mm", 3.0, 14.0), P("hole", 8.0, "mm", 4.0, 20.0),
                                      P("at", 42.0, "mm", 34.0, 50.0), P("bore", 7.0, "mm", 7.0, 7.0)]),
    "bracket": TemplateDesign(bracket, [P("base", 7.0, "mm", 3.0, 12.0), P("wall", 7.0, "mm", 3.0, 12.0), P("rib", 6.0, "mm", 2.0, 14.0),
                                        P("reach", 24.0, "mm", 10.0, 34.0), P("corner", 3.0, "mm", 1.0, 5.0)]),
    "column": TemplateDesign(column, [P("height", 300.0, "mm", 300.0, 300.0), P("width", 40.0, "mm", 15.0, 70.0),
                                      P("depth", 40.0, "mm", 15.0, 70.0), P("flange", 4.0, "mm", 2.0, 8.0), P("web", 4.0, "mm", 2.0, 8.0)]),
    "journal": TemplateDesign(journal, [P("large", 44.0, "mm", 30.0, 60.0), P("small", 30.0, "mm", 16.0, 40.0), P("corner", 3.0, "mm", 1.0, 6.0),
                                        P("shoulder", 50.0, "mm", 30.0, 60.0)])}
