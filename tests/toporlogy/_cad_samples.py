"""CAD parts whose volume, area, centre, second moments, handles and inside are known in closed form, and files with known
content. The parts are drawn with the kernel; the closed forms next to them come from no kernel."""
from __future__ import annotations

import importlib.util
import math
import os
import shutil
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


meshed_by_gmsh = [pytest.mark.gmsh, pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")]
"""``pytestmark`` of a file whose tests all mesh a CAD part."""


def without_gmsh(items: list[pytest.Item]) -> None:
    """The mark ``gmsh`` is enough: such a test is skipped where gmsh is not installed, and need not say so itself."""
    if importlib.util.find_spec("gmsh") is None:
        for i in items:
            if i.get_closest_marker("gmsh"):
                i.add_marker(pytest.mark.skip(reason="gmsh not installed"))


def here(*packages: str) -> None:
    """Skips the test where one of the packages is not installed."""
    for p in packages:
        pytest.importorskip(p, reason=f"{p} not installed")


def _freecad() -> str | None:
    given = os.environ.get("TOPORLOGY_FREECADCMD")
    return given if given and os.path.isfile(given) else shutil.which("FreeCADCmd") or shutil.which("freecadcmd")


needs_freecad = pytest.mark.skipif(_freecad() is None, reason="no FreeCAD (its FreeCADCmd in the path or in TOPORLOGY_FREECADCMD)")


def freecad_test(f: Any) -> Any:
    """A test that starts FreeCAD, and needs the exact kernel, too."""
    return pytest.mark.freecad(needs_freecad(cad_test(f)))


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


# ------------------------------------------------------------------------------------------------ parts with a fault
def faces_of(K: Any, shape: Any) -> list[Any]:
    e, out = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_FACE), []
    while e.More():
        out.append(K.as_face(e.Current()))
        e.Next()
    return out


def shell_of(K: Any, faces: list[Any]) -> Any:
    b, s = K.BRep_Builder(), K.TopoDS_Shell()
    b.MakeShell(s)
    for f in faces:
        b.Add(s, f)
    return s


def solid_of(K: Any, *shells: Any) -> Any:
    b, s = K.BRep_Builder(), K.TopoDS_Solid()
    b.MakeSolid(s)
    for h in shells:
        b.Add(s, h)
    return s


def shifted(K: Any, shape: Any, *t: float) -> Any:
    g = K.gp_Trsf()
    g.SetTranslation(K.gp_Vec(*(float(x) for x in t)))
    return K.BRepBuilderAPI_Transform(shape, g, True).Shape()


def prism(K: Any, points: Any, h: float) -> Any:
    """An outline in the plane z = 0, raised by h."""
    w = K.BRepBuilderAPI_MakePolygon()
    for x, y in points:
        w.Add(K.gp_Pnt(float(x), float(y), 0.0))
    w.Close()
    face = K.BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
    return K.BRepPrimAPI_MakePrism(face, K.gp_Vec(0.0, 0.0, float(h))).Shape()


@dataclass(frozen=True)
class Planted:
    """A part with one fault: the code of the finding, where it is (mm) and how large, as far as that is known."""

    name: str
    shape: Any
    code: str
    place: tuple[float, float, float] | None
    size: float | None
    level: str


def planted_faults(K: Any) -> list[Planted]:
    out = []
    block = box(K, 40, 30, 10)
    F = faces_of(K, block)
    lid = next(i for i, f in enumerate(F) if abs(_height(K, f) - 10.0) < 1e-9)
    rest = [f for i, f in enumerate(F) if i != lid]
    out.append(Planted("no lid", shell_of(K, rest), "open", None, 140.0, "error"))
    sew = lambda faces, tol: _sewn(K, faces, tol)                                                          # noqa: E731
    out.append(Planted("a lid that floats", sew([*rest, shifted(K, F[lid], 0, 0, 0.02)], 1e-4), "gap", None, 0.02, "warning"))
    out.append(Planted("a face twice", compound(K, block, shifted(K, K.BRepBuilderAPI_Copy(F[lid], True, False).Shape(), 0, 0, 0)), "double_face", (20, 15, 10), None, "error"))
    out.append(Planted("a short edge", prism(K, [(0, 0), (20, 0), (20, 9.997), (19.997, 10), (0, 10)], 5), "short_edge", (19.9985, 9.9985, 2.5), 0.003 * math.sqrt(2), "note"))
    out.append(Planted("a narrow face", prism(K, [(0, 0), (20, 0), (20, 9.997), (19.997, 10), (0, 10)], 5), "sliver", (19.9985, 9.9985, 2.5), None, "note"))
    turned = K.as_face(F[lid].Reversed())
    out.append(Planted("a face turned round", solid_of(K, shell_of(K, [*rest, turned])), "turned", None, None, "error"))
    out.append(Planted("inside out", solid_of(K, K.as_shell(shell_of(K, F).Reversed())), "turned", (20, 15, 5), None, "error"))
    outer = shell_of(K, F)
    inner = rod(K, 4, 6, (10, 10, 7))                                                          # comes out through the lid
    out.append(Planted("a cavity that comes out", solid_of(K, outer, K.as_shell(shell_of(K, faces_of(K, inner)).Reversed())), "crossing", (10, 10, 10), None, "error"))
    out.append(Planted("an outline that crosses itself", prism(K, [(0, 0), (10, 10), (10, 0), (0, 10)], 5), "crossing", (5, 5, None), None, "error"))
    out.append(Planted("two solids in one place", compound(K, block, box(K, 10, 10, 10, (35, 10, 0))), "overlap", (37.5, 15, 5), 500.0, "error"))
    fin = K.BRepBuilderAPI_MakePolygon(K.gp_Pnt(0, 0, 10), K.gp_Pnt(40, 0, 10), K.gp_Pnt(40, 0, 25), K.gp_Pnt(0, 0, 25), True).Wire()
    out.append(Planted("a fin on an edge", sew([*F, K.BRepBuilderAPI_MakeFace(fin, True).Face()], 1e-4), "branch", (20, 0, 10), 40.0, "warning"))
    loose = K.BRepBuilderAPI_Copy(block, True, False).Shape()
    e = K.TopExp_Explorer(loose, K.TopAbs_ShapeEnum.TopAbs_VERTEX)
    K.BRep_Builder().UpdateVertex(K.as_vertex(e.Current()), 0.5)
    out.append(Planted("a corner that may miss by half a millimetre", loose, "wide_tolerance", None, 0.5, "warning"))
    out.append(Planted("a part in the wrong unit", box(K, 0.04, 0.03, 0.01), "scale", None, None, "warning"))
    return out


def _height(K: Any, face: Any) -> float:
    g = K.GProp_GProps()
    K.BRepGProp.SurfaceProperties_s(face, g)
    return float(g.CentreOfMass().Z())


def _sewn(K: Any, faces: list[Any], tol: float) -> Any:
    s = K.BRepBuilderAPI_Sewing(float(tol))
    s.SetNonManifoldMode(True)
    for f in faces:
        s.Add(f)
    s.Perform()
    return s.SewedShape()
