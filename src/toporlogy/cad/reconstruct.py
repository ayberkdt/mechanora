"""CAD solids from smooth patches, with exact faces where the design has them
(``docs/foundations/prereg/GP_G10c_solid_of_patches.md``).

    part = solid_of_patches(fit.poles)                                          # closed, one spline face per patch
    part = with_exact_faces(part, keep=[plate], within=[box], cut=[bore])       # planes and cylinders of the drawing
    said = exact_faces_there(part, [bore, plate])["bore"]                       # are they there?

Free-form surfaces of a design become spline faces, and everything that must not change is a solid of its own whose
faces are planes, cylinders, balls or cones by formula (:func:`tool_solid`). The kernel joins them to what
:func:`toporlogy.post.primitives.assemble` does with fields: what has to be there is added, all of it stays inside of
the envelope, and the holes are taken out at the end. So a protected face of the result is the face of the drawing,
with its axis and radius to the last digit, and only its border depends on the reconstruction.

Nothing here says that such a part does what the design did: :mod:`toporlogy.workflow.rebuild` calculates it again.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, SurfaceForm, cad_part

__all__ = ["ExactFace", "ToolSolid", "exact_faces_there", "solid_of_patches", "tool_solid", "with_exact_faces"]


def solid_of_patches(poles: np.ndarray, name: str = "design", tolerance: float | None = None) -> CadPart:
    """One solid for every closed shell of Bézier patches (m, p + 1, q + 1, 3) whose borders are equal. ``tolerance``:
    how far borders may be apart to be sewn, 1e-7 of the size if nothing is given. Raises :class:`ValueError` if a shell
    stays open."""
    K = occ()
    P = np.asarray(poles, float)
    if P.ndim != 4 or P.shape[-1] != 3 or not len(P):
        raise ValueError(f"poles (m, p + 1, q + 1, 3) are needed, got {P.shape}")
    size = float(np.linalg.norm(np.ptp(P.reshape(-1, 3), axis=0)))
    tol = max(1e-7 * size, 1e-7) if tolerance is None else float(tolerance)
    sew = K.BRepBuilderAPI_Sewing(tol)
    for q in P:
        sew.Add(K.BRepBuilderAPI_MakeFace(K.Geom_BezierSurface(K.point_grid(q)), 1e-7).Face())
    sew.Perform()
    if sew.NbFreeEdges() or sew.NbMultipleEdges():
        raise ValueError(f"{name}: the patches do not close: {sew.NbFreeEdges()} free sides, {sew.NbMultipleEdges()} "
                         "with more than two patches")
    shells = _shells(K, sew.SewedShape())
    solids = [_solid(K, s) for s in shells]
    return cad_part(solids[0] if len(solids) == 1 else _together(K, solids), name)


def _shells(K: Any, shape: Any) -> list[Any]:
    out, walk = [], K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_SHELL)
    while walk.More():
        out.append(K.as_shell(walk.Current()))
        walk.Next()
    return out


def _solids_of(K: Any, shape: Any) -> list[Any]:
    out, walk = [], K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_SOLID)
    while walk.More():
        out.append(K.as_solid(walk.Current()))
        walk.Next()
    return out


def _solid(K: Any, shell: Any) -> Any:
    s = K.ShapeFix_Solid().SolidFromShell(shell)
    g = K.GProp_GProps()
    K.BRepGProp.VolumeProperties_s(s, g)
    if g.Mass() < 0.0:
        s = K.as_solid(s.Reversed())
    return s


def _together(K: Any, shapes: Sequence[Any]) -> Any:
    out, make = K.TopoDS_Compound(), K.BRep_Builder()
    make.MakeCompound(out)
    for s in shapes:
        make.Add(out, s)
    return out


@dataclass(frozen=True, eq=False)
class ToolSolid:
    """A solid by formula. ``sides``: the forms of its faces by name; that of a round side is the empty name, so that a
    bore is called like the bore. ``outside(X)``: how far points are outside, 0 and below for those of the solid."""

    name: str
    shape: Any
    sides: dict[str, SurfaceForm]
    outside: Callable[[np.ndarray], np.ndarray]

    def named(self, side: str) -> str:
        return f"{self.name} {side}".rstrip()


def tool_solid(kind: str, name: str = "", **size: Any) -> ToolSolid:
    """``box`` (lo, hi) with the sides -x, +x, …; ``cylinder`` (origin, axis, radius, height: from the origin along the
    axis) and ``cone`` (origin, axis, radius, top, height) with the sides start and end; ``ball`` (centre, radius);
    ``beyond`` (origin, normal, size): the half space behind a plane, against its normal, as a block with sides of twice
    ``size``."""
    K = occ()

    def point(v: Any) -> tuple[float, float, float]:
        x, y, z = (float(q) for q in v)
        return x, y, z

    def unit(v: Any) -> np.ndarray:
        q = np.asarray(v, float)
        return np.asarray(q / np.linalg.norm(q))

    def frame(o: Any, a: Any) -> Any:
        return K.gp_Ax2(K.gp_Pnt(*point(o)), K.gp_Dir(*point(unit(a))))

    def plane(o: Any, n: Any) -> SurfaceForm:
        return SurfaceForm("plane", point(o), point(unit(n)))
    sides: dict[str, SurfaceForm]
    if kind == "box":
        lo, hi = np.asarray(size["lo"], float), np.asarray(size["hi"], float)
        if not (hi > lo).all():
            raise ValueError("box: lo < hi")
        shape = K.BRepPrimAPI_MakeBox(K.gp_Pnt(*point(lo)), K.gp_Pnt(*point(hi))).Shape()
        sides = {f"{sign}{'xyz'[d]}": plane(p, s * np.eye(3)[d]) for d in range(3)
                 for p, s, sign in ((lo, -1.0, "-"), (hi, 1.0, "+"))}

        def outside(X: np.ndarray) -> np.ndarray:
            return np.asarray(np.maximum(lo - X, X - hi).max(axis=1))
    elif kind in ("cylinder", "cone"):
        o, a, r, h = np.asarray(size["origin"], float), unit(size["axis"]), float(size["radius"]), float(size["height"])
        t = r if kind == "cylinder" else float(size["top"])
        if kind == "cylinder":
            shape = K.BRepPrimAPI_MakeCylinder(frame(o, a), r, h).Shape()
            form = SurfaceForm("cylinder", point(o), point(a), r)
        else:
            shape = K.BRepPrimAPI_MakeCone(frame(o, a), r, t, h).Shape()
            form = SurfaceForm("cone", point(o + a * h * r / (r - t)), point(-a if r > t else a),
                               angle=float(np.arctan2(abs(r - t), h)))
        sides = {"": form, "start": plane(o, -a), "end": plane(o + h * a, a)}

        def outside(X: np.ndarray) -> np.ndarray:
            d = X - o
            z = d @ a
            rho = np.linalg.norm(d - z[:, None] * a, axis=1)
            return np.asarray(np.maximum(np.maximum(-z, z - h), rho - (r + (t - r) * z / h)))
    elif kind == "ball":
        o, r = np.asarray(size["centre"], float), float(size["radius"])
        shape = K.BRepPrimAPI_MakeSphere(K.gp_Pnt(*point(o)), r).Shape()
        sides = {"": SurfaceForm("sphere", point(o), (0.0, 0.0, 1.0), r)}

        def outside(X: np.ndarray) -> np.ndarray:
            return np.asarray(np.linalg.norm(X - o, axis=1) - r)
    elif kind == "beyond":
        n, o, w = unit(size["normal"]), np.asarray(size["origin"], float), float(size["size"])
        x = unit(np.cross(n, np.eye(3)[np.abs(n).argmin()]))
        low = o - 2.0 * w * n - w * x - w * np.cross(n, x)
        shape = K.BRepPrimAPI_MakeBox(K.gp_Ax2(K.gp_Pnt(*point(low)), K.gp_Dir(*point(n)), K.gp_Dir(*point(x))),
                                      2.0 * w, 2.0 * w, 2.0 * w).Shape()
        sides = {"": plane(o, n)}

        def outside(X: np.ndarray) -> np.ndarray:
            return np.asarray((X - o) @ n)
    else:
        raise ValueError("kind: box | cylinder | ball | cone | beyond")
    return ToolSolid(name or kind, shape, sides, outside)


def with_exact_faces(part: CadPart, keep: Sequence[ToolSolid] = (), within: Sequence[ToolSolid] = (),
                     cut: Sequence[ToolSolid] = (), least: float = 0.0) -> CadPart:
    """The part and ``keep`` together, inside of every solid of ``within``, without those of ``cut``. Pieces with less
    than ``least`` of the volume are dropped, and the name says how many.

    The part is cut to size before the others are added, so that a side of an added solid stays a face of its own (or
    several) where it lies in a larger plane. Raises :class:`RuntimeError` when the kernel fails or gives a solid whose
    volume cannot be right."""
    K = occ()

    def run(make: Any, shapes: Sequence[Any], tools: Sequence[Any], word: str) -> Any:
        op = make()
        op.SetArguments(K.shape_list(list(shapes)))
        op.SetTools(K.shape_list(list(tools)))
        op.Build()
        if not op.IsDone() or op.Shape().IsNull():
            raise RuntimeError(f"{part.name}: the kernel could not {word}")
        return op.Shape()

    def size(s: Any) -> float:
        g = K.GProp_GProps()
        K.BRepGProp.VolumeProperties_s(s, g)
        return abs(float(g.Mass()))

    def inside(s: Any, name: str) -> Any:
        for t in within:
            s = run(K.BRepAlgoAPI_Common, [s], [t.shape], f"cut {name} to {t.name}")
        return s
    shape = inside(part.shape, part.name)
    free = size(shape)
    added = [inside(t.shape, t.name) for t in keep]
    own = [size(s) for s in added]
    if added:
        shape = run(K.BRepAlgoAPI_Fuse, [shape], added, "add " + ", ".join(t.name for t in keep))
    if cut:
        shape = run(K.BRepAlgoAPI_Cut, [shape], [t.shape for t in cut], "take out " + ", ".join(t.name for t in cut))
    solids = _solids_of(K, _without_loose_edges(K, shape))
    volumes = [size(s) for s in solids]
    all_ = sum(volumes)
    if not solids or all_ > (free + sum(own)) * (1 + 1e-6) or not cut and all_ < max([free, *own]) * (1 - 1e-6):
        raise RuntimeError(f"{part.name}: the kernel made {len(solids)} solids with a volume of {all_:.6g} out of "
                           f"{free:.6g} and {sum(own):.6g}")
    good = [s for s, v in zip(solids, volumes, strict=True) if v >= least * all_]
    lost = len(solids) - len(good)
    return cad_part(good[0] if len(good) == 1 else _together(K, good), part.name + (f", without {lost} pieces" if lost
                                                                                   else ""))


def _without_loose_edges(K: Any, shape: Any) -> Any:
    """Where a cylinder touches a plane from inside, the kernel leaves the line of contact in the plane face as an edge
    that is no border of anything."""
    border = (K.TopAbs_Orientation.TopAbs_FORWARD, K.TopAbs_Orientation.TopAbs_REVERSED)
    used: list[Any] = []
    loose: list[Any] = []
    faces = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_FACE)
    while faces.More():
        edges = K.TopExp_Explorer(faces.Current().Oriented(border[0]), K.TopAbs_ShapeEnum.TopAbs_EDGE)
        while edges.More():
            (used if edges.Current().Orientation() in border else loose).append(edges.Current())
            edges.Next()
        faces.Next()
    known = {hash(e) for e in used}
    loose = [e for e in loose if hash(e) not in known]
    if not loose:
        return shape
    r = K.BRepTools_ReShape()
    for e in loose:
        r.Remove(e)
    return r.Apply(shape)


@dataclass(frozen=True)
class ExactFace:
    """What became of a side of a tool: ``name``; the faces of the part on it and their ``area``; how far their axes,
    places and radii are from its form (rad, length, length)."""

    name: str
    form: SurfaceForm
    faces: tuple[int, ...]
    area: float
    turn: float
    shift: float
    radius: float

    @property
    def there(self) -> bool:
        return bool(self.faces)


def exact_faces_there(part: CadPart, tools: Sequence[ToolSolid], angle: float = 1e-6, distance: float = 1e-6
                      ) -> dict[str, ExactFace]:
    """For every side of every tool the faces of the part that lie on it and have its form within ``angle`` and
    ``distance``."""
    from toporlogy.cad.adjacency import _places
    size = float(np.linalg.norm(np.subtract(*part.box)))
    out: dict[str, ExactFace] = {}
    seen: dict[int, np.ndarray] = {}
    for t in tools:
        for side, w in t.sides.items():
            got, area, worst = [], 0.0, [0.0, 0.0, 0.0]
            for f in part.faces:
                d = _apart(f.form, w)
                if d is None or not _near(d, angle, distance):
                    continue
                if f.id not in seen:
                    P = _places(part, f.id, 12)
                    seen[f.id] = P if len(P) else _places(part, f.id, 400)
                if len(seen[f.id]) and np.median(t.outside(seen[f.id])) <= 1e-7 * size + distance:
                    got.append(f.id)
                    area += f.area
                    worst = [max(a, b) for a, b in zip(worst, d, strict=True)]
            out[t.named(side)] = ExactFace(t.named(side), w, tuple(got), area, *worst)
    return out


def _near(d: tuple[float, float, float] | None, angle: float, distance: float) -> bool:
    return d is not None and d[0] <= angle and d[1] <= distance and d[2] <= distance


def _apart(a: SurfaceForm, b: SurfaceForm) -> tuple[float, float, float] | None:
    """Turn, shift and difference of the radii of two forms of a kind; the side of a plane does not matter."""
    if a.kind != b.kind or a.origin is None or b.origin is None:
        return None
    d = np.subtract(a.origin, b.origin)
    if a.kind == "sphere":
        return 0.0, float(np.linalg.norm(d)), abs((a.radius or 0.0) - (b.radius or 0.0))
    u, v = np.asarray(a.axis, float), np.asarray(b.axis, float)
    turn = float(np.linalg.norm(np.cross(u, v)))
    if a.kind == "plane":
        return turn, float(abs(d @ v)), 0.0
    if a.kind == "cone":
        return max(turn, abs((a.angle or 0.0) - (b.angle or 0.0))), float(np.linalg.norm(d)), 0.0
    return turn, float(np.linalg.norm(d - (d @ v) * v)), abs((a.radius or 0.0) - (b.radius or 0.0))
