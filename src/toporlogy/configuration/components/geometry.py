"""Component constructors: geometry.
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from toporlogy.configuration.helpers import _combine, _region_mask, find_bore
from toporlogy.configuration.registry import BuildContext, register


def register_geometry() -> None:
    """Register the geometry components."""
    from toporlogy import geometry as G
    from toporlogy import solids as S
    from toporlogy.configuration.drawings import drawn, loop, loops
    from toporlogy.core.domain import Domain

    length = "length"

    def _direction(axis: Any, dim: int = 3) -> Any:
        return np.eye(dim)["xyz".index(axis)] if isinstance(axis, str) else axis

    # ---------------------------------------------------------------- shapes (geometry CSG primitives)
    def _op(s: Any, op: str) -> Any:
        o = str(op).strip().lower()
        if o not in ("add", "cut", "intersect"):
            raise ValueError(f'op: add | cut | intersect, got "{op}"')
        s.op = o
        return s

    def box_shape(lo: list, hi: list, op: str = "add") -> Any:
        """Axis-aligned box lo <= x <= hi (2-D rectangle or 3-D box)."""
        return _op(G.Box(lo, hi), op)

    def ball(center: list, radius: float, op: str = "add") -> Any:
        """Sphere (3-D) or circle (2-D)."""
        return _op(G.Ball(center, radius), op)

    def cylinder(p0: list, p1: list, radius: float, op: str = "add") -> Any:
        """Capped circular cylinder with axis p0 -> p1 (3-D)."""
        return _op(G.Cylinder(p0, p1, radius), op)

    def capsule(p0: list, p1: list, radius: float, op: str = "add") -> Any:
        """Points within radius of the segment p0-p1 (2-D rounded slot / 3-D capsule)."""
        return _op(G.Capsule(p0, p1, radius), op)

    def halfspace(point: list, normal: list, op: str = "intersect") -> Any:
        """(x - point).normal <= 0 (material opposite to the normal); unbounded: use with op intersect or cut."""
        return _op(G.HalfSpace(point, normal), op)

    def polygon(vertices: list, op: str = "add") -> Any:
        """2-D simple polygon (vertices in order)."""
        return _op(G.Polygon(vertices), op)

    def prism(polygon: list, axis: Any = "z", range: Sequence[float] = (0.0, 1.0), op: str = "add") -> Any:  # noqa: A002
        """Polygon extruded along axis over range [lo, hi]; polygon (x, y) for z, (x, z) for y, (y, z) for x."""
        return _op(G.Prism(polygon, axis, (float(range[0]), float(range[1]))), op)

    def slot(p0: list, p1: list, radius: float, depth: list, op: str = "add") -> Any:
        """Rounded slot: the stadium of half-width radius about p0-p1 extruded along the vector depth (3-D)."""
        return _op(G.Slot(p0, p1, radius, depth), op)

    def bore_shape(ctx: BuildContext, index: int | None = None, near: list | None = None, extra_radius: float = 0.0,
                   extend: float = 0.0, through: bool = True, op: str = "cut") -> Any:
        """An auto-detected bore of the part as a cylinder (finalize: preserve it exactly). index 1-based (B1 ...),
        near = point (nearest axis); through: infinite in post-processing."""
        if ctx.domain is None:
            raise ValueError("a bore shape needs a built domain (use it in post steps or selectors)")
        b = find_bore(ctx, index, near)
        s = _op(b.shape(extra_radius, extend), op)
        s.through, s.bore = bool(through), b
        return s

    # ---------------------------------------------------------------- cones, tori, drawings, triangle surfaces
    def cone(p0: list, p1: list, r0: float, r1: float, op: str = "add") -> Any:
        """Cone or frustum with axis p0 -> p1, radius r0 at p0 and r1 at p1 (3-D)."""
        return _op(S.Cone(p0, p1, r0, r1), op)

    def torus(center: list, ring: float, tube: float, axis: Any = "z", op: str = "add") -> Any:
        """Tube of radius tube around a ring of radius ring about axis (3-D)."""
        return _op(S.Torus(center, _direction(axis), ring, tube), op)

    def drawing(outline: Any, holes: Any = None, op: str = "add") -> Any:
        """Plane part with a drawn outline and holes (2-D): polygon with round corners, path with lines, arcs and
        splines, circle, ellipse, slot (toporlogy.configuration.drawings)."""
        return _op(S.Drawn(drawn(outline, holes)), op)

    def extruded(outline: Any, lo: float, hi: float, holes: Any = None, op: str = "add") -> Any:
        """A drawing in x, y between z = lo and z = hi (another direction: inside a shape turned)."""
        return _op(S.Extruded(drawn(outline, holes), lo, hi), op)

    def revolved(outline: Any, holes: Any = None, op: str = "add") -> Any:
        """A drawing in (distance to the axis, z) turned once about the z axis."""
        return _op(S.Revolved(drawn(outline, holes)), op)

    def surface(ctx: BuildContext, path: str, scale: float = 1.0, op: str = "add") -> Any:
        """Closed triangle surface from a binary or ASCII STL file (vertices x scale). A relative path is taken from the
        folder of an analysis file, in a study from the working directory."""
        from pathlib import Path
        p = Path(str(ctx.extra.get("folder", "."))) / path
        if not p.is_file():
            raise ValueError(f"STL file not found: {p.resolve()}")
        V, F = G.read_stl(p)
        return _op(S.TriangleSurface(np.asarray(V, float) * float(scale), F), op)

    # ---------------------------------------------------------------- shapes made from shapes
    def moved(shape: Any, by: list, op: str = "add") -> Any:
        """A shape shifted by a vector."""
        return _op(S.moved(shape, by), op)

    def turned(shape: Any, degrees: float, axis: Any = "z", about: list | None = None, op: str = "add") -> Any:
        """A shape turned about an axis (x, y, z or a vector) through the point about; in the plane about the point."""
        return _op(S.turned(shape, degrees, axis, about), op)

    def mirrored(shape: Any, normal: Any, point: list | None = None, op: str = "add") -> Any:
        """The mirror image of a shape in the plane (line) through point with this normal (x, y, z or a vector)."""
        return _op(S.mirrored(shape, _direction(normal, shape.dim), point), op)

    def scaled(shape: Any, factor: float, about: list | None = None, op: str = "add") -> Any:
        """A shape made larger by a factor, seen from the point about."""
        return _op(S.scaled(shape, factor, about), op)

    def repeated(shape: Any, count: int, step: list | None = None, degrees: float | None = None, axis: Any = "z",
                 about: list | None = None, op: str = "add") -> Any:
        """count copies, each shifted by step or turned by degrees from the one before: rows and circles of holes."""
        return _op(S.pattern(shape, count, step, degrees, axis, about), op)

    def grown(shape: Any, by: float, op: str = "add") -> Any:
        """All points within a distance of a shape, with round edges; a negative distance makes it smaller."""
        return _op(S.Grown(shape, by), op)

    def hollow(shape: Any, thickness: float, outside: float = 0.0, op: str = "add") -> Any:
        """The wall of a shape: thickness inside its surface, or partly outside."""
        return _op(S.Hollow(shape, thickness, outside), op)

    def blended(shapes: Any, width: float, kind: str = "union", op: str = "add") -> Any:
        """union, difference or intersection of two shapes with a smooth transition of this width."""
        if len(shapes) != 2:
            raise ValueError(f"shapes: two shapes, got {len(shapes)}")
        return _op(S.Blended(shapes[0], shapes[1], width, kind), op)

    def group(shapes: Any, op: str = "add") -> Any:
        """Several shapes, joined and cut in order by their op, as one: to move or to repeat them together."""
        return _op(_combine(shapes), op)

    plain = {k: length for k in ("lo", "hi", "center", "radius", "p0", "p1", "point", "vertices", "polygon", "range",
                                 "depth", "r0", "r1", "ring", "tube", "by", "about", "step", "thickness", "outside",
                                 "width")}
    simple: dict[str, Any] = {
        "box": box_shape, "ball": ball, "cylinder": cylinder, "capsule": capsule, "halfspace": halfspace,
        "polygon": polygon, "prism": prism, "slot": slot, "cone": cone, "torus": torus, "drawing": drawing,
        "extruded": extruded, "revolved": revolved, "surface": surface}
    of_one: dict[str, Any] = {"moved": moved, "turned": turned, "mirrored": mirrored, "scaled": scaled,
                              "repeated": repeated, "grown": grown, "hollow": hollow}
    of_many: dict[str, Any] = {"blended": blended, "group": group}
    for name, fn in simple.items():
        register("shape", name, fn, types={"axis": None, "outline": loop, "holes": loops}, units=plain)
    for name, fn in of_one.items():
        register("shape", name, fn, types={"axis": None, "normal": None}, units=plain, nested={"shape": "shape"})
    for name, fn in of_many.items():
        register("shape", name, fn, units=plain, nested={"shapes": "shape[]"})
    register("shape", "bore", bore_shape, units={"near": length, "extra_radius": length, "extend": length})

    # ---------------------------------------------------------------- domains from geometry
    def csg_domain(ctx: BuildContext, shapes: Any, h: float, padding: int = 0, bounds: list | None = None,
                   sub: int = 4, min_frac: float = 0.05, connectivity: str | None = "largest", keep: Any = None,
                   void: Any = None, thickness: float = 1.0) -> Domain:
        """Part = CSG of shapes (applied in order by their op), voxelised with partial volumes on a grid of edge h
        (padding empty layers; bounds [[lo], [hi]] for unbounded shapes); keep / void: shapes."""
        shape = _combine(shapes)
        bb = None if bounds is None else (list(bounds[0]), list(bounds[1]))
        d = G.voxelize(shape, h, padding=padding, bounds=bb, sub=sub, min_frac=min_frac, connectivity=connectivity,
                       thickness=thickness)
        ctx.part = shape                                    # finalize envelope="cad"
        return _with_regions(d, keep, void)

    def stl_domain(ctx: BuildContext, path: str, h: float, scale: float = 1.0, padding: int = 1, sub: int = 3,
                   min_frac: float = 0.05, connectivity: str | None = "largest", bounds: list | None = None,
                   keep: Any = None, void: Any = None) -> Domain:
        """Part = closed triangle surface (binary or ASCII STL; vertices x scale, in the unit of h; a relative path
        is taken from the working directory), voxelised with partial volumes."""
        from pathlib import Path
        p = Path(path)
        if not p.is_file():
            raise ValueError(f"STL file not found: {p.resolve()}")
        V, F = G.read_stl(p)
        V = np.asarray(V, float) * float(scale)
        bb = None if bounds is None else (list(bounds[0]), list(bounds[1]))
        ctx.part = (V, F)                                   # finalize envelope="cad"
        d = G.voxelize_mesh(V, F, h, padding=padding, sub=sub, min_frac=min_frac,
                            connectivity=connectivity, bounds=bb)
        return _with_regions(d, keep, void)

    def _with_regions(d: Domain, keep: Any, void: Any) -> Domain:
        if keep is None and void is None:
            return d
        km = d.keep | (_region_mask(keep, d) if keep is not None else False)
        vm = d.void | (_region_mask(void, d) if void is not None else False)
        out = Domain(d.shape, d.h, origin=d.origin, frac=d.frac, keep=km, void=vm, thickness=d.thickness)
        out.voxelization_info = d.voxelization_info
        return out

    regions = {"keep": "shape[]", "void": "shape[]"}
    register("domain", "csg", csg_domain, nested={"shapes": "shape[]", **regions},
             units={"h": length, "bounds": length, "thickness": length})
    register("domain", "stl", stl_domain, nested=regions, units={"h": length, "bounds": length})
