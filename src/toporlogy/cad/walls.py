"""How thick a part is: surfaces back to back and what lies between them.

    for w in walls(part):
        print(w)                                       # flat wall of 4 mm between the faces 3 and 7, 1200 mm² of it

From places that are spread evenly over every face a ray runs into the material and comes out somewhere. Where it comes
out is the back of that place, and the way is the thickness. The pairs of surfaces are gathered from these answers.

**The thickness** of a pair that has the same distance everywhere (parallel planes, cylinders and cones about one axis,
balls about one centre, rings about one circle) is their distance by formula and not that of a ray. Of all others the
smallest, the median and the largest way are given.

**The area** that two surfaces have in common is counted by the rays and has an error like every count, which is given.
``rays`` = 60 for each face makes it about a tenth; a pair that covers less than a sixtieth of a face can be missed."""
from __future__ import annotations

import contextlib
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart
from toporlogy.cad.queries import at_face
from toporlogy.cad.sheets import Sheet, Surfaces
from toporlogy.cad.tessellation import NotClose, triangles_of

__all__ = ["ThroughWay", "Wall", "places_on", "walls", "ways_through"]

THIN = 5.0
"""A wall is called thin when a square of its area is at least this many times as wide as it is thick."""
WORDS = {"plane": "flat", "cylinder": "round", "cone": "conical", "sphere": "ball-shaped", "torus": "ring-shaped"}


@dataclass(frozen=True)
class ThroughWay:
    """Rays into the material: ``distance`` until they come out (inf when they do not), ``face`` where."""

    distance: np.ndarray
    face: np.ndarray


@dataclass(frozen=True)
class Wall:
    """``sheets``: numbers in the :class:`~toporlogy.cad.sheets.Surfaces` of the part, the same twice when a surface is
    its own back (a rod); ``faces``: of both; ``thickness``: by formula when ``exact``, the median of the rays
    otherwise; ``low`` and ``high``: of the rays; ``area``: of the wall, with its standard error; ``places`` (n, 3) and
    ``ways`` (n, 3): where the rays began and how they ran to the other side."""

    sheets: tuple[int, int]
    faces: tuple[tuple[int, ...], tuple[int, ...]]
    kind: str
    thickness: float
    exact: bool
    low: float
    high: float
    area: float
    area_error: float
    places: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)), repr=False, compare=False)
    ways: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)), repr=False, compare=False)

    @property
    def reach(self) -> float:
        """Side of a square of the same area over the thickness."""
        return math.sqrt(self.area) / self.thickness

    @property
    def thin(self) -> bool:
        return self.reach >= THIN

    def __str__(self) -> str:
        a, b = (" ".join(map(str, f)) for f in self.faces)
        size = f"{self.thickness:.6g} mm" if self.exact else f"{self.low:.4g} to {self.high:.4g} mm"
        word = "thin " if self.thin else ""
        return f"{word}{self.kind} wall of {size} between faces {a} and {b}, {self.area:.4g} mm2"


def ways_through(part: CadPart, points: Any, directions: Any) -> ThroughWay:
    """The way from ``points`` on the surface along ``directions`` until the material ends."""
    K = occ()
    P, D = np.atleast_2d(np.asarray(points, float)), np.atleast_2d(np.asarray(directions, float))
    lo, hi = part.box
    size = float(np.linalg.norm(hi - lo))
    find = K.IntCurvesFace_ShapeIntersector()
    find.Load(part.shape, 1e-7)
    numbers = {hash(s): i for i, s in enumerate(part.parts_of_shape["faces"])}
    d, f = np.full(len(P), math.inf), np.full(len(P), -1)
    for i, (p, w) in enumerate(zip(P, D, strict=True)):
        try:
            find.Perform(K.gp_Lin(K.gp_Pnt(*p.tolist()), K.gp_Dir(*w.tolist())), 1e-6 * size, 1.01 * size)
        except Exception:  # noqa: BLE001, S112 - the kernel's own errors, on broken surfaces: this ray meets nothing
            continue
        for k in range(1, find.NbPnt() + 1) if find.IsDone() else ():
            if find.WParameter(k) < d[i]:
                d[i], f[i] = find.WParameter(k), numbers.get(hash(find.Face(k)), -1)
    return ThroughWay(d, f)


def places_on(part: CadPart, rays: int, seed: int = 0) -> list[np.ndarray]:
    """``rays`` places on every face, evenly by area; on a face that gets no triangles, since it is too small or broken,
    its centre."""
    lo, hi = part.box
    size = float(np.linalg.norm(hi - lo))
    rng = np.random.default_rng(seed)
    for share in (1e-2, 5e-2, 2e-1, 1.0):
        try:
            t = triangles_of(part, share * size, angle=0.6)
            break
        except NotClose:
            continue
    else:
        raise RuntimeError(f"{part.name}: no triangles to spread places on")
    X = t.points[t.cells]
    area = 0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1)
    out = []
    for f in range(len(part.faces)):
        ids = np.flatnonzero(t.face == f)
        if not len(ids):
            out.append(np.repeat(np.asarray(part.faces[f].centre, float)[None], rays, axis=0))
            continue
        # one place in each of equal shares of the area: evener than places that are drawn freely
        total = np.cumsum(area[ids])
        at = np.searchsorted(total, (np.arange(rays) + rng.random(rays)) / rays * total[-1])
        a, b = rng.random(rays), rng.random(rays)
        a, b = np.where(a + b > 1, 1 - a, a), np.where(a + b > 1, 1 - b, b)
        Y = X[ids[np.minimum(at, len(ids) - 1)]]
        out.append(Y[:, 0] + a[:, None] * (Y[:, 1] - Y[:, 0]) + b[:, None] * (Y[:, 2] - Y[:, 0]))
    return out


def _outwards(part: CadPart, face: int, P: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Places on a face and its normals there, without those at a tip or a pole that has none."""
    try:
        q = at_face(part, face, P)
        return q.point, q.normal
    except ValueError:
        got = []
        for p in P:
            with contextlib.suppress(ValueError):
                q = at_face(part, face, p[None])
                got.append((q.point[0], q.normal[0]))
    return np.array([a for a, _ in got]).reshape(-1, 3), np.array([b for _, b in got]).reshape(-1, 3)


def walls(part: CadPart, rays: int = 60, surfaces: Surfaces | None = None, seed: int = 0) -> tuple[Wall, ...]:
    """All pairs of surfaces that lie back to back somewhere, the largest first."""
    if not part.solids:
        raise ValueError(f"{part.name} has no solid: there is nothing between its faces")
    s = surfaces or Surfaces(part)
    met: dict[tuple[int, int], list[tuple[float, np.ndarray, np.ndarray]]] = {}
    count: dict[int, dict[int, int]] = {}
    for f, P in enumerate(places_on(part, rays, seed)):
        X, N = _outwards(part, f, P)
        way = ways_through(part, X, -N)
        for d, g, x, n in zip(way.distance, way.face, X, N, strict=True):
            if g < 0:
                continue
            a, b = s.of[f], s.of[int(g)]
            met.setdefault((min(a, b), max(a, b)), []).append((float(d), x, -d * n))
            count.setdefault(f, {}).setdefault(b, 0)
            count[f][b] += 1
    out = []
    for (a, b), got in met.items():
        ways = np.array([d for d, *_ in got])
        exact = _apart(s, s.sheets[a], s.sheets[b])
        # the area as seen from either side, each a sum over its faces with the variance of a share
        sides = []
        for i, j in {(a, b), (b, a)}:
            area = var = 0.0
            for f in s.sheets[i].faces:
                p, A = count.get(f, {}).get(j, 0) / rays, part.faces[f].area
                area += p * A
                var += max(p * (1 - p), 0.25 / rays) / rays * A * A
            sides.append((area, var))
        weight = sum(1 / v for _, v in sides)
        area = sum(x / v for x, v in sides) / weight
        if area <= 0.0:
            continue
        kinds = {s.sheets[a].kind, s.sheets[b].kind}
        kind = WORDS.get(next(iter(kinds)), "free") if len(kinds) == 1 else "free"
        out.append(Wall((a, b), (s.sheets[a].faces, s.sheets[b].faces), kind,
                        float(np.median(ways)) if exact is None else exact, exact is not None, float(ways.min()),
                        float(ways.max()), float(area), float(math.sqrt(1 / weight)), np.array([x for _, x, _ in got]),
                        np.array([v for *_, v in got])))
    return tuple(sorted(out, key=lambda w: -w.area))


def _apart(s: Surfaces, a: Sheet, b: Sheet) -> float | None:
    """The distance of two surfaces that have the same everywhere; None for others."""
    if a.kind != b.kind:
        return None
    if a.normal is not None and b.normal is not None:
        d = float((b.origin - a.origin) @ a.normal)
        return abs(d) if a.id != b.id and float(a.normal @ b.normal) < -1.0 + 1e-9 else None
    d, tol = b.origin - a.origin, s.tolerance
    if a.kind == "sphere":
        return _radii(a, b, a.form.radius, b.form.radius) if float(np.linalg.norm(d)) < tol else None
    if a.kind not in ("cylinder", "cone", "torus") or float(np.linalg.norm(np.cross(a.axis, b.axis))) > 1e-9:
        return None
    along = float(d @ a.axis)
    if float(np.linalg.norm(d - along * a.axis)) > tol:
        return None
    if a.kind == "cylinder":
        return _radii(a, b, a.form.radius, b.form.radius)
    if a.kind == "cone":
        same = abs((a.form.angle or 0.0) - (b.form.angle or 0.0)) < 1e-9 and float(a.axis @ b.axis) > 0
        return abs(along) * math.sin(a.form.angle or 0.0) if same and a.side is not b.side else None
    one = abs(along) < tol and abs((a.form.radius or 0.0) - (b.form.radius or 0.0)) < tol
    return _radii(a, b, a.form.minor, b.form.minor) if one else None


def _radii(a: Sheet, b: Sheet, r: float | None, q: float | None) -> float | None:
    """A ray along a radius comes out on the other side of the axis when the material is inside both surfaces."""
    if r is None or q is None or a.side is None or b.side is None:
        return None
    return r + q if a.side and b.side else abs(r - q) if a.side is not b.side else None
