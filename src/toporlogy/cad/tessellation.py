"""From exact faces to triangles, with the distance between the two.

:func:`triangles_of` asks the kernel for triangles, measures how far they are from the faces, and asks again with a
finer setting until the measured distance is within the one that was asked for. The kernel's own setting is a wish and
not a bound, above all on splines. :func:`as_shape` gives a part as a :class:`~toporlogy.geometry.Shape` for voxels,
tetrahedra and Booleans by distance; its error is that distance."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import ANALYTIC, CadPart, _xyz
from toporlogy.cad.queries import _analytic
from toporlogy.solids import TriangleSurface

__all__ = ["CadTriangles", "NotClose", "PartShape", "as_shape", "triangles_needed", "triangles_of"]

_LATTICE = np.array([[a, b, 4 - a - b] for a in range(5) for b in range(5 - a)], float) / 4.0


class NotClose(RuntimeError):
    """The triangles could not be brought as near to the faces as was asked for."""


@dataclass(frozen=True, eq=False)
class CadTriangles:
    """``cells`` (m, 3) on ``points`` (n, 3), each looking out of the material; ``face``: the face of the part that each
    belongs to; ``asked`` and ``deviation``: the wanted and the measured distance between triangles and faces (mm),
    measured at 15 places of every triangle."""

    points: np.ndarray
    cells: np.ndarray
    face: np.ndarray
    asked: float
    deviation: float

    @property
    def closed(self) -> bool:
        E = np.sort(np.concatenate([self.cells[:, [i, j]] for i, j in ((0, 1), (1, 2), (2, 0))]), axis=1)
        return bool((np.unique(E, axis=0, return_counts=True)[1] == 2).all())

    @property
    def euler(self) -> int:
        """Corners less edges plus triangles: 2 less twice the handles, for each closed surface."""
        E = np.sort(np.concatenate([self.cells[:, [i, j]] for i, j in ((0, 1), (1, 2), (2, 0))]), axis=1)
        return int(len(np.unique(self.cells)) - len(np.unique(E, axis=0)) + len(self.cells))


def triangles_needed(part: CadPart, deviation: float) -> float:
    """Roughly how many triangles a deviation takes: a chord of the length l is l²/8R away from its arc."""
    n = 0.0
    for f in part.faces:
        r = f.form.radius if f.kind in ("cylinder", "sphere") else f.form.minor if f.kind == "torus" else None
        if f.kind == "plane":
            n += 2.0
        elif f.kind in ("cylinder", "cone"):
            r = r or math.sqrt(f.area)
            n += 2.0 * (f.turn or 2.0 * math.pi) / math.sqrt(8.0 * min(deviation / r, 0.1))
        else:
            n += f.area / (4.0 * (r or math.sqrt(f.area)) * deviation)
    return n


def triangles_of(part: CadPart, deviation: float, angle: float = 0.35, rounds: int = 8,
                 most: float = 5e6) -> CadTriangles:
    """Triangles on every face of ``part`` that are nowhere farther than ``deviation`` (mm) from it, with no more than
    ``angle`` (radians) between neighbours on a curved face. :class:`NotClose` when ``rounds`` tries were not enough; a
    deviation that takes more than about ``most`` triangles is refused before the kernel starts."""
    if not (deviation > 0.0 and math.isfinite(deviation) and angle > 0.0):
        raise ValueError("deviation and angle: positive numbers")
    need = triangles_needed(part, deviation)
    if need > most:
        raise ValueError(f"{part.name}: a deviation of {deviation:.3g} mm takes about {need:.1g} triangles "
                         f"(most: {most:.1g})")
    K, wish, best, stuck = occ(), float(deviation), math.inf, 0
    for _ in range(rounds):
        # a copy: triangles would stay attached to the kernel's faces and show up in files that are written later
        copy = K.BRepBuilderAPI_Copy(part.shape, True, False).Shape()
        K.BRepMesh_IncrementalMesh(copy, wish, False, float(angle), False)
        X, T, F, off = _gather(part, copy)
        stuck = stuck + 1 if off > 0.95 * best else 0
        best = min(best, off)
        if off <= deviation:
            return CadTriangles(X, T, F, float(deviation), off)
        finer = max(0.1, min(0.6, 0.7 * deviation / off))
        # a surface that no number of triangles comes close to
        if stuck > 1 or len(T) / finer > max(50.0 * need, 1e6):
            break
        wish *= finer
    raise NotClose(f"{part.name}: triangles stay {best:.3g} mm from the faces, {deviation:.3g} mm were asked for")


def _gather(part: CadPart, copy: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    K = occ()
    X, T, F, off, count = [], [], [], 0.0, 0
    walk = K.TopExp_Explorer(copy, K.TopAbs_ShapeEnum.TopAbs_FACE)
    seen: list[Any] = []
    while walk.More():
        raw = walk.Current()
        walk.Next()
        if any(raw.IsSame(s) for s in seen if hash(s) == hash(raw)):
            continue
        k = len(seen)
        seen.append(raw)
        f = K.as_face(raw)
        at = K.TopLoc_Location()
        mesh = K.BRep_Tool.Triangulation_s(f, at)
        if mesh is None or mesh.NbTriangles() == 0:
            raise NotClose(f"{part.name}: the kernel made no triangles on face {k} ({part.faces[k].kind})")
        M = at.Transformation()
        P = np.array([_xyz(mesh.Node(i).Transformed(M)) for i in range(1, mesh.NbNodes() + 1)])
        C = np.array([mesh.Triangle(i).Get() for i in range(1, mesh.NbTriangles() + 1)], np.int64) - 1
        if part.faces[k].sense < 0:
            C = C[:, ::-1]
        uv = None if part.faces[k].kind in ANALYTIC else \
            np.array([[q.X(), q.Y()] for q in (mesh.UVNode(i) for i in range(1, mesh.NbNodes() + 1))])
        off = max(off, _deviation(part, k, P, C, uv))
        X.append(P)
        T.append(C + count)
        F.append(np.full(len(C), k))
        count += len(P)
    if len(seen) != len(part.faces):
        raise RuntimeError(f"{part.name}: the copy has other faces than the part")
    points, cells = _joined(np.concatenate(X), np.concatenate(T), max([1e-7] + [e.tolerance for e in part.edges]))
    good = (cells[:, 0] != cells[:, 1]) & (cells[:, 1] != cells[:, 2]) & (cells[:, 2] != cells[:, 0])
    return points, cells[good], np.concatenate(F)[good], off


def _deviation(part: CadPart, face: int, P: np.ndarray, C: np.ndarray, uv: np.ndarray | None) -> float:
    """Largest distance between the triangles of a face and its surface."""
    Q = np.einsum("ki,tix->tkx", _LATTICE, P[C]).reshape(-1, 3)
    f = part.faces[face]
    if uv is None:
        return float(np.linalg.norm(_analytic(f.form, f.sense, bool(f.inside), Q).point - Q, axis=1).max())
    K = occ()
    s = K.BRepAdaptor_Surface(K.as_face(part.parts_of_shape["faces"][face]), True)
    W = np.einsum("ki,tix->tkx", _LATTICE, uv[C]).reshape(-1, 2)
    S = np.array([_xyz(s.Value(u, v)) for u, v in W.tolist()])
    return float(np.linalg.norm(S - Q, axis=1).max())                    # at equal parameters: at least the distance


def _joined(X: np.ndarray, T: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
    """One point where the faces brought several."""
    pairs = cKDTree(X).query_pairs(2.0 * tol, output_type="ndarray")
    first = np.arange(len(X))
    for _ in range(64):
        low = np.minimum(first[pairs[:, 0]], first[pairs[:, 1]]) if len(pairs) else np.empty(0, int)
        before = first.copy()
        if len(pairs):
            np.minimum.at(first, pairs[:, 0], low)
            np.minimum.at(first, pairs[:, 1], low)
        first = first[first]
        if (first == before).all():
            break
    keep, new = np.unique(first, return_inverse=True)
    return X[keep], new[T]


class PartShape(TriangleSurface):
    """A CAD part as a signed distance. ``deviation``: how far the triangles behind it are from the faces (mm); the
    distance is wrong by no more than that, within ``band`` of the surface."""

    def __init__(self, part: CadPart, deviation: float, cells: int = 64, band: float | None = None) -> None:
        t = triangles_of(part, deviation)
        if not part.closed or not t.closed:
            raise ValueError(f"{part.name} is not a closed solid")
        super().__init__(t.points, t.cells, band, cells)
        self.deviation = t.deviation


def as_shape(part: CadPart, deviation: float | None = None, cells: int = 64) -> PartShape:
    """``part`` for :mod:`toporlogy.geometry`; the default deviation is a thousandth of its largest side."""
    lo, hi = part.box
    return PartShape(part, float((hi - lo).max()) * 1e-3 if deviation is None else deviation, cells)
