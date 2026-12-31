"""Faces that come close to each other: thin places in the material, slots between walls, parts that nearly touch.

    for n in near_faces(part, within=5.0):
        print(n)                                        # 1.2 mm of material between the faces 4 and 9 at (10, 0, 3)
    near_faces(shaft, 0.5, housing)                     # between two parts

For every pair of faces whose boxes are nearer than ``within`` the kernel looks for the smallest distance, which is
exact for the shapes of the file and not one between triangles. Faces of one part that share an edge or a corner are at
0 there and are left out; what is thin beside a common edge is a wedge and has no smallest width.

Within one part ``inside`` tells whether the middle between the two points is in the material or on its surface (a
bridge between two holes, a wall) or in the empty space (a slot, a gap)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart
from toporlogy.cad.queries import at_face, inside_part

__all__ = ["NearFaces", "near_faces"]


@dataclass(frozen=True)
class NearFaces:
    """``faces``: of the part, or of the first and the second part; ``points``: the two nearest places (2, 3);
    ``inside``: None between two parts."""

    faces: tuple[int, int]
    distance: float
    points: np.ndarray
    inside: bool | None

    def __str__(self) -> str:
        at = ", ".join(f"{v:.4g}" for v in self.points.mean(axis=0))
        what = {True: "of material ", False: "of empty space ", None: ""}[self.inside]
        return f"{self.distance:.4g} mm {what}between the faces {self.faces[0]} and {self.faces[1]} at ({at})"


def _boxes(part: CadPart, K: Any) -> np.ndarray:
    """(faces, 2, 3) corners of boxes about the faces."""
    out = np.empty((len(part.faces), 2, 3))
    for i, f in enumerate(part.parts_of_shape["faces"]):
        b = K.Bnd_Box()
        K.BRepBndLib.AddOptimal_s(f, b, False, False)
        lo, hi = b.CornerMin(), b.CornerMax()
        out[i] = [[lo.X(), lo.Y(), lo.Z()], [hi.X(), hi.Y(), hi.Z()]]
    return out


def near_faces(part: CadPart, within: float, other: CadPart | None = None) -> tuple[NearFaces, ...]:
    """Pairs of faces nearer than ``within``, the nearest first."""
    if not within > 0.0:
        raise ValueError("a distance above 0")
    K, second = occ(), other or part
    A = _boxes(part, K)
    B = A if other is None else _boxes(other, K)
    apart = np.maximum(np.maximum(A[:, None, 0] - B[None, :, 1], B[None, :, 0] - A[:, None, 1]), 0.0)
    close = np.linalg.norm(apart, axis=2) <= within
    if other is None:
        close &= np.triu(np.ones_like(close), 1).astype(bool)
        corners = [{v for e in part.face_edges[f.id] for v in (part.edges[e].start, part.edges[e].end) if v is not None}
                   for f in part.faces]
        for i, j in zip(*np.nonzero(close), strict=True):
            if set(part.face_edges[i]) & set(part.face_edges[j]) or corners[i] & corners[j]:
                close[i, j] = False
    tol = 1e-7 * float(np.linalg.norm(part.box[1] - part.box[0]))
    one, two = part.parts_of_shape["faces"], second.parts_of_shape["faces"]
    found: list[tuple[int, int, float, np.ndarray]] = []
    for i, j in zip(*np.nonzero(close), strict=True):
        ex = K.BRepExtrema_DistShapeShape(one[i], two[j])
        if not ex.IsDone() or ex.NbSolution() < 1:
            raise RuntimeError(f"{part.name}: the kernel found no distance of the faces {i} and {j}")
        d = float(ex.Value())
        if d <= within and (other is not None or d > tol):
            p, q = ex.PointOnShape1(1), ex.PointOnShape2(1)
            found.append((int(i), int(j), d, np.array([[p.X(), p.Y(), p.Z()], [q.X(), q.Y(), q.Z()]])))
    found.sort(key=lambda x: x[2])
    if other is not None or not part.solids or not found:
        return tuple(NearFaces((i, j), d, P, None) for i, j, d, P in found)
    side = inside_part(part, np.array([P.mean(axis=0) for *_, P in found]))
    out = []
    for (i, j, d, P), s in zip(found, side, strict=True):
        away = [float(at_face(part, f, P[k][None]).normal[0] @ (P[1 - k] - P[k])) / d for k, f in ((0, i), (1, j))]
        way = max(away, key=abs)
        out.append(NearFaces((i, j), d, P, way < 0 if abs(way) > 0.1 else bool(s >= 0)))
    return tuple(out)
