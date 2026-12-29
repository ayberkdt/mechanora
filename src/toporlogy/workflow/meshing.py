"""A mesh of a CAD part: cells where its geometry needs them, and its faces with their names on it.

    plan = size_plan(find_features(part), size=8.0, cells=3, through=2)
    pm = mesh_part(part, 8.0, plan=plan)
    pm.mesh.facet_sets["seat"], pm.mesh.facet_sets["face 7"]       # by name, and by the number in the part

**The plan** says for faces how large cells may be at them, and why: ``cells`` for a quarter of a circle at holes and
roundings, ``through`` layers through a thin wall, a share of the width of a groove or a pocket. It is a table, so that
nobody has to guess where a million cells come from. Away from the faces the size grows with ``growth``.

Numbers: "face 7" is face 7 of :class:`~toporlogy.cad.model.CadPart`. That the mesh program counts in the same order is
checked for every face by its area and its centre, for every mesh."""
from __future__ import annotations

import math
import tempfile
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

from toporlogy.cad.features import PartFeatures
from toporlogy.cad.files import write_cad
from toporlogy.cad.model import CadPart
from toporlogy.cad.queries import at_face
from toporlogy.cad.walls import Wall
from toporlogy.fem.mesh.cad import CadSolid, cad_mesh
from toporlogy.fem.mesh.locate import inverse_map, locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.mesh_report import MeshReport, mesh_report
from toporlogy.fem.mesh.reference import get

__all__ = ["PartMesh", "SizeRule", "field_at", "mesh_part", "report_of", "size_plan", "weights_at"]


@dataclass(frozen=True)
class SizeRule:
    """Cells of at most ``size`` (mm) at some faces, and the reason."""

    faces: tuple[int, ...]
    size: float
    why: str

    def __str__(self) -> str:
        return f"{self.size:.4g} mm at faces {' '.join(map(str, self.faces))}: {self.why}"


@dataclass(frozen=True, eq=False)
class PartMesh:
    """``mesh``: its facet sets carry "face 0", "face 1", … and the names of the part's faces; its regions are the
    solids. ``plan``: the sizes that were asked for; ``program``: what made it."""

    part: CadPart
    mesh: Mesh
    plan: tuple[SizeRule, ...]
    program: str

    def facets(self, face: int | str) -> np.ndarray:
        """(cell, facet) pairs of a face of the part, by its number or its name."""
        return np.asarray(self.mesh.facet_sets[f"face {self.part.face(face).id}"])


def size_plan(found: PartFeatures, size: float, cells: int = 3, through: int = 2, smallest: float | None = None,
              walls: Sequence[Wall] = ()) -> tuple[SizeRule, ...]:
    """Sizes at the faces of a part below the general ``size``. ``walls``: those of the part
    (:func:`toporlogy.cad.walls.walls`); the thin ones get ``through`` layers. ``smallest``: no size below it (a
    hundredth of ``size`` when nothing is given), and the rule says so."""
    least = size / 100.0 if smallest is None else float(smallest)
    out: list[SizeRule] = []

    def rule(faces: Sequence[int], h: float, why: str) -> None:
        if h < size:
            out.append(SizeRule(tuple(faces), max(h, least), why + (f"; {h:.3g} was cut off at {least:.3g}"
                                                                    if h < least else "")))
    for f in found.items:
        r = f.measures.get("radius", f.measures.get("diameter", 0.0) / 2) if f.kind != "cavity" else 0.0
        if r > 0.0 and f.kind not in ("shaft", "disc", "flange", "hollow section"):
            rule(f.faces, 0.5 * math.pi * r / cells, f"{f.kind} of radius {r:.4g}, {cells} cells for a quarter of it")
        elif f.kind in ("groove", "slot", "pocket", "window", "notch"):
            rule(f.faces, f.measures["width"] / (through + 1), f"{f.kind} {f.measures['width']:.4g} wide")
        elif f.kind == "rib":
            t = f.measures["thickness"]
            rule(f.faces, t / through, f"rib {t:.4g} thick, {through} layers")
    for w in walls:
        if w.thin:
            t = w.thickness if w.exact else w.low
            rule(sorted({*w.faces[0], *w.faces[1]}), t / through, f"wall {t:.4g} thick, {through} layers")
    return tuple(sorted(out, key=lambda q: q.size))


def mesh_part(part: CadPart, size: float, element: str = "T10", plan: Sequence[SizeRule] = (), growth: float = 0.3,
              arc: float | None = 30.0, most: float = 200_000, wait: float = 900.0,
              around: Sequence[tuple[np.ndarray, float]] = ()) -> PartMesh:
    """Tetrahedra of a part with one or more solids, made by gmsh from the exact shape. ``around``: places (n, 3) and
    the size there."""
    near: dict[tuple[int, ...], float] = {}
    for q in plan:
        key = tuple(f + 1 for f in q.faces)
        near[key] = min(q.size, near.get(key, math.inf))
    with tempfile.TemporaryDirectory() as d:
        f = write_cad(replace(part, name="part"), Path(d) / "part.brep")
        mesh, solid = cad_mesh(f, size, element, near=near or None, growth=growth, arc=arc, most=most, wait=wait,
                               around=around)
    _same_faces(part, solid)
    sets = {f"face {int(k[4:]) - 1}": v for k, v in mesh.facet_sets.items() if k[:4] == "face" and k[4:].isdigit()}
    named: dict[str, list[np.ndarray]] = {}
    for face in part.faces:
        if face.name is not None and f"face {face.id}" in sets:
            named.setdefault(face.name, []).append(sets[f"face {face.id}"])
    whole = replace(mesh, facet_sets={**sets, **{k: np.concatenate(v) for k, v in named.items()}})
    return PartMesh(part, whole, tuple(plan), solid.by)


def _same_faces(part: CadPart, solid: CadSolid) -> None:
    if len(solid.faces) != len(part.faces):
        raise RuntimeError(f"{part.name} has {len(part.faces)} faces, and the mesh program sees {len(solid.faces)}")
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    for a, b in zip(solid.faces, part.faces, strict=True):
        if abs(a.area - b.area) > 1e-2 * max(a.area, b.area) or math.dist(a.centre, b.centre) > 1e-2 * size:
            raise RuntimeError(f"{part.name}: the mesh program counts the faces in another order (face {b.id})")


def report_of(pm: PartMesh) -> MeshReport:
    """:func:`~toporlogy.fem.mesh.mesh_report.mesh_report` with the distance of every facet from its own face of the
    part and the angle between the two normals."""
    def true(face: int) -> Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]]:
        def at(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            q = at_face(pm.part, face, X)
            return np.linalg.norm(X - q.point, axis=1), q.normal
        return at
    return mesh_report(pm.mesh, {f"face {f.id}": true(f.id) for f in pm.part.faces if f"face {f.id}" in
                                 pm.mesh.facet_sets})


def field_at(mesh: Mesh, nodal: np.ndarray, points: np.ndarray, slack: float = 0.05) -> np.ndarray:
    """A field at points, which may lie a hair beside the mesh (next to a curved face): then it is continued from the
    nearest cell, by no more than ``slack`` in the coordinates of that cell; NaN farther away."""
    F, (W, there) = np.asarray(nodal, float), weights_at(mesh, points, slack)
    out = np.asarray(W @ F.reshape(len(F), -1)).reshape(len(there), *F.shape[1:])
    out[~there] = np.nan
    return out


def weights_at(mesh: Mesh, points: np.ndarray, slack: float = 0.05) -> tuple[sp.csr_matrix, np.ndarray]:
    """(points, nodes) shape functions of :func:`field_at`, and which points have some. The transpose puts forces at
    the points on the nodes with the same work."""
    P, ref = np.asarray(points, float), get(mesh.element)
    loc = locate(mesh, P)
    cell, xi = loc.cell.copy(), loc.xi.copy()
    lost = np.flatnonzero(cell < 0)
    if len(lost):
        X = mesh.cell_points()
        _, near = cKDTree(X.mean(axis=1)).query(P[lost], k=min(12, mesh.n_cells))
        for i, cells in zip(lost, np.asarray(near).reshape(len(lost), -1), strict=True):
            at, ok = inverse_map(ref, X[cells], np.repeat(P[i][None], len(cells), axis=0))
            off = np.where(ok, np.maximum(-at.min(axis=1), at.sum(axis=1) - 1.0) if ref.kind != "Q" else
                           np.abs(at).max(axis=1) - 1.0, np.inf)
            k = int(np.argmin(off))
            if off[k] <= slack:
                cell[i], xi[i] = cells[k], at[k]
    there = np.flatnonzero(cell >= 0)
    N = ref.shape(xi[there]) if len(there) else np.empty((0, ref.n_nodes))
    row = np.repeat(there, ref.n_nodes)
    return sp.csr_matrix((N.ravel(), (row, mesh.cells[cell[there]].ravel())), shape=(len(P), mesh.n_nodes)), cell >= 0
