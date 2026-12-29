"""A mesh of a CAD part: cells where its geometry needs them, and its faces with their names on it.

    plan = size_plan(find_features(part), size=8.0, cells=3, through=2)
    pm = mesh_part(part, 8.0, plan=plan)
    pm.mesh.facet_sets["seat"], pm.mesh.facet_sets["face 7"]       # by name, and by the number in the part

**The plan** says for faces how large cells may be at them, and why: ``cells`` for a quarter of a circle at holes and
roundings, ``through`` layers through a thin wall, a share of the width of a groove or a pocket, and the same for narrow
places between two faces (a bridge between holes, a hole near an edge). It is a table, so that nobody has to guess where
a million cells come from. Away from the faces the size grows with ``growth``.

**Layers.** A size is a wish; whether two cells lie one behind the other in a wall depends on the mesh program.
:func:`layers_through` counts them: the least number of edges of cells on a way from one face to the other.
:func:`mesh_with_layers` counts after meshing, cuts edges in two where there are too few, and says in the end what there
is.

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

from toporlogy.cad.features import PartFeatures, find_features
from toporlogy.cad.files import write_cad
from toporlogy.cad.model import CadPart
from toporlogy.cad.nearness import NearFaces, near_faces
from toporlogy.cad.queries import at_face
from toporlogy.cad.walls import Wall
from toporlogy.cad.walls import walls as walls_of
from toporlogy.fem.mesh.cad import CadSolid, FailedAt, cad_mesh
from toporlogy.fem.mesh.cells import CELL_EDGES
from toporlogy.fem.mesh.locate import inverse_map, locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.mesh_report import QualityReport, mesh_report
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.splitting import split_edges

__all__ = ["Layers", "PartMesh", "SizeRule", "field_at", "layers_through", "mesh_part", "mesh_with_layers", "report_of",
           "size_plan", "weights_at"]


@dataclass(frozen=True, eq=False)
class SizeRule:
    """Cells of at most ``size`` (mm) at some faces, or at ``places`` (n, 3), and the reason."""

    faces: tuple[int, ...]
    size: float
    why: str
    places: np.ndarray | None = None

    def __str__(self) -> str:
        if not self.faces:
            return self.why
        at = "at" if self.places is None else f"at {len(self.places)} places between"
        return f"{self.size:.4g} mm {at} faces {' '.join(map(str, self.faces))}: {self.why}"


@dataclass(frozen=True)
class Layers:
    """Cells through the material between two groups of ``faces``, ``width`` apart: ``least`` of them were counted
    where ``asked`` were wanted; ``places`` (n, 3) where there are fewer."""

    faces: tuple[tuple[int, ...], tuple[int, ...]]
    width: float
    asked: int
    least: int
    places: np.ndarray

    def __str__(self) -> str:
        a, b = (" ".join(map(str, f)) for f in self.faces)
        few = f", fewer than {self.asked} at {len(self.places)} places" if len(self.places) else ""
        return f"{self.least} layers through {self.width:.4g} mm between faces {a} and {b}{few}"


@dataclass(frozen=True, eq=False)
class PartMesh:
    """``mesh``: its facet sets carry "face 0", "face 1", … and the names of the part's faces; its regions are the
    solids. ``plan``: the sizes that were asked for; ``program``: what made it; ``layers``: what
    :func:`mesh_with_layers` counted."""

    part: CadPart
    mesh: Mesh
    plan: tuple[SizeRule, ...]
    program: str
    layers: tuple[Layers, ...] = ()

    def facets(self, face: int | str) -> np.ndarray:
        """(cell, facet) pairs of a face of the part, by its number or its name."""
        return np.asarray(self.mesh.facet_sets[f"face {self.part.face(face).id}"])


def size_plan(found: PartFeatures, size: float, cells: int = 3, through: int = 2, smallest: float | None = None,
              walls: Sequence[Wall] = (), near: Sequence[NearFaces] = ()) -> tuple[SizeRule, ...]:
    """Sizes at the faces of a part below the general ``size``. ``walls``: those of the part
    (:func:`toporlogy.cad.walls.walls`); the thin ones get ``through`` layers. ``near``: faces that come close to each
    other (:func:`toporlogy.cad.nearness.near_faces`); the narrow places in the material get the same number of layers.
    ``smallest``: no size below it (a hundredth of ``size`` when nothing is given), and the rule says so."""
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
        both = sorted({*w.faces[0], *w.faces[1]})
        if w.thin and w.exact:
            rule(both, w.thickness / through, f"wall {w.thickness:.4g} thick, {through} layers")
        elif not w.exact and w.low / through < size:                               # thin here and thick there: by place
            t = np.linalg.norm(w.ways, axis=1)
            step = np.floor(np.log(np.maximum(t / through, least) / least) / math.log(1.3)).astype(int)
            for k in np.unique(step[t / through < size]).tolist():
                on = step == k
                out.append(SizeRule(tuple(both), float(max(t[on].min() / through, least)),
                                    f"{t[on].min():.4g} to {t[on].max():.4g} mm thick, {through} layers",
                                    np.concatenate([w.places[on], (w.places + 0.5 * w.ways)[on]])))
    known = {frozenset((a, b)) for w in walls if w.thin for a in w.faces[0] for b in w.faces[1]}
    for n in near:
        if n.inside and frozenset(n.faces) not in known and n.distance / through < size:
            h = max(n.distance / through, least)
            out.append(SizeRule(n.faces, h, f"{n.distance:.4g} mm between them, {through} layers", n.points))
    return tuple(sorted(out, key=lambda q: q.size))


def mesh_part(part: CadPart, size: float, element: str = "T10", plan: Sequence[SizeRule] = (), growth: float = 0.3,
              arc: float | None = 30.0, most: float = 200_000, wait: float = 900.0,
              around: Sequence[tuple[np.ndarray, float]] = (), again: int = 5) -> PartMesh:
    """Tetrahedra of a part with one or more solids, made by gmsh from the exact shape. ``around``: places (n, 3) and
    the size there.

    **Where it fails.** Two faces that meet at a small angle, or lie closer to each other than the bow of an edge,
    cross in their facets, a small face can come out with another area, and a curved cell inside out. The mesh program
    is then asked again with smaller cells at that place or face, up to ``again`` times; ``plan`` of the answer holds
    these sizes, too."""
    near: dict[tuple[int, ...], float] = {}
    around = list(around)
    for q in plan:
        if q.places is not None:
            around.append((q.places, q.size))
            continue
        key = tuple(f + 1 for f in q.faces)
        near[key] = min(q.size, near.get(key, math.inf))
    finer: list[SizeRule] = []
    with tempfile.TemporaryDirectory() as d:
        f = write_cad(replace(part, name="part"), Path(d) / "part.brep")
        while True:
            own = {tuple(i + 1 for i in q.faces): q.size for q in finer if q.places is None}
            try:
                mesh, solid = cad_mesh(f, size, element, near={**near, **own} or None, growth=growth, arc=arc,
                                       most=most, wait=wait, areas=[q.area for q in part.faces], around=[
                                           *around, *((q.places, q.size) for q in finer if q.places is not None)])
                break
            except FailedAt as e:
                if len(finer) >= again:
                    raise
                finer.append(_finer(part, e, size, near, finer))
    _same_faces(part, solid)
    sets = {f"face {int(k[4:]) - 1}": v for k, v in mesh.facet_sets.items() if k[:4] == "face" and k[4:].isdigit()}
    named: dict[str, list[np.ndarray]] = {}
    for face in part.faces:
        if face.name is not None and f"face {face.id}" in sets:
            named.setdefault(face.name, []).append(sets[f"face {face.id}"])
    whole = replace(mesh, facet_sets={**sets, **{k: np.concatenate(v) for k, v in named.items()}})
    return PartMesh(part, whole, (*plan, *finer), solid.by)


def _finer(part: CadPart, e: FailedAt, size: float, near: dict[tuple[int, ...], float], finer: Sequence[SizeRule]
           ) -> SizeRule:
    """The size for another try where the mesh program failed: a quarter of what it was there."""
    if e.face is not None:
        face = part.faces[e.face - 1]
        before = [q.size for q in finer if q.places is None and face.id in q.faces]
        before += [h for k, h in near.items() if e.face in k]
        h = 0.25 * min([size, 2.0 * math.sqrt(face.area), *before])
        return SizeRule((face.id,), h, "the mesh came out with another area")
    here = np.asarray(e.place)
    before = [q.size for q in finer if q.places is not None and np.linalg.norm(q.places[0] - here) < 4.0 * q.size]
    return SizeRule((), 0.25 * min([size, *before]), f"{0.25 * min([size, *before]):.4g} mm at ({here[0]:.5g}, "
                    f"{here[1]:.5g}, {here[2]:.5g}), where larger ones failed", here[None])


def _same_faces(part: CadPart, solid: CadSolid) -> None:
    if len(solid.faces) != len(part.faces):
        raise RuntimeError(f"{part.name} has {len(part.faces)} faces, and the mesh program sees {len(solid.faces)}")
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    for a, b in zip(solid.faces, part.faces, strict=True):
        off, far = abs(a.area - b.area) / max(a.area, b.area), math.dist(a.centre, b.centre) / size
        if far > 1e-2 or off > 0.1 or (off > 1e-2 and far > 1e-3):   # its areas of cut splines can be off by a per cent
            raise RuntimeError(f"{part.name}: the mesh program counts the faces in another order (face {b.id})")


def layers_through(pm: PartMesh, a: Sequence[int], b: Sequence[int], asked: int = 2, width: float = math.nan) -> Layers:
    """The cells between two groups of faces: from every corner of a cell on one of them the least number of edges to
    the other, counted up to ``asked``. Faces with a common edge have none there and are an error."""
    ways = _short_ways(pm, a, b, asked)
    places = [0.5 * (pm.mesh.points[e[:, 0]] + pm.mesh.points[e[:, 1]]) for _, e in ways]
    return Layers((tuple(a), tuple(b)), float(width), asked, min((k for k, _ in ways), default=asked),
                  np.concatenate(places) if places else np.zeros((0, 3)))


def _short_ways(pm: PartMesh, a: Sequence[int], b: Sequence[int], asked: int) -> list[tuple[int, np.ndarray]]:
    """Ways from one group of faces to the other over fewer than ``asked`` edges: for every length that occurs the
    longest edges on these ways, one on each."""
    m = pm.mesh
    pairs = np.unique(np.sort(m.cells[:, np.array(CELL_EDGES[m.ref.cell])].reshape(-1, 2), axis=1), axis=0)
    G = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), (m.n_nodes, m.n_nodes)).tocsr()
    G = G + G.T

    def far(faces: Sequence[int]) -> np.ndarray:
        """Edges to the faces, ``asked`` for that many and more."""
        d = np.full(m.n_nodes, asked)
        on = np.zeros(m.n_nodes)
        for f in faces:
            q = m.facet_sets.get(f"face {f}")
            if q is not None:
                on[m.facet_nodes(q)[:, :3 if m.ref.cell == "tet" else 4]] = 1.0
        for k in range(asked):
            d[(on > 0) & (d == asked)] = k
            on = (G @ on > 0).astype(float)
        return d
    A, B = far(a), far(b)
    if ((A == 0) & (B == 0)).any():
        raise ValueError(f"the faces {tuple(a)} and {tuple(b)} have a common edge")
    out = []
    way = np.concatenate([pairs, pairs[:, ::-1]])
    whole = A[way[:, 0]] + 1 + B[way[:, 1]]
    ahead = A[way[:, 1]] == A[way[:, 0]] + 1
    for k in range(1, asked):
        on = way[(whole == k) & (ahead | (k == 1))]
        if not len(on):
            continue
        L = np.linalg.norm(m.points[on[:, 0]] - m.points[on[:, 1]], axis=1)
        level = A[on[:, 0]]
        best = max(range(k), key=lambda q: float(L[level == q].mean()) if (level == q).any() else -1.0)
        out.append((k, np.unique(np.sort(on[level == best], axis=1), axis=0)))
    return out


def mesh_with_layers(part: CadPart, size: float, through: int = 2, cells: int = 3, element: str = "T10",
                     smallest: float | None = None, growth: float = 0.3, arc: float | None = 30.0,
                     most: float = 200_000, wait: float = 900.0) -> PartMesh:
    """:func:`mesh_part` with the plan of the part's own features, walls and narrow places. Where fewer than ``through``
    cells lie between two faces the edges that go through are cut in two until there are as many. ``layers`` of the
    answer says what was counted afterwards, and ``plan`` how many edges were cut; places thinner than ``through`` times
    ``smallest`` are left to that size."""
    least = size / 100.0 if smallest is None else float(smallest)
    found, thick = find_features(part), [w for w in walls_of(part) if w.sheets[0] != w.sheets[1]]
    near = near_faces(part, through * size)
    plan = size_plan(found, size, cells, through, least, thick, near)
    asked: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    for w in thick:
        t = w.thickness if w.exact else w.low
        if t < through * size:
            asked[w.faces] = t
    done = {frozenset((a, b)) for f in asked for a in f[0] for b in f[1]}
    asked |= {((n.faces[0],), (n.faces[1],)): n.distance for n in near if n.inside and frozenset(n.faces) not in done}
    neighbours = [{*part.neighbours(f.id), f.id} for f in part.faces]
    pairs = {(a, b): t for (a, b), t in asked.items() if t >= through * least and
             not any(q in neighbours[p] for p in a for q in b)}
    pm = mesh_part(part, size, element, plan, growth, arc, most, wait)
    cut = 0
    for _ in range(4 * through):
        few = [e for a, b in pairs for _, e in _short_ways(pm, a, b, through)[:1]]
        if not few:
            break
        edges = np.unique(np.concatenate(few), axis=0)
        cut += len(edges)
        pm = replace(pm, mesh=split_edges(pm.mesh, edges))
    if cut:
        pm = replace(pm, plan=(*plan, SizeRule((), 0.0, f"{cut} edges cut in two for {through} layers",
                                               np.zeros((0, 3)))))
    return replace(pm, layers=tuple(layers_through(pm, a, b, through, t) for (a, b), t in pairs.items()))


def report_of(pm: PartMesh) -> QualityReport:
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
