"""A thin part as a shell: its middle surface, a mesh of quadrilaterals on it, and a section for every element.

    s = shell_of(part, Elastic(E=70e3, nu=0.33, rho=2.7e-9), size=5.0)
    s.fix("root")                                              # a face of the solid, by its name or its number
    s.push("tip", (0, 0, -100.0))
    s.press("skin", 0.01)
    s.solve().values("displacement")

The middle surface comes from :func:`toporlogy.cad.middle.middle_of`, its mesh from gmsh, the elements are those of
:class:`~toporlogy.fem.laminated_shell.LaminatedShell` with the exact normals of the walls as directors. Thickness and
offset are taken from the two sides of the wall at the middle of every element.

**Joints.** Where walls meet, their middles meet inside of the solid: a web of a shell is longer than the web itself by
half the thickness of the plate that it stands on, and round inner corners are missing. So the shell bends more there
than the part: up to some distance from the joint a wall does not bend (:func:`joint_zone`), and the elements there are
made stiffer by their share of it, whatever their size. And it has other material along the joint, the strip of the web
inside of the plate twice and the round corners not at all: the elements of the web lose the mass of that strip and the
force along it, and get those of the corners.

**Faces of the solid** keep their names. A face across the wall, such as the end of a plate, is an edge of the sheet
(:meth:`ShellOfPart.nodes_on`); a face of the wall itself is a side of its elements (:meth:`ShellOfPart.sides`)."""
from __future__ import annotations

import tempfile
from collections.abc import Sequence
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad.files import write_cad
from toporlogy.cad.kernel import occ
from toporlogy.cad.middle import MiddleSurface, middle_of
from toporlogy.cad.model import CadPart
from toporlogy.cad.queries import at_face
from toporlogy.cad.walls import ways_through
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.cad import cad_sheet
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.shell import ShellMesh, boundary_edges
from toporlogy.fem.structure import ShellStructure, StaticSolution, static_solution

__all__ = ["ShellOfPart", "joint_zone", "shell_of"]


@dataclass(eq=False)
class ShellOfPart:
    """``middle``; ``mesh``; ``face_of`` (ne,): the face of the sheet under each element; ``thickness`` and ``offset``
    (ne,); ``stretch`` (ne,): the area of the wall's middle over that of the sheet, which the mass takes into account;
    ``normal`` (ne, 3) at the middles, on the side that is above; ``less`` (ne, 2) and ``ways`` (ne, 2, 3): shares of
    an element that are in another wall already, below zero for round corners, along two joints at most. Loads and
    supports are added one by one."""

    middle: MiddleSurface
    material: Elastic
    mesh: ShellMesh
    face_of: np.ndarray
    thickness: np.ndarray
    offset: np.ndarray
    stretch: np.ndarray
    normal: np.ndarray
    directors: np.ndarray
    rigid: np.ndarray
    less: np.ndarray
    ways: np.ndarray
    fixed: set[int] = field(default_factory=set)
    cases: dict[str, np.ndarray] = field(default_factory=dict)

    @cached_property
    def shell(self) -> LaminatedShell:
        """The elements, without supports: they are added by :meth:`structure`."""
        return self._elements(())

    def _elements(self, fixed: Sequence[int]) -> LaminatedShell:
        m = self.material
        nu, E = m.nu, m.E
        X, F = self.mesh.nodes, self.mesh.facets                                    # any axis does for one material
        axis = np.where(self.less[:, :1] != 0.0, self.ways[:, 0], X[F[:, 1]] - X[F[:, 0]])
        turn = np.einsum("ei,ei->e", np.cross(self.ways[:, 0], self.ways[:, 1]), self.normal)
        angle = np.degrees(np.arctan2(turn, np.einsum("ei,ei->e", self.ways[:, 0], self.ways[:, 1])))
        key = np.round(np.column_stack([np.stack([self.thickness, self.offset, self.stretch * self.thickness,
                                                  self.rigid * self.thickness], axis=1) / float(self.thickness.max()),
                                        self.less, angle]), 9)
        _, first, of = np.unique(key, axis=0, return_index=True, return_inverse=True)
        sections = [LaminateSection.isotropic(
            E, nu, float(self.thickness[i]), rho=None if m.rho is None else m.rho * float(self.stretch[i]),
            offset=float(self.offset[i]), rigid=float(self.rigid[i]),
            less=tuple((float(s), a) for s, a in zip(self.less[i], (0.0, float(angle[i])), strict=True) if s))
            for i in first]
        return LaminatedShell(self.mesh, sections, fixed, of.reshape(-1), axis=axis, directors=self.directors)

    @cached_property
    def beside_joints(self) -> np.ndarray:
        """(ne,) half the thickness of another wall that meets the element's at an angle, over the way across the
        element: a strip of this share of it lies in the joint."""
        X, F = self.mesh.nodes, self.mesh.facets
        out = np.zeros(len(F))
        area = 0.5 * np.linalg.norm(np.cross(X[F[:, 2]] - X[F[:, 0]], X[F[:, 3]] - X[F[:, 1]]), axis=1)
        for e, cells in _shared_edges(F):
            turn = np.linalg.norm(np.cross(self.normal[cells][:, None], self.normal[cells][None]), axis=-1)
            for k, i in enumerate(cells):
                across = np.flatnonzero(turn[k] >= 0.17)
                if len(across):
                    high = area[i] / float(np.linalg.norm(X[e[1]] - X[e[0]]))
                    out[i] += 0.5 * float(self.thickness[cells[across]].max()) / high
        return out

    # ------------------------------------------------------------------------------------------ places
    @cached_property
    def _free_edges(self) -> np.ndarray:
        F = self.mesh.facets
        e = np.sort(np.concatenate([F[:, [i, (i + 1) % 4]] for i in range(4)]), axis=1)
        u, n = np.unique(e, axis=0, return_counts=True)
        return np.asarray(u[n == 1])

    @cached_property
    def _joint_edges(self) -> np.ndarray:
        """Edges of the mesh between different faces of the sheet, and free ones."""
        F = self.mesh.facets
        e = np.sort(np.concatenate([F[:, [i, (i + 1) % 4]] for i in range(4)]), axis=1)
        f = np.tile(self.face_of, 4)
        u, i, n = np.unique(e, axis=0, return_inverse=True, return_counts=True)
        i = i.reshape(-1)
        lo, hi = np.full(len(u), len(self.mesh.facets)), np.full(len(u), -1)
        np.minimum.at(lo, i, f)
        np.maximum.at(hi, i, f)
        return np.asarray(u[(n != 2) | (lo != hi)])

    def nodes_on(self, face: int | str) -> np.ndarray:
        """Nodes of the sheet's edges that lie on a face of the solid."""
        K, part = occ(), self.middle.part
        ids = [f.id for f in part.faces if f.name == face] if isinstance(face, str) else [int(face)]
        if not ids:
            raise ValueError(f"{part.name} has no face with the name {face!r}")
        N = np.unique(self._joint_edges)
        X = self.mesh.nodes[N]
        tol = 1e-6 * float(np.linalg.norm(part.box[1] - part.box[0]))
        hit = np.zeros(len(N), bool)
        for i in ids:
            f = part.parts_of_shape["faces"][i]
            ex = K.BRepExtrema_DistShapeShape()
            ex.LoadS2(f)
            for k in np.flatnonzero(~hit):
                ex.LoadS1(K.BRepBuilderAPI_MakeVertex(K.gp_Pnt(*X[k].tolist())).Vertex())
                if ex.Perform() and ex.Value() < tol:
                    hit[k] = True
        if not hit.any():
            raise ValueError(f"{part.name}: no edge of the middle surface lies on the face {face!r}; a face of a wall "
                             "itself is a side of its elements")
        return np.asarray(N[hit])

    @cached_property
    def _above_below(self) -> tuple[np.ndarray, np.ndarray]:
        """The faces of the solid on the two sides of each element, −1 where its wall runs through another one."""
        X, m = self.mesh.nodes[self.mesh.facets].mean(axis=1), self.middle
        out = []
        for side, way in ((0, 1.0), (1, -1.0)):
            f = ways_through(m.part, X, way * self.normal).face
            own = [np.array(m.walls[w].faces[side]) for w in m.wall_of]
            out.append(np.array([k if k in own[i] else -1 for k, i in zip(f, self.face_of, strict=True)]))
        return out[0], out[1]

    def sides(self, face: int | str) -> np.ndarray:
        """(ne,) +1 where the face of the solid is above the element, −1 where it is below, 0 elsewhere."""
        part = self.middle.part
        ids = [f.id for f in part.faces if f.name == face] if isinstance(face, str) else [int(face)]
        up, down = self._above_below
        out = np.isin(up, ids).astype(float) - np.isin(down, ids)
        if not out.any():
            raise ValueError(f"{part.name}: the face {face!r} is on no side of the shell")
        return np.asarray(out)

    def _across(self, face: int | str) -> bool:
        """The face lies across a wall, so that it is an edge of the sheet; otherwise it is a side of a wall."""
        part = self.middle.part
        ids = [f.id for f in part.faces if f.name == face] if isinstance(face, str) else [int(face)]
        return not np.isin(np.concatenate(self._above_below), ids).any()

    # ------------------------------------------------------------------------------------------ conditions
    def fix(self, *faces: int | str, components: Sequence[int] = (0, 1, 2, 3, 4, 5)) -> ShellOfPart:
        """Hold the edges on faces of the solid, or whole walls when the face is a side of one: 0 to 2 the
        displacements, 3 to 5 the rotations."""
        for f in faces:
            nodes = self.nodes_on(f) if self._across(f) else np.unique(self.mesh.facets[self.sides(f) != 0.0])
            self.fixed |= {int(6 * n + c) for n in nodes for c in components}
        return self

    def _add(self, case: str, f: np.ndarray) -> ShellOfPart:
        self.cases[case] = self.cases.get(case, np.zeros(6 * self.mesh.nn)) + f
        return self

    def push(self, face: int | str, force: Any, case: str = "load") -> ShellOfPart:
        """A total ``force`` (3,) spread evenly over the area of a face of the solid. Across a wall: over the length of
        the sheet's edge times the thickness there, at the middle of the wall. A side of a wall: over its elements."""
        if not self._across(face):
            on = self.sides(face) != 0.0
            return self._add(case, self.shell.surface_load(
                on[:, None] * np.asarray(force, float) / float(self.shell.area[on].sum())))
        e = boundary_edges(self.mesh, self.nodes_on(face))
        if not len(e):
            raise ValueError(f"no free edge of the shell on the face {face!r}")
        F, X, P = self.mesh.facets, self.mesh.nodes, np.asarray(force, float)
        on = {(int(min(a, b)), int(max(a, b))): k for k, q in enumerate(F) for a, b in zip(q, np.roll(q, -1),
                                                                                          strict=True)}
        cell = np.array([on[int(min(a, b)), int(max(a, b))] for a, b in e])
        w = np.linalg.norm(X[e[:, 1]] - X[e[:, 0]], axis=1) * self.thickness[cell]
        f = np.zeros((self.mesh.nn, 6))
        share = 0.5 * (w / w.sum())[:, None] * np.concatenate([np.tile(P, (len(e), 1)), np.cross(
            self.offset[cell][:, None] * self.normal[cell], P)], axis=1)
        for k in range(2):
            np.add.at(f, e[:, k], share)
        return self._add(case, f.reshape(-1))

    def press(self, face: int | str, pressure: float, case: str = "load") -> ShellOfPart:
        """A pressure on a face of the wall, into the material. It acts on the area of that face, which on a curved wall
        is not that of the sheet."""
        side, m = self.sides(face), self.middle
        X, ratio = self.mesh.nodes[self.mesh.facets].mean(axis=1), np.ones(self.mesh.ne)
        for f in np.unique(self.face_of[side != 0.0]):
            on = np.flatnonzero((self.face_of == f) & (side != 0.0))
            at = m.at(int(f), at_face(m.surface, int(f), X[on]).point)
            ratio[on] = np.where(side[on] > 0.0, at.sides[:, 0], at.sides[:, 1])
        q = -side * ratio * pressure * np.einsum("ei,ei->e", self.normal, self.shell.frames[:, 0, 2])
        return self._add(case, self.shell.pressure_load(q))

    def accelerate(self, a: Any, case: str = "load") -> ShellOfPart:
        """A field of force per mass, such as gravity (0, 0, −9810 mm/s²)."""
        return self._add(case, self.shell.acceleration_load(a))

    # ------------------------------------------------------------------------------------------ answers
    @property
    def structure(self) -> ShellStructure:
        return ShellStructure(self._elements(sorted(self.fixed)), loads=dict(self.cases) or None)

    def solve(self) -> StaticSolution:
        return static_solution(self.structure, "direct")                          # thin walls: iterations take too long

    def modes(self, k: int = 6) -> tuple[np.ndarray, np.ndarray]:
        """Frequencies in Hz and shapes (6 nn, k)."""
        w, phi = self._elements(sorted(self.fixed)).modes(k)
        return w / (2 * np.pi), phi

    @property
    def mass(self) -> float:
        return float(self.shell.mass)


def joint_zone(own: float, other: float, ends: bool, fillet: float = 0.0) -> float:
    """How far a wall of the thickness ``own`` does not bend, from the middle of the ``other`` wall that it meets.
    ``ends``: it ends at the other one, which goes on to both sides (a web on a plate); otherwise it goes through or
    around a corner. ``fillet``: radius of the round inner corner. Fitted to plane elasticity of corners and T joints
    with thickness ratios from 1/4 to 4 and radii up to three thicknesses (GP_G6b)."""
    r = other / own
    b, c = (0.708, 1.417) if ends else (1.307, 1.860)
    sharp = 0.5 * other * r * r / (r * r + b * r + c)
    if fillet <= 0.0:
        return sharp
    k, q, p = (0.70, 0.06, 0.10) if ends else (0.60, 0.158, 0.18)
    return sharp + k * r * r / (r * r + q) * (fillet / own) ** p * fillet


def _shared_edges(F: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    """The edges of two and more elements: their nodes and the elements."""
    e = np.sort(np.concatenate([F[:, [i, (i + 1) % 4]] for i in range(4)]), axis=1)
    cell = np.tile(np.arange(len(F)), 4)
    order = np.lexsort((e[:, 1], e[:, 0]))
    e, cell = e[order], cell[order]
    start = np.flatnonzero(np.r_[True, (e[1:] != e[:-1]).any(axis=1)])
    return [(e[a], cell[a:b]) for a, b in zip(start, np.r_[start[1:], len(e)], strict=True) if b - a > 1]


def _in_joints(m: MiddleSurface, X: np.ndarray, F: np.ndarray, face_of: np.ndarray, normal: np.ndarray, t: np.ndarray
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(ne,) share of each element that lies in the zone of a joint and does not bend; (ne, 2) shares that lie inside
    of another wall and have their material there, less what round corners add, and (ne, 2, 3) the ways of these joints.
    """
    zones: dict[int, list[tuple[int, int, float, float, float]]] = {}
    for e, c in _shared_edges(F):
        turn = np.linalg.norm(np.cross(normal[c][:, None], normal[c][None]), axis=-1)            # sines of the angles
        for k, i in enumerate(c):
            across = np.flatnonzero(turn[k] >= 0.17)                                             # one wall: 10 degrees
            if not len(across):
                continue
            other = c[across[np.argmax(t[c[across]])]]
            mine, its = m.wall_of[face_of[i]], m.wall_of[face_of[other]]
            radii = m.fillets.get((min(mine, its), max(mine, its)), ())
            ends = len(across) == len(c) - 1 and len(across) > 1
            zone = joint_zone(t[i], t[other], ends)
            if radii:                                                       # a web may have a fillet on one side only
                share = min(len(radii), 2) / 2 if ends else 1.0
                zone += (joint_zone(t[i], t[other], ends, max(radii)) - zone) * share
            sine = float(turn[k, across].max())
            # of two walls that cross the thinner one gives way; at a corner of two each has half of the round part
            through = len(across) > 1 and bool((turn[np.ix_(across, across)] + np.eye(len(across))).min() < 0.17)
            gives = through and (ends or (t[i], mine) < (t[other], its))
            half = 1.0 if gives and ends else 0.5 if gives or len(c) == 2 else 0.0
            strip = 0.5 * t[other] / sine
            more = (strip if gives else 0.0) - half * (1.0 - np.pi / 4.0) * sum(r * r for r in radii) / t[i]
            strip += max(radii, default=0.0)
            zones.setdefault(int(face_of[i]), []).append((int(e[0]), int(e[1]), zone * sine, strip, more / strip))
    out, less, ways = np.zeros(len(F)), np.zeros((len(F), 2)), np.zeros((len(F), 2, 3))
    ways[:] = np.array([1.0, 0.0, 0.0])
    mid = X[F].mean(axis=1)
    size = np.linalg.norm(X[F] - mid[:, None], axis=2).max(axis=1)
    for f, found in zones.items():
        on = np.flatnonzero(face_of == f)
        P, Q = X[[q[0] for q in found]], X[[q[1] for q in found]]
        reach, deep, twice = (np.array([q[k] for q in found]) for k in (2, 3, 4))
        way = Q - P
        long = np.linalg.norm(way, axis=1)
        way = way / long[:, None]
        # every line of joints counts once: the nearest of its edges, seen from the element
        d = mid[on][:, None] - P[None]
        along = np.clip(np.einsum("ejk,jk->ej", d, way), 0.0, long)
        away = np.linalg.norm(d - along[..., None] * way, axis=2)
        near = away < np.maximum(reach, np.where(twice != 0.0, deep, 0.0)) + size[on][:, None]
        for i in np.flatnonzero(near.any(axis=1)):
            taken: list[tuple[np.ndarray, np.ndarray]] = []
            slots: list[np.ndarray] = []
            for j in np.argsort(away[i]):
                side = d[i, j] - along[i, j] * way[j]
                if not near[i, j] or any(abs(float(way[j] @ w)) > 0.7 and side @ s > 0.0 for w, s in taken):
                    continue
                r = X[F[on[i]]] - P[j]
                h = np.linalg.norm(r - (r @ way[j])[:, None] * way[j], axis=1)
                lo, hi = float(h.min()), float(h.max())
                out[on[i]] += max(0.0, min(hi, float(reach[j])) - lo) / (hi - lo)
                share = twice[j] * max(0.0, min(hi, float(deep[j])) - lo) / (hi - lo)
                k = next((k for k, w in enumerate(slots) if abs(float(way[j] @ w)) > 0.7), len(slots))
                if share and k < 2:
                    less[on[i], k] += share
                    if k == len(slots):
                        ways[on[i], k] = way[j]
                        slots.append(way[j])
                taken.append((way[j], side))
    less /= np.maximum(np.maximum(less, 0.0).sum(axis=1) / 0.9, 1.0)[:, None]
    return np.minimum(out, 0.9), less, ways


def shell_of(part: CadPart, material: Elastic, size: float, middle: MiddleSurface | None = None, arc: float = 10.0,
             rows: bool = True, joints: bool = True, most: float = 200_000) -> ShellOfPart:
    """The shell of a thin part (notes of the module). ``size``: of the elements; ``arc``: largest angle of an arc in
    one; ``rows``: in rows and columns where a face has four sides; ``joints``: what lies inside of another wall does
    not bend and is not there twice."""
    m = middle if middle is not None else middle_of(part)
    with tempfile.TemporaryDirectory() as d:
        g = cad_sheet(write_cad(m.surface, Path(d) / "middle.brep"), size, arc, rows, most)
    faces = m.surface.faces
    long = float(np.linalg.norm(m.surface.box[1] - m.surface.box[0]))
    if len(g.areas) != len(faces):
        raise RuntimeError(f"{part.name}: the sheet has {len(faces)} faces, and the mesh program sees {len(g.areas)}")
    # the program may count the faces in another order
    where = np.full(len(g.areas), -1)
    for i, (a, c) in enumerate(zip(g.areas, g.centres, strict=True)):
        away = [abs(f.area - a) / a + float(np.linalg.norm(np.asarray(f.centre) - c)) / long for f in faces]
        where[i] = int(np.argmin(away))
        if min(away) > 1e-3:
            raise RuntimeError(f"{part.name}: a face of the mesh is no face of the sheet")
    if len(set(where.tolist())) != len(faces):
        raise RuntimeError(f"{part.name}: faces of the sheet could not be told apart")
    face_of = where[g.face - 1]
    X, F = g.points, g.quads.copy()
    n = np.cross(X[F[:, 2]] - X[F[:, 0]], X[F[:, 3]] - X[F[:, 1]])
    mid = X[F].mean(axis=1)
    t, off, wide = np.zeros(len(F)), np.zeros(len(F)), np.ones(len(F))
    normal, directors = np.zeros((len(F), 3)), np.zeros((len(F), 4, 3))
    for f in range(len(faces)):
        on = np.flatnonzero(face_of == f)
        q = m.at(f, at_face(m.surface, f, mid[on]).point)
        t[on], off[on], wide[on], normal[on] = q.thickness, q.offset, q.stretch, q.normal
        turn = on[np.einsum("ei,ei->e", n[on], q.normal) < 0.0]
        F[turn] = F[turn][:, ::-1]
        directors[on] = m.at(f, X[F[on]].reshape(-1, 3)).normal.reshape(-1, 4, 3)
    inside, less, ways = np.zeros(len(F)), np.zeros((len(F), 2)), np.tile([1.0, 0.0, 0.0], (len(F), 2, 1))
    if joints:
        inside, less, ways = _in_joints(m, X, F, face_of, normal, t)
    return ShellOfPart(m, material, ShellMesh(X, F), face_of, t, off, wide, normal, directors, inside, less, ways)
