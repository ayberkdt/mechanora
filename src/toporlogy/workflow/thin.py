"""A thin part as a shell: its middle surface, a mesh of quadrilaterals on it, and a section for every element.

    s = shell_of(part, Elastic(E=70e3, nu=0.33, rho=2.7e-9), size=5.0)
    s.fix("root")                                              # a face of the solid, by its name or its number
    s.push("tip", (0, 0, -100.0))
    s.press("skin", 0.01)
    s.solve().values("displacement")

The middle surface comes from :func:`toporlogy.cad.middle.middle_of`, its mesh from gmsh, the elements are those of
:class:`~toporlogy.fem.laminated_shell.LaminatedShell` with the exact normals of the walls as directors. Thickness and
offset are taken from the two sides of the wall at the middle of every element.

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

__all__ = ["ShellOfPart", "shell_of"]


@dataclass(eq=False)
class ShellOfPart:
    """``middle``; ``mesh``; ``face_of`` (ne,): the face of the sheet under each element; ``thickness`` and ``offset``
    (ne,); ``stretch`` (ne,): the area of the wall's middle over that of the sheet, which the mass takes into account;
    ``normal`` (ne, 3) at the middles, on the side that is above. Loads and supports are added one by one."""

    middle: MiddleSurface
    material: Elastic
    mesh: ShellMesh
    face_of: np.ndarray
    thickness: np.ndarray
    offset: np.ndarray
    stretch: np.ndarray
    normal: np.ndarray
    directors: np.ndarray
    fixed: set[int] = field(default_factory=set)
    cases: dict[str, np.ndarray] = field(default_factory=dict)

    @cached_property
    def shell(self) -> LaminatedShell:
        """The elements, without supports: they are added by :meth:`structure`."""
        return self._elements(())

    def _elements(self, fixed: Sequence[int]) -> LaminatedShell:
        m = self.material
        nu, E = m.nu, m.E
        key = np.round(np.stack([self.thickness, self.offset, self.stretch * self.thickness], axis=1)
                       / float(self.thickness.max()), 9)
        _, first, of = np.unique(key, axis=0, return_index=True, return_inverse=True)
        sections = [LaminateSection.isotropic(
            E, nu, float(self.thickness[i]), rho=None if m.rho is None else m.rho * float(self.stretch[i]),
            offset=float(self.offset[i])) for i in first]
        X, F = self.mesh.nodes, self.mesh.facets                                    # any axis does for one material
        return LaminatedShell(self.mesh, sections, fixed, of.reshape(-1), axis=X[F[:, 1]] - X[F[:, 0]],
                              directors=self.directors)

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
        X = self.mesh.nodes[self.mesh.facets].mean(axis=1)
        part = self.middle.part
        return ways_through(part, X, self.normal).face, ways_through(part, X, -self.normal).face

    def sides(self, face: int | str) -> np.ndarray:
        """(ne,) +1 where the face of the solid is above the element, −1 where it is below, 0 elsewhere."""
        part = self.middle.part
        ids = [f.id for f in part.faces if f.name == face] if isinstance(face, str) else [int(face)]
        up, down = self._above_below
        out = np.isin(up, ids).astype(float) - np.isin(down, ids)
        if not out.any():
            raise ValueError(f"{part.name}: the face {face!r} is on no side of the shell")
        return np.asarray(out)

    # ------------------------------------------------------------------------------------------ conditions
    def fix(self, *faces: int | str, components: Sequence[int] = (0, 1, 2, 3, 4, 5)) -> ShellOfPart:
        """Hold the edges on faces of the solid: 0 to 2 the displacements, 3 to 5 the rotations."""
        for f in faces:
            self.fixed |= {int(6 * n + c) for n in self.nodes_on(f) for c in components}
        return self

    def _add(self, case: str, f: np.ndarray) -> ShellOfPart:
        self.cases[case] = self.cases.get(case, np.zeros(6 * self.mesh.nn)) + f
        return self

    def push(self, face: int | str, force: Any, case: str = "load") -> ShellOfPart:
        """A total ``force`` (3,) spread evenly over the area of a face of the solid across the wall: over the length
        of the sheet's edge times the thickness there, at the middle of the wall."""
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
        """A pressure on a face of the wall, into the material."""
        side = self.sides(face)
        q = -side * pressure * np.einsum("ei,ei->e", self.normal, self.shell.frames[:, 0, 2])
        return self._add(case, self.shell.pressure_load(q))

    def accelerate(self, a: Any, case: str = "load") -> ShellOfPart:
        """A field of force per mass, such as gravity (0, 0, −9810 mm/s²)."""
        return self._add(case, self.shell.acceleration_load(a))

    # ------------------------------------------------------------------------------------------ answers
    @property
    def structure(self) -> ShellStructure:
        return ShellStructure(self._elements(sorted(self.fixed)), loads=dict(self.cases) or None)

    def solve(self) -> StaticSolution:
        return static_solution(self.structure)

    def modes(self, k: int = 6) -> tuple[np.ndarray, np.ndarray]:
        """Frequencies in Hz and shapes (6 nn, k)."""
        w, phi = self._elements(sorted(self.fixed)).modes(k)
        return w / (2 * np.pi), phi

    @property
    def mass(self) -> float:
        return float(self.shell.mass)


def shell_of(part: CadPart, material: Elastic, size: float, middle: MiddleSurface | None = None, arc: float = 10.0,
             rows: bool = True, most: float = 200_000) -> ShellOfPart:
    """The shell of a thin part (notes of the module). ``size``: of the elements; ``arc``: largest angle of an arc in
    one; ``rows``: in rows and columns where a face has four sides."""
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
    return ShellOfPart(m, material, ShellMesh(X, F), face_of, t, off, wide, normal, directors)
