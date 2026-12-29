"""From an assembly in a drawing to its vibration: each part meshed and reduced once, joined where the user says.

    m = AssemblyModel(assembly, {"plate": STEEL, "rib": ALUMINIUM}, sizes={"plate": 8.0, "rib": 5.0})
    for c in m.candidates(within=0.1):                   # what the drawing shows (toporlogy.cad.contacts)
        print(c)
    m.glue(c)                                            # nothing is joined that was not named
    m.fix("frame/plate", "seat")
    v = m.vibration(band=500.0)                          # Hz; every frequency below it with two bounds
    v.low, v.high, v.shape(2, "frame/rib")

**What is joined.** :meth:`AssemblyModel.glue` takes a candidate or two faces. The nodes of the first face follow the
second one in the mean over both meshes (mortar), which do not have to fit. Candidates for which nobody has decided are
in ``open`` and in the notes of every answer; the parts are free of each other there.

**Repeated parts.** A part that stands in ten places is meshed once, and reduced once with all faces that are joined in
any of its places. Its matrices are those of the drawing; only the links between parts know how it is turned.

**The bounds** are those of :mod:`toporlogy.fem.component_modes`: the natural frequencies of the meshes, joined in the
same way and not reduced, lie between ``low`` and ``high``. They say nothing about the error of the meshes.
:meth:`AssemblyModel.whole` solves the same system without reduction."""
from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, field, replace

import numpy as np
import scipy.sparse as sp

from toporlogy.cad.assembly import CadAssembly
from toporlogy.cad.contacts import ContactCandidate, contact_candidates
from toporlogy.fem.component_modes import JoinedParts, Link, link, synthesis
from toporlogy.fem.interface_map import MeshFace, interface_map
from toporlogy.fem.mesh.constraints import LinearConstraints
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.modal import lowest_modes
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.workflow.meshing import PartMesh, mesh_part

__all__ = ["AssemblyModel", "AssemblyModes"]


@dataclass(frozen=True)
class AssemblyModes:
    """Natural frequencies in Hz between ``low`` and ``high``; ``reduced``: the reduced parts together; ``notes``."""

    low: np.ndarray
    high: np.ndarray
    reduced: JoinedParts
    paths: tuple[str, ...]
    turns: tuple[np.ndarray, ...]
    shapes: np.ndarray = field(repr=False)
    notes: tuple[str, ...] = ()

    def shape(self, mode: int, path: str) -> np.ndarray:
        """(nodes, 3) motion of one part in the axes of the assembly, unit modal mass of the whole."""
        i = self.paths.index(path)
        return np.asarray(self.reduced.motion(i, self.shapes[:, mode]).reshape(-1, 3) @ self.turns[i].T)


class AssemblyModel:
    """Meshes and materials of an assembly and what joins them (notes of the module). ``sizes``: size of the cells for
    each part, or its finished :class:`~toporlogy.workflow.meshing.PartMesh`."""

    def __init__(self, assembly: CadAssembly, materials: Elastic | Mapping[str, Elastic],
                 sizes: float | Mapping[str, float | PartMesh]) -> None:
        self.assembly = assembly
        self.names = list(dict.fromkeys(i.part for i in assembly.instances))
        self.instances = assembly.instances
        self.paths = tuple(i.path for i in self.instances)
        self.meshes: dict[str, PartMesh] = {}
        self.materials: dict[str, Elastic] = {}
        for n in self.names:
            size = sizes if isinstance(sizes, (int, float)) else sizes.get(n)
            q = materials if isinstance(materials, Elastic) else materials.get(n)
            if size is None or q is None:
                raise ValueError(f"no {'size' if size is None else 'material'} for the part {n!r}")
            self.meshes[n] = size if isinstance(size, PartMesh) else mesh_part(assembly.parts[n], float(size))
            self.materials[n] = q
        self._structures = {n: structural_model(ElasticModel(self.meshes[n].mesh, self.materials[n]))
                            for n in self.names}
        self.joints: list[tuple[str, int, str, int]] = []
        self.held: list[tuple[str, int]] = []
        self._links: list[Link] = []
        self._seen: tuple[ContactCandidate, ...] = ()

    # ------------------------------------------------------------------------------------------ what is joined
    def _place(self, path: str) -> int:
        if path not in self.paths:
            raise ValueError(f"no part at {path!r}; there are {', '.join(self.paths)}")
        return self.paths.index(path)

    def _face(self, i: int, face: int | str) -> MeshFace:
        """A face of an instance in the axes of the assembly."""
        q = self.instances[i]
        pm = self.meshes[q.part]
        X = pm.mesh.points @ q.place[:3, :3].T + q.place[:3, 3]
        return MeshFace(replace(pm.mesh, points=X), pm.facets(face))

    def candidates(self, within: float) -> tuple[ContactCandidate, ...]:
        """Faces that may touch (:func:`~toporlogy.cad.contacts.contact_candidates`); they are remembered as open."""
        self._seen = contact_candidates(self.assembly, within)
        return self._seen

    @property
    def open(self) -> tuple[ContactCandidate, ...]:
        """Candidates that were found and for which nothing was decided."""
        done = {frozenset(((a, i), (b, j))) for a, i, b, j in self.joints}
        return tuple(c for c in self._seen if frozenset(zip(c.parts, c.faces, strict=True)) not in done)

    def glue(self, first: ContactCandidate | tuple[str, int | str], second: tuple[str, int | str] | None = None
             ) -> AssemblyModel:
        """Two faces that do not move against each other: a candidate, or (path, face) twice. The nodes of the first
        one follow; it should have the finer mesh. A gap is bridged stiffly."""
        if isinstance(first, ContactCandidate):
            (a, i), (b, j) = (first.parts[0], first.faces[0]), (first.parts[1], first.faces[1])
        elif second is None:
            raise ValueError("a candidate, or two faces (path, face)")
        else:
            (a, u), (b, v) = first, second
            i, j = (self.assembly.parts[self.instances[self._place(p)].part].face(f).id for p, f in ((a, u), (b, v)))
        x, y = self._place(a), self._place(b)
        if x == y:
            raise ValueError("a part is not glued to itself")
        T = interface_map("mortar", self._face(x, i), self._face(y, j))
        q = link(x, y, T)
        R, S = (self.instances[k].place[:3, :3] for k in (x, y))
        rows = np.unique(q.rows // 3)
        columns = np.unique(q.columns // 3)
        full = sp.csr_matrix(T.T)[(3 * rows[:, None] + np.arange(3)).ravel()][:, (3 * columns[:, None] +
                                                                                  np.arange(3)).ravel()]
        own = sp.kron(sp.eye(len(rows)), R.T) @ full @ sp.kron(sp.eye(len(columns)), S)            # in the parts' axes
        self._links.append(Link(x, y, sp.csr_matrix(own), (3 * rows[:, None] + np.arange(3)).ravel(),
                                (3 * columns[:, None] + np.arange(3)).ravel()))
        self.joints.append((a, i, b, j))
        return self

    def fix(self, path: str, face: int | str) -> AssemblyModel:
        """A face that does not move."""
        i = self._place(path)
        pm = self.meshes[self.instances[i].part]
        nodes = np.unique(pm.mesh.facet_nodes(pm.facets(face)))
        rows = (3 * nodes[:, None] + np.arange(3)).ravel()
        self._links.append(Link(i, i, sp.csr_matrix((len(rows), 0)), rows, np.zeros(0, np.int64)))
        self.held.append((path, self.assembly.parts[self.instances[i].part].face(face).id))
        return self

    # ------------------------------------------------------------------------------------------ answers
    @property
    def notes(self) -> tuple[str, ...]:
        out = [f"not decided, free of each other: {c}" for c in self.open]
        lone = [p for p in self.paths if not any(p in (a, b) for a, _, b, _ in self.joints)]
        if len(self.paths) > 1:
            out += [f"{p} is joined to nothing" for p in lone]
        return tuple(out)

    def _of(self) -> list[int]:
        return [self.names.index(i.part) for i in self.instances]

    def vibration(self, band: float, error: float = 1e-3) -> AssemblyModes:
        """Every natural frequency below ``band`` (Hz) within the share ``error``, by reduced parts."""
        if not self._links:
            raise ValueError("no part is joined or held: each can be calculated for itself")
        r = synthesis([self._structures[n] for n in self.names], self._links, band=2 * math.pi * band, error=error,
                      of=self._of())
        K, M = r.model.K.toarray(), r.model.M.toarray()
        lam, V = np.linalg.eigh(np.linalg.solve(np.linalg.cholesky(M), np.linalg.solve(np.linalg.cholesky(M), K).T))
        n = max(1, int((lam < (2 * math.pi * band) ** 2).sum()))
        low, high = r.frequencies(n)
        Z = np.linalg.solve(np.linalg.cholesky(M).T, V[:, :n])
        return AssemblyModes(low, high, r, self.paths, tuple(i.place[:3, :3] for i in self.instances), Z, self.notes)

    def whole(self, k: int) -> np.ndarray:
        """The ``k`` lowest natural frequencies (Hz) of the same meshes and links without any reduction. For parts that
        are held."""
        s = [self._structures[self.names[i]] for i in self._of()]
        first = np.cumsum([0, *(q.ndof for q in s)])
        K, M = (sp.block_diag([sp.csr_matrix(getattr(q, a)) for q in s], format="csr") for a in ("K", "M"))
        blocks = []
        for q in self._links:
            A = sp.coo_matrix(q.T)
            m = A.shape[0]
            r = np.concatenate([np.arange(m), A.row])
            c = np.concatenate([first[q.to] + q.rows, first[q.source] + q.columns[A.col]])
            blocks.append(sp.csr_matrix((np.concatenate([np.ones(m), -A.data]), (r, c)), shape=(m, int(first[-1]))))
        C = sp.vstack(blocks, format="csr")
        red = LinearConstraints(C, np.zeros((C.shape[0], 1))).eliminate(redundant="drop")
        Kr, Mr = (sp.csr_matrix(red.reduce_matrix(A)) for A in (K, M))
        f = Factorization(Kr, "spd")
        lam, _ = lowest_modes(Kr, Mr, lambda b: f.solve(b).reshape(-1), k)
        return np.asarray(np.sqrt(np.maximum(lam, 0.0)) / (2 * math.pi))

    @property
    def unknowns(self) -> int:
        """Of all parts in all places."""
        return sum(self._structures[self.names[i]].ndof for i in self._of())
