"""One part, some pieces of it solid, some shells, some beams.

    m = MixedPart(cut_into_pieces(part, [((40, 0, 0), (1, 0, 0)), ((160, 0, 0), (1, 0, 0))]), steel,
                  kinds=("solid", "shell", "beam"), sizes=(4.0, 5.0, 40.0))
    m.fix("root").push("tip", (0, 0, -200.0))
    m.solve().values("displacement", owner="piece 2")
    m.modes(6)[0]
    m.buckling(3)[0]                                           # factors of the load, for solids and shells

The part is cut by planes, each piece gets a model of its kind, and at each cut the two are joined without a stiffness
of its own (:mod:`toporlogy.fem.joined`): the edge of a shell follows the face of a solid, the end of a beam the mean
motion of a face or of a section of walls, and its warping where the section is open and thin. Two solids side by side,
or two shells, are no reason for a cut and are refused.

``sizes``: of the cells of a solid, of the elements of a shell, the length of the members of a beam. Loads and supports
are given at the faces of the whole part, by name or number, and go to the pieces that have an image of them; at a beam
that is the face of its end."""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from functools import cached_property
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.cad.pieces import CutParts
from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.frame import Section
from toporlogy.fem.joined import JoinedStructure
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.stability import stress_matrix
from toporlogy.fem.structure import LinearStructure, StaticSolution, static_solution
from toporlogy.workflow.meshing import mesh_part
from toporlogy.workflow.slender import BeamOfPart, beam_of
from toporlogy.workflow.thin import ShellOfPart, shell_of

__all__ = ["KINDS_OF_PIECES", "MixedPart"]

KINDS_OF_PIECES = ("solid", "shell", "beam")


def _go_on(a: tuple[int, np.ndarray, Section] | None, b: tuple[int, np.ndarray, Section] | None) -> bool:
    """Whether two members that meet have the same section along one line, with its height the same way."""
    if a is None or b is None or abs(a[1][0] @ b[1][0]) < 1.0 - 1e-6 or a[1][1] @ b[1][1] < 1.0 - 1e-6:
        return False
    return all(math.isclose(getattr(a[2], k), getattr(b[2], k), rel_tol=0.01) for k in ("A", "Iy", "Iz", "J", "Cw"))


class MixedPart:
    """Pieces of a part as solids, shells and beams (notes of the module). ``models``: the model of each piece.
    ``arc``: of the solid ones, as in :func:`~toporlogy.workflow.meshing.mesh_part`."""

    def __init__(self, cut: CutParts, material: Elastic, kinds: Sequence[str], sizes: Sequence[float],
                 element: str = "T10", arc: float | None = 30.0) -> None:
        n = len(cut.pieces)
        if len(kinds) != n or len(sizes) != n or any(k not in KINDS_OF_PIECES for k in kinds):
            raise ValueError(f"there are {n} pieces; each needs a size and a kind out of {', '.join(KINDS_OF_PIECES)}")
        self.cut, self.material, self.kinds = cut, material, tuple(kinds)
        for i, _, j, _ in cut.cuts:
            if kinds[i] == kinds[j] and kinds[i] != "beam":
                raise ValueError(f"the pieces {i + 1} and {j + 1} are both of the kind {kinds[i]}: one piece is enough")
        self.models: list[ElasticModel | ShellOfPart | BeamOfPart] = []
        for i, (p, kind, size) in enumerate(zip(cut.pieces, kinds, sizes, strict=True)):
            if kind == "solid":
                self.models.append(ElasticModel(mesh_part(p, size, element, arc=arc).mesh, material))
            elif kind == "shell":
                self.models.append(shell_of(p, material, size))
            else:
                ends = self._ends(i)
                line = beam_of(p, material, 1, ends)
                self.models.append(line if line.axis.length <= 1.5 * size else beam_of(
                    p, material, math.ceil(line.axis.length / size - 0.5), ends))

    def _ends(self, i: int) -> tuple[int, int] | None:
        """The faces at the ends of a beam: its cuts, when there are two of them."""
        own = [k for a, k, _, _ in self.cut.cuts if a == i] + [k for _, _, a, k in self.cut.cuts if a == i]
        return (own[0], own[1]) if len(own) == 2 else None

    @property
    def notes(self) -> tuple[str, ...]:
        out = []
        for i, m in enumerate(self.models):
            said = m.middle.notes if isinstance(m, ShellOfPart) else m.notes if isinstance(m, BeamOfPart) else ()
            out += [f"piece {i + 1}: {q}" for q in said]
        return tuple(out)

    def _node(self, i: int, face: int) -> int:
        """The end of a beam at a face of its piece."""
        m = self.models[i]
        assert isinstance(m, BeamOfPart)
        if face not in m.axis.caps:
            raise ValueError(f"piece {i + 1} is a beam, and face {face} is no end of it")
        return 0 if face == m.axis.caps[0] else m.end

    def _images(self, face: int | str) -> list[tuple[int, int]]:
        p = self.cut.part
        ids = [f.id for f in p.faces if f.name == face] if isinstance(face, str) else [int(face)]
        if not ids or not all(0 <= k < len(p.faces) for k in ids):
            raise ValueError(f"{p.name} has no face {face!r}")
        return [q for k in ids for q in self.cut.images[k]]

    # ------------------------------------------------------------------------------------------ conditions
    def fix(self, *faces: int | str) -> MixedPart:
        """Hold faces of the part completely."""
        for face in faces:
            for i, k in self._images(face):
                m = self.models[i]
                if isinstance(m, ElasticModel):
                    m.fix(f"face {k}")
                elif isinstance(m, ShellOfPart):
                    m.fix(k)
                else:
                    m.frame.fix(self._node(i, k))
        return self

    def push(self, face: int | str, force: Any, case: str = "load") -> MixedPart:
        """A total ``force`` spread evenly over the area of a face."""
        at = self._images(face)
        area = [self.cut.pieces[i].faces[k].area for i, k in at]
        for (i, k), a in zip(at, area, strict=True):
            m, F = self.models[i], np.asarray(force, float) * a / sum(area)
            if isinstance(m, ElasticModel):
                m.force(f"face {k}", F, case=case)
            elif isinstance(m, ShellOfPart):
                m.push(k, F, case)
            else:
                m.frame.force(self._node(i, k), F, case=case)
        return self

    def accelerate(self, a: Any, case: str = "load") -> MixedPart:
        """A field of force per mass on the whole part."""
        for m in self.models:
            if isinstance(m, ElasticModel):
                m.gravity(tuple(np.asarray(a, float).tolist()), case=case)
            elif isinstance(m, ShellOfPart):
                m.accelerate(a, case)
            else:
                m.frame.gravity(a, case=case)
        return self

    # ------------------------------------------------------------------------------------------ one structure
    @cached_property
    def _points(self) -> dict[tuple[int, int], str]:
        """Reference points of the solids at the ends of beams, one for each cut."""
        out = {}
        for i, a, j, b in self.cut.cuts:
            for (s, f), (o, g) in (((i, a), (j, b)), ((j, b), (i, a))):
                solid, beam = self.models[s], self.models[o]
                if isinstance(solid, ElasticModel) and isinstance(beam, BeamOfPart):
                    name = f"cut {f}"
                    solid.remote(name, f"face {f}", at=beam.frame.X[self._node(o, g)], rigid=False)
                    out[s, f] = name
        return out

    @property
    def structure(self) -> JoinedStructure:
        points = self._points
        parts: dict[str, LinearStructure] = {}
        for i, m in enumerate(self.models):
            parts[f"piece {i + 1}"] = m.structure if isinstance(m, ShellOfPart) else m.frame if isinstance(
                m, BeamOfPart) else m
        j = JoinedStructure(parts)
        for i, a, k, b in self.cut.cuts:
            (p, f), (q, g) = sorted(((i, a), (k, b)), key=lambda v: KINDS_OF_PIECES.index(self.kinds[v[0]]))
            one, two, P, Q = self.models[p], self.models[q], f"piece {p + 1}", f"piece {q + 1}"
            if isinstance(one, ElasticModel) and isinstance(two, ShellOfPart):
                j.edge_on_face(Q, two.nodes_on(g), P, f"face {f}")
            elif isinstance(one, ElasticModel):
                j.tie((P, points[p, f]), (Q, self._node(q, g)))
                if warping := self._warping(q, g):
                    j.warping_on_face((Q, self._node(q, g)), P, f"face {f}", warping)
            elif isinstance(one, ShellOfPart):
                j.section((Q, self._node(q, g)), P, one.nodes_on(f), warping=self._warping(q, g))
            else:
                assert isinstance(two, BeamOfPart)
                a, b = self._node(p, f), self._node(q, g)
                j.tie((P, a), (Q, b), warping=_go_on(one.frame.warping_unknown(a), two.frame.warping_unknown(b)))
        return j

    def _warping(self, i: int, face: int) -> Callable[[np.ndarray], np.ndarray] | None:
        """How the section at the end of a beam warps when it is twisted, where that counts."""
        m, node = self.models[i], self._node(i, face)
        assert isinstance(m, BeamOfPart)
        return m.sections[0 if node == 0 else -1].warping_at if m.frame.warping_unknown(node) else None

    def solve(self) -> StaticSolution:
        return static_solution(self.structure, "direct")

    def modes(self, k: int = 6) -> tuple[np.ndarray, np.ndarray]:
        """Frequencies in Hz and shapes over all unknowns."""
        return self.structure.modes(k)

    def buckling(self, k: int = 3, case: str | None = None) -> tuple[np.ndarray, np.ndarray]:
        """The lowest positive factors of a load case at which the part can leave its shape, and these motions over all
        unknowns (n, k). Solids and shells are there with the stress that they have under the case; beams have none
        here, and a part with a beam is refused. Loads keep their direction."""
        if any(isinstance(m, BeamOfPart) for m in self.models):
            raise ValueError("a piece that is a beam has no stress stiffness here; make it a shell or a solid")
        s = self.structure
        a = static_solution(s, "direct")
        c = a.cases[a._case(case)]
        U, blocks = a.U[:, a.cases.index(c)], []
        for i, m in enumerate(self.models):
            first = s.first[f"piece {i + 1}"]
            if isinstance(m, ElasticModel):
                p = m.problem
                e = p.strain_of(p.geom, U[first:first + m.n].reshape(-1, 3)[m.mesh.cells], slice(None))
                blocks.append(stress_matrix(m, np.asarray(e @ np.swapaxes(p.D, -1, -2))))
            elif isinstance(m, ShellOfPart):
                shell = m.structure.shell
                N = shell.resultants(U[first:first + shell.ndof], at="gauss")[..., :3]
                blocks.append(shell.geometric_matrix(N))
        red = s.reduce([c])
        K, G = (sp.csr_matrix(red.reduce_matrix(A)) for A in (s.stiffness(), sp.block_diag(blocks, format="csr")))
        f = Factorization(sp.csr_matrix(0.5 * (K + K.T)), "spd")
        mu, z = largest_inverse_factors(K, sp.csr_matrix(0.5 * (G + G.T)), lambda b: f.solve(b).reshape(-1), k)
        keep = mu > 1e-12 * max(float(np.abs(mu).max(initial=0.0)), 1e-300)
        return 1.0 / mu[keep], np.asarray(red.T @ z[:, keep])

    @property
    def unknowns(self) -> int:
        return int(self.structure.n)
