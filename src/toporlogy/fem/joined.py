"""Solids, shells, frames, springs and masses in one structure.

    j = JoinedStructure({"block": solid, "plate": shell, "rod": frame})
    j.edge_on_face("plate", nodes, "block", facets)          # a plate that goes on from a face of a solid
    j.tie(("rod", 0), ("block", "seat"))                     # a rod on a reference point of the solid
    j.section(("rod", 7), "plate", nodes)                    # a rod that goes on as a section of plates
    j.spring(("rod", 3), None, {"uz": 200.0}).weight(("rod", 7), 0.4)
    static_solution(j), structural_model(j)

The parts are :class:`~toporlogy.fem.structure.LinearStructure` objects with their own meshes, supports and loads; the
result is one again, so that everything that works for structures works for it. A place is the name of a part and the
number of a node, or the name of a reference point of an :class:`~toporlogy.fem.mesh.model.ElasticModel`.

**No connection adds a stiffness**; each is a set of linear equations between the unknowns, C u = 0, that are eliminated
together. Three things follow, whatever the meshes are. The forces of a connection do no work, so nothing is lost
between the parts. Forces and moments pass complete, because every motion of the whole as a rigid body satisfies the
equations. And such a motion costs nothing.

* :meth:`~JoinedStructure.tie`: two places move like two points of a rigid body; rotations can be left free (a hinge).
  A place without rotations is held by its displacements alone.
* :meth:`~JoinedStructure.edge_on_face`: the displacements of the solid, projected on the motions that the edge of a
  shell can have, u + θ × r with the shape functions of the edge, in the mean of squares over the face. The edge follows
  the solid. The solid keeps its freedom to be deformed across the wall, and feels tractions that are constant and
  linear through the thickness.
* :meth:`~JoinedStructure.section`: a place follows the mean motion of the edges, or of a patch, of a shell: the rigid
  motion nearest to it in the mean of squares over its material.
* The mean motion of a face of a solid is that of :meth:`~toporlogy.fem.mesh.model.ElasticModel.remote` with
  ``rigid=False``; tie a place to that point.
* An open thin section also leaves its plane when it is twisted. With ``warping``, the shape ω of that motion over the
  section, one more is looked for next to those of a rigid body, f ω along the axis: :meth:`~JoinedStructure.section`
  and :meth:`~JoinedStructure.warping_on_face` give its size to the member of a :class:`~toporlogy.fem.frame.Frame`,
  and take from it the stresses that go with it. Without, the end of the member warps freely, and the part is softer
  in torsion than it is.

Each of these is softer than the material at the joint, which is not free to be deformed like that: over about one
thickness the stresses there are not those of the part."""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.core.digest import digest
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.modal import lowest_modes
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.fem.shell import boundary_edges
from toporlogy.fem.structure import LinearStructure, StaticSolution, Unknowns

__all__ = ["JoinedStructure", "PlaceOfPart"]

_MOTIONS = ("ux", "uy", "uz", "rx", "ry", "rz")
_GAUSS = ((-1.0 / np.sqrt(3.0), 1.0), (1.0 / np.sqrt(3.0), 1.0))


@dataclass(frozen=True)
class PlaceOfPart:
    """Where a place is and the numbers of its unknowns in the whole; ``turns`` is empty where there is no rotation."""

    at: np.ndarray
    moves: np.ndarray
    turns: np.ndarray


def _cross(r: np.ndarray) -> np.ndarray:
    """(…, 3, 3): θ → θ × r."""
    out = np.zeros((*r.shape, 3))
    out[..., 0, 1], out[..., 0, 2] = r[..., 2], -r[..., 1]
    out[..., 1, 0], out[..., 1, 2] = -r[..., 2], r[..., 0]
    out[..., 2, 0], out[..., 2, 1] = r[..., 1], -r[..., 0]
    return out


def _motions_of_a_section(r: np.ndarray, warping: Callable[[np.ndarray], np.ndarray] | None,
                          size: tuple[int, np.ndarray] | None) -> np.ndarray:
    """(n, 3, 6 or 7) displacements at the places ``r`` (n, 3) from a point: u = q + θ × r, and f ω along the axis."""
    R = [np.tile(np.eye(3), (len(r), 1, 1)), _cross(r)]
    if warping is not None and size is not None:
        x, y, z = size[1]
        R.append((np.asarray(warping(np.stack([r @ y, r @ z], axis=1)), float)[:, None] * x)[:, :, None])
    return np.concatenate(R, axis=2)


def _breaks(n: int, index: np.ndarray, X: np.ndarray, reach: float) -> list[tuple[np.ndarray, np.ndarray, float]]:
    """Planes across a row of edges at its inner nodes, where the shape functions have a kink: point, normal, reach."""
    at: list[list[int]] = [[] for _ in range(n)]
    for e, (a, b) in enumerate(index):
        at[a].append(e)
        at[b].append(e)
    way = X[:, 1] - X[:, 0]
    way = way / np.linalg.norm(way, axis=1)[:, None]
    out = []
    for i, both in enumerate(at):
        if len(both) == 2 and abs(float(way[both[0]] @ way[both[1]])) > 0.9:
            t = way[both[0]] + np.sign(way[both[0]] @ way[both[1]]) * way[both[1]]
            p = X[both[0], 0 if index[both[0], 0] == i else 1]
            out.append((p, t / np.linalg.norm(t), 1.5 * reach))
    return out


def _samples(ref: Any, X: np.ndarray, breaks: Sequence[tuple[np.ndarray, np.ndarray, float]]
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Points, weights, shape functions and facet numbers on facets with the nodes ``X`` (m, nodes, 3), cut along the
    planes ``breaks``, so that functions with a kink there are integrated without an error."""
    nv = 3 if ref.kind != "Q" else 4
    start = np.asarray(ref.nodes[:nv], float)
    g = rule("tri", 2 * ref.degree + 3)
    xi, w, face = [], [], []
    size = np.linalg.norm(X - X.mean(axis=1, keepdims=True), axis=2).max(axis=1)
    mid = X.mean(axis=1)
    for i in range(len(X)):
        pieces = [start]
        for p, t, reach in breaks:
            if abs(float((mid[i] - p) @ t)) >= size[i] or float(np.linalg.norm(mid[i] - p)) > reach + size[i]:
                continue
            cut = []
            for q in pieces:
                d = (ref.shape(q) @ X[i] - p) @ t
                if d.min() > -1e-9 * size[i] or d.max() < 1e-9 * size[i]:
                    cut.append(q)
                    continue
                for sign in (1.0, -1.0):
                    v = []
                    for a in range(len(q)):
                        b = (a + 1) % len(q)
                        if sign * d[a] >= 0.0:
                            v.append(q[a])
                        if d[a] * d[b] < 0.0:
                            v.append(q[a] + d[a] / (d[a] - d[b]) * (q[b] - q[a]))
                    if len(v) > 2:
                        cut.append(np.array(v))
            pieces = cut
        for q in pieces:
            for k in range(1, len(q) - 1):
                a, b, c = q[0], q[k] - q[0], q[k + 1] - q[0]
                area = abs(float(b[0] * c[1] - b[1] * c[0]))
                if area > 1e-14:
                    xi.append(a + g.points[:, :1] * b + g.points[:, 1:2] * c)
                    w.append(g.weights * area)
                    face.append(np.full(len(g.weights), i))
    at, f = np.concatenate(xi), np.concatenate(face)
    N, dN = ref.shape(at), ref.grad(at)
    x = np.einsum("pn,pni->pi", N, X[f])
    J = np.einsum("pna,pni->pai", dN, X[f])
    return x, np.concatenate(w) * np.linalg.norm(np.cross(J[:, 0], J[:, 1]), axis=1), N, f


class JoinedStructure:
    """Parts by name, and what holds them together (notes of the module). Every method that joins returns the object."""

    kind = "spd"

    def __init__(self, parts: Mapping[str, LinearStructure]) -> None:
        if not parts:
            raise ValueError("a structure of no parts")
        odd = [k for k, p in parts.items() if p.kind != "spd"]
        if odd:
            raise ValueError(f"the stiffness of {odd[0]!r} is not positive definite")
        self.parts = dict(parts)
        self.first: dict[str, int] = {}
        n = 0
        for k, p in self.parts.items():
            self.first[k] = n
            n += int(p.stiffness().shape[0])
        self.n = n
        self._rows: list[tuple[sp.csr_matrix, str]] = []
        self._follow: list[np.ndarray] = []
        self._K: list[tuple[np.ndarray, np.ndarray]] = []
        self._M: list[tuple[np.ndarray, np.ndarray]] = []
        self._to_ground = False
        self._more: dict[str, np.ndarray] = {}

    # ------------------------------------------------------------------------------------------ places
    def _part(self, name: str) -> LinearStructure:
        if name not in self.parts:
            raise ValueError(f"there is no part {name!r}; there are {', '.join(self.parts)}")
        return self.parts[name]

    def place(self, where: tuple[str, int | str]) -> PlaceOfPart:
        """A node by its number, or a reference point by its name."""
        name, at = where
        groups, first = self._part(name).unknowns(), self.first[name]
        owner = at if isinstance(at, str) else ""
        i = 0 if isinstance(at, str) else int(at)
        found = {g.quantity: g for g in groups if g.owner == owner and g.quantity in ("displacement", "rotation")}
        g = found.get("displacement")
        if g is None:
            known = sorted({q.owner for q in groups if q.owner})
            raise ValueError(f"{name} has no point {at!r}; there are {', '.join(known) or 'none'}")
        if g.components != ("x", "y", "z") or not 0 <= i < len(g.places):
            raise ValueError(f"{name}: a node of a structure in space from 0 to {len(g.places) - 1}, got {at!r}")
        r = found.get("rotation")
        return PlaceOfPart(np.asarray(g.places[i], float), first + g.numbers([i])[0],
                           np.zeros(0, np.int64) if r is None else first + r.numbers([i])[0])

    def _equations(self, C: np.ndarray, dofs: np.ndarray, label: str, follow: np.ndarray) -> JoinedStructure:
        """Dense rows over the unknowns ``dofs`` of the whole, those of ``follow`` expressed by the others."""
        r, c = np.nonzero(np.abs(C) > 1e-15 * np.abs(C).max(axis=1, keepdims=True))
        A = sp.csr_matrix((C[r, c], (r, dofs[c])), shape=(len(C), self.n))
        self._rows.append((A, label))
        self._follow.append(follow)
        return self

    # ------------------------------------------------------------------------------------------ connections
    def _warping_of(self, a: tuple[str, int | str]) -> tuple[int, np.ndarray]:
        """The number of the warping at a node of a frame, and the axes of its member."""
        of = getattr(self._part(a[0]), "warping_unknown", None)
        got = None if of is None or isinstance(a[1], str) else of(int(a[1]))
        if got is None:
            raise ValueError(f"no member with a section that warps ends at {a}")
        return self.first[a[0]] + got[0], got[1]

    def tie(self, a: tuple[str, int | str], b: tuple[str, int | str], free: Sequence[str] = (),
            warping: bool = False) -> JoinedStructure:
        """Place ``b`` moves with ``a`` as if both were on a rigid body. ``free``: rotations (``rx ry rz``, about the
        global axes) that the joint does not pass on. ``warping``: of two ends of members with the same section in one
        line, which also warp by the same amount."""
        p, q = self.place(a), self.place(b)
        if warping:
            pair = np.array([self._warping_of(b)[0], self._warping_of(a)[0]])
            self._equations(np.array([[1.0, -1.0]]), pair, f"warping {a} {b}", pair[:1])
        odd = [f for f in free if f not in _MOTIONS[3:]]
        if odd:
            raise ValueError(f"free: some of rx, ry, rz, got {odd[0]!r}")
        if len(p.turns) == 0 and len(q.turns):
            p, q = q, p                                                              # the one with rotations leads
        r = q.at - p.at
        size = max(float(np.linalg.norm(r)), 0.0)
        if len(p.turns) == 0 and size > 1e-9 * max(1.0, float(np.abs(p.at).max())):
            raise ValueError("two places without rotations have to be at the same point")
        arm = _cross(r) if len(p.turns) else np.zeros((3, 0))                        # θ × r = [arm] θ
        C = np.concatenate([np.eye(3), -np.eye(3), -arm], axis=1)
        self._equations(C, np.concatenate([q.moves, p.moves, p.turns]), f"tie {a} {b}", q.moves)
        keep = [k for k in range(3) if _MOTIONS[3 + k] not in free]
        if len(p.turns) and len(q.turns) and keep:
            E = np.eye(3)[keep]
            self._equations(np.concatenate([E, -E], axis=1), np.concatenate([q.turns, p.turns]), f"turn {a} {b}",
                            q.turns)
        return self

    def _shell(self, name: str) -> Any:
        s = getattr(self._part(name), "shell", None)
        if s is None or not hasattr(s, "directors"):
            raise ValueError(f"{name} is no shell")
        return s

    def _rim(self, name: str, nodes: Any) -> dict[str, np.ndarray]:
        """The free edges between ``nodes``: their ends, the director at both, thickness and offset of the wall."""
        s = self._shell(name)
        e = boundary_edges(s.mesh, nodes)
        if not len(e):
            raise ValueError(f"no free edge of {name} between these nodes")
        F = s.mesh.facets
        pairs = np.sort(np.stack([F, np.roll(F, -1, axis=1)], axis=-1), axis=-1)
        key = {(int(a), int(b)): (i, k) for i, row in enumerate(pairs) for k, (a, b) in enumerate(row)}
        cell = np.array([key[int(a), int(b)][0] for a, b in e])
        d = np.stack([[s.directors[c][list(F[c]).index(n)] for n in q] for c, q in zip(cell, e, strict=True)])
        of = [s.sections[k] for k in s.section_of[cell]]
        return {"ends": e, "d": d, "t": np.array([q.thickness for q in of]), "off": np.array([q.offset for q in of]),
                "X": s.mesh.nodes[e]}

    def edge_on_face(self, shell: str, nodes: Any, solid: str, where: Any) -> JoinedStructure:
        """The free edges of a shell between ``nodes`` go on from the facets ``where`` of a solid."""
        q, m = self._rim(shell, nodes), self._part(solid)
        problem = getattr(m, "problem", None)
        if problem is None or getattr(m, "dim", 3) != 3:
            raise ValueError(f"{solid} is no solid on a mesh")
        f = m.facets(where)                                                                 # type: ignore[attr-defined]
        own, index = np.unique(q["ends"], return_inverse=True)
        index = index.reshape(-1, 2)
        P, way = q["X"][:, 0], q["X"][:, 1] - q["X"][:, 0]
        long = np.einsum("ei,ei->e", way, way)
        reach = 0.5 * q["t"] + np.abs(q["off"])
        x, w, N, face = _samples(get(problem.mesh.ref.facet_element), problem.mesh.points[problem.mesh.facet_nodes(f)],
                                 _breaks(len(own), index, q["X"], float(reach.max())))
        # the nearest edge for every point of the face
        s = np.clip(np.einsum("pei,ei->pe", x[:, None] - P[None], way) / long, 0.0, 1.0)
        near = np.linalg.norm(x[:, None] - P[None] - s[..., None] * way, axis=2)
        e, row = np.argmin(near, axis=1), np.arange(len(x))
        s, near = s[row, e], near[row, e]
        if (near > 1.3 * reach[e] + 0.1 * np.sqrt(long[e])).any():
            i = int(np.argmax(near - reach[e]))
            raise ValueError(f"the face of {solid} goes beyond the wall of {shell}: at {np.round(x[i], 4).tolist()} it "
                             f"is {near[i]:.4g} away from its middle; cut the solid where the shell begins")
        # two directions of rotation at every node, across the mean of its directors
        d = np.zeros((len(own), 3))
        for k in range(2):
            v = q["d"][:, k]
            np.add.at(d, index[:, k], v * np.where(np.einsum("ei,i->e", v, q["d"][0, 0]) < 0.0, -1.0, 1.0)[:, None])
        d /= np.linalg.norm(d, axis=1)[:, None]
        t1 = np.cross(d, np.eye(3)[np.abs(d).argmin(axis=1)])
        t1 /= np.linalg.norm(t1, axis=1)[:, None]
        T = np.stack([t1, np.cross(d, t1)], axis=1)                                              # (nodes, 2, 3)
        r = x - (P[e] + s[:, None] * way[e])
        along = np.stack([1.0 - s, s], axis=1)
        k, n = 5 * len(own), len(own)
        # the motions of the edge at the points, five for each node, and one more: the wall becomes thicker. A shell
        # does not know that one; it is there so that it is not taken for another
        B = np.zeros((len(x), 3, k + n))
        for a in range(2):
            i = index[e, a]
            for c in range(3):
                B[row, c, 5 * i + c] += along[:, a]
            for c in range(2):
                B[row, :, 5 * i + 3 + c] += along[:, a, None] * np.cross(T[i, c], r)
            B[row, :, k + i] += (along[:, a] * np.einsum("pi,pi->p", r, d[i]))[:, None] * d[i]
        A = np.einsum("pik,pil,p->kl", B, B, w, optimize=True)
        scale = 1.0 / np.sqrt(np.maximum(A.diagonal(), 1e-300))
        if np.linalg.cond(A * scale * scale[:, None]) > 1e10:
            raise ValueError(f"the face of {solid} does not say how all nodes of the edge of {shell} move: it covers "
                             "only a part of the edge, or its cells are much larger than those of the shell")
        solid_dofs = problem.facet_dofs(f)
        used, at = np.unique(solid_dofs, return_inverse=True)
        at = at.reshape(solid_dofs.shape)
        G = np.zeros((k + n, len(used)))
        for i in range(len(f)):
            p = np.flatnonzero(face == i)
            G[:, at[i]] += np.einsum("pik,pa,p->kai", B[p], N[p], w[p], optimize=True).reshape(k + n, -1)
        S = (sla.solve(A * scale * scale[:, None], G * scale[:, None], assume_a="pos") * scale[:, None])[:k]
        # equations: the motions of the edge in global components
        C = np.zeros((k, 6 * n))
        for i in range(n):
            C[5 * i:5 * i + 3, 6 * i:6 * i + 3] = np.eye(3)
            C[5 * i + 3:5 * i + 5, 6 * i + 3:6 * i + 6] = T[i]
        mine = (self.first[shell] + 6 * own[:, None] + np.arange(6)).ravel()
        return self._equations(np.concatenate([C, -S], axis=1), np.concatenate([mine, self.first[solid] + used]),
                               f"edge of {shell} on {solid}", mine)

    def section(self, a: tuple[str, int | str], shell: str, nodes: Any = None, cells: Any = None,
                warping: Callable[[np.ndarray], np.ndarray] | None = None) -> JoinedStructure:
        """Place ``a`` follows the mean motion of the free edges between ``nodes`` of a shell, or of its elements
        ``cells``. ``warping``: ω for places (n, 2) in the section of the member that ends at ``a``, from its line
        (:meth:`~toporlogy.fem.mesh.cross_section.CrossSection.warping_at`), which then warps with the shell."""
        p, s, first = self.place(a), self._shell(shell), self.first[shell]
        size = None if warping is None else self._warping_of(a)
        if not len(p.turns):
            raise ValueError(f"{a} has no rotations")
        if (nodes is None) == (cells is None):
            raise ValueError("either the nodes of an edge or the numbers of elements")
        # samples: weight, place on the reference surface, director, thickness, offset, shape functions, nodes
        X, W, D, H, O, NN, of = [], [], [], [], [], [], []
        if nodes is not None:
            q = self._rim(shell, nodes)
            long = np.linalg.norm(q["X"][:, 1] - q["X"][:, 0], axis=1)
            for at_, w_ in _GAUSS:
                half = np.array([0.5 * (1 - at_), 0.5 * (1 + at_)])
                X.append(np.einsum("a,eai->ei", half, q["X"]))
                W.append(0.5 * w_ * long)
                D.append(np.einsum("a,eai->ei", half, q["d"]))
                NN.append(np.tile(half, (len(long), 1)))
                of.append(q["ends"])
                H.append(q["t"])
                O.append(q["off"])
        else:
            some = np.atleast_1d(np.asarray(cells, np.int64))
            t = np.array([v.thickness for v in s.sections])[s.section_of[some]]
            off = np.array([v.offset for v in s.sections])[s.section_of[some]]
            for i in range(4):
                pt = s._pts[i]
                X.append(np.einsum("a,eai->ei", pt["N"], s.mesh.nodes[s.mesh.facets[some]]))
                W.append(s.dA[some, i])
                D.append(np.einsum("a,eai->ei", pt["N"], s.directors[some]))
                NN.append(np.tile(pt["N"], (len(some), 1)))
                of.append(s.mesh.facets[some])
                H.append(t)
                O.append(off)
        x, w, d, h, o, N, on = (np.concatenate(v) for v in (X, W, D, H, O, NN, of))
        m = 6 if size is None else 7
        A, dofs = np.zeros((m, m)), np.unique(on)
        G = np.zeros((m, 6 * len(dofs)))
        at = np.searchsorted(dofs, on)
        # over the thickness: two points carry ∫ 1, z, z² of a layer
        for sign in (-1.0, 1.0):
            z = o + sign * h / np.sqrt(12.0)
            weight = 0.5 * w * h
            r = x + z[:, None] * d - p.at
            R = _motions_of_a_section(r, warping, size)
            A += np.einsum("pik,pil,p->kl", R, R, weight)
            turn = _cross(z[:, None] * d)
            for b in range(N.shape[1]):
                both = np.concatenate([np.tile(np.eye(3), (len(x), 1, 1)), turn], axis=2) * N[:, b, None, None]
                part = np.einsum("pik,pil,p->pkl", R, both, weight)
                for c in range(6):
                    np.add.at(G.T, 6 * at[:, b] + c, part[:, :, c])
        scale = 1.0 / np.sqrt(A.diagonal())
        if np.linalg.cond(A * scale * scale[:, None]) > 1e10:
            raise ValueError(f"this piece of {shell} does not say how {a} turns")
        S = np.linalg.solve(A * scale * scale[:, None], G * scale[:, None]) * scale[:, None]
        numbers = np.concatenate([p.moves, p.turns, [] if size is None else [size[0]],
                                  (first + 6 * dofs[:, None] + np.arange(6)).ravel()]).astype(np.int64)
        return self._equations(np.concatenate([np.eye(m), -S], axis=1), numbers, f"{a} on a section of {shell}",
                               numbers[:m])

    def warping_on_face(self, a: tuple[str, int | str], solid: str, where: Any,
                        warping: Callable[[np.ndarray], np.ndarray]) -> JoinedStructure:
        """The member that ends at ``a`` warps with the facets ``where`` of a solid; ``warping`` as in :meth:`section`.
        The motion of the face as a whole is not passed on here: :meth:`tie` does that."""
        p, m, size = self.place(a), self._part(solid), self._warping_of(a)
        problem = getattr(m, "problem", None)
        if problem is None or getattr(m, "dim", 3) != 3:
            raise ValueError(f"{solid} is no solid on a mesh")
        f = m.facets(where)                                                                 # type: ignore[attr-defined]
        fg, _ = problem.facet_geometry(f, 2 * get(problem.mesh.ref.facet_element).degree + 2)
        R = _motions_of_a_section((fg.x - p.at).reshape(-1, 3), warping, size).reshape(*fg.x.shape, 7)
        A = np.einsum("fqik,fqil,fq->kl", R, R, fg.dS, optimize=True)
        G = np.einsum("fqik,qa,fq->kfai", R, fg.N, fg.dS, optimize=True).reshape(7, -1)
        scale = 1.0 / np.sqrt(A.diagonal())
        last = np.linalg.solve(A * scale * scale[:, None], np.eye(7)[6]) * scale * scale[6]
        dofs, at = np.unique(problem.facet_dofs(f), return_inverse=True)
        row = np.bincount(at.ravel(), last @ G, len(dofs))
        numbers = np.concatenate([[size[0]], self.first[solid] + dofs])
        return self._equations(np.concatenate([[1.0], -row])[None], numbers, f"warping of {a} on {solid}", numbers[:1])

    # ------------------------------------------------------------------------------------------ springs, masses, loads
    def spring(self, a: tuple[str, int | str], b: tuple[str, int | str] | None, stiffness: Mapping[str, float]
               ) -> JoinedStructure:
        """A spring between two places, or a place and the ground (``b`` None): ``ux … rz`` in global axes, acting at
        the middle between the two, so that it passes moments on complete."""
        odd = [k for k, v in stiffness.items() if k not in _MOTIONS or not v >= 0.0]
        if odd or not stiffness:
            raise ValueError(f"stiffness: {', '.join(_MOTIONS)} with values >= 0, got {dict(stiffness)}")
        k = np.diag([float(stiffness.get(m, 0.0)) for m in _MOTIONS])
        p = self.place(a)
        if b is None:
            self._to_ground = True
            self._add(self._K, p, np.eye(6)[:, :3 + len(p.turns)], k)
            return self
        q = self.place(b)
        mid = 0.5 * (p.at + q.at)
        J, dofs = [], []
        for v, sign in ((p, -1.0), (q, 1.0)):
            E = np.zeros((6, 3 + len(v.turns)))
            E[:3, :3] = np.eye(3)
            if len(v.turns):
                E[:3, 3:], E[3:, 3:] = _cross(mid - v.at), np.eye(3)
            J.append(sign * E)
            dofs.append(np.concatenate([v.moves, v.turns]))
        B = np.concatenate(J, axis=1)
        self._K.append((np.concatenate(dofs), B.T @ k @ B))
        return self

    def weight(self, a: tuple[str, int | str], mass: float, inertia: Any = 0.0) -> JoinedStructure:
        """A mass at a place; ``inertia``: about it, one number, three, or (3, 3)."""
        i = np.asarray(inertia, float)
        i = i if i.ndim == 2 else np.diag(np.broadcast_to(i, (3,)))
        if not mass >= 0.0 or i.shape != (3, 3) or np.linalg.eigvalsh(0.5 * (i + i.T)).min() < 0.0:
            raise ValueError("a mass and an inertia that are not negative")
        p = self.place(a)
        if i.any() and not len(p.turns):
            raise ValueError(f"{a} has no rotations: it takes a mass without inertia")
        M = np.zeros((6, 6))
        M[:3, :3], M[3:, 3:] = mass * np.eye(3), i
        self._add(self._M, p, np.eye(6)[:, :3 + len(p.turns)], M)
        return self

    @staticmethod
    def _add(to: list[tuple[np.ndarray, np.ndarray]], p: PlaceOfPart, B: np.ndarray, k: np.ndarray) -> None:
        to.append((np.concatenate([p.moves, p.turns]), B.T @ k @ B))

    def force(self, a: tuple[str, int | str], force: Any = None, moment: Any = None, case: str = "load"
              ) -> JoinedStructure:
        """A force and a moment at a place, beside the loads that the parts bring."""
        p, f = self.place(a), self._more.setdefault(str(case), np.zeros(self.n))
        f[p.moves] += np.zeros(3) if force is None else np.asarray(force, float)
        if moment is not None:
            if not len(p.turns):
                raise ValueError(f"{a} has no rotations: it takes no moment")
            f[p.turns] += np.asarray(moment, float)
        return self

    # ------------------------------------------------------------------------------------------ one structure
    @property
    def grounded(self) -> bool:
        return self._to_ground or any(p.grounded for p in self.parts.values())

    def unknowns(self) -> tuple[Unknowns, ...]:
        """Those of all parts; the owner of a group is the name of its part and of its point."""
        out = []
        for name, p in self.parts.items():
            for g in p.unknowns():
                owner = f"{name}: {g.owner}" if g.owner else name
                out.append(Unknowns(g.quantity, g.components, g.unit, g.places, g.first + self.first[name], g.step,
                                    owner))
        return tuple(out)

    def _sum(self, blocks: Sequence[sp.csr_matrix], more: list[tuple[np.ndarray, np.ndarray]]) -> sp.csr_matrix:
        A = sp.csr_matrix(sp.block_diag(blocks, format="csr"))
        for dofs, k in more:
            i, j = np.meshgrid(dofs, dofs, indexing="ij")
            A = A + sp.csr_matrix((k.ravel(), (i.ravel(), j.ravel())), shape=A.shape)
        return sp.csr_matrix(A)

    def stiffness(self) -> sp.csr_matrix:
        return self._sum([sp.csr_matrix(p.stiffness()) for p in self.parts.values()], self._K)

    def mass(self) -> sp.csr_matrix:
        return self._sum([sp.csr_matrix(p.mass()) for p in self.parts.values()], self._M)

    def loads(self) -> tuple[list[str], np.ndarray]:
        got = {k: p.loads() for k, p in self.parts.items()}
        names = [c for v, F in got.values() for i, c in enumerate(v) if F[:, i].any()] + list(self._more)
        names = list(dict.fromkeys(names)) or ["load"]
        out = np.zeros((self.n, len(names)))
        for k, (v, F) in got.items():
            for i, c in enumerate(v):
                if c in names:
                    out[self.first[k]:self.first[k] + len(F), names.index(c)] += F[:, i]
        for c, f in self._more.items():
            out[:, names.index(c)] += f
        return names, out

    def reduce(self, cases: Sequence[str]) -> Reduction:
        """The conditions of the parts first, then the connections in what these leave free."""
        own = {k: p.reduce(cases) for k, p in self.parts.items()}
        wide = max(r.u0.shape[1] for r in own.values())
        T = sp.csr_matrix(sp.block_diag([r.T for r in own.values()], format="csr"))
        u0 = np.concatenate([np.broadcast_to(r.u0, (r.n, wide)) for r in own.values()])
        masters = np.concatenate([self.first[k] + r.masters for k, r in own.items()])
        universe = np.concatenate([self.first[k] + r.universe for k, r in own.items()])
        C0 = sp.block_diag([r.C_used if r.C_used.shape[0] else sp.csr_matrix((0, r.n)) for r in own.values()],
                           format="csr")
        d0 = np.concatenate([np.broadcast_to(r.d_used, (r.C_used.shape[0], wide)) if r.C_used.shape[0]
                             else np.zeros((0, wide)) for r in own.values()])
        labels = [f"{k}: {v}" for k, r in own.items() for v in r.labels]
        if not self._rows:
            slaves = np.setdiff1d(universe, masters)
            return Reduction(self.n, universe, masters, slaves, T, u0, all(r.pure_selection for r in own.values()),
                             sp.csr_matrix(C0), d0, labels, list(range(C0.shape[0])))
        C = sp.csr_matrix(sp.vstack([a for a, _ in self._rows], format="csr"))
        names = [f"{v} {i}" for a, v in self._rows for i in range(a.shape[0])]
        R = sp.csr_matrix(C @ T)
        R.data[np.abs(R.data) < 1e-14 * float(np.abs(R.data).max(initial=0.0))] = 0.0
        R.eliminate_zeros()
        lead = np.flatnonzero(np.isin(masters, np.concatenate(self._follow)))
        red = LinearConstraints(R, -np.asarray(C @ u0), names).eliminate(np.arange(len(masters)), redundant="drop",
                                                                        lead=lead)
        T2 = sp.csr_matrix(T @ red.T)
        z0 = np.broadcast_to(red.u0, (len(masters), wide))
        kept = [int(i) for i in red.rows]
        free = masters[red.masters]
        return Reduction(self.n, universe, free, np.setdiff1d(universe, free), T2, np.asarray(T @ z0) + u0, False,
                         sp.csr_matrix(sp.vstack([C0, C[kept]], format="csr")),
                         np.concatenate([d0, np.zeros((len(kept), wide))]), labels + [names[i] for i in kept],
                         list(range(C0.shape[0] + len(kept))), [int(i) for i in red.dropped])

    def fingerprint(self) -> str:
        return digest({"parts": {k: p.fingerprint() for k, p in self.parts.items()},
                       "joints": [{"C": a, "label": v} for a, v in self._rows],
                       "springs": [[d, k] for d, k in self._K], "masses": [[d, k] for d, k in self._M],
                       "forces": self._more})

    def modes(self, k: int = 6) -> tuple[np.ndarray, np.ndarray]:
        """The lowest natural frequencies in Hz (tonne, mm, s) and their shapes (n, k)."""
        s = structural_model(self)
        f = Factorization(s.K, "spd")
        lam, Z = lowest_modes(s.K, s.M, lambda b: f.solve(b).reshape(-1), k)
        return np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi), s.on_all(Z)

    def values(self, solution: StaticSolution, part: str, quantity: str = "displacement", case: str | None = None,
               owner: str = "") -> np.ndarray:
        """(places, components) of a quantity in one part."""
        return solution.values(quantity, case, f"{part}: {owner}" if owner else part)
