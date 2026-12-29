"""Triangles for shells: three nodes with six unknowns each (``docs/foundations/prereg/GP_G9a_triangle_shell.md``).

The kinematics, the sections, the ply axes, the directors and the drilling term are those of
:class:`~toporlogy.fem.laminated_shell.LaminatedShell`, whose cells have four nodes. The two can share nodes: both have
the displacement and the rotation vector of a node in global axes for unknowns. Membrane strains and curvatures are
constant in a triangle. The transverse shear strains γ_r = X,r·φ + d·u,r and γ_s = X,s·φ + d·u,s are interpolated.

* ``shear="mitc3+"`` (Lee, Lee and Bathe 2014): the rotation gets a bubble f = 27 r s (1 − r − s) with two amplitudes
  that are eliminated in the cell, and with values at (A) (⅙, ⅔), (B) (⅔, ⅙), (C) (⅙, ⅙)

      γ_r = ⅔ (γ_r − ½ γ_s)(B) + ⅓ (γ_r + γ_s)(C) + c (s − ⅓) ,
      γ_s = ⅔ (γ_s − ½ γ_r)(A) + ⅓ (γ_r + γ_s)(C) − c (r − ⅓) ,
      c = γ_s(E) − γ_r(D) − γ_s(F) + γ_r(F) ,

  D, E, F: from the centre a small way (d = 10⁻⁴) towards the middles of the edges.
* ``shear="mitc3"`` (Lee and Bathe 2004), the control: γ_r = γ_r(½, 0) + c s, γ_s = γ_s(0, ½) − c r with c from the
  middles of the edges, so that the strain along each edge is that of its middle. It locks in thin plates whose
  diagonals all go the same way.

A triangle is the poorer cell. It is stiff when it is bent in its own plane, because it has a constant strain only, and
in a coarse mesh it bends stiffer than a quadrilateral. It is here for the corners of meshes and for the models of other
programs.

:class:`SixNodeShell` is made for models of other programs too: the membrane strain is that of the quadratic field of
the six nodes, curvatures and transverse shear are those of the four small triangles between them. So the wall bends in
its own plane as a quadratic cell does, and out of it without locking, as four linear ones.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from functools import cached_property
from typing import Any, Self

import numpy as np
import scipy.sparse as sp

from toporlogy.core.digest import digest
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.cells import cell_kind
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.shell import DRILL
from toporlogy.fem.structure import Unknowns
from toporlogy.references import cite

__all__ = ["TRIANGLE_SHEARS", "SixNodeShell", "SurfaceCells", "TriangleShell", "smooth_directors"]

TRIANGLE_SHEARS = ("mitc3+", "mitc3")
_AT = np.array([[1.0, 1.0], [4.0, 1.0], [1.0, 4.0]]) / 6.0
_D = np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
_NEAR = 1e-4


def smooth_directors(points: np.ndarray, cells: Mapping[str, np.ndarray], crease: float = 30.0
                     ) -> dict[str, np.ndarray]:
    """{kind: (m, corners, 3)} directors of a surface of triangles and quadrilaterals: at every corner the mean normal
    of the cells around its node whose own normals are within ``crease`` degrees, weighted with their angles there."""
    X, node, owner, normal, angle, own, shape = np.asarray(points, float), [], [], [], [], [], {}
    m = 0
    for k, c in cells.items():
        P = X[np.asarray(c)]
        n = P.shape[1]
        a, b = np.roll(P, -1, axis=1) - P, np.roll(P, 1, axis=1) - P
        v = np.cross(a, b)
        size = np.linalg.norm(v, axis=2)
        if not (size > 1e-12 * np.linalg.norm(a, axis=2) * np.linalg.norm(b, axis=2)).all():
            raise kn.DegenerateElementError(f"a {k} cell of the shell has a corner without area", np.zeros(0, np.int64))
        mid = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]) if n == 3 else np.cross(P[:, 2] - P[:, 0],
                                                                                    P[:, 3] - P[:, 1])
        node.append(np.asarray(c).ravel())
        owner.append(np.repeat(np.arange(m, m + len(P)), n))
        normal.append((v / size[:, :, None]).reshape(-1, 3))
        angle.append(np.arctan2(size, np.einsum("eci,eci->ec", a, b)).ravel())
        own.append(mid / np.linalg.norm(mid, axis=1)[:, None])
        shape[k] = (len(P), n)
        m += len(P)
    at, of, N, w, C = (np.concatenate(v) for v in (node, owner, normal, angle, own))
    order = np.argsort(at, kind="stable")
    count = np.bincount(at)
    first = np.cumsum(count) - count
    k = count[at[order]]
    i = np.repeat(order, k)
    j = order[np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k) + np.repeat(first[at[order]], k)]
    ok = np.einsum("pi,pi->p", C[of[i]], C[of[j]]) >= np.cos(np.deg2rad(crease))
    out = np.zeros_like(N)
    np.add.at(out, i[ok], w[j[ok], None] * N[j[ok]])
    out /= np.linalg.norm(out, axis=1)[:, None]
    ends = np.cumsum([p * q for p, q in shape.values()])[:-1]
    return {q: v.reshape(*shape[q], 3) for q, v in zip(shape, np.split(out, ends), strict=True)}


class SurfaceCells:
    """What shells of any cell have in common: a surface of ``points`` (n, 3) with ``cells`` (m, k), six unknowns for
    each point, sections, supports and loads. The class that has it gives ``_share`` (m, k), ∫ N dA, and ``_push``
    (m, k, 3), ∫ N n dA."""

    kind = "spd"
    grounded = False
    _share: np.ndarray
    _push: np.ndarray

    def __init__(self, points: Any, cells: Any, corners: int, sections: LaminateSection | Sequence[LaminateSection],
                 section_of: Any) -> None:
        self.points, self.cells = np.asarray(points, float), np.asarray(cells, np.int64)
        if self.cells.ndim != 2 or self.cells.shape[1] != corners or not len(self.cells):
            raise ValueError(f"cells: (m, {corners}) rows of points, got {self.cells.shape}")
        m = len(self.cells)
        self.sections = (sections,) if isinstance(sections, LaminateSection) else tuple(sections)
        self.section_of = np.broadcast_to(np.asarray(0 if section_of is None else section_of, np.int64), (m,)).copy()
        self.n = 6 * len(self.points)
        self.edof = (6 * self.cells[:, :, None] + np.arange(6)).reshape(m, 6 * corners)
        self.C = np.stack([s.matrix for s in self.sections])[self.section_of]
        self._cases: dict[str, np.ndarray] = {}
        self._held: dict[int, float] = {}

    def _assembled(self, Ke: np.ndarray) -> sp.csr_matrix:
        K = Pattern(self.edof, (self.n, self.n)).assemble(0.5 * (Ke + Ke.transpose(0, 2, 1)))
        return sp.csr_matrix(K)

    def _inertia(self) -> np.ndarray:
        rows = [s.mass for s in self.sections]
        if any(v is None for v in rows):
            raise ValueError("a ply has no density")
        return np.stack([np.asarray(v, float) for v in rows if v is not None])[self.section_of]

    def unknowns(self) -> tuple[Unknowns, ...]:
        return (Unknowns("displacement", ("x", "y", "z"), "length", self.points, 0, 6),
                Unknowns("rotation", ("x", "y", "z"), "1", self.points, 3, 6))

    def fix(self, nodes: Any, components: Sequence[int] = range(6), value: float = 0.0) -> Self:
        for k in np.asarray(nodes, np.int64).tolist():
            for c in components:
                self._held[6 * k + c] = float(value)
        return self

    def _spread(self, F: np.ndarray, case: str, on: np.ndarray) -> Self:
        """Forces (cells, nodes, 3)."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        np.add.at(f, 6 * self.cells[on][:, :, None] + np.arange(3), F)
        return self

    def traction(self, t: Any, case: str = "load", cells: Any = None) -> Self:
        """Force per area on the reference surface: (3,) or (cells, 3) in global axes."""
        on = np.arange(len(self.cells)) if cells is None else np.asarray(cells, np.int64)
        q = np.broadcast_to(np.asarray(t, float), (len(on), 3))
        return self._spread(self._share[on][:, :, None] * q[:, None], case, on)

    def pressure(self, p: Any, case: str = "load", cells: Any = None) -> Self:
        """Along the normals: positive pushes towards the side that they point to."""
        on = np.arange(len(self.cells)) if cells is None else np.asarray(cells, np.int64)
        q = np.broadcast_to(np.asarray(p, float), (len(on),))
        return self._spread(self._push[on] * q[:, None, None], case, on)

    def force(self, nodes: Any, value: Any, case: str = "load") -> Self:
        """Force and moment (6,) at every one of the nodes."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k in np.asarray(nodes, np.int64).ravel().tolist():
            f[6 * k:6 * k + 6] += np.asarray(value, float)
        return self

    def loads(self) -> tuple[list[str], np.ndarray]:
        if not self._cases:
            return ["load"], np.zeros((self.n, 1))
        return list(self._cases), np.stack(list(self._cases.values()), axis=1)

    def reduce(self, cases: Sequence[str]) -> Reduction:
        dofs = np.array(sorted(self._held), np.int64)
        return LinearConstraints.fix(self.n, dofs, np.array([self._held[d] for d in dofs.tolist()])).eliminate(
            np.unique(self.edof))

    def _own(self) -> dict[str, Any]:
        """What else belongs to the digest."""
        return {}

    def fingerprint(self) -> str:
        names, F = self.loads()
        return digest({"points": self.points, "cells": self.cells, "C": self.C, "cases": names, "F": F,
                       "held": [[k, v] for k, v in sorted(self._held.items())], **self._own(),
                       "mass": [None if s.mass is None else np.asarray(s.mass) for s in self.sections]})


@cite("lee_bathe_2004", note="interpolation of the transverse shear in the triangle")
@cite("lee_lee_bathe_2014", note="bubble and interpolation of the transverse shear of the default")
class TriangleShell(SurfaceCells):
    """``points`` (n, 3) of the whole surface, ``triangles`` (m, 3) rows of them; ``sections``, ``section_of``, ``axis``
    and ``drill`` as in :class:`~toporlogy.fem.laminated_shell.LaminatedShell`; ``directors`` (m, 3, 3), default
    :func:`smooth_directors`. A :class:`~toporlogy.fem.structure.LinearStructure` over all points; those that belong to
    no triangle have no stiffness."""

    def __init__(self, points: Any, triangles: Any, sections: LaminateSection | Sequence[LaminateSection],
                 section_of: Any = None, axis: Any = (1.0, 0.0, 0.0), directors: Any = None, shear: str = "mitc3+",
                 drill: float = DRILL) -> None:
        if shear not in TRIANGLE_SHEARS:
            raise ValueError(f"shear: {' | '.join(TRIANGLE_SHEARS)}, got {shear!r}")
        super().__init__(points, triangles, 3, sections, section_of)
        m = len(self.cells)
        self.directors = smooth_directors(self.points, {"T3": self.cells})["T3"] if directors is None else \
            np.asarray(directors, float)
        self.drill = float(drill)
        X = self.points[self.cells]
        t = np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]], axis=1)
        v = np.cross(t[:, 0], t[:, 1])
        size = np.linalg.norm(v, axis=1)
        kn.check_jacobian(size[:, None], np.einsum("eai,eai->e", t, t), what=" of the shell")
        self.area, e3 = 0.5 * size, v / size[:, None]
        a = np.broadcast_to(np.asarray(axis, float), (m, 3))
        e1 = a - np.einsum("ei,ei->e", a, e3)[:, None] * e3
        long = np.linalg.norm(e1, axis=1)
        if not (long > 1e-3 * np.linalg.norm(a, axis=1)).all():
            raise ValueError("the reference axis of the plies is normal to the surface; give another one")
        e1 /= long[:, None]
        self.frames = np.stack([e1, np.cross(e3, e1), e3], axis=1)
        J = np.einsum("eai,ebi->eab", t, self.frames[:, :2])
        self._inv, self._t = np.linalg.inv(J), t
        g = np.einsum("eab,bn->ean", self._inv, _D)                                        # N,x and N,y
        self._flat = self._constant(g)
        self.shear, self._g = shear, g
        spin = 0.5 * (g[:, 0, :, None] * self.frames[:, 1, None] - g[:, 1, :, None] * self.frames[:, 0, None])
        beside = np.array([s.offset for s in self.sections])[self.section_of]
        dd = np.einsum("ean,eni->eai", g, self.directors)
        lean = 0.5 * (np.cross(dd[:, 0], self.frames[:, 1]) - np.cross(dd[:, 1], self.frames[:, 0]))
        self.Bd = np.zeros((m, 3, 18))                    # as in LaminatedShell: against the spin of u + offset φ
        for q, (r, s) in enumerate(_AT):
            for i, N in enumerate((1.0 - r - s, r, s)):
                self.Bd[:, q, 6 * i:6 * i + 3] = -spin[:, i]
                self.Bd[:, q, 6 * i + 3:6 * i + 6] = N * e3 + beside[:, None] * (
                    N * lean - np.cross(self.directors[:, i], spin[:, i]))
        self._share = np.repeat(self.area[:, None] / 3.0, 3, axis=1)
        self._push = self._share[:, :, None] * e3[:, None]

    # ------------------------------------------------------------------------------------------ the cell
    def _constant(self, g: np.ndarray) -> np.ndarray:
        """Rows of membrane strains and curvatures (m, 6, 18)."""
        e, d = (self.frames[:, 0], self.frames[:, 1]), self.directors
        dd = np.einsum("ean,eni->eai", g, d)
        B = np.zeros((len(d), 6, 18))
        for i in range(3):
            u, r = slice(6 * i, 6 * i + 3), slice(6 * i + 3, 6 * i + 6)
            gx, gy = g[:, 0, i, None], g[:, 1, i, None]
            r1, r2 = np.cross(d[:, i], e[0]), np.cross(d[:, i], e[1])
            B[:, 0, u], B[:, 1, u], B[:, 2, u] = gx * e[0], gy * e[1], gy * e[0] + gx * e[1]
            B[:, 3, u], B[:, 4, u], B[:, 5, u] = gx * dd[:, 0], gy * dd[:, 1], gy * dd[:, 0] + gx * dd[:, 1]
            B[:, 3, r], B[:, 4, r], B[:, 5, r] = gx * r1, gy * r2, gy * r1 + gx * r2
        return B

    def _covariant(self, r: float, s: float, k: int) -> np.ndarray:
        """γ_r (k = 0) or γ_s of the plain field at a point, (m, 20): the last two for the bubble along e₁, e₂."""
        N, f = np.array([1.0 - r - s, r, s]), 27.0 * r * s * (1.0 - r - s)
        d = np.einsum("n,eni->ei", N, self.directors)
        out = np.zeros((len(d), 20))
        for i in range(3):
            out[:, 6 * i:6 * i + 3] = _D[k, i] * d
            out[:, 6 * i + 3:6 * i + 6] = N[i] * np.cross(self.directors[:, i], self._t[:, k])
        out[:, 18:] = f * np.einsum("ei,eai->ea", self._t[:, k], self.frames[:, :2])
        return out

    def _shear_field(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """γ_r = a + c s, γ_s = b − c r as rows (m, 20)."""
        g = self._covariant
        if self.shear == "mitc3":
            a, b = g(0.5, 0.0, 0), g(0.0, 0.5, 1)
            return a, b, b - a - g(0.5, 0.5, 1) + g(0.5, 0.5, 0)
        t, h, near = 1.0 / 3.0, 1.0 / 6.0, _NEAR
        both = (g(h, h, 0) + g(h, h, 1)) / 3.0
        c = g(t - 2 * near, t + near, 1) - g(t + near, t - 2 * near, 0) - g(t + near, t + near, 1) + g(
            t + near, t + near, 0)
        return (2.0 * g(4 * h, h, 0) - g(4 * h, h, 1)) / 3.0 + both - c / 3.0, \
            (2.0 * g(h, 4 * h, 1) - g(h, 4 * h, 0)) / 3.0 + both + c / 3.0, c

    def _strains(self, r: float, s: float, field: tuple[np.ndarray, np.ndarray, np.ndarray]) -> np.ndarray:
        """(m, 8, 20)."""
        a, b, c = field
        df = 27.0 * np.array([s * (1.0 - 2.0 * r - s), r * (1.0 - r - 2.0 * s)])
        fx = np.einsum("eab,b->ea", self._inv, df)
        own = np.zeros((len(a), 6, 2))
        own[:, 3, 0], own[:, 4, 1], own[:, 5, 0], own[:, 5, 1] = fx[:, 0], fx[:, 1], fx[:, 1], fx[:, 0]
        return np.concatenate([np.concatenate([self._flat, own], axis=2),
                               self._inv @ np.stack([a + s * c, b - r * c], axis=1)], axis=1)

    @cached_property
    def _cells(self) -> tuple[np.ndarray, np.ndarray]:
        """Stiffness (m, 18, 18) without the drilling term, and the amplitudes (m, 2, 18) of the bubble."""
        q, field = rule("tri", 5), self._shear_field()
        B = np.stack([self._strains(r, s, field) for r, s in q.points.tolist()], axis=1)
        K = kn.btcb(B, self.C, 2.0 * self.area[:, None] * q.weights)
        if self.shear == "mitc3":
            return K[:, :18, :18], np.zeros((len(K), 2, 18))
        amp = -np.linalg.solve(K[:, 18:, 18:], K[:, 18:, :18])
        return K[:, :18, :18] + K[:, :18, 18:] @ amp, amp

    # ------------------------------------------------------------------------------------------ the structure
    def stiffness(self) -> sp.csr_matrix:
        w = np.repeat(self.area[:, None] / 3.0, 3, axis=1)
        spin = kn.btcb(self.Bd[:, :, None, :], (self.drill * self.C[:, 2, 2])[:, None, None], w)
        return self._assembled(self._cells[0] + spin)

    def mass(self, factor: Any = 1.0) -> sp.csr_matrix:
        """Consistent, with the rotary inertia of the sections; ``factor``: one or (cells,)."""
        I = self._inertia() * np.broadcast_to(np.asarray(factor, float), (len(self.cells),))[:, None]
        M = np.zeros((len(self.area), 18, 18))
        for r, s in _AT:
            U, P = np.zeros((len(I), 3, 18)), np.zeros((len(I), 3, 18))
            for i, N in enumerate((1.0 - r - s, r, s)):
                U[:, :, 6 * i:6 * i + 3] = N * np.eye(3)
                P[:, :, 6 * i + 3:6 * i + 6] = N * np.cross(np.eye(3)[None], self.directors[:, i, None]
                                                            ).transpose(0, 2, 1)
            uu, up, pp = (np.einsum("eia,eib->eab", a, b) for a, b in ((U, U), (U, P), (P, P)))
            M += (self.area / 3.0)[:, None, None] * (I[:, 0, None, None] * uu + I[:, 1, None, None] * (
                up + up.transpose(0, 2, 1)) + I[:, 2, None, None] * pp)
        return self._assembled(M)

    def _own(self) -> dict[str, Any]:
        return {"directors": self.directors, "frames": self.frames, "drill": self.drill, "shear": self.shear}

    def resultants(self, u: Any) -> np.ndarray:
        """(m, 8) N_x N_y N_xy M_x M_y M_xy Q_x Q_y at the middles of the triangles, in their ply axes."""
        v = np.asarray(u, float)[self.edof]
        v = np.concatenate([v, np.einsum("eij,ej->ei", self._cells[1], v)], axis=1)
        e = np.einsum("eij,ej->ei", self._strains(1.0 / 3.0, 1.0 / 3.0, self._shear_field()), v)
        return np.asarray(np.einsum("eij,ej->ei", self.C, e))


class SixNodeShell(SurfaceCells):
    """``cells`` (m, 6): corners, then the middles of the edges 1-2, 2-3, 3-1 (notes of the module). The other arguments
    are those of :class:`TriangleShell`; ``directors`` (m, 6, 3)."""

    PIECES = ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5))

    def __init__(self, points: Any, cells: Any, sections: LaminateSection | Sequence[LaminateSection],
                 section_of: Any = None, axis: Any = (1.0, 0.0, 0.0), directors: Any = None, drill: float = DRILL
                 ) -> None:
        super().__init__(points, cells, 6, sections, section_of)
        m, pieces = len(self.cells), np.array(self.PIECES)
        small = self.cells[:, pieces].reshape(-1, 3)
        way = np.broadcast_to(np.asarray(axis, float), (m, 3))
        if directors is None:
            d = smooth_directors(self.points, {"T3": small})["T3"]
        else:
            d = np.asarray(directors, float)[:, pieces].reshape(-1, 3, 3)
        self.small = TriangleShell(self.points, small, self.sections, np.repeat(self.section_of, 4),
                                   np.repeat(way, 4, axis=0), d, drill=drill)
        self.axis, self.drill = way, float(drill)
        self.area = self.small.area.reshape(m, 4).sum(axis=1)
        share, push = np.zeros((m, 4, 6)), np.zeros((m, 4, 6, 3))
        for k, p in enumerate(pieces):                                                # loads as on the four small ones
            share[:, k, p] = self.small._share.reshape(m, 4, 3)[:, k]
            push[:, k, p] = self.small._push.reshape(m, 4, 3, 3)[:, k]
        self._share, self._push = share.sum(axis=1), push.sum(axis=1)

    def _membrane(self, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(m, 3, 36): the strains of the quadratic field at a point, along the ply axes there; (m,): the area of the
        curved cell there for one of the reference."""
        ref = cell_kind("T6")
        dN, X = ref.grad(xi[None])[0], self.points[self.cells]
        T = np.einsum("na,eni->eai", dN, X)
        e3 = np.cross(T[:, 0], T[:, 1])
        size = np.linalg.norm(e3, axis=1)
        e3 /= size[:, None]
        e1 = self.axis - np.einsum("ei,ei->e", self.axis, e3)[:, None] * e3
        e1 /= np.linalg.norm(e1, axis=1)[:, None]
        e2 = np.cross(e3, e1)
        g = np.einsum("eab,nb->ean", np.linalg.inv(np.einsum("eai,ebi->eab", T, np.stack([e1, e2], axis=1))), dN)
        B = np.zeros((len(X), 3, 36))
        for i in range(6):
            u, gx, gy = slice(6 * i, 6 * i + 3), g[:, 0, i, None], g[:, 1, i, None]
            B[:, 0, u], B[:, 1, u], B[:, 2, u] = gx * e1, gy * e2, gy * e1 + gx * e2
        return B, size

    @cached_property
    def _whole(self) -> np.ndarray:
        """(m, 36, 36). The membrane strains are summed with the weights of the flat pieces like the rest; one constant
        for each cell makes their sum that of the curved cell, or a middle node beside the middle would break the patch
        test."""
        m, t, q = len(self.cells), self.small, rule("tri", 5)
        field, corners = t._shear_field(), cell_kind("T6").nodes
        spin = kn.btcb(t.Bd[:, :, None, :], (t.drill * t.C[:, 2, 2])[:, None, None],
                       np.repeat(t.area[:, None] / 3.0, 3, axis=1)).reshape(m, 4, 18, 18)
        B = np.stack([t._strains(r, s, field) for r, s in q.points.tolist()], axis=1).reshape(m, 4, -1, 8, 20)
        w = 2.0 * t.area.reshape(m, 4)[:, :, None] * q.weights                                    # of the flat pieces
        R = np.stack([np.ones(len(q.weights)) - q.points.sum(axis=1), *q.points.T], axis=1)
        flat = [self._membrane(x) for p in self.PIECES for x in R @ corners[list(p)]]
        S = np.stack([a for a, _ in flat], axis=1).reshape(m, 4, -1, 3, 36)
        true = np.stack([a for _, a in flat], axis=1).reshape(m, 4, -1) * 0.25 * q.weights         # of the curved cell
        S = S + (np.einsum("ekq,ekqij->eij", true - w, S) / self.area[:, None, None])[:, None, None]
        K = np.zeros((m, 36, 36))
        for k, p in enumerate(self.PIECES):
            at = np.append((6 * np.array(p)[:, None] + np.arange(6)).ravel(), [36, 37])
            b = np.zeros((m, len(q.weights), 8, 38))
            for j in range(len(q.weights)):
                b[:, j][:, :, at] = B[:, k, j]
                b[:, j, :3] = 0.0
            b[:, :, :3, :36] = S[:, k]
            A = kn.btcb(b, self.C, w[:, k])
            K += A[:, :36, :36] - A[:, :36, 36:] @ np.linalg.solve(A[:, 36:, 36:], A[:, 36:, :36])
            K[np.ix_(np.arange(m), at[:18], at[:18])] += spin[:, k]
        return K

    def stiffness(self) -> sp.csr_matrix:
        return self._assembled(self._whole)

    def mass(self, factor: Any = 1.0) -> sp.csr_matrix:
        """That of the four small triangles; ``factor``: one or (cells,)."""
        return self.small.mass(np.repeat(np.broadcast_to(np.asarray(factor, float), (len(self.cells),)), 4))

    def _own(self) -> dict[str, Any]:
        return {"directors": self.small.directors, "axis": self.axis, "drill": self.drill, "nodes": 6}
