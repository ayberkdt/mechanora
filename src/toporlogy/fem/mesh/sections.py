"""What a cut through a part and a line through its wall carry (``docs/foundations/prereg/FD_T01_linear_parts.md``).

**A cut** is the plane through ``at`` with the normal n. :func:`section_forces` gives the force and the moment that the
part behind it exerts on the part before it. They are not summed up on the plane. With a function χ that falls from 1
before the plane to 0 behind it, over about one layer of cells on each side, and a rigid motion r (a shift or a turn),

    F · r = −∫ σ : ∇(χ r) dV .

With χ r taken at the nodes this is the balance of the part before the cut: F and M belong to the loads and supports on
one side up to rounding, on any mesh, whatever the error of a single stress is. It is the mean over the layer:

* The layer stops before the next support or load on a face across n, and before one that ends there, because the force
  changes there at once. On such a face there is no force in the cut, but one before and one behind it: refused.
* Loads along the part (weight, a pressure on its side) count with their share before the plane. M then differs from the
  value at the plane by at most w h² / 6 (w: load per length, h: thickness of the layer on one side), N and V not at all
  if the layer is even. :attr:`SectionForces.offset` tells how far its middle is from the plane.

Area, centroid and moments of inertia of the cut come from ∇χ alone. Where the plane meets several branches of a part,
``cells`` picks one.

Axes as for a :class:`~toporlogy.fem.frame.Frame`: x along n, y the part of ``up`` across n, z = x × y; N is positive in
tension. In the plane there are N, V, M; a body of revolution is cut across its axis and has N of the whole turn.

**A line** from A to B through a wall. :func:`linearized` splits the stresses along it into a mean (*membrane*), the
part that is linear through the wall (*bending*), and the rest (*peak*). At a notch the largest stress depends on the
mesh, and at a sharp corner it has no value at all; the linear part has one there, too. In a part in the plane and in a
body of revolution the stress along the wall and the shear through it are taken from the forces that pass through the
wall, as in a cut (:attr:`LineStress.balanced`), so they are as good beside a sharp corner as elsewhere. The other
components, and all of them in space, are integrals of the stress along the line. If the line starts in a sharp corner
these converge slowly, with cells of size h as h^0.54, and :func:`linearized` has a second way to do them that shows
about how far they are off.

In a body of revolution the stress along the wall acts on a cone whose outer side is longer, so its mean and
its bending are weighed with the radius; the axis of bending then lies t² cos φ / (12 R) outside the middle, φ being the
angle of the line with the radius. Bending is taken of the two normal stresses along the wall and the shear between
them, not of the components that belong to the direction through the wall, as the rules for pressure vessels do (ASME
VIII-2, Annex 5-A, known here from descriptions only).
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.locate import Location, locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.quadrature import QuadratureRule
from toporlogy.fem.mesh.recovery import RecoveredStress, recover_stress

__all__ = ["LineStress", "SectionForces", "layer_of", "linearized", "points_through", "section_forces",
           "stress_at_points", "stress_tensor"]

_ACROSS = 0.87                                             # cos 30°: a face with a normal that near to n lies across it
_CORNER = 0.5445                                  # stresses at an inner corner of 90° grow as r^(λ − 1), sin(3πλ/2) = λ
_PAIRS = {3: ((0, 0), (1, 1), (0, 1)), 4: ((0, 0), (1, 1), (2, 2), (0, 1)),
          6: ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))}


def stress_tensor(s: np.ndarray, plane: str = "stress", nu: Any = 0.3) -> np.ndarray:
    """(…, 3, 3) from Voigt stresses (…, 3, 4 or 6). Of three in plane strain σ_zz = ν (σ_xx + σ_yy), which holds for an
    elastic part that is not heated."""
    T = np.zeros((*s.shape[:-1], 3, 3))
    for k, (i, j) in enumerate(_PAIRS[s.shape[-1]]):
        T[..., i, j] = T[..., j, i] = s[..., k]
    if s.shape[-1] == 3 and plane == "strain":
        T[..., 2, 2] = nu * (s[..., 0] + s[..., 1])
    return T


def _direction(v: Any) -> np.ndarray:
    """(3,) of an axis letter or of a vector in the plane or in space."""
    if isinstance(v, str):
        if v not in ("x", "y", "z"):
            raise ModelError(f"a direction is x, y, z or a vector, got {v!r}")
        return np.eye(3)["xyz".index(v)]
    a = np.atleast_1d(np.asarray(v, float))
    if a.ndim != 1 or len(a) not in (2, 3) or not np.isfinite(a).all():
        raise ModelError(f"a direction is x, y, z or a vector, got {v!r}")
    return np.pad(a, (0, 3 - len(a)))


def _axes(n: Any, up: Any, dim: int) -> np.ndarray:
    """(3, 3) rows x, y, z of a cut."""
    e = _direction(n)
    size = float(np.linalg.norm(e))
    if not size > 0.0 or (dim == 2 and e[2] != 0.0):
        raise ModelError(f"the normal of a cut is x, y{', z' if dim == 3 else ''} or a vector in {dim} dimensions")
    e = e / size
    if dim == 2:
        return np.array([e, [-e[1], e[0], 0.0], [0.0, 0.0, 1.0]])
    u = _direction(up if up is not None else "x" if abs(e[2]) > 0.999 else "z")
    y = u - (u @ e) * e
    if np.linalg.norm(y) <= 1e-6 * np.linalg.norm(u):
        raise ModelError("up is along the normal of the cut")
    y = y / np.linalg.norm(y)
    return np.stack([e, y, np.cross(e, y)])


@dataclass(frozen=True)
class SectionForces:
    """``force`` and ``moment`` (3,) about ``about`` in global axes; ``axes`` rows x (normal), y, z; ``area``,
    ``centroid`` (3,) and ``inertia`` ∫(x − c)(x − c)ᵀ (3, 3) of the cut; ``offset`` of the layer from the plane along
    the normal; ``width`` of the layer; ``dim`` 2 or 3, ``around`` for a body of revolution."""

    force: np.ndarray
    moment: np.ndarray
    about: np.ndarray
    axes: np.ndarray
    area: float
    centroid: np.ndarray
    inertia: np.ndarray
    offset: float
    width: float
    dim: int
    around: bool = False

    @property
    def names(self) -> tuple[str, ...]:
        return ("N",) if self.around else ("N", "V", "M") if self.dim == 2 else ("N", "Vy", "Vz", "T", "My", "Mz")

    @property
    def values(self) -> np.ndarray:
        """The section forces by their :attr:`names`, in the axes of the cut."""
        F, M = self.axes @ self.force, self.axes @ self.moment
        return np.concatenate([F, M]) if self.dim == 3 else F[:1] if self.around else np.array([F[0], F[1], M[2]])


def _carried(solution: ModelSolution, case: str | None, pick: np.ndarray, chi: np.ndarray, o: np.ndarray
             ) -> tuple[np.ndarray, kn.Geometry, np.ndarray]:
    """((6,) −∫ σ : ∇(χ r) dV for the shifts and the turns about ``o``, geometry of the cells ``pick``, weights)."""
    m = solution.model
    if solution.large:
        raise ModelError("a cut takes the forces at their places before the deformation; with large displacements that "
                         "is not where they act")
    dim, X = m.dim, m.mesh.points[m.mesh.cells[pick]]
    g = m.problem.at(m.problem.geom.rule, pick)                        # the rule with which the stresses are in balance
    w = g.dV * (m.thickness if dim == 2 else 1.0)
    arm = np.pad(X, ((0, 0), (0, 0), (0, 3 - dim))) - o                                             # (cells, nodes, 3)
    turns = np.stack([np.cross(e, arm) for e in np.eye(3)], axis=-1)
    motions = np.concatenate([np.broadcast_to(np.eye(3), (*arm.shape[:2], 3, 3)), turns], axis=-1)[:, :, :dim]
    T = stress_tensor(solution.stress(case, geometry=g, cells=pick))
    G = np.einsum("ea,eaij,eqak->eqikj", chi, motions, g.dNdx)
    Q = -np.einsum("eqik,eqikj,eq->j", T[..., :dim, :dim], G, w)
    if m.around:                                                                      # a shift outwards stretches rings
        out = np.einsum("ea,eaj,qa->eqj", chi, motions[:, :, 0], g.N)
        Q -= np.einsum("eq,eqj,eq->j", T[..., 2, 2] / g.x[..., 0], out, w)
    return Q, g, w


def section_forces(solution: ModelSolution, at: Any, normal: Any, case: str | None = None, cells: Any = None,
                   about: Any = None, up: Any = None, width: float | None = None) -> SectionForces:
    """See the module notes. ``cells``: numbers of cells, a region of the mesh or a function of their middles;
    ``about``: the point of the moments (default the centroid of the cut); ``width``: half the thickness of the layer
    (default the size of the cells that the plane cuts)."""
    m = solution.model
    dim = m.dim
    axes, pick, chi, offered = layer_of(m, at, normal, cells, up, width)
    n, p = axes[0, :dim], np.asarray(at, float)
    g = m.problem.at(m.problem.geom.rule, pick)
    w = g.dV * (m.thickness if dim == 2 else 1.0)
    area = (-np.einsum("ea,eqai,i->eq", chi, g.dNdx, n) * w).ravel()
    x = np.pad(g.x.reshape(-1, dim), ((0, 0), (0, 3 - dim)))
    A = float(area.sum())
    c = area @ x / A
    offset = float(axes[0] @ c - p @ n)
    c = c - offset * axes[0]                                                                    # its place in the plane
    if m.around:
        c = c * [0.0, 1.0, 0.0]
    r = x - c
    r = r - (r @ axes[0])[:, None] * axes[0]
    o = c if about is None else np.pad(np.asarray(about, float), (0, 3 - dim))
    Q = _carried(solution, case, pick, chi, o)[0]
    known = np.array([0, 1, 0, 0, 0, 0]) if m.around else np.array([1, 1, 0, 0, 0, 1]) if dim == 2 else np.ones(6)
    inertia = np.einsum("q,qi,qj->ij", area, r, r)
    return SectionForces(Q[:3] * known[:3], Q[3:] * known[3:], o, axes, A, c, inertia, offset, offered, dim, m.around)


def layer_of(m: ElasticModel, at: Any, normal: Any, cells: Any = None, up: Any = None,
             width: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """(axes, cells of the layer about a cut, χ at their nodes, thickness of the layer); refused where nothing is
    cut."""
    mesh, dim = m.mesh, m.dim
    axes = _axes(normal, up, dim)
    n = axes[0, :dim]
    if m.around and abs(n[0]) > 1e-12:
        raise ModelError("a body of revolution is cut across its axis: normal y")
    p = np.asarray(at, float)
    if p.shape != (dim,):
        raise ModelError(f"a cut goes through a point with {dim} coordinates, got {at!r}")
    pick = np.arange(mesh.n_cells) if cells is None else mesh.region(cells) if isinstance(cells, str) else \
        np.flatnonzero(cells(mesh.cell_centroids())) if callable(cells) else np.asarray(cells, np.int64)
    depth, small = mesh.points @ n - p @ n, 1e-9 * float(np.ptp(mesh.points, axis=0).max())
    d = depth[mesh.cells[pick]]
    hit = np.zeros(0, bool)
    if len(pick):
        hit = (d.min(axis=1) <= small) & (d.max(axis=1) >= -small)
    if not hit.any():
        raise ModelError("the plane does not cut the part" + ("" if cells is None else " in these cells"))
    h = float(np.ptp(d[hit], axis=1).max()) if width is None else float(width)
    if not h > small:
        raise ModelError("the layer of a cut needs a thickness")
    ends = max(-float(d.min()), 0.0), max(float(d.max()), 0.0)                                    # where the part ends
    before, behind, at_once = _room(m, depth, pick, n, h, small)
    if at_once and min(ends) > small:
        raise ModelError("the cut lies in a face that is held or loaded, where the force changes at once; cut a little "
                         "before or behind it")
    lo, hi = min(before, ends[0]), min(behind, ends[1])
    if lo + hi <= small:                                      # one load ends here and another begins: half of the nodes
        lo = hi = 1e-6 * h
    elif min(lo, hi) >= 0.25 * h:
        lo = hi = min(lo, hi)
    chi = np.clip((hi - d) / (lo + hi), 0.0, 1.0)
    on = (chi.min(axis=1) < 1.0) & (chi.max(axis=1) > 0.0)
    return axes, pick[on], chi[on], lo + hi


def _room(m: ElasticModel, depth: np.ndarray, pick: np.ndarray, n: np.ndarray, h: float, small: float
          ) -> tuple[float, float, bool]:
    """(before, behind, here): how far a layer about a cut may reach, at most ``h``, without a support or a load that
    acts at once; whether there is one in the plane itself."""
    mesh = m.mesh
    mine = np.zeros(mesh.n_nodes, bool)
    mine[mesh.cells[pick]] = True
    f = mesh.boundary_facets()
    f = f[mine[mesh.facet_nodes(f)].all(axis=1)]
    d = depth[mesh.facet_nodes(f)]
    f = f[(d.min(axis=1) < h) & (d.max(axis=1) > -h)]
    conn = mesh.facet_nodes(f)
    if len(f):                                                                       # those across the direction n
        conn = conn[(np.abs(m.problem.facet_geometry(f, flat=True)[0].normal @ n) > _ACROSS).all(axis=1)]
    before = behind = h
    here = False
    for act in m.acts:
        if act.nodes is None:                                                                # weight: spread everywhere
            continue
        nodes = act.nodes[mine[act.nodes]]
        if not len(nodes):
            continue
        spans = np.array([[depth[nodes].min(), depth[nodes].max()]])
        if spans[0, 0] < -small and spans[0, 1] > small:                            # on both sides: only faces across n
            on = np.zeros(mesh.n_nodes, bool)
            on[nodes] = True
            d = depth[conn[on[conn].all(axis=1)]]
            spans = np.column_stack([d.min(axis=1), d.max(axis=1)]) if len(d) else np.zeros((0, 2))
        in_it = np.abs(spans).max(axis=1) <= small
        here |= bool(in_it.any())
        spans = spans[~in_it]
        behind = min(behind, float(spans[spans[:, 0] >= -small, 0].min(initial=h)))
        before = min(before, float(-spans[spans[:, 1] <= small, 1].max(initial=-h)))
    return max(before, 0.0), max(behind, 0.0), here


# -------------------------------------------------------------------------------------------------- lines through walls
@dataclass(frozen=True)
class LineStress:
    """Stresses along a line from A to B, tensors in the ``axes`` (rows: through the wall, along it, across both).
    ``x`` (n,) distances from A, ``total`` (n, 3, 3); ``membrane`` (3, 3), ``bending`` (2, 3, 3) at A and B, ``ends``
    (2, 3, 3) the total stress there. In a body of revolution "across both" is around the axis. ``balanced``: the
    stress along the wall and the shear through it come from the forces in the wall."""

    axes: np.ndarray
    thickness: float
    x: np.ndarray
    total: np.ndarray
    membrane: np.ndarray
    bending: np.ndarray
    ends: np.ndarray
    balanced: bool = False

    @property
    def linear(self) -> np.ndarray:
        """(2, 3, 3) membrane and bending at A and B."""
        return np.asarray(self.membrane + self.bending)

    @property
    def peak(self) -> np.ndarray:
        """(2, 3, 3) what the linear part misses at A and B."""
        return np.asarray(self.ends - self.linear)

    def part(self, name: str) -> np.ndarray:
        """(k, 3, 3) ``membrane`` (once), ``bending``, ``linear``, ``peak`` or ``total`` (at A and B)."""
        parts: Mapping[str, np.ndarray] = {"membrane": self.membrane[None], "bending": self.bending,
                                           "linear": self.linear, "peak": self.peak, "total": self.ends}
        if name not in parts:
            raise ValueError(f"parts of a stress along a line: {', '.join(parts)}, got {name!r}")
        return parts[name]


def linearized(solution: ModelSolution, a: Any, b: Any, case: str | None = None,
               recovered: RecoveredStress | None = None, use: str = "smooth", panels: int = 60) -> LineStress:
    """See the module notes. The line has to lie in the part. In space the axis along the wall is the part of the global
    direction that is most across the line.

    ``use``: the stress in the integrals, ``"smooth"`` (``recovered`` if it is there already). Two others show how much
    the mesh matters: ``"cells"``, that of the single cells, and ``"corner"``, the smooth one, but in the cells at both
    surfaces continued from the next ones as if there could be a sharp corner."""
    if use not in ("smooth", "cells", "corner"):
        raise ValueError(f"use: smooth, cells or corner, got {use!r}")
    m = solution.model
    if solution.large:
        raise ModelError("a line through a wall is a line of the part before the deformation; with large displacements "
                         "its stresses are not split")
    A, B, s, w, spot = points_through(m.mesh, a, b, panels)
    t = float(np.linalg.norm(B - A))
    e = np.pad((B - A) / t, (0, 3 - m.dim))
    along = np.array([-e[1], e[0], 0.0]) if m.dim == 2 else np.eye(3)[int(np.argmin(np.abs(e)))]
    along = along - (along @ e) * e
    along /= np.linalg.norm(along)
    axes = np.stack([e, along, np.cross(e, along)])
    if use != "cells":
        r = recover_stress(solution, case) if recovered is None else recovered
        voigt = np.einsum("pn,pnk->pk", m.mesh.ref.shape(spot.xi), r.full[spot.cell])
    else:
        voigt = _at_points(solution, spot.cell, spot.xi, case)
    T = axes @ stress_tensor(voigt) @ axes.T
    T, ends = T[:-2], T[-2:]
    if use == "corner":
        T = _continued(m.mesh, spot.cell[-2:], A, e[:m.dim], s, w, T)
    # weights: the radius for what acts on the cone, one for the rest
    y = s - 0.5 * t
    radius = np.ones_like(s)
    if m.around:
        radius = A[0] + s / t * (B[0] - A[0])
        if not radius.max() > 0.0:
            raise ModelError("the line lies on the axis")
    cone = np.zeros((3, 3), bool)
    cone[1, 1] = cone[0, 1] = cone[1, 0] = True
    mean, slope, middle, sizes = {}, {}, {}, {}
    for name, v in (("cone", radius), ("flat", np.ones_like(s))):
        size = float(w @ v)
        c = float(w @ (v * y)) / size
        second = float(w @ (v * (y - c) ** 2))
        mean[name] = np.einsum("p,pij->ij", w * v, T) / size
        slope[name] = np.einsum("p,pij->ij", w * v * (y - c), T) / second
        middle[name], sizes[name] = c, (size, second)
    unit = 2.0 * np.pi if m.around else m.thickness
    Q = None
    if m.dim == 2:
        Q = _in_the_wall(solution, case, A, e[:2], t, (0.5 * t + middle["cone"]) * e[:2], unit * sizes["cone"][0], s)
    if Q is not None:
        along_it, through, turn = Q / (unit * np.array([sizes["cone"][0], sizes["cone"][0], sizes["cone"][1]]))
        mean["cone"][1, 1], mean["cone"][0, 1], mean["cone"][1, 0] = along_it, through, through
        slope["cone"][1, 1] = turn
    membrane = np.where(cone, mean["cone"], mean["flat"])
    bends = np.zeros((3, 3), bool)
    bends[1:, 1:] = True
    far = np.array([-0.5 * t, 0.5 * t])[:, None, None]
    bending = np.where(cone, slope["cone"] * (far - middle["cone"]), slope["flat"] * (far - middle["flat"])) * bends
    return LineStress(axes, t, s, T, membrane, bending, ends, Q is not None)


def _continued(mesh: Mesh, at: np.ndarray, A: np.ndarray, e: np.ndarray, s: np.ndarray, w: np.ndarray, T: np.ndarray
               ) -> np.ndarray:
    """T with other values in the cells ``at`` both ends of the line: a + b r + c r^(λ − 1), r from the end, fitted to
    four times as much of the wall beside them. In a smooth wall c is small. At a sharp corner, where the stress of the
    last cell is worth nothing, the integrals of both differ by about what the mesh misses: that was 0.2 to 1.9 times
    the difference for four corners from 60° to 135° (FD_T01, TL6)."""
    out, t = T.copy(), float(w.sum())
    for cell, r in zip(at, (s, t - s), strict=True):
        h = min(float(np.ptp((mesh.points[mesh.cells[cell]] - A) @ e)), t / 8.0)
        first, beside = r < h, (r >= h) & (r < 5.0 * h)
        B = np.column_stack([np.ones_like(r), r / h, (r / h) ** (_CORNER - 1.0)])
        root = np.sqrt(w[beside])[:, None]
        q = np.linalg.lstsq(root * B[beside], root * T[beside].reshape(-1, 9), rcond=None)[0]
        out[first] = (B[first] @ q).reshape(-1, 3, 3)
    return out


def _in_the_wall(solution: ModelSolution, case: str | None, A: np.ndarray, e: np.ndarray, t: float, c: np.ndarray,
                 size: float, s: np.ndarray) -> np.ndarray | None:
    """(3,) forces along the wall and through it and the moment about A + c, from the cells on one side of the line and
    on the other; the mean of both sides. A side counts if its layer is as thick as the wall (beside an inner corner
    only one of them is) and nothing acts on it at once. None if none does."""
    m = solution.model
    mesh = m.mesh
    n = np.array([-e[1], e[0]])
    X = mesh.points
    depth, small = (X - A) @ n, 1e-9 * float(np.ptp(X, axis=0).max())
    o = np.append(A + c, 0.0)
    found = []
    for side in (1.0, -1.0):
        cell = locate(mesh, A + s[:, None] * e + side * 1e-7 * t * n).cell
        cell = np.unique(cell[cell >= 0])
        if not len(cell):
            continue
        d = side * depth[mesh.cells]
        h = float(np.ptp(d[cell], axis=1).max())
        layer = np.flatnonzero((d.min(axis=1) < h) & (d.max(axis=1) > 0.0))
        layer = _piece(mesh, layer, cell)
        h = min(h, _room(m, side * depth, layer, side * n, h, small)[1])
        if not h > small:
            continue
        chi = np.clip(1.0 - d[layer] / h, 0.0, 1.0)                                  # 1 up to the line, 0 beyond h
        on = np.ptp(chi, axis=1) > 0.0
        Q, g, w = _carried(solution, case, layer[on], chi[on], o)
        thick = -float(np.einsum("ea,eqai,i,eq->", chi[on], g.dNdx, side * n, w))
        if abs(thick / size - 1.0) < 0.3:
            found.append(side * np.array([Q[:2] @ n, Q[:2] @ e, Q[5]]))
    return np.mean(found, axis=0) if found else None


def _piece(mesh: Mesh, cells: np.ndarray, seeds: np.ndarray) -> np.ndarray:
    """Those of ``cells`` that hang together with one of the ``seeds`` by common nodes."""
    conn = mesh.cells[cells]
    row = np.repeat(np.arange(len(cells)), conn.shape[1])
    P = sp.csr_matrix((np.ones(conn.size), (row, conn.ravel())), shape=(len(cells), mesh.n_nodes))
    _, piece = connected_components(P @ P.T, directed=False)
    return np.asarray(cells[np.isin(piece, piece[np.isin(cells, seeds)])])


def points_through(mesh: Mesh, a: Any, b: Any, panels: int = 60
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, Location]:
    """(A, B, distances from A, weights of an integral, cells of these points and of both ends) for a line through a
    wall; refused where it leaves the part."""
    A, B = np.asarray(a, float), np.asarray(b, float)
    if A.shape != (mesh.dim,) or B.shape != (mesh.dim,) or not np.linalg.norm(B - A) > 0.0:
        raise ModelError(f"a line goes from one point to another, each with {mesh.dim} coordinates")
    t = float(np.linalg.norm(B - A))
    q, v = np.polynomial.legendre.leggauss(2)
    edge = 0.5 * t * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, panels + 1)))                 # finer at both surfaces
    s = (edge[:-1, None] + np.diff(edge)[:, None] * 0.5 * (1.0 + q)).ravel()
    P = A + np.concatenate([s, [1e-9 * t, t - 1e-9 * t]])[:, None] * (B - A) / t
    spot = locate(mesh, P)
    if (spot.cell < 0).any():
        out = P[int(np.argmin(spot.cell))]
        raise ModelError(f"the line leaves the part at ({', '.join(f'{v:.4g}' for v in out)})")
    return A, B, s, (np.diff(edge)[:, None] * 0.5 * v).ravel(), spot


def stress_at_points(solution: ModelSolution, points: Any, case: str | None = None) -> np.ndarray:
    """(p, k) full stress at places of the part, from the derivatives of the displacements in the cell that holds each.
    Nothing is smoothed: under a curved surface with cells as large as its radius a smoothed stress is too low."""
    P = np.asarray(points, float).reshape(-1, solution.model.mesh.dim)
    spot = locate(solution.model.mesh, P)
    if (spot.cell < 0).any():
        out = P[int(np.argmin(spot.cell))]
        raise ModelError(f"no cell holds the place ({', '.join(f'{v:.4g}' for v in out)})")
    return _at_points(solution, spot.cell, spot.xi, case)


def _at_points(solution: ModelSolution, cell: np.ndarray, xi: np.ndarray, case: str | None) -> np.ndarray:
    """(p, k) full stress of the cells themselves at points of them."""
    m = solution.model
    out = []
    for c, x in zip(cell.tolist(), xi, strict=True):
        q = QuadratureRule(m.mesh.ref.cell, x[None], np.ones(1), 0, "point")
        g = kn.geometry(m.mesh.ref, m.mesh.cell_points(np.array([c])), q, check=False)
        out.append(solution.full_stress(case, geometry=g, cells=np.array([c]))[0, 0])
    return np.stack(out)
