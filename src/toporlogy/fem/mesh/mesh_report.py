"""One report on a mesh: how good its cells are, which are bad and where they lie.

    r = mesh_report(mesh)                                    # Mesh or BlockMesh
    print("\\n".join(r.lines()))
    r.worst("mean_ratio", 5)                                 # [BadCell(kind, cell, place, value), ...]
    r.require(mean_ratio=0.05, certified=True)               # ValueError with the places

Measures of every cell with two or three dimensions; the arrows say which way is better:

* ``mean_ratio`` ↑, ``scaled_jacobian`` ↑, ``condition`` ↓, ``edge_ratio`` ↓, ``certified`` (the determinant is positive
  everywhere in the cell): :mod:`toporlogy.fem.mesh.quality`;
* ``skewness`` ↓: the largest of (θ − θ₀)/(180° − θ₀) and (θ₀ − θ)/θ₀ over the corners θ of its faces, θ₀ = 60° in
  triangles and 90° in quadrilaterals, in tetrahedra also over the angles between two faces, θ₀ = 70.53° (as in
  Verdict): 0 for the regular cell, 1 for a flat one;
* ``orthogonality`` ↑: the smallest cosine between the normal of a face and the line from the middle of the cell to that
of
  the face or of the neighbour: 1 for bricks in a grid; methods with fluxes between cells ask for it;
* ``approximation`` ↓: how much worse than on the regular cell of the same volume the gradient of a function is
  interpolated, in the worst case over all polynomials one degree above the element
  (:func:`interpolation_constant`). The largest eigenvalue of a small problem on each cell, not a rule of thumb: in a
  needle with a right angle it grows with the length only, with an angle near 180° much faster;
* ``size``: the edge of the square or cube with its measure.

With ``surface``, a function that gives for places (n, 3) the distances from the true surface and its unit normals, or
{name of a facet set: such a function} (:func:`toporlogy.workflow.meshing.report_of` for a CAD part), also for each face
on the border ``gap`` (the largest distance of its points from the surface, over its size) and ``tilt``
(the largest angle between the normals, degrees).

Nothing is changed here. :meth:`QualityReport.require` refuses; what to do is up to the caller."""
from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping
from dataclasses import dataclass, field
from itertools import combinations_with_replacement
from math import factorial, prod
from typing import Any

import numpy as np

from toporlogy.fem.mesh.blocks import BlockMesh
from toporlogy.fem.mesh.cells import CELL_FACES, cell_kind
from toporlogy.fem.mesh.kernels import facet_geometry
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.quality import ideal_jacobian, quality_from_nodes
from toporlogy.fem.mesh.reference import ReferenceElement

__all__ = ["BadCell", "BadMesh", "QualityReport", "interpolation_constant", "mesh_report", "skewness"]

Surface = Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]]
_DOWN = ("condition", "edge_ratio", "skewness", "approximation", "gap", "tilt")


class BadMesh(ValueError):
    """Cells beyond a limit; ``cells`` lists them."""

    def __init__(self, text: str, cells: list[BadCell]) -> None:
        super().__init__(text)
        self.cells = cells


@dataclass(frozen=True)
class BadCell:
    """A cell, the middle of it and the value of a measure."""

    kind: str
    cell: int
    place: tuple[float, float, float]
    value: float

    def __str__(self) -> str:
        return f"{self.kind} {self.cell} at ({', '.join(f'{v:.4g}' for v in self.place)}): {self.value:.3g}"


@dataclass(frozen=True)
class QualityReport:
    """``values``: {measure: one value per cell}; the cells in the order of the blocks: ``kinds``, ``cells`` (number in
    the block), ``places`` (middles). ``border``: the same for faces on the border if a surface was given (``cells``
    then the cell of the face)."""

    values: dict[str, np.ndarray]
    kinds: np.ndarray
    cells: np.ndarray
    places: np.ndarray
    border: dict[str, np.ndarray] = field(default_factory=dict)

    def _of(self, measure: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        if measure in self.values:
            return self.values[measure], self.kinds, self.cells, self.places
        if measure in self.border and measure in _DOWN:
            return self.border[measure], self.border["kinds"], self.border["cells"], self.border["places"]
        raise ValueError(f"measures: {', '.join([*self.values, *(k for k in self.border if k in _DOWN)])}, "
                         f"got {measure!r}")

    def _list(self, measure: str, rows: np.ndarray) -> list[BadCell]:
        v, kinds, cells, X = self._of(measure)
        return [BadCell(str(kinds[i]), int(cells[i]), (float(X[i, 0]), float(X[i, 1]), float(X[i, 2])), float(v[i]))
                for i in rows.tolist()]

    def worst(self, measure: str, n: int = 10) -> list[BadCell]:
        """The ``n`` worst cells, the worst first."""
        v = self._of(measure)[0]
        order = np.argsort(-v if measure in _DOWN else v, kind="stable")
        return self._list(measure, order[:n])

    def beyond(self, measure: str, limit: float) -> list[BadCell]:
        """Cells on the wrong side of a limit, the worst first; values that are no numbers count as wrong."""
        v = self._of(measure)[0].astype(float)
        bad = ~(v <= limit) if measure in _DOWN else ~(v >= limit)
        rows = np.flatnonzero(bad)
        return self._list(measure, rows[np.argsort(np.nan_to_num(-v if measure in _DOWN else v, nan=-np.inf)[rows],
                                                   kind="stable")])

    def require(self, **limits: float) -> QualityReport:
        """Refuse the mesh if any cell is beyond a limit, e.g. ``mean_ratio=0.1, skewness=0.95, certified=True``."""
        lines, cells = [], []
        for k, limit in limits.items():
            bad = self.beyond(k, float(limit))
            if bad:
                sign = "above" if k in _DOWN else "below"
                lines.append(f"{len(bad)} cell(s) with {k} {sign} {float(limit):g}: " + "; ".join(map(str, bad[:5])))
                cells += bad
        if lines:
            raise BadMesh("\\n".join(lines), cells)
        return self

    def lines(self) -> list[str]:
        """A table and the place of the worst cell for each measure."""
        kinds, n = np.unique(self.kinds, return_counts=True)
        out = ["cells: " + ", ".join(f"{c} {k}" for k, c in zip(kinds, n, strict=True)),
               f"{'measure':<16}{'worst':>10}{'1 %':>10}{'median':>10}{'best':>10}  where the worst lies"]
        for k in [*self.values, *(b for b in self.border if b in _DOWN)]:
            v = self._of(k)[0].astype(float)
            if k == "certified":
                out.append(f"{k:<16}{int(v.sum())} of {len(v)} cells")
                continue
            q = np.quantile(-v if k in _DOWN else v, [0.0, 0.01, 0.5, 1.0])
            q = -q if k in _DOWN else q
            out.append(f"{k:<16}" + "".join(f"{x:10.3g}" for x in q) + f"  {self.worst(k, 1)[0]}")
        return out


# ------------------------------------------------------------------------------------------------ measures
def skewness(ref: ReferenceElement, X: np.ndarray) -> np.ndarray:
    """(cells,) equiangular skewness of cells with nodes X (cells, nodes, 2 or 3)."""
    worst = np.zeros(len(X))
    for f in CELL_FACES.get(ref.cell, (tuple(range(ref.n_vertices)),)):
        P = X[:, f]
        ideal = 60.0 if len(f) == 3 else 90.0
        a, b = np.roll(P, 1, axis=1) - P, np.roll(P, -1, axis=1) - P
        with np.errstate(invalid="ignore", divide="ignore"):
            c = (a * b).sum(axis=2) / np.linalg.norm(a, axis=2) / np.linalg.norm(b, axis=2)
        t = np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))
        s = np.maximum((t - ideal) / (180.0 - ideal), (ideal - t) / ideal).max(axis=1)
        worst = np.maximum(worst, np.nan_to_num(s, nan=1.0))
    if ref.cell == "tet":
        n = np.stack([np.cross(X[:, b] - X[:, a], X[:, c] - X[:, a]) for a, b, c in CELL_FACES["tet"]], axis=1)
        n /= np.maximum(np.linalg.norm(n, axis=2), 1e-300)[..., None]
        t = 180.0 - np.degrees(np.arccos(np.clip(np.stack([(n[:, i] * n[:, j]).sum(axis=1) for i in range(4)
                                                          for j in range(i)], axis=1), -1.0, 1.0)))
        ideal = np.degrees(np.arccos(1.0 / 3.0))
        worst = np.maximum(worst, np.maximum((t - ideal) / (180.0 - ideal), (ideal - t) / ideal).max(axis=1))
    return worst


def interpolation_constant(ref: ReferenceElement, X: np.ndarray) -> np.ndarray:
    """(cells,) the smallest C with ‖∇(u − I u)‖² ≤ C² V Σ_k h^(2k−2) |D^k u|², k = r and r + 1, on the cell for all
    polynomials u of degree r + 1: r the degree of the element, V its volume (area), h³ = V (h² = V), D^k u the
    derivatives of order k in the middle of its nodes. On affine cells those of order r do no harm and h^r |D^(r+1) u|
    is left; a curved cell of the second degree does not hold all parabolas, and pays for it here. ``X``: (cells, nodes,
    dim) with dim the dimension of the cell. Exact on affine cells; on the others the integrals are of rational
    functions, with points of degree 4 r + 2."""
    X, r = np.asarray(X, float), ref.degree
    J = np.einsum("eni,qnj->eqij", X, ref.grad(rule(ref.cell, 2 * r + 1).points))
    bent = np.abs(J - J[:, :1]).max(axis=(1, 2, 3)) > 1e-9 * np.abs(J).max(axis=(1, 2, 3))
    out = np.empty(len(X))
    for on, degree in ((np.flatnonzero(~bent), 2 * r), (np.flatnonzero(bent), 4 * r + 2)):
        for i in range(0, len(on), 2000):
            out[on[i:i + 2000]] = _interpolation(ref, X[on[i:i + 2000]], degree)
    return out


def _interpolation(ref: ReferenceElement, X: np.ndarray, degree: int) -> np.ndarray:
    d, r = ref.dim, ref.degree
    q = rule(ref.cell, degree)
    N, dN = ref.shape(q.points), ref.grad(q.points)
    J = np.einsum("eni,qnj->eqij", X, dN)
    det = np.linalg.det(J)
    w = np.abs(det) * q.weights
    size = np.maximum(w.sum(axis=1), 1e-300) ** (1.0 / d)
    Y = (X - X.mean(axis=1, keepdims=True)) / size[:, None, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        G = np.einsum("qnj,eqji->eqni", dN, np.linalg.inv(np.where(np.abs(det)[..., None, None] > 0, J, np.eye(d))))
    G, w = G * size[:, None, None, None], w / size[:, None] ** d
    x = np.einsum("qn,eni->eqi", N, Y)
    powers = [tuple(c.count(i) for i in range(d)) for k in range(max(r, 2), r + 2)
              for c in combinations_with_replacement(range(d), k)]
    E = np.empty((len(X), len(q.weights), len(powers), d))
    for k, p in enumerate(powers):
        at = np.prod(Y ** np.array(p), axis=2)                                                         # at the nodes
        own = np.einsum("en,eqni->eqi", at, G)
        for i in range(d):
            e = np.array(p)
            e[i] -= 1
            E[:, :, k, i] = (p[i] * np.prod(x ** e, axis=2) if p[i] else 0.0) - own[..., i]
        # u = x^p / p! has one derivative of order |p| in the middle, 1, and it occurs |p|!/p! times
        fac = prod(factorial(i) for i in p)
        E[:, :, k] /= fac * np.sqrt(factorial(sum(p)) / fac)
    A = np.einsum("eqki,eqli,eq->ekl", E, E, w)
    return np.asarray(np.sqrt(np.maximum(np.linalg.eigvalsh(A)[:, -1], 0.0)))


def _flat(X: np.ndarray, ref: ReferenceElement) -> np.ndarray:
    """Nodes of cells in space in the coordinates of their own planes (cells, nodes, 2)."""
    v = X[:, :ref.n_vertices]
    a, b = (v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]) if ref.n_vertices == 3 else (v[:, 2] - v[:, 0], v[:, 3] - v[:, 1])
    n = np.cross(a, b)
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    e = a - (a * n).sum(axis=1)[:, None] * n
    e /= np.maximum(np.linalg.norm(e, axis=1), 1e-300)[:, None]
    F = np.stack([e, np.cross(n, e)], axis=2)
    return np.asarray((X - X.mean(axis=1, keepdims=True)) @ F)


def _regular(ref: ReferenceElement) -> np.ndarray:
    return np.asarray(ref.nodes @ ideal_jacobian(ref).T)[None]


def _parts(m: BlockMesh) -> Iterator[tuple[str, ReferenceElement, np.ndarray]]:
    for k, c in m.cells.items():
        e = cell_kind(k)
        if e.dim >= 2:
            yield k, e, m.points[c]


def _orthogonality(m: BlockMesh) -> dict[str, np.ndarray]:
    """{kind: the smallest cosine over its faces}, for solid cells."""
    names, R, V = m._all_faces()
    _, inv, n = np.unique(V, axis=0, return_inverse=True, return_counts=True)
    inv = inv.reshape(-1)
    middle = [m.points[m.cells[k][:, :cell_kind(k).n_vertices]].mean(axis=1) for k in names]
    C = np.empty((len(R), 3))
    for b in range(len(names)):
        on = R[:, 0] == b
        C[on] = middle[b][R[on, 1]]
    order = np.argsort(inv, kind="stable")
    start = np.concatenate([[0], np.cumsum(n)])[:-1]
    two = np.flatnonzero(n == 2)
    other = np.full(len(R), -1)
    i, j = order[start[two]], order[start[two] + 1]
    other[i], other[j] = j, i
    out = {}
    for b, k in enumerate(names):
        worst = np.ones(len(m.cells[k]))
        for f, corners in enumerate(CELL_FACES[cell_kind(k).cell]):
            on = np.flatnonzero((R[:, 0] == b) & (R[:, 2] == f))
            P = m.points[m.cells[k][R[on, 1]][:, corners]]
            normal = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]) if len(corners) == 3 else \
                np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])
            normal /= np.maximum(np.linalg.norm(normal, axis=1), 1e-300)[:, None]
            for way in (P.mean(axis=1) - C[on], np.where((other[on] >= 0)[:, None], C[other[on]] - C[on], normal)):
                c = (way * normal).sum(axis=1) / np.maximum(np.linalg.norm(way, axis=1), 1e-300)
                np.minimum.at(worst, R[on, 1], c)
        out[k] = worst
    return out


def _border(m: BlockMesh, surface: Surface | Mapping[str, Surface]) -> dict[str, np.ndarray]:
    kinds, cells, places, gap, tilt = [], [], [], [], []
    for facets, true in ([(m.facet_sets[n], f) for n, f in surface.items()] if isinstance(surface, Mapping) else
                         [(m.boundary, surface)]):
        for k, f in facets.items():
            c = m.points[m.cells[k][f[:, 0]][:, :cell_kind(k).n_vertices]].mean(axis=1)
            for name, on, nodes in m.facet_nodes(k, f):
                g = facet_geometry(cell_kind(name), m.points[nodes], c[on], 4)
                d, n = (np.asarray(v, float) for v in true(g.x.reshape(-1, 3)))
                gap.append(np.abs(d).reshape(len(on), -1).max(axis=1) / np.sqrt(g.dS.sum(axis=1)))
                cos = np.abs((n.reshape(g.normal.shape) * g.normal).sum(axis=2))
                tilt.append(np.degrees(np.arccos(np.clip(cos, 0.0, 1.0))).max(axis=1))
                kinds.append(np.full(len(on), k, dtype="U4"))
                cells.append(f[on, 0])
                places.append(g.x.mean(axis=1))
    if not gap:
        raise ValueError("no face on the border")
    return {"gap": np.concatenate(gap), "tilt": np.concatenate(tilt), "kinds": np.concatenate(kinds),
            "cells": np.concatenate(cells), "places": np.concatenate(places)}


def mesh_report(mesh: Mesh | BlockMesh, surface: Surface | Mapping[str, Surface] | None = None) -> QualityReport:
    """All measures of a mesh (notes of the module). Cells are never refused here, also not inverted ones."""
    m = mesh if isinstance(mesh, BlockMesh) else BlockMesh.of(mesh)
    rows: dict[str, list[Any]] = {}
    square = _orthogonality(m) if m.solids else {}
    for k, e, X in _parts(m):
        P = _flat(X, e) if e.dim == 2 else X
        if e.dim == 2 and not isinstance(mesh, BlockMesh):                         # a plane mesh knows its own sense
            P = X[..., :2]
        q = quality_from_nodes(e, P)
        r = rule(e.cell, 3 * e.degree)
        det = np.linalg.det(np.einsum("eni,qnj->eqij", P, e.grad(r.points)))
        now: dict[str, Any] = {
            "mean_ratio": q.mean_ratio_min, "scaled_jacobian": q.scaled_jacobian_min, "condition": q.condition_max,
            "edge_ratio": q.edge_ratio, "skewness": skewness(e, P), "orthogonality": square.get(k, np.ones(len(X))),
            "approximation": interpolation_constant(e, P) / interpolation_constant(e, _regular(e))[0],
            "size": np.abs(det @ r.weights) ** (1.0 / e.dim), "certified": q.certified,
            "kinds": np.full(len(X), k, dtype="U4"), "cells": np.arange(len(X)),
            "places": X[:, :e.n_vertices].mean(axis=1)}
        for name, v in now.items():
            rows.setdefault(name, []).append(v)
    if not rows:
        raise ValueError("no cells with two or three dimensions")
    all_ = {k: np.concatenate(v) for k, v in rows.items()}
    kinds, cells, places = all_.pop("kinds"), all_.pop("cells"), all_.pop("places")
    return QualityReport(all_, kinds, cells, places, _border(m, surface) if surface is not None else {})
