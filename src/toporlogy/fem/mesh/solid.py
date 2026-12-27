"""Solid meshes from a plane mesh: pushed up in layers, or turned about an axis.

A plane mesh of ``T3`` / ``T6`` cells gives ``T4`` / ``T10``, one of ``Q4`` cells gives ``H8``. The names stay: a side
of the drawing becomes the face that it sweeps, a region stays a region, a named point becomes the line that it draws.

**Prisms into tetrahedra.** The library has no prisms. Every prism is cut into three tetrahedra along diagonals that
start at the smaller node number of the plane mesh; two neighbours see the same numbers and choose the same diagonal,
so that the mesh is conforming without any search (Dompierre and others, 1999).

**Layers with different outlines** (:class:`SweepLayer`): each layer takes only the regions that it names. A plate
with a boss, a stepped shaft or a pocket is one drawing with regions, swept in layers; where regions end, free faces
appear, and they are named: ``lower``, ``upper`` and ``step_1``, ``step_2`` … for the levels between.

**On the axis** a turned prism loses edges. Tetrahedra that have no volume are left out and the rest stays conforming,
so that solid shafts work with triangles; bricks would become wedges there and are refused.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.planar import quadratic
from toporlogy.references import cite

__all__ = ["SweepLayer", "extrude", "joined", "revolve"]


@dataclass(frozen=True)
class SweepLayer:
    """``n`` rows of cells with the total ``height``; only the named ``regions`` (default: all). With a ``name`` they
    are a region: ``NAME``, or ``REGION.NAME`` if the drawing has several."""

    height: float
    n: int = 1
    regions: tuple[str, ...] | None = None
    name: str = ""


def _corner_mesh(mesh: Mesh) -> tuple[np.ndarray, np.ndarray, str]:
    """Vertices in use, cells on them, and the solid element."""
    to = {"T3": "T4", "T6": "T10", "Q4": "H8"}
    if mesh.element not in to:
        raise ValueError(f"T3, T6 or Q4 cells can be swept, not {mesh.element}")
    V = mesh.cells[:, :mesh.ref.n_vertices]
    used = np.unique(V)
    new = np.full(mesh.n_nodes, -1, np.int64)
    new[used] = np.arange(len(used))
    return used, new[V], to[mesh.element]


def _sweep(cells: np.ndarray, on: Sequence[np.ndarray], n: int, ring: bool = False
           ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cells of all rows: (connectivity, plane cell, row). Node = row · n + plane node; ``on[k]``: plane cells of row
    k."""
    out, plane, row = [], [], []
    rows = len(on)
    for k, use in enumerate(on):
        lo, hi = k * n, ((k + 1) % rows if ring else k + 1) * n
        c = cells[use]
        if cells.shape[1] == 4:
            out.append(np.hstack([c + lo, c + hi]))
            count = 1
        else:
            a = np.sort(c, axis=1)                                    # diagonals from the smaller number, below, up
            out.append(np.stack([np.stack([a[:, 0] + lo, a[:, 1] + lo, a[:, 2] + lo, a[:, 2] + hi], axis=1),
                                 np.stack([a[:, 0] + lo, a[:, 1] + lo, a[:, 1] + hi, a[:, 2] + hi], axis=1),
                                 np.stack([a[:, 0] + lo, a[:, 0] + hi, a[:, 1] + hi, a[:, 2] + hi], axis=1)],
                                axis=1).reshape(-1, 4))
            count = 3
        plane.append(np.repeat(use, count))
        row.append(np.full(count * len(use), k))
    return np.concatenate(out), np.concatenate(plane), np.concatenate(row)


def _oriented(X: np.ndarray, C: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
    """Cells turned right-handed, and which of them have a volume."""
    if C.shape[1] == 4:
        d = np.linalg.det(X[C[:, 1:]] - X[C[:, :1]])
        C[d < 0.0] = C[d < 0.0][:, [0, 2, 1, 3]]
        same = np.sort(C, axis=1)
        return C, (np.abs(d) > tol) & (np.diff(same, axis=1) > 0).all(axis=1)
    v = X[C]
    up = v[:, 4:].mean(axis=1) - v[:, :4].mean(axis=1)
    d = np.einsum("ei,ei->e", np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 1]), up)
    C[d < 0.0] = C[d < 0.0][:, [4, 5, 6, 7, 0, 1, 2, 3]]
    return C, np.abs(d) > tol


def _side_facets(m: Mesh, mesh: Mesh, new: np.ndarray, node_plane: np.ndarray) -> dict[str, np.ndarray]:
    """Facets swept by the named sides: all their vertices project onto the two ends of one piece of the side. A facet
    between two cells is taken once."""
    pairs, keys = m._all_facets()
    P = node_plane[m.facet_nodes(pairs)[:, :keys.shape[1]]]
    lo, hi = P.min(axis=1), P.max(axis=1)
    two = ((lo[:, None] == P) | (hi[:, None] == P)).all(axis=1) & (lo < hi)
    n = int(node_plane.max()) + 2
    _, first = np.unique(keys, axis=0, return_index=True)
    once = np.zeros(len(keys), bool)
    once[first] = True
    out = {}
    for name, f in mesh.facet_sets.items():
        e = np.sort(new[mesh.facet_nodes(f)[:, :2]], axis=1)
        on = two & np.isin(lo * n + hi, e[:, 0] * n + e[:, 1]) & once
        if on.any():
            out[name] = pairs[on]
    return out


@cite("dompierre_1999", note="prisms cut into tetrahedra by the smallest node number")
def extrude(mesh: Mesh, height: float | Sequence[SweepLayer], n: int = 1, start: float = 0.0) -> Mesh:
    """Push a plane mesh up along z from ``start``: by ``height`` in ``n`` rows, or in :class:`SweepLayer` steps."""
    layers = [SweepLayer(float(height), int(n))] if isinstance(height, (int, float)) else list(height)
    if not layers or any(not (lay.height > 0.0 and lay.n >= 1) for lay in layers):
        raise ValueError("layers need a positive height and at least one row")
    used, cells, element = _corner_mesh(mesh)
    nn = len(used)
    z = [float(start)]
    on: list[np.ndarray] = []
    for lay in layers:
        use = np.arange(len(cells))
        if lay.regions is not None:
            use = np.unique(np.concatenate([mesh.region(r) for r in lay.regions]))
        z += (z[-1] + lay.height * np.arange(1, lay.n + 1) / lay.n).tolist()
        on += [use] * lay.n
    C, plane, row = _sweep(cells, on, nn)
    X = np.column_stack([np.tile(mesh.points[used], (len(z), 1)), np.repeat(z, nn)])
    C, ok = _oriented(X, C, 0.0)
    if not ok.all():
        raise ValueError("the plane mesh has cells without an area")
    m, node_plane, level = _finish(mesh, X, C[ok], plane[ok], element, used, nn)
    named = np.array([lay.name for lay in layers for _ in range(lay.n)])[row]
    if (named != "").any():
        if not mesh.regions:
            m.regions["part"] = int(m.cell_tags.max(initial=0))
        drawn, tags = {v: k for k, v in mesh.regions.items()}, m.cell_tags.copy()
        for name in dict.fromkeys(named[named != ""].tolist()):
            for tag in np.unique(tags[named == name]).tolist():
                own = f"{drawn[tag]}.{name}" if len(drawn) > 1 else name
                m.cell_tags[(named == name) & (tags == tag)] = m.regions[own] = max(
                    [*m.regions.values(), int(m.cell_tags.max())]) + 1
        m.regions = {k: v for k, v in m.regions.items() if (m.cell_tags == v).any()}
    # free horizontal faces by level
    pairs, keys = m._all_facets()
    nv = keys.shape[1]
    f = m.facet_nodes(pairs)[:, :nv]
    flat = (level[f] == level[f[:, :1]]).all(axis=1)
    _, back, count = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    free = flat & (count[back.ravel()] == 1)
    ends = np.unique(level[f[free][:, 0]])
    for k, at in enumerate(ends.tolist()):
        name = "lower" if k == 0 else "upper" if k == len(ends) - 1 else f"step_{k}"
        if name in mesh.facet_sets:
            raise ValueError(f"the drawing has a side {name!r}, which is the name of a free face after the sweep")
        m.facet_sets[name] = pairs[free & (level[f[:, 0]] == at)]
    return _with_nodes(m, mesh, used, node_plane, element)


def _finish(mesh: Mesh, X: np.ndarray, C: np.ndarray, plane: np.ndarray, element: str, used: np.ndarray, nn: int
            ) -> tuple[Mesh, np.ndarray, np.ndarray]:
    """The mesh of the vertices with regions and swept sides; plane node and row of every node."""
    keep = np.unique(C)
    new = np.full(len(X), -1, np.int64)
    new[keep] = np.arange(len(keep))
    m = Mesh(X[keep], new[C], "T4" if element != "H8" else "H8", cell_tags=mesh.cell_tags[plane],
             regions=dict(mesh.regions))
    node_plane, level = keep % nn, keep // nn
    back = np.full(mesh.n_nodes, -1, np.int64)
    back[used] = np.arange(nn)
    m.facet_sets.update(_side_facets(m, mesh, back, node_plane))
    return m, node_plane, level


def _with_nodes(m: Mesh, mesh: Mesh, used: np.ndarray, node_plane: np.ndarray, element: str,
                middle: Any = None) -> Mesh:
    """T10 with the midside nodes of the plane mesh on the swept edges, node sets of the faces and of named points."""
    points = {k: np.flatnonzero(np.isin(used[node_plane], v)) for k, v in mesh.node_sets.items()
              if k not in m.facet_sets}                              # named points, and a side that lies on the axis
    if element == "T10":
        E = np.unique(np.sort(m.cells[:, np.array([[0, 1], [1, 2], [2, 0], [3, 0], [3, 2], [3, 1]])].reshape(-1, 2),
                              axis=1), axis=0)
        p = used[node_plane[E]]
        T = np.sort(mesh.cells[:, np.array([[0, 1], [1, 2], [2, 0]])], axis=2).reshape(-1, 2)
        code, first = np.unique(T[:, 0] * mesh.n_nodes + T[:, 1], return_index=True)
        at = np.searchsorted(code, p.min(axis=1) * mesh.n_nodes + p.max(axis=1))
        across = p[:, 0] != p[:, 1]
        xy = mesh.points[p[:, 0]].copy()
        xy[across] = mesh.points[mesh.cells[:, 3:].ravel()[first[at[across]]]]
        mid = np.column_stack([xy, m.points[E, 2].mean(axis=1)]) if middle is None else middle(E, xy)
        for k, v in points.items():                                   # and the middles of the pieces of its line
            points[k] = np.concatenate([v, m.n_nodes + np.flatnonzero(~across & np.isin(E, v).all(axis=1))])
        m = quadratic(m, E, mid)
    for name, f in m.facet_sets.items():
        m.node_sets[name] = np.unique(m.facet_nodes(f))
    for name, v in points.items():
        if len(v):
            m.node_sets[name] = v
    return m


def revolve(mesh: Mesh, angle: float = 360.0, n: int = 12) -> Mesh:
    """Turn a plane mesh in (r, z) (x = radius ≥ 0, y = height) about the z axis by ``angle`` degrees in ``n`` steps.

    The node (r, z) at the angle φ lies at (r cos φ, r sin φ, z). Less than a full turn has the faces ``start`` and
    ``end``. With ``T6`` cells all midside nodes lie on the surface of revolution."""
    if not (0.0 < angle <= 360.0 and n >= 1) or (angle > 180.0 and n < 3):
        raise ValueError("angle in (0, 360] degrees; more than half a turn needs at least three steps")
    r = mesh.points[:, 0]
    size = float(np.ptp(mesh.points, axis=0).max())
    if r.min() < -1e-12 * size:
        raise ValueError("the drawing crosses the axis x = 0")
    used, cells, element = _corner_mesh(mesh)
    nn, full = len(used), angle == 360.0
    axis = mesh.points[used, 0] <= 1e-12 * size
    if element == "H8" and axis.any():
        raise ValueError("bricks on the axis would be wedges; use triangles, or leave a hole")
    phi = np.radians(angle) * np.arange(n + (0 if full else 1)) / n
    P = mesh.points[used].copy()
    P[axis, 0] = 0.0
    X = np.concatenate([np.column_stack([P[:, 0] * np.cos(a), P[:, 0] * np.sin(a), P[:, 1]]) for a in phi])
    C, plane, _ = _sweep(cells, [np.arange(len(cells))] * n, nn, ring=full)
    node = np.arange(len(X))
    node[axis[node % nn]] %= nn                                       # one node on the axis for all angles
    C = node[C]
    C, ok = _oriented(X, C, 1e-14 * size ** 3)
    m, node_plane, row = _finish(mesh, X, C[ok], plane[ok], element, used, nn)
    if not full:
        pairs, keys = m._all_facets()
        f = m.facet_nodes(pairs)[:, :keys.shape[1]]
        on_axis = axis[node_plane]
        for name, k in (("start", 0), ("end", n)):
            on = ((row[f] == k) | on_axis[f]).all(axis=1) & ~on_axis[f].all(axis=1)
            m.facet_sets[name] = pairs[on & (row[f].max(axis=1) == k)] if k else pairs[on & (row[f].max(axis=1) == 0)]
    step = np.radians(angle) / n

    def middle(E: np.ndarray, xy: np.ndarray) -> np.ndarray:
        """On the ring of radius xy[:, 0], half-way between the two angles."""
        a, b = row[E[:, 0]].astype(float), row[E[:, 1]].astype(float)
        a = np.where(axis[node_plane[E[:, 0]]], b, a)
        b = np.where(axis[node_plane[E[:, 1]]], a, b)
        if full:                                                                       # the last step ends at the first
            b = np.where(b - a > n / 2, b - n, b)
            a = np.where(a - b > n / 2, a - n, a)
        half = step * (a + b) / 2.0
        return np.column_stack([xy[:, 0] * np.cos(half), xy[:, 0] * np.sin(half), xy[:, 1]])
    return _with_nodes(m, mesh, used, node_plane, element, middle)


def joined(a: Mesh, b: Mesh, tol: float | None = None) -> Mesh:
    """One mesh of two with the same cells: nodes closer than ``tol`` (default 1e-6 of the size) become one; with
    ``tol=0`` none do, not even at the same place. Sets of the same name are united, regions keep their names. Faces
    that lie on each other without common nodes stay apart; use a tie for those."""
    if a.element != b.element:
        raise ValueError(f"{a.element} and {b.element} cells do not go into one mesh")
    from scipy.spatial import cKDTree
    size = float(np.ptp(np.vstack([a.points, b.points]), axis=0).max())
    d, j = cKDTree(a.points).query(b.points)
    same = (d <= (1e-6 * size if tol is None else tol)) & (tol != 0.0)
    if len(np.unique(j[same])) < same.sum():
        raise ValueError("several nodes of one mesh meet one node of the other; choose a smaller tol")
    new = np.where(same, j, a.n_nodes + np.cumsum(~same) - 1)
    names = list(dict.fromkeys([*a.regions, *b.regions]))
    tag = {k: i + 1 for i, k in enumerate(names)}

    def tags(m: Mesh) -> np.ndarray:
        out = np.zeros(m.n_cells, np.int64)
        for k, v in m.regions.items():
            out[m.cell_tags == v] = tag[k]
        return out
    sets = {k: np.concatenate([v for v in (a.facet_sets.get(k), None if k not in b.facet_sets else
                                           b.facet_sets[k] + [a.n_cells, 0]) if v is not None])
            for k in dict.fromkeys([*a.facet_sets, *b.facet_sets])}
    nodes = {k: np.unique(np.concatenate([v for v in (a.node_sets.get(k), None if k not in b.node_sets else
                                                      new[b.node_sets[k]]) if v is not None]))
             for k in dict.fromkeys([*a.node_sets, *b.node_sets])}
    return Mesh(np.vstack([a.points, b.points[~same]]), np.vstack([a.cells, new[b.cells]]), a.element,
                cell_tags=np.concatenate([tags(a), tags(b)]), facet_sets=sets, node_sets=nodes, regions=tag)
