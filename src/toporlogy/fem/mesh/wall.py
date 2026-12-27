"""Walls of constant thickness along a line: regular rows of cells, for thin cells and for layered walls.

:func:`wall_along` meshes the strip between two lines that run beside a given line, half the thickness on either side:
rows through the wall, columns along it. Pushed up (:func:`~toporlogy.fem.mesh.solid.extrude`) it becomes a profile, a
tube or a curved shell whose H8 cells have two faces on the surfaces of the wall and four sides square to them. Cells
made from the triangles of a drawing have no such direction, and :mod:`~toporlogy.fem.mesh.solid_shell` needs it.

**Corners** are mitred: at a corner the nodes lie on the line that halves the angle, at P + s (n₁ + n₂)/(1 + n₁ · n₂)
with the normals n₁, n₂ of the two pieces and s from −t/2 to t/2. The area is that of the part with sharp corners. On an
arc the nodes lie on the true circles; the cells between them are flat.

**Names.** ``left`` and ``right`` are the faces to the left and right of the direction of the line, ``start`` and
``end`` its ends. A closed line has ``inner`` and ``outer`` instead and no ends. A piece of the line with a name is a
region, and its faces are called ``NAME.left`` and so on.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace

import numpy as np

from toporlogy.core.drawing import Side
from toporlogy.fem.mesh.mesh import Mesh, rectangle

__all__ = ["wall_along"]


def _directions(side: Side, t: np.ndarray) -> np.ndarray:
    """Unit directions (n, 2) of a side at the parts ``t`` of its length."""
    h = 1e-5
    if not side.curved:
        d = np.tile(np.subtract(side.b, side.a), (len(t), 1))
    elif side.centre is not None:
        r = side.at(t) - np.asarray(side.centre)
        d = np.sign(side.turn) * np.column_stack([-r[:, 1], r[:, 0]])
    else:                                                                # a chain of arcs with one direction at joints
        d = side.at(np.minimum(t + h, 1.0)) - side.at(np.maximum(t - h, 0.0))
    return np.asarray(d / np.linalg.norm(d, axis=1, keepdims=True))


def wall_along(line: Sequence[Side], thickness: float, size: float, through: int = 1, element: str = "Q4",
               arc: float = 15.0) -> Mesh:
    """The plane mesh of a wall (module notes) with cells ``Q4``, ``Q9``, ``T3`` or ``T6``.

    Parameters
    ----------
    line : sequence of Side
        The middle of the wall, end to end; closed if it ends where it begins.
    size : float
        Largest length of a cell along the line.
    through : int
        Rows through the wall.
    arc : float
        Largest angle of an arc in one cell, degrees.
    """
    if not line:
        raise ValueError("a wall needs a line")
    if not (thickness > 0.0 and size > 0.0 and int(through) >= 1 and 0.0 < arc <= 90.0):
        raise ValueError("a wall needs a thickness, a size of cells, one row or more and an arc of 90 degrees or less")
    if any(np.hypot(*np.subtract(a.b, b.a)) > 1e-9 * (a.length + b.length)
           for a, b in zip(line[:-1], line[1:], strict=True)):
        raise ValueError("the pieces of the line do not meet")
    closed = bool(np.hypot(*np.subtract(line[-1].b, line[0].a)) <= 1e-9 * sum(s.length for s in line))
    counts = [max(1, int(np.ceil(s.length / size - 1e-9)), int(np.ceil(np.degrees(s.sweep) / arc - 1e-9)))
              for s in line]
    fine = 2 if element in ("T6", "Q9") else 1
    P, D = [], []                                                    # points of every piece and its directions there
    for s, n in zip(line, counts, strict=True):
        t = np.arange(fine * n + 1) / (fine * n)
        P.append(s.at(t))
        D.append(_directions(s, t))
    X = np.concatenate([*(p[:-1] for p in P), P[-1][-1:]])
    a = np.concatenate([*(d[:-1] for d in D), D[0][:1] if closed else D[-1][-1:]])
    b = a.copy()                                                     # direction before a node; ``a``: after it
    b[fine * np.cumsum(counts)] = [d[-1] for d in D]
    if closed:
        b[0] = D[-1][-1]
    dot = np.einsum("ij,ij->i", a, b)
    if dot.min() < -0.95:
        k = int(dot.argmin())
        raise ValueError(f"the wall turns back at ({X[k, 0]:g}, {X[k, 1]:g}); such a corner needs a radius")
    both = a + b
    across = np.column_stack([-both[:, 1], both[:, 0]]) / (1.0 + dot)[:, None]
    n = sum(counts)
    flat = rectangle(n, int(through), n, 1.0, element)
    at = np.rint(fine * flat.points[:, 0]).astype(int)
    m = replace(flat, points=X[at] + thickness * (flat.points[:, 1] - 0.5)[:, None] * across[at])
    corner = m.points[m.cells[:, :m.ref.n_vertices]]
    e = np.roll(corner, -1, axis=1) - corner
    if (e[..., 0] * np.roll(e, -1, axis=1)[..., 1] - e[..., 1] * np.roll(e, -1, axis=1)[..., 0]).min() <= 0.0:
        raise ValueError("the wall folds over itself: a piece of the line is too short, or a radius too small, for "
                         f"the thickness {thickness:g}")
    left, right = ("left", "right")
    if closed:
        inside = sum(np.cross(np.append(u, 0.0), np.append(v, 0.0))[2] for u, v in zip(X[:-1], X[1:], strict=True))
        left, right = ("inner", "outer") if inside > 0.0 else ("outer", "inner")
    sets = {right: m.facet_sets["bottom"], left: m.facet_sets["top"]}
    piece = np.repeat(np.arange(len(line)), counts)[
        np.minimum(flat.points[flat.cells].mean(axis=1)[:, 0].astype(int), n - 1)]
    names = [s.name for s in line]
    regions: dict[str, int] = {}
    tags = np.zeros(m.n_cells, np.int64)
    if any(names):
        for name in dict.fromkeys(names):
            own = np.isin(piece, [i for i, v in enumerate(names) if v == name])
            tags[own] = regions.setdefault(name or "wall", len(regions))
            if name:
                sets |= {f"{name}.{q}": f[own[f[:, 0]]] for q, f in ((right, sets[right]), (left, sets[left]))}
    cells = m.cells
    if closed:                                                                              # its ends are one
        low, high = (np.flatnonzero(at == q) for q in (0, fine * n))
        low, high = low[np.argsort(flat.points[low, 1])], high[np.argsort(flat.points[high, 1])]
        to = np.arange(m.n_nodes)
        to[high] = low
        keep = np.setdiff1d(to, high)
        new = np.zeros(m.n_nodes, np.int64)
        new[keep] = np.arange(len(keep))
        cells, points = new[to[cells]], m.points[keep]
    else:
        sets |= {"start": m.facet_sets["left"], "end": m.facet_sets["right"]}
        points = m.points
    out = Mesh(points, cells, m.element, cell_tags=tags, facet_sets=sets, regions=regions)
    out.node_sets.update({k: np.unique(out.facet_nodes(f)) for k, f in sets.items()})
    return out
