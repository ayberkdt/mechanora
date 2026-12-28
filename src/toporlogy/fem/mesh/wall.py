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


def wall_along(line: Sequence[Side], thickness: float | Sequence[float], size: float,
               through: int | Sequence[int] = 1, element: str = "Q4", arc: float = 15.0,
               names: Sequence[str] = ()) -> Mesh:
    """The plane mesh of a wall (module notes) with cells ``Q4``, ``Q9``, ``T3`` or ``T6``.

    Parameters
    ----------
    line : sequence of Side
        The middle of the wall, end to end; closed if it ends where it begins.
    thickness : float or sequence of float
        Of the wall, or of its layers from ``right`` to ``left``, in a closed wall from ``inner`` to ``outer``.
    size : float
        Largest length of a cell along the line.
    through : int
        Rows through the wall, or through each of its layers.
    arc : float
        Largest angle of an arc in one cell, degrees.
    names : sequence of str
        The region of every layer, in place of those of the pieces of the line.
    """
    if not line:
        raise ValueError("a wall needs a line")
    layers = np.atleast_1d(np.asarray(thickness, float))
    rows = np.broadcast_to(np.asarray(through, int), layers.shape)
    if len(names) not in (0, len(layers)):
        raise ValueError(f"{len(names)} names for {len(layers)} layers")
    if not (layers.min() > 0.0 and size > 0.0 and rows.min() >= 1 and 0.0 < arc <= 90.0):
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
    n, many = sum(counts), int(rows.sum())
    left, right = ("left", "right")
    if closed:
        inside = float((X[:-1, 0] * X[1:, 1] - X[:-1, 1] * X[1:, 0]).sum())
        left, right = ("inner", "outer") if inside > 0.0 else ("outer", "inner")
    flat = rectangle(n, many, n, many, element)
    at = np.rint(fine * flat.points[:, 0]).astype(int)
    order = np.arange(len(layers))[::-1 if right == "outer" else 1]                                # from right to left
    levels = np.concatenate([[0.0], np.cumsum(np.repeat((layers / rows)[order], rows[order]))])
    height = np.interp(flat.points[:, 1], np.arange(many + 1), levels) - 0.5 * levels[-1]
    m = replace(flat, points=X[at] + height[:, None] * across[at])
    corner = m.points[m.cells[:, :m.ref.n_vertices]]
    e = np.roll(corner, -1, axis=1) - corner
    if (e[..., 0] * np.roll(e, -1, axis=1)[..., 1] - e[..., 1] * np.roll(e, -1, axis=1)[..., 0]).min() <= 0.0:
        raise ValueError("the wall folds over itself: a piece of the line is too short, or a radius too small, for "
                         f"the thickness {levels[-1]:g}")
    sets = {right: m.facet_sets["bottom"], left: m.facet_sets["top"]}
    middle = flat.points[flat.cells].mean(axis=1).astype(int)
    piece = np.repeat(np.arange(len(line)), counts)[middle[:, 0]]
    pieces = [s.name for s in line]
    regions: dict[str, int] = {}
    tags = np.zeros(m.n_cells, np.int64)
    if names:
        layer = np.repeat(order, rows[order])[middle[:, 1]]
        for k, name in enumerate(names):
            tags[layer == k] = regions.setdefault(name, len(regions))
    if any(pieces):
        for name in dict.fromkeys(pieces):
            own = np.isin(piece, [i for i, v in enumerate(pieces) if v == name])
            if not names:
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
