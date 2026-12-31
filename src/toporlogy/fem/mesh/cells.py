"""Prisms, pyramids and the second-degree bricks: elements that :mod:`~toporlogy.fem.mesh.reference` does not have.

:func:`cell_kind` gives an element by name, those of the registry and these:

===========  =======================  ======================  =============================================
name         cell                     faces                   functions
===========  =======================  ======================  =============================================
W6           prism                    T3, Q4                  P1(x, y) · {1, z}
W15          prism                    T6, Q8                  P2(x, y) · {1, z} + P1(x, y) z²
W18          prism                    T6, Q9                  P2(x, y) · {1, z, z²}
P5           pyramid                  Q4, T3                  P1 + x y/(1 − z)
P13          pyramid                  Q8, T6                  P2 + {1, x, y} x y/(1 − z)
P14          pyramid                  Q9, T6                  P2 + {1, x, y} x y/(1 − z) + (x y/(1 − z))²
H20          brick                    Q8                      Q2 without the terms of superlinear degree > 2
H27          brick                    Q9                      Q2
Q8           quadrilateral            L3                      as H20, in the plane
===========  =======================  ======================  =============================================

The prism has the unit triangle for a base and z in [−1, 1]; the pyramid the base [−1, 1]² at z = 0 and its tip at z =
1. The order of the nodes is that of gmsh: corners, middles of edges, of faces with four sides, of the cell.

No polynomial space on a pyramid fits to the neighbours; the spaces of Bergot, Cohen and Duruflé (2010) are
P_r ⊕ Σ_k (x y/(1 − z))^(r−k) P_k(x, y), k < r. They hold all polynomials of degree r also on an affine cell in space,
and their traces are those of the other cells. P13 is the part of them whose trace on the base is Q8.

Every element is a set of nodes and a space of functions: the shape functions are the inverse of the values at the nodes
(:class:`SpanElement`)."""
from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

import numpy as np

from toporlogy.fem.mesh.reference import ELEMENTS, ReferenceElement, get
from toporlogy.references import cite

__all__ = ["CELL_EDGES", "CELL_FACES", "SOLID_CELLS", "SpanElement", "cell_kind", "cell_kinds", "faces"]

_CORNERS = {
    "quad": np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float),
    "wedge": np.array([[0, 0, -1], [1, 0, -1], [0, 1, -1], [0, 0, 1], [1, 0, 1], [0, 1, 1]], float),
    "pyramid": np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0], [0, 0, 1]], float),
    "hex": np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1],
                     [-1, 1, 1]], float)}
CELL_FACES: dict[str, tuple[tuple[int, ...], ...]] = {
    "tet": ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)),
    "wedge": ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    "pyramid": ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    "hex": ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))}
"""Corners of the faces of a solid cell, seen from outside."""
CELL_EDGES: dict[str, tuple[tuple[int, int], ...]] = {
    "line": ((0, 1),), "tri": ((0, 1), (1, 2), (2, 0)), "quad": ((0, 1), (1, 2), (2, 3), (3, 0)),
    "tet": ((0, 1), (1, 2), (2, 0), (3, 0), (3, 2), (3, 1)),
    "wedge": ((0, 1), (0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (3, 5), (4, 5)),
    "pyramid": ((0, 1), (0, 3), (0, 4), (1, 2), (1, 4), (2, 3), (2, 4), (3, 4)),
    "hex": ((0, 1), (0, 3), (0, 4), (1, 2), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 7), (5, 6), (6, 7))}
"""Corners of the edges in the order in which gmsh gives nodes to them."""
QUAD_FACES: dict[str, tuple[tuple[int, ...], ...]] = {
    "line": (), "tri": (), "tet": (), "quad": ((0, 1, 2, 3),), "pyramid": ((0, 1, 2, 3),),
    "wedge": ((0, 1, 4, 3), (0, 2, 5, 3), (1, 2, 5, 4)),
    "hex": ((0, 3, 2, 1), (0, 1, 5, 4), (0, 4, 7, 3), (1, 2, 6, 5), (2, 3, 7, 6), (4, 5, 6, 7))}
"""Faces with four sides in the order in which gmsh gives nodes to them."""
_NEW = {"Q8": ("quad", 2, False), "W6": ("wedge", 1, True), "W15": ("wedge", 2, False), "W18": ("wedge", 2, True),
        "P5": ("pyramid", 1, True), "P13": ("pyramid", 2, False), "P14": ("pyramid", 2, True),
        "H20": ("hex", 2, False), "H27": ("hex", 2, True)}
SOLID_CELLS = ("T4", "T10", "W6", "W15", "W18", "P5", "P13", "P14", "H8", "H20", "H27")
_OWN: dict[str, SpanElement] = {}


@dataclass(frozen=True, eq=False)
class SpanElement(ReferenceElement):
    """An element by its nodes and the functions x^a y^b z^c (1 − z)^(−m), ``powers`` = ((a, b, c, m), …).
    ``face_elements``: the element of each of its ``facets``."""

    powers: tuple[tuple[int, int, int, int], ...] = ()
    face_elements: tuple[str, ...] = ()

    @cached_property
    def _inverse(self) -> np.ndarray:
        return np.asarray(np.linalg.inv(self._span(self.nodes)[0]))

    def _span(self, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        X = np.zeros((len(xi), 3))
        X[:, :self.dim] = xi
        x, y, z = X.T
        tip = np.abs(1.0 - z) < 1e-12                               # x y/(1 − z) is 0 there: |x|, |y| ≤ 1 − z
        q = 1.0 / np.where(tip, 1.0, 1.0 - z)
        V, D = np.empty((len(x), len(self.powers))), np.empty((len(x), len(self.powers), 3))

        def p(v: np.ndarray, k: int) -> np.ndarray:
            return v ** k if k > 0 else np.ones_like(v) if k == 0 else np.zeros_like(v)
        for i, (a, b, c, m) in enumerate(self.powers):
            w = np.where(tip, 0.0, q ** m) if m else np.ones_like(z)
            f, g, h = p(x, a), p(y, b), p(z, c)
            V[:, i] = f * g * h * w
            D[:, i, 0], D[:, i, 1] = a * p(x, a - 1) * g * h * w, b * f * p(y, b - 1) * h * w
            D[:, i, 2] = f * g * (c * p(z, c - 1) * w + (h * m * np.where(tip, 0.0, q ** (m + 1)) if m else 0.0))
        return V, D[..., :self.dim]

    def _eval(self, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if xi.shape[1] != self.dim:
            raise ValueError(f"{self.name}: points must be (nq, {self.dim}), got {xi.shape}")
        V, D = self._span(xi)
        return np.asarray(V @ self._inverse), np.asarray(np.einsum("pfi,fn->pni", D, self._inverse))


def _powers(cell: str, r: int, full: bool) -> tuple[tuple[int, int, int, int], ...]:
    n = range(r + 1)

    def steep(*e: int) -> int:
        """Degree without the variables that appear linearly."""
        return sum(v for v in e if v > 1)
    if cell in ("quad", "hex"):
        every = [(a, b, c) for c in (n if cell == "hex" else (0,)) for b in n for a in n]
        return tuple((*e, 0) for e in every if full or steep(*e) <= r)
    if cell == "wedge":
        return tuple((a, b, c, 0) for c in n for a in n for b in n if a + b <= r and (full or c < 2 or a + b < 2))
    out = [(a, b, c, 0) for a in n for b in n for c in n if a + b + c <= r]
    out += [(a + r - k, b + r - k, 0, r - k) for k in range(r) for a in range(k + 1) for b in range(k + 1 - a)]
    return tuple(e for e in out if full or e != (2, 2, 0, 2))


def cell_kinds() -> tuple[str, ...]:
    """Names of all elements that :func:`cell_kind` knows, without those with a function in the middle."""
    return tuple(k for k, e in ELEMENTS.items() if not e.bubble) + tuple(_NEW)


@cite("bergot_cohen_durufle_2010", note="the spaces of functions on pyramids")
def cell_kind(name: str) -> ReferenceElement:
    """An element by name (notes of the module)."""
    if name in ELEMENTS:
        return get(name)
    if name in _OWN:
        return _OWN[name]
    if name not in _NEW:
        raise ValueError(f"unknown cell {name!r}: {' | '.join(cell_kinds())}")
    cell, r, full = _NEW[name]
    C = _CORNERS[cell]
    X = [C]
    if r == 2:
        X.append(np.array([C[list(e)].mean(axis=0) for e in CELL_EDGES[cell]]))
        if full:
            X.append(np.array([C[list(q)].mean(axis=0) for q in QUAD_FACES[cell]]))
            if cell == "hex":
                X.append(np.zeros((1, 3)))
    nodes = np.vstack(X)
    facets, elements = [], []
    for f in CELL_FACES.get(cell, CELL_EDGES[cell]):
        c = C[list(f)]
        at = [c]
        if r == 2:
            at.append(0.5 * (c + np.roll(c, -1, axis=0)) if len(f) > 2 else c.mean(axis=0)[None])
            if full and len(f) == 4:
                at.append(c.mean(axis=0)[None])
        facets.append(tuple(int(np.linalg.norm(nodes - p, axis=1).argmin()) for p in np.vstack(at)))
        elements.append({(2, 1): "L2", (2, 2): "L3", (3, 1): "T3", (3, 2): "T6", (4, 1): "Q4",
                         (4, 2): "Q9" if full else "Q8"}[len(f), r])
    first = {"quad": "Q4", "wedge": "W6", "pyramid": "P5", "hex": "H8"}[cell]
    _OWN[name] = SpanElement(name, cell, C.shape[1], "S", r, nodes, len(C), first, tuple(facets), elements[0],
                             powers=_powers(cell, r, full), face_elements=tuple(elements))
    return _OWN[name]


def faces(name: str) -> tuple[tuple[str, tuple[int, ...]], ...]:
    """(element, nodes of the cell) for each face (each side of a plane cell)."""
    e = cell_kind(name)
    elements = e.face_elements if isinstance(e, SpanElement) else (e.facet_element,) * len(e.facets)
    return tuple(zip(elements, e.facets, strict=True))
