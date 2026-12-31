"""Quadrature rules on the reference cells of :mod:`toporlogy.fem.mesh.reference`.

Reference cells: line, quadrilateral and hexahedron are ``[-1, 1]^d``; triangle and tetrahedron are the unit simplex
(vertices 0, e₁, e₂(, e₃)); the prism ("wedge") is the unit triangle times ``[-1, 1]``, the pyramid has the base
``[-1, 1]²`` at z = 0 and its tip at z = 1. The weights of a rule sum to the measure of its cell (2, 4, 8; 1/2, 1/6; 1,
4/3).

* Hypercubes: tensor products of Gauss–Legendre points (:func:`numpy.polynomial.legendre.leggauss`); n points per
  direction integrate every monomial of degree ≤ 2n − 1 in each variable.
* Simplices: the collapsed (Duffy 1982) tensor product of Gauss–Legendre rules with the Jacobian of the collapse
  written out, ``x = r(1 − s)``, ``y = s`` (triangle) and ``x = r(1 − s)(1 − t)``, ``y = s(1 − t)``, ``z = t``
  (tetrahedron), on ``[0, 1]`` per direction. A monomial of total degree p becomes a polynomial of degree p, p + 1
  (, p + 2) in r, s (, t), so the number of points per direction is chosen for exactness up to the requested degree.
  The classical centroid rule (degree 1), the 3-point triangle rule at (1/6, 1/6) … (degree 2) and the 4-point Keast
  rule (degree 2, the constants of :mod:`toporlogy.post.verify`) are used where they suffice.
* Prisms: triangle times line. Pyramids: a cube that is collapsed to the tip, ``x = a(1 − z)``, ``y = b(1 − z)``.
* The collapsed rules do not treat the corners of a cell alike. An integrand that is no polynomial then depends on the
  corner that a cell begins with; :func:`symmetric_rule` has the triangle with six points (degree 4) for these.

Exactness of every rule up to its declared degree is a test (``tests/toporlogy/test_mesh_elements.py``, E5).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import cache
from itertools import combinations
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["QuadratureRule", "gauss_legendre", "nodal_rule", "rule", "symmetric_rule", "MEASURE"]

MEASURE = {"line": 2.0, "quad": 4.0, "hex": 8.0, "tri": 0.5, "tet": 1.0 / 6.0, "wedge": 1.0, "pyramid": 4.0 / 3.0}
_DIM = {"line": 1, "quad": 2, "hex": 3, "tri": 2, "tet": 3, "wedge": 3, "pyramid": 3}


@dataclass(frozen=True)
class QuadratureRule:
    """Points (nq, dim) on a reference cell, weights (nq,), and the polynomial degree integrated exactly."""

    cell: str
    points: np.ndarray
    weights: np.ndarray
    degree: int
    name: str


def gauss_legendre(n: int) -> tuple[np.ndarray, np.ndarray]:
    """n-point Gauss–Legendre rule on [-1, 1] (exact for degree 2n − 1)."""
    if n < 1:
        raise ValueError("n >= 1 points")
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def _tensor(n: int, dim: int) -> tuple[np.ndarray, np.ndarray]:
    x, w = gauss_legendre(n)
    grids = np.meshgrid(*([x] * dim), indexing="ij")
    wgrids = np.meshgrid(*([w] * dim), indexing="ij")
    P = np.stack([g.ravel() for g in grids], axis=1)
    W = np.prod(np.stack([g.ravel() for g in wgrids], axis=1), axis=1)
    return P, W


def _gl01(n: int) -> tuple[np.ndarray, np.ndarray]:
    x, w = gauss_legendre(n)
    return 0.5 * (x + 1.0), 0.5 * w


@cite("duffy_1982", note="collapsed tensor-product rules on simplices")
def _collapsed(cell: str, degree: int) -> tuple[np.ndarray, np.ndarray]:
    if cell == "tri":
        rr, wr = _gl01(max(1, math.ceil((degree + 1) / 2)))
        ss, ws = _gl01(max(1, math.ceil((degree + 2) / 2)))
        R, S = np.meshgrid(rr, ss, indexing="ij")
        WR, WS = np.meshgrid(wr, ws, indexing="ij")
        x, y = R * (1 - S), S
        W = WR * WS * (1 - S)
        return np.column_stack([x.ravel(), y.ravel()]), W.ravel()
    rr, wr = _gl01(max(1, math.ceil((degree + 1) / 2)))
    ss, ws = _gl01(max(1, math.ceil((degree + 2) / 2)))
    tt, wt = _gl01(max(1, math.ceil((degree + 3) / 2)))
    R, S, T = np.meshgrid(rr, ss, tt, indexing="ij")
    WR, WS, WT = np.meshgrid(wr, ws, wt, indexing="ij")
    x, y, z = R * (1 - S) * (1 - T), S * (1 - T), T
    W = WR * WS * WT * (1 - S) * (1 - T) ** 2
    return np.column_stack([x.ravel(), y.ravel(), z.ravel()]), W.ravel()


_KA, _KB = 0.5854101966249685, 0.1381966011250105        # Keast (1986) 4-point rule, as in post/verify.py


@cache
def _rule_cached(cell: str, degree: int) -> QuadratureRule:
    if cell not in MEASURE:
        raise ValueError(f"unknown reference cell {cell!r}: {' | '.join(MEASURE)}")
    if degree < 0:
        raise ValueError("degree >= 0")
    dim = _DIM[cell]
    if cell in ("line", "quad", "hex"):
        n = max(1, math.ceil((degree + 1) / 2))
        P, W = _tensor(n, dim)
        return QuadratureRule(cell, P, W, 2 * n - 1, f"gauss-legendre {'x'.join([str(n)] * dim)}")
    if cell == "wedge":
        t, (x, v) = _rule_cached("tri", degree), gauss_legendre(degree // 2 + 1)
        P = np.concatenate([np.column_stack([t.points, np.full(len(t.points), z)]) for z in x])
        return QuadratureRule(cell, P, np.concatenate([t.weights * w for w in v]), degree, f"triangle × {len(x)}")
    if cell == "pyramid":
        x, w = gauss_legendre(degree // 2 + 1)
        z, v = gauss_legendre(degree // 2 + 2)                      # the square shrinks with (1 − z)²: two degrees more
        z, v = 0.5 * (1.0 + z), 0.5 * v
        a, b, c = np.meshgrid(x, x, z, indexing="ij")
        W = w[:, None, None] * w[None, :, None] * v[None, None, :] * (1.0 - c) ** 2
        P = np.stack([a * (1.0 - c), b * (1.0 - c), c], axis=-1).reshape(-1, 3)
        return QuadratureRule(cell, P, W.ravel(), degree, f"collapsed cube ({W.size} points)")
    if degree <= 1:
        c = np.full((1, dim), 1.0 / (dim + 1))
        return QuadratureRule(cell, c, np.array([MEASURE[cell]]), 1, "centroid")
    if degree == 2 and cell == "tri":
        P = np.array([[1 / 6, 1 / 6], [2 / 3, 1 / 6], [1 / 6, 2 / 3]])
        return QuadratureRule(cell, P, np.full(3, 1 / 6), 2, "triangle 3-point")
    if degree == 2 and cell == "tet":
        P = np.array([[_KB, _KB, _KB], [_KA, _KB, _KB], [_KB, _KA, _KB], [_KB, _KB, _KA]])
        return QuadratureRule(cell, P, np.full(4, 1 / 24), 2, "keast 4-point")
    P, W = _collapsed(cell, degree)
    return QuadratureRule(cell, P, W, degree, f"collapsed gauss-legendre ({len(W)} points)")


_TET14 = ((0.3108859192633006098, 0.0187813209530026418), (0.092735250310891226402, 0.012248840519393658257),
          (0.045503704125649649492, 0.007091003462846911073))
"""Distances and weights of the 14 points of degree 5: two orbits (a, a, a, 1 - 3a), one (a, a, 1/2 - a, 1/2 - a)."""


@cite("dunavant_1985", "walkington_2000", note="six points of degree 4 on the triangle, from their closed form; 14 of "
      "degree 5 on the tetrahedron, solved again from the 56 moments in forty digits")
def symmetric_rule(cell: str, degree: int) -> QuadratureRule:
    """:func:`rule` with points that stay the same when the cell is turned: hypercubes, triangles up to degree 4 and
    tetrahedra up to 5."""
    if cell == "tet" and 2 < degree <= 5:
        a, w = np.array(_TET14).T
        corner = [np.where(np.eye(4)[i] > 0.0, 1.0 - 3.0 * a[k], a[k]) for k in (0, 1) for i in range(4)]
        edge = [np.where(np.isin(np.arange(4), pair), a[2], 0.5 - a[2]) for pair in combinations(range(4), 2)]
        return QuadratureRule(cell, np.array(corner + edge)[:, 1:], np.repeat(w, (4, 4, 6)), 5, "tetrahedron 14-point")
    if cell != "tri" or degree <= 2:
        if cell == "tet" and degree > 2:
            raise ValueError("no symmetric rule for a tetrahedron above degree 5")
        return rule(cell, degree)
    if degree > 4:
        raise ValueError(f"no symmetric rule for a triangle above degree 4, got {degree}")
    r = math.sqrt(10.0)
    P, W = [], []
    for sign in (1.0, -1.0):
        a = (8.0 - r + sign * math.sqrt(38.0 - 44.0 * math.sqrt(0.4))) / 18.0
        w = (620.0 + sign * math.sqrt(213125.0 - 53320.0 * r)) / 7440.0
        P += [(a, a), (1.0 - 2.0 * a, a), (a, 1.0 - 2.0 * a)]
        W += [w] * 3
    return QuadratureRule(cell, np.array(P), np.array(W), 4, "triangle 6-point")


def nodal_rule(ref: Any) -> QuadratureRule:
    """The nodes of a reference cell with equal weights: places to look at, exact for a constant only."""
    X = np.array(ref.nodes, float)
    return QuadratureRule(ref.cell, X, np.full(len(X), MEASURE[ref.cell] / len(X)), 0, "nodes")


def rule(cell: str, degree: int) -> QuadratureRule:
    """A rule on ``cell`` exact for every polynomial of total degree ≤ ``degree`` (hypercubes: in each variable)."""
    r = _rule_cached(cell, int(degree))
    r.points.setflags(write=False)
    r.weights.setflags(write=False)
    return r
