"""Curves and surfaces of (rational) B-splines as arrays, evaluated without the kernel.

``knots`` hold every repetition, so that there are len(poles) + degree + 1 of them. :func:`spline_basis` gives the
non-zero basis functions and their derivatives at many places at once by the recursion of Cox and de Boor; a surface is
the product of two bases, a rational one the quotient of two such sums. Used for measures
(:mod:`toporlogy.cad.measures`), fitting (:mod:`toporlogy.cad.reconstruct`) and derivatives with respect to poles."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["SplineCurve", "SplineSurface", "spline_basis"]


@cite("deboor_1978", note="recursion of the basis functions and of their derivatives")
def spline_basis(knots: np.ndarray, degree: int, x: Any, derivatives: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """``first`` (n,) and ``B`` (n, derivatives + 1, degree + 1): B[k, d, j] is the d-th derivative of the basis
    function first[k] + j at x[k]. Outside the range of the knots the first or the last polynomial goes on."""
    t, p = np.asarray(knots, float), int(degree)
    x = np.atleast_1d(np.asarray(x, float))
    n = len(t) - p - 1
    if p < 0 or n < p + 1 or (np.diff(t) < 0.0).any():
        raise ValueError(f"{len(t)} knots do not make a basis of degree {p}, or they fall")
    span = np.clip(np.searchsorted(t, x, side="right") - 1, p, n - 1)
    while (t[span + 1] <= t[span]).any():                                      # the last knot belongs to the last span
        span = np.where(t[span + 1] <= t[span], span - 1, span)
    m = len(x)
    table = np.zeros((p + 1, m, p + 1))                                        # table[q]: the functions of degree q
    table[0, :, 0] = 1.0
    for q in range(1, p + 1):
        for j in range(q + 1):
            i = span - q + j                                                                  # number of the function
            if j > 0:
                w = t[i + q] - t[i]
                table[q, :, j] += (x - t[i]) / w * table[q - 1, :, j - 1]
            if j < q:
                w = t[i + q + 1] - t[i + 1]
                table[q, :, j] += (t[i + q + 1] - x) / w * table[q - 1, :, j]
    out = np.zeros((m, derivatives + 1, p + 1))
    out[:, 0] = table[p]
    for d in range(1, min(derivatives, p) + 1):                      # B' of degree q from two functions of degree q - 1
        work = table[p - d]
        for q in range(p - d + 1, p + 1):
            up = np.zeros((m, p + 1))
            for j in range(q + 1):
                i = span - q + j
                if j > 0:
                    up[:, j] += q / (t[i + q] - t[i]) * work[:, j - 1]
                if j < q:
                    up[:, j] -= q / (t[i + q + 1] - t[i + 1]) * work[:, j]
            work = up
        out[:, d] = work
    return span - p, out


def _quotient(H: list[np.ndarray]) -> list[np.ndarray]:
    """Value and first derivatives of (sum of w B P) / (sum of w B) from those of the four coordinates."""
    w = H[0][:, 3:]
    value = H[0][:, :3] / w
    return [value, *[(h[:, :3] - h[:, 3:] * value) / w for h in H[1:]]]


@dataclass(frozen=True, eq=False)
class SplineCurve:
    """``poles`` (n, 3), ``weights`` (n,) or nothing."""

    degree: int
    knots: np.ndarray
    poles: np.ndarray
    weights: np.ndarray | None = None

    def at(self, t: Any, derivatives: int = 0) -> list[np.ndarray]:
        """Points and, if asked for, the first (rational: at most one) or higher derivatives, each (n, 3)."""
        first, B = spline_basis(self.knots, self.degree, t, derivatives)
        rows = first[:, None] + np.arange(self.degree + 1)
        if self.weights is None:
            return [np.einsum("nj,njx->nx", B[:, d], self.poles[rows]) for d in range(derivatives + 1)]
        if derivatives > 1:
            raise ValueError("rational curves: first derivatives only")
        P = np.c_[self.poles * self.weights[:, None], self.weights]
        return _quotient([np.einsum("nj,njx->nx", B[:, d], P[rows]) for d in range(derivatives + 1)])


@dataclass(frozen=True, eq=False)
class SplineSurface:
    """``poles`` (nu, nv, 3), ``weights`` (nu, nv) or nothing; knots and degrees in both directions."""

    degrees: tuple[int, int]
    knots_u: np.ndarray
    knots_v: np.ndarray
    poles: np.ndarray
    weights: np.ndarray | None = None

    def __post_init__(self) -> None:
        want = (len(self.knots_u) - self.degrees[0] - 1, len(self.knots_v) - self.degrees[1] - 1)
        if self.poles.shape != (*want, 3) or (self.weights is not None and self.weights.shape != want):
            raise ValueError(f"poles {self.poles.shape} do not go with {want} functions")

    def basis(self, u: Any, v: Any, du: int = 0, dv: int = 0) -> tuple[np.ndarray, np.ndarray]:
        """Numbers of the poles (n, m) and their coefficients in the (du, dv)-th derivative of a surface without
        weights."""
        (p, q), nv = self.degrees, self.poles.shape[1]
        fu, Bu = spline_basis(self.knots_u, p, u, du)
        fv, Bv = spline_basis(self.knots_v, q, v, dv)
        i = (fu[:, None] + np.arange(p + 1))[:, :, None] * nv + (fv[:, None] + np.arange(q + 1))[:, None, :]
        return i.reshape(len(i), -1), np.einsum("ni,nj->nij", Bu[:, du], Bv[:, dv]).reshape(len(i), -1)

    def at(self, u: Any, v: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Points and the two tangents S_u and S_v, each (n, 3)."""
        (p, q) = self.degrees
        fu, Bu = spline_basis(self.knots_u, p, u, 1)
        fv, Bv = spline_basis(self.knots_v, q, v, 1)
        ru, rv = fu[:, None] + np.arange(p + 1), fv[:, None] + np.arange(q + 1)
        w = self.weights
        P = self.poles if w is None else np.concatenate([self.poles * w[:, :, None], w[:, :, None]], axis=2)
        C = P[ru[:, :, None], rv[:, None, :]]
        H = [np.einsum("ni,nj,nijx->nx", Bu[:, a], Bv[:, b], C) for a, b in ((0, 0), (1, 0), (0, 1))]
        a, b, c = H if w is None else _quotient(H)
        return a, b, c
