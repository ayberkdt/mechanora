"""Smooth plane curves as chains of arcs and lines that have a common tangent where they meet (biarcs).

A curve X(u) is cut into pieces, and each piece becomes two arcs with its end points and end directions. A piece whose
arcs are farther from the curve than ``tol`` is halved. The distance falls with the cube of the length of a piece, so
that an ellipse to 1e-6 of its size takes some hundred arcs. Everything that is exact for arcs (area, distance, the
nodes of curved cells) is then exact for the chain. The curvature of the chain jumps from arc to arc about the one of
the curve; the relative jump falls with the length of a piece only.
"""
from __future__ import annotations

from collections.abc import Callable
from typing import Any, NamedTuple

import numpy as np

from toporlogy.references import cite

__all__ = ["ArcChain", "biarcs", "ellipse_curve", "spline_curve"]

Curve2D = tuple[Callable[[np.ndarray], np.ndarray], Callable[[np.ndarray], np.ndarray]]
"""X(u) and dX/du for (n,) parameters, both (n, 2)."""


class ArcChain(NamedTuple):
    """``points`` (n + 1, 2); arc i goes from point i to point i + 1 with the first direction ``tangent[i]`` and the
    curvature ``curvature[i]`` (positive: to the left; 0: a line)."""

    points: np.ndarray
    tangent: np.ndarray
    curvature: np.ndarray


def _curvature(p: np.ndarray, t: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Of the arc from p in the direction t to q."""
    w = q - p
    return np.asarray(2.0 * (t[:, 0] * w[:, 1] - t[:, 1] * w[:, 0]) / np.maximum((w * w).sum(axis=1), 1e-300))


def _away(x: np.ndarray, p: np.ndarray, t: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Distance of the points x (n, m, 2) to the circles or lines through p with direction t and curvature k (n,)."""
    w = x - p[:, None]
    a = t[:, None, 0] * w[..., 1] - t[:, None, 1] * w[..., 0] - 0.5 * k[:, None] * (w * w).sum(axis=2)
    return np.abs(2.0 * a / (1.0 + np.sqrt(np.maximum(1.0 - 2.0 * k[:, None] * a, 0.0))))


@cite("bolton_1975", "meek_walton_1995", note="two arcs per piece with equal lengths of the control tangents")
def biarcs(curve: Curve2D, breaks: Any, tol: float, rounds: int = 24) -> ArcChain:
    """The curve between the first and the last of ``breaks`` within ``tol``; it passes through all of them."""
    f, df = curve
    u = np.asarray(breaks, float)
    done: list[tuple[np.ndarray, ...]] = []
    a, b = u[:-1], u[1:]
    inside = (np.arange(1, 12) / 12.0)[None]
    for _ in range(rounds):
        if not len(a):
            break
        p, q, t, s = f(a), f(b), df(a), df(b)
        lt, ls = np.linalg.norm(t, axis=1), np.linalg.norm(s, axis=1)
        if not (lt.min() > 0.0 and ls.min() > 0.0):
            raise ValueError("the curve stands still at a point; it has no direction there")
        t, s = t / lt[:, None], s / ls[:, None]
        v, m = q - p, t + s
        # both control tangents d long: |q − d s − (p + d t)| = 2 d
        A, B, C = 2.0 * (1.0 - (t * s).sum(axis=1)), 2.0 * (v * m).sum(axis=1), (v * v).sum(axis=1)
        d = 2.0 * C / (B + np.sqrt(np.maximum(B * B + 4.0 * A * C, 0.0)) + 1e-300)
        mid = (p + q + d[:, None] * (t - s)) / 2.0
        w = q - p + d[:, None] * (-m)
        n = np.linalg.norm(w, axis=1)
        w = np.where(n[:, None] > 0.0, w / np.maximum(n, 1e-300)[:, None], t)                # direction where they meet
        k1, k2 = _curvature(p, t, mid), -_curvature(q, -s, mid)
        x = f((a[:, None] + inside * (b - a)[:, None]).ravel()).reshape(len(a), -1, 2)
        first = np.einsum("nmi,ni->nm", x - mid[:, None], w) < 0.0
        off = np.where(first, _away(x, p, t, k1), _away(x, mid, w, k2)).max(axis=1)
        chord = np.sqrt(C)
        fine = (off <= tol) & ((t * s).sum(axis=1) > 0.5) & (B > 0.0) & (chord > 0.0)
        done.append((a[fine], p[fine], t[fine], k1[fine], mid[fine], w[fine], k2[fine], q[fine]))
        a, b = a[~fine], b[~fine]
        c = (a + b) / 2.0
        a, b = np.concatenate([a, c]), np.concatenate([c, b])
    if len(a):
        raise ValueError(f"no chain of arcs within {tol:g} of the curve; it has a corner, or tol is too small")
    col = [np.concatenate(v) for v in zip(*done, strict=True)]
    o = np.argsort(col[0], kind="stable")
    p, t, k1, mid, w, k2, q = (v[o] for v in col[1:])
    points = np.vstack([np.stack([p, mid], axis=1).reshape(-1, 2), q[-1:]])
    tangent, k = np.stack([t, w], axis=1).reshape(-1, 2), np.stack([k1, k2], axis=1).ravel()
    chord = np.linalg.norm(np.diff(points, axis=0), axis=1)
    k = np.where(np.abs(k) * chord < 1e-7, 0.0, k)                              # circles too large for their numbers
    return ArcChain(points, tangent, k)


def ellipse_curve(centre: Any, a: float, b: float, angle: float = 0.0) -> Curve2D:
    """Semi-axes ``a`` and ``b``, the first turned by ``angle`` radians from x; u is the angle on the circle that the
    ellipse is a picture of."""
    c = np.asarray(centre, float)
    R = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
    return (lambda u: c + np.stack([a * np.cos(u), b * np.sin(u)], axis=1) @ R,
            lambda u: np.stack([-a * np.sin(u), b * np.cos(u)], axis=1) @ R)


def spline_curve(points: np.ndarray, start: Any = None, end: Any = None, closed: bool = False
                 ) -> tuple[Curve2D, np.ndarray]:
    """Cubic spline through ``points`` with the sums of the chords as parameter; the curve and its parameters at the
    points. ``start`` and ``end``: directions there; without them the curvature is zero. ``closed``: the last point is
    the first one, and nothing jumps there."""
    from scipy.interpolate import CubicSpline
    P = np.asarray(points, float)
    u = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
    if len(P) < 2 or not (np.diff(u) > 0.0).all():
        raise ValueError("a spline needs points that are different from their neighbours")

    def side(direction: Any) -> tuple[int, np.ndarray]:
        if direction is None:
            return 2, np.zeros(2)
        d = np.asarray(direction, float)
        if d.shape != (2,) or not np.linalg.norm(d) > 0.0:
            raise ValueError(f"a direction is two numbers that are not both zero, got {direction!r}")
        return 1, d / np.linalg.norm(d)
    s = CubicSpline(u, P, bc_type="periodic" if closed else (side(start), side(end)))
    return (s, s.derivative()), u
