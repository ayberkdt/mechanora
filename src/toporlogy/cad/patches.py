"""Bicubic patches over a closed surface of quadrilaterals (``docs/foundations/prereg/GP_G10b_smooth_surfaces.md``).

    B = patch_operator(Q, len(V))                 # sparse: points of the net -> 16 poles of every quadrilateral
    poles = net_poles(V, Q)                       # (m, 4, 4, 3)
    fit = fitted_net(V, Q, onto)                  # points of the net whose patches lie on a surface

Every quadrilateral of a net gets one Bézier patch of degree 3 × 3 (Loop and Schaefer 2008). Where four
quadrilaterals meet at all four corners, the patch is that of the uniform bicubic B-spline and of the limit of
Catmull and Clark: curvature goes on smoothly over its edges. Beside a corner with three, five or more
quadrilaterals the patches still have the same edge curves, so the surface is closed to the last digit, the corner
itself has the limit point and one tangent plane, and along the edges from there the tangent planes differ by an
angle that :func:`tangent_jumps` measures. It falls with the size of the net.

:func:`fitted_net` moves the points of the net, not those of the patches, so all of this stays true: the poles are
linear in the points, and samples of the patches are brought onto a surface in the sense of least squares.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from toporlogy.references import cite

__all__ = ["FittedNet", "fitted_net", "net_poles", "patch_operator", "patch_points", "tangent_jumps"]

_AT = ((1, 1), (2, 1), (2, 2), (1, 2))                       # poles (u, v) beside the corners 0, 1, 2, 3 of a patch
_CORNER = ((0, 0), (3, 0), (3, 3), (0, 3))


def _beside(Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """For every side i → i + 1 of every quadrilateral: the other quadrilateral there and its side."""
    m = len(Q)
    a, b = Q.ravel(), np.roll(Q, -1, axis=1).ravel()
    n = int(Q.max(initial=0)) + 1
    there, back = a * n + b, b * n + a
    order = np.argsort(there)
    at = np.minimum(np.searchsorted(there[order], back), 4 * m - 1)
    if len(np.unique(there)) < 4 * m or (there[order][at] != back).any():
        raise ValueError("a closed surface is needed: two quadrilaterals, turned alike, at every side")
    other = order[at]
    return (other // 4).reshape(m, 4), (other % 4).reshape(m, 4)


@cite("loop_schaefer_2008", note="poles of the approximate patches; from memory")
@cite("catmull_clark_1978", note="limit point; from memory")
def patch_operator(Q: np.ndarray, n: int) -> sp.csr_matrix:
    """(16 m, n): pole 4 u + v of quadrilateral q from the points of the net.

    The inner pole beside a corner with k quadrilaterals is (k v + 2 e₁ + 2 e₂ + f) / (k + 5), v the corner, e its
    neighbours in the quadrilateral and f the point across. A pole on a side is the mean of the inner poles on both
    sides of it, and a pole at a corner the mean of the inner poles around it, which is the limit point."""
    Q = np.asarray(Q, np.int64)
    m = len(Q)
    face, side = _beside(Q)
    k = np.bincount(Q.ravel(), minlength=n)
    if (k[Q] < 3).any():
        raise ValueError("a point with fewer than three quadrilaterals")
    rows = np.arange(4 * m)
    K = k[Q].ravel().astype(float)
    i = np.tile(np.arange(4), m)
    q = np.repeat(np.arange(m), 4)
    inner = sp.coo_matrix((np.concatenate([K, np.full(4 * m, 2.0), np.full(4 * m, 2.0),
                                           np.ones(4 * m)]) / np.tile(K + 5, 4),
                           (np.tile(rows, 4), np.concatenate([Q[q, (i + j) % 4] for j in (0, 1, 3, 2)]))), (4 * m,
                                                                                                            n)).tocsr()
    near = (inner + inner[(4 * face + (side +
                                       1) % 4).ravel()]) * 0.5                         # on side i, beside its start
    far = (inner[4 * q + (i + 1) % 4] + inner[(4 * face +
                                               side).ravel()]) * 0.5                          # beside its end
    mean = sp.coo_matrix((1.0 / K, (Q.ravel(), rows)), (n, 4 * m)).tocsr() @ inner
    corner = mean[Q.ravel()]
    where = np.full((4, 4), -1)
    blocks = [inner, near, far, corner]
    for c in range(4):
        where[_AT[c]] = c
        a, b = np.array(_CORNER[c]), np.array(_CORNER[(c + 1) % 4])
        where[tuple(a + (b - a) // 3)] = 4 + c
        where[tuple(b + (a - b) // 3)] = 8 + c
        where[_CORNER[c]] = 12 + c
    whole = sp.vstack(blocks).tocsr()                                                # row 4 m · block + 4 q + corner
    w = where.ravel()
    take = (4 * m * (w // 4) + w % 4)[None] + 4 * np.arange(m)[:, None]
    return sp.csr_matrix(whole[take.ravel()])


def net_poles(V: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """(m, 4, 4, 3): poles over u (side 0 → 1) and v (side 0 → 3)."""
    return np.asarray(patch_operator(Q, len(V)) @ np.asarray(V, float)).reshape(-1, 4, 4, 3)


def _bernstein(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    t = np.asarray(t, float)
    s = 1.0 - t
    return (np.stack([s ** 3, 3 * s * s * t, 3 * s * t * t, t ** 3], axis=-1),
            np.stack([-3 * s * s, 3 * s * s - 6 * s * t, 6 * s * t - 3 * t * t, 3 * t * t], axis=-1))


def patch_points(poles: np.ndarray, u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Places and unit normals (m, k, 3) at k parameters, the normals outwards for quadrilaterals seen against the clock
    from outside."""
    (a, da), (b, db) = _bernstein(u), _bernstein(v)
    X = np.einsum("ki,kj,mijd->mkd", a, b, poles)
    n = np.cross(np.einsum("ki,kj,mijd->mkd", da, b, poles), np.einsum("ki,kj,mijd->mkd", a, db, poles))
    return X, n / np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-300)


def tangent_jumps(poles: np.ndarray, Q: np.ndarray, samples: int = 9) -> np.ndarray:
    """(m, 4) largest angle in degrees between the tangent planes on both sides of every side."""
    face, side = _beside(np.asarray(Q, np.int64))
    t = np.linspace(0.0, 1.0, samples)
    zero, one = np.zeros(samples), np.ones(samples)
    along = [(t, zero), (one, t), (1.0 - t, one), (zero, 1.0 - t)]
    N = np.stack([patch_points(poles, *p)[1] for p in along],
                 axis=1)                                      # (m, 4, k, 3)
    other = N[face, side][:, :, ::-1]
    c = np.linalg.norm(np.cross(N, other), axis=-1)
    return np.degrees(np.arctan2(c, (N * other).sum(axis=-1))).max(axis=-1)


@dataclass(frozen=True, eq=False)
class FittedNet:
    """``V``: points of the net; ``poles`` of its patches; ``off`` (k,): distances of points of the patches from the
    surface, 25 of each patch, those that count; ``worst`` and ``rms`` of them; ``jump`` of the tangent plane between
    patches in degrees, the largest one; ``rounds``."""

    V: np.ndarray
    poles: np.ndarray
    off: np.ndarray
    jump: float
    rounds: int

    @property
    def worst(self) -> float:
        return float(self.off.max(initial=0.0))

    @property
    def rms(self) -> float:
        return float(math.sqrt((self.off ** 2).mean())) if len(self.off) else 0.0

    def within(self, distance: float) -> float:
        """The share of the points that are nearer than a distance."""
        return float((self.off <= distance).mean()) if len(self.off) else 1.0


def fitted_net(V: np.ndarray, Q: np.ndarray, onto: Callable[[np.ndarray], np.ndarray],
               normal: Callable[[np.ndarray], np.ndarray] | None = None, samples: int = 3, rounds: int = 6,
               fair: float = 1e-2, tolerance: float = 0.0, counts: Callable[[np.ndarray], np.ndarray] | None = None
               ) -> FittedNet:
    """The net whose patches are nearest to a surface. ``onto(X)``: the points of the surface next to X; ``normal(X)``:
    its outer unit normals there.

    Every patch has ``samples``² points with a place on the surface each: at first that next to the point of the flat
    quadrilateral, later that next to the patch itself, if it is near and seen from the same side (thin walls have two
    sides). ``fair`` weighs how much a point of the net may stand out from the mean of its neighbours against the
    distances. ``counts(X)``: which points ``worst`` and ``rms`` are about, all of them if nothing is given. Ends when
    no such point is farther than ``tolerance``."""
    from scipy.sparse.linalg import splu
    Q = np.asarray(Q, np.int64)
    V = np.asarray(V, float).copy()
    n, m = len(V), len(Q)
    B = patch_operator(Q, n)
    g = (np.arange(samples) + 0.5) / samples
    u, v = (a.ravel() for a in np.meshgrid(g, g, indexing="ij"))
    w = np.einsum("ki,kj->kij", _bernstein(u)[0], _bernstein(v)[0]).reshape(len(u), 16)
    S = sp.kron(sp.eye(m), sp.csr_matrix(w), format="csr") @ B
    E = np.concatenate([Q, np.roll(Q, -1, axis=1)], axis=None).reshape(2, -1)
    L = sp.coo_matrix((np.ones(2 * E.shape[1]), (np.append(E[0], E[1]), np.append(E[1], E[0]))), (n, n)).tocsr()
    L.data[:] = 1.0
    L = sp.eye(n) - sp.diags(1.0 / np.asarray(L.sum(axis=1)).ravel()) @ L
    solve = splu(sp.csc_matrix(S.T @ S + fair * (L.T @ L))).solve
    fine = np.linspace(0.0, 1.0, 5)
    fu, fv = (a.ravel() for a in np.meshgrid(fine, fine, indexing="ij"))
    flat = np.stack([(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v], axis=1)
    target = onto(np.einsum("kc,mcd->mkd", flat, V[Q]).reshape(-1, 3))
    side = np.linalg.norm(V[Q] - V[np.roll(Q, -1, axis=1)], axis=2).mean(axis=1)
    near = 0.35 * np.repeat(side, len(u))

    def off(poles: np.ndarray) -> np.ndarray:
        X = patch_points(poles, fu, fv)[0].reshape(-1, 3)
        d = np.linalg.norm(X - onto(X), axis=1)
        return np.asarray(d if counts is None else d[np.asarray(counts(X), bool)])
    best: tuple[float, np.ndarray, np.ndarray, np.ndarray] | None = None
    count = 0
    for count in range(1, rounds + 1):
        V = np.asarray(solve(S.T @ target))
        poles = np.asarray(B @ V).reshape(-1, 4, 4, 3)
        d = off(poles)
        high = float(d.max(initial=0.0))
        if best is None or high < best[0]:
            best = high, V.copy(), poles, d
        if high <= tolerance or count == rounds:
            break
        X, N = (a.reshape(-1, 3) for a in patch_points(poles, u, v))
        T = onto(X)
        good = np.linalg.norm(T - X, axis=1) < near
        if normal is not None:
            good &= np.einsum("ij,ij->i", normal(T), N) > 0.7
        target = np.where(good[:, None], T, target)
    assert best is not None
    _, V, poles, d = best
    return FittedNet(V, poles, d, float(tangent_jumps(poles, Q).max()), count)
