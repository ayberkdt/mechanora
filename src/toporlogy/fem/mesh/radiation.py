"""Heat radiation between the faces of parts and to what surrounds them.

**View factors** (:func:`view_factors`). F_ij is the part of what leaves facet i evenly in all directions that arrives
at facet j. From a point of facet i a polygon j takes, over its edges r_k → r_{k+1} seen from the point,

    dF = 1/(2π) |Σ_k ∠(r_k, r_{k+1}) n · (r_k × r_{k+1})/|r_k × r_{k+1}|| ,

exactly, after what lies behind the plane of facet i is cut off; the mean over facet i is taken by quadrature, and for
pairs that are close and free by the double integral over both edges. In the plane, where the facets reach endlessly out
of it, dF = ½ Δ(sin θ), and which facet a direction meets first is found for every point and every direction between two
corners, exactly. In space the part of a facet that is hidden behind others is measured by lines to the points of a rule
on it.

**Two corrections.** A_i F_ij = A_j F_ji holds for any two faces and is imposed as the mean of both. The rows of a
closed room add up to 1; A F is scaled from both sides until they do, which keeps the first rule. ``raw`` says how far
both were off before: they are the error of the quadrature, and a row that is far below 1 is a room with a hole.

**Exchange** (:class:`SurfaceExchange`). Grey faces that send and reflect evenly in all directions: J = ε σ T⁴ + (1 − ε)
H, H = F J + F_∞ σ T_∞⁴. The heat that leaves a facet per area is J − H, spread evenly over it. T⁴ is the mean over the
facet, so temperatures may vary along the faces, and the heat that all faces of a closed room give adds up to zero
exactly. A curved facet is seen as the flat one between its corners, with its own area.

Not here: mirrors, colours (an emissivity that depends on the wave length), gases that take part, bodies of revolution
(use a sector of the solid). Temperatures are absolute. Checks: ``docs/foundations/prereg/FD_H03_radiation.md``.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.heat_transfer import STEFAN_BOLTZMANN, view_factor_polygons
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.problem import HeatProblem
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import get

__all__ = ["SurfaceExchange", "Surroundings", "ViewFactors", "view_factors"]


@dataclass(frozen=True, eq=False)
class ViewFactors:
    """``F`` (n, n) of facets with the areas ``area``; ``outside`` (n,): what leaves without meeting one of them;
    ``raw``: the largest errors of the two rules before they were imposed (module notes); ``hidden``: number of pairs
    with something between them."""

    F: np.ndarray
    area: np.ndarray
    outside: np.ndarray
    raw: dict[str, float]
    hidden: int


def view_factors(corners: Any, normals: Any, closed: bool | None = None, shadows: bool | None = None,
                 tol: float = 0.02, areas: Any = None) -> ViewFactors:
    """Of facets with the ``corners`` (n, 2, 2) in the plane or (n, 3 or 4, 3) in space and the ``normals`` out of their
    bodies. ``closed``: the rows add up to 1; None: when all of them do within ``tol``. ``shadows``: None looks whether
    any facet can stand in the way of others. ``areas``: of facets that are curved (module notes)."""
    X, n = np.asarray(corners, float), np.asarray(normals, float)
    if X.ndim != 3 or X.shape[1:] not in ((2, 2), (3, 3), (4, 3)) or n.shape != (len(X), X.shape[2]):
        raise ValueError("view_factors: corners (n, 2, 2), (n, 3, 3) or (n, 4, 3) and one normal for each")
    n = n / np.linalg.norm(n, axis=1)[:, None]
    size = float(np.ptp(X.reshape(-1, X.shape[2]), axis=0).max())
    ahead = np.einsum("jki,mi->mjk", X, n) - np.einsum("mi,mi->m", X.mean(axis=1), n)[:, None, None]
    if shadows is None:                                              # all in front of each other: nothing is in the way
        shadows = bool(ahead.min() < -1e-9 * size)
    if X.shape[2] == 2:
        G, area, hidden = _in_the_plane(X, n, bool(shadows))
    else:
        G, area, hidden = _in_space(X, n, ahead, bool(shadows), size)
    raw = {"reciprocity": float(np.abs(G - G.T).max() / area.max())}
    G = 0.5 * (G + G.T)
    rows = G.sum(axis=1) / area
    raw["row"] = float(np.abs(rows - 1.0).max())
    if closed is None:
        closed = raw["row"] <= tol
    area = area if areas is None else np.asarray(areas, float)
    if closed:
        if raw["row"] > 0.25:
            raise ModelError(f"the faces do not close a room: from one of their facets {100 * raw['row']:.0f} % of the "
                             "view meets none of them; give the temperature of the surroundings")
        d = np.ones(len(X))
        for _ in range(200):
            now = d * (G @ d) / area
            if np.abs(now - 1.0).max() < 1e-14:
                break
            d = d / np.sqrt(now)
        G = d[:, None] * G * d
        outside = np.zeros(len(X))
    else:
        over = np.maximum(rows, 1.0)                                                   # by the error of the quadrature
        G = G / np.sqrt(over[:, None] * over)
        outside = np.maximum(1.0 - G.sum(axis=1) / area, 0.0)
    return ViewFactors(G / area[:, None], area, outside, raw, hidden)


def _in_the_plane(X: np.ndarray, n: np.ndarray, shadows: bool) -> tuple[np.ndarray, np.ndarray, int]:
    t, w = np.polynomial.legendre.leggauss(8)
    length = np.linalg.norm(X[:, 1] - X[:, 0], axis=1)
    N = len(X)
    G, free = np.zeros((N, N)), np.zeros((N, N))
    own = np.stack([-n[:, 1], n[:, 0]], axis=1)
    for i in range(N):
        for a, b in zip(0.5 * (1.0 + t), 0.5 * w * length[i], strict=True):
            P = X[i, 0] + a * (X[i, 1] - X[i, 0])
            r = X - P
            s, h = r @ own[i], r @ n[i]                                                             # along and in front
            face = np.einsum("ji,ji->j", P - X.mean(axis=1), n) > 1e-12 * length
            up = h > 1e-12 * length[i]
            face &= up.any(axis=1)
            face[i] = False
            # the part of every facet in front of the plane of facet i
            with np.errstate(divide="ignore", invalid="ignore"):
                u = np.where(up[:, 0] == up[:, 1], 0.0, h[:, 0] / (h[:, 0] - h[:, 1]))
                cut = np.where(up[:, 0] == up[:, 1], 0.0, s[:, 0] + u * (s[:, 1] - s[:, 0]))
                sines = s / np.hypot(s, h)
            for k in (0, 1):
                sines[:, k] = np.where(up[:, k], sines[:, k], np.sign(cut))
            free[i] += b * 0.5 * np.abs(sines[:, 1] - sines[:, 0]) * face
            if not shadows:
                continue
            there = up.any(axis=1)
            there[i] = False
            edges = np.unique(np.concatenate([[-1.0, 1.0], sines[there].ravel()]))
            mid = 0.5 * (edges[1:] + edges[:-1])
            c = np.sqrt(np.maximum(1.0 - mid * mid, 0.0))
            # the distance at which the direction (mid, c) meets the line of each facet
            ds, dh = s[:, 1] - s[:, 0], h[:, 1] - h[:, 0]
            lo, hi = np.minimum(sines[:, 0], sines[:, 1]), np.maximum(sines[:, 0], sines[:, 1])
            with np.errstate(divide="ignore", invalid="ignore"):
                far = (s[:, 0] * dh - h[:, 0] * ds) / (mid[:, None] * dh - c[:, None] * ds)
            far = np.where((mid[:, None] > lo) & (mid[:, None] < hi) & there & (far > 0.0), far, np.inf)
            first = far.argmin(axis=1)
            met = np.isfinite(far[np.arange(len(mid)), first]) & face[first]
            np.add.at(G[i], first[met], b * 0.5 * np.diff(edges)[met])
    if not shadows:
        return free, length, 0
    less = (free + free.T) * (1.0 - 1e-9) > G + G.T
    return G, length, int(np.triu(less).sum())


def _seen(P: np.ndarray, n: np.ndarray, X: np.ndarray) -> np.ndarray:
    """dF from the point ``P`` with the normal ``n`` to the convex polygons ``X`` (m, k, 3), cut at the plane."""
    r = X - P
    h = r @ n
    a, b, ha, hb = r, np.roll(r, -1, axis=1), h, np.roll(h, -1, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        cross = a + (ha / (ha - hb))[..., None] * (b - a)
    ina, inb = ha > 0.0, hb > 0.0

    def turn(p: np.ndarray, q: np.ndarray) -> np.ndarray:
        c = np.cross(p, q)
        size = np.linalg.norm(c, axis=-1)
        return np.where(size > 0.0, np.arctan2(size, np.einsum("...i,...i->...", p, q)) * (c @ n) / np.where(
            size > 0.0, size, 1.0), 0.0)
    p, q = np.where(ina[..., None], a, np.nan_to_num(cross)), np.where(inb[..., None], b, np.nan_to_num(cross))
    total = np.where(ina | inb, turn(p, q), 0.0).sum(axis=1)
    leave, come = ina & ~inb, ~ina & inb
    split = leave.any(axis=1)
    if split.any():
        at = np.arange(len(X))
        out, back = np.nan_to_num(cross)[at, leave.argmax(axis=1)], np.nan_to_num(cross)[at, come.argmax(axis=1)]
        total = total + np.where(split, turn(out, back), 0.0)
    return np.asarray(np.abs(total) / (2.0 * np.pi))


def _in_space(X: np.ndarray, n: np.ndarray, ahead: np.ndarray, shadows: bool, size: float
              ) -> tuple[np.ndarray, np.ndarray, int]:
    N, k = X.shape[:2]
    kind = "tri" if k == 3 else "quad"
    q, f = rule(kind, 5), get("T3" if k == 3 else "Q4")
    S = f.shape(q.points)
    J = np.einsum("jni,gnd->jgid", X, f.grad(q.points))
    dA = np.linalg.norm(np.cross(J[..., 0], J[..., 1]), axis=-1) * q.weights
    P, area = np.einsum("gn,jni->jgi", S, X), dA.sum(axis=1)
    G = np.zeros((N, N))
    faces = ahead.max(axis=2) > 1e-9 * size                                               # i sees some of j in front
    both = faces & faces.T
    np.fill_diagonal(both, False)
    for i in range(N):
        j = np.flatnonzero(both[i])
        for g in range(P.shape[1]):
            front = np.einsum("ji,ji->j", P[i, g] - X[j].mean(axis=1), n[j]) > 0.0
            G[i, j[front]] += dA[i, g] * _seen(P[i, g], n[i], X[j[front]])
    hidden = 0
    clear = both.copy()
    if shadows:
        part = _visible(X, P, dA, n, both, size)
        hidden = int((part < 1.0 - 1e-12).sum() - (~both).sum()) // 2
        clear &= part >= 1.0 - 1e-12
        G *= np.where(both, part, 0.0)
    # close pairs that see all of each other: the integral over both edges
    centre, radius = X.mean(axis=1), np.linalg.norm(X - X.mean(axis=1, keepdims=True), axis=2).max(axis=1)
    apart = np.linalg.norm(centre[:, None] - centre, axis=2)
    whole = ahead.min(axis=2) >= -1e-9 * size
    near = clear & whole & whole.T & (apart < 2.0 * (radius[:, None] + radius))
    turned = np.einsum("ji,ji->j", np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), n) < 0.0
    V = [x[::-1] if back else x for x, back in zip(X, turned, strict=True)]
    for i, j in zip(*np.nonzero(np.triu(near)), strict=True):
        G[i, j] = G[j, i] = area[i] * view_factor_polygons(V[i], V[j], 16)
    return G, area, hidden


def _visible(X: np.ndarray, P: np.ndarray, dA: np.ndarray, n: np.ndarray, both: np.ndarray, size: float) -> np.ndarray:
    """The part of the exchange between facets i and j that nothing stands in the way of, by lines between the points of
    their rules, each with the weight that it has in the double integral."""
    N, g = P.shape[:2]
    T = X if X.shape[1] == 3 else np.concatenate([X[:, [0, 1, 2]], X[:, [0, 2, 3]]])
    of = np.tile(np.arange(N), len(T) // N)
    e1, e2 = T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
    mid, middle = T.mean(axis=1), X.mean(axis=1)
    wide = np.linalg.norm(T - mid[:, None], axis=2).max(axis=1)
    radius = np.linalg.norm(X - middle[:, None], axis=2).max(axis=1)
    out = np.ones((N, N))
    ii, jj = np.nonzero(np.triu(both))
    a, b = (v.ravel() for v in np.meshgrid(np.arange(g), np.arange(g), indexing="ij"))
    for start in range(0, len(ii), 256):
        i, j = ii[start:start + 256], jj[start:start + 256]
        A, B = P[i][:, a], P[j][:, b]                                                              # (pairs, lines, 3)
        v = B - A
        R = np.linalg.norm(v, axis=2)
        w = np.maximum(np.einsum("pli,pi->pl", v, n[i]), 0.0) * np.maximum(-np.einsum("pli,pi->pl", v, n[j]), 0.0)
        w = w * dA[i][:, a] * dA[j][:, b] / R ** 4
        # triangles that reach into the tube around both facets
        axis = middle[j] - middle[i]
        along = np.clip(np.einsum("pti,pi->pt", mid - middle[i][:, None], axis)
                        / np.einsum("pi,pi->p", axis, axis)[:, None], 0.0, 1.0)
        off = np.linalg.norm(middle[i][:, None] + along[..., None] * axis[:, None] - mid, axis=2)
        near = off <= np.maximum(radius[i], radius[j])[:, None] + wide
        near &= (of != i[:, None]) & (of != j[:, None])
        pair, tri = np.nonzero(near)
        blocked = np.zeros(w.shape, bool)
        for part in range(0, len(pair), 4096):
            p, t = pair[part:part + 4096], tri[part:part + 4096]
            o, d = A[p], v[p]
            c = np.cross(d, e2[t][:, None])
            det = np.einsum("pli,pi->pl", c, e1[t])
            s = o - T[t, 0][:, None]
            q = np.cross(s, e1[t][:, None])
            with np.errstate(divide="ignore", invalid="ignore"):
                x, y = np.einsum("pli,pli->pl", s, c) / det, np.einsum("pli,pli->pl", d, q) / det
                z = np.einsum("pi,pli->pl", e2[t], q) / det
            hit = (np.abs(det) > 1e-14 * size ** 3) & (x >= -1e-9) & (y >= -1e-9) & (x + y <= 1.0 + 1e-9) & (
                z > 1e-9) & (z < 1.0 - 1e-9)
            np.logical_or.at(blocked, p, hit)
        total = w.sum(axis=1)
        free = (w * ~blocked).sum(axis=1)
        out[i, j] = out[j, i] = np.where(total > 0.0, free / np.where(total > 0.0, total, 1.0), 0.0)
    return np.where(both, out, 0.0)


class SurfaceExchange:
    """Radiation between ``facets`` (n, 2) of ``problem`` with the ``emissivity`` (n,) (module notes). ``surroundings``:
    absolute temperature of what the openings show; None: the faces close a room."""

    def __init__(self, problem: HeatProblem, facets: np.ndarray, emissivity: np.ndarray, surroundings: float | None,
                 sigma: float = STEFAN_BOLTZMANN, shadows: bool | None = None) -> None:
        if problem.around:
            raise ModelError("radiation between the faces of a body of revolution is not here: use a sector of the "
                             "solid")
        mesh: Mesh = problem.mesh
        e = np.broadcast_to(np.asarray(emissivity, float), (len(facets),)).copy()
        if not ((e > 0.0) & (e <= 1.0)).all():
            raise ModelError("an emissivity lies in (0, 1]")
        fg, f = problem.facet_geometry(facets)
        if not np.array_equal(f, np.asarray(facets)):
            raise ModelError("radiation: a facet was given twice")
        nodes = mesh.facet_nodes(f)
        ref = get(mesh.ref.facet_element)
        mean = np.einsum("fqi,fq->fi", fg.normal, fg.dS)
        self.view = view_factors(mesh.points[nodes][:, :ref.n_vertices], mean, surroundings is None, shadows,
                                 areas=fg.dS.sum(axis=1))
        self.closed = surroundings is None
        self.sigma, self.surroundings, self.emissivity, self.facets = float(sigma), surroundings, e, f
        n = len(f)
        # heat per area out of the facets: q = W σ mean(T⁴) − w σ T∞⁴
        F, open_ = self.view.F, self.view.outside if surroundings is not None else np.zeros(n)
        J = np.linalg.solve(np.eye(n) - (1.0 - e)[:, None] * F, np.column_stack([np.diag(e), (1.0 - e) * open_]))
        q = J - F @ J
        self.W, self.w = q[:, :n], open_ - q[:, n]
        self._N, self._dS, self.nodes = fg.N, fg.dS * (problem.thickness if mesh.dim == 2 else 1.0), nodes
        self.area = self._dS.sum(axis=1)
        self.on, local = np.unique(nodes, return_inverse=True)
        local = np.asarray(local).reshape(nodes.shape)
        fe = np.einsum("qa,fq->fa", fg.N, self._dS)
        self._spread = np.zeros((len(self.on), n))                                       # ∫ N dS (nodes, facets)
        np.add.at(self._spread, (local, np.arange(n)[:, None]), fe)
        self._local, self._size = local, mesh.n_nodes

    def emitted(self, T: np.ndarray) -> np.ndarray:
        """σ T⁴, the mean over every facet."""
        at = np.einsum("qa,fa->fq", self._N, T[self.nodes])
        return np.asarray(self.sigma * (at ** 4 * self._dS).sum(axis=1) / self.area)

    def leaving(self, T: np.ndarray) -> np.ndarray:
        """Heat per area that leaves the facets."""
        back = 0.0 if self.surroundings is None else self.w * self.sigma * self.surroundings ** 4
        return np.asarray(self.W @ self.emitted(T) - back)

    def flow(self, T: np.ndarray) -> np.ndarray:
        """Heat per time into every node (n_nodes,)."""
        out = np.zeros(self._size)
        out[self.on] = -self._spread @ self.leaving(T)
        return out

    def tangent(self, T: np.ndarray) -> sp.csr_matrix:
        """d flow / dT."""
        at = np.einsum("qa,fa->fq", self._N, T[self.nodes])
        fe = 4.0 * self.sigma * np.einsum("fq,fq,qa->fa", at ** 3, self._dS, self._N) / self.area[:, None]
        B = np.zeros((len(self.area), len(self.on)))
        np.add.at(B, (np.arange(len(self.area))[:, None], self._local), fe)
        D = -self._spread @ (self.W @ B)
        r, c = np.broadcast_arrays(self.on[:, None], self.on)
        return sp.csr_matrix((D.ravel(), (r.ravel(), c.ravel())), shape=(self._size, self._size))

    def into(self, T: np.ndarray, facets: np.ndarray) -> float:
        """Heat per time that enters through some of the facets (their places in ``facets`` of the exchange)."""
        return float(-(self.leaving(T) * self.area)[facets].sum())

    @property
    def openness(self) -> float:
        """The heat that leaves for the surroundings is this times T⁴ − T∞⁴ if all faces are equally warm."""
        return 0.0 if self.closed else float(self.sigma * self.w @ self.area)

    def network(self, groups: Sequence[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        """Of groups of facets: the view factors between them, and the conductors ``G`` (groups, groups + 1) of the heat
        σ G_gh (T_g⁴ − T_h⁴) from one to the other, the last column to the surroundings. That heat is exact when every
        group has one temperature."""
        S = np.zeros((len(groups), len(self.area)))
        for row, f in zip(S, groups, strict=True):
            row[f] = 1.0
        view = (S * self.area) @ self.view.F @ S.T / (S @ self.area)[:, None]
        G = -(S * self.area) @ self.W @ S.T
        np.fill_diagonal(G, 0.0)
        return view, np.column_stack([G, np.zeros(len(S)) if self.closed else (S * self.area) @ self.w])


class Surroundings:
    """Faces that see nothing but large surroundings at one absolute temperature: q = ε σ (T⁴ − T∞⁴) out of the body at
    every point."""

    closed = False

    def __init__(self, problem: HeatProblem, facets: np.ndarray, emissivity: float, surroundings: float,
                 sigma: float = STEFAN_BOLTZMANN) -> None:
        if not 0.0 < emissivity <= 1.0:
            raise ModelError(f"an emissivity lies in (0, 1], got {emissivity!r}")
        fg, self.facets = problem.facet_geometry(facets)
        self.nodes = problem.mesh.facet_nodes(self.facets)
        self._N, self._dS = fg.N, fg.dS * (problem.thickness if problem.mesh.dim == 2 else 1.0)
        self.c, self.surroundings, self._size = emissivity * sigma, float(surroundings), problem.mesh.n_nodes

    def _at(self, T: np.ndarray) -> np.ndarray:
        return np.asarray(np.einsum("qa,fa->fq", self._N, T[self.nodes]))

    def flow(self, T: np.ndarray) -> np.ndarray:
        fe = np.einsum("fq,fq,qa->fa", self.c * (self.surroundings ** 4 - self._at(T) ** 4), self._dS, self._N)
        return np.bincount(self.nodes.ravel(), fe.ravel(), self._size)

    def tangent(self, T: np.ndarray) -> sp.csr_matrix:
        fe = -4.0 * self.c * np.einsum("fq,fq,qa,qb->fab", self._at(T) ** 3, self._dS, self._N, self._N)
        r = np.broadcast_to(self.nodes[:, :, None], fe.shape)
        c = np.broadcast_to(self.nodes[:, None, :], fe.shape)
        return sp.csr_matrix((fe.ravel(), (r.ravel(), c.ravel())), shape=(self._size, self._size))

    @property
    def openness(self) -> float:
        return float(self.c * self._dS.sum())

    def into(self, T: np.ndarray, facets: Any = None) -> float:
        return float((self.c * (self.surroundings ** 4 - self._at(T) ** 4) * self._dS).sum())
