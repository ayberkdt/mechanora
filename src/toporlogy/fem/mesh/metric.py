"""Triangles that follow a direction: long where a field does not change, thin across a layer.

    M = metric_of(mesh, hessian_of(mesh, u), nodes=2000)         # (nodes, 2, 2)
    new = follow_metric(mesh, M)                                  # T3, edges of length about one in M
    levels = adapt_by_metric(solve, mesh, nodes=2000)             # solve, look at the second derivatives, mesh again

**The metric** M at a place says how long an edge e counts there: √(eᵀ M e). A mesh whose edges all have the length 1 is
as fine in each direction as M asks. For the error of linear interpolation the best M for a given number of nodes is
known (Loseille and Alauzet 2011): along the eigenvectors of the second derivatives H,

    M = c (det |H|)^(−1/(2p + 2)) |H|,

the same error everywhere in the norm L^p, c from the number of nodes. H is read from the finite element solution by
fitting a parabola to the values around each node. ``largest`` and ``smallest`` bound the length of cells.

**The mesh** is changed step by step: edges longer than √2 are cut in the middle, those shorter than 1/√2 vanish, the
diagonal of two triangles is turned when that makes the worse of them better, nodes move towards the middle of their
neighbours as M sees it. Every step is taken only if all triangles stay the right way round.

**What stays.** Corners of the border and of interfaces between regions, nodes in ``node_sets`` that are no nodes of a
facet set; other nodes on borders and interfaces only move along their straight line. ``shape`` = {facet set: function}
puts new nodes of a curved side back on its curve. Regions and sets go with their edges.

An error of the interpolation is not the error of the solution, but on such meshes the one follows the other.
:func:`goal_metric` weighs the second derivatives with those of the dual solution."""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.transfer import _around
from toporlogy.references import cite

__all__ = ["MetricLevel", "adapt_by_metric", "follow_metric", "goal_metric", "hessian_of", "metric_lengths",
           "metric_of"]

LONG, SHORT = math.sqrt(2.0), 1.0 / math.sqrt(2.0)
Shape = Mapping[str, Callable[[np.ndarray], np.ndarray]]


def _t3(mesh: Mesh) -> None:
    if mesh.element != "T3":
        raise ValueError(f"triangles T3 in the plane are needed, got {mesh.element}")


# ------------------------------------------------------------------------------------------------ the metric
def hessian_of(mesh: Mesh, u: Any) -> np.ndarray:
    """(nodes, 2, 2) second derivatives of a nodal field on a T3 mesh: at each node of the parabola through the values
    of its neighbours and theirs, by least squares (exact for parabolas). A node on the border looks one ring
    further."""
    _t3(mesh)
    v, X = np.asarray(u, float).reshape(-1), mesh.points
    if len(v) != mesh.n_nodes:
        raise ValueError(f"{mesh.n_nodes} values, got {len(v)}")
    n = mesh.n_nodes
    r, c = np.repeat(mesh.cells, 3, axis=1).ravel(), np.tile(mesh.cells, (1, 3)).ravel()
    A = sp.csr_matrix((np.ones(len(r)), (r, c)), (n, n))
    two = sp.csr_matrix(A @ A)
    three = sp.csr_matrix(two @ A)
    edge = np.zeros(n, bool)
    edge[mesh.boundary_nodes()] = True
    out = np.zeros((n, 2, 2))
    for i in range(n):
        G = three if edge[i] else two
        near = G.indices[G.indptr[i]:G.indptr[i + 1]]
        if len(near) < 6:
            near = three.indices[three.indptr[i]:three.indptr[i + 1]]
        d = X[near] - X[i]
        # scaled along the longest direction of the patch, so that flat patches are as good as round ones
        s, V = np.linalg.eigh(d.T @ d / len(near))
        s = np.sqrt(np.maximum(s, 1e-24 * s[-1]))
        y = d @ V / s
        w = np.exp(-0.25 * (y ** 2).sum(axis=1))
        B = np.column_stack([np.ones(len(y)), y, 0.5 * y[:, 0] ** 2, y[:, 0] * y[:, 1], 0.5 * y[:, 1] ** 2])
        q = np.linalg.lstsq(B * w[:, None], (v[near] - v[i]) * w, rcond=1e-10)[0]
        H = np.array([[q[3], q[4]], [q[4], q[5]]]) / np.outer(s, s)
        out[i] = V @ H @ V.T
    return out


def _abs(H: np.ndarray, least: float = 0.0) -> np.ndarray:
    w, V = np.linalg.eigh(0.5 * (H + np.swapaxes(H, 1, 2)))
    return np.asarray(np.einsum("nik,nk,njk->nij", V, np.maximum(np.abs(w), least), V))


def _areas(mesh: Mesh) -> np.ndarray:
    a = _area(mesh.points, mesh.cells)
    out = np.zeros(mesh.n_nodes)
    np.add.at(out, mesh.cells, np.repeat(a[:, None] / 3, 3, axis=1))
    return out


@cite("loseille_alauzet_2011", note="the metric that is best for the interpolation error in L^p")
def metric_of(mesh: Mesh, H: np.ndarray, nodes: float, p: float = 2.0, smallest: float | None = None,
              largest: float | None = None, growth: float | None = 1.6) -> np.ndarray:
    """The metric of the module notes for about ``nodes`` nodes: so many if every edge had the length 1. Meshes have
    edges between 1/√2 and √2, and came out with 5 to 40 % more. ``growth``: neighbouring cells differ in size by no
    more than this factor per cell; None leaves jumps."""
    _t3(mesh)
    X = mesh.points
    size = float(np.linalg.norm(np.ptp(X, axis=0)))
    lo, hi = smallest or 1e-6 * size, largest or 0.25 * size
    A = _abs(np.asarray(H, float))
    big = float(np.abs(A).max())
    if big <= 0.0:
        return np.tile(np.eye(2) / hi ** 2, (mesh.n_nodes, 1, 1))
    A = _abs(A, 1e-10 * big)
    M = A * np.linalg.det(A)[:, None, None] ** (-1.0 / (2 * p + 2))
    dA = _areas(mesh)
    goal = nodes * math.sqrt(3.0) / 2.0                                        # a node owns two unit triangles of √3/4
    a, b = 1e-30, 1e30
    out = M
    for _ in range(200):                                       # the bounds change the count: find the factor by halving
        c = math.sqrt(a * b)
        w, V = np.linalg.eigh(c * M)
        out = np.einsum("nik,nk,njk->nij", V, np.clip(w, 1 / hi ** 2, 1 / lo ** 2), V)
        if growth is not None:
            out = _graded(mesh, out, growth)
        n = float(dA @ np.sqrt(np.linalg.det(out)))
        if abs(n / goal - 1) < 1e-3 or b / a < 1 + 1e-9:
            break
        a, b = (c, b) if n < goal else (a, c)
    return np.asarray(out)


def goal_metric(mesh: Mesh, u: Any, z: Any, nodes: float, **bounds: Any) -> np.ndarray:
    """:func:`metric_of` for a linear functional whose dual solution is ``z``: the error is about the product of the two
    interpolation errors, so the second derivatives of each are weighted with the size of the other's."""
    Hu, Hz = _abs(hessian_of(mesh, u)), _abs(hessian_of(mesh, z))
    a, b = (np.linalg.eigvalsh(H)[:, -1] for H in (Hu, Hz))
    return metric_of(mesh, Hu * b[:, None, None] + Hz * a[:, None, None], nodes, **{"p": 1.0, **bounds})


def _log(M: np.ndarray) -> np.ndarray:
    w, V = np.linalg.eigh(M)
    return np.asarray(np.einsum("nik,nk,njk->nij", V, np.log(np.maximum(w, 1e-300)), V))


def _exp(L: np.ndarray) -> np.ndarray:
    w, V = np.linalg.eigh(L)
    return np.asarray(np.einsum("nik,nk,njk->nij", V, np.exp(w), V))


def _both(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """The metric that asks for what either of two asks for: the largest ellipse within both."""
    w, V = np.linalg.eigh(A)
    s = np.einsum("nik,nk->nik", V, 1 / np.sqrt(w))
    t = np.einsum("nik,nk->nik", V, np.sqrt(w))
    m, Q = np.linalg.eigh(np.einsum("nki,nkl,nlj->nij", s, B, s))
    T = np.einsum("nik,nkj->nij", t, Q)
    return np.asarray(np.einsum("nik,nk,njk->nij", T, np.maximum(m, 1.0), T))


def _edges(cells: np.ndarray) -> np.ndarray:
    e = np.sort(np.concatenate([cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]]), axis=1)
    return np.asarray(np.unique(e, axis=0))


def _graded(mesh: Mesh, M: np.ndarray, growth: float, rounds: int = 3) -> np.ndarray:
    e = _edges(mesh.cells)
    for _ in range(rounds):
        old = M
        for i, j in ((0, 1), (1, 0)):
            a, b = e[:, i], e[:, j]
            d = mesh.points[b] - mesh.points[a]
            L = np.sqrt(np.einsum("ni,nij,nj->n", d, M[a], d))
            grown = M[a] / (1 + L * math.log(growth))[:, None, None] ** 2
            # one neighbour after the other: the k-th edge of every node together
            order = np.argsort(b, kind="stable")
            first = np.concatenate([[True], np.diff(b[order]) > 0])
            start = np.maximum.accumulate(np.where(first, np.arange(len(order)), 0))
            k = np.arange(len(order)) - start
            for q in range(int(k.max()) + 1):
                on = order[k == q]
                M = M.copy()
                M[b[on]] = _both(M[b[on]], grown[on])
        if np.abs(M - old).max() < 1e-3 * np.abs(old).max():
            break
    return M


# ------------------------------------------------------------------------------------------------ the mesh
def _area(P: np.ndarray, T: np.ndarray) -> np.ndarray:
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    return np.asarray(0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])))


def _length(d: np.ndarray, Ma: np.ndarray, Mb: np.ndarray) -> np.ndarray:
    """Of edges between two metrics: the size 1/ℓ changes in a straight line between the ends."""
    a, b = (np.sqrt(np.maximum(np.einsum("...i,...ij,...j->...", d, M, d), 0.0)) for M in (Ma, Mb))
    r = np.where(np.abs(a - b) < 1e-6 * (a + b), 1.0, b / np.maximum(a, 1e-300))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(np.where(r == 1.0, 0.5 * (a + b), a * np.log(r) / (1 - 1 / r)))


def metric_lengths(mesh: Mesh, M: np.ndarray) -> np.ndarray:
    """The lengths of all edges of a mesh in a metric at its nodes: 1 everywhere would be perfect."""
    e = _edges(mesh.cells)
    return _length(mesh.points[e[:, 1]] - mesh.points[e[:, 0]], M[e[:, 0]], M[e[:, 1]])


def _quality(P: np.ndarray, M: np.ndarray, T: np.ndarray) -> np.ndarray:
    """1 for a triangle that is regular in the mean metric of its corners, 0 for a flat one, negative for one that is
    turned over."""
    m = M[T].mean(axis=1)
    d = [P[T[:, j]] - P[T[:, i]] for i, j in ((0, 1), (1, 2), (2, 0))]
    s = sum(np.einsum("ni,nij,nj->n", x, m, x) for x in d)
    return np.asarray(4 * math.sqrt(3.0) * _area(P, T) * np.sqrt(np.linalg.det(m)) / np.maximum(s, 1e-300))


class _State:
    """Points, triangles, regions, and the edges that must stay with the names of their sets."""

    def __init__(self, mesh: Mesh, at: Callable[[np.ndarray], np.ndarray], shape: Shape) -> None:
        self.P, self.T, self.tag = mesh.points.copy(), mesh.cells.copy(), mesh.cell_tags.copy()
        self.at, self.shape = at, shape
        self.M = at(self.P)
        self.sets = {k: np.sort(mesh.facet_nodes(f), axis=1) for k, f in mesh.facet_sets.items() if len(f)}
        named = {k: np.unique(f) for k, f in self.sets.items()}
        self.loose = {k: np.asarray(v) for k, v in mesh.node_sets.items()
                      if k not in named or not np.array_equal(np.unique(v), named[k])}
        self.regions = dict(mesh.regions)
        self.look()

    def look(self) -> None:
        """Edges with their triangles, which of them must stay, and what each node may do."""
        T, n = self.T, len(self.P)
        E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
        own, off = np.tile(np.arange(len(T)), 3), np.concatenate([T[:, 2], T[:, 0], T[:, 1]])
        key = np.sort(E, axis=1)
        order = np.lexsort((key[:, 1], key[:, 0]))
        key, own, off, E = key[order], own[order], off[order], E[order]
        first = np.concatenate([[True], (np.diff(key, axis=0) != 0).any(axis=1)])
        at = np.flatnonzero(first)
        twin = np.concatenate([~first[1:], [False]])[at]
        self.edge, self.way = key[at], E[at]
        self.side = np.stack([own[at], np.where(twin, own[np.minimum(at + 1, len(own) - 1)], -1)], axis=1)
        self.off = np.stack([off[at], np.where(twin, off[np.minimum(at + 1, len(off) - 1)], -1)], axis=1)
        names = np.zeros(len(self.edge), np.int64)                                       # which sets an edge belongs to
        code = self.edge[:, 0] * n + self.edge[:, 1]
        for b, f in enumerate(self.sets.values()):
            names |= np.isin(code, f[:, 0] * n + f[:, 1]).astype(np.int64) << b
        self.names = names
        self.stay = ~twin | (names > 0) | (twin & (self.tag[self.side[:, 0]] != self.tag[self.side[:, 1]]))
        # a node on lines that stay is free along them if there are two of the same kind in one direction
        k = self.edge[self.stay]
        kind = names[self.stay] * 2 + twin[self.stay]
        ends, q = np.concatenate([k[:, 0], k[:, 1]]), np.concatenate([k[:, 1], k[:, 0]])
        kinds = np.concatenate([kind, kind])
        count = np.bincount(ends, minlength=n)
        self.free = count == 0
        self.line = np.zeros((n, 2))
        two = np.argsort(ends, kind="stable")
        start = np.searchsorted(ends[two], np.arange(n))
        on = np.flatnonzero(count == 2)
        i, j = two[start[on]], two[start[on] + 1]
        a, b = self.P[q[i]] - self.P[on], self.P[q[j]] - self.P[on]
        t = b - a
        t /= np.maximum(np.linalg.norm(t, axis=1), 1e-300)[:, None]
        bent = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / np.maximum(
            np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1), 1e-300)
        ahead = (a * b).sum(axis=1) < 0
        curved = np.zeros(len(on), bool)
        for c, name in enumerate(self.sets):
            if name in self.shape:
                curved |= (kinds[i] // 2 >> c & 1).astype(bool)
        good = (kinds[i] == kinds[j]) & ahead & ((bent < 1e-9) | (curved & (bent < 0.35)))
        self.line[on[good]] = t[good]
        fixed = np.unique(np.concatenate([np.zeros(0, np.int64), *self.loose.values()]))
        self.free[fixed] = False
        self.line[fixed] = 0.0
        self.slides = np.abs(self.line).max(axis=1) > 0

    def back(self, X: np.ndarray, names: np.ndarray) -> np.ndarray:
        """Places on curved sides."""
        for b, name in enumerate(self.sets):
            if name in self.shape:
                on = np.flatnonzero(names >> b & 1)
                if len(on):
                    X[on] = self.shape[name](X[on])
        return X

    def lengths(self) -> np.ndarray:
        a, b = self.edge.T
        return _length(self.P[b] - self.P[a], self.M[a], self.M[b])

    def split(self) -> int:
        """Cut long edges, no two of one triangle at a time."""
        L = self.lengths()
        want = L > LONG
        rank = np.where(want, L, 0.0)
        best = np.zeros(len(self.T))
        for s in (0, 1):
            on = self.side[:, s] >= 0
            np.maximum.at(best, self.side[on, s], rank[on])
        go = want & (rank >= best[self.side[:, 0]]) & ((self.side[:, 1] < 0) | (rank >= best[self.side[:, 1]]))
        go = _alone(go, self.side, len(self.T))
        ids = np.flatnonzero(go)
        if not len(ids):
            return 0
        n = len(self.P)
        a, b = self.way[ids].T
        X = self.back(0.5 * (self.P[a] + self.P[b]), self.names[ids])
        m = n + np.arange(len(ids))
        P = np.concatenate([self.P, X])
        T, tag, new, extra = self.T.copy(), self.tag, [], []
        for s in (0, 1):
            on = self.side[ids, s] >= 0
            t, c = self.side[ids[on], s], self.off[ids[on], s]
            p, q = (a[on], b[on]) if s == 0 else (b[on], a[on])
            T[t] = np.stack([p, m[on], c], axis=1)
            new.append(np.stack([m[on], q, c], axis=1))
            extra.append(tag[t])
        T = np.concatenate([T, *new])
        if (_area(P, T) <= 0).any():                              # only a curved side can do this: leave these for now
            return 0
        self.P, self.T, self.tag = P, T, np.concatenate([tag, *extra])
        self.M = np.concatenate([self.M, self.at(X)])
        cut = {tuple(k): int(v) for k, v in zip(self.edge[ids].tolist(), m.tolist(), strict=True)}
        for name, f in self.sets.items():
            mid = np.array([cut.get(tuple(k), -1) for k in f.tolist()])
            h = mid >= 0
            self.sets[name] = np.sort(np.concatenate([f[~h], np.stack([f[h, 0], mid[h]], 1),
                                                      np.stack([f[h, 1], mid[h]], 1)]), axis=1)
        self.look()
        return len(ids)

    def merge(self) -> int:
        """Short edges vanish: one end goes to the other."""
        L = self.lengths()
        short = np.flatnonzero(L < SHORT)
        if not len(short):
            return 0
        n, T = len(self.P), self.T
        a = np.concatenate([self.edge[short, 0], self.edge[short, 1]])                                   # goes to b
        b = np.concatenate([self.edge[short, 1], self.edge[short, 0]])
        stay, length = np.tile(self.stay[short], 2), np.tile(L[short], 2)
        may = self.free[a] | (self.slides[a] & stay)
        V = sp.csr_matrix((np.ones(T.size), (T.ravel(), np.repeat(np.arange(len(T)), 3))), (n, len(T)))
        A = sp.csr_matrix((np.ones(2 * len(self.edge)), (np.concatenate([self.edge[:, 0], self.edge[:, 1]]),
                                                         np.concatenate([self.edge[:, 1], self.edge[:, 0]]))), (n, n))
        common = np.asarray(A[a].multiply(A[b]).sum(axis=1)).ravel()                            # no hole may close
        border = np.tile(self.side[short, 1] < 0, 2)
        may &= common == np.where(border, 1, 2)
        a, b, length = a[may], b[may], length[may]
        if not len(a):
            return 0
        ring = V[a].tocoo()
        r, t = ring.row, ring.col
        gone = (T[t] == b[r][:, None]).any(axis=1)
        r, t = r[~gone], t[~gone]
        now = np.where(T[t] == a[r][:, None], b[r][:, None], T[t])
        q = _quality(self.P, self.M, now)
        was = np.full(len(a), np.inf)
        np.minimum.at(was, r, _quality(self.P, self.M, T[t]))
        worst = np.full(len(a), np.inf)
        np.minimum.at(worst, r, q)
        far = np.zeros(len(a))
        for k in range(3):                                                                    # no new edge may be long
            i, j = now[:, k], now[:, (k + 1) % 3]
            np.maximum.at(far, r, _length(self.P[j] - self.P[i], self.M[i], self.M[j]))
        flat = np.full(len(a), np.inf)
        np.minimum.at(flat, r, _area(self.P, now) / np.maximum(_area(self.P, T[t]), 1e-300))
        ok = (worst > np.minimum(0.25, 0.5 * was)) & (far < LONG) & (flat > 1e-6)
        ids = np.flatnonzero(ok)
        if not len(ids):
            return 0
        ids = ids[np.argsort(length[ids], kind="stable")]
        # one after the other, and none whose triangles another one has touched
        near = [V.indices[V.indptr[i]:V.indptr[i + 1]] for i in a[ids]]
        used, take = np.zeros(len(T), bool), []
        for i, ts in zip(ids.tolist(), near, strict=True):
            if not used[ts].any():
                used[ts] = True
                nodes = T[ts].ravel()
                for k in nodes.tolist():                                          # the ring rests in this round
                    used[V.indices[V.indptr[k]:V.indptr[k + 1]]] = True
                take.append(i)
        to = np.arange(n)
        to[a[take]] = b[take]
        T = to[T]
        keep = (T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])
        left = np.setdiff1d(np.arange(n), a[take])
        new = np.full(n, -1)
        new[left] = np.arange(len(left))
        self.P, self.M, self.T, self.tag = self.P[left], self.M[left], new[T[keep]], self.tag[keep]
        for name, f in self.sets.items():
            f = to[f]
            self.sets[name] = np.unique(np.sort(new[f[f[:, 0] != f[:, 1]]], axis=1), axis=0)
        self.loose = {k: new[v] for k, v in self.loose.items()}
        self.look()
        return len(take)

    def turn(self) -> int:
        """The other diagonal of two triangles where the worse one gains."""
        ids = np.flatnonzero(~self.stay)
        if not len(ids):
            return 0
        a, b = self.way[ids].T
        c, d = self.off[ids].T
        one, two = np.stack([c, a, d], 1), np.stack([d, b, c], 1)
        old, q = (np.minimum(_quality(self.P, self.M, s), _quality(self.P, self.M, t)) for s, t in (
            (np.stack([a, b, c], 1), np.stack([b, a, d], 1)), (one, two)))
        gain = np.where((q > old + 1e-3) & (q > 0), q - old, 0.0)
        best = np.zeros(len(self.T))
        for s in (0, 1):
            np.maximum.at(best, self.side[ids, s], gain)
        go = (gain > 0) & (gain >= best[self.side[ids, 0]]) & (gain >= best[self.side[ids, 1]])
        go = _alone(go, self.side[ids], len(self.T))
        self.T[self.side[ids[go], 0]], self.T[self.side[ids[go], 1]] = one[go], two[go]
        self.look()
        return int(go.sum())

    def move(self, share: float = 0.5) -> None:
        """Nodes towards the place from which their neighbours are one unit away."""
        n = len(self.P)
        e = np.concatenate([self.edge, self.edge[:, ::-1]])
        d = self.P[e[:, 0]] - self.P[e[:, 1]]
        L = np.maximum(_length(d, self.M[e[:, 0]], self.M[e[:, 1]]), 1e-12)
        w = L ** 2
        goal, total = np.zeros((n, 2)), np.zeros(n)
        np.add.at(goal, e[:, 0], w[:, None] * (self.P[e[:, 1]] + d / L[:, None]))
        np.add.at(total, e[:, 0], w)
        step = share * (goal / np.maximum(total, 1e-300)[:, None] - self.P)
        step = np.where(self.slides[:, None], (step * self.line).sum(axis=1)[:, None] * self.line, step)
        step[~(self.free | self.slides)] = 0.0
        X = self.P + step
        if self.shape:
            of = np.zeros(n, np.int64)
            k = self.stay & (self.names > 0)
            np.bitwise_or.at(of, self.edge[k].ravel(), np.repeat(self.names[k], 2))
            X = np.where(self.slides[:, None], self.back(X.copy(), of), X)
        M = self.at(X)
        old = _quality(self.P, self.M, self.T)
        for _ in range(6):                                          # who makes a triangle worse stays where it was
            q = _quality(X, M, self.T)
            bad = q < np.minimum(old, 0.5)
            if not bad.any():
                break
            rest = np.unique(self.T[bad])
            X[rest], M[rest] = self.P[rest], self.M[rest]
        if (_quality(X, M, self.T) > 0).all():
            self.P, self.M = X, M
            self.look()

    def mesh(self) -> Mesh:
        out = Mesh(self.P, self.T, "T3", self.tag, {}, {}, self.regions)
        n = len(self.P)
        E = np.sort(np.stack([self.T[:, [0, 1]], self.T[:, [1, 2]], self.T[:, [2, 0]]], axis=1), axis=2)
        code = (E[..., 0] * n + E[..., 1]).ravel()
        order = np.argsort(code, kind="stable")
        for name, f in self.sets.items():
            at = order[np.searchsorted(code[order], f[:, 0] * n + f[:, 1])]
            out.facet_sets[name] = np.unique(np.stack([at // 3, at % 3], axis=1), axis=0)
            out.node_sets[name] = np.unique(f)
        out.node_sets |= {k: np.sort(v) for k, v in self.loose.items()}
        return out


def _alone(go: np.ndarray, side: np.ndarray, n: int) -> np.ndarray:
    """Of chosen edges with equal rank in one triangle only the first."""
    ids = np.flatnonzero(go)
    first = np.full(n, len(go))
    for s in (0, 1):
        on = ids[side[ids, s] >= 0]
        np.minimum.at(first, side[on, s], on)
    keep = (first[side[ids, 0]] == ids) & ((side[ids, 1] < 0) | (first[side[ids, 1]] == ids))
    out = np.zeros_like(go)
    out[ids[keep]] = True
    return out


def follow_metric(mesh: Mesh, metric: np.ndarray | Callable[[np.ndarray], np.ndarray], rounds: int = 12,
                  shape: Shape | None = None) -> Mesh:
    """A T3 mesh whose edges have about the length 1 in ``metric``: values at the nodes of ``mesh`` (nodes, 2, 2), or a
    function of places (n, 2) → (n, 2, 2)."""
    _t3(mesh)
    if (_area(mesh.points, mesh.cells) <= 0).any():
        raise ValueError("the triangles must be numbered counter-clockwise")
    if callable(metric):
        at = metric
    else:
        logs = _log(np.asarray(metric, float))
        if not np.isfinite(logs).all():
            raise ValueError("a metric is finite and positive")

        def at(X: np.ndarray) -> np.ndarray:
            cell, xi, _ = _around(mesh, X)
            N = np.column_stack([1 - xi.sum(axis=1), xi])
            return _exp(np.einsum("nk,nkij->nij", np.clip(N, 0.0, 1.0) / np.clip(N, 0.0, 1.0).sum(axis=1)[:, None],
                                  logs[mesh.cells[cell]]))
    s = _State(mesh, at, shape or {})
    for k in range(rounds):
        cut = 0
        for _ in range(8 if k == 0 else 3):
            new = s.split()
            cut += new
            for _ in range(2):
                if not s.turn():
                    break
            if new < 0.01 * len(s.P):
                break
        gone = 0
        for _ in range(8 if k == 0 else 3):
            new = s.merge()
            gone += new
            if new < 0.01 * len(s.P):
                break
        for _ in range(6):
            if not s.turn():
                break
        for _ in range(3):
            s.move()
        for _ in range(4):
            if not s.turn():
                break
        if cut + gone < 0.005 * len(s.P):
            break
    return s.mesh()


# ------------------------------------------------------------------------------------------------ the loop
@dataclass(frozen=True)
class MetricLevel:
    """One mesh with its solution; ``lengths``: the quantiles 5 %, 50 %, 95 % of its edges in the metric that it was
    made for, None for the first."""

    mesh: Mesh
    u: np.ndarray
    lengths: tuple[float, float, float] | None


def adapt_by_metric(solve: Callable[[Mesh], np.ndarray], mesh: Mesh, nodes: float, rounds: int = 5,
                    dual: Callable[[Mesh], np.ndarray] | None = None, shape: Shape | None = None, **bounds: Any
                    ) -> list[MetricLevel]:
    """``rounds`` times: ``solve`` on the mesh, the metric for ``nodes`` nodes from the second derivatives of the
    solution (with ``dual``: weighted for a goal), a new mesh; at last the solution on the last mesh. ``bounds``: those
    of :func:`metric_of`."""
    out: list[MetricLevel] = []
    seen: tuple[float, float, float] | None = None
    ask = float(nodes)
    for _ in range(rounds):
        u = np.asarray(solve(mesh), float).reshape(-1)
        out.append(MetricLevel(mesh, u, seen))
        M = metric_of(mesh, hessian_of(mesh, u), ask, **bounds) if dual is None else \
            goal_metric(mesh, u, np.asarray(dual(mesh), float).reshape(-1), ask, **bounds)
        new = follow_metric(mesh, M, shape=shape)
        cell, xi, _ = _around(mesh, new.points)
        N = np.clip(np.column_stack([1 - xi.sum(axis=1), xi]), 0.0, 1.0)
        at = _exp(np.einsum("nk,nkij->nij", N / N.sum(axis=1)[:, None], _log(M)[mesh.cells[cell]]))
        q = np.quantile(metric_lengths(new, at), [0.05, 0.5, 0.95])
        mesh, seen = new, (float(q[0]), float(q[1]), float(q[2]))
        ask *= min(1.0, max(0.7, nodes / new.n_nodes)) if new.n_nodes > nodes else min(1.3, nodes / new.n_nodes)
    out.append(MetricLevel(mesh, np.asarray(solve(mesh), float).reshape(-1), seen))
    return out
