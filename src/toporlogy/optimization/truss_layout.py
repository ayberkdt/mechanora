"""Layout optimisation of trusses by linear programming: the least volume of bars that carries given loads, and with it
the reference that a continuum design is measured against.

Plastic formulation for nodes that may be joined by any bar (ground structure; Dorn, Gomory & Greenberg 1964)::

    min Σ l_i a_i    with    B q_c = f_c,   −σ_c a <= q_c <= σ_t a      for every load case c

The dual variables u_c are virtual displacements, and a bar can only save material where its virtual strain exceeds
the limit: ε_i = b_iᵀ u / l_i > 1/σ_t (or < −1/σ_c). **Member adding** (Gilbert & Tyas 2003) therefore starts with
short bars, solves, adds the violators among *all* pairs of nodes and repeats until there is none. The result is the
optimum of the full ground structure, proven by its dual: u satisfies every strain limit and Σ f·u = volume
(:attr:`TrussLayout.gap`).

**Michell's number.** For one load case and σ_t = σ_c = 1 the volume W = Σ l |q| depends on nothing but geometry and
load. A truss of volume V has the compliance W²/(E V) at best, and with little material this is also the least
compliance of any continuum (Michell 1904; the low-volume limit of optimal composites). At a finite volume fraction a
plane sheet can do a little better, so c E V/W² is a *reference*, not a strict bound: about 1 for an excellent design.

Papers from memory, not looked up. No self-weight, no buckling, no joint size; bars may cross.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from toporlogy.references import cite

__all__ = ["TrussLayout", "truss_layout", "ground_structure", "domain_nodes", "michell_number"]


@dataclass
class TrussLayout:
    """Bars with a positive area: ``members`` (m, 2) node numbers, ``areas``, ``forces`` (m, n_cases; tension > 0);
    ``volume``; ``virtual`` displacements (n_nodes, dim, n_cases); ``gap`` = |f·u − volume|/volume; ``worst_strain``:
    the largest virtual strain over its limit among all potential bars (<= 1 up to the tolerance)."""

    nodes: np.ndarray
    members: np.ndarray
    areas: np.ndarray
    forces: np.ndarray
    volume: float
    virtual: np.ndarray
    gap: float
    worst_strain: float
    n_potential: int
    n_used: int
    iterations: int


def ground_structure(nodes: np.ndarray, inside: Any = None, max_length: float = np.inf, spacing: float | None = None
                     ) -> np.ndarray:
    """All useful pairs of nodes (m, 2): a bar that passes over another node is left out, because the chain of shorter
    ones does the same (from every node only the nearest one in each direction is joined). ``inside(points) -> bool``:
    bars must stay in the domain, sampled every half ``spacing`` (None = the shortest bar)."""
    X = np.asarray(nodes, float)
    n, rows = len(X), []
    for a in range(n - 1):
        d = X[a + 1:] - X[a]
        dist = np.linalg.norm(d, axis=1)
        if not np.all(dist > 0):
            raise ValueError("two nodes at the same place")
        key = np.rint(d / dist[:, None] * 1e9).astype(np.int64)
        order = np.lexsort((dist, *key.T))
        k = key[order]
        first = np.r_[True, np.any(k[1:] != k[:-1], axis=1)]
        b = np.sort(order[first])
        rows.append(np.stack([np.full(len(b), a), a + 1 + b], axis=1))
    P = np.concatenate(rows)
    # a neighbour with a smaller number may lie in between: the pair must be the nearest one seen from both ends
    d = X[P[:, 1]] - X[P[:, 0]]
    dist = np.linalg.norm(d, axis=1)
    key = np.rint(-d / dist[:, None] * 1e9).astype(np.int64)
    order = np.lexsort((dist, *key.T, P[:, 1]))
    k = np.c_[P[order, 1], key[order]]
    near = np.zeros(len(P), bool)
    near[order[np.r_[True, np.any(k[1:] != k[:-1], axis=1)]]] = True
    P, dist = P[near & (dist <= max_length)], dist[near & (dist <= max_length)]
    if inside is not None:
        step = 0.5 * (float(dist.min()) if spacing is None else spacing)
        ok = np.ones(len(P), bool)
        for a in range(0, len(P), 20000):
            c = slice(a, a + 20000)
            m = int(np.ceil(dist[c].max() / step)) + 1
            t = (np.arange(m) + 0.5) / m
            Q = X[P[c, 0]][:, None] + t[None, :, None] * (X[P[c, 1]] - X[P[c, 0]])[:, None]
            ok[c] = np.asarray(inside(Q.reshape(-1, X.shape[1]))).reshape(len(Q), m).all(axis=1)
        P = P[ok]
    return P


def _part(domain: Any) -> np.ndarray:
    """Cells that may hold material."""
    return np.asarray(domain.active, bool) & ~np.asarray(domain.void, bool)


def domain_nodes(domain: Any, stride: int = 1) -> np.ndarray:
    """Numbers of the grid nodes of the part, every ``stride``-th per axis from the origin."""
    ijk = np.rint((np.asarray(domain.node_coords(), float) - np.asarray(domain.origin, float)) / domain.h).astype(int)
    used = np.zeros(domain.nn, bool)
    used[np.unique(np.asarray(domain.edof)[np.flatnonzero(_part(domain).ravel())] // domain.dim)] = True
    return np.flatnonzero(used & np.all(ijk % stride == 0, axis=1))


@cite("michell_1904")
def michell_number(domain: Any, fixed: Any, F: np.ndarray, max_nodes: int = 400) -> tuple[float, TrussLayout, int]:
    """(W, layout, stride) of one load case on the grid of ``domain``: ``fixed`` box DOFs, ``F`` (ndof,). The nodes are
    the grid nodes of the part at the smallest stride that keeps at most ``max_nodes`` of them, plus the loaded nodes
    and any held node that has no held neighbour on that grid. A coarser grid gives a larger W."""
    dim, X = domain.dim, np.asarray(domain.node_coords(), float)
    held = np.zeros((domain.nn, dim), bool)
    held.reshape(-1)[np.asarray(fixed, np.int64)] = True
    f = np.asarray(F, float).reshape(domain.nn, dim)
    stride = 1
    while len(domain_nodes(domain, stride)) > max_nodes:
        stride += 1
    grid = domain_nodes(domain, stride)
    extra = [np.flatnonzero(np.any(f != 0, axis=1))]
    on = grid[held[grid].any(axis=1)]
    for i in np.flatnonzero(held.any(axis=1)):
        near = on[np.all(held[on] == held[i], axis=1)] if len(on) else on
        if not len(near) or np.linalg.norm(X[near] - X[i], axis=1).min() > 1.01 * stride * domain.h * np.sqrt(dim):
            extra.append(np.array([i]))
    sel = np.concatenate([grid, np.setdiff1d(np.unique(np.concatenate(extra)), grid)])
    part = _part(domain)

    def inside(p: np.ndarray) -> np.ndarray:
        """A point is inside when a cell of the part touches it (bars may run along the boundary)."""
        g = (p - np.asarray(domain.origin, float)) / domain.h
        ok = np.zeros(len(p), bool)
        for s in np.stack(np.meshgrid(*[(-1e-6, 1e-6)] * dim, indexing="ij"), -1).reshape(-1, dim):
            c = np.floor(g + s).astype(int)
            valid = np.all((c >= 0) & (c < np.array(domain.shape)), axis=1)
            ok[valid] |= part[tuple(c[valid].T)]
        return ok
    pot = ground_structure(X[sel], None if part.all() else inside, spacing=domain.h)
    lay = truss_layout(X[sel], held[sel], f[sel], pot)
    return lay.volume, lay, stride


@cite("dorn_1964", "gilbert_tyas_2003", note="linear program, member adding; from memory, optimum proven by the dual")
def truss_layout(nodes: np.ndarray, held: np.ndarray, loads: np.ndarray, potential: np.ndarray, sigma_t: float = 1.0,
                 sigma_c: float = 1.0, start_length: float | None = None, tol: float = 1e-6, max_iter: int = 60
                 ) -> TrussLayout:
    """Least-volume truss (module notes). ``nodes`` (n, dim); ``held`` (n, dim) bool; ``loads`` (n, dim) or
    (n, dim, n_cases); ``potential`` (m, 2) from :func:`ground_structure`; ``start_length``: bars up to this length form
    the first ground structure (None = 1.5 × the shortest)."""
    X, H = np.asarray(nodes, float), np.asarray(held, bool)
    n, dim = X.shape
    f = np.asarray(loads, float)
    f = f[:, :, None] if f.ndim == 2 else f
    if H.shape != (n, dim) or f.shape[:2] != (n, dim) or not (sigma_t > 0 and sigma_c > 0):
        raise ValueError("held (n, dim), loads (n, dim[, cases]) and positive stress limits are required")
    nc, free = f.shape[2], np.flatnonzero(~H.ravel())
    if not np.any(f.reshape(n * dim, nc)[free]):
        raise ValueError("no load on a free node")
    P = np.asarray(potential, np.int64)
    d = X[P[:, 1]] - X[P[:, 0]]
    length = np.linalg.norm(d, axis=1)
    e = d / length[:, None]
    row = np.full(n * dim, -1)
    row[free] = np.arange(len(free))
    b = f.reshape(n * dim, nc)[free]

    def equilibrium(s: np.ndarray) -> sp.csc_matrix:
        """B of the bars ``s`` (free DOFs × bars): B q = external force."""
        r = np.concatenate([row[P[s, k, None] * dim + np.arange(dim)] for k in (0, 1)], axis=1)
        v = np.concatenate([-e[s], e[s]], axis=1)
        c = np.repeat(np.arange(len(s))[:, None], 2 * dim, axis=1)
        ok = r >= 0
        return sp.csc_matrix((v[ok], (r[ok], c[ok])), shape=(len(free), len(s)))
    active = length <= (1.5 * length.min() if start_length is None else start_length) * (1 + 1e-9)
    rounds = 0
    while True:
        rounds += 1
        if rounds > max_iter:
            raise RuntimeError(f"member adding did not finish in {max_iter} rounds")
        s = np.flatnonzero(active)
        B, m = equilibrium(s), len(s)
        if nc == 1:                                           # q = q⁺ − q⁻, a = q⁺/σ_t + q⁻/σ_c
            r = linprog(np.r_[length[s] / sigma_t, length[s] / sigma_c], A_eq=sp.hstack([B, -B], format="csc"),
                        b_eq=b[:, 0], method="highs")
        else:                                                  # a, then q_c free, |q_c| within the limits
            eye, zero = sp.eye(m, format="csc"), sp.csc_matrix((m, m))
            up = [sp.hstack([-lim * eye, *(sgn * eye if k == c else zero for k in range(nc))])
                  for c in range(nc) for sgn, lim in ((1.0, sigma_t), (-1.0, sigma_c))]
            A = sp.hstack([sp.csc_matrix((len(free) * nc, m)), sp.block_diag([B] * nc)], format="csc")
            r = linprog(np.r_[length[s], np.zeros(m * nc)], A_ub=sp.vstack(up, format="csc"), b_ub=np.zeros(2 * m * nc),
                        A_eq=A, b_eq=b.T.ravel(), bounds=[(0, None)] * m + [(None, None)] * (m * nc), method="highs")
        if r.status == 2:
            if bool(active.all()):
                raise ValueError("the loads cannot be carried by any of the potential bars (a mechanism)")
            active |= length <= 2.0 * max(length[active].max(), length[~active].min())           # not enough bars yet
            continue
        if r.status != 0:
            raise RuntimeError(f"linear program: {r.message}")
        u = np.zeros((n * dim, nc))
        u[free] = np.asarray(r.eqlin.marginals).reshape(nc, len(free)).T
        U = u.reshape(n, dim, nc)
        eps = np.einsum("ik,ikc->ic", e, U[P[:, 1]] - U[P[:, 0]]) / length[:, None]
        use = np.maximum(eps * sigma_t, -eps * sigma_c).sum(axis=1) if nc == 1 else np.maximum(
            np.maximum(eps * sigma_t, -eps * sigma_c), 0.0).sum(axis=1)
        bad = np.flatnonzero((use > 1 + tol) & ~active)
        if not bad.size:
            break
        # The worst first, at most half as many as there are. When only a few violate, the volume is optimal already and
        # the virtual field is not unique: the next largest strains join, or the last rounds add one bar at a time.
        rest = np.flatnonzero(~active)
        most = min(max(200, m // 2), max(len(bad), 200, m // 10))
        active[rest[np.argsort(-use[rest])[:most]]] = True
    if nc == 1:
        q = (r.x[:m] - r.x[m:])[:, None]
        a = r.x[:m] / sigma_t + r.x[m:] / sigma_c
    else:
        a, q = r.x[:m], r.x[m:].reshape(nc, m).T
    vol = float(length[s] @ a)
    on = a > 1e-8 * a.max()
    return TrussLayout(X, P[s[on]], a[on], q[on], vol, U, abs(float((b * u[free]).sum()) - vol) / vol, float(use.max()),
                       len(P), m, rounds)
