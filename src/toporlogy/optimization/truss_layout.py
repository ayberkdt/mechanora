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


def ground_structure(nodes: np.ndarray, spacing: float | None = None, inside: Any = None, max_length: float = np.inf
                     ) -> np.ndarray:
    """All pairs of nodes (m, 2). ``spacing``: bars between two nodes of the regular grid of this spacing (through the
    first node) that pass over another node of it are left out, the chain of shorter ones does the same; every node of
    that grid in between must exist. ``inside(points) -> bool``: bars must stay in the domain (sampled every half
    spacing)."""
    X = np.asarray(nodes, float)
    i, j = np.triu_indices(len(X), 1)
    d = X[j] - X[i]
    length = np.linalg.norm(d, axis=1)
    keep = (length > 0) & (length <= max_length)
    if spacing is not None:
        g = (X - X[0]) / spacing
        on = np.all(np.abs(g - np.rint(g)) < 1e-6, axis=1)
        k = np.abs(np.rint(d / spacing)).astype(np.int64)
        keep &= (np.gcd.reduce(k, axis=1) == 1) | ~(on[i] & on[j])
    i, j, length = i[keep], j[keep], length[keep]
    if inside is not None:
        step = 0.5 * (spacing if spacing is not None else float(length.min()))
        ok = np.ones(len(i), bool)
        for a in range(0, len(i), 20000):
            b = slice(a, a + 20000)
            n = int(np.ceil(length[b].max() / step)) + 1
            t = (np.arange(n) + 0.5) / n
            P = X[i[b]][:, None] + t[None, :, None] * (X[j[b]] - X[i[b]])[:, None]
            ok[b] = np.asarray(inside(P.reshape(-1, X.shape[1]))).reshape(len(P), n).all(axis=1)
        i, j = i[ok], j[ok]
    return np.stack([i, j], axis=1)


def domain_nodes(domain: Any, stride: int = 1) -> np.ndarray:
    """Numbers of the grid nodes of the part, every ``stride``-th per axis from the origin."""
    ijk = np.rint((np.asarray(domain.node_coords(), float) - np.asarray(domain.origin, float)) / domain.h).astype(int)
    used = np.zeros(domain.nn, bool)
    used[np.unique(np.asarray(domain.edof)[domain.active_elements] // domain.dim)] = True
    return np.flatnonzero(used & np.all(ijk % stride == 0, axis=1))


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
    active = np.asarray(domain.active, bool)

    def inside(p: np.ndarray) -> np.ndarray:
        """A point is inside when an active cell touches it (bars may run along the boundary)."""
        g = (p - np.asarray(domain.origin, float)) / domain.h
        ok = np.zeros(len(p), bool)
        for s in np.stack(np.meshgrid(*[(-1e-6, 1e-6)] * dim, indexing="ij"), -1).reshape(-1, dim):
            c = np.floor(g + s).astype(int)
            valid = np.all((c >= 0) & (c < np.array(domain.shape)), axis=1)
            ok[valid] |= active[tuple(c[valid].T)]
        return ok
    pot = ground_structure(X[sel], stride * domain.h, None if active.all() else inside)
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
            r = linprog(np.r_[length[s] / sigma_t, length[s] / sigma_c], A_eq=sp.hstack([B, -B], format="csc"), b_eq=b[:, 0],
                        method="highs")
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
            active |= length <= 2.0 * length[active].max()               # not enough bars yet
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
        most = max(200, m // 2)                                # the worst first, at most half as many as there are
        active[bad[np.argsort(-use[bad])[:most]]] = True
    if nc == 1:
        q = (r.x[:m] - r.x[m:])[:, None]
        a = r.x[:m] / sigma_t + r.x[m:] / sigma_c
    else:
        a, q = r.x[:m], r.x[m:].reshape(nc, m).T
    vol = float(length[s] @ a)
    on = a > 1e-8 * a.max()
    return TrussLayout(X, P[s[on]], a[on], q[on], vol, U, abs(float((b * u[free]).sum()) - vol) / vol, float(use.max()),
                       len(P), m, rounds)
