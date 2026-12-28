"""Cracks in general meshes: opening them, and the stress intensities K_I, K_II, K_III along their fronts.

**Opening** (:func:`open_crack`). A crack is a set of facets inside the mesh. Around each of its nodes the cells are
joined over the facets that are not cracked; every group of them gets a node of its own. At the front there is one group
and the node stays one, at a mouth in the surface there are two, whatever the shape of the crack is.

**Axes at the front.** 2 is the normal of the crack from its side ``a`` to its side ``b``, 1 points in the plane of the
crack into the whole material ahead, 3 = 1 × 2 runs along the front. K_I > 0 opens the crack; with K_II > 0 side ``b``
slides ahead, along +1 against ``a``; with K_III > 0 it slides along +3. In the plane a crack may turn: each tip has the
axes of the piece that ends there, and the tubes reach back only as far as that piece is straight.

**Interaction integral.** For a field q_k of virtual growth, zero outside a tube of radius r around the front, and an
auxiliary field u^a that belongs to K = 1 in one mode,

    I = ∫ (σ_ij u^a_i,k + σ^a_ij u_i,k − σ_mn ε^a_mn δ_kj) q_k,j dV + ∫ σ^a_ij,j u_i,k q_k dV,

less ∫ (σ_ij u^a_i,k + σ^a_ij u_i,k − σ_mn ε^a_mn δ_kj) n_j q_k dS over a surface that the tube reaches and over the
faces of the crack: the auxiliary field has stresses there, at the ends of the front and beside a curved one. Without
these terms the modes II and III mix at a surface, and K_II around a round crack is wrong. K = E′ I/(2 L) in the modes I
and II with E′ = E/(1 − ν²), K = μ I/L in mode III, L = ∫ q ds. u^a is Williams' field
of plane strain in the axes of the nearest point of the front. Around a curved front it is not in equilibrium; its
strain is taken from its own gradient, so that it is compatible, and the last term counts the force that it leaves
(small, of the order r/R, and without it the result would depend on r). The gradients of u^a are differences with the
steps 1e-4 r and 1e-3 r.

J = ∫ (σ_ij u_i,k − W δ_kj) q_k,j dV / L needs no auxiliary field; J = (K_I² + K_II²)/E′ + K_III²/(2 μ) is a check.

A pressure on the faces of the crack is in the surface term. Every number is calculated for several radii. **What the
integrals leave out:** weight, centrifugal force and temperature inside the tube; such cases are refused. Where a front
meets a free surface the stress is singular in another way and the numbers of its last node mean little (``ends``).
Faces that press on each other are not kept apart: K_I < 0 says that a contact is missing.
"""
from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.interpolate import CubicSpline
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.locate import locate
from toporlogy.fem.mesh.jintegral import domain_integrals, effective_modulus, kolosov
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.quadrature import QuadratureRule
from toporlogy.fem.mesh.reference import get
from toporlogy.references import cite

__all__ = ["CrackFront", "FrontResponse", "crack_fronts", "open_crack", "stress_intensities"]


# ------------------------------------------------------------------------------------------------ opening
def open_crack(mesh: Mesh, facets: np.ndarray, name: str = "crack", below: bool = False) -> Mesh:
    """The mesh with the inside facets ``facets`` (cell, facet) opened (module notes). The facet sets ``name_a`` and
    ``name_b`` are the two sides, a that of the cell of the first given facet; ``below``: side b lies above, towards
    larger z, or in a plane towards larger y, or if that is no difference towards larger x."""
    f = np.asarray(facets, np.int64).reshape(-1, 2)
    pairs, keys = mesh._all_facets()
    many = len(mesh.ref.facets)
    _, face = np.unique(keys, axis=0, return_inverse=True)
    face = face.ravel()
    code = pairs[:, 0] * many + pairs[:, 1]
    at = np.argsort(code)[np.searchsorted(np.sort(code), f[:, 0] * many + f[:, 1])] if len(f) else np.zeros(0, int)
    cracked = np.zeros(face.max() + 1, bool)
    cracked[face[at]] = True
    order = np.argsort(face, kind="stable")
    twice = np.flatnonzero(face[order][1:] == face[order][:-1])
    a, b = order[twice], order[twice + 1]                                            # the two sides of an inside facet
    if not len(f) or len(np.unique(face[at])) != len(f) or not np.isin(face[at], face[a]).all():
        raise ModelError("a crack needs facets inside the mesh, each given once")
    hit = cracked[face[a]]
    sides = {int(face[p]): (int(p), int(q)) for p, q in zip(a[hit], b[hit], strict=True)}
    other = pairs[[sides[int(face[i])][1 if sides[int(face[i])][0] == i else 0] for i in at]]
    n = kn.facet_geometry(get(mesh.ref.facet_element), mesh.points[mesh.facet_nodes(f)], mesh.cell_centroids()[f[:, 0]],
                          1).normal[:, 0]
    if mesh.dim == 2:
        back = _turned_sides(mesh.facet_nodes(f)[:, :2], mesh.points, n, below)[:, None]
    else:
        up = n[0]
        if below:
            k = int(np.flatnonzero(np.abs(up) > 1e-6)[-1])
            up = up * np.sign(up[k])
        back = (n @ up < 0.0)[:, None]                                  # all of side a on one side of a plane crack
    f, other = np.where(back, other, f), np.where(back, f, other)
    nodes, nn = np.unique(mesh.facet_nodes(f)), mesh.cells.shape[1]
    corner = np.flatnonzero(np.isin(mesh.cells.ravel(), nodes))                              # (cell, node) at the crack
    number = np.full(mesh.cells.size, -1, np.int64)
    number[corner] = np.arange(len(corner))
    rows, cols = [], []
    A, B = pairs[a[~hit]], pairs[b[~hit]]
    for i, local in enumerate(mesh.ref.facets):
        for v in local:
            on = A[:, 1] == i
            c = number[A[on, 0] * nn + v]
            keep = c >= 0
            node = mesh.cells[A[on, 0], v][keep]
            to = mesh.cells[B[on, 0]][keep] == node[:, None]
            rows.append(c[keep])
            cols.append(number[B[on, 0][keep] * nn + to.argmax(axis=1)])
    r, c = np.concatenate(rows), np.concatenate(cols)
    _, group = connected_components(sp.coo_matrix((np.ones(len(r)), (r, c)), shape=(len(corner),) * 2), directed=False)
    node = mesh.cells.ravel()[corner]
    _, first, back = np.unique(np.stack([node, group], axis=1), axis=0, return_index=True, return_inverse=True)
    back = back.ravel()
    owner = node[first]
    new = np.where(np.r_[True, owner[1:] != owner[:-1]], owner, -1)                  # the first group keeps the number
    more = np.flatnonzero(new < 0)
    new[more] = mesh.n_nodes + np.arange(len(more))
    cells = mesh.cells.ravel().copy()
    cells[corner] = new[back]
    copies = sp.csr_matrix((np.ones(len(more)), (owner[more], new[more] - mesh.n_nodes)),
                           shape=(mesh.n_nodes, max(len(more), 1)))
    out = replace(mesh, points=np.vstack([mesh.points, mesh.points[owner[more]]]),
                  cells=cells.reshape(mesh.cells.shape),
                  cell_tags=mesh.cell_tags.copy(), facet_sets={**mesh.facet_sets, f"{name}_a": f, f"{name}_b": other},
                  node_sets={k: np.union1d(v, mesh.n_nodes + copies[v].indices) for k, v in mesh.node_sets.items()})
    for q in (f"{name}_a", f"{name}_b"):
        out.node_sets[q] = np.unique(out.facet_nodes(out.facet_sets[q]))
    return out


def _turned_sides(edges: np.ndarray, X: np.ndarray, n: np.ndarray, below: bool) -> np.ndarray:
    """Which edges of lines in the plane have to change their sides, so that one side of a line is side a from its one
    end to the other, however it turns. ``n``: the normals of the edges away from their cells."""
    t = np.column_stack([-n[:, 1], n[:, 0]])
    ways = np.where((np.einsum("ij,ij->i", X[edges[:, 1]] - X[edges[:, 0]], t) > 0.0)[:, None], edges, edges[:, ::-1])
    at: dict[int, list[int]] = {}
    for i, e in enumerate(ways.tolist()):
        for v in e:
            at.setdefault(v, []).append(i)
    sign, line = np.zeros(len(n)), np.zeros(len(n), int)
    long = np.linalg.norm(X[edges[:, 1]] - X[edges[:, 0]], axis=1)
    middle: list[np.ndarray] = []
    for first in range(len(n)):
        if sign[first]:
            continue
        sign[first], todo = 1.0, [first]
        while todo:
            i = todo.pop()
            line[i] = len(middle)
            for v in ways[i].tolist():
                if len(at[v]) == 2:                                          # where a line branches others begin
                    j = at[v][0] if at[v][1] == i else at[v][1]
                    if not sign[j]:
                        sign[j] = sign[i] if (ways[i, 0] == v) != (ways[j, 0] == v) else -sign[i]
                        todo.append(j)
        on = line == len(middle)
        on &= sign != 0.0
        total = ((sign * long)[on, None] * n[on]).sum(axis=0)
        middle.append(total if np.linalg.norm(total) > 1e-6 * long[on].sum() else n[first])
    up = middle[0]
    if below:
        up = up * np.sign(up[int(np.flatnonzero(np.abs(up) > 1e-6 * np.linalg.norm(up))[-1])])
    side = np.array([1.0 if m @ up >= 0.0 else -1.0 for m in middle])
    return np.asarray(sign * side[line] < 0.0)


# ------------------------------------------------------------------------------------------------ the front
@dataclass(frozen=True)
class CrackFront:
    """One front of a crack: its ``nodes`` in order (one in the plane), ``points``, ``closed``; ``normal`` (dim,) of the
    crack from side a to side b; ``ahead`` (n, dim) at the nodes, ``cell``: the length of the edges there, ``free``: how
    wide a tube around it may be before it reaches a surface, another front or itself, ``weights`` (n,) that integrate a
    function of the cells along the front."""

    nodes: np.ndarray
    points: np.ndarray
    closed: bool
    normal: np.ndarray
    ahead: np.ndarray
    cell: float
    free: float
    weights: np.ndarray

    @property
    def s(self) -> np.ndarray:
        """Length along the front, from its first node; of a closed one with the way back to it."""
        P = np.vstack([self.points, self.points[:1]]) if self.closed else self.points
        return np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])

    @property
    def ends(self) -> np.ndarray:
        """(n,) nodes at which the front meets a surface."""
        out = np.zeros(len(self.nodes), bool)
        if not self.closed and self.points.shape[1] == 3:
            out[[0, -1]] = True
        return out


def crack_fronts(m: ElasticModel, name: str) -> list[CrackFront]:
    """The fronts of the crack ``name`` of a model whose mesh was opened by :func:`open_crack`."""
    mesh = m.mesh
    if f"{name}_a" not in mesh.facet_sets:
        raise ModelError(f"no crack {name!r} in the mesh")
    fa, fb = mesh.facet_sets[f"{name}_a"], mesh.facet_sets[f"{name}_b"]
    face, dim = get(mesh.ref.facet_element), mesh.dim
    on = mesh.facet_nodes(fa)
    normals = kn.facet_geometry(face, mesh.points[on], mesh.cell_centroids()[fa[:, 0]], 2).normal[:, 0]
    normal = normals.mean(axis=0) / max(float(np.linalg.norm(normals.mean(axis=0))), 1e-300)
    if dim == 3 and np.abs(normals @ normal - 1.0).max() > 1e-6:
        raise ModelError("the crack is not plane; stress intensities in solids are for plane cracks")
    shared = np.intersect1d(on, mesh.facet_nodes(fb))
    chains: list[tuple[np.ndarray, bool]] = []
    inside = mesh.points[on[:, :face.n_vertices]].mean(axis=1)
    if dim == 2:
        chains = [(np.array([v]), False) for v in shared.tolist()]
    else:
        nv = face.n_vertices
        ends = np.stack([on[:, :nv], np.roll(on[:, :nv], -1, axis=1)], axis=2)                    # (facet, edge, 2)
        key = np.sort(ends.reshape(-1, 2), axis=1)
        _, i, count = np.unique(key, axis=0, return_index=True, return_counts=True)
        i = i[(count == 1) & np.isin(key[i], shared).all(axis=1)]
        middle = on[:, nv:2 * nv].ravel()[i] if on.shape[1] > nv else None
        chains = _chains(ends.reshape(-1, 2)[i], middle)
        inside = np.repeat(inside, nv, axis=0)[i]
    if not chains:
        raise ModelError(f"the crack {name!r} goes through the whole part and has no front")
    out, every, X = [], np.concatenate([c for c, _ in chains]), mesh.points[np.unique(on)]
    for nodes, closed in chains:
        P = mesh.points[nodes]
        back = inside[cKDTree(inside).query(P)[1]] - P                                             # into the crack
        if dim == 2:                                                                  # the piece that ends at this tip
            normal = normals[int(np.flatnonzero((on == nodes[0]).any(axis=1))[0])]
            ahead = np.array([[normal[1], -normal[0]]])
        else:
            t = np.gradient(P, axis=0) if not closed else np.roll(P, -1, axis=0) - np.roll(P, 1, axis=0)
            ahead = np.cross(normal, t)
            ahead /= np.linalg.norm(ahead, axis=1, keepdims=True)
        ahead = ahead * np.where((ahead * back).sum(axis=1) > 0.0, -1.0, 1.0)[:, None]
        beside = np.flatnonzero(np.isin(mesh.cells, nodes).any(axis=1))
        volume = float(np.median(m.problem.geom.dV[beside].sum(axis=1)))
        size = (volume * {"tri": 2.31, "quad": 1.0, "tet": 8.49, "hex": 1.0}[mesh.ref.cell]) ** (1.0 / dim)
        rest = mesh.points[np.setdiff1d(every, nodes)]
        free = float(cKDTree(rest).query(P)[0].min()) if len(rest) else np.inf
        free = min(free, _room(m, name, P, ahead), _turns(P, ahead) if dim == 3 else _straight(P[0], ahead[0], X))
        out.append(CrackFront(nodes, P, closed, normal, ahead, size, free,
                              _weights(P, closed, on.shape[1] > face.n_vertices)))
    return out


def _weights(P: np.ndarray, closed: bool, quadratic: bool) -> np.ndarray:
    """Of the nodes of a front in an integral along it: Simpson's rule for edges with a middle node."""
    if P.shape[1] == 2:
        return np.ones(1)
    Q = np.vstack([P, P[:1]]) if closed else P
    d = np.linalg.norm(np.diff(Q, axis=0), axis=1)
    w = np.zeros(len(Q))
    if quadratic:
        L = d[::2] + d[1::2]
        w[:-2:2] += L / 6.0
        w[2::2] += L / 6.0
        w[1::2] += 4.0 * L / 6.0
    else:
        w[:-1] += 0.5 * d
        w[1:] += 0.5 * d
    if closed:
        w[0] += w[-1]
        w = w[:-1]
    return w


def _straight(tip: np.ndarray, ahead: np.ndarray, X: np.ndarray) -> float:
    """How far back from a tip a crack in the plane is straight: to the nearest of its nodes ``X`` that lies beside the
    line by more than a hundredth of the distance."""
    d = tip - X
    size, beside = np.linalg.norm(d, axis=1), np.abs(d @ [ahead[1], -ahead[0]])
    off = beside > 0.01 * size + 1e-9 * float(size.max(initial=0.0))
    return float(size[off].min()) if off.any() else np.inf


def _turns(P: np.ndarray, ahead: np.ndarray) -> float:
    """Three quarters of the radius of the smallest circle that touches a front and goes through another point of it:
    beyond it a point has no single nearest place on the front, because the front bends or comes back, and near it the
    axes turn fast from point to point."""
    d = P[None] - P[:, None]
    across = np.abs(np.einsum("ijk,ik->ij", d, ahead))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = (d ** 2).sum(axis=2) / (2.0 * across)
    size = float(np.ptp(P, axis=0).max()) or 1.0
    r = r[across > 1e-9 * size]
    return 0.75 * float(r.min()) if len(r) else np.inf


def _chains(ends: np.ndarray, middle: np.ndarray | None) -> list[tuple[np.ndarray, bool]]:
    """Edges (n, 2) of fronts in order, with their middle nodes between."""
    at: dict[int, list[int]] = {}
    for k, (a, b) in enumerate(ends.tolist()):
        at.setdefault(a, []).append(k)
        at.setdefault(b, []).append(k)
    left, out = set(range(len(ends))), []
    if any(len(v) > 2 for v in at.values()):
        raise ModelError("the front of the crack branches")
    while left:
        loose = [q for q, k in at.items() if len(k) == 1 and k[0] in left]
        closed = not loose
        v = int(ends[min(left), 0]) if closed else loose[0]
        chain = [v]
        while ways := [q for q in at[v] if q in left]:
            left.discard(ways[0])
            if middle is not None:
                chain.append(int(middle[ways[0]]))
            v = int(ends[ways[0], 1] if ends[ways[0], 0] == v else ends[ways[0], 0])
            chain.append(v)
        out.append((np.array(chain[:-1] if closed else chain), closed))
    return out


def _room(model: ElasticModel, name: str, P: np.ndarray, ahead: np.ndarray) -> float:
    """Distance of the front from the nearest facet of the surface that is not parallel to the growth, or is loaded or
    held."""
    mesh = model.mesh
    k = len(mesh.ref.facets)
    f = mesh.boundary_facets()
    code = f[:, 0] * k + f[:, 1]
    own = np.concatenate([mesh.facet_sets[f"{name}_{q}"] for q in "ab"])
    f, code = (v[~np.isin(code, own[:, 0] * k + own[:, 1])] for v in (f, code))
    face, on = get(mesh.ref.facet_element), mesh.facet_nodes(f)
    n = kn.facet_geometry(face, mesh.points[on], mesh.cell_centroids()[f[:, 0]], 1).normal[:, 0]
    X = mesh.points[on]
    d, near = cKDTree(P).query(X.reshape(-1, mesh.dim))
    d, near = d.reshape(on.shape), near.reshape(on.shape)[np.arange(len(on)), d.reshape(on.shape).argmin(axis=1)]
    busy = np.zeros(len(f), bool)
    for a in model.acts:
        if a.facets is not None and a.kind in ("pressure", "traction", "springs"):
            busy |= np.isin(code, np.asarray(a.facets)[:, 0] * k + np.asarray(a.facets)[:, 1])
    counts = busy | (np.abs(np.einsum("ij,ij->i", n, ahead[near])) > 0.05)
    return float(d[counts].min()) if counts.any() else np.inf


# ------------------------------------------------------------------------------------------------ fields around it
class _Curve:
    """A smooth curve through the nodes of a front, and the axes at its points."""

    def __init__(self, front: CrackFront) -> None:
        P, s = front.points, front.s
        if front.closed:
            self.C = CubicSpline(s, np.vstack([P, P[:1]]), bc_type="periodic")
        else:
            self.C = CubicSpline(s, P)
        self.dC, self.ddC, self.length, self.closed, self.normal = self.C.derivative(), self.C.derivative(
            2), float(s[-1]), front.closed, front.normal
        t = self.dC(0.0)
        self.sign = 1.0 if np.cross(front.normal, t) @ front.ahead[0] > 0.0 else -1.0
        self.fine = np.linspace(0.0, self.length, 8 * len(s) + 1)
        self.tree = cKDTree(self.C(self.fine))

    def nearest(self, X: np.ndarray, s: np.ndarray | None = None) -> np.ndarray:
        """Length along the curve of its points nearest to ``X`` (n, 3), from the guess ``s``."""
        s = self.fine[self.tree.query(X)[1]] if s is None else s.copy()
        for _ in range(4):
            d, t = X - self.C(s), self.dC(s)
            slope = (t * t).sum(axis=1) - (d * self.ddC(s)).sum(axis=1)
            s += (d * t).sum(axis=1) / np.where(slope > 0.1, slope, 1.0)
        return s

    def axes(self, s: np.ndarray) -> np.ndarray:
        """(n, 3, 3) the axes 1, 2, 3 of the front as rows."""
        t = self.dC(s)
        three = self.sign * t / np.linalg.norm(t, axis=1, keepdims=True)
        two = np.broadcast_to(self.normal, t.shape)
        return np.stack([np.cross(two, three), two, three], axis=1)


def _fields(curve: _Curve, X: np.ndarray, s: np.ndarray, side: np.ndarray, mu: float, nu: float) -> np.ndarray:
    """(3, n, 3) displacements in x, y, z of Williams' fields with K = 1 in the modes I, II, III. ``side`` (n,): the
    side of the crack, +1 for b, from which a point is seen: beside a face the field goes on through it."""
    s = curve.nearest(X, s)
    R = curve.axes(s)
    d = X - curve.C(s)
    x, y = (np.einsum("ni,ni->n", d, R[:, i]) for i in (0, 1))
    r, t, k = np.hypot(x, y), np.arctan2(y, x), kolosov(nu, "strain")
    t = np.where((side > 0.0) & (t < -0.5 * np.pi), t + 2.0 * np.pi, np.where(
        (side < 0.0) & (t > 0.5 * np.pi), t - 2.0 * np.pi, t))
    a, c, q = np.sqrt(r / (2.0 * np.pi)) / (2.0 * mu), np.cos(t / 2), np.sin(t / 2)
    zero = np.zeros(len(X))
    own = np.array([[a * c * (k - 1 + 2 * q * q), a * q * (k + 1 - 2 * c * c), zero],
                    [a * q * (k + 1 + 2 * c * c), -a * c * (k - 1 - 2 * q * q), zero],
                    [zero, zero, 4.0 * a * q]])                                               # (mode, axis, n)
    return np.asarray(np.einsum("man,nai->mni", own, R))


def _auxiliary(curve: _Curve, X: np.ndarray, side: np.ndarray, lam: float, mu: float, nu: float
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(modes, n, 3, 3) gradient ∂u_i/∂x_k and stress, and (modes, n, 3) divergence of the stress, by differences."""
    s = curve.nearest(X)
    r = np.linalg.norm(X - curve.C(s), axis=1)
    E = np.eye(3)
    H = np.empty((3, len(X), 3, 3))

    def u(at: np.ndarray) -> np.ndarray:
        return _fields(curve, at, s, side, mu, nu)
    h = 1e-4 * r[:, None]
    for k in range(3):
        H[..., k] = (u(X + h * E[k]) - u(X - h * E[k])) / (2.0 * h)
    h = 1e-3 * r[:, None]
    mid = u(X)
    second = np.empty((3, len(X), 3, 3, 3))                                                      # ∂²u_i/∂x_j∂x_k
    for j in range(3):
        for k in range(j, 3):
            if j == k:
                v = (u(X + h * E[j]) - 2.0 * mid + u(X - h * E[j])) / h ** 2
            else:
                v = sum(p * q * u(X + h * (p * E[j] + q * E[k])) for p in (1.0, -1.0) for q in (1.0, -1.0)) / (
                    4.0 * h ** 2)
            second[..., j, k] = second[..., k, j] = v
    tr = np.trace(H, axis1=2, axis2=3)[..., None, None] * E
    S = lam * tr + mu * (H + np.swapaxes(H, 2, 3))
    div = (lam + mu) * np.einsum("mnjjk->mnk", second) + mu * np.einsum("mnijj->mni", second)
    return H, S, div


# ------------------------------------------------------------------------------------------------ the response
@dataclass(frozen=True)
class FrontResponse:
    """Along one front, for every radius: ``K`` (radii, nodes, 3) and ``J`` (radii, nodes). ``E`` = E′ of the plane or
    of plane strain and ``mu``."""

    front: CrackFront
    radii: np.ndarray
    K: np.ndarray
    J: np.ndarray
    E: float
    mu: float

    @property
    def mean(self) -> np.ndarray:
        """(nodes, 3) K_I, K_II, K_III: the mean of all radii but the smallest."""
        return np.asarray(self.K[1:].mean(axis=0) if len(self.K) > 1 else self.K[0])

    @property
    def energy(self) -> np.ndarray:
        """(nodes,) J, the energy that is set free per area of growth, in the same way."""
        return np.asarray(self.J[1:].mean(axis=0) if len(self.J) > 1 else self.J[0])

    @property
    def spread(self) -> np.ndarray:
        """(nodes,) how much √(E′ J) differs between these radii, over its largest value on the front."""
        v = np.sqrt(np.maximum(self.J[1:] if len(self.J) > 1 else self.J, 0.0))
        return np.asarray(np.ptp(v, axis=0) / max(float(v.max()), 1e-300))

    @property
    def closure(self) -> np.ndarray:
        """(nodes,) (K_I² + K_II²)/E′ + K_III²/(2 μ) − J, over the largest J: two ways to the same energy."""
        k = self.mean
        return np.asarray(((k[:, 0] ** 2 + k[:, 1] ** 2) / self.E + k[:, 2] ** 2 / (2.0 * self.mu) - self.energy)
                          / max(float(np.abs(self.energy).max()), 1e-300))


def _radii(front: CrackFront, radii: Any) -> np.ndarray:
    if radii is not None:
        out = np.atleast_1d(np.asarray(radii, float))
        if not (out > 0.0).all() or out.max() > front.free * (1.0 + 1e-9):
            raise ModelError(f"radii between 0 and {front.free:.4g}, the distance to the next surface or front")
        return np.sort(out)
    most = min(6.0 * front.cell, 0.9 * front.free)
    if most < 2.0 * front.cell:
        raise ModelError(f"the cells at the front of the crack ({front.cell:.3g}) are too large: the next surface or "
                         f"front is {front.free:.3g} away, or the front bends that much, and the integrals need two "
                         "cells and more")
    return np.linspace(most / 2.0, most, 4)


def _refused(solution: ModelSolution, name: str, case: str) -> None:
    m = solution.model
    if m.around:
        raise ModelError("a crack in a section of a body of revolution is a ring; make a solid of it (revolved)")
    if type(solution) is not ModelSolution:
        raise ModelError("stress intensities are those of a linear solution")
    weights = solution.made_of[case]
    own = np.concatenate([m.mesh.facet_sets[f"{name}_{q}"] for q in "ab"])
    k = len(m.mesh.ref.facets)
    for a in m.acts:
        if not weights.get(str(a.case), 0.0) or a.vector is None:
            continue
        if a.kind in ("gravity", "spin", "body", "temperature"):
            raise ModelError(f"stress intensities under {a.kind} are not supported: the load acts inside the integral")
        if a.facets is not None and np.isin(np.asarray(a.facets) @ [k, 1], own @ [k, 1]).any() and (
                a.kind != "pressure" or m.dim == 2):
            raise ModelError("of loads on the faces of a crack only a pressure in a solid is in the integral")


@cite("rice_1968", "shih_1986", note="path-independent integral and its form over a domain; the interaction with an "
      "auxiliary field and the term for a curved front were derived here, the papers were not read")
def stress_intensities(solution: ModelSolution, name: str = "crack", case: str | None = None, radii: Any = None
                       ) -> list[FrontResponse]:
    """The response of every front of the crack ``name`` (module notes). ``radii``: of the tubes, default four between
    half and all of five cells or of the way to the next surface."""
    m = solution.model
    case = solution.names[solution._c(case)]
    _refused(solution, name, case)
    out = []
    for front in crack_fronts(m, name):
        rs = _radii(front, radii)
        gap = np.linalg.norm(np.diff(front.points, axis=0), axis=1).max(initial=0.0)
        near = np.flatnonzero((cKDTree(front.points).query(m.mesh.points[m.mesh.cells])[0] < rs.max() + gap
                               ).any(axis=1))
        of = np.unique(m.material_of[near])
        a = m.materials[of[0]]
        if len(of) > 1 or a.D is not None or m.factor is not None or m.problem.thin is not None:
            raise ModelError("stress intensities need one material around the front that is the same in all directions "
                             "and at all temperatures, in ordinary cells")
        out.append(_plane(solution, front, case, rs, a.E, a.nu) if m.dim == 2 else
                   _solid(solution, front, case, rs, near, a.E, a.nu))
    return out


def _plane(solution: ModelSolution, front: CrackFront, case: str, rs: np.ndarray, E: float, nu: float) -> FrontResponse:
    m = solution.model
    K, J = np.zeros((len(rs), 1, 3)), np.empty((len(rs), 1))
    u = solution.vector(case)[:m.problem.ndof]
    flip = 1.0 if front.ahead[0] @ [front.normal[1], -front.normal[0]] > 0.0 else -1.0
    for i, r in enumerate(rs):
        d = domain_integrals(m.problem, u, front.points[0], front.ahead[0], 0.5 * r, r, E, nu, m.plane)
        assert d.K_I is not None and d.K_II is not None
        K[i, 0], J[i, 0] = (d.K_I, flip * d.K_II, 0.0), d.J                     # its axis 2 is 1 turned to the left
    return FrontResponse(front, rs, K, J, effective_modulus(E, nu, m.plane), E / (2.0 * (1.0 + nu)))


def _solid(solution: ModelSolution, front: CrackFront, case: str, rs: np.ndarray, near: np.ndarray, E: float, nu: float
           ) -> FrontResponse:
    m, mesh = solution.model, solution.model.mesh
    mu = E / (2.0 * (1.0 + nu))
    lam, Ep = 2.0 * mu * nu / (1.0 - 2.0 * nu), effective_modulus(E, nu, "strain")
    curve = _Curve(front)
    nodes = np.unique(mesh.cells[near])
    s = curve.nearest(mesh.points[nodes])
    r = np.linalg.norm(mesh.points[nodes] - curve.C(s), axis=1)
    inside = np.zeros(mesh.n_nodes, bool)
    inside[nodes[r < rs.max()]] = True
    near = near[inside[mesh.cells[near]].any(axis=1)]
    u, I3 = solution.displacement(case), np.eye(3)

    def flow(g: kn.Geometry, cells: np.ndarray) -> tuple[np.ndarray, np.ndarray, tuple[np.ndarray, ...]]:
        """(4, cells, points, 3, 3) the tensor in front of q_k,j of the three modes and of J, and the vector of q_k;
        gradients of u and u^a and the stress of u^a."""
        H = np.einsum("cai,cpaj->cpij", u[mesh.cells[cells]], g.dNdx)
        eps = 0.5 * (H + np.swapaxes(H, 2, 3))
        sig = lam * np.trace(eps, axis1=2, axis2=3)[..., None, None] * I3 + 2.0 * mu * eps
        middle, shape = mesh.cell_centroids()[cells], (3, *H.shape)
        side = np.sign((middle - curve.C(curve.nearest(middle))) @ front.normal)
        Ha, Sa, div = _auxiliary(curve, g.x.reshape(-1, 3), np.repeat(side, g.x.shape[1]), lam, mu, nu)
        Ha, Sa, div = Ha.reshape(shape), Sa.reshape(shape), div.reshape(shape[:-1])
        T = np.einsum("cpij,mcpik->mcpkj", sig, Ha) + np.einsum("mcpij,cpik->mcpkj", Sa, H) - np.einsum(
            "cpij,mcpij->mcp", sig, Ha)[..., None, None] * I3
        W = 0.5 * np.einsum("cpij,cpij->cp", sig, eps)
        T = np.concatenate([T, (np.einsum("cpij,cpik->cpkj", sig, H) - W[..., None, None] * I3)[None]])
        return T, np.concatenate([np.einsum("mcpi,cpik->mcpk", div, H), np.zeros((1, *H.shape[:3]))]), (H, Ha, Sa)
    g = m.problem.at(kn.rule(mesh.ref.cell, 2 * mesh.ref.degree + 1), near)
    T, B, _ = flow(g, near)
    part = np.einsum("mcpkj,cpaj,cp->mcak", T, g.dNdx, g.dV, optimize=True) + np.einsum(
        "mcpk,pa,cp->mcak", B, g.N, g.dV, optimize=True)
    R = np.zeros((4, mesh.n_nodes, 3))
    for q in range(4):
        np.add.at(R[q], mesh.cells[near], part[q])
    for a in m.acts:
        if (w := solution.made_of[case].get(str(a.case), 0.0)) and a.kind == "pressure" and a.facets is not None:
            R[:3] -= w * _pressed(m, front, curve, a, mu, nu)
    for cells, x, n, dS, push, touches in _surface(m, front, near, solution.made_of[case]):
        g = m.problem.at(QuadratureRule(mesh.ref.cell, x, np.ones(len(x)), 1, "on a facet"), cells)
        T, _, (H, Ha, Sa) = flow(g, cells)
        if push is None:
            v = np.einsum("mcpkj,cpj->mcpk", T, n)
        else:                                       # a face of the crack: σ n is known; at the front see _pressed
            v = np.concatenate([np.einsum("mcpij,cpj,cpik->mcpk", Sa, n, H) + np.einsum(
                "cpi,mcpik->mcpk", push * ~touches[:, None, None], Ha), np.einsum("cpi,cpik->cpk", push, H)[None]])
        part = np.einsum("mcpk,cp,pa->mcak", v, dS, g.N, optimize=True)
        for q in range(4):
            np.add.at(R[q], mesh.cells[cells], -part[q])
    work = np.einsum("mnk,nk->mn", R[:, nodes], curve.axes(s)[:, 0])                       # of growing by one at a node
    at, L = front.s, curve.length
    hats = _hats(at, s % L if front.closed else s, front.closed)
    weight = _hats(at, at[:len(front.nodes)], front.closed) @ front.weights
    K, J = np.empty((len(rs), len(front.nodes), 3)), np.empty((len(rs), len(front.nodes)))
    for i, most in enumerate(rs):
        q = np.clip((most - r) / (0.5 * most), 0.0, 1.0)
        each = np.einsum("mn,n,vn->mv", work, q, hats) / weight
        K[i], J[i] = (each[:3] * np.array([0.5 * Ep, 0.5 * Ep, mu])[:, None]).T, each[3]
    return FrontResponse(front, rs, K, J, Ep, mu)


def _on_crack(m: ElasticModel, front: CrackFront, f: np.ndarray) -> np.ndarray:
    """Which of the facets ``f`` lie in the plane of the crack."""
    X, size = m.mesh.points[m.mesh.facet_nodes(f)], float(np.ptp(m.mesh.points, axis=0).max())
    return np.asarray(np.abs((X - front.points[0]) @ front.normal).max(axis=1) < 1e-9 * size)


def _pressed(m: ElasticModel, front: CrackFront, curve: _Curve, a: Any, mu: float, nu: float) -> np.ndarray:
    """(modes, n_nodes, 3) ∫ t_i u^a_i,k N dS of a pressure, t = −p n, over the facets of the crack that touch its
    front. ∂u^a/∂x goes with r^-1/2 there: the integral is made along the front and in ρ = √r away from it, in which it
    is smooth."""
    mesh, out = m.mesh, np.zeros((3, m.mesh.n_nodes, 3))
    f = np.asarray(a.facets)
    f = f[_on_crack(m, front, f) & np.isin(mesh.facet_nodes(f), front.nodes).any(axis=1)]
    if not len(f):
        return out
    at = front.s
    x, w = np.polynomial.legendre.leggauss(8)
    s = (at[:-1, None] + 0.5 * (x + 1.0) * np.diff(at)[:, None]).ravel()
    ds = (0.5 * w * np.diff(at)[:, None]).ravel()
    P = mesh.points[mesh.facet_nodes(f)].reshape(-1, 3)
    far = float(np.linalg.norm(P - curve.C(curve.nearest(P)), axis=1).max())
    rho = np.sqrt(far) * (np.arange(80) + 0.5) / 80.0
    S, r = np.repeat(s, 80), np.tile(rho ** 2, len(s))
    R, eps, h = curve.axes(S), 1e-5 * curve.length, 1e-4 * r[:, None]
    X = curve.C(S) - r[:, None] * R[:, 0]
    slope = curve.dC(S) - r[:, None] * (curve.axes(S + eps)[:, 0] - curve.axes(S - eps)[:, 0]) / (2.0 * eps)
    area = np.linalg.norm(np.cross(slope, R[:, 0]), axis=1) * np.repeat(ds, 80) * np.tile(
        2.0 * rho * np.sqrt(far) / 80.0, len(s))
    p = area * np.broadcast_to(np.asarray(a.value(X) if callable(a.value) else a.value, float).reshape(-1), (len(X),))
    sides = np.sign((mesh.cell_centroids()[f[:, 0]] - front.points[0]) @ front.normal)
    for side in np.unique(sides).tolist():                                # the normal out of side b (above) points down
        cells = f[sides == side, 0]
        part = Mesh(mesh.points, mesh.cells[cells], mesh.element)
        here = locate(part, X + 1e-7 * front.cell * side * front.normal)
        on = np.flatnonzero(here.cell >= 0)
        N = mesh.ref.shape(here.xi[on])
        many = np.full(len(on), side)
        for k in range(3):
            step = np.eye(3)[k] * h[on]
            grown = (_fields(curve, X[on] + step, S[on], many, mu, nu)
                     - _fields(curve, X[on] - step, S[on], many, mu, nu)) / (2.0 * h[on])
            v = np.einsum("mni,i,n,na->mna", grown, side * front.normal, p[on], N)
            for mode in range(3):
                np.add.at(out[mode, :, k], part.cells[here.cell[on]], v[mode])
    return out


def _surface(m: ElasticModel, front: CrackFront, near: np.ndarray, weights: Mapping[str, float]
             ) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None, np.ndarray]]:
    """Facets of the surface on the cells ``near``, one of the facets of the cell after the other: cells, points in the
    reference cell, normals (cells, points, 3), areas, on the faces of the crack the traction of the loads, and which
    facets touch the front."""
    mesh, face = m.mesh, get(m.mesh.ref.facet_element)
    f = mesh.boundary_facets()
    f = f[np.isin(f[:, 0], near)]
    q = kn.rule(face.cell, 2 * face.degree + 2)
    corner = get({"tri": "T3", "quad": "Q4"}[face.cell]).shape(q.points)
    X, middle = mesh.points[mesh.facet_nodes(f)], mesh.cell_centroids()[f[:, 0]]
    crack = _on_crack(m, front, f)
    many = len(mesh.ref.facets)
    for i, local in enumerate(mesh.ref.facets):
        for own in (False, True):
            on = (f[:, 1] == i) & (crack == own)
            if not on.any():
                continue
            g = kn.facet_geometry(face, X[on], middle[on], 2 * face.degree + 2)
            push = np.zeros_like(g.normal) if own else None
            for a in m.acts if push is not None else ():
                w = weights.get(str(a.case), 0.0) if a.kind == "pressure" and a.facets is not None else 0.0
                hit = np.isin(f[on] @ [many, 1], np.asarray(a.facets) @ [many, 1]) if w else np.zeros(1, bool)
                if push is not None and hit.any():
                    x = g.x[hit]
                    p = a.value(x.reshape(-1, 3)) if callable(a.value) else a.value
                    push[hit] -= w * np.broadcast_to(np.asarray(p, float).reshape(-1), (
                        x.shape[0] * x.shape[1],)).reshape(x.shape[:2])[..., None] * g.normal[hit]
            yield f[on, 0], corner @ np.asarray(mesh.ref.nodes)[list(local[:face.n_vertices])], g.normal, g.dS, push, \
                np.isin(mesh.facet_nodes(f[on]), front.nodes).any(axis=1)


def _hats(at: np.ndarray, s: np.ndarray, closed: bool) -> np.ndarray:
    """(nodes, n) functions that are one at a node of the front and zero at the next but one node: over two pieces on
    either side, so that the middle nodes of quadratic cells see whole cells."""
    n = len(at) - 1 if closed else len(at)
    out = np.empty((n, len(s)))
    L = at[-1]
    for i in range(n):
        if closed:
            step = 2.0 * L / n
            d = np.abs((s - at[i] + 0.5 * L) % L - 0.5 * L)
            out[i] = np.clip(1.0 - d / step, 0.0, None)
        else:
            lo, hi = at[max(i - 2, 0)], at[min(i + 2, n - 1)]
            left = (s - lo) / (at[i] - lo) if at[i] > lo else np.ones(len(s))
            right = (hi - s) / (hi - at[i]) if hi > at[i] else np.ones(len(s))
            out[i] = np.clip(np.where(s <= at[i], left, right), 0.0, 1.0)
    return out
