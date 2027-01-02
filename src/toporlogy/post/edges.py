"""Edges and corners of a triangle surface, where exact faces of its shape meet.

Contouring and smoothing put points onto the faces of a box, a bore or a plane, but seldom onto the edge between two of
them. A side of a triangle that joins a point on one face to one on the next cuts the edge off, by up to a cell. At the
rim of a bore such a strip belongs neither to the wall nor to the face around it: a mesh generator that looks for edges
takes its border for one. The wall of a bolt hole lost up to a fifth of its area, and the part that it holds some of its
support.

:func:`with_edges` puts the edges back. Points beside an edge go onto it, the nearest ones first, as far as the
triangles around them keep their angles. The other sides that cross it are split there, and a triangle over a corner of
three faces gets the corner. Then the triangles beside the edges are made better: points move within their faces, sides
turn, and points that are left too near to another go. All of this only where the edge belongs to the shape.

Where several edges lie closer together than a mesh of this size can follow, triangles may cut each other afterwards, or
have no height. The surface around such a place is then left as it was, and the rest is done once more.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from toporlogy.post.mesh import crossings
from toporlogy.post.primitives import BoxPrimitive, CylinderPrimitive, PlanePrimitive, Primitive, SpherePrimitive

__all__ = ["ShapeFace", "exact_faces", "with_edges"]

Places = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class ShapeFace:
    """A smooth face of an exact shape: ``off`` the signed distance of places from its surface, ``normal`` the gradient
    of that, ``beyond`` how far a place lies outside of the borders of the face (≤ 0: between them)."""

    off: Places
    normal: Places
    beyond: Places


def _flat(at: np.ndarray, n: np.ndarray, beyond: Places) -> ShapeFace:
    return ShapeFace(lambda X: (X - at) @ n, lambda X: np.broadcast_to(n, X.shape), beyond)


def exact_faces(shape: Primitive) -> list[ShapeFace]:
    """The faces of a box (6), a cylinder (wall and ends), a sphere or a half-space; none of any other shape."""
    if isinstance(shape, BoxPrimitive):
        lo, hi = np.asarray(shape.lo, float), np.asarray(shape.hi, float)
        out = []
        for axis in range(3):
            rest = [k for k in range(3) if k != axis]

            def beyond(X: np.ndarray, r: list[int] = rest) -> np.ndarray:
                return np.asarray(np.maximum(lo[r] - X[:, r], X[:, r] - hi[r]).max(axis=1))
            out += [_flat(at, np.eye(3)[axis], beyond) for at in (lo, hi)]
        return out
    if isinstance(shape, CylinderPrimitive):
        radius, half = float(shape.radius), None if shape.length is None else 0.5 * float(shape.length)

        def outwards(X: np.ndarray) -> np.ndarray:
            _, _, r = shape._frame(X)
            return np.asarray(r / np.maximum(np.linalg.norm(r, axis=1), 1e-300)[:, None])
        wall = ShapeFace(lambda X: shape.radial(X) - radius, outwards,
                         (lambda X: np.full(len(X), -np.inf)) if half is None else (
                             lambda X: np.abs(shape.axial(X)) - half))
        if half is None:
            return [wall]
        c, a = np.asarray(shape.center, float), np.asarray(shape.axis, float)
        a = a / np.linalg.norm(a)
        return [wall, *(_flat(c + s * half * a, a, lambda X: shape.radial(X) - radius) for s in (-1.0, 1.0))]
    if isinstance(shape, SpherePrimitive):
        return [ShapeFace(shape.sdf, shape.grad, lambda X: np.full(len(X), -np.inf))]
    if isinstance(shape, PlanePrimitive):
        return [ShapeFace(shape.sdf, shape.grad, lambda X: np.full(len(X), -np.inf))]
    return []


def _shapes(T: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Smallest angle (k,) in degrees and normal (k, 3) of triangles (k, 3, 3)."""
    d = T[:, [1, 2, 0]] - T
    n = np.cross(d[:, 0], -d[:, 2])
    twice = np.linalg.norm(n, axis=1)
    cos = -np.einsum("kij,kij->ki", d, d[:, [2, 0, 1]])
    return np.degrees(np.arctan2(twice[:, None], cos)).min(axis=1), n / np.maximum(twice, 1e-300)[:, None]


def _judged(T: np.ndarray, R: np.ndarray) -> np.ndarray:
    """Smallest angle of triangles, below zero if they are turned by more than 70 degrees against the normals ``R``."""
    least, n = _shapes(T)
    return np.where(np.einsum("ki,ki->k", n, R) > 0.34, least, -least)


def _numbers(on: np.ndarray, most: int = 3) -> np.ndarray:
    """(n, 3) the numbers of the first three columns that are true in each row, −1 behind them."""
    out = np.full((len(on), most), -1, np.int64)
    row, k = np.nonzero(on)
    place = np.arange(len(row)) - np.searchsorted(row, row)
    out[row[place < most], place[place < most]] = k[place < most]
    return out


def _sides(F: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(k, 2) sides and the two triangles (k, 2) beside each, of a closed surface."""
    s = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    order = np.lexsort((s[:, 1], s[:, 0]))
    return s[order[::2]], np.stack([order[::2], order[1::2]], axis=1) % len(F)


def _closed(F: np.ndarray) -> bool:
    """Whether every side belongs to two triangles."""
    s = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    return bool((np.unique(s, axis=0, return_counts=True)[1] == 2).all())


class _Around:
    """Triangles around every point."""

    def __init__(self, F: np.ndarray, n: int) -> None:
        flat = F.ravel()
        self.order = np.argsort(flat, kind="stable") // 3
        self.start = np.concatenate([[0], np.cumsum(np.bincount(flat, minlength=n))])

    def __call__(self, v: int) -> np.ndarray:
        return self.order[self.start[v]:self.start[v + 1]]


class _Work:
    """The surface φ = 0 of a shape with the exact ``faces``, in cells of the size ``e``."""

    def __init__(self, faces: Sequence[ShapeFace], phi: Places, e: float) -> None:
        self.faces, self.phi, self.e, self.near = faces, phi, e, 1e-3 * e
        self.way = np.ones(len(faces))
        self.left, self.reach = np.zeros((0, 3)), 0.0                      # places around which nothing is to be done

    def may(self, X: np.ndarray) -> np.ndarray:
        """Which places are not near one that is to be left alone."""
        if not len(self.left) or not len(X):
            return np.ones(len(X), bool)
        return np.asarray(cKDTree(self.left).query(X)[0] > self.reach)

    # ------------------------------------------------------------------------------------------ places and faces
    def lies(self, X: np.ndarray) -> np.ndarray:
        """(n, faces) which places lie on which face. Two faces in one surface count as one."""
        on = np.stack([(np.abs(f.off(X)) < self.near) & (f.beyond(X) < self.near) for f in self.faces], axis=1)
        for k, m in np.argwhere(np.triu(on.T.astype(np.int64) @ on, 1)):
            both = np.flatnonzero(on[:, k] & on[:, m])
            cos = np.einsum("ni,ni->n", self.faces[k].normal(X[both]), self.faces[m].normal(X[both]))
            on[both[np.abs(cos) > 1.0 - 1e-6], m] = False
        return on

    def zero(self, X: np.ndarray) -> np.ndarray:
        """Which places are on the surface of the shape."""
        return np.abs(self.phi(X)) < 0.02 * self.e if len(X) else np.zeros(0, bool)

    def meet(self, P: np.ndarray, sets: np.ndarray, rounds: int = 8) -> tuple[np.ndarray, np.ndarray]:
        """The places next to ``P`` (n, 3) on all the faces whose numbers stand in ``sets`` (n, 2 or 3; −1: none), and
        which of them were found: Newton's method with the shortest step. Faces nearly parallel do not meet."""
        P, found = P.copy(), np.zeros(len(P), bool)
        for one in np.unique(sets, axis=0):
            at, these = np.flatnonzero((sets == one).all(axis=1)), [self.faces[k] for k in one if k >= 0]
            X, sound = P[at], np.ones(len(at), bool)
            for _ in range(rounds):
                g, J = np.stack([f.off(X) for f in these], axis=1), np.stack([f.normal(X) for f in these], axis=1)
                A = J @ J.transpose(0, 2, 1)
                sound &= np.linalg.det(A) > 1e-3
                A[~sound] = np.eye(len(these))
                X = X - np.einsum("nki,nk->ni", J, np.linalg.solve(A, g[:, :, None])[:, :, 0])
            away = np.stack([np.abs(f.off(X)) for f in these], axis=1).max(axis=1)
            beyond = np.stack([f.beyond(X) for f in these], axis=1).max(axis=1)
            found[at], P[at] = sound & (away < 1e-3 * self.near) & (beyond < self.near), X
        return P, found

    def _within(self, X: np.ndarray, which: np.ndarray) -> np.ndarray:
        """Whether the places next to ``X`` on the faces ``which`` (n,) are on the surface of the shape, too."""
        out = np.zeros(len(X), bool)
        for k in np.unique(which):
            f, at = self.faces[k], np.flatnonzero(which == k)
            Y = X[at]
            for _ in range(3):
                Y = Y - f.off(Y)[:, None] * f.normal(Y)
            out[at] = self.zero(Y)
        return out

    def is_edge(self, P: np.ndarray, sets: np.ndarray, good: np.ndarray) -> np.ndarray:
        """Which of the ``good`` places ``P``, each on two faces, are on an edge of the shape: both faces go on from
        there for half a cell. A face that is a narrower strip is none that a mesh of this size can have."""
        out = good.copy()
        out[good] = self.zero(P[good])
        for one in np.unique(sets[out], axis=0):
            at = np.flatnonzero(out & (sets == one).all(axis=1))
            n = [self.faces[k].normal(P[at]) for k in one]
            along = np.cross(n[0], n[1])
            for k, normal in zip(one, n, strict=True):
                side = np.cross(normal, along)
                side = 0.5 * self.e * side / np.linalg.norm(side, axis=1)[:, None]
                which = np.full(len(at), k)
                out[at] &= self._within(P[at] + side, which) | self._within(P[at] - side, which)
        return out

    # -------------------------------------------------------------------------------------------- triangles and faces
    def outwards(self, V: np.ndarray, F: np.ndarray, on: np.ndarray, count: bool = False) -> np.ndarray:
        """(nf, 3) the normals that triangles should have: that of the exact face that they lie in, or else their own.
        ``count``: find out first on which side of every face the shape lies."""
        T = V[F]
        R, same = _shapes(T)[1], on[F].all(axis=1)
        at = np.flatnonzero(same.any(axis=1))
        which, middle = same[at].argmax(axis=1), T[at].mean(axis=1)
        for k in np.unique(which):
            these = at[which == k]
            n = self.faces[k].normal(middle[which == k])
            if count:
                area = np.linalg.norm(np.cross(T[these, 1] - T[these, 0], T[these, 2] - T[these, 0]), axis=1)
                self.way[k] = 1.0 if float(area @ np.einsum("ki,ki->k", R[these], n)) > 0.0 else -1.0
            R[these] = self.way[k] * n
        return R

    def put(self, V: np.ndarray, F: np.ndarray, tri: np.ndarray, v: int, X: np.ndarray, R: np.ndarray, least: float
            ) -> bool:
        """Whether the triangles ``tri`` around the point ``v`` are sound with it at ``X``: no angle below ``least``,
        or below what it was."""
        T = V[F[tri]]
        before = _judged(T, R[tri])
        T[F[tri] == v] = X
        return bool((_judged(T, R[tri]) >= np.minimum(before, least) - 1e-9).all())

    # ----------------------------------------------------------------------------------------------------- the edges
    def moved_onto(self, V: np.ndarray, F: np.ndarray) -> np.ndarray:
        """Points on one face that are nearer to another than a third of a cell, moved onto the edge between the two,
        the nearest first. Those of the second row along it find triangles then that would have no height, and stay."""
        on, V = self.lies(V), V.copy()
        R = self.outwards(V, F, on, count=True)
        one, rows = on.sum(axis=1) == 1, []
        for k, face in enumerate(self.faces):
            go = np.flatnonzero(one & ~on[:, k] & (np.abs(face.off(V)) < self.e / 3.0))
            if len(go):
                sets = np.stack([on[go].argmax(axis=1), np.full(len(go), k)], axis=1)
                P, good = self.meet(V[go], sets)
                far = np.linalg.norm(P - V[go], axis=1)
                good = self.is_edge(P, sets, good & (far < 0.5 * self.e) & self.may(P))
                rows += list(zip(far[good].tolist(), go[good].tolist(), P[good], strict=True))
        around, moved = _Around(F, len(V)), set()
        for _, v, X in sorted(rows, key=lambda r: r[:2]):
            if v not in moved and self.put(V, F, around(v), v, X, R, 15.0):
                V[v] = X
                moved.add(v)
        return V

    def over_edges(self, V: np.ndarray, s: np.ndarray, on: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Sides out of ``s`` (k, 2) whose ends lie on no common face, by their numbers, and the place where each
        crosses an edge: of all pairs of one face from either end the one that meets nearest to the side and is joined
        to both ends within the faces. A side that goes by the end of the edge gets the corner there."""
        A, B = on[s[:, 0]], on[s[:, 1]]
        cross = np.flatnonzero(A.any(axis=1) & B.any(axis=1) & ~(A & B).any(axis=1))
        a, b = V[s[cross, 0]], V[s[cross, 1]]
        first, other = _numbers(A[cross]), _numbers(B[cross])
        P, best = np.zeros((len(cross), 3)), np.full(len(cross), np.inf)

        def try_(at: np.ndarray, sets: np.ndarray, start: np.ndarray) -> None:
            X, good = self.meet(start, sets)
            far = np.linalg.norm(X - start, axis=1)
            good &= (far < self.e) & (far < best[at])
            if sets.shape[1] == 2:
                good = self.is_edge(X, sets, good)
            else:
                good[good] = self.zero(X[good])
            good[good] = self._within(0.5 * (a[at] + X)[good], sets[good, 0])
            good[good] = self._within(0.5 * (b[at] + X)[good], sets[good, 1])
            P[at[good]], best[at[good]] = X[good], far[good]
        for third in (False, True):
            left = np.isinf(best)
            for k in range(first.shape[1]):
                for m in range(other.shape[1]):
                    at = np.flatnonzero(left & (first[:, k] >= 0) & (other[:, m] >= 0))
                    sets, off = np.stack([first[at, k], other[at, m]], axis=1), np.zeros((len(at), 2))
                    for q in np.unique(sets):                                   # of each end from the face of the other
                        i, j = sets[:, 1] == q, sets[:, 0] == q
                        off[i, 0], off[j, 1] = (np.abs(self.faces[q].off(e[at[w]])) for e, w in ((a, i), (b, j)))
                    start = a[at] + (off[:, 0] / np.maximum(off.sum(axis=1), 1e-300))[:, None] * (b[at] - a[at])
                    near = off.max(axis=1, initial=0.0) < 2.0 * self.e
                    if not third:
                        try_(at[near], sets[near], start[near])
                        continue
                    for q, f in enumerate(self.faces):
                        beside = near & (sets != q).all(axis=1) & (np.abs(f.off(start)) < self.e)
                        if beside.any():
                            try_(at[beside], np.column_stack([sets[beside], np.full(beside.sum(), q)]), start[beside])
        found = np.isfinite(best)
        return cross[found], P[found]

    def over_corners(self, V: np.ndarray, F: np.ndarray, on: np.ndarray) -> np.ndarray:
        """(nf, 3) the corner of three faces that a triangle with its points on all of them lies over; NaN: none."""
        corner, each = np.full((len(F), 3), np.nan), on[F]
        some = each.any(axis=1)
        over = np.flatnonzero(each.any(axis=2).all(axis=1) & (some.sum(axis=1) == 3) & ~each.all(axis=1).any(axis=1))
        C = V[F[over]].mean(axis=1)
        Q, good = self.meet(C, _numbers(some[over]))
        good &= np.linalg.norm(Q - C, axis=1) < 2.0 * self.e
        good[good] = self.zero(Q[good])
        corner[over[good]] = Q[good]
        return corner

    def split(self, V: np.ndarray, F: np.ndarray) -> tuple[np.ndarray, np.ndarray, bool]:
        """The triangles over edges and corners split there, and whether there were any. A split that would leave the
        surface open is not made."""
        on, tree = self.lies(V), cKDTree(V)
        s = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
        s, back_to = np.unique(s, axis=0, return_inverse=True)
        cross, P = self.over_edges(V, s, on)
        corner = self.over_corners(V, F, on)
        over = ~np.isnan(corner[:, 0])
        good = tree.query(P)[0] > self.near if len(P) else np.zeros(0, bool)           # what is there is not put again
        good &= self.may(P)
        if over.any():
            over[over] = (tree.query(corner[over])[0] > self.near) & self.may(corner[over])
        if not good.any() and not over.any():
            return V, F, False
        W, G = V, F
        for _ in range(6):                                                     # without the splits that leave no height
            number, at = np.full(len(s), -1, np.int64), np.flatnonzero(good)
            at = at[np.sort(_once(P[at], self.near)[0])]
            number[cross[at]] = len(V) + np.arange(len(at))
            cut = number[back_to.reshape(3, -1).T]
            n_cut = (cut >= 0).sum(axis=1)
            gets = over & ((n_cut == 0) | (n_cut == 3))
            if len(at) and gets.any():
                gets[gets] = cKDTree(P[at]).query(corner[gets])[0] > self.near
            gets = _in_one_patch(F, corner, gets, self.near)
            W, G = _split(np.concatenate([V, P[at]]), F, cut, np.where(gets[:, None], corner, np.nan),
                          gets & (n_cut == 0))
            bad = np.unique(G[_shapes(W[G])[0] < 1.0]) - len(V)
            bad = bad[(bad >= 0) & (bad < len(at))]
            if not len(bad):
                break
            good[at[bad]] = False
        # two triangles beside each other may both have got the same corner: one point, and what lay double goes
        first, which = _once(W, self.near)
        G = first[which][G]
        _, which, times = np.unique(np.sort(G, axis=1), axis=0, return_inverse=True, return_counts=True)
        G = G[times[which.reshape(-1)] == 1]
        return (W, G, True) if _closed(G) else (V, F, False)

    # ------------------------------------------------------------------------------------- better triangles beside them
    def moved(self, V: np.ndarray, F: np.ndarray, on: np.ndarray) -> np.ndarray:
        """Points on one or two faces within two sides of an edge moved towards the mean of their neighbours, within
        the face or along the edge, where that makes the smallest angle around them larger."""
        V, around, R = V.copy(), _Around(F, len(V)), self.outwards(V, F, on)
        count = on.sum(axis=1)
        beside = count >= 2
        for _ in range(2):
            beside[F[beside[F].any(axis=1)]] = True
        used = np.zeros(len(on), bool)
        used[F] = True
        for v in np.flatnonzero(beside & used & (count > 0) & (count < 3) & self.may(V)).tolist():
            tri = around(v)
            T, here = V[F[tri]], F[tri] == v
            q = float(_judged(T, R[tri]).min())
            if q > 30.0:
                continue
            ring = np.unique(F[tri])
            ring = ring[(ring != v) & ((count[v] == 1) | (on[ring] >= on[v]).all(axis=1))]
            if not len(ring):
                continue
            to, sets = V[ring].mean(axis=0), np.flatnonzero(on[v])[None]
            for share in (1.0, 0.5, 0.25):
                X, good = self.meet((V[v] + share * (to - V[v]))[None], sets, 3)
                T[here] = X[0]
                if _judged(T, R[tri]).min() > q + 0.1 and good[0]:
                    V[v] = X[0]
                    break
        return V

    def turned(self, V: np.ndarray, F: np.ndarray, on: np.ndarray) -> np.ndarray:
        """Sides turned between two triangles of one face, where that makes the smallest of their angles larger."""
        F = F.copy()
        for _ in range(5):
            least, may = _judged(V[F], self.outwards(V, F, on)), self.may(V)
            s, two = _sides(F)
            go = np.flatnonzero((least[two].min(axis=1) < 20.0) & ((on[s[:, 0]] & on[s[:, 1]]).sum(axis=1) == 1)
                                & may[s].all(axis=1))
            touched, have = np.zeros(len(F), bool), {tuple(q) for q in s.tolist()}
            for k in go[np.argsort(least[two[go]].min(axis=1))].tolist():
                (a, b), (f, g) = s[k].tolist(), two[k].tolist()
                c, d = (int(F[t][(F[t] != a) & (F[t] != b)][0]) for t in (f, g))
                same = on[a] & on[b] & on[c] & on[d]
                if touched[[f, g]].any() or not same.any() or (min(c, d), max(c, d)) in have:
                    continue
                i = int(np.flatnonzero(F[f] == c)[0])
                x, y, face = int(F[f][(i + 1) % 3]), int(F[f][(i + 2) % 3]), int(same.argmax())           # f = c x y
                new = np.array([[c, x, d], [d, y, c]])
                T = V[new]
                n = self.way[face] * self.faces[face].normal(T.mean(axis=1))
                if _judged(T, n).min() > least[[f, g]].min() + 0.1:
                    F[f], F[g] = new
                    touched[[f, g]] = True
                    have.add((min(c, d), max(c, d)))
            if not touched.any():
                break
        return F

    def without_short_sides(self, V: np.ndarray, F: np.ndarray, on: np.ndarray, least: float = 15.0) -> np.ndarray:
        """A point that a triangle with an angle below ``least`` has beside another one goes into it, if all its faces
        go on to there and better triangles are left."""
        R = self.outwards(V, F, on)
        F, alive, angles = F.copy(), np.ones(len(F), bool), _judged(V[F], R)
        around, touched = _Around(F, len(V)), ~self.may(V)
        for f in np.flatnonzero(angles < least)[np.argsort(angles[angles < least])].tolist():
            v3 = F[f]
            size = np.linalg.norm(V[v3] - V[np.roll(v3, -1)], axis=1)
            k = int(size.argmin())
            ends = [int(v3[k]), int(v3[(k + 1) % 3])]
            if size[k] > 0.6 * np.sort(size)[1] or touched[v3].any():
                continue
            for v, w in (ends, ends[::-1]):
                if not on[v].any() or (on[v] & ~on[w]).any():                    # every face of v has to go on to w
                    continue
                tri = around(v)
                P, Q = np.unique(F[tri]), np.unique(F[around(w)])
                if touched[P].any() or touched[Q].any() or len(np.intersect1d(P, Q)) != 4:   # v, w and two beside them
                    continue
                rest = tri[(F[tri] != w).all(axis=1)]
                if self.put(V, F, rest, v, V[w], R, min(least, max(float(angles[f]), 0.0) + 2.0)):
                    alive[np.setdiff1d(tri, rest)] = False
                    F[rest] = np.where(F[rest] == v, w, F[rest])
                    touched[P] = touched[Q] = True
                    break
        return F[alive]


def _once(P: np.ndarray, near: float) -> tuple[np.ndarray, np.ndarray]:
    """The first of every group of equal places (up to a thousandth of ``near``), and the group of each."""
    boxes = np.floor(P / (1e-3 * near) + 0.381966)                              # round numbers are not at their borders
    _, first, which = np.unique(boxes, axis=0, return_index=True, return_inverse=True)
    return first, which.reshape(-1)


def _split(V: np.ndarray, F: np.ndarray, cut: np.ndarray, corner: np.ndarray, over: np.ndarray
           ) -> tuple[np.ndarray, np.ndarray]:
    """Triangles split at the points ``cut`` (nf, 3) of their sides 01, 12, 20 (−1: none). One that is cut on all three,
    or is one of ``over``, gets the corner that it lies over (``corner``, (nf, 3); NaN: there is none)."""
    n_cut = (cut >= 0).sum(axis=1)
    out = [F[(n_cut == 0) & ~over]]
    for f in np.flatnonzero((n_cut > 0) | over):
        v, c = F[f], cut[f]
        if n_cut[f] == 3 and np.isnan(corner[f]).any():
            out.append(np.array([[v[0], c[0], c[2]], [c[0], v[1], c[1]], [c[1], v[2], c[2]], c]))
            continue
        if n_cut[f] in (0, 3):
            V = np.concatenate([V, corner[f][None]])
            ring = [v[0], c[0], v[1], c[1], v[2], c[2]] if n_cut[f] else v.tolist()
            out.append(np.array([[ring[k], ring[(k + 1) % len(ring)], len(V) - 1] for k in range(len(ring))]))
            continue
        k = int(np.flatnonzero(c >= 0)[0]) if n_cut[f] == 1 else (int(np.flatnonzero(c < 0)[0]) + 1) % 3
        v, c = np.roll(v, -k), np.roll(c, -k)
        if n_cut[f] == 1:                                                                    # the side v0 v1
            out.append(np.array([[v[0], c[0], v[2]], [c[0], v[1], v[2]]]))
        else:                                                                             # the sides beside v1
            short = np.linalg.norm(V[v[0]] - V[c[1]]) < np.linalg.norm(V[c[0]] - V[v[2]])
            two = [[v[0], c[0], c[1]], [v[0], c[1], v[2]]] if short else [[v[0], c[0], v[2]], [c[0], c[1], v[2]]]
            out.append(np.array([[c[0], v[1], c[1]], *two]))
    return V, np.concatenate(out)


def _in_one_patch(F: np.ndarray, corner: np.ndarray, gets: np.ndarray, near: float) -> np.ndarray:
    """Without the triangles that would get a corner that others get too which they are not connected with: the surface
    would touch itself there. The largest patch keeps it."""
    at = np.flatnonzero(gets)
    if len(at) < 2:
        return gets
    gets, (_, which) = gets.copy(), _once(corner[at], near)
    for k in np.flatnonzero(np.bincount(which) > 1):
        these = at[which == k]
        beside = np.stack([np.isin(F[these], F[f]).sum(axis=1) for f in these]) >= 2
        piece = connected_components(beside, directed=False)[1]
        gets[these[piece != np.bincount(piece).argmax()]] = False
    return gets


def with_edges(V: np.ndarray, F: np.ndarray, shapes: Sequence[Primitive], phi: Places, e: float
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The closed surface ``V``, ``F`` of cells of the size ``e`` with the edges and corners between the exact faces of
    ``shapes`` (notes of the module), as far as they are on the surface φ = 0 of the shape. Returns which points lie on
    exact faces, too. Points count as on a face within a thousandth of ``e``."""
    faces, V0 = [f for s in shapes for f in exact_faces(s)], np.array(V, float)
    if not faces:
        return V0, F, np.zeros(len(V0), bool)
    work, was = _Work(faces, phi, e), min(float(_shapes(V0[F])[0].min()), 5.0)
    for k in range(6):
        W, G = work.moved_onto(V0, F), F
        for _ in range(4):                       # a side over two edges, or a triangle over a corner, needs two rounds
            W, G, more = work.split(W, G)
            if not more:
                break
        on = work.lies(W)
        for _ in range(3):
            W = work.moved(W, G, on)
            G = work.without_short_sides(W, work.turned(W, G, on), on)
        W = work.moved(W, G, on)
        bad = np.union1d(crossings(W, G), np.flatnonzero(_shapes(W[G])[0] < was - 1e-6))
        if not len(bad):
            return W, G, on.any(axis=1)
        work.left, work.reach = np.concatenate([work.left, W[G[bad]].mean(axis=1)]), (1.5 + 0.5 * k) * e
    return V0, F, work.lies(V0).any(axis=1)
