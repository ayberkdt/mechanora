"""Features that repeat: rows, grids and circles of equal ones.

    for p in patterns(find_features(part)): print(p)       # circle of 6 blind holes, radius 40 mm, 60 deg apart

Features are equal when their kind and all their sizes are, to a millionth of the part. Of equal ones that point the
same way and open at the same level, a circle is looked for first (about the axis of another feature, then about their
own middle, then about the centres that three of them give), and a grid or rows of the rest. Four holes in a square are
both a circle and a grid; they are called a circle only when something else stands in the middle, and ``also`` says so.

Two equal features are no pattern, and three make a circle only when they are evenly spread over all of it: any three
points lie on some circle."""
from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from toporlogy.cad.features import PartFeatures
from toporlogy.cad.sheets import _frame

__all__ = ["FeaturePattern", "patterns"]
Point = tuple[float, float, float]


@dataclass(frozen=True)
class FeaturePattern:
    """``members``: numbers of the features. A circle has ``centre``, ``axis``, ``radius`` and ``angle`` from one to the
    next, and is ``whole`` when it closes. Rows and grids have ``ways`` with their ``pitches`` and ``counts``, and
    start at ``centre``. ``also``: another way to see the same members."""

    kind: str
    of: str
    members: tuple[int, ...]
    centre: Point
    axis: Point
    radius: float | None = None
    angle: float | None = None
    whole: bool | None = None
    ways: tuple[Point, ...] = ()
    pitches: tuple[float, ...] = ()
    counts: tuple[int, ...] = ()
    also: str | None = None

    def __str__(self) -> str:
        n = len(self.members)
        if self.kind == "circle":
            return (f"{'circle' if self.whole else 'arc'} of {n} {self.of}s, radius {self.radius:.6g} mm, "
                    f"{math.degrees(self.angle or 0.0):.5g} deg apart")
        if self.kind == "grid":
            return (f"grid of {self.counts[0]} x {self.counts[1]} {self.of}s, {self.pitches[0]:.6g} and "
                    f"{self.pitches[1]:.6g} mm apart")
        return f"row of {n} {self.of}s, {self.pitches[0]:.6g} mm apart"


def patterns(found: PartFeatures) -> tuple[FeaturePattern, ...]:
    """Rows, grids and circles among the features of a part."""
    size = found.surfaces.size
    tol = 1e-6 * size
    out: list[FeaturePattern] = []
    for ids in _equal(found, tol):
        a = np.asarray(found.items[ids[0]].way)
        x, y = _frame(a)
        P3 = np.array([found.items[i].place for i in ids])
        P = np.stack([P3 @ x, P3 @ y], axis=1)
        level = float(P3[0] @ a)

        def lift(p: np.ndarray, x: np.ndarray = x, y: np.ndarray = y, a: np.ndarray = a, z: float = level) -> Point:
            q = p[0] * x + p[1] * y + z * a
            return float(q[0]), float(q[1]), float(q[2])
        left = list(range(len(ids)))
        middles = [np.array([np.asarray(f.place) @ x, np.asarray(f.place) @ y]) for i, f in enumerate(found.items)
                   if i not in ids and f.part_of is None and np.linalg.norm(np.cross(np.asarray(f.way), a)) < 1e-6
                   and "diameter" in f.measures]
        what = found.items[ids[0]].kind
        while len(left) >= 3:
            got = _circle(P, left, middles, tol)
            grid = _grid(P, left, tol)
            if got is None and grid is None:
                break
            square = got is not None and grid is not None and len(got[0]) == 4 and len(grid[0]) == 4
            if got is not None and not (square and not got[4]) and (grid is None or len(got[0]) >= len(grid[0])):
                k, c, r, step, _, whole = got
                order = sorted(k, key=lambda i: math.atan2(P[i, 1] - c[1], P[i, 0] - c[0]))
                out.append(FeaturePattern("circle", what, tuple(ids[i] for i in order), lift(c), lift_way(a), r, step,
                                          whole, also="a grid of 2 x 2" if square else None))
            else:
                assert grid is not None
                k, start, ways, pitches, counts = grid
                kind = "grid" if len(ways) == 2 else "row"
                out.append(FeaturePattern(kind, what, tuple(ids[i] for i in k), lift(start), lift_way(a), ways=tuple(
                    lift_way(w[0] * x + w[1] * y) for w in ways), pitches=pitches, counts=counts,
                    also="a circle of 4" if square else None))
            left = [i for i in left if i not in k]
    return tuple(out)


def lift_way(v: np.ndarray) -> Point:
    return float(v[0]), float(v[1]), float(v[2])


def _equal(found: PartFeatures, tol: float) -> list[list[int]]:
    """Groups of equal features that point the same way from one level."""
    groups: list[list[int]] = []
    for i, f in enumerate(found.items):
        if f.kind in ("fillet", "round", "chamfer", "cavity", "hollow section", "flange", "ring groove", "recess") or \
                f.part_of is not None or not any(f.way):
            continue
        for g in groups:
            h = found.items[g[0]]
            if f.kind != h.kind or f.measures.keys() != h.measures.keys() or f.through is not h.through:
                continue
            c = float(np.dot(f.way, h.way))
            level = float(np.dot(np.subtract(f.place, h.place), h.way))
            if (c if not f.through else abs(c)) > 1 - 1e-9 and abs(level) < tol and all(
                    abs(f.measures[k] - h.measures[k]) < (1e-6 if k.endswith("angle") else tol * (
                        found.surfaces.size if k == "area" else 1.0)) for k in f.measures):
                g.append(i)
                break
        else:
            groups.append([i])
    return [g for g in groups if len(g) >= 3]


def _circle(P: np.ndarray, left: Sequence[int], middles: Sequence[np.ndarray], tol: float
            ) -> tuple[list[int], np.ndarray, float, float, bool, bool] | None:
    """The largest set of points evenly spaced on a circle: members, centre, radius, step, whether something stands in
    its middle, whether it closes."""
    ids = np.array(left)
    tries = [(c, True) for c in middles] + [(P[ids].mean(axis=0), False)]
    if len(ids) <= 24:
        for t in itertools.combinations(ids, 3):
            c = _through(P[list(t)])
            if c is not None:
                tries.append((c, False))
    best = None
    for c, centred in tries:
        d = np.linalg.norm(P[ids] - c, axis=1)
        for r in np.unique(np.round(d / tol) * tol):
            if r <= 10 * tol:
                continue
            on = ids[np.abs(d - r) < 2 * tol]
            if len(on) < 3:
                continue
            r = float(np.linalg.norm(P[on] - c, axis=1).mean())
            angle = np.sort(np.arctan2(P[on, 1] - c[1], P[on, 0] - c[0]) % (2 * math.pi))
            gaps = np.diff(np.append(angle, angle[0] + 2 * math.pi))
            slack = 4 * tol / r
            whole = float(np.ptp(gaps)) < slack
            step = 2 * math.pi / len(on)
            if not whole:
                # an arc: equal steps with one larger gap, about something that stands in its middle
                small = np.sort(gaps)[:-1]
                if not centred or float(np.ptp(small)) > slack:
                    continue
                step = float(small.mean())
            if not centred and not (whole and len(on) == len(ids)) and len(on) < 5:
                continue
            key = (len(on), whole, centred)
            if best is None or key > (len(best[0]), best[5], best[4]):
                best = ([int(i) for i in on], np.asarray(c), r, step, centred, whole)
    return best


def _through(Q: np.ndarray) -> np.ndarray | None:
    A = 2 * (Q[1:] - Q[0])
    if abs(float(np.linalg.det(A))) <= 1e-9 * float((A * A).sum()):
        return None
    return np.asarray(np.linalg.solve(A, (Q[1:] ** 2).sum(axis=1) - float((Q[0] ** 2).sum())))


def _grid(P: np.ndarray, left: Sequence[int], tol: float
          ) -> tuple[list[int], np.ndarray, list[np.ndarray], tuple[float, ...], tuple[int, ...]] | None:
    """The largest full grid, or else row, with one pitch in each direction."""
    ids = list(left)
    at = {tuple(np.round(P[i] / (4 * tol)).astype(int).tolist()): i for i in ids}

    def there(p: np.ndarray) -> int | None:
        q = p / (4 * tol)
        for dx in (0, -1, 1):
            for dy in (0, -1, 1):
                i = at.get((round(float(q[0])) + dx, round(float(q[1])) + dy))
                if i is not None and np.linalg.norm(P[i] - p) < 4 * tol:
                    return i
        return None

    def run(p: np.ndarray, v: np.ndarray) -> int:
        n = 1
        while there(p + n * v) is not None:
            n += 1
        return n
    steps: list[np.ndarray] = []
    for i, j in itertools.permutations(ids[:40], 2):
        v = P[j] - P[i]
        if v[0] < -tol or abs(v[0]) <= tol and v[1] < 0:
            continue
        if not any(np.linalg.norm(v - w) < 4 * tol for w in steps):
            steps.append(v)
    steps.sort(key=lambda v: (round(float(np.linalg.norm(v)) / tol) * tol, -round(float(v[0]) / tol)))
    best: tuple[list[int], np.ndarray, list[np.ndarray], tuple[float, ...], tuple[int, ...]] | None = None
    value = 0
    for i in ids:
        for a, v in enumerate(steps[:12]):
            if there(P[i] - v) is not None:
                continue
            n = run(P[i], v)
            if n >= 3 and n > value:
                k = [there(P[i] + s * v) for s in range(n)]
                best, value = ([x for x in k if x is not None], P[i], [v], (float(np.linalg.norm(v)),), (n,)), n
            if n < 2:
                continue
            for w in steps[a + 1:12]:
                # the smallest cell of a lattice is not sharper than 60 degrees
                c = abs(float(v @ w)) / float(np.linalg.norm(v) * np.linalg.norm(w))
                if c > 0.5 + 1e-9 or there(P[i] - w) is not None:
                    continue
                m = 1
                while run(P[i] + m * w, v) >= n:
                    m += 1
                if m >= 2 and n * m > value:
                    k = [there(P[i] + s * v + t * w) for t in range(m) for s in range(n)]
                    best, value = ([x for x in k if x is not None], P[i], [v, w], (
                        float(np.linalg.norm(v)), float(np.linalg.norm(w))), (n, m)), n * m
    return best
