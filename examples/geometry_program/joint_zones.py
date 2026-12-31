"""How far a wall does not bend at a joint, by plane elasticity (record GP_G6b, MS10).

    python examples/geometry_program/joint_zones.py OUT.json

Two or three legs of walls meet at a right angle, a pure moment goes through. The turn between the ends is smaller than
that of legs that bend up to the crossing of their middles, 12 (1 - nu^2) M/E sum(length/t^3): the missing length is the
zone. A corner gives the sum of both legs, a T joint two answers for its two unknown zones."""
from __future__ import annotations

import json
import sys
from math import pi
from typing import Any

import numpy as np

from toporlogy.core.drawing import Outline, Side
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline

NU = 0.3
EP = 1.0 / (1 - NU ** 2)
LONG = 14.0


def turns(points: list[Any], corners: list[Any], ends: dict[str, tuple[int, float]], cases: dict[str, dict[str, float]], t: float) -> dict[tuple[str, str], float]:
    sides, at = [], points[0]
    for q in [*points[1:], points[0]]:
        if isinstance(q[0], str):
            sides.append(Side(at, q[1], "", q[2], q[3]))
            at = q[1]
        else:
            sides.append(Side(at, q))
            at = q
    C = np.array(corners).reshape(-1, 2)

    def size(X: np.ndarray) -> np.ndarray:
        away = np.linalg.norm(X[:, None] - C[None], axis=-1).min(axis=1) if len(C) else np.full(len(X), np.inf)
        return np.minimum(0.2 * t, 0.01 * t + 0.25 * away)
    m = mesh_outline(Outline(sides), size, "T6", layers=3)
    b = m.boundary_facets()
    mid = m.points[m.facet_nodes(b)].mean(axis=1)
    e = ElasticModel(m, Elastic(E=1.0, nu=NU), plane="strain")
    for n, (axis, where) in ends.items():
        e.remote(n, b[np.abs(mid[:, axis] - where) < 1e-9], rigid=False)
    e.fix_remote(next(iter(ends)))
    for c, load in cases.items():
        for n, moment in load.items():
            e.load_remote(n, None, moment, case=c)
    s = e.solve()
    return {(n, c): float(np.asarray(s.remote(n, case=c)).ravel()[-1]) for n in ends for c in cases}


def corner(t1: float, t2: float, r: float) -> float:
    """Σ zone/t³ of the two legs."""
    x, y = t2 / 2 + LONG * max(t1, 1.0), t1 / 2 + LONG * max(t2, 1.0)
    inner = [(t2, t1)] if r == 0 else [(t2 + r, t1), ("a", (t2, t1 + r), (t2 + r, t1 + r), -pi / 2)]
    got = turns([(0, 0), (x, 0), (x, t1), *inner, (t2, y), (0, y)], [] if r else [(t2, t1)], {"A": (0, x), "B": (1, y)}, {"m": {"B": 1.0}}, min(t1, t2))
    return (x - t2 / 2) / t1 ** 3 + (y - t1 / 2) / t2 ** 3 - abs(got["B", "m"]) * EP / 12


def tee(w: float, f: float, r: float) -> tuple[float, float]:
    """The zones of a web w and, on each side, of the plate f that it stands on."""
    x, up, out = w / 2, f / 2 + LONG * max(1.0, w), LONG * max(1.0, f) + w / 2
    if r == 0:
        P: list[Any] = [(-out, 0), (out, 0), (out, f), (x, f), (x, up), (-x, up), (-x, f), (-out, f)]
    else:
        P = [(-out, 0), (out, 0), (out, f), (x + r, f), ("a", (x, f + r), (x + r, f + r), -pi / 2), (x, up), (-x, up), (-x, f + r), ("a", (-x - r, f), (-x - r, f + r), -pi / 2), (-out, f)]
    got = turns(P, [] if r else [(x, f), (-x, f)], {"L": (0, -out), "R": (0, out), "W": (1, up)}, {"A": {"W": 1.0, "R": -0.5}, "B": {"R": 1.0}}, min(w, f))
    a = (up - f / 2) / w ** 3 + 0.5 * out / f ** 3 - abs(got["W", "A"] - 0.5 * got["R", "A"]) * EP / 12
    b = 2 * out / f ** 3 - abs(got["R", "B"]) * EP / 12
    return (a - 0.25 * b) * w ** 3, 0.5 * b * f ** 3


if __name__ == "__main__":
    ratios = ((1, 1, 0), (1, 2, 0), (1, 1, 0.5), (1, 1, 1), (1, 1, 2), (1, 1, 3), (1, 2, 1), (1, 2, 2), (1, 2, 3))
    joints = ((1, 1, 0), (1, 2, 0), (2, 1, 0), (1, 4, 0), (4, 1, 0), (1, 1, 1), (1, 1, 2), (1, 1, 3), (1, 2, 1), (1, 2, 2), (1, 2, 3), (2, 1, 1), (2, 1, 2))
    out = {"corners": [[*q, corner(*q)] for q in ratios], "tees": [[*q, *tee(*q)] for q in joints], "note": "corners: t1, t2, radius, sum of zone/t^3; tees: web, plate, radius, zone of the web, zone of the plate on each side"}
    with open(sys.argv[1], "w", encoding="utf-8") as g:
        json.dump(out, g, indent=1)
