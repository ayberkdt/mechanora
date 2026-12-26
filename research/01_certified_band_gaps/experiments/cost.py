"""E1: eigenvalue problems that a proof for all phases takes, for four tests of a box of phases on the same pencil.

    python research/01_certified_band_gaps/experiments/cost.py OUT.json [TOLERANCES]      e.g.  … out.json 0.04,0.02
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.fem.bloch import PeriodicCell
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.pixel_medium import PixelMedium, _conforming_element
from toporlogy.solvers.phase_cover import PhaseFamily, cover_phases

BAND, MOST = 3, 60000


def inclusion(M: int = 8) -> PixelMedium:
    c = (np.arange(M) + 0.5) / M
    on = np.maximum(np.abs(c[:, None] - 0.5), np.abs(c[None, :] - 0.5)) < 0.3
    return PixelMedium(np.where(on, 50.0, 1.0), np.where(on, 7.0, 1.0), D_plane_stress(0.3))


def evenly(m: PixelMedium) -> PixelMedium:
    """The same medium with the phase spread evenly."""
    n = m.E.shape[0]
    i = np.stack([a.ravel() for a in np.meshgrid(np.arange(n), np.arange(n), indexing="ij")], 1)
    e = np.array(list(itertools.product((0, 1), repeat=2)))
    m._corner = np.moveaxis((i[:, None] + e) / n, 2, 0).reshape(2, n * n, 2, 2)
    return m


def by_slope(F: PhaseFamily, tol: float) -> dict[str, Any]:
    """Only the largest slope is known: ω(φ⁰ + δ) differs from ω(φ⁰) by at most c for |δ_j| ≤ 1, c the constant of first
    order (for an evenly spread phase the largest wave speed of the materials times √2)."""
    w = [F.lowest(np.pi * np.array(c, float), BAND + 1, 3.0, tol=1e-5) for c in itertools.product((0, 1), repeat=2)]
    low, high = max(math.sqrt(max(v.lam[BAND - 1], 0.0)) for v in w), min(math.sqrt(v.lam[BAND]) for v in w)
    middle = 0.5 * (low + high)
    c = F.constants(middle, middle ** 2)[0]
    done = len(w)
    boxes = [(np.pi / 4 * np.array([2 * i + 1, 2 * j + 1]), np.pi / 4) for i in range(2) for j in range(-2, 2)]
    while boxes:
        left = []
        for p, h in boxes:
            v = np.sqrt(np.maximum(F.lowest(p, BAND + 1, middle, tol=1e-5).lam, 0.0))
            done += 1
            low, high = max(low, float(v[BAND - 1])), min(high, float(v[BAND]))
            if v[BAND - 1] + c * h >= low * (1 + tol) or v[BAND] - c * h <= high * (1 - tol):
                left += [(p + 0.5 * h * np.array(s), 0.5 * h) for s in itertools.product((-1, 1), repeat=2)]
        if done + len(left) > MOST:
            return {"solves": None, "more than": done, "open": len(left), "slope": c}
        boxes = left
    return {"solves": done, "slope": c}


def of_dy20(m: PixelMedium, tol: float) -> dict[str, Any]:
    """The test of ``PeriodicCell.gap`` on the same elements."""
    n = np.array(m.E.shape) * 2
    K, M, nodes = _conforming_element(m.laws[0], m.sides, 2)
    grid = np.stack(np.meshgrid(*[np.arange(v + 1) for v in n], indexing="ij"), -1).reshape(-1, 2)
    i = np.stack([a.ravel() for a in np.meshgrid(*map(np.arange, m.E.shape), indexing="ij")], 1)
    at = i[:, None] * 2 + np.rint(2 * nodes + 1).astype(int)
    cells = np.ravel_multi_index(tuple(np.moveaxis(at, 2, 0)), tuple(n + 1))
    c = PeriodicCell(grid / n, np.eye(2), cells, K[None], M[None], 2, np.zeros(len(cells), int), m.E.ravel(),
                     m.rho.ravel())
    try:
        return {"solves": c.gap(BAND, tol, most=MOST).solves}
    except RuntimeError as e:
        return {"solves": None, "why": str(e)}


def present(m: PixelMedium, tol: float) -> dict[str, Any]:
    F = m.conforming()
    a, b = (cover_phases(F, BAND, up, 2 * tol, most=MOST) for up in (False, True))
    return {"solves": a.solves + b.solves, "below": a.solves, "above": b.solves,
            "interval": [math.sqrt(a.value), math.sqrt(b.value)]}


def main() -> None:
    path = Path(sys.argv[1])
    tols = [float(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [0.04, 0.02, 0.01, 0.005]
    even, slow, out = evenly(inclusion()), inclusion(), json.loads(path.read_text()) if path.exists() else []
    for tol in tols:
        for name, f in (("present, phase where waves are slow", lambda t: present(slow, t)),
                        ("present, phase spread evenly", lambda t: present(even, t)),
                        ("DY20, constants of second order", lambda t: of_dy20(slow, t)),
                        ("slope only", lambda t: by_slope(even.conforming(), t))):
            if any(r["tol"] == tol and r["test"] == name for r in out):
                continue
            t = time.time()
            r = {"tol": tol, "test": name, **f(tol)}
            out.append({**r, "seconds": round(time.time() - t, 1)})
            path.write_text(json.dumps(out, indent=1) + "\n")
            print(out[-1], flush=True)


if __name__ == "__main__":
    main()
