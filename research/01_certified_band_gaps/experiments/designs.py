"""E4: does it matter for a design at which phases, and with which waves, its band gap is measured?

The same problem from the same starts, once with the phases on the edges of the irreducible zone of the square lattice,
once with critical phases, once with critical phases and bounds of the medium. No symmetry is imposed. Each finished 0/1
design is then judged by the same judge: the gap of its medium for all phases, proven.

    python research/01_certified_band_gaps/experiments/designs.py OUT.json BANDS SEEDS [VARIANTS]
    e.g.  … out.json 2,3 1,2,3
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import gaussian_filter

from toporlogy.configuration.build import build_setup
from toporlogy.core.domain import Domain
from toporlogy.fem.bloch import PeriodicCell
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.pixel_medium import PixelMedium
from toporlogy.optimization.band_gap import CriticalPhases, edges

SOFT, LIGHT, NU = 0.02, 0.154, 0.34                                # modulus and density of the soft solid, 1 for the other
VARIANTS: dict[str, dict[str, Any]] = {"edges": {"phases": "edges", "per": 4}, "critical": {"phases": "critical"},
                                       "critical, bounds": {"phases": "critical", "bounds": True}}


def study(n: int, M: int, iterations: int, how: dict[str, Any]) -> dict[str, Any]:
    return {"material": {"E0": 1.0, "nu": NU, "rho": 1.0}, "domain": {"type": "box", "shape": [M, M], "h": 1.0 / M},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"},
                                       "force": [1, 0]}]}],
            "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": SOFT},
            "chain": [{"type": "density_filter", "rmin": 1.6, "periodic": True},
                      {"type": "heaviside_projection", "beta": 1.0}],
            "objective": {"type": "maximize",
                          "response": {"type": "band_gap", "band": n, "density_ratio": LIGHT, **how}},
            "constraints": [{"response": "volume", "upper": 0.8}], "optimizer": "mma",
            "schedule": {"type": "beta_continuation", "beta_max": 32, "every": 15},
            "run": {"max_iter": iterations}}


def start(M: int, seed: int) -> np.ndarray:
    """A smooth random field without any symmetry."""
    g = gaussian_filter(np.random.default_rng(seed).standard_normal((M, M)), 1.8, mode="wrap")
    return np.asarray(np.clip(0.45 + 0.25 * (g - g.mean()) / g.std(), 0.05, 0.95))


def fields(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return SOFT + (1.0 - SOFT) * x, LIGHT + (1.0 - LIGHT) * x


def at_phases(c: PeriodicCell, P: np.ndarray, n: int) -> float:
    W = np.stack([c.bands(p, n + 1).omega[n - 1:n + 1] for p in P])
    low, high = W[:, 0].max(), W[:, 1].min()
    return float(2.0 * (high - low) / (high + low))


def run(n: int, seed: int, name: str, M: int = 16, iterations: int = 60) -> dict[str, Any]:
    t = time.time()
    s = build_setup(study(n, M, iterations, VARIANTS[name])).study
    res = s.run(x0=start(M, seed).ravel(), max_iter=iterations)
    took, t = time.time() - t, time.time()
    x = (np.asarray(res.xphys).reshape(M, M) > 0.5).astype(float)
    E, rho = fields(x)
    cell = PeriodicCell.from_grid(Domain((M, M), 1.0 / M), E.ravel(), rho.ravel(), NU)
    out: dict[str, Any] = {"band": n, "seed": seed, "variant": name, "seconds of the design": round(took, 1),
                           "volume": float(x.mean()), "design": ["".join("#" if v else "." for v in r) for r in x],
                           "value at the end": -float(res.history["f0"][-1]),
                           "gap on the edges, mesh": at_phases(cell, edges(2, 4), n),
                           "gap at critical phases, mesh": at_phases(cell, CriticalPhases(2, n, 12, 6)(cell), n)}
    try:
        g = PixelMedium(E, rho, D_plane_stress(NU)).gap(n, 0.01)
        out |= {"gap of the medium": list(g.width), "mesh": list(g.mesh), "solves of the proof": g.solves,
                "at": [(v / np.pi).round(4).tolist() for v in (g.at_bottom, g.at_top)]}
    except RuntimeError as e:
        out["gap of the medium"] = str(e)
    out["seconds of the proof"] = round(time.time() - t, 1)
    return out


def main() -> None:
    path, bands, seeds = Path(sys.argv[1]), *([int(v) for v in a.split(",")] for a in sys.argv[2:4])
    names = sys.argv[4].split("+") if len(sys.argv) > 4 else list(VARIANTS)
    done = json.loads(path.read_text()) if path.exists() else []
    known = {(d["band"], d["seed"], d["variant"]) for d in done}
    for n in bands:
        for seed in seeds:
            for name in names:
                if (n, seed, name) in known:
                    continue
                r = run(n, seed, name)
                done.append(r)
                path.write_text(json.dumps(done, indent=1) + "\n")
                print(n, seed, name, {k: v for k, v in r.items() if k not in ("design", "band", "seed", "variant")},
                      flush=True)


if __name__ == "__main__":
    main()
