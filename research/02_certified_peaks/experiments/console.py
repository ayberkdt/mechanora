"""P1: the two designs of test BD6 of DY14 (highest first frequency, smallest peak in a band), judged as parts.

    python research/02_certified_peaks/experiments/console.py OUT.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.core.damping import StructuralLoss
from toporlogy.core.domain import Domain
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.pixel_response import PixelLoad, part_peak
from toporlogy.fem.pixel_structure import PixelStructure
from toporlogy.fem.resonance import band_peak
from toporlogy.geometry import largest_component
from toporlogy.optimization.benchmark import binarize

LOSS, TWO = 0.03, 2.0 * math.pi
PAD = {"type": "in_box", "lo": [36, 6], "hi": [40, 10]}
BASE: dict[str, Any] = {
    "domain": {"type": "box", "shape": [40, 16], "keep": [{"type": "box", "lo": [36, 6], "hi": [40, 10]}]},
    "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0},
    "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
    "chain": [{"type": "density_filter", "rmin": 1.8}, {"type": "heaviside_projection", "beta": 4.0}],
    "interpolation": {"type": "two_range_simp"}, "constraints": [{"response": "volume", "upper": 0.5}],
    "optimizer": "mma", "run": {"max_iter": 60}}


def solid(res: Any, d: Domain) -> np.ndarray:
    return np.asarray(largest_component(np.asarray(binarize(res.xphys, d, 0.5)) > 0.5), float)


def designs() -> tuple[np.ndarray, np.ndarray, list[float]]:
    """As in test_bd6_the_highest_frequency_is_not_the_best_design."""
    s = build_setup({**BASE, "physics": {"type": "modal", "n_modes": 4, "added_mass": 64.0, "added_mass_at": PAD},
                     "objective": {"type": "maximize", "response": {"type": "min_eigenvalue_ks", "n_modes": 3}}}).study
    d, high = s.domain, solid(s.run(max_iter=60), s.domain)
    E = s.interp(torch.as_tensor(high)).numpy().ravel()
    carry = Modal(d, s.physics.fixed, nu=0.3)
    carry.point_mass[:] = s.physics.point_mass
    q = structural_model(carry, E, high.ravel())
    f = float(modal_analysis(q, 2).frequency[0])
    F = np.zeros(d.ndof)
    F[2 * int(d.node_number(np.array([40, 8]))) + 1] = 1.0
    limit = 4.0 * float(Modal(d, s.physics.fixed, nu=0.3).static(E, F[q.free]) @ F[q.free])
    tip, band = {"type": "point", "at": ["max", "mid"]}, [0.7 * f, 1.4 * f]
    quiet = build_setup({**BASE, "physics": "elasticity",
                         "load_cases": [{"loads": [{"type": "force", "where": tip, "force": [0.0, 1.0]}]}],
                         "objective": {"type": "band_peak", "band": band, "where": tip, "direction": "y", "base": "y",
                                       "kind": "acceleration", "loss_factor": LOSS, "added_mass": 64.0,
                                       "added_mass_at": PAD},
                         "constraints": [{"response": "volume", "upper": 0.5},
                                         {"response": "compliance", "upper": limit}]}).study
    return high, solid(quiet.run(max_iter=60), d), band


def judged(x: np.ndarray, band: list[float]) -> dict[str, Any]:
    lo, hi = (TWO * v for v in band)
    out: dict[str, Any] = {"volume": float(x.mean()), "design": ["".join("#" if v else "." for v in r) for r in x]}
    for k in (1, 2):
        big = np.kron(x.reshape(40, 16), np.ones((k, k)))
        rho = big.copy()
        rho[36 * k:, 6 * k:10 * k] = 5.0
        d = Domain(big.shape, 1.0 / k, frac=(big > 0) * 1.0)
        y = np.asarray(d.node_coords())
        end = np.flatnonzero((y[:, 0] == 40) & (y[:, 1] >= 6) & (y[:, 1] <= 10))
        see = np.zeros(d.ndof)
        see[2 * end + 1] = np.where((y[end, 1] == 6) | (y[end, 1] == 10), 0.5, 1.0) / (4 * k)
        act = d.active_elements
        m = Modal(d, d.dofs(d.nodes_where(lambda X: X[:, 0] == 0)), nu=0.3)
        r = FrequencyResponse(structural_model(m, np.ones(len(act)), rho.ravel()[act]), StructuralLoss(LOSS))
        t = band_peak(r, None, see, lo, hi, "acceleration", base=[0.0, 1.0], rtol=1e-3)
        t0 = time.time()
        p = PixelStructure(big, rho, D_plane_stress(0.3), (40.0, 16.0), [(0, 0)])
        load = PixelLoad.patch(d, big > 0, end, [0.0, 1.0])
        try:
            f = p.frequencies(2)
            q = part_peak(p, PixelLoad(base=[0.0, 1.0]), lo, hi, loss=LOSS, kind="acceleration", place=load)
            part = {"first frequency": [float(f[0][0]) / TWO, float(f[1][0]) / TWO], "largest": [q.lower, q.upper],
                    "solutions": len(q.points), "seconds": round(time.time() - t0, 1)}
        except ValueError as e:
            part = {"refused": str(e)}
        out[f"{k * k} per element"] = {"mesh": {"first frequency": float(np.sqrt(r.modes(1).lam[0])) / TWO,
                                                "largest": t.value}, "part": part}
    return out


if __name__ == "__main__":
    high, quiet, band = designs()
    rec = {"band_hz": band, "highest frequency": judged(high, band), "smallest peak": judged(quiet, band)}
    Path(sys.argv[1]).write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(rec, indent=1))
