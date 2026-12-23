"""P18: how wrong is one isotropic E(rho) for the eleven lattices of the repository, and when do struts buckle before
they yield?

Isolated prototype. (a) From the repository's table of cubic constants: the modulus along any direction divided by the
isotropic (Hill) average that the design uses today; the extremes of a cubic material lie along <100> and <111>. The
same for shear. The library refuses a lattice whose Zener ratio leaves 0.75 ... 1.35 anywhere in the table (10 of 11)
unless the user accepts the error with "anisotropic: true"; this prototype measures the size of that error.
(b) Local exponent d ln E / d ln rho between the two lowest densities of the table (about 1: stretching, about 2:
  bending).
(c) Hand estimate for struts of radius r and length l: Euler stress k pi^2 E r^2 / (4 l^2) against the yield stress; k
  = 1 pinned, k = 4 clamped. Simple cubic: rho = 3 pi (r/l)^2; octet: rho = 6 sqrt(2) pi (r/l)^2. Nodes, imperfections
  and bending are neglected, so (c) says where buckling MAY govern, not the strength.

Usage: python p18_lattice_directionality.py [--json results/p18.json]
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from toporlogy.core.lattice import LATTICE_TABLE, LatticeLaw, cubic_moduli


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    rows: list[dict[str, Any]] = []
    print(f"{'lattice':18s} {'rho':>5s} {'A':>6s} {'E100/E':>7s} {'E111/E':>7s} {'Gmin/G':>7s} {'Gmax/G':>7s}")
    for name, table in LATTICE_TABLE.items():
        for rho in (0.1, 0.15, 0.2, 0.3, 0.5):
            if rho not in table:
                continue
            C11, C12, C44 = table[rho]
            m = {k: float(v) for k, v in cubic_moduli(C11, C12, C44).items()}
            E111 = 9 * m["K"] * C44 / (3 * m["K"] + C44)
            g = sorted((C44, (C11 - C12) / 2))
            rows.append(
                {
                    "lattice": name,
                    "density": rho,
                    "zener": m["A"],
                    "E100_over_E": m["E100"] / m["E"],
                    "E111_over_E": E111 / m["E"],
                    "Gmin_over_G": g[0] / m["G"],
                    "Gmax_over_G": g[1] / m["G"],
                }
            )
            r = rows[-1]
            print(
                f"{name:18s} {rho:5.2f} {r['zener']:6.2f} {r['E100_over_E']:7.2f} {r['E111_over_E']:7.2f} "
                f"{r['Gmin_over_G']:7.2f} {r['Gmax_over_G']:7.2f}"
            )
    exponent = {}
    for name, table in LATTICE_TABLE.items():
        r = sorted(table)[:2]
        law = LatticeLaw.fit(name)
        E = [float(cubic_moduli(*table[v])["E"]) for v in r]
        exponent[name] = {
            "between": r,
            "exponent": math.log(E[1] / E[0]) / math.log(r[1] / r[0]),
            "largest_fit_error": law.error,
        }
    print("\nlocal exponent:", {k: round(v["exponent"], 2) for k, v in exponent.items()})
    worst = {}
    for rho in (0.2, 0.3, 0.5):
        v = [
            (max(abs(r["E100_over_E"] - 1), abs(r["E111_over_E"] - 1)), r["lattice"])
            for r in rows
            if r["density"] == rho
        ]
        worst[rho] = {
            "largest": max(v),
            "smallest": min(v),
            "above_20_percent": sorted(n for e, n in v if e > 0.2),
            "count": len(v),
        }
        print(rho, worst[rho])
    buckling = []
    for material, ratio in (
        ("Ti-6Al-4V (880 MPa / 113.8 GPa)", 880 / 113800),
        ("Al 7075-T6 (503 MPa / 71.7 GPa)", 503 / 71700),
        ("polymer (50 MPa / 2 GPa)", 0.025),
    ):
        for lattice, c in (("simple_cubic", 3 * math.pi), ("octet", 6 * math.sqrt(2) * math.pi)):
            lim = {f"k={k}": 4 * c * ratio / (k * math.pi**2) for k in (1, 4)}
            buckling.append(
                {
                    "material": material,
                    "yield_strain": ratio,
                    "lattice": lattice,
                    "density_below_which_euler_governs": lim,
                }
            )
            print(
                f"{material:34s} {lattice:13s} Euler governs below rho = {lim['k=1']:.3f} (pinned), "
                f"{lim['k=4']:.3f} (clamped)"
            )
    if a.json:
        Path(a.json).write_text(
            json.dumps(
                {
                    "directionality": rows,
                    "exponent": exponent,
                    "worst": {str(k): v for k, v in worst.items()},
                    "euler_estimate": buckling,
                },
                indent=1,
                default=float,
            ),
            encoding="utf-8",
        )
    assert np.isfinite([r["zener"] for r in rows]).all()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
