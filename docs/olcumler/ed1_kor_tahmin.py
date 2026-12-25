"""Blind prediction for the free aluminium plate of data set ED1 (Castro, TU Delft, 10.5281/zenodo.7758683): 260 × 246
× 1.5 mm, E = 70 GPa, ν = 0.33, ρ = 2700 kg/m³ as the record states them. The measured data were not seen: zenodo.org
cannot be reached from the workspace. Without the mass of the accelerometer.

    PYTHONPATH=src OMP_NUM_THREADS=1 python docs/olcumler/ed1_kor_tahmin.py"""
from __future__ import annotations

import numpy as np

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.shell import flat_rectangle


def frequencies(n: int, k: int = 18) -> np.ndarray:
    section = LaminateSection.isotropic(70e9, 0.33, 1.5e-3, rho=2700.0)
    shell = LaminatedShell(flat_rectangle(0.260, 0.246, n, n), section)
    r = modal_analysis(structural_model(shell), k)
    assert np.abs(r.eigenvalue[:6]).max() <= 1e-6 * r.eigenvalue[6]
    return np.asarray(r.frequency[6:k])


if __name__ == "__main__":
    f = [frequencies(n) for n in (16, 32, 64)]
    order = np.log2(np.abs((f[0] - f[1]) / (f[1] - f[2])))
    limit = f[2] + (f[2] - f[1]) / 3.0
    print("mode   16 x 16   32 x 32   64 x 64   order   extrapolated (Hz)")
    for i in range(len(limit)):
        print(f"{i + 1:4d} {f[0][i]:9.2f} {f[1][i]:9.2f} {f[2][i]:9.2f} {order[i]:7.2f} {limit[i]:9.2f}")
