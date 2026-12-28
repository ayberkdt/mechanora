"""Vortex and doublet lattice of another team (PanelAero, DLR, BSD-3), for tests that are skipped without the package."""
from __future__ import annotations

import numpy as np


def grid(s) -> dict:
    """Our panels in its words."""
    n = len(s)
    zero = np.zeros(n)
    P1, P3 = np.column_stack([s.x1 + 0.25 * s.c1, s.y1, zero]), np.column_stack([s.x2 + 0.25 * s.c2, s.y2, zero])
    return {"n": n, "A": s.area, "l": s.chord, "N": np.tile([0.0, 0.0, 1.0], (n, 1)), "offset_P1": P1, "offset_P3": P3,
            "offset_l": s.points(0.25), "offset_j": s.points(0.75), "offset_k": s.points(0.5)}


def steady(g: dict, M: float) -> np.ndarray:
    """Pressures for an upward normalwash of 1 at each panel."""
    from panelaero import VLM
    return -VLM.calc_Qjj(g, M)[0]


def swinging(g: dict, M: float, k: float) -> np.ndarray:
    """The same at omega/U = k, with its quartic integration."""
    from panelaero import DLM
    return -DLM.calc_Qjj(g, M, k, method="quartic")
