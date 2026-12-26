"""A thick pipe: closed formulas that tests compare with. ``science/theories/thick_pipe.theory.toml`` says which
assumptions they rest on, and YK5 (``test_ykn_contracts.py``) that they satisfy it."""
from __future__ import annotations

import numpy as np

from toporlogy.core.drawing import Outline, path


def quarter(a=1.0, b=2.0):
    """Drawing of a quarter: sides low (y = 0), outer, side (x = 0), inner."""
    return Outline(path((a, 0.0), {"to": (b, 0.0), "name": "low"}, {"to": (0.0, b), "centre": (0, 0), "name": "outer"},
                        {"to": (0.0, a), "name": "side"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "inner"}))


def lame(a, b, nu):
    """Thick cylinder in plane strain, pressure 1 inside, E = 1: displacement, gradient, stress (xx, yy, xy)."""
    A, B = a * a / (b * b - a * a), a * a * b * b / (b * b - a * a)
    c1, c2 = (1 + nu) * (1 - 2 * nu) * A, (1 + nu) * B

    def u(x):
        return x * (c1 + c2 / (x * x).sum(axis=1))[:, None]

    def g(x):
        r2 = (x * x).sum(axis=1)
        return (c1 + c2 / r2)[:, None, None] * np.eye(2) - 2 * (c2 / r2 ** 2)[:, None, None] * x[:, :, None] * x[:, None, :]

    def s(x):
        r2 = (x * x).sum(axis=-1)
        c, d = (x[..., 0] ** 2 - x[..., 1] ** 2) / r2, x[..., 0] * x[..., 1] / r2
        return np.stack([A - B / r2 * c, A + B / r2 * c, -2 * B / r2 * d], axis=-1)
    return u, g, s


def hot(r, a, b, T, E, nu, al):
    """Radial and hoop stress of a long pipe, T warmer inside than outside in a steady state (Timoshenko and Goodier)."""
    L = np.log(b / a)
    c, k = E * al * T / (2 * (1 - nu) * L), a ** 2 / (b ** 2 - a ** 2)
    return (c * (-np.log(b / r) - k * (1 - b ** 2 / r ** 2) * L), c * (1 - np.log(b / r) - k * (1 + b ** 2 / r ** 2) * L))
