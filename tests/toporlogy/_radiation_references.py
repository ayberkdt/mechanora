"""What the tests of heat radiation compare with, written without the library: strings and closed formulas for view
factors, the integral equation of two grey plates, tubes, a fin that radiates, and a deck for CalculiX."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

SIGMA = 5.670374419e-8


# ------------------------------------------------------------------------------------------------ view factors
def crossed_strings(a, b, c, d):
    """Hottel: from the segment a–b to c–d in the plane, c next to a; nothing in between."""
    a, b, c, d = (np.asarray(v, float) for v in (a, b, c, d))
    length = np.linalg.norm
    return (length(a - d) + length(b - c) - length(a - c) - length(b - d)) / (2.0 * length(b - a))


def past_a_strip(gap, height, lo, hi, n=400_000):
    """From the strip 0 … 1 at y = 0 to the one at ``gap``, past a thin one from ``lo`` to ``hi`` at ``height``: the
    sines of the directions that arrive, minus those that the strip between takes."""
    x = (np.arange(n) + 0.5) / n
    sine = lambda u, h: u / np.hypot(u, h)
    a, b = sine(-x, gap), sine(1.0 - x, gap)
    c, d = np.maximum(sine(lo - x, height), a), np.minimum(sine(hi - x, height), b)
    return float(0.5 * (b - a - np.maximum(d - c, 0.0)).mean())


def _corner(a, b, c):
    """From a small face to a parallel rectangle a × b at the distance c with one corner straight above it."""
    A, B = a / c, b / c
    p, q = np.sqrt(1.0 + A * A), np.sqrt(1.0 + B * B)
    return (A / p * np.arctan(B / p) + B / q * np.arctan(A / q)) / (2.0 * np.pi)


def small_to_rectangle(x, y, lo, hi, c):
    """From small faces at (x, y) that look up to the rectangle ``lo`` … ``hi`` (n, 2) at the height ``c``."""
    f = lambda u, v: np.sign(u) * np.sign(v) * _corner(np.abs(u), np.abs(v), c)
    return f(hi[0] - x, hi[1] - y) - f(lo[0] - x, hi[1] - y) - f(hi[0] - x, lo[1] - y) + f(lo[0] - x, lo[1] - y)


def past_a_square(gap, height, lo, hi, n=1200):
    """Unit squares at z = 0 and ``gap`` with a thin square [lo, hi]² at ``height`` between them: what arrives less the
    part that the shadow of the small one, cast from the point, takes of the upper one."""
    s = (np.arange(n) + 0.5) / n
    x, y = np.meshgrid(s, s, indexing="ij")
    k = gap / height
    a = [np.clip(v + (lo - v) * k, 0.0, 1.0) for v in (x, y)]
    b = [np.clip(v + (hi - v) * k, 0.0, 1.0) for v in (x, y)]
    whole = small_to_rectangle(x, y, (0.0, 0.0), (1.0, 1.0), gap)
    return float((whole - small_to_rectangle(x, y, a, b, gap)).mean())


# ------------------------------------------------------------------------------------------------ exchange
def grey_strips(gap, eps, T, around, n=80):
    """Heat per depth that leaves two strips 0 … 1 at the distance ``gap``, each with one temperature, open to
    surroundings: the integral equations J_i = ε_i σT_i⁴ + (1 − ε_i) H_i at Gauss points."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = 0.5 * (x + 1.0), 0.5 * w
    K = 0.5 * gap ** 2 / ((x[:, None] - x) ** 2 + gap ** 2) ** 1.5
    open_ = 1.0 - 0.5 * (x / np.hypot(x, gap) + (1.0 - x) / np.hypot(1.0 - x, gap))
    E, Ea = [SIGMA * t ** 4 for t in T], SIGMA * around ** 4
    I, Z = np.eye(n), np.zeros((n, n))
    F = np.block([[Z, K * w], [K * w, Z]])
    e = np.repeat(eps, n)
    out = np.concatenate([open_, open_]) * Ea
    J = np.linalg.solve(np.block([[I, Z], [Z, I]]) - (1.0 - e)[:, None] * F, e * np.repeat(E, n) + (1.0 - e) * out)
    q = J - F @ J - out
    return float(w @ q[:n]), float(w @ q[n:])


def tubes(r, k, eps, hot, cold):
    """Heat per length from the inside ``hot`` of a tube r0 … r1 through the gap to the outside ``cold`` of one from r2
    to r3: conduction, grey exchange of long concentric cylinders, conduction."""
    r0, r1, r2, r3 = r
    R1, R2 = math.log(r1 / r0) / (2 * math.pi * k), math.log(r3 / r2) / (2 * math.pi * k)

    def shines(q):
        a, b = hot - q * R1, cold + q * R2
        return 2 * math.pi * r1 * SIGMA * (a ** 4 - b ** 4) / (1 / eps[0] + r1 / r2 * (1 / eps[1] - 1)) - q
    return brentq(shines, 0.0, 0.999 * (hot - cold) / (R1 + R2), xtol=1e-12, rtol=1e-15)


def fin(k, t, eps, L, base):
    """Heat per width into a thin fin that radiates from both sides to space at 0 K, with an insulated tip: the first
    integral T'² = 4 ε σ (T⁵ − T_tip⁵)/(5 k t), and the length that belongs to a tip temperature."""
    c = 4.0 * eps * SIGMA / (5.0 * k * t)

    def length(tip):                                                         # T = tip + s², so the root at the tip goes
        def f(s):
            T = tip + s * s
            return 2.0 / math.sqrt(c * (T ** 4 + T ** 3 * tip + T ** 2 * tip ** 2 + T * tip ** 3 + tip ** 4))
        return quad(f, 0.0, math.sqrt(base - tip), epsabs=0, epsrel=1e-12)[0]
    tip = brentq(lambda v: length(v) - L, 1e-3 * base, (1 - 1e-9) * base, xtol=1e-11)
    return k * t * math.sqrt(c * (base ** 5 - tip ** 5)), tip


# ------------------------------------------------------------------------------------------------ meshes
def strips(n, *ends):
    """Corners (n · len(ends), 2, 2) of straight sides, each cut into n pieces."""
    s = np.linspace(0.0, 1.0, n + 1)[:, None]
    out = []
    for a, b in ends:
        P = np.asarray(a, float) + s * (np.asarray(b, float) - np.asarray(a, float))
        out.append(np.stack([P[:-1], P[1:]], axis=1))
    return np.concatenate(out)


def patches(n, corner, u, v, triangles=False):
    """A parallelogram cut into n × n quadrilaterals (or twice as many triangles)."""
    s = np.linspace(0.0, 1.0, n + 1)
    c, u, v = (np.asarray(w, float) for w in (corner, u, v))
    P = c + s[:, None, None] * u + s[None, :, None] * v
    Q = np.stack([P[:-1, :-1], P[1:, :-1], P[1:, 1:], P[:-1, 1:]], axis=2).reshape(-1, 4, 3)
    return np.concatenate([Q[:, [0, 1, 2]], Q[:, [0, 2, 3]]]) if triangles else Q
