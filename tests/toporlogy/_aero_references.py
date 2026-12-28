"""Reference solutions of aeroelasticity, written from the physics and without the library: the integral equation of a moving
plate with its wake, flutter from the reduced frequency, the count of growing motions from the turn of a determinant."""
from __future__ import annotations

import math

import numpy as np
from scipy.special import exp1


def plate(k: float, a: float, n: int = 400) -> np.ndarray:
    """A(ik) for (h, theta) of a flat plate with half the chord 1 in a stream 1 of the density 1, per dynamic pressure 1/2:
    vorticity on the plate that makes the flow follow it, the wake that it sheds, and the pressure from Bernoulli."""
    j = np.arange(1, n + 1)
    xi, x = np.cos(2 * j * np.pi / (2 * n + 1)), np.cos((2 * j - 1) * np.pi / (2 * n + 1))
    w = 2 * np.pi * (1 - xi) / (2 * n + 1)                           # vorticity sqrt((1 - x)/(1 + x)) g(x): none at the rear edge
    wake = np.exp(1j * k * (1 - x)) * exp1(1j * k * (1 - x))         # of a vortex sheet -ik G exp(-ik (x - 1)) behind it
    M = w / (x[:, None] - xi) + 1j * k * wake[:, None] * w
    out = np.zeros((2, 2), complex)
    for c, right in enumerate((1j * k * np.ones(n), 1 + 1j * k * (x - a))):
        g = np.linalg.solve(M / (2 * np.pi), right)
        G = w @ g
        lift = G + 1j * k * (w * (1 - xi)) @ g
        moment = -(w * (xi - a)) @ g - 1j * k * (w * ((1 - xi ** 2) / 2 - a * (1 - xi))) @ g
        out[:, c] = -2 * lift, 2 * moment
    return out


def neutral_points(mu: float, x: float, r2: float, a: float, wh: float, wt: float, k: np.ndarray, air=plate) -> list[tuple[float, float, float]]:
    """(speed, frequency, k) of all motions that neither grow nor fall, for reduced frequencies between those given (b = rho = 1):
    at such a point 1/w^2 is a real eigenvalue of K^-1 (M + A(ik)/(2 k^2))."""
    m = mu * math.pi
    M, K = m * np.array([[1.0, x], [x, r2]]), m * np.diag([wh ** 2, r2 * wt ** 2])

    def values(q: float) -> np.ndarray:
        v = np.linalg.eigvals(np.linalg.solve(K, M + air(q, a) / (2 * q * q)))
        return v[np.argsort(v.real)]
    out, old = [], values(k[0])
    for p, q in zip(k[:-1], k[1:], strict=True):
        new = values(q)
        if abs(new[0] - old[1]) + abs(new[1] - old[0]) < abs(new[0] - old[0]) + abs(new[1] - old[1]):
            new = new[::-1]
        for i in range(2):
            if old[i].imag * new[i].imag < 0:
                lo, hi, vlo, near = p, q, old[i].imag, old[i]
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    v = values(mid)
                    v = v[np.argmin(np.abs(v - near))]
                    lo, hi, near = (mid, hi, v) if v.imag * vlo > 0 else (lo, mid, near)
                v = values(0.5 * (lo + hi))
                v = v[np.argmin(np.abs(v.imag))].real
                if v > 0:
                    w = 1 / math.sqrt(v)
                    out.append((w / (0.5 * (lo + hi)), w, 0.5 * (lo + hi)))
        old = new
    return sorted(out)


def growing(D, top: float) -> int:
    """Number of zeros of a determinant D(p) ~ c p^4 with Re p > 0, from its turn along the imaginary axis (Nyquist)."""
    w = [0.0, *np.geomspace(1e-6 * top, top, 400)]
    v = [complex(D(1j * q)) for q in w]
    turn, i = 0.0, 0
    while i < len(w) - 1:
        d = np.angle(v[i + 1] / v[i])
        if abs(d) > 0.3 and w[i + 1] - w[i] > 1e-13 * top:
            mid = 0.5 * (w[i] + w[i + 1])
            w.insert(i + 1, mid)
            v.insert(i + 1, complex(D(1j * mid)))
            continue
        turn += d
        i += 1
    turn += np.angle(1.0 / v[-1] * abs(v[-1]))                                    # c p^4 is real and positive at i infinity
    return round(2 - turn / math.pi)
