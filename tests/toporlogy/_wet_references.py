"""Reference solutions of structures beside a fluid, written from the physics and without the library: a plate with hinged
edges over a closed box, slabs and layers of air in a tube, a ball in water, a pipe."""
from __future__ import annotations

import math

import numpy as np


def sines_and_cosines(L: float, M: int, N: int) -> np.ndarray:
    """The integrals of sin(m pi x/L) cos(n pi x/L) over the length, m = 1 ... M, n = 0 ... N."""
    m, n = np.meshgrid(np.arange(1, M + 1), np.arange(N + 1), indexing="ij")
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((m + n) % 2 == 1, 2 * L * m / (np.pi * (m ** 2 - n ** 2.0)), 0.0)


class PlateOverABox:
    """A thin plate (stiffness D, mass per area) with hinged edges, L = (length,) or (length, width), that closes a rigid
    box of the ``depth`` with a fluid. The deflection is a series of sines; the pressure for it, a series of cosines, is
    exact across the depth. Below w lie as many natural frequencies as the box has with the plate held still, plus the
    negative eigenvalues of the stiffness that the sines feel (Wittrick and Williams)."""

    def __init__(self, L, depth, D, mass, rho, c, M, N) -> None:
        self.L, self.d, self.D, self.mass, self.rho, self.c = L, depth, D, mass, rho, c
        C, km, kn, e = np.ones((1, 1)), np.zeros(1), np.zeros(1), np.ones(1)
        for length in L:
            C = np.kron(C, sines_and_cosines(length, M, N))
            km = (km[:, None] + (np.arange(1, M + 1) * np.pi / length) ** 2).ravel()
            kn = (kn[:, None] + (np.arange(N + 1) * np.pi / length) ** 2).ravel()
            e = (e[:, None] * np.where(np.arange(N + 1) == 0, 1.0, 2.0) / length).ravel()
        self.C, self.km, self.kn, self.e, self.M, self.N = C, km, kn, e, M, N

    def stiffness(self, w: float) -> np.ndarray:
        q = (w / self.c) ** 2 - self.kn
        k = np.sqrt(np.abs(q))
        soft = np.where(q > 0, 1 / (np.tan(k * self.d) * k), -1 / (np.tanh(k * self.d) * k))
        a = math.prod(self.L) / 2 ** len(self.L)
        return np.diag(a * (self.D * self.km ** 2 - w ** 2 * self.mass)) + self.rho * w ** 2 * (self.C * (self.e * soft)) @ self.C.T

    def below(self, w: float) -> int:
        held = (self.c * np.sqrt(self.kn[:, None] + (np.pi * np.arange(200) / self.d) ** 2) < w).sum()
        return int(held) + int((np.linalg.eigvalsh(self.stiffness(w)) < 0).sum())

    def frequencies(self, k: int) -> np.ndarray:
        """The k lowest ones above zero (a closed box brings one zero)."""
        out = []
        for i in range(2, k + 2):
            lo, hi = 1e-3, 1e6
            while hi / lo - 1 > 1e-10:
                mid = math.sqrt(lo * hi)
                lo, hi = (lo, mid) if self.below(mid) >= i else (mid, hi)
            out.append(lo / (2 * math.pi))
        return np.array(out)

    def pressure(self, f: float, load: float, points: np.ndarray) -> np.ndarray:
        """Pressure at ``points`` (x, z) of a strip for a ``load`` per area that pushes the plate out of the box."""
        w, L = 2 * math.pi * f, self.L[0]
        m = np.arange(1, self.M + 1)
        W = np.linalg.solve(self.stiffness(w), load * L * (1 - np.cos(m * np.pi)) / (m * np.pi))
        P = self.rho * w ** 2 * self.e * (self.C.T @ W)
        q = (w / self.c) ** 2 - self.kn
        k = np.sqrt(np.abs(q))
        out = []
        for x, z in points:
            up = np.where(q > 0, -np.cos(k * z) / (k * np.sin(k * self.d)),
                          (np.exp(k * (z - self.d)) + np.exp(-k * (z + self.d))) / (k * (1 - np.exp(-2 * k * self.d))))
            out.append(float(np.sum(P * np.cos(np.arange(self.N + 1) * np.pi * x / L) * up)))
        return np.array(out)


class SlabBeforeATube:
    """A slab (modulus E, density, thickness t) on a foundation k per area before a tube with a rigid end, along x."""

    def __init__(self, E, rho_s, t, k, rho, c, L) -> None:
        self.E, self.rs, self.t, self.k, self.rho, self.c, self.L = E, rho_s, t, k, rho, c, L

    def matrix(self, w: float) -> np.ndarray:
        """Rows: stress at the back, stress at the front; for u = a cos(q x) + b sin(q x)."""
        q = w * math.sqrt(self.rs / self.E)
        z = self.rho * self.c * w / math.tan(w * self.L / self.c)
        s, co = math.sin(q * self.t), math.cos(q * self.t)
        return np.array([[-self.k, self.E * q], [-self.E * q * s + z * co, self.E * q * co + z * s]])

    def answer(self, f: float, push: float) -> tuple[float, float]:
        """Displacement of the front and pressure at the rigid end for the stress ``push`` at the back."""
        w = 2 * math.pi * f
        a, b = np.linalg.solve(self.matrix(w), [-push, 0.0])
        q = w * math.sqrt(self.rs / self.E)
        u = a * math.cos(q * self.t) + b * math.sin(q * self.t)
        return u, self.rho * w * self.c * u / math.sin(w * self.L / self.c)

    def frequencies(self, k: int, top: float) -> np.ndarray:
        f = np.linspace(1e-3, top, 200001)
        w = 2 * np.pi * f
        q = w * math.sqrt(self.rs / self.E)
        z, sl = self.rho * self.c * w * np.cos(w * self.L / self.c), np.sin(w * self.L / self.c)
        s, co = np.sin(q * self.t), np.cos(q * self.t)
        g = -self.k * (self.E * q * co * sl + z * s) - self.E * q * (-self.E * q * s * sl + z * co)
        i = np.flatnonzero(np.sign(g[1:]) * np.sign(g[:-1]) < 0)[:k]
        return f[i] - g[i] * (f[i + 1] - f[i]) / (g[i + 1] - g[i])


def through_layers(f, layers, rho: float, c: float) -> np.ndarray:
    """Transmission loss [dB] at a right angle through ``layers`` (density, wave speed, thickness), between a fluid."""
    out = []
    for x in np.atleast_1d(f):
        w, T, Z0 = 2 * math.pi * x, np.eye(2, dtype=complex), rho * c
        for r, v, t in layers:
            q, Z = w / v * t, r * v
            T = T @ np.array([[math.cos(q), 1j * Z * math.sin(q)], [1j * math.sin(q) / Z, math.cos(q)]])
        out.append(20 * math.log10(abs(T[0, 0] + T[0, 1] / Z0 + Z0 * T[1, 0] + T[1, 1]) / 2))
    return np.array(out)


def ball_in_water(f, push, E, nu, rho_s, a, b, rho, c) -> complex:
    """Displacement of the outer face b of a hollow ball (inner radius a) with the pressure ``push`` inside, in an endless
    fluid. u = A j(r) + B y(r) with the spherical Bessel functions of order one."""
    from scipy.special import spherical_jn, spherical_yn
    w = 2 * math.pi * f
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    q = w * math.sqrt(rho_s / (lam + 2 * mu))

    def stress(fun, r):
        return (lam + 2 * mu) * q * fun(1, q * r, True) + 2 * lam * fun(1, q * r) / r
    k = w / c
    heavy = -rho * w ** 2 * b / (1 + 1j * k * b)                                              # pressure per displacement
    M = np.array([[stress(spherical_jn, a), stress(spherical_yn, a)],
                  [stress(spherical_jn, b) + heavy * spherical_jn(1, q * b), stress(spherical_yn, b) + heavy * spherical_yn(1, q * b)]])
    A, B = np.linalg.solve(M, [-push, 0.0])
    return complex(A * spherical_jn(1, q * b) + B * spherical_yn(1, q * b))


def pipe(E: float, nu: float, a: float, b: float, rho: float, c: float) -> tuple[float, float]:
    """(speed of long pressure waves in a pipe that cannot move along its axis, radial displacement of the inner face per
    pressure): Korteweg's formula with the thick wall of Lame."""
    soft = (1 + nu) / E * a / (b ** 2 - a ** 2) * ((1 - 2 * nu) * a ** 2 + b ** 2)
    return 1 / math.sqrt(rho * (1 / (rho * c ** 2) + 2 * soft / a)), soft
