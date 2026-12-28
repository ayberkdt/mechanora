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


# ------------------------------------------------------------------------------------------------------------ wings
def lifting_line(ratio: float, n: int = 200) -> tuple[float, float]:
    """Prandtl's line for a rectangular wing: lift curve slope, and induced drag over the square of the lift."""
    t = (np.arange(1, n + 1) - 0.5) * np.pi / (2 * n)
    m, mu = 2 * np.arange(1, n + 1) - 1, 2 * math.pi / (4 * ratio)
    A = np.linalg.solve(np.sin(np.outer(t, m)) * (mu * m + np.sin(t)[:, None]), mu * np.sin(t))
    CL = math.pi * ratio * A[0]
    return CL, float((m * A ** 2).sum() / A[0] ** 2 / (math.pi * ratio))


def twisting_line(ratio: float, GJ: float, arm: float, n: int = 120) -> float:
    """Dynamic pressure of divergence of a rectangular wing of the chord 1 that is held in the middle and only twists: the lift
    from Prandtl's line for the angles of the twist, the twist from the integral of the torque."""
    t = (np.arange(1, n + 1) - 0.5) * np.pi / (2 * n)
    y, dy = 0.5 * ratio * np.cos(t), 0.5 * ratio * np.sin(t) * np.pi / (2 * n)
    m, mu = 2 * np.arange(1, n + 1) - 1, 2 * math.pi / (4 * ratio)
    S = np.sin(np.outer(t, m))
    lift = 4 * ratio * S @ np.linalg.solve(S * (mu * m + np.sin(t)[:, None]), np.diag(mu * np.sin(t)))
    twist = arm / GJ * np.minimum.outer(y, y) * dy @ lift
    return float(1 / np.linalg.eigvals(twist).real.max())


def tail_by_quadrature(u: float, k: float) -> complex:
    from scipy.integrate import quad
    if k == 0:
        return 1 - u / math.sqrt(1 + u * u)

    def f(t: float) -> float:
        return (1 + t * t) ** -1.5
    end = max(u, 0.0) + 20.0
    near = [quad(lambda t, g=g: g(k * t) * f(t), a, b, limit=800, epsabs=1e-13, epsrel=1e-12)[0]
            for g in (math.cos, math.sin) for a, b in [(u, min(max(u, 0.0), end)), (max(u, 0.0), end)]]
    far = [quad(f, end, np.inf, weight=w, wvar=k, epsabs=1e-13)[0] for w in ("cos", "sin")]
    return near[0] + near[1] + far[0] - 1j * (near[2] + near[3] + far[1])


def swept_wing(L: float, c: float, EI: float, GJ: float, x0: float, sweep: float, degree: int = 9) -> float:
    """Dynamic pressure of divergence of a uniform wing whose spar runs ``x0`` behind the front edge, in strips along the
    stream: w and the twist phi as polynomials along the spar, energy and work by quadrature."""
    S, sn, cs = L / math.cos(sweep), math.sin(sweep), math.cos(sweep)
    t, g = np.polynomial.legendre.leggauss(40)
    P = [np.polynomial.Polynomial([0] * (i + 2) + [1]) for i in range(degree)]                              # w = s^2 ...
    Q = [np.polynomial.Polynomial([0] * (i + 1) + [1]) for i in range(degree)]                              # phi = s ...
    s = 0.5 * (t + 1)
    K = np.zeros((2 * degree, 2 * degree))
    for i in range(degree):
        for j in range(degree):
            K[i, j] = EI / S ** 3 * 0.5 * g @ (P[i].deriv(2)(s) * P[j].deriv(2)(s))
            K[degree + i, degree + j] = GJ / S * 0.5 * g @ (Q[i].deriv()(s) * Q[j].deriv()(s))

    def z(y: np.ndarray, part: float) -> np.ndarray:
        """Upward motion at the part of the chord, by the cross-section at the nearest place of the spar."""
        dx = part * c - x0
        a, d = (y / cs + dx * sn) / S, dx * cs
        b = np.clip(a, 0, 1)
        w = [p(b) + p.deriv()(b) * (a - b) for p in P]
        return np.array([*w, *(-q(b) * d for q in Q)])
    y = L * s
    slope, act = (z(y, 1.0) - z(y, 0.0)) / c, z(y, 0.25)
    A = -(act * (0.5 * L * g * 2 * math.pi * c)) @ slope.T
    mu = np.linalg.eigvals(np.linalg.solve(K, A))
    q = 1 / mu[(np.abs(mu.imag) < 1e-6 * np.abs(mu)) & (mu.real > 1e-9 * np.abs(mu).max())].real
    return float(q.min()) if len(q) else math.inf


def goland_by_shooting(L: float, c: float, m: float, r2: float, EI: float, GJ: float, x: float, off: float, rho: float,
                       start: tuple[float, float] = (137.0, 70.0)) -> tuple[float, float]:
    """Flutter speed and frequency of a uniform wing: EI w'''' and GJ theta'' with the inertia and the forces of the moving
    plate at every place; the solution along the span by the exponential of a matrix, root clamped, tip free."""
    from functools import lru_cache

    from scipy.linalg import expm
    b = 0.5 * c

    @lru_cache(None)
    def air(k: float) -> np.ndarray:
        A = 2 * plate(k, x / b - 1, 400) - plate(k, x / b - 1, 200)                                    # b = 1
        return A * np.array([[1, b], [b, b * b]])

    def det(U: float, om: float) -> complex:
        A = 0.5 * rho * U * U * air(om * b / U)
        # up = -h: EI w'''' = om^2 m (w - off t) + (A00 w - A01 t),  -GJ t'' = om^2 (m r2 t - off m w) + (-A10 w + A11 t)
        ww, wt = (om ** 2 * m + A[0, 0]) / EI, (-om ** 2 * m * off - A[0, 1]) / EI
        tw, tt = -(-om ** 2 * m * off - A[1, 0]) / GJ, -(om ** 2 * m * r2 + A[1, 1]) / GJ
        S = np.zeros((6, 6), complex)                                                      # w, w', w'', w''', t, t'
        S[0, 1] = S[1, 2] = S[2, 3] = S[4, 5] = 1
        S[3, 0], S[3, 4], S[5, 0], S[5, 4] = ww, wt, tw, tt
        E = expm(S * L)
        return complex(np.linalg.det(E[np.ix_([2, 3, 5], [2, 3, 5])]))
    U, om = start
    size = abs(det(U, om))
    for _ in range(40):
        z = det(U, om)
        du, do = (det(U + 1e-3, om) - z) / 1e-3, (det(U, om + 1e-3) - z) / 1e-3
        d = np.linalg.solve([[du.real, do.real], [du.imag, do.imag]], [-z.real, -z.imag])
        d *= min(1.0, 5.0 / np.abs(d).max())
        U, om = U + d[0], om + d[1]
        if np.abs(d).max() < 1e-7:
            break
    assert abs(det(U, om)) < 1e-6 * size
    return float(U), float(om)


def neutral(M: np.ndarray, K: np.ndarray, air, b: float, rho: float, ks: np.ndarray) -> list[tuple[float, float]]:
    """(speed, frequency) where nothing grows or falls, for any number of motions: real eigenvalues 1/w^2 over the reduced
    frequency."""
    from scipy.optimize import linear_sum_assignment

    def values(k: float) -> np.ndarray:
        return np.linalg.eigvals(np.linalg.solve(K, M + 0.5 * rho * (b / k) ** 2 * air(k)))
    out, old = [], values(ks[0])
    for lo, hi in zip(ks[:-1], ks[1:], strict=True):
        new = values(hi)
        new = new[linear_sum_assignment(np.abs(np.subtract.outer(old, new)))[1]]
        for v, w in zip(old, new, strict=True):
            if v.imag * w.imag < 0 and v.real > 0:
                p, q, fp, near = lo, hi, v.imag, v
                for _ in range(40):
                    mid = 0.5 * (p + q)
                    e = values(mid)
                    e = e[np.argmin(np.abs(e - near))]
                    p, q, near = (mid, q, e) if e.imag * fp > 0 else (p, mid, near)
                om = 1 / math.sqrt(near.real)
                out.append((om * b / (0.5 * (p + q)), om))
        old = new
    return sorted(out)
