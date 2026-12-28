"""A shallow arch that is held at both ends, by the theory of shallow arches and by nothing of the library: the compression N
is one number for the whole arch, and the deflection w obeys (E I w'')'' + (N (w' - y'))' = load."""
from __future__ import annotations

import numpy as np
from numpy.polynomial import legendre, polynomial


def largest_load(L: float, h: float, E: float, width, slope, where: float = 0.5, terms: int = 20, steps: int = 200,
                 most: float | None = None) -> tuple[float, float, float]:
    """First maximum of a downward force at the share ``where`` of the span of an arch with the thickness ``h``, the ``width(x)``
    and the ``slope(x)`` of its middle line: force, compression N there, and deflection under the force. The deflection is
    prescribed and grows to ``most`` (default 4 h) in ``steps``."""
    s, g = legendre.leggauss(300)
    x, g = 0.5 * L * (1 + s), 0.5 * L * g
    q = polynomial.polymul([1, 0, -1], [1, 0, -1])
    P = [polynomial.polymul(q, legendre.leg2poly(np.eye(terms)[k])) for k in range(terms)]
    at = np.array([polynomial.polyval(2 * where - 1, p) for p in P])
    d1 = np.array([polynomial.polyval(s, polynomial.polyder(p)) for p in P]) * (2 / L)
    d2 = np.array([polynomial.polyval(s, polynomial.polyder(p, 2)) for p in P]) * (2 / L) ** 2
    b, y1 = width(x), slope(x)
    Kb, Kg = (d2 * (E * b * h ** 3 / 12 * g)) @ d2.T, (d1 * g) @ d1.T
    Y, c = d1 @ (y1 * g), float((g / (E * b * h)).sum())

    def balance(delta, a, lam):
        for _ in range(60):
            N = -(0.5 * a @ Kg @ a - Y @ a) / c
            pull = Kg @ a - Y
            r = np.append(Kb @ a - N * pull - lam * at, at @ a - delta)
            J = np.block([[Kb - N * Kg + np.outer(pull, pull) / c, -at[:, None]], [at[None, :], np.zeros((1, 1))]])
            step = np.linalg.solve(J, -r)
            a, lam = a + step[:-1], lam + step[-1]
            if np.abs(step[:-1]).max() < 1e-13 * np.abs(a).max():
                break
        return a, lam, N
    end = 4 * h if most is None else most
    a, lam, seen = np.zeros(terms), 0.0, []
    for delta in np.linspace(0, end, steps + 1)[1:]:
        a, lam, N = balance(delta, a, lam)
        seen.append((delta, lam, a))
        if len(seen) > 2 and seen[-2][1] > max(seen[-1][1], seen[-3][1]):
            lo, hi, a = seen[-3][0], seen[-1][0], seen[-2][2]
            for _ in range(60):
                u, v = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
                lo, hi = (lo, v) if balance(u, a, lam)[1] > balance(v, a, lam)[1] else (u, hi)
            delta = 0.5 * (lo + hi)
            _, lam, N = balance(delta, a, lam)
            return float(lam), float(N), float(delta)
    raise ValueError("no maximum")
