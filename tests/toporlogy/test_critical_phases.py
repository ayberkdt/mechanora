"""RB2: critical phases and bounds of the medium in the design for a band gap (prereg RB2_critical_phases.md)."""
from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
import scipy.optimize as sopt
import torch
from scipy.ndimage import gaussian_filter

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.fem.bloch import PeriodicCell
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.pixel_medium import PixelMedium
from toporlogy.optimization.band_gap import CriticalPhases, RelativeBandGap, edges

NU = 0.34


def picture(M: int, seed: int, sharp: bool = False) -> np.ndarray:
    g = gaussian_filter(np.random.default_rng(seed).standard_normal((M, M)), 1.8, mode="wrap")
    x = np.clip(0.45 + 0.25 * (g - g.mean()) / g.std(), 0.05, 0.95)
    return np.asarray((x > 0.5) * 1.0 if sharp else x)


def fields(x: np.ndarray, power: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    return 0.02 + 0.98 * x ** power, 0.154 + 0.846 * x


def cell(x: np.ndarray) -> PeriodicCell:
    E, rho = fields(x)
    return PeriodicCell.from_grid(Domain(x.shape, 1.0 / len(x)), E.ravel(), rho.ravel(), NU)


def ends(c: PeriodicCell, P: np.ndarray, n: int) -> tuple[float, float]:
    """(largest ω_n, smallest ω_{n+1}) at these phases."""
    W = np.stack([c.bands(p, n + 1).omega[n - 1:n + 1] for p in P])
    return float(W[:, 0].max()), float(W[:, 1].min())


def searched(c: PeriodicCell, n: int, steps: int = 10) -> tuple[float, float]:
    """The same over half of the zone: a grid and local searches from its three best points."""
    a, b = np.arange(steps + 1) / steps * np.pi, np.arange(-steps + 1, steps + 1) / steps * np.pi
    P = np.array([(x, y) for x in a for y in b])
    W = np.stack([c.bands(p, n + 1).omega[n - 1:n + 1] for p in P])
    out = []
    for j, sign in ((0, -1.0), (1, 1.0)):
        best = float((sign * W[:, j]).min())
        for i in np.argsort(sign * W[:, j])[:3]:
            r = sopt.minimize(lambda p, j=j, sign=sign: sign * float(c.bands(p, n + 1).omega[n - 1 + j]), P[i], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-9, "maxiter": 50})
            best = min(best, float(r.fun))
        out.append(sign * best)
    return out[0], out[1]


def test_cr1_critical_phases_against_a_search() -> None:
    """The best of a few followed phases against 220 samples and local searches; what the edges of the zone see of it."""
    out = []
    for seed, n in ((1, 2), (3, 2), (0, 3), (3, 5), (4, 4)):
        c = cell(picture(12, seed, seed % 2 == 0))
        f = CriticalPhases(2, n)
        P = f(c)
        a, b, e = ends(c, P, n), searched(c, n), ends(c, edges(2, 16), n)
        out.append((seed, n, len(P), f.solves, *(round(float(v), 6) for v in (1.0 - a[0] / b[0], a[1] / b[1] - 1.0, 1.0 - e[0] / b[0], e[1] / b[1] - 1.0))))
        again = f.solves
        Q = f(c)
        assert np.abs(np.sort(P, 0) - np.sort(Q, 0)).max() < 0.05 and f.solves - again <= again and (np.abs(P) <= 1.3 * np.pi).all()
    v = np.array(out)[:, 4:]
    print("CR1 (seed, n, phases, solutions; missed below and above the gap: critical, edges)", out)
    assert v[:, :2].max() <= 2e-3 and v[:, 2:].max() >= 0.01


@pytest.mark.parametrize("bounds", [False, True])
def test_cr2_derivatives(bounds: bool) -> None:
    """At fixed phases, and with the phases looked for again at both ends of the difference (Danskin)."""
    M, d, rng, out = 8, Domain((8, 8), 0.125), np.random.default_rng(0), []
    law = lambda y: 0.154 + 0.846 * y                                                                              # noqa: E731

    def value(r: RelativeBandGap, y: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        y = y.clone().requires_grad_(True)
        return r(SimpleNamespace(domain=d, E=0.02 + 0.98 * y ** 3, xphys=y)), y                                                # type: ignore[arg-type]
    for seed, n in ((1, 2), (2, 3), (5, 2)):
        x, u = torch.tensor(picture(M, seed).ravel()), torch.tensor(rng.standard_normal(M * M))
        for phases, h in ((np.array([[1.0, 0.4], [2.0, -1.0], [3.1, 0.3]]), 1e-5), ("critical", 1e-4)):
            r = RelativeBandGap(d, n, law, NU, phases, bounds=bounds)
            r.limit = 60.0
            v, y = value(r, x)
            v.backward()
            g = float(y.grad @ u)                                                                                            # type: ignore[union-attr]
            fd = (float(value(r, x + h * u)[0]) - float(value(r, x - h * u)[0])) / (2 * h)
            out.append((n, isinstance(phases, str), float(v), g, fd / g - 1.0))
    print("CR2 bounds", bounds, "(n, critical, value, derivative, difference / derivative - 1)", out)
    assert max(abs(v[4]) for v in out if not v[1]) <= 1e-6 and max(abs(v[4]) for v in out if v[1]) <= 1e-3


def test_cr3_the_value_with_bounds_is_a_bound() -> None:
    """Not above the gap of the medium at the same phases, which finer pixels enclose; that of the mesh is above it or below as it pleases."""
    out, C = [], D_plane_stress(NU)
    for seed, n in ((0, 2), (1, 2), (2, 3), (3, 3), (4, 5), (5, 4)):
        x = picture(8, seed, seed % 2 == 0)
        P = CriticalPhases(2, n)(cell(x))
        d = Domain((8, 8), 0.125)
        y = torch.tensor(x.ravel())
        ctx: Any = SimpleNamespace(domain=d, E=0.02 + 0.98 * y, xphys=y)
        low, mesh = (float(RelativeBandGap(d, n, lambda z: 0.154 + 0.846 * z, NU, P, p=1e4, bounds=b)(ctx)) for b in (True, False))
        E, rho = (np.kron(v, np.ones((2, 2))) for v in fields(x))
        W = [PixelMedium(E, rho, C).bands(p, n + 1) for p in P]
        a, b = max(w[1][n - 1] for w in W), min(w[0][n] for w in W)                                                     # enclosed by 16 x 16
        c, e = max(w[0][n - 1] for w in W), min(w[1][n] for w in W)
        out.append((n, round(low, 4), round(2 * (b - a) / (b + a), 4), round(2 * (e - c) / (e + c), 4), round(mesh, 4)))
        assert low <= 2 * (e - c) / (e + c) + 1e-3                                                                     # 1e-3: the p-norm, p = 1e4
    print("CR3 (n, value with bounds, medium between, value of the mesh)", out)
    assert all(v[1] <= v[2] + 2e-3 for v in out)


def problem(n: int, M: int, iterations: int, **how: Any) -> dict[str, Any]:
    return {"material": {"E0": 1.0, "nu": NU, "rho": 1.0}, "domain": {"type": "box", "shape": [M, M], "h": 1.0 / M},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"}, "force": [1, 0]}]}],
            "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": 0.02},
            "chain": [{"type": "density_filter", "rmin": 1.6, "periodic": True}, {"type": "heaviside_projection", "beta": 1.0}],
            "objective": {"type": "maximize", "response": {"type": "band_gap", "band": n, "density_ratio": 0.154, **how}},
            "constraints": [{"response": "volume", "upper": 0.8}], "optimizer": "mma",
            "schedule": {"type": "beta_continuation", "beta_max": 32, "every": 8}, "run": {"max_iter": iterations}}


@pytest.mark.slow
@pytest.mark.timeout(7200)                                                                                # six designs, 12 min on a free core
def test_cr4_three_ways_to_the_same_cell() -> None:
    """A cell for the gap above band 2 from two starts without symmetry: what each design promises at the phases it was made with, and what its
    medium has for all of them, proven."""
    out = []
    for seed in (1, 2):
        for name, how in (("edges", {}), ("critical", {"phases": "critical"}), ("bounds", {"phases": "critical", "bounds": True})):
            res = build_setup(problem(2, 12, 40, **how)).study.run(x0=picture(12, seed).ravel(), max_iter=40)
            x = (np.asarray(res.xphys).reshape(12, 12) > 0.5) * 1.0
            c = cell(x)
            at = {"edges": edges(2, 4)}.get(name)
            a, b = ends(c, CriticalPhases(2, 2, 12, 6)(c) if at is None else at, 2), searched(c, 2)
            g = PixelMedium(*fields(x), D_plane_stress(NU)).gap(2, 0.01)
            out.append((seed, name, round(2 * (a[1] - a[0]) / (a[1] + a[0]), 4), round(2 * (b[1] - b[0]) / (b[1] + b[0]), 4), np.round(g.width, 4).tolist(), round(-float(res.history["f0"][-1]), 4)))
            print("\n".join("".join("#" if v else "." for v in r) for r in x), out[-1], "\n", flush=True)
    print("CR4 (seed, phases, promised on the mesh, there for all phases, medium, value at the end)", out)
    by = {(v[0], v[1]): v for v in out}
    assert max(by[s, "edges"][2] - by[s, "edges"][3] for s in (1, 2)) >= 0.02
    assert all(abs(by[s, k][2] - by[s, k][3]) <= 0.005 for s in (1, 2) for k in ("critical", "bounds"))
    assert sum(by[s, "bounds"][4][0] for s in (1, 2)) >= sum(by[s, "edges"][4][0] for s in (1, 2))


def test_cr5_study_files_and_refusals() -> None:
    """The options in a study file; what they refuse."""
    s = build_setup(problem(2, 8, 3, phases="critical", bounds=True, steps=6)).study
    res = s.run(x0=picture(8, 1).ravel(), max_iter=3)
    f = [-float(v) for v in res.history["f0"]]
    print("CR5 values", f)
    assert f[-1] > f[0]
    with pytest.raises((ConfigError, ValueError), match="phases"):
        build_setup(problem(2, 8, 3, phases="everywhere"))
    d = Domain((8, 8), 0.125)
    with pytest.raises(ValueError, match="phases"):
        RelativeBandGap(d, 2, lambda z: z, NU, "edges")
    for wrong in ({"n": 0}, {"steps": 1}, {"most": 0}, {"window": 0.0}):
        with pytest.raises(ValueError):
            CriticalPhases(**{"m": 2, "n": 2, **wrong})                                                                      # type: ignore[arg-type]
