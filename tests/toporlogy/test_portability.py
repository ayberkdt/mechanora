"""Regression tests for docs/foundations/prereg/TMD_P1_portability.md: ties in the friction solver, the energy line
search at the rounding level, and the policy for anchors outside the reference environment."""
from __future__ import annotations

import math
from typing import Any

import _anchors
import numpy as np
import pytest
import torch

from toporlogy.core.domain import Domain
from toporlogy.design.chain import HeavisideProjection, nonnegative, unit_interval
from toporlogy.fem.mesh.contact import OPEN, SLIP_NEG, SLIP_POS, STICK, _friction_ties
from toporlogy.optimization.cell_topology import _project
from toporlogy.solvers.newton import Linearization, NewtonSettings, newton


def test_friction_ties_are_only_pairs_on_a_border() -> None:
    mu = 0.3
    status = np.array([STICK, STICK, SLIP_POS, SLIP_NEG, SLIP_NEG, OPEN, OPEN])
    ln = np.array([10.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0])
    lt = np.array([3.0, 2.9, 3.0, -3.0, 0.0, 0.0, 0.0])
    g = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-3])
    ds = np.array([0.0, 0.0, 1e-20, -1e-3, -1e-3, 0.0, 0.0])
    tied = _friction_ties(status, ln, lt, g, ds, mu, u_max=1.0)
    assert tied.tolist() == [True, False, True, False, True, True, False]


class _Quadratic:
    """Π = ½ x² + 1e12 with R = x: the change of Π is below its rounding error although R is not converged."""
    conservative = True

    def linearize(self, x: np.ndarray) -> Linearization:
        return Linearization(x.copy(), 1.0, 1.0, 0.5 * float(x @ x) + 1e12)

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        return 0.9 * rhs                                       # inexact, so that several steps are needed


def test_energy_merit_hands_over_to_the_residual_below_its_rounding_error() -> None:
    s = NewtonSettings(rtol=1e-12, eta_tol=0.0, line_search="backtracking", merit="energy")
    out = newton(_Quadratic(), np.array([1e-3]), 1e-3, s)
    assert out.converged and out.relative_residual <= 1e-12 and set(out.record.step_lengths) == {1.0}


def test_anchor_policy(monkeypatch: pytest.MonkeyPatch) -> None:
    ref = {"f": 1.0, "g": [1.0, -2.0], "n": 3, "s": "ok"}
    near = {"f": 1.0 + 1e-12, "g": [1.0, -2.0 + 1e-10], "n": 3, "s": "ok"}
    monkeypatch.setattr(_anchors, "is_reference", lambda: True)
    _anchors.assert_anchor(ref, ref)
    with pytest.raises(AssertionError):
        _anchors.assert_anchor(near, ref)
    assert _anchors.rounding(1e-12) == 1e-12
    monkeypatch.setattr(_anchors, "is_reference", lambda: False)
    _anchors.assert_anchor(near, ref)
    assert math.isclose(_anchors.rounding(1e-12), 1e-10)
    for bad in ({**ref, "f": 1.0 + 1e-6}, {**ref, "g": [1.0, -2.0, 0.0]}, {**ref, "s": "no"}, {k: ref[k] for k in "fgn"}):
        with pytest.raises(AssertionError):
            _anchors.assert_anchor(bad, ref)


def test_projected_densities_are_never_negative() -> None:
    """The scalar and the vector tanh differ in the last bit, so x̃ ≈ 0 could give x̂ = −6e-17 and x̂^3.5 = NaN (the
    weekly CI job on Linux). The gradient is that of the formula, also where the value was set to 0."""
    tiny = np.r_[0.0, 1.2e-14, 1e-16, 1.0, 1.0 + 7e-16, np.linspace(0.0, 1.0, 3195)]
    for beta in (1.0, 2.0, 4.0, 6.4, 8.0, 16.0, 32.0, 64.0):
        for eta in (0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7):
            x = torch.tensor(tiny, requires_grad=True)
            y = HeavisideProjection(beta, eta)(x)
            assert float(y.detach().min()) >= 0.0 and float(y.detach().max()) <= 1.0 + 1e-15
            assert bool(torch.isfinite(y.detach() ** 3.5).all())
            (g,) = torch.autograd.grad(y.sum(), x)
            z, dz = _project(tiny, beta, eta)
            assert z.min() >= 0.0 and z.max() <= 1.0 + 1e-15 and np.isfinite(z ** 3.5).all()
            assert np.abs(g.numpy() - dz).max() <= 1e-12 * dz.max() and dz.min() >= 0.0


@pytest.mark.parametrize("at", [0.0, 1.0])
def test_sensitivity_exactly_at_a_density_bound(at: float) -> None:
    """The derivative at x̄ = 0 and x̄ = 1 is the one-sided derivative of the law, whatever torch.clamp returns there
    (1 in torch 2.5.1, 0 in torch 2.16)."""
    from toporlogy.design.interp import HashinShtrikman
    from toporlogy.optimization.dynamics import TwoRangeMass, TwoRangeSIMP
    from toporlogy.optimization.stress import _relaxation
    d = Domain((1, 1))
    laws = {"hashin_shtrikman": HashinShtrikman(d, 2.0, 0.3), "two_range_simp": TwoRangeSIMP(d, 2.0),
            "two_range_mass": TwoRangeMass(d), "nonnegative": nonnegative, "unit_interval": unit_interval,
            "stress ratio q = 1": lambda x: _relaxation(nonnegative(x), 1.0)}
    s, h = (1.0 if at == 0.0 else -1.0), 1e-6
    for name, law in laws.items():
        def f(v: float, law: Any = law) -> float:
            return float(law(torch.full((1, 1), v, dtype=torch.float64)).sum())
        x = torch.full((1, 1), at, dtype=torch.float64, requires_grad=True)
        (g,) = torch.autograd.grad(law(x).sum(), x)
        fd = s * (-3 * f(at) + 4 * f(at + s * h) - f(at + 2 * s * h)) / (2 * h)
        assert abs(float(g) - fd) <= 1e-6 * max(1.0, abs(fd)), (name, float(g), fd)


def test_a_projected_density_above_one_is_left_alone() -> None:
    """The smooth minimum of the overhang filter gives densities up to 5e-3 above 1. Cutting them to 1 changed the
    example symmetric_am3d by 0.2 % (found by its stored baseline); clamp outside its bounds has derivative 0."""
    x = torch.tensor([1.003, 0.4, -0.002], dtype=torch.float64, requires_grad=True)
    y = HeavisideProjection(2.0, 0.5)(x)
    a, b = np.tanh(1.0), np.tanh(2.0 * (x.detach().numpy() - 0.5))
    assert np.abs(y.detach().numpy() - (a + b) / (2 * a)).max() <= 1e-15 and float(y[0]) > 1.0
    for f, want, slope in ((unit_interval, [1.0, 0.4, 0.0], [0.0, 1.0, 0.0]), (nonnegative, [1.003, 0.4, 0.0], [1.0, 1.0, 0.0])):
        v = f(x)
        (g,) = torch.autograd.grad(v.sum(), x)
        assert v.tolist() == want and g.tolist() == slope
