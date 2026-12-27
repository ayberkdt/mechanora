"""The arc length where the tangent is singular up to rounding: a bar of an ideal metal that flows as a whole, and a step
that ends on a limit point. Found by running the tests of FD_S04_beyond with older libraries; see its section "Found later"."""
import sys
from pathlib import Path

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.execution.analyse import run_analysis
from toporlogy.solvers.continuation import ArcLengthSettings, _bordered, arc_length, displacement_control
from toporlogy.solvers.newton import Linearization, StepRecord

sys.path.insert(0, str(Path(__file__).parent))
from _truss import TwoBarTruss  # noqa: E402


class Bar:
    """Two unknowns: a bar that yields at 1 and flows with a tangent of the size of rounding, and a spring."""

    def __init__(self, rounding):
        self.load, self.plastic, self.rounding = np.array([1.0, 0.3]), 0.0, rounding

    def linearize(self, x, lam):
        s, k, self.trial = x[0] - self.plastic, 1.0, self.plastic
        if abs(s) > 1.0:
            s, k, self.trial = np.sign(s), self.rounding, x[0] - np.sign(s)
        return Linearization(np.array([s, 2.0 * x[1]]) - lam * self.load, np.diag([k, 2.0]), 2.0)

    def solve(self, lin, rhs):
        return np.linalg.solve(lin.matrix, rhs)

    def commit(self, x, lam):
        self.plastic = self.trial


@pytest.mark.parametrize("ds", [0.3, 0.45, 1.0])
@pytest.mark.parametrize("rounding", [1e-9, -1e-9, 1e-13, -1e-13, 1e-16, -1e-16])
def test_a_path_does_not_turn_back(rounding, ds):
    path = arc_length(Bar(rounding), np.zeros(2), 0.0, ArcLengthSettings(ds=ds, ds_max=ds, max_steps=40), lambda x, lam: x[0] > 4.0)
    lam, X = path.lam, np.array([p.x for p in path.points])
    steps = np.linalg.norm(np.diff(X, axis=0), axis=1)
    assert X[-1, 0] > 4.0 and (np.diff(X[:, 0]) > 0).all() and np.abs(steps / ds - 1).max() < 1e-6 and path.rejected == 0
    assert np.abs(lam - np.minimum(X[:, 0], 1.0)).max() < 1e-8 and np.abs(X[:, 1] - 0.15 * lam).max() < 1e-8


def test_a_step_that_ends_on_a_limit_point():
    """The finding that R07_bordered.md left open: a first step of the length w1 of the truss ends where K is singular up to rounding.
    Of these 98 lengths, all within 3000 units in the last place, 38 did not reach the end before."""
    tr = TwoBarTruss()
    worst = 0.0
    for k in [*range(-24, 25), *range(-3000, 3001, 125)]:
        path = arc_length(tr, np.zeros(2), 0.0, ArcLengthSettings(ds=tr.w1 + k * np.spacing(tr.w1), rtol=1e-12, eta_tol=0.0, max_steps=60),
                          lambda x, lam: -x[1] >= 2.5 * tr.h)
        w = -path.component(1)
        assert w[-1] >= 2.5 * tr.h and (np.diff(w) > 0).all() and path.rejected == 0, k
        worst = max(worst, float(np.abs(path.lam - tr.P(w) / tr.P_ref).max()))
    print("largest distance from the closed form", worst)
    assert worst < 1e-11


def test_displacement_control_has_no_such_fault():
    for rounding in (1e-9, -1e-9, 1e-13, -1e-13, 1e-16, -1e-16):
        path = displacement_control(Bar(rounding), np.zeros(2), 0.0, 0, list(np.linspace(0, 4, 10)[1:]))
        x = path.component(0)
        assert np.abs(x - np.linspace(0, 4, 10)).max() < 1e-12 and np.abs(path.lam - np.minimum(x, 1.0)).max() < 1e-11
    tr = TwoBarTruss()
    for k in [*range(-24, 25), *range(-3000, 3001, 125)]:
        a = tr.w1 + k * np.spacing(tr.w1)
        path = displacement_control(tr, np.zeros(2), 0.0, 1, [-a, -1.5 * a, -2.0 * a, -2.5 * tr.h])
        w = -path.component(1)
        assert len(w) == 5 and np.abs(path.lam - tr.P(w) / tr.P_ref).max() < 1e-11


def test_nearly_singular_block_elimination():
    """The bordered system against a dense solution in extended precision; K has an eigenvalue of 1e-15."""
    from mpmath import mp
    rng = np.random.default_rng(4)
    n = 12
    Q = np.linalg.qr(rng.standard_normal((n, n)))[0]
    K = Q @ np.diag([1e-15, *np.linspace(0.5, 3, n - 1)]) @ Q.T
    K = (K + K.T) / 2
    q, c, R, d, gap = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal(n), 0.4, 0.7

    class Dense:
        load = q

        def solve(self, lin, rhs):
            return np.linalg.solve(K, rhs)
    lin = Linearization(R, K, 3.0)
    x, y = _bordered(Dense(), lin, R, np.linalg.solve(K, q), c, d, gap, StepRecord(0.0, False, []))
    mp.dps = 40
    M = mp.matrix(np.block([[K, -q[:, None]], [c[None], np.array([[d]])]]).tolist())
    want = np.array([float(v) for v in mp.lu_solve(M, mp.matrix([*(-R), gap]))])
    assert np.abs(np.append(x, y) - want).max() < 1e-12 * np.abs(want).max()


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6"])
def test_an_ideal_bar_stands_still(element):
    """No limit load, no branch, no step back, whatever the libraries round to."""
    bar = {"part": {"type": "rectangle", "size": [40, 10], "cells": [4, 1]}, "mesh": {"element": element},
           "supports": [{"type": "fixed", "where": "left", "components": "x"}, {"type": "fixed", "where": "bottom", "components": "y"}],
           "material": {"E": 210e3, "nu": 0.3, "yield": 200.0, "law": {"type": "j2", "hardening": 0.0}},
           "loads": {"pull": [{"type": "traction", "where": "right", "value": [100.0, 0.0]}]}, "history": {"step": 0.5, "report": {"half": 1.0}, "beyond": {"displacement": 0.4}}}
    o = run_analysis(read_analysis(bar), say=lambda s: None)
    b, f = o.solution.beyond, np.array(o.summary["history"]["beyond"]["factors"])
    print(element, b.last - 2.0, b.short, b.why)
    assert b.still and b.limit is None and b.branch is None and abs(b.last - 2.0) < 1e-7 and (np.diff(f) > -1e-7).all()
    assert not any(v["code"] in ("branch",) for v in o.summary["findings"])
