"""DY12: poles, antiresonances and the largest response of a band with a proof (prereg DY12_resonance.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp

from toporlogy.core.damping import (
    ConstantLoss,
    FractionalZener,
    KelvinVoigt,
    Relaxation,
    StructuralLoss,
    internal_variables,
    oscillator_poles,
)
from toporlogy.core.domain import Domain
from toporlogy.core.viscoelastic import PronySeries
from toporlogy.fem.frequency_response import FrequencyResponse, ModalExpansion
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.fem.resonance import band_peak, damping_from_width, half_power, resonances, separation
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness
from toporlogy.solvers.enclosure import Arc, largest_over, product
from toporlogy.solvers.nonlinear_eigen import damped_poles, zeros_near
from toporlogy.solvers.polynomial_eigen import quadratic_modes

RNG = np.random.default_rng
SOFT = Relaxation(PronySeries(1.0, np.array([0.2, 0.1]), np.array([3.0, 0.4])))


def bare(K: np.ndarray, M: np.ndarray) -> StructuralModel:
    n = len(K)
    return StructuralModel(sp.csr_matrix(K), sp.csr_matrix(M), sp.csr_matrix(M), np.arange(n), np.zeros((n, 1)), 1)


def held(shape: tuple[int, ...], E: Any = 1.0) -> tuple[Modal, StructuralModel]:
    d = Domain(shape, h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3)
    return m, structural_model(m, E)


def test_rs1_enclosures() -> None:
    """Every formula made of arcs contains its values, for five modulus functions and random fractions; the rest shrinks with
    the square of the interval."""
    rng = RNG(0)
    worst, rests = 0.0, []
    models = [KelvinVoigt(0.1), StructuralLoss(0.1), ConstantLoss(0.2, 1.0), SOFT, FractionalZener(1.0, 0.5, 0.8, 0.4)]
    for i in range(300):
        g = models[i % 5]
        lo = rng.uniform(0.1, 3, 40)
        h = 10 ** rng.uniform(-6, -0.5, 40) * lo
        hi = lo + h
        lam, c = rng.uniform(0.1, 9, 6), rng.normal(size=(2, 2, 6))

        def arcs(a: np.ndarray, b: np.ndarray, g: Any = g, lam: np.ndarray = lam, c: np.ndarray = c) -> Arc:
            w = Arc.variable(a, b)
            m = 1j * w.value.real
            f = Arc(g(m), 1j * g.rate(m), 0.5 * w.h ** 2 * g.curvature(a, b), w.h)
            return product(c, (f * lam[:, None] - w * w).inverse) * (1j * w).power(2) + f.inverse * c[:, :, :1]

        def plain(w: np.ndarray, g: Any = g, lam: np.ndarray = lam, c: np.ndarray = c) -> np.ndarray:
            f = g(1j * w)
            return np.asarray(np.einsum("pmi,i...->pm...", c, 1 / (f * lam.reshape(6, *[1] * w.ndim) - w ** 2)) * (1j * w) ** 2 + c[:, :, 0].reshape(2, 2, *[1] * w.ndim) / f)
        A = arcs(lo, hi)
        x = lo + h * np.linspace(0, 1, 41)[:, None]
        delta = x - 0.5 * (lo + hi)
        far = np.abs(plain(x) - A.value[:, :, None] - A.slope[:, :, None] * delta)
        ok = np.isfinite(A.rest)
        worst = max(worst, float((far / A.rest[:, :, None])[:, :, :, ok[0, 0]].max()))
        B = arcs(lo, lo + h / 10)
        good = np.isfinite(A.rest[0, 0]) & np.isfinite(B.rest[0, 0]) & (h > 1e-4 * lo) & (h < 1e-2 * lo)
        rests += list((B.rest / A.rest)[0, 0][good])
    print("RS1 distance over rest", worst, "a tenth of the interval leaves", np.median(rests))
    assert worst <= 1.0 and 0.005 <= np.median(rests) <= 0.02


def test_rs2_oscillators() -> None:
    """The largest displacement, velocity and acceleration of an oscillator in closed form, for ten sharpnesses; the price
    grows with the logarithm."""
    m, k = 2.0, 18.0
    w = math.sqrt(k / m)
    worst, tight, cost, place = 0.0, 0.0, [], 0.0
    one = np.zeros((1, 1))

    def largest(g: Any, order: int) -> Any:
        e = ModalExpansion(np.array([w * w]), np.array([[[1 / m]]]), [], math.inf, 0.0, one, one, g, 0.0, None, 0.0)
        return largest_over(lambda a, b: e.arc(a, b, order), 0.5, 20.0, 1e-6, [w])
    for z in np.logspace(-6, -0.6, 10):
        d = math.sqrt(1 - z * z)
        n = []
        for order, (v, at) in enumerate(((1 / (2 * z * d * k), w * math.sqrt(1 - 2 * z * z)), (1 / (2 * z * m * w), w), (1 / (2 * z * d * m), w / math.sqrt(1 - 2 * z * z)))):
            p = largest(KelvinVoigt(2 * z / w), order)
            worst = max(worst, p.lower / v - 1, 1 - p.upper / v)
            tight, place = max(tight, p.upper / p.lower - 1), max(place, abs(p.at / at - 1) / z)
            n.append(p.evaluations)
        p = largest(StructuralLoss(2 * z), 0)
        worst = max(worst, p.lower * k * 2 * z - 1, 1 - p.upper * k * 2 * z)
        cost.append(max(n))
    print("RS2 outside by", worst, "width", tight, "place over half width", place, "evaluations from 1e-6 to 0.25", cost)
    assert worst <= 1e-9 and tight <= 2e-6 and place <= 0.01 and max(cost) <= 3000


def level_set(K: np.ndarray, M: np.ndarray, C: np.ndarray, eta: float, B: np.ndarray, Q: np.ndarray, lo: float, hi: float) -> float:
    """Largest singular value of QᵀT(iω)⁻¹B in the band by the method of Boyd and Balakrishnan: the frequencies at which a
    singular value equals γ are the imaginary eigenvalues of a quadratic problem of twice the size."""
    n = len(K)

    def gain(w: float) -> float:
        return float(np.linalg.svd(Q.T @ np.linalg.solve(K * (1 + 1j * eta) + 1j * w * C - w * w * M, B), compute_uv=False)[0])
    best = max(gain(w) for w in np.linspace(lo, hi, 30))
    for _ in range(60):
        g = best * (1 + 1e-10)
        A0 = np.block([[K * (1 + 1j * eta), -B @ B.T / g], [-Q @ Q.T / g, K * (1 - 1j * eta)]])
        A1, A2 = sla.block_diag(C, -C), sla.block_diag(M, M)
        I = np.eye(2 * n)
        s = sla.eigvals(np.block([[np.zeros_like(A0), I], [-A0, -A1]]), sla.block_diag(I, A2))
        w = np.sort(s.imag[(np.abs(s.real) <= 1e-7 * np.abs(s)) & (s.imag > lo) & (s.imag < hi)])
        x = np.concatenate([[lo], w, [hi]])
        new = max(gain(v) for v in 0.5 * (x[1:] + x[:-1]))
        if new <= best * (1 + 1e-10):
            return best
        best = new
    return best


def test_rs3_several_forces() -> None:
    """The largest gain of a system with several forces and places against an independent method (level sets)."""
    rng = RNG(1)
    out = []
    for i in range(12):
        A = rng.normal(size=(8, 8))
        K, M = A @ A.T + 0.5 * np.eye(8), np.diag(rng.uniform(0.5, 2, 8))
        al, eta = [0.02, 0.0][i % 2], [0.0, 0.03][i % 2]
        beta = [0.01, 0.0][i % 2]
        f, p = [0, 3], [1, 3, 6]
        r = FrequencyResponse(bare(K, M), KelvinVoigt(beta) if beta else StructuralLoss(eta), alpha=al)
        lo, hi = (0.3, 6.0) if i < 8 else (2.0, 2.2)
        ref = level_set(K, M, al * M + beta * K, eta, np.eye(8)[:, f], np.eye(8)[:, p], lo, hi)
        q = band_peak(r, f, p, lo, hi, k=6, rtol=1e-6)
        out.append((q.lower / ref - 1, q.upper / ref - 1, q.evaluations))
    print("RS3 (lower, upper) over the reference", [(f"{a:.1e}", f"{b:.1e}", n) for a, b, n in out])
    assert max(a for a, _, _ in out) <= 1e-8 and min(b for _, b, _ in out) >= -1e-8


def test_rs4_a_sweep_misses_it() -> None:
    """A cantilever with a loss factor of 1e-3: the proof with few modes contains the maximum of the full model; sweeps of
    100 to 10 000 frequencies do not reach it."""
    _, s = held((8, 2, 2), RNG(2).uniform(0.5, 1, 32))
    lam, Phi = sla.eigh(s.K.toarray(), s.M.toarray())
    tip = int(s.free[-1])
    a = Phi[-1] ** 2
    eta = 1e-3
    lo, hi = 0.3 * math.sqrt(lam[0]), 1.2 * math.sqrt(lam[6])

    def H(w: Any) -> np.ndarray:
        w = np.atleast_1d(w)
        return np.abs((a / (lam * (1 + 1j * eta) - w[:, None] ** 2)).sum(1) * w ** 2)
    top = max(-sopt.minimize_scalar(lambda x: -H(x)[0], bounds=(q * (1 - 3 * eta), q * (1 + 3 * eta)), method="bounded", options={"xatol": 1e-12}).fun
              for q in np.sqrt(lam[(lam > lo ** 2) & (lam < hi ** 2)]))
    p = band_peak(FrequencyResponse(s, StructuralLoss(eta)), [tip], [tip], lo, hi, "acceleration", rtol=1e-4)
    sweep = {n: float(H(np.linspace(lo, hi, n)).max() / top) for n in (100, 1000, 10000)}
    print("RS4 maximum", top, "enclosed", (p.lower / top - 1, p.upper / top - 1), "evaluations", p.evaluations, "seen by a sweep", sweep)
    assert p.lower <= top * (1 + 1e-12) and p.upper >= top * (1 - 1e-12) and p.upper / p.lower - 1 <= 1e-2
    assert sweep[100] <= 0.7 and sweep[10000] <= 0.98 and p.evaluations <= 3000


def test_rs5_poles() -> None:
    """Poles of one material against its oscillators, of two materials against the quadratic problem with internal variables;
    a double mode; residues against the direct solution."""
    m, s = held((6, 2, 2))
    lam, Phi = sla.eigh(s.K.toarray(), s.M.toarray())
    k = 8
    err = {}
    for name, g in (("constant loss", ConstantLoss(0.1, 0.2)), ("relaxation", SOFT), ("fractional", FractionalZener(1.0, 0.5, 2.0, 0.5))):
        T = DynamicStiffness(s.M, [(s.K, g)], order=s.order)
        p = damped_poles(T, lam[:k], Phi[:, :k])
        want = np.array([oscillator_poles(g, x)[0] for x in lam[:k]])
        err[name] = float(np.abs(p.s / want - 1).max()), float(p.backward.max()), p.n_factor
    double = float(np.diff(lam[:2])[0] / lam[0])
    rng = RNG(3)
    n = 9
    A, Q = rng.normal(size=(n, n)), rng.normal(size=(n, 4))
    L = np.linalg.cholesky(A @ A.T + np.eye(n))
    parts = [(L, None), (Q, SOFT)]
    full = quadratic_modes(*(x.toarray() for x in internal_variables(np.eye(n), 0.05 * np.eye(n), parts)), left=False).lam
    K = [L @ L.T, Q @ Q.T]
    l2, P2 = sla.eigh(K[0] + K[1])
    T = DynamicStiffness(np.eye(n), [(K[0], None), (K[1], SOFT)], 0.05 * np.eye(n))
    p = damped_poles(T, l2, P2)
    near = np.abs(p.s[:, None] - full[np.isfinite(full)][None, :]).min(1) / np.abs(p.s)
    osc = int((np.isfinite(full) & (full.imag > 1e-9)).sum())
    T = DynamicStiffness(s.M, [(s.K, StructuralLoss(0.05))], order=s.order)
    p2 = damped_poles(T, lam[:20], Phi[:, :20])
    b, c = np.eye(s.free.size)[:, -1:], np.eye(s.free.size)[:, [5, -1]]
    w = np.array([0.9, 1.01]) * math.sqrt(lam[2])
    z = 1j * w
    R = p2.residues(b, c)[:, 0]
    rest = (Phi[[5, -1]][:, 20:] * Phi[-1, 20:]) @ (1 / (lam[20:, None] * (1 + 0.05j) - w ** 2))
    H = (R[:, :, None] * (1 / (z - p2.s[:, None]) - 1 / (z + p2.s[:, None]))).sum(1) + rest
    direct = np.stack([c.T @ T.solve(x, b[:, 0]) for x in z], axis=1)
    print("RS5 one material (error, backward, factors)", err, "double mode", double, "two materials", near.max(), len(p.s), "of", osc, "residues", np.abs(H / direct - 1).max())
    assert max(v[0] for v in err.values()) <= 1e-11 and max(v[1] for v in err.values()) <= 1e-14 and double <= 1e-10
    assert near.max() <= 1e-11 and len(p.s) == osc == n and np.abs(H / direct - 1).max() <= 1e-9


def test_rs5b_poles_from_few_modes() -> None:
    """(Added after the first run.) A cantilever with a soft, lossy third: poles of ten modes with inverse iterations in the
    full problem against all poles of the quadratic problem with internal variables."""
    m, _ = held((6, 2, 2))
    soft = np.asarray(m.domain.element_centers())[:, 0] < 2
    one = np.ones(m.n_elements)
    K1, K2, M = m.stiffness(np.where(soft, 0, one)), m.stiffness(np.where(soft, 0.4, 0)), m.mass_matrix(one)
    d, Q = np.linalg.eigh(K2.toarray())
    L2 = Q[:, d > 1e-10] * np.sqrt(d[d > 1e-10])
    d, Q = np.linalg.eigh(K1.toarray())
    L1 = Q[:, d > 1e-10] * np.sqrt(d[d > 1e-10])
    loss = Relaxation(PronySeries(1.0, np.array([0.8]), np.array([4.0])))
    lam, Phi = sla.eigh((K1 + K2).toarray(), M.toarray())
    p = damped_poles(DynamicStiffness(M, [(K1, None), (K2, loss)], order=m.elastic.elimination_order()), lam[:10], Phi[:, :10])
    full = quadratic_modes(*(x.toarray() for x in internal_variables(M, None, [(L1, None), (L2, loss)])), left=False, refine=False).lam
    full = full[np.isfinite(full) & (full.imag > 1e-6)]
    first = np.sort_complex(1j * full)[::-1]
    cost = np.abs(p.s[:, None] - full[None, :])
    lowest = full[np.argsort(full.imag)][:10]
    apart = float(np.abs(np.sort(p.s.imag) / lowest.imag - 1).max())
    print("RS5b error", (cost.min(1) / np.abs(p.s)).max(), "the ten lowest", apart, "backward", p.backward.max(), "factors", p.n_factor, "ratios", p.ratio.min(), p.ratio.max(), first.size)
    assert (cost.min(1) / np.abs(p.s)).max() <= 1e-9 and apart <= 1e-9 and p.backward.max() <= 1e-14 and p.n_factor <= 40


def test_rs6_antiresonances() -> None:
    """At the driving point: the natural frequencies of the structure with this place held, one between any two resonances;
    with structural damping they turn by the same angle; force and place apart: against a dense pencil."""
    _, s = held((6, 2, 1), RNG(4).uniform(0.4, 1, 12))
    K, M = s.K.toarray(), s.M.toarray()
    n = len(K)
    lam, Phi = sla.eigh(K, M)
    j = n - 1
    keep = np.arange(n) != j
    held_there = sla.eigh(K[np.ix_(keep, keep)], M[np.ix_(keep, keep)], eigvals_only=True)
    lo, hi = 0.5 * math.sqrt(lam[0]), math.sqrt(lam[7]) * 1.001
    want = np.sqrt(held_there[(held_there > lo ** 2) & (held_there < hi ** 2)])
    e = np.eye(n)
    V = np.hstack([Phi[:, :14], np.linalg.solve(K, e[:, [j, 4]])])
    out = {}
    for eta in (0.0, 0.05):
        T = DynamicStiffness(s.M, [(s.K, StructuralLoss(eta) if eta else None)], order=s.order)
        z = zeros_near(T, e[:, j], e[:, j], V, lo, hi)
        out[eta] = float(np.abs(z / (1j * np.sqrt(1 + 1j * eta) * want) - 1).max()) if z.size == want.size else math.inf
    moving = np.abs(Phi[j, :8]) > 1e-8
    between = [int(((want > a) & (want < b)).sum()) for a, b in zip(np.sqrt(lam[:8][moving])[:-1], np.sqrt(lam[:8][moving])[1:], strict=True)]
    T = DynamicStiffness(s.M, [(s.K, None)], order=s.order)
    z = zeros_near(T, e[:, j], e[:, 4], V, lo, hi)
    w = sla.eigvals(np.block([[K, e[:, [j]]], [e[[4]], np.zeros((1, 1))]]), sla.block_diag(-M, 0.0))
    r = np.sqrt(w[np.isfinite(w)])
    r = np.where(r.imag < 0, -r, r)
    r = r[(r.imag >= lo) & (r.imag <= hi) & (np.abs(r.real) < r.imag)]
    apart = float(np.abs(z[:, None] - r[None, :]).min(1).max() / hi) if z.size == r.size else math.inf
    print("RS6 driving point", out, "zeros", want.size, "between resonances", between, "apart", apart, z.size, "off the axis", int((np.abs(z.real) > 1e-6).sum()))
    assert max(out.values()) <= 1e-9 and all(b == 1 for b in between) and apart <= 1e-9


def test_rs7_half_power_and_report() -> None:
    """Damping from the width in closed form; the report of a cantilever: peaks where a fine sweep has them, two resonances
    that overlap have one peak."""
    rule = []
    for z in (0.001, 0.05, 0.3):
        v = lambda x, z=z: 1 / math.hypot(1 - x * x, 2 * z * x)                                                       # noqa: E731
        a = half_power(v, math.sqrt(1 - 2 * z * z), (0.0, 5.0))
        t = lambda x, z=z: 1 / math.hypot(1 - x * x, 2 * z)                                                           # noqa: E731
        b = half_power(t, 1.0, (0.0, 5.0))
        assert b is not None
        rule.append((z, abs(damping_from_width(*a, "viscous") / z - 1) if a else math.nan, abs(damping_from_width(*b) / (2 * z) - 1), (b[1] - b[0]) / (2 * z) - 1))
    _, s = held((8, 2, 1), RNG(5).uniform(0.5, 1, 16))
    lam, Phi = sla.eigh(s.K.toarray(), s.M.toarray())
    eta = 0.03
    lo, hi = 0.5 * math.sqrt(lam[0]), 1.05 * math.sqrt(lam[6])
    r = resonances(FrequencyResponse(s, StructuralLoss(eta)), [int(s.free[-1])], [int(s.free[-1])], lo, hi)
    w = np.linspace(lo, hi, 400001)

    def every(x: Any) -> np.ndarray:
        return np.abs((Phi[-1] ** 2 / (lam * (1 + 1j * eta) - np.atleast_1d(x)[:, None] ** 2)).sum(1))
    v = np.concatenate([every(x) for x in np.array_split(w, 20)])
    tops = np.array([sopt.minimize_scalar(lambda q: -every(q)[0], bounds=(w[j], w[j + 2]), method="bounded", options={"xatol": 1e-12}).x
                     for j in np.flatnonzero((v[1:-1] > v[:-2]) & (v[1:-1] > v[2:]))])
    mine = np.sort(r.peak[np.isfinite(r.peak)])
    two = bare(np.diag([1.0, 1.02]), np.eye(2))
    pair = FrequencyResponse(StructuralModel(sp.block_diag([two.K, np.diag([40.0, 50.0])], format="csr"), sp.identity(4, format="csr"), sp.identity(4, format="csr"),
                                             np.arange(4), np.zeros((4, 1)), 1), StructuralLoss(0.1))
    one = resonances(pair, np.array([1.0, 1.0, 0, 0]), np.array([1.0, 1.0, 0, 0]), 0.5, 2.0, k=2)
    print("RS7 (ratio, viscous, structural, usual rule)", rule, "peaks", mine, tops, "maximum", r.maximum.value / v.max() - 1, "overlap", one.overlap, one.peak, "row", r.table()[0])
    assert max(max(x[1], x[2]) for x in rule) <= 1e-9 and mine.size == tops.size and np.abs(mine / tops - 1).max() <= 1e-5
    assert abs(r.maximum.value / v.max() - 1) <= 1e-4 and one.overlap.min() > 1 and np.isfinite(one.peak).sum() == 1


def test_rs8_refusals() -> None:
    """No largest value without damping; strong damping, gyroscopic terms, wrong input."""
    _, s = held((6, 2))
    w = math.sqrt(float(FrequencyResponse(s).modes(1).lam[0]))
    tip = [int(s.free[-1])]
    with pytest.raises(ValueError, match="without damping"):
        band_peak(FrequencyResponse(s), tip, tip, 0.5 * w, 2 * w)
    below = band_peak(FrequencyResponse(s), tip, tip, 0.1 * w, 0.5 * w)
    assert below.upper / below.lower - 1 <= 1e-2 and below.at > 0.49 * w
    K, M = np.diag([1.0, 4.0, 9.0]), np.eye(3)
    G = np.zeros((3, 3))
    G[0, 1], G[1, 0] = 1.0, -1.0
    with pytest.raises(ValueError, match="gyroscopic"):
        damped_poles(DynamicStiffness(M, [(K, None)], G), np.array([1.0, 4.0, 9.0]), M)
    with pytest.raises(RuntimeError, match="quadratic_modes"):
        damped_poles(DynamicStiffness(M, [(K, KelvinVoigt(3.0))]), np.array([1.0, 4.0, 9.0]), M)
    for bad in (lambda: band_peak(FrequencyResponse(s), tip, tip, 2.0, 1.0), lambda: band_peak(FrequencyResponse(s), tip, tip, 1.0, 2.0, "jerk"),
                lambda: damping_from_width(2.0, 1.0), lambda: damping_from_width(1.0, 2.0, "dry"), lambda: separation([], [1.0]),
                lambda: resonances(FrequencyResponse(s, ratios=0.01), tip, tip, 0.1 * w, 0.5 * w)):
        with pytest.raises(ValueError):
            bad()
    assert separation([10.0, 25.0, 40.0], [20.0, 38.0]) == [(1, 0.25), (2, 40.0 / 38.0 - 1.0)]
