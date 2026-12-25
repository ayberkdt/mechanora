"""Cost of the finite-strain material laws (docs/foundations/prereg/SE6_finite_kernel.md, FK1-FK6)."""
from __future__ import annotations

import time
from typing import Any

import numpy as np
import pytest

import toporlogy.core.finite_plasticity as fp
from toporlogy.core import tensor as T
from toporlogy.core.constitutive import InadmissibleState, Kinematics, MaterialRequest, TimeStep
from toporlogy.core.finite_plasticity import FiniteGTNHencky, FiniteJ2Hencky, FinitePerzynaHencky
from toporlogy.core.finite_viscoelastic import _PDEV, FiniteMaxwellHencky
from toporlogy.core.hyperelastic import MooneyRivlin
from toporlogy.core.spectral import (SPECTRAL_FUNCTIONS, spectral_frechet, spectral_function,
                                     spectral_function_with_derivative)
from toporlogy.core.viscoelastic import WLFShift

K, G, SY = 160e9, 80e9, 400e6                               # synthetic metal [Pa]
KR, GR = 1e9, 1e6                                           # synthetic rubber
STEP = MaterialRequest(energy=True, tangent=True, step=TimeStep(0.0, 0.05))
LAWS: dict[str, tuple[Any, float]] = {
    "finite J2": (FiniteJ2Hencky(K, G, SY, hardening=2e9, saturation_stress=1.4 * SY, saturation_rate=30.0), 0.01),
    "finite Perzyna": (FinitePerzynaHencky(K, G, SY, 2e9, 1.0, SY, 5.0), 0.01),
    "finite GTN": (FiniteGTNHencky(K, G, SY, 1.5, 1.0, 2.25, 0.02), 0.008),
    "finite Maxwell": (FiniteMaxwellHencky(MooneyRivlin(0.4 * GR, 0.1 * GR, KR), [GR, 0.5 * GR],
                                           [0.2 * GR, 1.0 * GR]), 0.3)}


def _states(name: str, n: int, seed: int = 0) -> tuple[Any, np.ndarray, dict[str, np.ndarray]]:
    """The law, deformation gradients of a second step and the state after a first one."""
    law, amp = LAWS[name]
    rng = np.random.default_rng(seed)
    H1, H2 = (rng.normal(size=(n, 3, 3)) for _ in range(2))
    scale = amp * rng.uniform(0.05, 1.0, n)[:, None, None] / 3.0
    F1 = np.eye(3) + scale * H1
    first = law.update(F1, law.initial_state(n), STEP)
    return law, F1 + 0.6 * scale * H2, first.trial_state


def _log_frechet(A: np.ndarray) -> np.ndarray:
    L = np.empty((len(A), 3, 3, 3, 3))
    for a, b in T.VOIGT_3D:
        E = np.zeros((3, 3))
        E[a, b] = E[b, a] = 1.0
        d = spectral_frechet(A, np.broadcast_to(E, A.shape), "log")
        if a == b:
            L[:, :, :, a, a] = d
        else:
            L[:, :, :, a, b] = L[:, :, :, b, a] = 0.5 * d
    return L


def _previous(law: Any, F: np.ndarray, st: dict[str, np.ndarray], geometric: bool = True) -> dict[str, Any]:
    """The update as it was before this slice (stress, state, energy, dissipation, tangent)."""
    n = len(F)
    Finv = np.linalg.inv(F)
    Ft = np.swapaxes(F, 1, 2)
    if isinstance(law, FiniteMaxwellHencky):
        J = np.linalg.det(F)
        S_eq, C4, psi, _ = law.eq.response(Ft @ F, J, tangent=True)
        tau_br, dtau, energy, diss = np.zeros((n, 3, 3)), np.zeros((n, 3, 3, 3, 3)), np.array(psi, float).copy(), np.zeros(n)
        Fv = np.empty_like(st["Fv"])
        for i, mu in enumerate(law.mu):
            Fvi = st["Fv"][:, i]
            inv = np.linalg.inv(Fvi)
            Fe = F @ inv
            be = Fe @ np.swapaxes(Fe, 1, 2)
            be = 0.5 * (be + np.swapaxes(be, 1, 2))
            e = 0.5 * spectral_function(be, "log")
            dxi = np.full(n, STEP.step.dt if STEP.step is not None else 0.0)
            fac = 1.0 / (1.0 + dxi / law.tau[i])
            de = e - (np.trace(e, axis1=-2, axis2=-1) / 3.0)[..., None, None] * np.eye(3)
            dev = fac[:, None, None] * de
            tau_i, dv = 2.0 * mu * dev, (1.0 - fac)[:, None, None] * de
            Fv[:, i] = np.linalg.solve(Fe, spectral_function(0.5 * (dv + np.swapaxes(dv, 1, 2)), "exp") @ F)
            tau_br += tau_i
            energy += mu * np.einsum("nij,nij->n", dev, dev)
            diss += dxi / (2.0 * law.eta[i]) * np.einsum("nij,nij->n", tau_i, tau_i)
            Gm = np.einsum("nijkl,nklmq->nijmq", (2.0 * mu * fac)[:, None, None, None, None] * _PDEV, _log_frechet(be))
            Y = np.linalg.solve(Fvi, np.swapaxes(inv, 1, 2)) @ Ft
            dtau += np.einsum("nijaq,nbq->nijab", Gm, Y)
        A = (np.einsum("ik,nLJ->niJkL", np.eye(3), S_eq) + np.einsum("niM,nMJNL,nkN->niJkL", F, C4, F)
             + np.einsum("nikab,nJk->niJab", dtau, Finv) - np.einsum("nik,nbk,nJa->niJab", tau_br, Finv, Finv))
        P = (F @ S_eq @ Ft + tau_br) @ np.swapaxes(Finv, 1, 2)
        return {"P": P, "A": A, "state": {"Fv": Fv}, "energy": energy, "dissipation": diss}
    Fp_n = st["Fp"]
    inv = np.linalg.inv(Fp_n)
    Fe = F @ inv
    be = Fe @ np.swapaxes(Fe, 1, 2)
    be = 0.5 * (be + np.swapaxes(be, 1, 2))
    zero = {"plastic_strain": np.zeros((n, 3, 3)), "alpha": st["p"], **{k: st[k] for k in law.extra_state}}
    ss = law.small.update(0.5 * spectral_function(be, "log"), zero, STEP)
    dep = ss.trial_state["plastic_strain"]
    Fp = np.linalg.solve(Fe, spectral_function(0.5 * (dep + np.swapaxes(dep, 1, 2)), "exp") @ F)
    elastic = ss.diagnostics["plastic"] == 0.0
    Fp[elastic] = Fp_n[elastic]
    Gm = np.einsum("nijkl,nklmq->nijmq", T.stiffness_to_tensor(ss.tangent), _log_frechet(be))
    dtau = np.einsum("nijaq,nbq->nijab", Gm, np.linalg.solve(Fp_n, np.swapaxes(inv, 1, 2)) @ Ft)
    A = np.einsum("nikab,nJk->niJab", dtau, Finv)
    if geometric:
        A = A - np.einsum("nik,nbk,nJa->niJab", ss.stress, Finv, Finv)
    state = {"Fp": Fp, "p": ss.trial_state["alpha"], **{k: ss.trial_state[k] for k in law.extra_state}}
    return {"P": ss.stress @ np.swapaxes(Finv, 1, 2), "A": A, "state": state, "energy": ss.energy,
            "dissipation": ss.dissipation, "plastic": 1.0 - elastic}


def _far(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).max() / np.abs(b).max())


@pytest.mark.parametrize("f", SPECTRAL_FUNCTIONS)
def test_fk1_function_and_derivative_from_one_decomposition(f: str) -> None:
    rng = np.random.default_rng(1)
    worst = 0.0
    for n in (2, 3):
        Q = np.linalg.qr(rng.normal(size=(40, n, n)))[0]
        w = rng.uniform(0.3, 3.0, (40, n))
        w[10:20, 1] = w[10:20, 0]                            # two equal
        w[20:30] = w[20:30, :1]                              # all equal
        w[30:, 1] = w[30:, 0] * (1.0 + 1e-10)                # nearly equal
        A = (Q * w[:, None, :]) @ np.swapaxes(Q, 1, 2)
        A = 0.5 * (A + np.swapaxes(A, 1, 2))
        p = 0.37 if f == "power" else None
        value, L = spectral_function_with_derivative(A, f, p)
        assert np.array_equal(value, spectral_function(A, f, p))
        for _ in range(4):
            H = rng.normal(size=(40, n, n))
            H = H + np.swapaxes(H, 1, 2)
            want = spectral_frechet(A, H, f, p)
            got = (L @ H.reshape(40, n * n, 1)).reshape(40, n, n)
            worst = max(worst, float((np.abs(got - want).max(axis=(1, 2)) / np.abs(want).max(axis=(1, 2))).max()))
    print(f"FK1 {f}: {worst:.1e}")
    assert worst <= 1e-13


@pytest.mark.parametrize("name", LAWS)
def test_fk2_against_the_previous_update(name: str) -> None:
    law, F, st = _states(name, 600)
    r, o = law.update(F, st, STEP), _previous(law, F, st)
    share = float(np.mean(o.get("plastic", np.ones(1))))
    if name in ("finite J2", "finite GTN"):
        assert 0.1 < share < 0.95                            # both branches
    assert np.array_equal(r.stress, o["P"])
    for k, v in o["state"].items():
        assert np.array_equal(r.trial_state[k], v), k
    for a, b in ((r.energy, o["energy"]), (r.dissipation, o["dissipation"])):
        assert (a is None and b is None) or np.array_equal(a, b)
    d = max(_far(r.tangent[i], o["A"][i]) for i in range(len(F)))
    print(f"FK2 {name}: tangent {d:.1e}, points with flow {100 * share:.0f} %")
    assert d <= 1e-12


@pytest.mark.parametrize("plane", ["3d", "strain"])
@pytest.mark.parametrize("name", LAWS)
def test_fk3_contract_form(name: str, plane: str) -> None:
    law, F, _ = _states(name, 200, seed=3)
    d = 3 if plane == "3d" else 2
    H = (F - np.eye(3))[:, :d, :d]
    st = law.initial_state(len(F))
    r = law.evaluate(Kinematics(H, "finite", plane), None, st, STEP)
    F3 = np.broadcast_to(np.eye(3), F.shape).copy()
    F3[:, :d, :d] += H
    o = _previous(law, F3, st)
    Finv = np.linalg.inv(F3)
    S = Finv @ o["P"]
    S = 0.5 * (S + np.swapaxes(S, 1, 2))
    C4 = np.einsum("nMi,nNk,niJkL->nMJNL", Finv, Finv, o["A"] - np.einsum("ik,nLJ->niJkL", np.eye(3), S))
    C4 = 0.5 * (C4 + np.swapaxes(C4, 1, 2))
    C6 = T.tensor_to_stiffness(0.5 * (C4 + np.swapaxes(C4, 3, 4)))
    pairs = T.VOIGT_3D if d == 3 else [(0, 0), (1, 1), (0, 1)]
    if d == 2:
        C6 = C6[:, [0, 1, 5]][:, :, [0, 1, 5]]
    assert np.array_equal(r.stress, np.stack([S[:, i, j] for i, j in pairs], 1))
    far = max(_far(r.tangent[i], C6[i]) for i in range(len(F)))
    print(f"FK3 {name} {plane}: {far:.1e}")
    assert far <= 1e-12


def _blocks(monkeypatch: pytest.MonkeyPatch, exact: bool) -> float:
    """Largest relative difference between evaluations in blocks of 100 and 7 points and in one block."""
    n = 230
    shifted = FiniteMaxwellHencky(MooneyRivlin(0.4 * GR, 0.1 * GR, KR), [GR], [0.5 * GR], WLFShift(300.0, 8.0, 100.0))
    temperature = np.linspace(290.0, 340.0, n)
    warm = MaterialRequest(energy=True, tangent=True, step=TimeStep(0.0, 0.05, temperature, temperature - 5.0))
    worst = 0.0

    def same(a: Any, b: Any) -> None:
        nonlocal worst
        assert (a is None) == (b is None)
        if a is not None:
            assert a.shape == b.shape
            worst = max(worst, float(np.abs(a - b).max()) / max(float(np.abs(b).max()), 1e-300))
            assert not exact or np.array_equal(a, b)
    for name in LAWS:
        law, F, st = _states(name, n, seed=5)
        kin = Kinematics(F - np.eye(3), "finite")
        cases = [(law, st, STEP)] + ([(shifted, shifted.initial_state(n), warm)] if name == "finite Maxwell" else [])
        for model, state, req in cases:
            monkeypatch.setattr(fp, "POINTS", 4096)
            whole = model.evaluate(kin, None, state, req)
            for size in (100, 7):
                monkeypatch.setattr(fp, "POINTS", size)
                r = model.evaluate(kin, None, state, req)
                for f in ("stress", "tangent", "energy", "dissipation"):
                    same(getattr(r, f), getattr(whole, f))
                assert r.trial_state.keys() == whole.trial_state.keys() and r.diagnostics.keys() == whole.diagnostics.keys()
                for k in r.trial_state:
                    same(r.trial_state[k], whole.trial_state[k])
                assert all(r.diagnostics[k].shape == whole.diagnostics[k].shape for k in r.diagnostics)
    return worst


@pytest.mark.rounding_level
@pytest.mark.xfail(strict=True, reason="pre-registered FK4 failed on the first run (24 Dec 2026): bit-for-bit equality between "
                   "block sizes was asked for, but the vectorised log and exp of NumPy round the last entries of an "
                   "array, which do not fill a vector register, differently from the others")
def test_fk4_blocks(monkeypatch: pytest.MonkeyPatch) -> None:
    _blocks(monkeypatch, exact=True)


def test_fk4b_post_hoc_blocks_to_rounding(monkeypatch: pytest.MonkeyPatch) -> None:
    """Post hoc: the same comparison to 1e-13 (dissipation of the rate-independent laws is a difference of energies), and
    the part of FK4 that run 1 did not reach: a point that fails in a later block."""
    worst = _blocks(monkeypatch, exact=False)
    print(f"FK4b: largest difference between block sizes {worst:.1e}")
    assert worst <= 1e-13
    law, F, st = _states("finite J2", 230, seed=5)
    bad = F - np.eye(3)
    bad[-1] = -2.0 * np.eye(3)                               # det F < 0 in the last block
    monkeypatch.setattr(fp, "POINTS", 100)
    before = {k: v.copy() for k, v in st.items()}
    with pytest.raises(InadmissibleState, match="det F"):
        law.evaluate(Kinematics(bad, "finite"), None, st, STEP)
    assert all(np.array_equal(before[k], st[k]) for k in st)


def test_fk5_the_comparison_finds_a_missing_term() -> None:
    law, F, st = _states("finite J2", 300)
    r, o = law.update(F, st, STEP), _previous(law, F, st, geometric=False)
    d = max(_far(r.tangent[i], o["A"][i]) for i in range(len(F)))
    print(f"FK5: without the geometric term {d:.1e}")
    assert d > 1e-3


def test_fk6_time_per_point() -> None:
    law, F, st = _states("finite J2", 4000)

    def best(f: Any) -> float:
        t = []
        for _ in range(4):
            t0 = time.perf_counter()
            f()
            t.append(time.perf_counter() - t0)
        return min(t)
    new, old = best(lambda: law.update(F, st, STEP)), best(lambda: _previous(law, F, st))
    print(f"FK6: {1e6 * new / len(F):.1f} against {1e6 * old / len(F):.1f} us per point, {old / new:.1f} times")
    assert old >= 2.0 * new
