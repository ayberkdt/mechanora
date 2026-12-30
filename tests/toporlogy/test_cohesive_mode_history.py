"""Cohesive law with the current mode mix, mixed-mode bending, crack closure
(docs/foundations/prereg/SD4_cohesive_mode_history.md)."""
from __future__ import annotations

import functools
from typing import Any

import numpy as np
import pytest

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.fem.mesh.crack_closure import crack_closure, energy_release
from toporlogy.fem.mesh.delamination import (DCB, lefm_curve, lever_control, lever_separation_control, mmb_compliance,
                                             mmb_model, propagate_mmb)
from toporlogy.fem.mesh.jintegral import crack_mesh, domain_integrals
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem

E, NU, MM = 70e9, 0.3, 1e-3
LAM, MU = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
D2 = np.array([[LAM + 2 * MU, LAM, 0.0], [LAM, LAM + 2 * MU, 0.0], [0.0, 0.0, MU]])
SPEC = DCB(length=100 * MM, arm=1.5 * MM, a0=35 * MM, width=25 * MM)          # specimen, law and meshes of ASM_Z12
MESHES = {"coarse": (100, 2), "medium": (200, 4), "fine": (400, 8)}
GRID = (30.0 + np.arange(19)) * MM


def law(history: str = "current", **kw: Any) -> CohesiveLaw:
    v: dict[str, Any] = {"penalty": 1e15, "normal_strength": 30e6, "shear_strength": 60e6, "G_Ic": 300.0, "G_IIc": 900.0,
                         "eta": 2.25, **kw}
    return CohesiveLaw(**v, history=history)


def follow(l: CohesiveLaw, path: np.ndarray) -> tuple[dict[str, np.ndarray], list[Any]]:
    """State and updates along separations ``path`` (steps, n, 3)."""
    st, out = l.initial_state(path.shape[1]), []
    for d in path:
        out.append(l.update(d, st))
        st = out[-1].trial_state
    return st, out


# ------------------------------------------------------------------------------------------------- CM1 to CM5 law
def test_cm1_proportional_paths_are_those_of_the_frozen_law() -> None:
    rng = np.random.default_rng(0)
    old, new = law("frozen"), law()
    c = np.abs(rng.normal(size=(400, 3)))
    c /= np.linalg.norm(c, axis=1)[:, None]
    c[:, 1:] *= np.sign(rng.normal(size=(400, 2)))
    final = 2 * old.toughness(1 - c[:, 0] ** 2) / (old.K * old.onset_separation(c))
    r = np.concatenate([np.linspace(1e-3, 0.9, 40), [0.4, 0.1, 0.6], np.linspace(0.9, 1.1, 20)])
    path = r[:, None, None] * final[None, :, None] * c[None]
    (s0, u0), (s1, u1) = follow(old, path), follow(new, path)
    for a, b in zip(u0, u1, strict=True):
        assert np.abs(a.traction - b.traction).max() <= 1e-10 * old.S
        assert np.abs(a.trial_state["damage"] - b.trial_state["damage"]).max() <= 1e-10
    assert np.abs(new.cumulative_dissipation(s1) / old.cumulative_dissipation(s0) - 1).max() <= 1e-10


def _random_path(steps: int = 30, n: int = 300) -> np.ndarray:
    rng = np.random.default_rng(1)
    return np.cumsum(rng.normal(size=(steps, n, 3)) * 1.5e-6 + np.array([5e-7, 3e-7, 0.0]), axis=0)


def test_cm2_the_tangent_is_right_and_not_symmetric() -> None:
    l, h = law(), 1e-13
    st = l.initial_state(300)
    worst, asym, n = 0.0, 0.0, 0
    for d in _random_path():
        u = l.update(d, st)
        side = [[l.update(d + s * h * e, st) for s in (1, -1)] for e in np.eye(3)]
        num = np.stack([(p.traction - m.traction) / (2 * h) for p, m in side], axis=2)
        same = np.all([v.diagnostics["loading"] == u.diagnostics["loading"] for q in side for v in q], axis=0) & \
            (np.abs(d) > 2 * h).all(axis=1)
        assert u.tangent is not None
        worst = max(worst, float(np.abs(u.tangent - num)[same].max()) / l.K)
        asym = max(asym, float(np.abs(u.tangent - u.tangent.swapaxes(1, 2)).max()) / l.K)
        n += int((u.diagnostics["loading"] > 0).sum())
        st = u.trial_state
    print("CM2", worst, asym, n)
    assert worst <= 1e-5 and asym > 1e-3 and n > 100 and not l.symmetric_tangent and law("frozen").symmetric_tangent


def test_cm3_damage_and_energy_never_go_back() -> None:
    l = law()
    st = l.initial_state(300)
    for d in _random_path(60):
        u = l.update(d, st)
        assert (u.trial_state["damage"] >= st["damage"]).all() and (u.trial_state["damage"] <= 1.0).all()
        assert (u.dissipation >= 0.0).all() and (u.energy >= 0.0).all()
        st = u.trial_state


def _turning(steps: int) -> np.ndarray:
    """From mostly shear to mostly opening."""
    s = np.linspace(0, 1, steps + 1)[1:]
    return np.stack([2.2e-5 * s ** 2, 9e-6 * np.sin(2.5 * s), 0 * s], axis=1)[:, None]


def test_cm4_energy_balance_of_a_turning_path() -> None:
    l, err = law(), []
    for steps in (2000, 4000):
        path = _turning(steps)
        st, u = follow(l, path)
        t = np.array([v.traction[0] for v in u])
        dd = np.diff(np.concatenate([np.zeros((1, 3)), path[:, 0]]), axis=0)
        work = float((0.5 * (t + np.concatenate([np.zeros((1, 3)), t[:-1]])) * dd).sum())
        spent = float(l.cumulative_dissipation(st)[0])
        err.append(abs(work - float(u[-1].energy[0]) - spent) / spent)
    print("CM4", err)
    assert err[0] <= 2e-3 and err[1] <= 0.6 * err[0]


def _full_separations(n: int = 6000) -> dict[str, np.ndarray]:
    s = np.linspace(0, 1, n + 1)[1:]
    first = np.linspace(0, 3e-6, 300)
    shear_first = np.concatenate([np.stack([0 * first - 1e-8, first, 0 * first], 1),
                                  np.stack([5e-5 * s, 3e-6 + 3e-5 * s, 0 * s], 1)])[:, None]
    return {"shear, then opening": shear_first, "turning": _turning(n) * 2.0,
            "opening, then shear": np.stack([8e-6 * np.sin(1.5 * s), 6e-5 * s ** 2, 0 * s], axis=1)[:, None]}


def test_cm5b_energy_of_a_full_separation_by_quadrature() -> None:
    """Post hoc: ∫½Kλ² dd along the path (trapezoidal rule), which assumes nothing about ρ; and the control."""
    kw = {"shear_strength": 30e6 * np.sqrt(3.0)}
    l, old = law(**kw), law("frozen", **kw)
    for name, path in _full_separations(24000).items():
        st, u = follow(l, path)
        d = np.concatenate([[0.0], [v.trial_state["damage"][0] for v in u]])
        Y = 0.5 * l.K * np.concatenate([[0.0], [v.diagnostics["effective_separation"][0] for v in u]]) ** 2
        ref, got = float((0.5 * (Y[1:] + Y[:-1]) * np.diff(d)).sum()), float(l.cumulative_dissipation(st)[0])
        print("CM5b", name, got, ref, "damage", d[-1])
        assert d[-1] == 1.0 and abs(got / ref - 1) <= 0.01 and l.GIc <= got <= l.GIIc
    st, _ = follow(old, _full_separations()["shear, then opening"])
    assert abs(float(old.cumulative_dissipation(st)[0]) / old.GIIc - 1) <= 1e-9


@pytest.mark.xfail(strict=True, reason="pre-registered CM5 failed: 1.7 % > 1 % on the path that starts in shear; the "
                                       "formula takes rho = lambda0/lambda_f as equal for all mixes, but it changes by "
                                       "up to 6 % between the pure modes; see CM5b")
def test_cm5_energy_of_a_full_separation() -> None:
    kw = {"shear_strength": 30e6 * np.sqrt(3.0)}
    l, old = law(**kw), law("frozen", **kw)
    paths = _full_separations()
    for name, path in paths.items():
        st, u = follow(l, path)
        d = np.array([v.trial_state["damage"][0] for v in u])
        B = np.array([v.diagnostics["mode_mix"][0] for v in u])
        rho = l.N ** 2 / (2 * l.K * l.GIc)                                            # the same for every mix here
        w = d * rho / (1 - d * (1 - rho))
        ref = float((l.toughness(B) * np.diff(np.concatenate([[0.0], w]))).sum())
        got = float(l.cumulative_dissipation(st)[0])
        print("CM5", name, got, ref, "damage", d[-1])
        assert d[-1] == 1.0 and abs(got / ref - 1) <= 0.01 and l.GIc <= got <= l.GIIc
    st, _ = follow(old, paths["shear, then opening"])
    assert abs(float(old.cumulative_dissipation(st)[0]) / old.GIIc - 1) <= 1e-9


# ------------------------------------------------------------------------------------------------- CM6 to CM8 bending
@functools.cache
def _reference(mesh: str, alpha: float) -> dict[str, np.ndarray]:
    B = energy_release("mmb", SPEC, D2, 400, 8, GRID, alpha)["B"]
    C = mmb_compliance(SPEC, D2, law(), *MESHES[mesh], alpha, GRID)["C"]
    return {**lefm_curve(GRID, C, law().toughness(B), SPEC.width), "B": B}


def _bend(mesh: str, alpha: float, finer: int = 1, follow: bool = False) -> dict[str, Any]:
    """Load over that of fracture mechanics at every accepted step of the window a = 38 to 46 mm. ``finer``: how many
    times shorter the steps are; ``follow``: control of the local separation from the start of the growth on, so that
    the path cannot jump over a part where the lever displacement goes back."""
    cu, l = _reference(mesh, alpha), law()
    end = float(np.interp(46 * MM, cu["a"], cu["opening"]))
    model = mmb_model(SPEC, D2, l, *MESHES[mesh], alpha)
    dv = 0.025 * MM / finer
    levers = np.unique(np.append(np.arange(1, int(end / dv) + 1) * dv, end))
    step = 2.0 * l.GIc / l.N / 20.0 / finer
    if follow:
        path = lever_control(model, levers[levers < 0.8 * cu["opening"][0]])
        assert path.rejected is None
        path.switch = len(path.opening)
        path = lever_separation_control(model, end, step, path=path)
    else:
        path = propagate_mmb(model, levers, end, step)
    a = path.arrays()
    sel = cu["a"] >= 38 * MM - 1e-12
    win = (a["opening"] >= cu["opening"][sel][0]) & (a["opening"] <= end * (1 + 1e-12))
    dev = a["load"][win] / np.interp(a["opening"][win], cu["opening"][sel], cu["load"][sel]) - 1
    balance = a["work"][-1] - a["bulk_energy"][-1] - a["interface_energy"][-1] - a["dissipation_exact"][-1]
    out = {"dev": dev, "growth": a["a_sep"][-1] - SPEC.a0, "balance": abs(balance) / a["work"][-1],
           "P_max": float(a["load"].max()), "rejected": path.rejected, "B": cu["B"][5], "steps": len(a["load"])}
    print(f"MMB {mesh} alpha {alpha} finer {finer} follow {follow}: B {out['B']:.3f}, load/LEFM - 1 from "
          f"{dev.min():+.4f} to {dev.max():+.4f} at {win.sum()} steps, growth {out['growth'] / MM:.2f} mm, balance "
          f"{out['balance']:.1e}, P_max {out['P_max']:.2f} N, {out['steps']} steps, switch {path.switch}")
    return out


def _holds(r: dict[str, Any]) -> bool:
    return bool(r["rejected"] is None and np.abs(r["dev"]).max() <= 0.05 and r["growth"] >= 5 * MM and
                r["balance"] <= 0.01)


def test_cm6_mixed_mode_bending_follows_fracture_mechanics() -> None:
    assert _holds(_bend("coarse", 0.45))


@pytest.mark.slow
@pytest.mark.xfail(strict=True, reason="pre-registered CM7 failed by its energy balance alone: on the fine mesh the lever "
                                       "control jumps over a small instability, 2.4 % of the work is not accounted for; "
                                       "loads within 1.1 % of fracture mechanics. See CM7b")
def test_cm7_finer_meshes() -> None:
    m, f = _bend("medium", 0.45), _bend("fine", 0.45)
    assert _holds(m) and _holds(f) and abs(m["P_max"] / f["P_max"] - 1) <= 0.01


@pytest.mark.slow
@pytest.mark.timeout(3600)                                    # 16 and 24 min on two busy cores
def test_cm7b_finer_meshes_with_a_path_that_follows_the_crack() -> None:
    """Post hoc: the same criterion, with control of the local separation from the start of the growth."""
    m, f = _bend("medium", 0.45, follow=True), _bend("fine", 0.45, follow=True)
    assert _holds(m) and _holds(f) and abs(m["P_max"] / f["P_max"] - 1) <= 0.01


@pytest.mark.slow
@pytest.mark.parametrize("alpha", [
    pytest.param(0.35, marks=pytest.mark.xfail(strict=True, reason=(
        "pre-registered CM8 failed at this ratio by its energy balance alone: 1.09 % > 1 %, the error of the trapezoidal "
        "rule over the steps; loads within 3.7 % of fracture mechanics. See CM8b"))), 0.60, 0.80])
def test_cm8_other_mode_ratios(alpha: float) -> None:
    assert _holds(_bend("medium", alpha))


@pytest.mark.slow
def test_cm8b_the_first_ratio_with_steps_half_as_long() -> None:
    """Post hoc: the same criterion; the balance error falls by the factor of four of the rule."""
    assert _holds(_bend("medium", 0.35, finer=2))


# ------------------------------------------------------------------------------------------------- CM9 crack closure
@pytest.mark.parametrize("specimen, alpha", [("dcb", None), ("enf", None), ("mmb", 0.45), ("mmb", 0.8)])
@pytest.mark.parametrize("element", ["Q9", "Q4"])
def test_cm9a_crack_closure_against_the_compliance(specimen: str, alpha: float | None, element: str) -> None:
    r = energy_release(specimen, SPEC, D2, 200, 4, np.array([34.0, 35.0, 36.0]) * MM, alpha, element)
    G = (r["C"][2] - r["C"][0]) / (2 * MM) / (2 * SPEC.width)
    got = float(r["G_I"][1] + r["G_II"][1])
    print("CM9a", specimen, alpha, element, got / G - 1, "B", r["B"][1])
    assert abs(got / G - 1) <= 0.01
    if specimen != "mmb":
        assert abs(r["B"][1] - (specimen == "enf")) <= 1e-6


@pytest.mark.parametrize("specimen, alpha", [("dcb", None), ("mmb", 0.45)])
def test_cm9b_crack_closure_against_the_j_integral(specimen: str, alpha: float | None) -> None:
    a, h = SPEC.a0, SPEC.arm
    r = energy_release(specimen, SPEC, D2, 400, 8, [a], alpha)
    mesh = crack_mesh(rectangle(800, 16, SPEC.length, 2 * h, element="Q9"), (a, h), 1e-9)
    prob = ElasticProblem(mesh, D2, thickness=SPEC.width)

    def node(x: float, y: float) -> int:
        return int(np.argmin(np.linalg.norm(mesh.points - [x, y], axis=1)))
    F = np.zeros(prob.ndof)
    if specimen == "dcb":                                                             # unit forces apart, rigid body held
        up, low, far = node(0, 1.5 * h), node(0, 0.5 * h), node(SPEC.length, h)
        F[2 * up + 1], F[2 * low + 1] = 1.0, -1.0
        held = [2 * low, 2 * low + 1, 2 * far + 1]
    else:
        assert alpha is not None
        F[2 * node(0, 1.5 * h) + 1], F[2 * node(SPEC.length / 2, 2 * h) + 1] = alpha, -1.0
        held = [2 * node(0, 0.5 * h) + 1, 2 * node(SPEC.length / 2, 2 * h), 2 * node(SPEC.length, 0.0) + 1]
    u = prob.solve(F, Dirichlet([(np.array(held), np.zeros(len(held)))])).u[:, 0]
    res = domain_integrals(prob, u, (a, h), (1.0, 0.0), 0.25 * MM, 1.0 * MM, E, NU, "strain")
    assert res.K_I is not None and res.K_II is not None
    B = res.K_II ** 2 / (res.K_I ** 2 + res.K_II ** 2)
    print("CM9b", specimen, "J/closure - 1", res.J / float(r["G_I"][0] + r["G_II"][0]) - 1, "B", B, r["B"][0])
    assert abs(res.J / float(r["G_I"][0] + r["G_II"][0]) - 1) <= 0.01 and abs(B - r["B"][0]) <= 0.01


# ------------------------------------------------------------------------------------------------- CM10 refusals
def test_cm10_refusals() -> None:
    with pytest.raises(ValueError, match="history"):
        law("latest")
    with pytest.raises(ValueError, match="specimen"):
        energy_release("cls", SPEC, D2, 20, 2, [35 * MM])
    with pytest.raises(ValueError, match="alpha belongs"):
        energy_release("dcb", SPEC, D2, 20, 2, [35 * MM], alpha=0.5)
    with pytest.raises(ValueError, match="alpha belongs"):
        energy_release("mmb", SPEC, D2, 20, 2, [35 * MM])
    P = np.array([[0.0, 0], [1, 0], [2, 0], [0, 0], [1, 0], [2, 0]])
    faces = np.array([[0, 1], [1, 2]]), np.array([[3, 4], [4, 5]])
    with pytest.raises(ValueError, match="between two faces"):
        crack_closure(P, *faces, np.zeros(12), np.zeros(12), 0.5)
    P[[2, 5], 0] = 3.0
    with pytest.raises(ValueError, match="same length"):
        crack_closure(P, *faces, np.zeros(12), np.zeros(12), 1.0)
