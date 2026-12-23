"""Heat conduction with a design-dependent temperature, then thermoelasticity. Preregistration:
docs/foundations/prereg/TMD_T4_thermomechanical.md (TM1-TM9)."""
from __future__ import annotations

import copy
from typing import Any

import numpy as np
import pytest
import torch
from scipy.integrate import trapezoid

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.fem.steady_heat import SteadyHeat, SteadyHeatPhysics
from toporlogy.fem.thermoelastic import ThermoElastic
from toporlogy.fem.thermomechanical import ThermoMechanicalPhysics
from toporlogy.fem.transient_heat import nodal_source


def nodes(d: Domain, f) -> np.ndarray:
    return np.flatnonzero(f(np.asarray(d.node_coords(), float)))


def test_tm1_clamped_bar_with_a_heat_source() -> None:
    """Bar between rigid walls that are also the heat sinks, uniform source, expansion along the bar only: T is a
    parabola and the stress is −E α mean(T − T_ref) everywhere."""
    n, L, k, q, E, a, T0, Tref = 16, 2.0, 5.0, 40.0, 3.0, 1e-3, 10.0, 4.0
    d = Domain((n, 2), h=L / n)
    ends = nodes(d, lambda X: (X[:, 0] < 1e-12) | (X[:, 0] > L - 1e-9))
    te = ThermoElastic(d, np.r_[2 * ends, 2 * nodes(d, lambda X: X[:, 1] < 1e-12) + 1], [[a, 0.0], [0.0, 0.0]], nu=0.0,
                       T_ref=Tref)
    heat = SteadyHeatPhysics(SteadyHeat(d, [(ends, T0)], []), nodal_source(d, q), conductivity=k, E0=E)
    ph = ThermoMechanicalPhysics(te, heat)
    Ea, x = torch.full((d.ne,), E, dtype=torch.float64), torch.ones(d.ne, dtype=torch.float64)
    U = ph.solve(Ea, ph.extend_loads(np.zeros(d.ndof)), x).numpy()[:, 0]
    u, T = U[: d.ndof], U[d.ndof:]
    X = np.asarray(d.node_coords(), float)
    eT = np.abs(T - T0 - q * X[:, 0] * (L - X[:, 0]) / (2 * k)).max() / T.max()
    row = np.flatnonzero(X[:, 1] < 1e-12)
    dT = T[row][np.argsort(X[row, 0])] - Tref
    mean = trapezoid(dT, dx=L / n) / L
    s = te.element_stress(Ea.numpy(), u, T)
    # σ_xx of the solution is constant; the centroid value uses the mean of the element's nodal temperatures
    es = np.abs(s[:, 0] + E * a * mean).max() / (E * a * mean)
    exact = E * a * (T0 - Tref + q * L ** 2 / (12 * k))
    print(f"\nTM1 T {eT:.1e}, stress {es:.1e} (discrete mean), {abs(-s[0, 0] / exact - 1):.1e} (exact mean)")
    assert eT <= 1e-13 and es <= 1e-12 and abs(-s[0, 0] / exact - 1) <= 5e-3 and np.abs(s[:, 1:]).max() <= 1e-12 * exact


TM2_XFAIL = pytest.mark.xfail(strict=True, reason="pre-registered TM2 FAILED in 3-D on the first run that built: the "
                              "stress response adds (1e-6 sigma_lim)^2 under the root to keep the derivative finite at "
                              "zero stress (documented), so von Mises 0 is reported as 1.0e-6 of the limit; the "
                              "threshold of 1e-9 left that out. Post hoc TM2b")


@pytest.mark.parametrize("physics", ["thermoelastic", "thermomechanical"])
@pytest.mark.parametrize("dim", [2, pytest.param(3, marks=TM2_XFAIL)])
def test_tm2_clamped_plate_stress(physics: str, dim: int) -> None:
    got, want, move = _clamped(physics, dim)
    print(f"\nTM2 {physics} {dim}-D: max von Mises / limit {got:.12g}, closed form {want:.12g}")
    assert abs(got - want) <= 1e-9 and move <= 1e-15


@pytest.mark.parametrize("physics", ["thermoelastic", "thermomechanical"])
def test_tm2b_post_hoc_hydrostatic_stress_in_3d(physics: str) -> None:
    """Post hoc: with the documented smoothing the hydrostatic state gives exactly the smoothing term."""
    got, want, move = _clamped(physics, 3)
    assert want == 0.0 and abs(got - 1e-6) <= 1e-9 and move <= 1e-15


def _clamped(physics: str, dim: int) -> tuple[float, float, float]:
    """A part fixed on its whole boundary and heated uniformly does not move; plane stress: σ = −E α ΔT/(1 − ν) in both
    directions, so von Mises has that value; 3-D: hydrostatic, von Mises 0."""
    E, nu, a, dT, lim = 2.0e5, 0.3, 1.2e-5, 80.0, 400.0
    shape = [6, 4] if dim == 2 else [4, 3, 3]
    rim = {"type": "union", "of": [{"type": "plane", "axis": ax, "at": at} for ax in "xyz"[:dim] for at in ("min", "max")]}
    point = {"type": "point", "at": ["max"] * dim}
    ph: dict[str, Any] = {"type": physics, "alpha": a}
    if physics == "thermoelastic":
        ph["delta_T"] = dT
    else:
        ph |= {"T_ref": 20.0, "heat": {"sinks": [{"where": rim, "value": 20.0 + dT}]}}
    s = build_setup({"domain": {"type": "box", "shape": shape}, "material": {"E0": E, "nu": nu}, "physics": ph,
                     "supports": [{"type": "fixed", "where": rim}],
                     "load_cases": [{"loads": [{"type": "force", "where": point, "force": [0.0] * dim}]}],
                     "chain": [{"type": "density_filter", "rmin": 1.0}], "objective": "compliance",
                     "constraints": [{"response": "volume", "upper": 1.0},
                                     {"response": {"type": "stress", "sigma_lim": lim, "q": 0.0, "aggregate": "max"},
                                      "upper": 10.0}], "optimizer": "mma"}).study
    ev = s.evaluate(np.ones(s.n_var), False)
    got = [v for k, v in ev.values.items() if "stress" in k][0]
    want = E * a * dT / (1 - nu) / lim if dim == 2 else 0.0
    return float(got), want, float(np.abs(ev.U[: s.domain.ndof]).max())


def _cfg(shape=(10, 6), **heat) -> dict[str, Any]:
    left, right = {"type": "plane", "axis": "x", "at": "min"}, {"type": "plane", "axis": "x", "at": "max"}
    return {"domain": {"type": "box", "shape": list(shape), "h": 0.5, "thickness": 0.8},
            "material": {"E0": 50.0, "nu": 0.3},
            "supports": [{"type": "fixed", "where": left}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]},
                                       "force": [0.0, -1.0]}]},
                           {"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "max"]},
                                       "force": [0.7, 0.2]}]}],
            "physics": {"type": "thermomechanical", "alpha": 4e-3, "T_ref": 280.0, "heat": {
                "conductivity": 3.0, "source_density": 6.0, "sinks": [{"where": left, "value": 300.0}],
                "surfaces": [{"where": right, "h": 0.8, "T_inf": 290.0}],
                "interface": {"h": 0.3, "T_inf": 285.0, "emissivity": 0.9, "T_env": 250.0},
                "stefan_boltzmann": 1e-9, **heat}},
            "chain": [{"type": "density_filter", "rmin": 1.5}], "objective": "compliance",
            "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 3}}


@pytest.mark.parametrize("dim", [2, 3])
def test_tm3_coupled_solution_against_scikit_fem(dim: int) -> None:
    """Random conductivity and modulus, source, sink, convection on one side: heat and elasticity assembled with
    scikit-fem (its forms, quadrature, numbering)."""
    skf = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")
    from scipy.spatial import cKDTree
    from skfem.helpers import ddot, dot, grad, sym_grad, trace, transpose

    from toporlogy.fem.steady_heat import Film, exposed_faces
    shape, h, nu, a, Tref = ((7, 5) if dim == 2 else (4, 3, 3)), 0.5, 0.3, 2e-3, 280.0
    d = Domain(shape, h=h)
    X = np.asarray(d.node_coords(), float)
    left, right = np.flatnonzero(X[:, 0] < 1e-12), np.flatnonzero(X[:, 0] > shape[0] * h - 1e-9)
    te = ThermoElastic(d, (dim * left[:, None] + np.arange(dim)).ravel(), a, nu=nu, T_ref=Tref)
    faces = exposed_faces(d, Film(0.8, 290.0, 0.0, 0.0), right, "fixed", name="right")
    heat = SteadyHeatPhysics(SteadyHeat(d, [(left, 300.0)], [faces]), nodal_source(d, 6.0), conductivity=3.0, E0=1.0)
    ph = ThermoMechanicalPhysics(te, heat)
    E = np.random.default_rng(5).uniform(0.1, 1.0, d.ne)
    F = np.zeros(d.ndof)
    F[dim * right[0] + 1] = -0.02
    U = ph.solve(torch.as_tensor(E), ph.extend_loads(F), torch.ones(d.ne, dtype=torch.float64)).numpy()[:, 0]
    axes = [np.linspace(0, n * h, n + 1) for n in shape]
    mesh = (skf.MeshQuad if dim == 2 else skf.MeshHex).init_tensor(*axes)
    e1 = skf.ElementQuad1() if dim == 2 else skf.ElementHex1()
    bt, bu = skf.Basis(mesh, e1, intorder=4), skf.Basis(mesh, skf.ElementVector(e1), intorder=4)
    node = cKDTree(X).query(mesh.p.T)[1]
    el = cKDTree(X[ph.te.enodes].mean(axis=1)).query(mesh.p[:, mesh.t].mean(axis=1).T)[1]
    Eq = E[el][:, None]
    side = skf.FacetBasis(mesh, e1, facets=mesh.facets_satisfying(lambda x: np.abs(x[0] - shape[0] * h) < 1e-9), intorder=4)
    K = skf.BilinearForm(lambda u, v, w: 3.0 * Eq * dot(grad(u), grad(v))).assemble(bt)
    K = K + skf.BilinearForm(lambda u, v, w: 0.8 * u * v).assemble(side)
    b = skf.LinearForm(lambda v, w: 6.0 * v).assemble(bt) + skf.LinearForm(lambda v, w: 0.8 * 290.0 * v).assemble(side)
    D = bt.get_dofs(lambda x: x[0] < 1e-12)
    T = skf.solve(*skf.condense(K, b, x=np.where(np.isin(np.arange(bt.N), D.all()), 300.0, 0.0), D=D))
    G, lam = 1 / (2 * (1 + nu)), nu / (1 - nu ** 2) if dim == 2 else nu / ((1 + nu) * (1 - 2 * nu))
    beta = 1 / (1 - nu) if dim == 2 else 1 / (1 - 2 * nu)
    Ku = skf.BilinearForm(lambda u, v, w: Eq * (2 * G * ddot(sym_grad(u), sym_grad(v)) + lam * trace(grad(u))
                                                * trace(grad(v)))).assemble(bu)
    fu = skf.LinearForm(lambda v, w: Eq * beta * a * (w["T"] - Tref) * trace(grad(v))).assemble(bu, T=bt.interpolate(T))
    assert transpose is not None
    j = int(np.flatnonzero(node == right[0])[0])
    fu[bu.nodal_dofs[1, j]] -= 0.02
    u = skf.solve(*skf.condense(Ku, fu, D=bu.get_dofs(lambda x: x[0] < 1e-12)))
    got = U[: d.ndof].reshape(-1, dim)[node]
    eT = np.abs(U[d.ndof:][node] - T[bt.nodal_dofs[0]]).max() / T.max()
    eu = max(float(np.abs(got[:, c] - u[bu.nodal_dofs[c]]).max()) for c in range(dim)) / np.abs(u).max()
    print(f"\nTM3 {dim}-D: T {eT:.1e}, u {eu:.1e}")
    assert eT <= 1e-10 and eu <= 1e-10


def _full() -> dict[str, Any]:
    c = _cfg()
    c["constraints"] += [
        {"response": {"type": "displacement", "where": {"type": "point", "at": ["max", "min"]}, "direction": "y"},
         "upper": 10.0},
        {"response": {"type": "stress", "sigma_lim": 5.0, "q": 0.5, "aggregate": "pnorm", "parameter": 8.0}},
        {"response": {"type": "mean_temperature"}, "upper": 1000.0},
        {"response": {"type": "peak_temperature", "T_max": 400.0}},
        {"response": "thermal_compliance", "upper": 1e6}]
    return c


def test_tm4_stress_response_equals_the_element_stress() -> None:
    s = build_setup(_full()).study
    x = np.random.default_rng(2).uniform(0.3, 1.0, s.n_var)
    ev = s.evaluate(x, False)
    ctx = s.context(torch.as_tensor(x), True)
    field = next(c.response for c in s.constraints if "stress" in c.response.name).field
    r = field.solid_ratio(ctx).numpy()
    te, nd = s.physics.te, s.domain.ndof
    for c in range(2):
        sig = te.element_stress(np.full(s.domain.ne, 50.0), ev.U[:nd, c], ev.U[nd:, 0])
        vm = np.sqrt(sig[:, 0] ** 2 - sig[:, 0] * sig[:, 1] + sig[:, 1] ** 2 + 3 * sig[:, 2] ** 2)
        assert np.abs(r[:, c] - np.sqrt(vm ** 2 + (1e-6 * 5.0) ** 2) / 5.0).max() <= 1e-12 * r.max()


def _directional(study, x: np.ndarray, h: float) -> list[tuple[str, float]]:
    v = np.random.default_rng(8).normal(size=x.size)
    ev = study.evaluate(x)

    def val(s: float) -> np.ndarray:
        e = study.evaluate(x + s * v, False)
        return np.concatenate([[e.f0], e.g])
    fd = (4 * (val(h) - val(-h)) / (2 * h) - (val(2 * h) - val(-2 * h)) / (4 * h)) / 3
    ad = np.concatenate([[ev.df0 @ v], ev.dg @ v])
    names = [study.objective.name, *(c.response.name for c in study.constraints)]
    return [(n, abs(a - b) / max(abs(b), 1e-300)) for n, a, b in zip(names, ad, fd, strict=True)]


def test_tm5_design_gradients() -> None:
    s = build_setup(_full()).study
    x = np.random.default_rng(7).uniform(0.35, 0.8, s.n_var)
    rows = _directional(s, x, 1e-3)
    print("\nTM5 " + ", ".join(f"{n} {e:.1e}" for n, e in rows))
    assert max(e for _, e in rows) <= 1e-6


def test_tm6_negative_control_without_the_temperature_path(monkeypatch: pytest.MonkeyPatch) -> None:
    s = build_setup(_full()).study
    x = np.random.default_rng(7).uniform(0.35, 0.8, s.n_var)
    full = s.evaluate(x).df0
    orig = ThermoElastic.thermal_load
    monkeypatch.setattr(ThermoElastic, "thermal_load", lambda self, E, T: orig(self, E, T.detach()))
    off = float(np.abs(s.evaluate(x).df0 - full).max() / np.abs(full).max())
    print(f"\nTM6 compliance gradient with a frozen temperature is off by {off:.2f}")
    assert off >= 1e-2


def test_tm7_uniform_temperature_equals_physics_thermoelastic() -> None:
    a = _cfg()
    left = {"type": "plane", "axis": "x", "at": "min"}
    a["physics"]["heat"] = {"sinks": [{"where": left, "value": 310.0}]}
    b = copy.deepcopy(a)
    b["physics"] = {"type": "thermoelastic", "alpha": 4e-3, "delta_T": 30.0}
    sa, sb = build_setup(a).study, build_setup(b).study
    x = np.random.default_rng(3).uniform(0.3, 1.0, sa.n_var)
    ea, eb = sa.evaluate(x), sb.evaluate(x)
    r, g = abs(ea.f0 / eb.f0 - 1), float(np.abs(ea.df0 - eb.df0).max() / np.abs(eb.df0).max())
    print(f"\nTM7 compliance {r:.1e}, gradient {g:.1e}")
    assert r <= 1e-11 and g <= 1e-9


def test_tm8_yaml_equals_python_and_units() -> None:
    c = _cfg()
    s = build_setup(c).study
    d = s.domain
    ph = s.physics
    x = np.random.default_rng(3).uniform(0.3, 1.0, s.n_var)
    ev = s.evaluate(x, False)
    Ea = s.interp(torch.as_tensor(ev.xphys)).reshape(-1)
    T = ph.heat.solve(Ea, ph.heat.state_loads, torch.as_tensor(ev.xphys.ravel()))[:, 0]
    u, _ = ph.te.displacement(Ea, T, torch.as_tensor(np.asarray(s.F)[: d.ndof, 1]))
    e = float(np.abs(np.r_[u.numpy(), T.numpy()] - ev.U[:, 1]).max() / np.abs(ev.U).max())
    al = {"units": None, "material": {"catalog": "al_6061_t6"}}
    phi = {}
    for unit in ("m", "mm"):
        m = _cfg(conductivity="@al_6061_t6.k(290 K)", source_density="5 MW/m^3", stefan_boltzmann=None,
                 surfaces=None, interface=None, sides={"h": "25 W/m^2/K", "T_inf": "293 K"},
                 sinks=[{"where": {"type": "plane", "axis": "x", "at": "min"}, "value": "20 degC"}])
        m |= {**al, "units": {"length": unit, "force": "N"},
              "domain": {"type": "box", "shape": [10, 6], "h": "5 mm", "thickness": "3 mm"}}
        m["physics"] |= {"alpha": "@al_6061_t6.alpha(293 K)", "T_ref": "293.15 K"}
        m["load_cases"] = [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]},
                                       "force": ["0 N", "-150 N"]}]}]
        st = build_setup(m).study
        phi[unit] = st.evaluate(st.default_start(), False)
    r = abs(phi["mm"].f0 / phi["m"].f0 / 1e3 - 1)
    nn = 11 * 7
    dT = float(np.abs(phi["mm"].U[-nn:] - phi["m"].U[-nn:]).max())
    print(f"\nTM8 state {e:.1e}; units: compliance {r:.1e}, temperature {dT:.1e} K, hottest {phi['m'].U[-nn:].max():.1f} K")
    assert e <= 1e-13 and r <= 1e-9 and dT <= 1e-9


def test_tm9_refusals() -> None:
    def error(**change) -> str:
        c = _cfg()
        c["physics"] = {**c["physics"], **change.pop("physics", {})}
        with pytest.raises(ConfigError) as e:
            build_setup({**c, **change})
        return str(e.value)
    left = {"type": "plane", "axis": "x", "at": "min"}
    assert "needs alpha" in error(physics={"alpha": None})
    assert "needs alpha" in error(physics={"heat": None})
    assert "unknown key" in error(physics={"heat": {"k": 1.0}})
    assert "expected {where" in error(physics={"heat": {"sinks": [{"where": left}]}})
    assert "power needs source" in error(physics={"heat": {"power": 1.0, "sinks": [{"where": left, "value": 0.0}]}})
    assert "sink" in error(physics={"heat": {"source_density": 1.0}})
    assert "one support set" in error(load_cases=[{"loads": _cfg()["load_cases"][0]["loads"]},
                                                  {"loads": _cfg()["load_cases"][0]["loads"], "supports": [
                                                      {"type": "fixed", "where": {"type": "plane", "axis": "y",
                                                                                  "at": "min"}}]}])
    d = Domain((3, 2))
    te = ThermoElastic(d, [0, 1, 2, 3, 4, 5], 1e-3)
    heat = SteadyHeatPhysics(SteadyHeat(d, [(np.array([0]), 0.0)], []), np.zeros((d.nn, 2)))
    with pytest.raises(ValueError, match="one heat load case"):
        ThermoMechanicalPhysics(te, heat)
