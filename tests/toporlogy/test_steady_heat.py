"""Steady heat conduction with convecting and radiating surfaces (``toporlogy.fem.steady_heat``, physics
``heat_conduction``). Checks SH1-SH14 of docs/foundations/prereg/TMD_T1_steady_heat.md (thresholds committed before the
first run). All numbers are synthetic, not material data.

References independent of the production code: closed forms (rod, fin), ``scipy.integrate.solve_bvp`` for the radiating
fin, scikit-fem (its own mesh, elements, forms and quadrature, with a Newton loop written here), a transcription of
the heat-conduction variant of the 99-line code (from memory, text not re-read)."""
from __future__ import annotations

import copy

import numpy as np
import pytest
import torch

import toporlogy as T
from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.design.interp import SIMP
from toporlogy.fem.steady_heat import (STEFAN_BOLTZMANN, Film, HeatConvergenceError, SteadyHeat, SteadyHeatPhysics,
                                       exposed_faces, interface_faces, plate_sides)
from toporlogy.fem.transient_heat import nodal_source
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.study import Study
from toporlogy.optimization.thermal import MeanTemperature, TemperatureRatio, ThermalCompliance

K, HC, EPS = 7.0, 35.0, 0.8


def plane(d: T.Domain, axis: int, at: str) -> np.ndarray:
    X = d.node_coords()[:, axis]
    end = X.min() if at == "min" else X.max()
    return np.flatnonzero(end == X)


def unit_flux(d: T.Domain, nodes: np.ndarray) -> np.ndarray:
    """Consistent nodal load of a unit heat flux into the exposed faces on ``nodes``: the residual of a film with
    h = 1, T_inf = −1 at T = 0."""
    f = exposed_faces(d, Film(h=1.0, T_inf=-1.0), nodes, "fixed")
    m = SteadyHeat(d, [(nodes, 0.0)], [f])
    q = np.zeros(d.nn)
    np.add.at(q, f.nodes.ravel(), m.face_residual(f, np.zeros(d.nn)).ravel())
    return q


def area(d: T.Domain) -> float:
    return d.h * d.shape[1] * (d.thickness if d.dim == 2 else d.h * d.shape[2])


SHAPES = [(10, 3), (8, 3, 2)]


# ------------------------------------------------------------------------------------------------ closed forms
@pytest.mark.parametrize("shape", SHAPES)
def test_sh1_bar_between_two_sinks(shape) -> None:
    d = T.Domain(shape, h=0.1, thickness=0.3) if len(shape) == 2 else T.Domain(shape, h=0.1)
    m = SteadyHeat(d, [(plane(d, 0, "min"), 400.0), (plane(d, 0, "max"), 300.0)])
    Tn = m.solve_numpy(np.full(d.n_active, K), np.zeros(0), np.zeros(d.nn))[:, 0]
    L = d.h * shape[0]
    ex = 400.0 - 100.0 * d.node_coords()[:, 0] / L
    e = np.abs(Tn - ex).max() / 100.0
    b = m.balance(np.full(d.n_active, K), np.zeros(0), Tn, np.zeros(d.nn))
    q = K * area(d) * 100.0 / L
    R = m._residual(np.full(d.n_active, K), [], Tn, np.zeros(d.nn))[0]
    hot = R[plane(d, 0, "min")].sum()
    print(f"SH1 {shape}: |T - exact| {e:.2e} dT, hot-end heat {hot / q - 1:.2e}, balance {b.residual / q:.2e}")
    assert e <= 1e-12 and abs(hot / q - 1) <= 1e-12 and abs(b.residual) <= 1e-11 * q


@pytest.mark.parametrize("shape", SHAPES)
@pytest.mark.parametrize("kind", ["convection", "radiation", "both"])
def test_sh2_sh3_rod_with_a_cooled_end(shape, kind) -> None:
    d = T.Domain(shape, h=0.1)
    film = {"convection": Film(h=HC, T_inf=290.0), "radiation": Film(emissivity=EPS, T_env=250.0),
            "both": Film(h=HC, T_inf=290.0, emissivity=EPS, T_env=250.0)}[kind]
    m = SteadyHeat(d, [], [exposed_faces(d, film, plane(d, 0, "max"), "fixed")])
    q, L = 3000.0, d.h * shape[0]
    Q = q * unit_flux(d, plane(d, 0, "min"))
    Tn = m.solve_numpy(np.full(d.n_active, K), np.ones(m.n_weights), Q)[:, 0]
    if kind == "convection":
        end = 290.0 + q / HC
    elif kind == "radiation":
        end = (250.0 ** 4 + q / (EPS * STEFAN_BOLTZMANN)) ** 0.25
    else:
        from scipy.optimize import brentq
        end = brentq(lambda t: HC * (t - 290.0) + EPS * STEFAN_BOLTZMANN * (t ** 4 - 250.0 ** 4) - q, 250.0, 1000.0,
                     xtol=1e-13, rtol=1e-15)
    ex = end + q * (L - d.node_coords()[:, 0]) / K
    e = np.abs(Tn - ex).max() / ex.max()
    print(f"SH2/3 {shape} {kind}: end {end:.6f} K, max relative error {e:.2e}, Newton {m.last_iterations}")
    assert e <= 1e-10


def fin(n: int, film: Film, Tb: float, L: float = 0.12, t: float = 0.004, k: float = 40.0) -> tuple[np.ndarray, np.ndarray]:
    d = T.Domain((n, 1), h=L / n, thickness=t)
    m = SteadyHeat(d, [(plane(d, 0, "min"), Tb)], [plate_sides(d, film)])
    Tn = m.solve_numpy(np.full(d.n_active, k), np.ones(m.n_weights), np.zeros(d.nn))[:, 0]
    X = d.node_coords()
    row = X[:, 1] == 0.0
    return X[row, 0], Tn[row]


def rates(e: list[float]) -> list[float]:
    return [float(np.log2(a / b)) for a, b in zip(e[:-1], e[1:], strict=True)]


def test_sh4_convecting_fin_converges_to_the_closed_form() -> None:
    L, t, k, h, Tb, Ti = 0.12, 0.004, 40.0, 25.0, 400.0, 300.0
    M = np.sqrt(2.0 * h / (k * t))
    e = []
    for n in (10, 20, 40):
        x, Tn = fin(n, Film(h=h, T_inf=Ti), Tb)
        e.append(float(np.abs(Tn - (Ti + (Tb - Ti) * np.cosh(M * (L - x)) / np.cosh(M * L))).max() / (Tb - Ti)))
    r = rates(e)
    print(f"SH4 mL = {M * L:.3f}: errors {[f'{v:.3e}' for v in e]}, rates {[f'{v:.3f}' for v in r]}")
    assert all(1.9 <= v <= 2.1 for v in r) and e[-1] <= 3e-4


def test_sh5_radiating_fin_converges_to_the_boundary_value_problem() -> None:
    """Reference: shooting on the base slope with DOP853 (the registered solve_bvp stopped at its node limit in run 1,
    before any comparison; the thresholds are unchanged)."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    L, t, k, Tb, Te = 0.12, 0.004, 40.0, 600.0, 200.0
    c = 2.0 * EPS * STEFAN_BOLTZMANN / (k * t)

    def shoot(slope: float, dense: bool = False):
        return solve_ivp(lambda x, y: [y[1], c * (y[0] ** 4 - Te ** 4)], (0.0, L), [Tb, slope], method="DOP853",
                         rtol=1e-12, atol=1e-10, dense_output=dense)
    s0 = brentq(lambda s: shoot(s).y[1, -1], -6000.0, -1000.0, xtol=1e-9, rtol=1e-14)
    sol = shoot(s0, True)
    e = []
    for n in (10, 20, 40):
        x, Tn = fin(n, Film(emissivity=EPS, T_env=Te), Tb)
        e.append(float(np.abs(Tn - sol.sol(x)[0]).max() / Tb))
    r = rates(e)
    print(f"SH5 tip {sol.y[0, -1]:.4f} K: errors {[f'{v:.3e}' for v in e]}, rates {[f'{v:.3f}' for v in r]}")
    assert all(1.9 <= v <= 2.1 for v in r) and e[-1] <= 3e-4


# ------------------------------------------------------------------------------------------------ independent codes
def skfem_solution(d: T.Domain, k: np.ndarray, src: float, sink: float, film: Film) -> tuple[np.ndarray, np.ndarray]:
    """(points, temperatures) of −∇·(k∇T) = src, T = sink on x = min, the film on x = max and on y = max."""
    fem = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")
    from skfem.helpers import dot, grad
    ax = [np.linspace(0.0, d.h * n, n + 1) for n in d.shape]
    mesh = (fem.MeshQuad if d.dim == 2 else fem.MeshHex).init_tensor(*ax)
    el = fem.ElementQuad1() if d.dim == 2 else fem.ElementHex1()
    V = fem.Basis(mesh, el, intorder=4)
    facets = mesh.facets_satisfying(lambda x: np.isclose(x[0], ax[0][-1]) | np.isclose(x[1], ax[1][-1]),
                                    boundaries_only=True)
    G = fem.FacetBasis(mesh, el, facets=facets, intorder=6)
    cen = mesh.p[:, mesh.t].mean(axis=1)
    ijk = np.floor(cen / d.h).astype(int)
    ke = k.reshape(d.shape)[tuple(ijk)]
    t = d.thickness if d.dim == 2 else 1.0
    A = fem.BilinearForm(lambda u, v, w: w["k"] * dot(grad(u), grad(v))).assemble(V, k=V.zero_w() + ke[:, None] * t)
    b = fem.LinearForm(lambda v, w: src * t * v).assemble(V)
    s = STEFAN_BOLTZMANN * film.emissivity
    dofs = V.get_dofs(lambda x: np.isclose(x[0], 0.0)).all()
    u = np.full(V.N, max(sink, film.T_inf, film.T_env) + 50.0)
    u[dofs] = sink
    free = np.setdiff1d(np.arange(V.N), dofs)
    import scipy.sparse.linalg as spla
    for _ in range(60):
        Th = G.interpolate(u)
        r = fem.LinearForm(lambda v, w: t * (film.h * (w["T"] - film.T_inf) + s * (w["T"] ** 4 - film.T_env ** 4)) * v
                           ).assemble(G, T=Th)
        J = fem.BilinearForm(lambda p, v, w: t * (film.h + 4 * s * w["T"] ** 3) * p * v).assemble(G, T=Th)
        R = A @ u + r - b
        if np.abs(R[free]).max() <= 1e-12 * max(np.abs(b).max(), np.abs(r).max()):
            break
        u[free] -= spla.spsolve((A + J).tocsr()[free][:, free].tocsc(), R[free])
    return mesh.p.T, u


@pytest.mark.parametrize("shape", [(12, 7), (6, 4, 3)])
def test_sh6_equals_scikit_fem_with_convection_and_radiation(shape) -> None:
    d = T.Domain(shape, h=0.05, thickness=0.02) if len(shape) == 2 else T.Domain(shape, h=0.05)
    k = 1.0 + 9.0 * np.random.default_rng(3).random(d.n_active)
    film = Film(h=12.0, T_inf=280.0, emissivity=0.7, T_env=230.0)
    src, sink = 4.0e4, 310.0
    X = d.node_coords()
    faces = [exposed_faces(d, film, plane(d, 0, "max"), "fixed"), exposed_faces(d, film, plane(d, 1, "max"), "fixed")]
    m = SteadyHeat(d, [(plane(d, 0, "min"), sink)], faces)
    Tn = m.solve_numpy(k, np.ones(m.n_weights), nodal_source(d, src))[:, 0]
    pts, u = skfem_solution(d, k, src, sink, film)
    key = lambda P: [tuple(np.rint(p / d.h).astype(int)) for p in P]  # noqa: E731
    ref = dict(zip(key(pts), u, strict=True))
    e = max(abs(Tn[i] - ref[p]) for i, p in enumerate(key(X))) / np.abs(u).max()
    print(f"SH6 {shape}: T in [{Tn.min():.2f}, {Tn.max():.2f}] K, max relative difference to scikit-fem {e:.2e}")
    assert e <= 1e-9


def toph(nelx: int, nely: int, x: np.ndarray, penal: float) -> tuple[float, np.ndarray]:
    """Objective and sensitivity of the heat-conduction variant of the 99-line code (transcribed from memory):
    uniform nodal heat 0.01, sink in the middle of the left edge, conductivity 0.001 + 0.999 x^p."""
    KE = np.array([[4, -1, -2, -1], [-1, 4, -1, -2], [-2, -1, 4, -1], [-1, -2, -1, 4]]) / 6.0
    n = (nelx + 1) * (nely + 1)
    A = np.zeros((n, n))
    ed = {}
    for ex in range(nelx):
        for ey in range(nely):
            n1, n2 = (nely + 1) * ex + ey, (nely + 1) * (ex + 1) + ey
            e = np.array([n1, n2, n2 + 1, n1 + 1])
            ed[ex, ey] = e
            A[np.ix_(e, e)] += (0.001 + 0.999 * x[ey, ex] ** penal) * KE
    F = np.full(n, 0.01)
    fixed = np.arange(nely // 2 - nely // 20, nely // 2 + nely // 20 + 1, 2)
    free = np.setdiff1d(np.arange(n), fixed)
    U = np.zeros(n)
    U[free] = np.linalg.solve(A[np.ix_(free, free)], F[free])
    c, dc = 0.0, np.zeros_like(x)
    for (ex, ey), e in ed.items():
        w = U[e] @ KE @ U[e]
        c += (0.001 + 0.999 * x[ey, ex] ** penal) * w
        dc[ey, ex] = -0.999 * penal * x[ey, ex] ** (penal - 1) * w
    return c, dc


def test_sh7_objective_and_sensitivity_of_the_99_line_heat_code() -> None:
    nx, ny = 20, 20
    x = np.random.default_rng(5).uniform(0.1, 1.0, (nx, ny))
    c, dc = toph(nx, ny, x.T, 3.0)                            # toph: rows = y (its y axis points down; same problem)
    d = T.Domain((nx, ny), h=1.0)
    X = d.node_coords()
    rows = np.arange(ny // 2 - ny // 20, ny // 2 + ny // 20 + 1, 2)
    sinks = np.flatnonzero((X[:, 0] == 0) & np.isin(X[:, 1], rows))
    ph = SteadyHeatPhysics(SteadyHeat(d, [(sinks, 0.0)]), np.full(d.nn, 0.01))
    xt = torch.tensor(x.ravel(), requires_grad=True)
    E = SIMP(d, E0=1.0, penal=3.0, emin_ratio=1e-3)(xt.reshape(d.shape))
    U = ph.solve(E.reshape(-1), ph.state_loads, xt)
    J = (torch.as_tensor(ph.state_loads) * U).sum()
    (g,) = torch.autograd.grad(J, xt)
    ec, eg = abs(float(J) / c - 1), np.abs(g.numpy().reshape(nx, ny) - dc.T).max() / np.abs(dc).max()
    print(f"SH7 objective {float(J):.8f}, relative difference {ec:.2e}; sensitivity {eg:.2e}")
    assert ec <= 1e-11 and eg <= 1e-10


# ------------------------------------------------------------------------------------------------ design dependence
def cooled_study(shape: tuple[int, ...], rule: str, objective) -> Study:
    d = T.Domain(shape, h=0.01, thickness=0.004) if len(shape) == 2 else T.Domain(shape, h=0.01)
    faces = [exposed_faces(d, Film(h=50.0, T_inf=300.0, emissivity=0.9, T_env=280.0), plane(d, 1, "max")),
             interface_faces(d, Film(h=80.0, T_inf=295.0, emissivity=0.5, T_env=260.0), rule, outer=True)]
    if len(shape) == 2:
        faces.append(plate_sides(d, Film(h=20.0, T_inf=298.0, emissivity=0.3, T_env=250.0)))
    m = SteadyHeat(d, [(plane(d, 0, "min")[:3], 320.0)], faces)
    Q = nodal_source(d, 2.0e5)
    Q[plane(d, 0, "max")] += 0.5
    ph = SteadyHeatPhysics(m, np.column_stack([Q, 0.4 * Q]), conductivity=30.0)
    chain = T.standard_chain(d, rmin=1.5)
    return Study(d, ph, ph.state_loads, chain, T.SIMP(d, penal=3.0, emin_ratio=1e-3), objective(d),
                 [T.Constraint(T.Volume(), 0.5)], T.MMA())


OBJECTIVES = {
    "thermal_compliance": lambda d: ThermalCompliance(),
    "mean_temperature": lambda d: MeanTemperature(plane(d, 0, "max")),
    "peak_temperature": lambda d: Aggregated(TemperatureRatio(d, 700.0), "pnorm", 8.0),
    "peak_relaxed": lambda d: Aggregated(TemperatureRatio(d, 700.0, q=0.5), "ks", 20.0),
}


def richardson(study: Study, x: np.ndarray, i: int, h: float = 1e-3) -> float:
    def f(s: float) -> float:
        y = x.copy()
        y[i] += s
        return study.evaluate(y, gradients=False).f0
    d1 = (f(h) - f(-h)) / (2 * h)
    d2 = (f(2 * h) - f(-2 * h)) / (4 * h)
    return (4 * d1 - d2) / 3


@pytest.mark.parametrize("name", sorted(OBJECTIVES))
@pytest.mark.parametrize(("shape", "rule"), [((9, 6), "difference"), ((9, 6), "product"), ((5, 4, 3), "difference")])
def test_sh8_design_gradient_against_finite_differences(shape, rule, name) -> None:
    study = cooled_study(shape, rule, OBJECTIVES[name])
    rng = np.random.default_rng(11)
    x = rng.uniform(0.25, 0.9, study.n_var)
    g = study.evaluate(x).df0
    idx = rng.choice(study.n_var, 5, replace=False)
    e = max(abs(g[i] - richardson(study, x, int(i))) for i in idx) / np.abs(g).max()
    print(f"SH8 {shape} {rule} {name}: max |grad - FD| / max|grad| = {e:.2e}")
    assert e <= 1e-6


def test_sh9_negative_control_without_the_interface_derivative() -> None:
    study = cooled_study((9, 6), "difference", OBJECTIVES["thermal_compliance"])
    x = np.random.default_rng(11).uniform(0.25, 0.9, study.n_var)
    g = study.evaluate(x).df0
    m = study.physics.model
    keep = m.weights
    m.weights = lambda xa: keep(xa.detach())                     # the state is right, dg/dw is cut
    try:
        cut = study.evaluate(x).df0
    finally:
        del m.weights
    e = np.abs(cut - g).max() / np.abs(g).max()
    print(f"SH9 gradient without dg/dw is off by {e:.2e}")
    assert e >= 1e-2


@pytest.mark.parametrize("shape", [(14, 9), (6, 5, 4)])
def test_sh10_interface_area_of_a_binary_design_is_the_exposed_area(shape) -> None:
    d = T.Domain(shape, h=0.5, thickness=2.0) if len(shape) == 2 else T.Domain(shape, h=0.5)
    x = np.random.default_rng(2).random(shape) > 0.45
    A = d.h * d.thickness if d.dim == 2 else d.h ** 2
    inner = sum(int((np.diff(x.astype(int), axis=k) != 0).sum()) for k in range(d.dim))
    pad = np.pad(x, 1)
    total = sum(int((np.diff(pad.astype(int), axis=k) != 0).sum()) for k in range(d.dim))
    xt = torch.as_tensor(x.ravel().astype(float))
    for rule in ("difference", "product"):
        for outer, want in ((False, inner), (True, total)):
            f = interface_faces(d, Film(h=1.0), rule, outer)
            assert float(f.weights(xt).sum()) * f.area == want * A, (rule, outer)
    full = exposed_faces(d, Film(h=1.0), rule="fixed")
    assert full.n == 2 * sum(int(np.prod(np.delete(shape, k))) for k in range(d.dim))


def test_sh11_energy_balance_and_uniqueness() -> None:
    study = cooled_study((16, 10), "difference", OBJECTIVES["thermal_compliance"])
    x = np.random.default_rng(4).random(study.n_var)
    ev = study.evaluate(x, gradients=False)
    act = study.domain.active_elements
    E = study.interp(torch.as_tensor(ev.xphys)).numpy().ravel()[act]
    worst = 0.0
    for b in study.physics.balances(E, ev.xphys.ravel()[act], ev.U):
        worst = max(worst, abs(b.residual) / b.supplied)
        assert b.convection != 0 and b.radiation != 0
        assert sum(b.per_surface.values()) == pytest.approx(b.convection + b.radiation, rel=1e-12)
    m, start = study.physics.model, study.physics.model._start
    spread, its = 0.0, []
    for f in (0.25, 4.0):
        m._start = lambda w, Q, f=f: np.where(np.isnan(m.T_sink), f * start(w, Q), m.T_sink)
        try:
            other = study.evaluate(x, gradients=False)
        finally:
            del m._start
        its += m.last_iterations
        spread = max(spread, float(np.abs(other.U - ev.U).max() / np.abs(ev.U).max()))
    print(f"SH11 balance {worst:.2e} of the heat input; start x 0.25 / x 4: spread {spread:.2e}, Newton {its}")
    assert worst <= 1e-9 and spread <= 1e-9 and max(its) <= 40


def test_sh12_extreme_radiation_converges() -> None:
    """Deep space (T_env = 0) with a heat input spanning eight decades: T follows the closed form of a thin plate."""
    d = T.Domain((4, 4), h=0.1, thickness=0.01)
    m = SteadyHeat(d, [], [plate_sides(d, Film(emissivity=1.0, T_env=0.0))])
    for q in (1e-3, 1.0, 1e5):
        Q = nodal_source(d, q)
        Tn = m.solve_numpy(np.full(d.n_active, 1e3), np.ones(m.n_weights), Q)[:, 0]
        ex = (q * d.thickness / (2.0 * STEFAN_BOLTZMANN)) ** 0.25
        assert np.abs(Tn / ex - 1).max() <= 1e-9, (q, Tn.min(), Tn.max(), ex)
    print(f"SH12 T = {ex:.3f} K at q = {q:g} W/m^3, Newton {m.last_iterations}")


# ------------------------------------------------------------------------------------------------ configuration
CFG = {
    "name": "sink", "domain": {"type": "box", "shape": [12, 8], "h": 0.01, "thickness": 0.005},
    "material": {"E0": 1.0},
    "supports": [{"type": "fixed", "where": {"type": "in_box", "lo": [-1, 0.03], "hi": [0.0, 0.05]}}],
    "physics": {"type": "heat_conduction", "conductivity": 200.0, "source_density": 1.0e5, "sink_temperature": 300.0,
                "surfaces": [{"where": {"type": "plane", "axis": "y", "at": "max"}, "h": 30.0, "T_inf": 290.0}],
                "interface": {"h": 40.0, "T_inf": 290.0},
                "sides": {"emissivity": 0.8, "T_env": 270.0}},
    "chain": [{"type": "density_filter", "rmin": 1.5}],
    "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": 1e-3},
    "objective": {"type": "thermal_compliance"},
    "constraints": [{"response": "volume", "upper": 0.4}, {"response": {"type": "peak_temperature", "T_max": 400.0}}],
    "optimizer": {"type": "mma"}, "run": {"max_iter": 3},
}


@pytest.mark.parametrize("contrast", [1e-6, 1e-9])
def test_sh12b_post_hoc_heated_island_in_the_void(contrast: float) -> None:
    """Post hoc: an optimiser can cut a heated part off from every sink. The temperature then rises until the void
    carries the heat (1e6 K and more) and the rounding of T alone leaves a residual above rtol; the solver stopped with
    an error there. The heat balance still holds to the rounding of such temperatures."""
    d = T.Domain((20, 8))
    X = np.asarray(d.node_coords(), float)
    k = np.full(d.ne, contrast * 160.0)
    c = np.asarray(d.element_ijk()) + 0.5
    k[(c[:, 0] < 8) | (c[:, 0] > 14)] = 160.0
    Q = np.zeros(d.nn)
    Q[np.flatnonzero(X[:, 0] == 20)] = 2.0
    sink = np.flatnonzero(X[:, 0] == 0)
    m = SteadyHeat(d, [(sink, 300.0)], [])
    t = m.solve_numpy(k, np.zeros((0,)), Q)[:, 0]
    flow = float(m._residual(k, [], t, np.zeros(d.nn))[0][sink].sum())              # reaction: heat into the sink
    exact = 300.0 + 18.0 / 8 * (8 / 160 + 6 / (contrast * 160) + 6 / 160)
    print(f"\nSH12b contrast {contrast:g}: hottest {t.max():.4e} (series {exact:.4e}), balance {abs(-flow / 18 - 1):.1e}")
    assert abs(t.max() / exact - 1) <= 1e-4 and abs(-flow / 18.0 - 1) <= 1e-4


def test_sh13_yaml_equals_python_and_runs() -> None:
    s = build_setup(copy.deepcopy(CFG)).study
    d = s.domain
    X = d.node_coords()
    at = np.flatnonzero((X[:, 0] <= 1e-12) & (X[:, 1] >= 0.03 - 1e-12) & (X[:, 1] <= 0.05 + 1e-12))
    faces = [exposed_faces(d, Film(h=30.0, T_inf=290.0), plane(d, 1, "max")), interface_faces(d, Film(h=40.0, T_inf=290.0)),
             plate_sides(d, Film(emissivity=0.8, T_env=270.0))]
    m = SteadyHeat(d, [(at, 300.0)], faces)
    x = np.random.default_rng(0).random(s.n_var)
    ev = s.evaluate(x)
    act = d.active_elements
    E = s.interp(torch.as_tensor(ev.xphys)).numpy().ravel()[act]
    Q = nodal_source(d, 1.0e5)
    U = m.solve_numpy(200.0 * E, m.weights(torch.as_tensor(ev.xphys.ravel()[act])).numpy(), Q)
    e = np.abs(U - ev.U).max() / U.max()
    want = float(Q @ (U[:, 0] - 290.0))                        # coldest level that convects: 290 K; radiation to 270 K
    ref = s.physics.reference_temperature
    want = float(Q @ (U[:, 0] - ref))
    print(f"SH13 state {e:.2e}, objective {ev.f0 / want - 1:.2e}, reference {ref} K")
    assert e <= 1e-13 and abs(ev.f0 / want - 1) <= 1e-13 and ref == 270.0
    r = s.run(max_iter=3)
    assert np.isfinite(r.objective) and set(r.constraint_values) == {"volume", "peak_temperature"}


def test_sh13b_units_section_converts_the_radiation_constant() -> None:
    si = {k: copy.deepcopy(v) for k, v in CFG.items()}
    si["physics"] = {"type": "heat_conduction", "conductivity": 200.0, "power": 6.0, "source": {"type": "plane", "axis": "x",
                     "at": "max"}, "sides": {"emissivity": 0.8, "T_env": 270.0}}
    si["supports"] = []
    del si["supports"]
    si["constraints"] = si["constraints"][:1]
    mm = copy.deepcopy(si)
    mm["units"] = {"length": "mm", "force": "N"}                 # power N mm / s = 1e-3 W; k in N / (s K) = W / (m K)
    mm["domain"].update(h=10.0, thickness=5.0)
    mm["physics"]["power"] = 6.0e3
    a, b = build_setup(si).study, build_setup(mm).study
    x = np.random.default_rng(1).uniform(0.2, 1.0, a.n_var)
    ea, eb = a.evaluate(x), b.evaluate(x)
    e = np.abs(ea.U - eb.U).max() / ea.U.max()
    print(f"SH13b SI and N-mm-s temperatures differ by {e:.2e}; sigma_mm = {b.physics.model.sigma:.6e}")
    assert e <= 1e-11 and b.physics.model.sigma == pytest.approx(STEFAN_BOLTZMANN * 1e-3, rel=1e-14)


def _bad(edit) -> dict:
    c = copy.deepcopy(CFG)
    edit(c)
    return c


REFUSED = {
    "load_cases": (lambda c: c.update(load_cases=[{"name": "a", "loads": [{"type": "force", "where": "surface",
                                                                              "force": [0, 1]}]}]), "load_cases"),
    "elastic compliance": (lambda c: c.update(objective="compliance"), "heat_conduction"),
    "unknown film key": (lambda c: c["physics"]["interface"].update(hh=1), "unknown key"),
    "convection without T_inf": (lambda c: c["physics"].update(interface={"h": 3.0}), "T_inf"),
    "radiation without T_env": (lambda c: c["physics"].update(sides={"emissivity": 0.3}), "T_env"),
    "emissivity above one": (lambda c: c["physics"].update(sides={"emissivity": 1.3, "T_env": 0}), "emissivity"),
    "source without power": (lambda c: c["physics"].update(source="surface"), "power"),
    "partial sink": (lambda c: c["supports"][0].update(dofs="x"), "sink"),
    "celsius": (lambda c: c.update(units={"length": "m", "force": "N", "temperature": "degC"}), "absolute"),
    "sides in 3-D": (lambda c: (c["domain"].update(shape=[4, 3, 2]), c["domain"].pop("thickness"),
                                c.update(supports=[{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}]),
                                ), "2-D"),
}


@pytest.mark.parametrize("case", sorted(REFUSED))
def test_sh14_refusals(case) -> None:
    edit, word = REFUSED[case]
    with pytest.raises(ConfigError, match=word):
        build_setup(_bad(edit))


def test_sh14b_refusals_of_the_solver() -> None:
    d = T.Domain((4, 3), h=1.0)
    with pytest.raises(ValueError, match="neither a heat sink nor a cooled surface"):
        SteadyHeat(d)
    with pytest.raises(ValueError, match="two different temperatures"):
        SteadyHeat(d, [([0, 1], 3.0), ([1], 4.0)])
    with pytest.raises(ValueError, match="needs h > 0"):
        Film()
    with pytest.raises(ValueError, match="no complete exposed face"):
        exposed_faces(d, Film(h=1.0), [5])
    m = SteadyHeat(d, [([0], 1.0)], [exposed_faces(d, Film(h=1.0))])
    with pytest.raises(ValueError, match="> 0"):
        m.solve_numpy(np.zeros(12), np.ones(m.n_weights), np.zeros(d.nn))
    with pytest.raises(ValueError, match="needs x_active"):
        SteadyHeatPhysics(m, np.zeros(d.nn)).solve(torch.ones(12, dtype=torch.float64), np.zeros(d.nn))
    hot = SteadyHeat(d, [], [plate_sides(d, Film(emissivity=1.0))], max_iter=1)
    with pytest.raises(HeatConvergenceError, match="Newton stopped"):
        hot.solve_numpy(1.0 + np.arange(12.0), np.arange(12.0) / 12, np.linspace(0, 5, d.nn))
    s = build_setup(_bad(lambda c: c["constraints"][1]["response"].update(T_max=100.0))).study
    with pytest.raises(ValueError, match="must exceed the reference"):
        s.evaluate(np.full(s.n_var, 0.5))
