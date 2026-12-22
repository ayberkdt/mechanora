"""Steady flow with Brinkman resistance and the energy equation. Preregistration:
docs/foundations/prereg/TMD_T3_flow.md (NF1-NF17)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import torch
import yaml

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.fem.flow import (AdvectionHeat, ConjugateHeatPhysics, Flow, FlowPhysics, PressureCondition,
                                VelocityCondition, boundary_nodes, dissipation, parabolic_inlet)

V = VelocityCondition


def P(n: np.ndarray, value: float) -> PressureCondition:
    """Nodal pressures fixed, as in the preregistered runs and in the published code."""
    return PressureCondition(n, value, strong=True)


def nodes(d: Domain, f) -> np.ndarray:
    return np.flatnonzero(f(np.asarray(d.node_coords(), float)))


def fix(n: np.ndarray, *comps: int, v: float = 0.0) -> V:
    return V(n, comps, np.full((len(n), len(comps)), v))


def l2(flow: Flow, U: np.ndarray, exact, field: str) -> float:
    """Relative L2 error of the velocity or pressure over the elements (3 x 3 Gauss points)."""
    g = flow.grid
    X = np.asarray(flow.domain.node_coords(), float)[g.en]
    Ue, Pe = flow._split(U)
    err = ref = 0.0
    for q, w in enumerate(g.w):
        x = np.einsum("a,eai->ei", g.N[q], X)
        ex = exact(x)
        got = np.einsum("a,eai->ei", g.N[q], Ue) if field == "u" else (Pe @ g.N[q])[:, None]
        err += w * float(((got - ex) ** 2).sum())
        ref += w * float((ex ** 2).sum())
    return math.sqrt(err / ref)


def rates(e: list[float]) -> list[float]:
    return [math.log2(a / b) for a, b in zip(e[:-1], e[1:], strict=True)]


def fmt(v: list[float], spec: str = ".3e") -> str:
    return "[" + ", ".join(format(x, spec) for x in v) + "]"


def channel(n: int, L: float = 3.0, H: float = 1.0, mu: float = 1.0, rho: float = 0.0, inlet=None) -> Flow:
    d = Domain((round(L / H * n), n), h=H / n)
    wall = nodes(d, lambda X: (X[:, 1] < 1e-12) | (X[:, 1] > H - 1e-9))
    left, right = nodes(d, lambda X: X[:, 0] < 1e-12), nodes(d, lambda X: X[:, 0] > L - 1e-9)
    i = parabolic_inlet(d, left, (1.0, 0.0)) if inlet is None else V(left, (0, 1), np.column_stack([inlet(
        np.asarray(d.node_coords())[left, 1]), np.zeros(len(left))]))
    return Flow(d, mu, rho, [fix(right, 1), i, fix(wall, 0, 1)], [P(right, 0.0)])


# ------------------------------------------------------------------------------------------------ flow, closed forms
def _poiseuille(rho: float, ns: tuple[int, ...]) -> tuple[list[float], list[float], list[float]]:
    """Errors of the velocity (L2, relative), of the pressure drop between x = 1 and 2, and of the nodal velocity in
    the middle third of the channel."""
    L, H, mu = 3.0, 1.0, 1.0
    eu, ep, en = [], [], []
    for n in ns:
        f = channel(n, L, H, mu, rho)
        U = f.solve_numpy(np.zeros(f.domain.ne))
        eu.append(l2(f, U, lambda x: np.column_stack([4 * x[:, 1] * (1 - x[:, 1]), 0 * x[:, 1]]), "u"))
        X = np.asarray(f.domain.node_coords(), float)
        p = f.pressures(U)
        dp = p[np.abs(X[:, 0] - 1.0) < 1e-9].mean() - p[np.abs(X[:, 0] - 2.0) < 1e-9].mean()
        ep.append(abs(dp / (8 * mu * 1.0 * 1.0 / H ** 2) - 1))
        mid = (X[:, 0] > 1 - 1e-9) & (X[:, 0] < 2 + 1e-9)
        en.append(float(np.abs(f.velocities(U)[mid] - np.column_stack([4 * X[mid, 1] * (1 - X[mid, 1]),
                                                                       0 * X[mid, 1]])).max()))
    return eu, ep, en


@pytest.mark.xfail(strict=True, reason="pre-registered NF1 FAILED on the first run: the finest velocity error is 2.8e-3 "
                   "(threshold 2e-3) and the rates at rho = 100 are 1.71 and 1.81 (band from 1.8). The error comes from "
                   "the pressure stabilisation, which leaves out the viscous term of the strong residual; post hoc "
                   "NF1b measures the same quantities up to 64 elements")
@pytest.mark.parametrize("rho", [0.0, 100.0])
def test_nf1_poiseuille(rho: float) -> None:
    eu, ep, _ = _poiseuille(rho, (8, 16, 32))
    print(f"\nNF1 rho {rho:g}: velocity {fmt(eu)} rates {fmt(rates(eu), '.2f')}, pressure drop "
          f"{fmt(ep)}")
    assert all(1.8 <= r <= 2.3 for r in rates(eu)) and eu[-1] <= 2e-3 and ep[-1] <= 5e-3


@pytest.mark.parametrize("rho", [0.0, 100.0])
def test_nf1b_post_hoc_poiseuille_rates_to_64_elements(rho: float) -> None:
    """Post hoc (after NF1 failed): the rates approach 2 from below and the finest velocity error is below 1e-3."""
    eu, ep, en = _poiseuille(rho, (16, 32, 64))
    print(f"\nNF1b rho {rho:g}: velocity {fmt(eu)} rates {fmt(rates(eu), '.2f')}, pressure drop {fmt(ep)} rates "
          f"{fmt(rates(ep), '.2f')}, nodal velocity in the middle third {fmt(en)}")
    assert rates(eu)[1] >= 1.85 and rates(eu)[1] >= rates(eu)[0] - 0.02 and eu[-1] <= 1e-3
    assert rates(ep)[1] >= 1.75 and ep[-1] <= 1e-3


def test_nf2_brinkman_channel() -> None:
    mu, a = 1.0, 100.0
    m = math.sqrt(a / mu)

    def prof(y: np.ndarray) -> np.ndarray:
        return 1.0 - np.cosh(m * (y - 0.5)) / math.cosh(0.5 * m)
    e = []
    for n in (10, 20, 40):
        f = channel(n, 2.0, 1.0, mu, 0.0, prof)
        U = f.solve_numpy(np.full(f.domain.ne, a))
        e.append(l2(f, U, lambda x: np.column_stack([prof(x[:, 1]), 0 * x[:, 1]]), "u"))
    print(f"\nNF2 {fmt(e)} rates {fmt(rates(e), '.2f')}")
    assert all(1.7 <= r <= 2.4 for r in rates(e)) and e[-1] <= 5e-3


def test_nf3_kovasznay() -> None:
    Re = 40.0
    lam = Re / 2 - math.sqrt(Re ** 2 / 4 + 4 * math.pi ** 2)

    def vel(x: np.ndarray) -> np.ndarray:
        e = np.exp(lam * x[:, 0])
        return np.column_stack([1 - e * np.cos(2 * math.pi * x[:, 1]), lam / (2 * math.pi) * e
                                * np.sin(2 * math.pi * x[:, 1])])

    def pre(x: np.ndarray) -> np.ndarray:
        return (-0.5 * np.exp(2 * lam * x[:, 0]))[:, None]
    # the exact solution satisfies the equations (central differences of the closed forms)
    pt, h = np.array([[0.3, 0.2]]), 1e-4
    ex, ey = np.array([[h, 0.0]]), np.array([[0.0, h]])
    ux, uy = (vel(pt + ex) - vel(pt - ex)) / (2 * h), (vel(pt + ey) - vel(pt - ey)) / (2 * h)
    lap = (vel(pt + ex) + vel(pt - ex) + vel(pt + ey) + vel(pt - ey) - 4 * vel(pt)) / h ** 2
    gp = np.array([[(pre(pt + ex) - pre(pt - ex))[0, 0], (pre(pt + ey) - pre(pt - ey))[0, 0]]]) / (2 * h)
    u = vel(pt)
    assert np.abs(u[:, :1] * ux + u[:, 1:] * uy + gp - lap / Re).max() <= 1e-5 and abs(ux[0, 0] + uy[0, 1]) <= 1e-6
    eu, ep = [], []
    for n in (8, 16, 32):
        d = Domain((3 * n, 4 * n), h=0.5 / n, origin=(-0.5, -0.5))
        rim = boundary_nodes(d)
        f = Flow(d, 1.0 / Re, 1.0, [V(rim, (0, 1), vel(np.asarray(d.node_coords(), float)[rim]))])
        U = f.solve_numpy(np.zeros(d.ne))
        g = f.grid
        X = np.asarray(d.node_coords(), float)
        shift = np.einsum("q,qa,ea->", g.w, g.N, (f.pressures(U) - pre(X)[:, 0])[g.en]) / (g.w.sum() * d.ne)
        U[2 * d.nn:] -= shift                                     # the pressure level of a closed domain is free
        eu.append(l2(f, U, vel, "u"))
        ep.append(l2(f, U, pre, "p"))
        steps = f.newton_steps
    print(f"\nNF3 velocity {fmt(eu)} rates {fmt(rates(eu), '.2f')}; pressure "
          f"{fmt(ep)} rates {fmt(rates(ep), '.2f')}; Newton {steps}")
    assert all(1.7 <= r <= 2.4 for r in rates(eu)) and all(r >= 1.0 for r in rates(ep))
    assert eu[-1] <= 5e-3 and f.gauge is not None


def _random_flow(shape: tuple[int, ...], rho: float) -> tuple[Flow, np.ndarray, np.ndarray]:
    d = Domain(shape, h=0.25)
    dim = d.dim
    L = shape[0] * 0.25
    left, right = nodes(d, lambda X: X[:, 0] < 1e-12), nodes(d, lambda X: X[:, 0] > L - 1e-9)
    rim = np.setdiff1d(boundary_nodes(d), np.concatenate([left, right]))
    f = Flow(d, 0.7, rho, [parabolic_inlet(d, left, (1.0,) + (0.0,) * (dim - 1)), fix(rim, *range(dim))],
             [P(right, 0.0)])
    rng = np.random.default_rng(3)
    return f, 10.0 ** rng.uniform(-2, 2, d.ne), rng.normal(size=f.ndof)


@pytest.mark.parametrize("shape", [(7, 5), (4, 3, 3)])
def test_nf4_tangent_is_the_derivative_of_the_residual(shape: tuple[int, ...]) -> None:
    f, a, U = _random_flow(shape, 3.0)
    g = f.grid
    dU = np.random.default_rng(4).normal(size=f.ndof)
    _, K = f.element_arrays(a, U, f.rho)
    assert K is not None
    lin = np.einsum("eab,eb->ea", K, dU[g.edof])

    def res(s: float) -> np.ndarray:
        return f.element_arrays(a, U + s * dU, f.rho, tangent=False)[0]
    h = 1e-3
    fd = (8 * (res(h) - res(-h)) - (res(2 * h) - res(-2 * h))) / (12 * h)
    e = float(np.abs(lin - fd).max() / np.abs(fd).max())
    lam = np.random.default_rng(5).normal(size=f.ndof)
    da = np.random.default_rng(6).normal(size=len(a)) * a
    r = [np.einsum("ea,ea->", f.element_arrays(a + s * h * da, U, f.rho, tangent=False)[0], lam[g.edof])
         for s in (1, -1, 2, -2)]
    fa = (8 * (r[0] - r[1]) - (r[2] - r[3])) / (12 * h)
    ea = abs(float(f.resistance_derivative(a, U, lam) @ da) / fa - 1)
    print(f"\nNF4 {shape}: tangent {e:.2e}, resistance derivative {ea:.2e}")
    assert e <= 1e-8 and ea <= 1e-8


@pytest.mark.parametrize("shape", [(7, 5), (4, 3, 3)])
def test_nf5_residual_against_scikit_fem(shape: tuple[int, ...]) -> None:
    """The same weak form written with scikit-fem's forms, its own quadrature and numbering."""
    skf = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")
    f, a, U = _random_flow(shape, 3.0)
    d, dim, mu, rho = f.domain, f.dim, f.mu, f.rho
    axes = [np.linspace(0, n * d.h, n + 1) for n in shape]
    mesh = (skf.MeshQuad if dim == 2 else skf.MeshHex).init_tensor(*axes)
    e1 = skf.ElementQuad1() if dim == 2 else skf.ElementHex1()
    bu, bp = skf.Basis(mesh, skf.ElementVector(e1), intorder=6), skf.Basis(mesh, e1, intorder=6)
    from scipy.spatial import cKDTree
    X = np.asarray(d.node_coords(), float)
    sk_node = cKDTree(X).query(mesh.p.T)[1]                                   # scikit-fem vertex -> our node
    centre = X[f.grid.en].mean(axis=1)
    sk_el = cKDTree(centre).query(mesh.p[:, mesh.t].mean(axis=1).T)[1]
    vel, pr = f.velocities(U), f.pressures(U)
    uu = np.zeros(bu.N)
    for c in range(dim):
        uu[bu.nodal_dofs[c]] = vel[sk_node, c]
    pp = np.zeros(bp.N)
    pp[bp.nodal_dofs[0]] = pr[sk_node]
    al = a[sk_el][:, None]
    u0 = vel[f.grid.en].mean(axis=1)[sk_el]
    D = d.h * math.sqrt(dim)
    t = ((2 * rho * np.linalg.norm(u0, axis=1) / D) ** 2 + (12 * mu / D ** 2) ** 2 + a[sk_el] ** 2)[:, None] ** -0.5

    @skf.LinearForm
    def ru(v, w):
        u, G, p, gp = w["u"], w["u"].grad, w["p"], w["p"].grad
        conv = np.einsum("j...,ij...->i...", u, G)
        m = al * u + rho * conv + gp
        out = np.einsum("i...,i...->...", v, al * u + rho * conv)
        out = out + mu * np.einsum("ij...,ij...->...", v.grad, G + np.swapaxes(G, 0, 1))
        out = out - np.einsum("ii...->...", v.grad) * p
        return out + rho * t * np.einsum("j...,ij...,i...->...", u, v.grad, m)

    @skf.LinearForm
    def rp(q, w):
        u, G, gp = w["u"], w["u"].grad, w["p"].grad
        m = al * u + rho * np.einsum("j...,ij...->i...", u, G) + gp
        return q * np.einsum("ii...->...", G) + t * np.einsum("i...,i...->...", q.grad, m)
    fields = {"u": bu.interpolate(uu), "p": bp.interpolate(pp)}
    Ru, Rp = ru.assemble(bu, **fields), rp.assemble(bp, **fields)
    ours = f.grid.vector(f.element_arrays(a, U, rho, tangent=False)[0])
    diff = max(float(np.abs(Ru[bu.nodal_dofs[c]] - f.velocities(ours)[sk_node, c]).max()) for c in range(dim))
    diff = max(diff, float(np.abs(Rp[bp.nodal_dofs[0]] - f.pressures(ours)[sk_node]).max())) / np.abs(ours).max()
    print(f"\nNF5 {shape}: relative difference to scikit-fem {diff:.2e}")
    assert diff <= 1e-12


# ------------------------------------------------------------------------------------------------ published designs
def _double_pipe(nx: int, ny: int, Lx: float, mu: float, rho: float) -> Flow:
    d = Domain((nx, ny), h=1.0 / ny)
    X = np.asarray(d.node_coords(), float)
    e = 1e-9

    def ports(x: float) -> list[np.ndarray]:
        return [np.flatnonzero((np.abs(X[:, 0] - x) < e) & (X[:, 1] > lo - e) & (X[:, 1] < lo + 1 / 6 + e))
                for lo in (1 / 6, 4 / 6)]
    left, right = nodes(d, lambda X: X[:, 0] < e), nodes(d, lambda X: X[:, 0] > Lx - e)
    ins, outs = ports(0.0), ports(Lx)
    out = np.concatenate(outs)
    return Flow(d, mu, rho, [fix(np.concatenate([left, right]), 1), fix(np.setdiff1d(np.concatenate([left, right]), out), 0),
                             fix(nodes(d, lambda X: (X[:, 1] < e) | (X[:, 1] > 1 - e)), 0, 1),
                             *(parabolic_inlet(d, n, (1.0, 0.0)) for n in ins)], [P(out, 0.0)], rtol=1e-9)


def _pipe_bend(n: int, mu: float, rho: float, strong: bool = True) -> Flow:
    d = Domain((n, n), h=1.0 / n)
    e = 1e-9
    inlet = nodes(d, lambda X: (X[:, 0] < e) & (X[:, 1] > 0.7 - e) & (X[:, 1] < 0.9 + e))
    outlet = nodes(d, lambda X: (X[:, 1] < e) & (X[:, 0] > 0.7 - e) & (X[:, 0] < 0.9 + e))
    lr = nodes(d, lambda X: (X[:, 0] < e) | (X[:, 0] > 1 - e))
    tb = nodes(d, lambda X: (X[:, 1] < e) | (X[:, 1] > 1 - e))
    return Flow(d, mu, rho, [fix(lr, 0, 1), fix(tb, 0), fix(np.setdiff1d(tb, outlet), 1),
                             parabolic_inlet(d, inlet, (1.0, 0.0))], [PressureCondition(outlet, 0.0, strong)], rtol=1e-9)


def topflow(flow: Flow, vf: float, amax: float, amin: float, ainit: float) -> tuple[float, int, np.ndarray]:
    """The optimisation loop of Alexandersen's topFlow.m (design g = 1 fluid, optimality criteria, continuation of
    the interpolation) around our flow solver: (objective, iterations, g)."""
    qinit = (-vf * (amax - amin) - ainit + amax) / (vf * (ainit - amin))
    qs = [qinit / k for k in (1, 2, 10, 20)]
    n = flow.domain.ne
    g = np.full(n, vf)
    U = None
    old, step, loop, inner, small = math.inf, 0, 0, 0, 0
    while True:
        q = qs[step]
        a = torch.tensor(amin + (amax - amin) * (1 - g) / (1 + q * g), requires_grad=True)
        S = flow.solve(a, U)
        U = S.detach().numpy().copy()
        phi = dissipation(flow, a, S)
        (da,) = torch.autograd.grad(phi, a)
        obj = float(phi.detach())
        change, old = (abs(old - obj) / old if math.isfinite(old) else math.inf), obj
        small = small + 1 if change < 1e-3 else 0
        if step == 3 and (small == 5 or inner == 50):
            return obj, loop, g
        loop, inner = loop + 1, inner + 1
        dg = q * (amax - amin) * (g - 1) / (1 + q * g) ** 2 - (amax - amin) / (1 + q * g)
        oc = g * np.maximum(1e-10, -da.numpy() * dg * n) ** (1 / 3)
        l1, l2_ = 0.0, (oc.sum() / (n * vf)) ** 3
        new = g
        while (l2_ - l1) / (l1 + l2_) > 1e-3:
            mid = 0.5 * (l1 + l2_)
            new = np.maximum(0, np.maximum(g - 0.2, np.minimum(1, np.minimum(g + 0.2, oc / mid ** (1 / 3)))))
            l1, l2_ = (mid, l2_) if new.mean() > vf else (l1, mid)
        g = new
        if step < 3 and (inner == 50 or small == 5):
            inner, small, step = 0, 0, step + 1


PUBLISHED = {
    # name: (flow, volume fraction, alpha_max / mu, alpha_min / mu, objective, printed digits' unit, iterations)
    "double_pipe": (lambda: _double_pipe(102, 102, 1.0, 1.0, 1e-3), 1 / 3, 2.5e4, 2.5e-4, 22.0956, 1e-4, 63),
    "double_pipe_long": (lambda: _double_pipe(153, 102, 1.5, 1.0, 1e-3), 1 / 3, 2.5e4, 2.5e-4, 23.5732, 1e-4, 87),
    "pipe_bend": (lambda: _pipe_bend(100, 1.0, 1e-3), 0.25, 2.5e4, 2.5e-4, 9.1862, 1e-4, 66),
    "pipe_bend_re10": (lambda: _pipe_bend(100, 1 / 50, 1.0), 0.25, 6.25e5, 62.5, 0.2484, 1e-4, 58),
    "pipe_bend_re100": (lambda: _pipe_bend(100, 1 / 500, 1.0), 0.25, 6.25e5, 62.5, 0.02830, 1e-5, 63),
    "pipe_bend_re500": (lambda: _pipe_bend(100, 1 / 2500, 1.0), 0.25, 6.25e5, 62.5, 0.006502, 1e-6, 40)}


@pytest.mark.slow
@pytest.mark.timeout(3600)
@pytest.mark.parametrize("name", list(PUBLISHED))
def test_nf6_published_objectives(name: str) -> None:
    make, vf, amax, amin, ref, unit, its = PUBLISHED[name]
    f = make()
    obj, loop, _ = topflow(f, vf, amax * f.mu, amin * f.mu, 250.0 * f.mu)
    print(f"\nNF6 {name}: phi {obj:.6g} after {loop} iterations; published {ref} after {its}")
    assert abs(obj - ref) <= 0.005 * ref


# ------------------------------------------------------------------------------------------------ gradients
def _bend(rho: float, **extra) -> dict:
    return {"domain": {"type": "box", "shape": [12, 12], "h": 1 / 12},
            "physics": {"type": "flow", "viscosity": 0.1, "density": rho, "alpha_max": 200.0,
                        "inlets": [{"where": {"type": "in_box", "lo": [-1e-6, 0.5], "hi": [0, 0.84]},
                                    "velocity": [1.0, 0.0]}],
                        "outlets": [{"where": {"type": "in_box", "lo": [0.5, -1e-6], "hi": [0.84, 0]}}], **extra},
            "chain": [{"type": "density_filter", "rmin": 1.5}],
            "interpolation": {"type": "ramp", "q": 5.0, "emin_ratio": 1e-5}, "objective": "flow_dissipation",
            "constraints": [{"response": "fluid_volume", "upper": 0.4}], "optimizer": "mma", "run": {"max_iter": 3}}


def _directional(study, x: np.ndarray, h: float) -> list[tuple[str, float]]:
    """|gradient · v − Richardson difference| / |difference| of the objective and every constraint."""
    v = np.random.default_rng(8).normal(size=x.size)
    ev = study.evaluate(x)

    def val(s: float) -> np.ndarray:
        e = study.evaluate(x + s * v, False)
        return np.concatenate([[e.f0], e.g])
    fd = (4 * (val(h) - val(-h)) / (2 * h) - (val(2 * h) - val(-2 * h)) / (4 * h)) / 3
    ad = np.concatenate([[ev.df0 @ v], ev.dg @ v])
    names = [study.objective.name, *(c.response.name for c in study.constraints)]
    return [(n, abs(a - b) / max(abs(b), 1e-300)) for n, a, b in zip(names, ad, fd, strict=True)]


@pytest.mark.parametrize("rho", [0.0, 5.0])
def test_nf7_design_gradients_of_the_flow_responses(rho: float) -> None:
    cfg = _bend(rho)
    cfg["constraints"].append({"response": {"type": "pressure_drop",
                                            "inlet": {"type": "in_box", "lo": [-1e-6, 0.5], "hi": [0, 0.84]},
                                            "outlet": {"type": "in_box", "lo": [0.5, -1e-6], "hi": [0.84, 0]}},
                               "upper": 50.0})
    s = build_setup(cfg).study
    x = np.random.default_rng(7).uniform(0.3, 0.8, s.n_var)
    rows = _directional(s, x, 1e-3)
    print(f"\nNF7 rho {rho:g}: " + ", ".join(f"{n} {e:.1e}" for n, e in rows) + f"; Newton {s.physics.flow.newton_steps}")
    assert max(e for _, e in rows) <= 1e-6


def test_nf7_three_dimensional_gradient() -> None:
    d = Domain((5, 4, 4), h=0.25)
    left, right = nodes(d, lambda X: X[:, 0] < 1e-12), nodes(d, lambda X: X[:, 0] > 1.25 - 1e-9)
    rim = np.setdiff1d(boundary_nodes(d), np.concatenate([left, right]))
    f = Flow(d, 0.5, 2.0, [parabolic_inlet(d, left, (1.0, 0.0, 0.0)), fix(rim, 0, 1, 2)], [P(right, 0.0)])
    rng = np.random.default_rng(1)
    a, v = rng.uniform(0.1, 30, d.ne), rng.normal(size=d.ne)
    at = torch.tensor(a, requires_grad=True)
    (g,) = torch.autograd.grad(dissipation(f, at, f.solve(at)), at)

    def val(s: float) -> float:
        b = torch.tensor(a + s * v)
        return float(dissipation(f, b, f.solve(b)))
    h = 1e-2
    fd = (8 * (val(h) - val(-h)) - (val(2 * h) - val(-2 * h))) / (12 * h)
    e = abs(float(g.numpy() @ v) / fd - 1)
    print(f"\nNF7 3-D: {e:.1e}")
    assert e <= 1e-6


def test_nf8_negative_control_without_the_stabilisation_derivative(monkeypatch: pytest.MonkeyPatch) -> None:
    s = build_setup(_bend(5.0)).study
    x = np.random.default_rng(7).uniform(0.3, 0.8, s.n_var)
    full = s.evaluate(x).df0
    orig = Flow.resistance_derivative

    def frozen(self, alpha, U, lam, rho=None):
        """The derivative at fixed t: remove the terms with dt/d alpha by a finite difference in t only."""
        g = self.grid
        Ue, Pe = self._split(U)
        Lu, Lp = self._split(lam)
        t, _ = self._stabilisation(alpha, Ue, self.rho)
        out = orig(self, alpha, U, lam, rho)
        for q, w in enumerate(g.w):
            N, B = g.N[q], g.B[q]
            u, G = np.einsum("a,eai->ei", N, Ue), np.einsum("aj,eai->eij", B, Ue)
            m = alpha[:, None] * u + self.rho * np.einsum("eij,ej->ei", G, u) + Pe @ B
            v = self.rho * np.einsum("ea,eai->ei", u @ B.T, Lu) + Lp @ B
            out -= w * (-t ** 3 * alpha) * (v * m).sum(axis=1)
        return out
    monkeypatch.setattr(Flow, "resistance_derivative", frozen)
    off = float(np.abs(s.evaluate(x).df0 - full).max() / np.abs(full).max())
    print(f"\nNF8 gradient without dt/d alpha is off by {off:.2e}")
    assert off >= 1e-4


def test_nf9b_post_hoc_mass_balance_with_traction_outlets() -> None:
    """Post hoc (after NF9 failed): with the outlet pressure as a traction every continuity equation holds, so the flow
    that enters leaves to the Newton tolerance; with fixed nodal pressures the defect shrinks with the mesh."""
    lost = []
    for n in (20, 40, 80):
        f = _pipe_bend(n, 0.02, 1.0)
        X = np.asarray(f.domain.node_coords(), float)[f.grid.en].mean(axis=1)
        a = 10.0 ** (-0.5 + 2.5 * np.sin(3 * X[:, 0]) * np.cos(4 * X[:, 1]))
        rim = boundary_nodes(f.domain)
        U = f.solve_numpy(a)
        inflow = -f.boundary_flux(U, nodes(f.domain, lambda X: X[:, 0] < 1e-9))
        lost.append(-f.boundary_flux(U, rim) / inflow)
    f = _pipe_bend(20, 0.02, 1.0, strong=False)
    a = 10.0 ** np.random.default_rng(2).uniform(-3, 2, f.domain.ne)
    U = f.solve_numpy(a)
    net = f.boundary_flux(U, boundary_nodes(f.domain))
    d = f.domain
    outlet = nodes(d, lambda X: (X[:, 1] < 1e-9) & (X[:, 0] > 0.7 - 1e-9) & (X[:, 0] < 0.9 + 1e-9))
    p = f.pressures(U)[outlet]
    print(f"\nNF9b lost with fixed nodal pressures {fmt(lost, '.3f')} of the inflow; traction outlet: net flux {net:.1e}, "
          f"outlet pressure {p.min():.3f} ... {p.max():.3f}")
    assert abs(net) <= 1e-9 and lost[0] > lost[2] > 0


@pytest.mark.xfail(strict=True, reason="pre-registered NF9 FAILED on the first run: 0.0960 leaves through the outlet's "
                   "faces against 0.1250 at the inlet. Two causes: the outlet's end nodes are free, so flow also passes "
                   "the two neighbouring faces that the check does not count, and the fixed nodal pressures drop the "
                   "continuity equations of the outlet nodes (5 % of the inflow here). Post hoc NF9b; the default "
                   "outlet is now a traction")
def test_nf9_mass_balance() -> None:
    f = _pipe_bend(20, 0.02, 1.0)
    a = 10.0 ** np.random.default_rng(2).uniform(-3, 2, f.domain.ne)
    U = f.solve_numpy(a)
    d = f.domain
    inlet = nodes(d, lambda X: (X[:, 0] < 1e-9) & (X[:, 1] > 0.7 - 1e-9) & (X[:, 1] < 0.9 + 1e-9))
    outlet = nodes(d, lambda X: (X[:, 1] < 1e-9) & (X[:, 0] > 0.7 - 1e-9) & (X[:, 0] < 0.9 + 1e-9))
    qi, qo = f.boundary_flux(U, inlet), f.boundary_flux(U, outlet)
    s = np.linspace(0, 1, len(inlet))
    want = -0.2 * np.trapezoid(4 * s * (1 - s), s)
    print(f"\nNF9 inflow {qi:.6f} (parabola through the nodes {want:.6f}), outflow {qo:.6f}")
    assert abs(qi - want) <= 1e-12 and abs(qi + qo) <= 1e-9


# ------------------------------------------------------------------------------------------------ energy equation
def _strip(n: int, c: float, u: float, k: float) -> tuple[AdvectionHeat, np.ndarray, np.ndarray]:
    """Uniform velocity u along a strip of length 1, T = 0 at x = 0 and 1 at x = 1."""
    d = Domain((n, 2), h=1.0 / n)
    rim = boundary_nodes(d)
    f = Flow(d, 1.0, 0.0, [V(rim, (0, 1), np.tile([u, 0.0], (len(rim), 1)))])
    U = f.solve_numpy(np.zeros(d.ne))
    a, b = nodes(d, lambda X: X[:, 0] < 1e-12), nodes(d, lambda X: X[:, 0] > 1 - 1e-9)
    h = AdvectionHeat(f, c, np.concatenate([a, b]), np.r_[np.zeros(len(a)), np.ones(len(b))])
    return h, U, np.full(d.ne, k)


def test_nf11_advection_diffusion_strip() -> None:
    Pe, e = 20.0, []
    for n in (20, 40, 80):
        h, U, k = _strip(n, 4.0, 2.5, 0.5)
        T = h.solve_numpy(k, U, np.zeros(h.grid.nn))
        x = np.asarray(h.flow.domain.node_coords())[:, 0]
        e.append(float(np.abs(T - np.expm1(Pe * x) / math.expm1(Pe)).max()))
    h, U, k = _strip(10, 4.0, 2.5, 5e-3)                                  # element Peclet number 200
    T = h.solve_numpy(k, U, np.zeros(h.grid.nn))
    print(f"\nNF11 {fmt(e)} rates {fmt(rates(e), '.2f')}; sharp layer T in "
          f"[{T.min():.3f}, {T.max():.3f}]")
    assert all(1.7 <= r <= 2.6 for r in rates(e)) and e[-1] <= 5e-3 and T.min() >= -0.05 and T.max() <= 1.05


def _bulk(f: Flow, U: np.ndarray, T: np.ndarray, x: float) -> float:
    X = np.asarray(f.domain.node_coords(), float)
    c = np.flatnonzero(np.abs(X[:, 0] - x) < 1e-9)
    c = c[np.argsort(X[c, 1])]
    u, t = f.velocities(U)[c, 0], T[c]
    ut = (u[:-1] * t[:-1] + u[1:] * t[1:]) / 3 + (u[:-1] * t[1:] + u[1:] * t[:-1]) / 6     # exact for linear u, T
    return float(ut.sum() / (0.5 * (u[:-1] + u[1:])).sum())


def test_nf12_nusselt_numbers_of_the_channel() -> None:
    """Fully developed laminar flow between plates, D_h = 2 H: uniform flux on both walls Nu = 140/17; equal wall
    temperatures: Nu = the smallest eigenvalue of T'' = -Nu 6 y (1 - y) T, T(0) = T(1) = 0."""
    n = 20
    L, Pe = 16.0, 40.0                                                      # Pe = mean velocity * 2 H / diffusivity
    f = channel(n, L, 1.0, 1.0, 0.0)
    U = f.solve_numpy(np.zeros(f.domain.ne))
    d, k = f.domain, np.ones(f.domain.ne)
    c = Pe / (2.0 / 3.0 * 2.0)
    X = np.asarray(d.node_coords(), float)
    left = nodes(d, lambda X: X[:, 0] < 1e-12)
    wall = nodes(d, lambda X: (X[:, 1] < 1e-12) | (X[:, 1] > 1 - 1e-9))
    Q = np.zeros(d.nn)
    Q[wall] = d.h
    Q[wall[(X[wall, 0] < 1e-9) | (X[wall, 0] > L - 1e-9)]] = d.h / 2
    heat = AdvectionHeat(f, c, left, 0.0)
    T = heat.solve_numpy(k, U, Q)
    x = 12.0
    tw = T[np.flatnonzero((np.abs(X[:, 0] - x) < 1e-9) & (X[:, 1] < 1e-9))[0]]
    flux = 1.0 / (tw - _bulk(f, U, T, x)) * 2.0
    y, w = np.polynomial.legendre.leggauss(60)
    y, w = 0.5 * (y + 1), 0.5 * w
    m = np.arange(1, 31)
    S = np.sin(np.pi * np.outer(y, m))
    from scipy.linalg import eigh
    ref = float(eigh(np.diag((np.pi * m) ** 2 / 2), (S * (w * 6 * y * (1 - y))[:, None]).T @ S, eigvals_only=True)[0])
    Pe2 = 200.0
    c2 = Pe2 / (4.0 / 3.0)
    heat2 = AdvectionHeat(f, c2, np.concatenate([left, wall]), np.r_[np.zeros(len(left)), np.ones(len(wall))])
    T2 = heat2.solve_numpy(k, U, np.zeros(d.nn))
    a, b = 10.0, 14.0
    iso = -math.log((1 - _bulk(f, U, T2, b)) / (1 - _bulk(f, U, T2, a))) / (b - a) * Pe2 / 2
    print(f"\nNF12 uniform flux Nu {flux:.4f} (140/17 = {140 / 17:.4f}); isothermal {iso:.4f} (eigenvalue {ref:.4f})")
    assert abs(flux / (140 / 17) - 1) <= 0.01 and abs(iso / ref - 1) <= 0.01 and abs(ref - 7.5407) <= 1e-4


def _cooled(rho: float = 5.0) -> dict:
    cfg = _bend(rho, k_fluid=0.02, k_solid=1.0, heat_capacity=0.5, q_conductivity=3.0, inlet_temperature=0.0,
                source_density=2.0)
    cfg["physics"]["type"] = "conjugate_heat"
    cfg["objective"] = "thermal_compliance"
    cfg["constraints"] += [{"response": "mean_temperature", "upper": 10.0},
                           {"response": {"type": "peak_temperature", "T_max": 5.0}}]
    return cfg


def test_nf13_heat_balance() -> None:
    s = build_setup(_cooled()).study
    ph: ConjugateHeatPhysics = s.physics
    x = np.random.default_rng(7).uniform(0.2, 0.9, s.n_var)
    ev = s.evaluate(x, False)
    U, T = ev.U[: ph.flow.ndof, 0], ev.U[ph.flow.ndof:, 0]
    act = s.domain.active_elements
    k = ph.conductivities(torch.as_tensor(ev.xphys.ravel()[act])).numpy()
    b = ph.heat.advected_heat(U, T, k, ph.state_loads[ph.flow.ndof:, 0])
    print(f"\nNF13 {b}")
    assert abs(b["outflow"] - b["input"] - b["reaction"]) <= 1e-10 * b["input"] and b["input"] == pytest.approx(2.0)


def test_nf14_design_gradients_through_flow_and_heat() -> None:
    s = build_setup(_cooled()).study
    x = np.random.default_rng(7).uniform(0.3, 0.8, s.n_var)
    rows = _directional(s, x, 1e-3)
    ph = s.physics
    ev = s.evaluate(x)
    orig = AdvectionHeat.adjoint
    AdvectionHeat.adjoint = lambda self, k, U, T, G: (orig(self, k, U, T, G)[0], 0 * orig(self, k, U, T, G)[1])
    try:
        off = float(np.abs(s.evaluate(x).df0 - ev.df0).max() / np.abs(ev.df0).max())
    finally:
        AdvectionHeat.adjoint = orig
    print("\nNF14 " + ", ".join(f"{n} {e:.1e}" for n, e in rows) + f"; without the flow's part off by {off:.2f}; "
          f"T in [{ev.U[ph.flow.ndof:].min():.2f}, {ev.U[ph.flow.ndof:].max():.2f}]")
    assert max(e for _, e in rows) <= 1e-6 and off >= 1e-2


# ------------------------------------------------------------------------------------------------ configuration
def test_nf15_yaml_equals_the_python_objects_and_units() -> None:
    cfg = _bend(5.0)
    s = build_setup(cfg).study
    d = s.domain
    e = 1e-9
    inlet = nodes(d, lambda X: (X[:, 0] < e) & (X[:, 1] >= 0.5 - e) & (X[:, 1] <= 0.84))
    outlet = nodes(d, lambda X: (X[:, 1] < e) & (X[:, 0] >= 0.5 - e) & (X[:, 0] <= 0.84))
    rim = boundary_nodes(d)
    inner = np.setdiff1d(outlet, outlet[[0, -1]])                             # the ends belong to a wall face as well
    f = Flow(d, 0.1, 5.0, [fix(outlet, 0), parabolic_inlet(d, inlet, (1.0, 0.0)),
                           fix(np.setdiff1d(rim, np.concatenate([inlet, inner])), 0, 1)],
             [PressureCondition(outlet, 0.0)])
    x = s.default_start()
    ev = s.evaluate(x, False)
    a = torch.as_tensor(200.0 * (1e-5 + (1 - 1e-5) * ev.xphys.ravel() / (1 + 5 * (1 - ev.xphys.ravel()))))
    U = f.solve_numpy(a.numpy())
    e1 = float(np.abs(U - ev.U[:, 0]).max() / np.abs(U).max())
    assert np.allclose(x, 0.6)                                                # fluid_volume <= 0.4 starts at 1 - 0.4
    water = {"viscosity": "1e-3 Pa*s", "density": "1000 kg/m^3", "alpha_max": "2e6 Pa*s/m^2", "inlets": [
        {"where": {"type": "plane", "axis": "x", "at": "min"}, "velocity": ["2 mm/s", "0 mm/s"]}], "outlets": [
        {"where": {"type": "plane", "axis": "x", "at": "max"}}]}
    phi = {}
    for unit in ("m", "mm"):
        c = {**cfg, "units": {"length": unit, "force": "N"}, "domain": {"type": "box", "shape": [12, 6], "h": "1 mm",
                                                                        "thickness": "1 mm"},
             "physics": {"type": "flow", **water}}
        st = build_setup(c).study
        phi[unit] = st.evaluate(st.default_start(), False).f0
    e2 = abs(phi["mm"] / phi["m"] / 1e3 - 1)                                  # N mm / s = 1000 (N m / s)
    print(f"\nNF15 state {e1:.1e}; power m / mm {phi['m']:.4e} W, {e2:.1e}")
    assert e1 <= 1e-9 and e2 <= 1e-9


def test_nf16_refusals(tmp_path: Path) -> None:
    d = Domain((6, 6), h=1.0)
    rim, left = boundary_nodes(d), nodes(d, lambda X: X[:, 0] < 1e-12)
    with pytest.raises(ValueError, match="viscosity > 0"):
        Flow(d, 0.0)
    with pytest.raises(ValueError, match="net inflow"):
        Flow(d, 1.0, 0.0, [fix(rim, 0, 1), parabolic_inlet(d, left, (1.0, 0.0))])
    with pytest.raises(ValueError, match="2 components"):
        parabolic_inlet(d, left, (1.0, 0.0, 0.0))
    f = channel(4)
    with pytest.raises(ValueError, match="finite values"):
        f.solve_numpy(-np.ones(f.domain.ne))
    with pytest.raises(ValueError, match="fixed temperature"):
        AdvectionHeat(f, 1.0, np.array([], int), 0.0)
    with pytest.raises(ValueError, match="needs_density"):
        h = AdvectionHeat(f, 1.0, np.array([0]), 0.0)
        ConjugateHeatPhysics(f, h, np.zeros(f.nn), 1.0, 1.0, 1.0).solve(torch.ones(f.domain.ne), np.zeros((4 * f.nn, 1)))

    def error(**change) -> str:
        cfg = _bend(0.0)
        phys = change.pop("physics", {})
        with pytest.raises(ConfigError) as e:
            build_setup({**cfg, "physics": {**cfg["physics"], **phys}, **change})
        return str(e.value)
    top = {"type": "plane", "axis": "x", "at": "min"}
    assert "takes no supports" in error(supports=[{"type": "fixed", "where": top}])
    assert "needs inlets" in error(physics={"inlets": []})
    assert "2 components" in error(physics={"inlets": [{"where": top, "velocity": [1.0]}]})
    assert "velocity is required" in error(physics={"inlets": [{"where": top}]})
    assert "unknown key" in error(physics={"inlets": [{"where": top, "velocity": [1, 0], "speed": 1}]})
    assert "profile" in error(physics={"inlets": [{"where": top, "velocity": [1, 0], "profile": "plug"}]})
    assert "boundary of the part" in error(physics={"outlets": [{"where": {"type": "point", "at": [0.5, 0.5]}}]})
    assert "static state u" in error(objective="compliance")
    assert "conjugate_heat" in error(objective="mean_temperature")


def test_nf17_examples_run(tmp_path: Path) -> None:
    """The flow physics runs through the Study loop and reduces the dissipation of the uniform start."""
    cfg = _bend(0.0)
    cfg["run"] = {"max_iter": 12}
    s = build_setup(yaml.safe_load(yaml.safe_dump(cfg)))
    r = s.study.run(max_iter=12)
    first = s.study.evaluate(s.study.default_start(), False).f0
    print(f"\nNF17 dissipation {first:.4g} -> {r.objective:.4g}, fluid {1 - r.xphys.mean():.3f}")
    assert r.objective < 0.7 * first and isinstance(s.study.physics, FlowPhysics)


def test_post_hoc_point_fields_for_the_vtu_file() -> None:
    s = build_setup(_cooled()).study
    ev = s.evaluate(s.default_start(), False)
    f = s.physics.point_fields(ev.U)
    nn = s.domain.nn
    assert set(f) == {"velocity", "pressure", "temperature"} and f["velocity"].shape == (nn, 3)
    assert np.array_equal(f["velocity"][:, :2].ravel(), ev.U[: 2 * nn, 0]) and not f["velocity"][:, 2].any()
    assert np.array_equal(np.r_[f["pressure"], f["temperature"]], ev.U[2 * nn:, 0])
