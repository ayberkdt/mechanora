"""Fail-safe compliance and the damage check. Preregistration: docs/foundations/prereg/TMD_T5_fail_safe.md (FS1-FS8)."""
from __future__ import annotations

import copy
import json
from typing import Any

import numpy as np
import pytest
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.fem.elastic import Elasticity
from toporlogy.optimization.fail_safe import damage_patches, damage_scan


def own_element(nu: float, dim: int, h: float) -> np.ndarray:
    """Unit-modulus Q4 (plane stress) / H8 stiffness written here: 2-point Gauss, node order of ``Domain.corners``."""
    if dim == 2:
        D = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]]) / (1 - nu ** 2)
        pairs = [(0, 1)]
    else:
        D = np.zeros((6, 6))
        D[:3, :3] = nu
        D[range(3), range(3)] = 1 - nu
        D[range(3, 6), range(3, 6)] = (1 - 2 * nu) / 2
        D /= (1 + nu) * (1 - 2 * nu)
        pairs = [(0, 1), (1, 2), (0, 2)]
    c = np.asarray(Domain((1,) * dim).corners, float)
    g, K = 0.5 + 0.5 / np.sqrt(3) * np.array([-1.0, 1.0]), 0.0
    for q in np.stack(np.meshgrid(*[g] * dim, indexing="ij"), -1).reshape(-1, dim):
        N1 = np.where(c == 1, q, 1 - q)
        dN = np.stack([np.where(c[:, k] == 1, 1, -1) * np.delete(N1, k, 1).prod(1) for k in range(dim)]) / h
        B = np.zeros((dim + len(pairs), dim * len(c)))
        for a in range(dim):
            B[a, a::dim] = dN[a]
        for r, (a, b) in enumerate(pairs):
            B[dim + r, a::dim], B[dim + r, b::dim] = dN[b], dN[a]
        K = K + B.T @ D @ B * (h / 2) ** dim
    return np.asarray(K)


def _problem(dim: int) -> tuple[Domain, Elasticity, np.ndarray, np.ndarray]:
    d = Domain((8, 5) if dim == 2 else (5, 3, 3), h=0.5)
    X = np.asarray(d.node_coords(), float)
    left = np.flatnonzero(X[:, 0] < 1e-12)
    ph = Elasticity(d, (dim * left[:, None] + np.arange(dim)).ravel(), nu=0.3)
    F = np.zeros((d.ndof, 2))
    F[dim * (d.nn - 1) + 1, 0], F[dim * (d.nn - 1), 1] = -1.0, 0.4
    return d, ph, F, np.random.default_rng(3).uniform(0.2, 1.0, d.ne)


@pytest.mark.parametrize("dim", [2, 3])
def test_fs1_value_against_a_dense_solve(dim: int) -> None:
    d, ph, F, E = _problem(dim)
    P = damage_patches(d, 2, 1, [d.nn - 1])
    r = damage_scan(ph, E, F, P, loss=0.7, E_floor=1e-3, weights=[1.0, 0.5])
    ke, free, err = own_element(0.3, dim, d.h), np.setdiff1d(np.arange(d.ndof), ph.fixed), 0.0
    ijk = np.asarray(d.element_ijk())
    for case in range(len(P)):
        c = P.corners[case]
        inside = np.all((ijk >= c) & (ijk < c + 2), axis=1)                       # the patch, found from the coordinates
        Ed = np.where(inside, 0.3 * E + 0.7e-3, E)
        K = np.zeros((d.ndof, d.ndof))
        for e in range(d.ne):
            K[np.ix_(d.edof[e], d.edof[e])] += Ed[e] * ke
        U = np.linalg.solve(K[np.ix_(free, free)], F[free])
        want = float((F[free] * U).sum(axis=0) @ [1.0, 0.5])
        err = max(err, abs(r["compliance"][case] / want - 1))
    print(f"\nFS1 {dim}-D: {len(P)} damage cases, largest difference {err:.1e}")
    assert err <= 1e-10


def _cfg(**objective: Any) -> dict[str, Any]:
    return {"domain": {"type": "box", "shape": [12, 8]}, "material": {"E0": 2.0, "nu": 0.3},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]},
                                       "force": [0.0, -1.0]}]},
                           {"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]},
                                       "force": [0.3, 0.2]}]}],
            "chain": [{"type": "density_filter", "rmin": 1.5}],
            "objective": {"type": "fail_safe_compliance", "size": 3, **objective},
            "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 2}}


@pytest.mark.parametrize("objective", [{}, {"aggregate": "ks", "parameter": 20.0, "scale": 50.0},
                                       {"loss": 0.8, "stride": 2, "weights": [0.5, 2.0]}, {"protect": ["loads", "supports"]}])
def test_fs2_gradient(objective: dict[str, Any]) -> None:
    s = build_setup(_cfg(**objective)).study
    rng = np.random.default_rng(4)
    x, v = rng.uniform(0.3, 0.8, s.n_var), rng.normal(size=s.n_var)
    ad = float(s.evaluate(x).df0 @ v)

    def f(t: float) -> float:
        return float(s.evaluate(x + t * v, False).f0)
    h = 1e-3
    fd = (4 * (f(h) - f(-h)) / (2 * h) - (f(2 * h) - f(-2 * h)) / (4 * h)) / 3
    print(f"\nFS2 {objective}: {abs(ad / fd - 1):.1e}")
    assert abs(ad / fd - 1) <= 1e-6


@pytest.mark.parametrize("dim", [2, 3])
def test_fs3_bar_with_a_damaged_section(dim: int) -> None:
    """Tension bar, ν = 0, patch over the whole section: springs in series, c_d / c_0 = 1 + (p/L)(1/r − 1)."""
    n, p, loss = 12, 3, 0.75
    d = Domain((n,) + (2,) * (dim - 1))
    X = np.asarray(d.node_coords(), float)
    end = np.flatnonzero(X[:, 0] == n)
    fixed = [dim * i for i in np.flatnonzero(X[:, 0] == 0)] + [dim * i + k for k in range(1, dim)
                                                              for i in np.flatnonzero(X[:, k] == 0)]
    F = np.zeros(d.ndof)
    F[dim * end] = np.prod([np.where((X[end, k] == 0) | (X[end, k] == 2), 0.5, 1.0) for k in range(1, dim)], axis=0)
    r = damage_scan(Elasticity(d, fixed, nu=0.0), np.full(d.ne, 5.0), F, damage_patches(d, (p,) + (2,) * (dim - 1)),
                    loss=loss, E_floor=1e-9)
    want = 1 + p / n * (1 / ((1 - loss) + loss * 1e-9 / 5.0) - 1)
    err = np.abs(r["compliance"] / r["intact"] / want - 1).max()
    print(f"\nFS3 {dim}-D: {len(r['compliance'])} positions, ratio {want:.4f}, error {err:.1e}")
    assert len(r["compliance"]) == n // p and err <= 1e-10


def test_fs4_bounds_and_monotonicity() -> None:
    """Less stiffness anywhere never lowers the compliance; max ≤ p-norm ≤ N^(1/p) max."""
    s = build_setup(_cfg()).study
    x = np.random.default_rng(1).uniform(0.1, 1.0, s.n_var)
    ctx = s.context(torch.as_tensor(x), True)
    c = s.objective.per_damage(ctx).numpy()
    intact = float((np.asarray(s.F) * s.physics.solve_numpy(ctx.E.numpy().ravel(), s.F)).sum())
    J = float(s.objective(ctx))
    print(f"\nFS4 {len(c)} cases: intact {intact:.4g}, damaged {c.min():.4g} … {c.max():.4g}, p-norm {J:.4g}")
    assert c.min() >= intact * (1 - 1e-12) and c.max() * (1 - 1e-12) <= J <= len(c) ** (1 / 12) * c.max() * (1 + 1e-12)


def test_fs5_fail_safe_design_survives_what_the_nominal_design_does_not() -> None:
    base = {**_cfg(size=5), "domain": {"type": "box", "shape": [40, 20]}, "run": {"max_iter": 80, "tol": 1e-3},
            "chain": [{"type": "density_filter", "rmin": 1.8}, {"type": "heaviside_projection", "beta": 1.0}],
            "schedule": {"type": "beta_continuation", "beta_max": 16, "every": 15},
            "post": [{"type": "damage_check", "size": 5}]}
    base["load_cases"] = [{"loads": [{"type": "force", "where": {"type": "in_box", "lo": [40, 9], "hi": [40, 11]},
                                      "force": [0.0, -1.0]}]}]
    out = {}
    for name, obj in (("nominal", "compliance"), ("fail-safe", base["objective"])):
        st = build_setup({**copy.deepcopy(base), "objective": obj})
        res = st.study.run()
        out[name] = st.post[0][1](res, st.study, None) if isinstance(st.post[0], tuple) else st.post[0](res, st.study, None)
        print(f"\nFS5 {name}: {res.iterations} iterations, intact {out[name]['intact_compliance']:.3f}, "
              f"worst ratio {out[name]['worst_ratio']:.4g}, median {out[name]['median_ratio']:.3f}")
    price = out["fail-safe"]["intact_compliance"] / out["nominal"]["intact_compliance"]
    gain = out["nominal"]["worst_ratio"] / out["fail-safe"]["worst_ratio"]
    print(f"FS5 price {price:.3f} x intact compliance, worst loss ratio better by {gain:.3g}")
    assert gain >= 5 and 1.0 <= price <= 2.5


def test_fs6_no_loss_is_the_ordinary_compliance() -> None:
    a = build_setup(_cfg(loss=0.0, aggregate="max", parameter=None)).study
    b = build_setup({**_cfg(), "objective": "compliance"}).study
    x = np.random.default_rng(2).uniform(0.2, 1.0, a.n_var)
    ea, eb = a.evaluate(x), b.evaluate(x)
    r, g = abs(ea.f0 / eb.f0 - 1), float(np.abs(ea.df0 - eb.df0).max() / np.abs(eb.df0).max())
    print(f"\nFS6 value {r:.1e}, gradient {g:.1e}")
    assert r <= 1e-12 and g <= 1e-10


def test_fs7_patches_cover_the_design_and_protect_nodes() -> None:
    d = Domain((10, 7))
    P = damage_patches(d, 3)
    assert len(P) == 4 * 3 and P.covered.all() and P.skipped == 0                  # 0,3,6,7 along x; 0,3,4 along y
    assert len(damage_patches(d, 3, 1)) == 8 * 5
    corner = damage_patches(d, 3, 3, [0])
    assert len(corner) == 11 and corner.skipped == 1 and not corner.covered[0]
    at = {tuple(v): i for i, v in enumerate(np.asarray(d.node_coords(), int).tolist())}
    assert len(damage_patches(d, 3, 3, [at[3, 3]])) == 12               # on the border of every patch: keeps elements
    assert damage_patches(d, 3, 3, [at[1, 1]]).skipped == 1             # inside one patch: that patch is left out
    keep = np.zeros((10, 7), bool)
    keep[:3, :3] = True
    k = Domain((10, 7), keep=keep)
    assert len(damage_patches(k, 3)) == 11 and not damage_patches(k, 3).covered[k.keep.ravel()].any()
    for bad, text in (({"size": 11}, "larger than the domain"), ({"size": 2, "stride": 3}, "never be lost"),
                      ({"size": 0}, "positive integer"), ({"size": (10, 7), "protect": [0]}, "no damage case")):
        with pytest.raises(ValueError, match=text):
            damage_patches(d, **bad)


def test_fs8_yaml_refusals_and_damage_check_file(tmp_path: Any) -> None:
    c = _cfg()
    c["post"] = [{"type": "damage_check", "size": 3, "max_ratio": 1.0}]
    st = build_setup(c)
    P = damage_patches(st.study.domain, 3, None, np.flatnonzero(np.any(np.asarray(st.study.F) != 0, axis=1)) // 2)
    assert P.corners.tolist() == st.study.objective.patches.corners.tolist()
    assert P.skipped == 2 == st.study.objective.patches.skipped       # the patches that hold (12, 4) and (12, 0)
    res = st.study.run()
    step = st.post[0][1] if isinstance(st.post[0], tuple) else st.post[0]
    out = step(res, st.study, tmp_path)
    rows = json.loads((tmp_path / "damage_check.json").read_text(encoding="utf-8"))["cases"]
    assert out["passed"] is False and len(rows) == len(P) and max(r["ratio"] for r in rows) == out["worst_ratio"] > 1

    def error(**kw: Any) -> str:
        with pytest.raises(ConfigError) as e:
            build_setup({**_cfg(**kw.pop("objective", {})), **kw})
        return str(e.value)
    assert "larger than the domain" in error(objective={"size": 40})
    assert "protect" in error(objective={"protect": ["walls"]})
    assert "aggregate" in error(objective={"aggregate": "sum"})
    assert "needs physics elasticity" in error(physics="modal")
