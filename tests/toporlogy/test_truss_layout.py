"""Layout optimisation of trusses. Preregistration: docs/foundations/prereg/TMD_T11_truss_layout.md (TL1-TL9)."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
import pytest

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.optimization.truss_layout import domain_nodes, ground_structure, michell_number, truss_layout


def grid(nx: int, ny: int, h: float = 1.0) -> np.ndarray:
    return h * np.stack(np.meshgrid(np.arange(nx + 1), np.arange(ny + 1), indexing="ij"), -1).reshape(-1, 2).astype(float)


def at(X: np.ndarray, *p: float) -> int:
    return int(np.argmin(np.linalg.norm(X - np.array(p), axis=1)))


def wall(X: np.ndarray) -> np.ndarray:
    return np.repeat((X[:, 0] == X[:, 0].min())[:, None], X.shape[1], axis=1)


def test_tl1_two_bars() -> None:
    """A load along a wall at the distance d: two bars at ±45°, W = 2 F d."""
    X = grid(4, 12)
    f = np.zeros_like(X)
    f[at(X, 4, 6)] = [0, -3.0]
    r = truss_layout(X, wall(X), f, ground_structure(X))
    print(f"\nTL1 W = {r.volume:.12g} (2 F d = 24), {len(r.members)} bars of {r.n_potential}, {r.iterations} rounds")
    d = np.abs(X[r.members[:, 1]] - X[r.members[:, 0]])
    assert abs(r.volume - 24.0) <= 1e-9 and len(r.members) == 8 and np.all(d == 1.0)          # two chains of four at 45°


def _problems() -> list[tuple[str, tuple[Any, ...], dict[str, float]]]:
    X = grid(12, 6)
    f = np.zeros_like(X)
    f[at(X, 12, 3)] = [0.4, -1.0]
    Z = np.stack(np.meshgrid(*[np.arange(4.0)] * 2, np.arange(3.0), indexing="ij"), -1).reshape(-1, 3)
    g = np.zeros_like(Z)
    g[at(Z, 3, 1, 1)] = [0.2, 1.0, -0.5]
    two = np.zeros((*X.shape, 2))
    two[at(X, 12, 0), :, 0], two[at(X, 12, 6), :, 1] = [0, -1], [1, 0.5]
    return [("plane", (X, wall(X), f, ground_structure(X)), {}),
            ("unequal limits", (X, wall(X), f, ground_structure(X)), {"sigma_t": 2.0, "sigma_c": 0.7}),
            ("space", (Z, wall(Z), g, ground_structure(Z)), {}),
            ("two load cases", (X, wall(X), two, ground_structure(X)), {})]


@pytest.mark.parametrize("k", range(4))
def test_tl2_optimality_certificate(k: int) -> None:
    name, a, kw = _problems()[k]
    X, held, f, pot = a
    r = truss_layout(*a, **kw)
    f = f[:, :, None] if f.ndim == 2 else f
    d = X[r.members[:, 1]] - X[r.members[:, 0]]
    L = np.linalg.norm(d, axis=1)
    R = f.copy()
    for c in range(f.shape[2]):
        q = (r.forces[:, c] / L)[:, None] * d
        np.add.at(R[:, :, c], r.members[:, 0], q)
        np.add.at(R[:, :, c], r.members[:, 1], -q)
    eq = np.abs(R[~held]).max()
    st, sc = kw.get("sigma_t", 1.0), kw.get("sigma_c", 1.0)
    over = (np.maximum(r.forces / st, -r.forces / sc) - r.areas[:, None]).max()
    print(f"\nTL2 {name}: volume {r.volume:.6g}, gap {r.gap:.1e}, strain {r.worst_strain - 1:.1e}, equilibrium {eq:.1e}, "
          f"{r.n_used} of {r.n_potential} bars in {r.iterations} rounds")
    assert r.gap <= 1e-6 and r.worst_strain <= 1 + 1e-6 and eq <= 1e-7 and over <= 1e-9
    assert abs(float(L @ r.areas) / r.volume - 1) <= 1e-6


def _circle(m: int, n: int) -> float:
    """W of a unit force at R = 3 from a rigid circle of radius 1 over Michell's 2 F R ln(R/r0), minus one; m rings and n
    sectors of a polar grid."""
    r0, R = 1.0, 3.0
    t, rad = np.linspace(-0.6 * math.pi, 0.6 * math.pi, n + 1), np.geomspace(r0, R, m + 1)
    X = np.array([[a * math.cos(b), a * math.sin(b)] for a in rad for b in t])
    held = np.repeat((np.hypot(*X.T) < r0 * 1.0001)[:, None], 2, axis=1)
    f = np.zeros_like(X)
    f[at(X, R, 0)] = [0, 1.0]
    pot = ground_structure(X, lambda p: np.hypot(*p.T) >= r0 * 0.97)                           # not through the circle
    return truss_layout(X, held, f, pot, start_length=0.6).volume / (2 * R * math.log(R / r0)) - 1


@pytest.mark.slow
def test_tl3_michell_cantilever_on_a_circle() -> None:
    """Michell (1904)."""
    out = [_circle(*k) for k in ((6, 24), (10, 40), (14, 56))]
    print(f"\nTL3 above Michell's value by {', '.join(f'{v:.2%}' for v in out)}")
    assert out[0] > out[1] > out[2] >= -1e-6 and out[2] <= 0.02


def test_tl3b_post_hoc_grid_that_follows_the_spirals() -> None:
    """The optimal bars cross the radii at 45°. In TL3 ring and sector have the ratio 1.17, so no short bar has that
    direction and the error levels off; here ln(R/r0)/m = 1.2 π/n and it falls with the square of the spacing."""
    out = [_circle(*k) for k in ((7, 24), (14, 48))]
    print(f"\nTL3b above Michell's value by {', '.join(f'{v:.3%}' for v in out)}")
    assert 0 <= out[1] <= 0.4 * out[0] and out[1] <= 3e-3


def test_tl4_refinement_never_costs_material() -> None:
    v = []
    for k in (1, 2, 4):
        X = grid(6 * k, 3 * k, 1 / k)
        f = np.zeros_like(X)
        f[at(X, 6, 1.5) if k > 1 else at(X, 6, 1)] = [0, -1]
        f[:] = 0
        f[at(X, 6, 1)] = [0, -1]
        v.append(truss_layout(X, wall(X), f, ground_structure(X)).volume)
    print(f"\nTL4 nested grids: {', '.join(f'{a:.5f}' for a in v)}")
    assert v[0] >= v[1] * (1 - 1e-9) and v[1] >= v[2] * (1 - 1e-9) and v[2] > 0.9 * v[0]


def test_tl5_two_alternative_loads() -> None:
    """Equal limits: the best structure for loads f₁ or f₂ is the superposition of those for (f₁ ± f₂)/2."""
    X = grid(8, 4)
    pot = ground_structure(X)
    f = np.zeros((*X.shape, 2))
    f[at(X, 8, 4), :, 0], f[at(X, 8, 0), :, 1] = [0.3, -1.0], [0.8, 0.5]
    both = truss_layout(X, wall(X), f, pot).volume
    parts = sum(truss_layout(X, wall(X), 0.5 * (f[:, :, 0] + s * f[:, :, 1]), pot).volume for s in (1, -1))
    print(f"\nTL5 {both:.9f} against {parts:.9f}")
    assert abs(both / parts - 1) <= 1e-7


def test_tl6_member_adding_finds_the_full_optimum() -> None:
    X = grid(8, 5)
    f = np.zeros_like(X)
    f[at(X, 8, 1)] = [0, -1]
    pot = ground_structure(X)
    a, b = truss_layout(X, wall(X), f, pot), truss_layout(X, wall(X), f, pot, start_length=100.0)
    every = np.stack(np.triu_indices(len(X), 1), axis=1)
    allbars = truss_layout(X, wall(X), f, every, start_length=100.0)
    print(f"\nTL6 adding {a.volume:.9f} ({a.n_used} bars), all at once {b.volume:.9f} ({b.n_used}), with overlaps "
          f"{allbars.volume:.9f} ({allbars.n_potential})")
    assert abs(a.volume / b.volume - 1) <= 1e-7 and abs(a.volume / allbars.volume - 1) <= 1e-7 and a.n_used < b.n_used


def test_tl7_part_with_a_corner() -> None:
    void = np.zeros((8, 8), bool)
    void[4:, 4:] = True
    d, full = Domain((8, 8), void=void), Domain((8, 8))
    X = np.asarray(d.node_coords(), float)
    fixed = np.array([2 * i + k for i in np.flatnonzero((X[:, 1] == 8) & (X[:, 0] <= 4)) for k in range(2)])
    F = np.zeros(d.ndof)
    F[2 * at(X, 8, 2) + 1] = -1.0
    W, lay, s = michell_number(d, fixed, F)
    a, b = lay.nodes[lay.members[:, 0]], lay.nodes[lay.members[:, 1]]
    p = np.concatenate([a + t * (b - a) for t in np.linspace(0.01, 0.99, 99)])
    Wf = michell_number(full, fixed, F)[0]
    print(f"\nTL7 L-shape W = {W:.4f}, in the full square {Wf:.4f}, stride {s}")
    assert not np.any((p[:, 0] > 4 + 1e-6) & (p[:, 1] > 4 + 1e-6)) and Wf - W <= 1e-9
    assert len(domain_nodes(d)) == 81 - 16 and len(domain_nodes(full, 2)) == 25


def test_tl8_reference_for_an_optimised_cantilever(tmp_path: Any) -> None:
    c = {"domain": {"type": "box", "shape": [60, 30]}, "material": {"E0": 2.0, "nu": 0.3},
         "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
         "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": [0.0, -1.0]}]}],
         "chain": [{"type": "density_filter", "rmin": 1.6}, {"type": "heaviside_projection", "beta": 1.0}],
         "schedule": {"type": "beta_continuation", "beta_max": 32, "every": 20}, "objective": "compliance",
         "constraints": [{"response": "volume", "upper": 0.3}], "optimizer": "mma", "run": {"max_iter": 140, "tol": 1e-3},
         "post": [{"type": "michell_reference", "max_nodes": 500, "max_ratio": 1.5}]}
    st = build_setup(c)
    res = st.study.run(max_iter=140, tol=1e-3)
    out = st.post[0][1](res, st.study, tmp_path)
    rec = json.loads((tmp_path / "michell_reference.json").read_text(encoding="utf-8"))
    print(f"\nTL8 {out['summary']}; W {out['michell_number']:.3f}, compliance {out['compliance']:.3f}, volume {out['solid_volume']:.0f}")
    assert out["passed"] and 0.9 <= out["ratio"] <= 1.4 and out["optimality_gap"] <= 1e-6
    assert len(rec["truss"]) == out["bars"] and abs(sum(b["area"] * math.dist(b["from"], b["to"]) for b in rec["truss"])
                                                    / out["michell_number"] - 1) <= 1e-6

    def error(**kw: Any) -> str:
        with pytest.raises(ConfigError) as e:
            build_setup({**c, **kw})
        return str(e.value)
    assert "needs one load case" in error(load_cases=c["load_cases"] * 2)
    assert "needs physics elasticity" in error(physics={"type": "nonlinear_elasticity"}, objective="end_compliance")


def test_tl7b_post_hoc_loaded_nodes_off_the_coarse_grid() -> None:
    """Found by the example: with a stride of 4 and three loaded nodes one element apart, the first ground structure
    held only the short bars between them, and doubling its length reached no other bar."""
    d = Domain((24, 12))
    X = np.asarray(d.node_coords(), float)
    fixed = np.array([2 * i + k for i in np.flatnonzero(X[:, 0] == 0) for k in range(2)])
    F = np.zeros(d.ndof)
    for y in (5, 6, 7):
        F[2 * at(X, 24, y) + 1] = -1 / 3
    coarse, lay, s = michell_number(d, fixed, F, 40)
    fine = michell_number(d, fixed, F, 400)
    print(f"\nTL7b W {coarse:.3f} at stride {s} ({len(lay.nodes)} nodes), {fine[0]:.3f} at stride {fine[2]}")
    assert s == 4 and fine[2] == 1 and 1.0 <= coarse / fine[0] <= 1.05


def test_tl9_refusals() -> None:
    X = grid(2, 2)
    pot = ground_structure(X)
    f = np.zeros_like(X)
    with pytest.raises(ValueError, match="no load"):
        truss_layout(X, wall(X), f, pot)
    f[at(X, 2, 1)] = [0, -1.0]
    with pytest.raises(ValueError, match="mechanism"):
        truss_layout(X, np.zeros_like(X, bool), f, pot)
    with pytest.raises(ValueError, match="stress limits"):
        truss_layout(X, wall(X), f, pot, sigma_c=0.0)
