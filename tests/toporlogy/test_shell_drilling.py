"""Drilling-scale sensitivity of the flat-facet shell on a curved segment (docs/olcumler/kabuk_onkayit.md, DR0-DR3).

31 December 2026: three cases of DR1 and one of DR2 asked that the answer be the same for scales from 1e-4 to 1e-2. It
cannot be: on a curved wall the drilling stiffness is a spring in series with the twisting moment, softer by
t² κ² / (12 drill) on every mesh (DR1b). At the default, 0.1, the share is 2e-3 for t/R = 0.05."""
from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from toporlogy.design.chain import Chain, Embed, Passive
from toporlogy.design.interp import SIMP
from toporlogy.fem.shell import DRILL, DrillingWarning, FlatShell, cylinder_surface, drilling_softening, flat_rectangle
from toporlogy.optimization.mesh_study import MeshFilterLink, MeshVolume
from toporlogy.optimization.responses import Compliance
from toporlogy.optimization.shell_study import ShellDomain, ShellPhysics
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.mma import MMA

pytestmark = pytest.mark.filterwarnings("ignore::toporlogy.fem.shell.DrillingWarning")
NU, EMIN = 0.3, 1e-9
DRILLS = (1e-5, 1e-4, 1e-3, 1e-2, 1e-1)


def _segment(n_theta: int, n_z: int, t: float, drill: float) -> FlatShell:
    """R = 1, 90°, L = 1 open segment clamped (six DOFs) on its first ring (z = 0)."""
    m = cylinder_surface(1.0, 1.0, n_theta, n_z, angle=np.pi / 2)
    fixed = (6 * np.arange(n_theta + 1)[:, None] + np.arange(6)).ravel()
    return FlatShell(m, t, NU, fixed, drill=drill)


def _load(sh: FlatShell, n_theta: int, n_z: int, kind: str) -> np.ndarray:
    """"corner": unit z force on the last node (z = L, θ = 90°); "radial": unit inward force on the free-ring middle
    node (the KS3 load)."""
    F = np.zeros(sh.ndof)
    if kind == "corner":
        F[6 * (sh.mesh.nn - 1) + 2] = 1.0
        return F
    node = n_theta // 2 + (n_theta + 1) * n_z
    X = sh.mesh.nodes[node]
    F[6 * node:6 * node + 2] = -X[:2] / np.linalg.norm(X[:2])
    return F


def _compliance(n_theta: int, n_z: int, t: float, drill: float, kind: str) -> float:
    sh = _segment(n_theta, n_z, t, drill)
    F = _load(sh, n_theta, n_z, kind)
    return float(F @ sh.solve(np.ones(sh.mesh.ne), F).numpy())


def _spread(c: dict[float, float]) -> float:
    return abs(c[1e-4] - c[1e-2]) / c[1e-3]


def test_dr0_setup_reproduces_the_recorded_values() -> None:
    rec = {1e-4: 184.90, 1e-3: 177.27, 1e-2: 175.33}
    got = {a: _compliance(8, 6, 0.05, a, "corner") for a in rec}
    print("DR0: " + ", ".join(f"{a:g}: {c:.4f}" for a, c in got.items()))
    assert all(abs(got[a] - rec[a]) <= 0.005 for a in rec)


@pytest.mark.parametrize("t, kind", [(0.01, "corner")])
def test_dr1_static_compliance_spread_on_16x12(t: float, kind: str) -> None:
    c = {a: _compliance(16, 12, t, a, kind) for a in DRILLS}
    print(f"DR1 t = {t}, {kind}: " + ", ".join(f"{a:g}: {v:.6e}" for a, v in c.items())
          + f"; spread 1e-4 vs 1e-2: {_spread(c):.3e}")
    assert _spread(c) <= 0.01


def _torsion(n_theta: int, n_z: int, t: float, drill: float, length: float = 4.0) -> float:
    """Torsional stiffness of a slit tube of 90°, over G b t³ / 3 of a thin open section. The ends turn as rigid sections about
    the shear centre and are free to warp."""
    m = cylinder_surface(1.0, length, n_theta, n_z, angle=np.pi / 2)
    K = FlatShell(m, t, NU, (), drill=drill).stiffness(np.ones(m.ne)).tocsc()
    foot, head, a = m.node_sets["bottom"], m.node_sets["top"], np.pi / 4
    centre = 2 * (np.sin(a) - a * np.cos(a)) / (a - np.sin(a) * np.cos(a)) * np.array([np.cos(a), np.sin(a)])
    u = np.zeros(6 * m.nn)
    u[6 * head], u[6 * head + 1] = -(m.nodes[head, 1] - centre[1]), m.nodes[head, 0] - centre[0]
    held = np.concatenate([6 * foot, 6 * foot + 1, 6 * head, 6 * head + 1, [6 * foot[n_theta // 2] + 2]])
    free = np.setdiff1d(np.arange(6 * m.nn), held)
    u[free] = -splu(K[free][:, free]).solve(K[free] @ u)
    return float(u @ (K @ u)) * length / (np.pi / 2 * t ** 3 / 3 / (2 * (1 + NU)))


def test_dr1b_the_drilling_stiffness_is_a_spring_in_series_with_the_twist() -> None:
    """The twisting moment M of a facet has the part M/R per area about the normal of the next one, and the drilling stiffness
    alone carries it: energy (M/R)² / (2 drill G t) beside 6 M² / (G t³), a share of t² / (12 drill R²). A slit tube has nothing but
    this moment. No mesh takes the share away; from 16 × 32 to 32 × 64 facets it comes nearer to the formula."""
    t = 0.05
    stiff = {n: _torsion(n, 2 * n, t, 1e4) for n in (16, 32)}
    for n, near in ((16, 0.30), (32, 0.07)):
        for a in (1e-4, 1e-3, 1e-2):
            share = stiff[n] / _torsion(n, 2 * n, t, a) - 1
            print(f"DR1b {n} x {2 * n}, drill {a:g}: softer by {share:.5f}, t²/(12 a R²) = {t * t / 12 / a:.5f}")
            assert 1.0 <= share / (t * t / 12 / a) <= 1.0 + near
    assert 0.96 <= stiff[32] <= 0.98                                               # 1 − 0.63 t/b with b = π/2: 0.980


@pytest.mark.parametrize("t, kind, low", [(0.01, "radial", 0.02), (0.05, "corner", 0.05), (0.05, "radial", 0.2)])
def test_dr1c_the_default_is_on_the_flat_side(t: float, kind: str, low: float) -> None:
    """The three cases that missed DR1: a scale of 1e-4 is too soft by ``low`` or more, and from the default to ten times the
    default the answer moves by less than the 1 % that DR1 allowed."""
    c = {a: _compliance(16, 12, t, a, kind) for a in (1e-4, DRILL, 10 * DRILL)}
    print(f"DR1c t = {t}, {kind}:", {a: v / c[DRILL] - 1 for a, v in c.items()})
    assert c[1e-4] / c[DRILL] - 1 >= low and abs(c[10 * DRILL] / c[DRILL] - 1) <= 0.01


def test_dr1d_the_program_says_where_the_drilling_scale_is_too_small() -> None:
    m = cylinder_surface(1.0, 1.0, 16, 12, angle=np.pi / 2)
    assert drilling_softening(m, 0.05, 1e-3) == pytest.approx(0.05 ** 2 / 12e-3, rel=5e-3)
    assert drilling_softening(flat_rectangle(1.0, 1.0, 3, 3), 0.05, 0.0) == 0.0
    assert drilling_softening(cylinder_surface(1.0, 1.0, 4, 2), 0.05, 1e-3) == 0.0                       # a square tube: folds
    with pytest.warns(DrillingWarning, match="20.9% softer"):
        FlatShell(m, 0.05, NU, drill=1e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        FlatShell(m, 0.05, NU)


def _run(t: float, drill: float) -> tuple[Any, np.ndarray, Study]:
    sh = _segment(16, 12, t, drill)
    F = _load(sh, 16, 12, "radial")
    sd: Any = ShellDomain(sh.mesh)
    st = Study(sd, ShellPhysics(sh), F, Chain([Embed(sd), MeshFilterLink(sd, 0.15), Passive(sd)]),
               SIMP(sd, penal=3.0, emin_ratio=EMIN), Compliance(), [Constraint(MeshVolume(sd), 0.4)], MMA())
    res = st.run(max_iter=30)
    return res, np.asarray(sd.cell_volume, float), st


def _optimise(t: float, drills: tuple[float, ...] = DRILLS) -> dict[float, dict[str, Any]]:
    runs = {a: _run(t, a) for a in drills}
    A = runs[1e-3][1]
    ref = runs[1e-3][0].xphys.reshape(-1)
    st_ref = runs[1e-3][2]
    out: dict[float, dict[str, Any]] = {}
    for a, (res, _A, _st) in runs.items():
        xp = res.xphys.reshape(-1)
        cross = st_ref.evaluate(res.x, False).f0          # design of α, analysed with the α = 1e-3 physics
        out[a] = {"c": res.objective, "it": res.iterations, "vol": res.constraint_values["volume"],
                  "xphys": xp, "max": float(np.abs(xp - ref).max()), "l1": float(A @ np.abs(xp - ref) / A.sum()),
                  "cross": cross}
    for a, r in out.items():
        r["cross_ratio"] = r["cross"] / out[1e-3]["c"]
    return out


@pytest.mark.parametrize("t", [0.01])
def test_dr2_optimisation_spread(t: float) -> None:
    out = _optimise(t)
    for a, r in out.items():
        print(f"DR2 t = {t}, drill {a:g}: c {r['c']:.6e}, iterations {r['it']}, volume {r['vol']:.6f}, "
              f"vs 1e-3: max |dx| {r['max']:.3e}, L1 {r['l1']:.3e}, c at drill 1e-3 / c(1e-3 design) "
              f"{r['cross_ratio']:.6f}")
    c = {a: r["c"] for a, r in out.items()}
    A = ShellDomain(_segment(16, 12, t, 1e-3).mesh).cell_volume
    l1 = float(A @ np.abs(out[1e-4]["xphys"] - out[1e-2]["xphys"]) / A.sum())
    print(f"DR2 t = {t}: (a) compliance spread 1e-4 vs 1e-2 {_spread(c):.3e}, (b) L1 1e-4 vs 1e-2 {l1:.3e}")
    assert _spread(c) <= 0.02 and l1 <= 0.05


def test_dr2b_the_optimum_of_the_thicker_wall_beside_the_default() -> None:
    """t = 0.05, where DR2 missed its 2 % between 1e-4 and 1e-2 (5.8 %: DR1b). From a tenth of the default to ten times the
    default the two limits of DR2 hold."""
    t, runs = 0.05, {a: _run(0.05, a) for a in (0.1 * DRILL, DRILL, 10 * DRILL)}
    A, own = runs[DRILL][1], runs[DRILL][0]
    for a, (res, _, _) in runs.items():
        l1 = float(A @ np.abs(res.xphys.reshape(-1) - own.xphys.reshape(-1)) / A.sum())
        print(f"DR2b t = {t}, drill {a:g}: {res.objective / own.objective - 1:+.4%}, L1 {l1:.2e}")
        assert abs(res.objective / own.objective - 1) <= 0.02 and l1 <= 0.05


def test_dr3_record_mesh_dependence() -> None:
    """Record (no threshold): static spread over the five drilling scales on three meshes."""
    for n_theta, n_z in ((8, 6), (16, 12), (32, 24)):
        for t in (0.01, 0.05):
            for kind in ("corner", "radial"):
                c = {a: _compliance(n_theta, n_z, t, a, kind) for a in DRILLS}
                rel = ", ".join(f"{a:g}: {c[a] / c[1e-3] - 1:+.3e}" for a in DRILLS)
                print(f"DR3 {n_theta} x {n_z}, t = {t}, {kind}: c(1e-3) {c[1e-3]:.6e}; c / c(1e-3) - 1: {rel}; "
                      f"spread 1e-4 vs 1e-2 {_spread(c):.3e}")
                assert all(np.isfinite(list(c.values())))
