"""The sandwich panel of a small satellite (examples/foundations/composite_panel.py) against solutions that share no code
with it (docs/foundations/prereg/SD7b_composite_panel.md, PN1 to PN8)."""
from __future__ import annotations

import functools
import sys
from itertools import permutations
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
from numpy.polynomial import legendre
from scipy.linalg import eigh
from scipy.optimize import minimize
from test_laminate_study import held

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.laminate_failure import ply_failure_index

sys.path.insert(0, str(Path(__file__).parents[2] / "examples" / "foundations"))
import composite_panel as cp  # noqa: E402

HALF, CORE = (45.0, -45.0, 0.0, 90.0), 19.0


# ------------------------------------------------------------------------------------------------- PN1 effective masses
def test_pn1_effective_masses() -> None:
    """Closed forms: simply supported plate 64/(π⁴ m² n²), cantilever 0.6131, 0.1883, 0.0647; all modes together."""
    sec = LaminateSection.isotropic(70000.0, 0.3, 1.0, rho=2.7e-9)
    m = flat_rectangle(300.0, 200.0, 24, 16)
    sh = LaminatedShell(m, sec, held(m, {"left": (0, 1, 2, 3), "right": (0, 1, 2, 3), "bottom": (0, 1, 2, 4), "top": (0, 1, 2, 4)}))
    mass, total = sh.effective_masses(sh.modes(12)[1])
    plate = np.sort(mass[:, 2] / total)[::-1][:3]
    beam = flat_rectangle(200.0, 10.0, 40, 2)
    cantilever = LaminatedShell(beam, LaminateSection.isotropic(70000.0, 0.0, 1.0, rho=2.7e-9), held(beam, {"left": tuple(range(6))}))
    share, whole = cantilever.effective_masses(cantilever.modes(8)[1])
    first = np.sort(share[:, 2] / whole)[::-1][:3]
    small = flat_rectangle(30.0, 20.0, 3, 2)
    few = LaminatedShell(small, sec, held(small, {"left": tuple(range(6))}))
    few.add_point_mass(small.node_sets["right"], 1e-6)
    K, M, on = few.factorized()[0].toarray(), few.mass_matrix().toarray(), few.free
    mu, v = eigh(M[np.ix_(on, on)], K)                              # the drilling rotations have no mass: μ = 0
    phi = np.zeros((few.ndof, int((mu > 1e-9 * mu.max()).sum())))
    phi[on] = v[:, mu > 1e-9 * mu.max()]
    every, everything = few.effective_masses(phi)
    r = np.zeros((few.ndof, 3))
    for c in range(3):
        r[c::6, c] = 1.0
    red = (M @ r)[on]                                               # what the free nodes see when the supports move
    want = np.einsum("ic,ic->c", red, np.linalg.lstsq(M[np.ix_(on, on)], red, rcond=1e-12)[0])
    print("PN1 plate", plate, "cantilever", first, "all modes", every.sum(axis=0) / want, "of the total", want / everything)
    assert np.abs(plate / (64 / np.pi ** 4 * np.array([1, 1 / 9, 1 / 9])) - 1).max() <= 0.02
    assert np.abs(first / np.array([0.61308, 0.18830, 0.06474]) - 1).max() <= 0.02
    assert np.abs(every.sum(axis=0) / want - 1).max() <= 1e-6 and (want < everything).all()
    assert everything == pytest.approx(30 * 20 * 2.7e-9 + 1e-6, rel=1e-12) and total == pytest.approx(300 * 200 * 2.7e-9, rel=1e-12)


# ------------------------------------------------------------------------------------------------- PN2 Ritz
def ritz(s: LaminateSection, inertia: np.ndarray, xy: np.ndarray, m: np.ndarray, n: int) -> tuple[Any, ...]:
    """Shear deformable plate with w = 0 on its edges: w = (1 − x²)(1 − y²) Σ, rotations Σ of products of Legendre
    polynomials. Stiffness, mass with the point masses ``m`` at ``xy``, geometric matrices of N_x, N_y, N_xy, values of w
    at ``xy`` and its integral."""
    a, b = cp.A, cp.B
    x, wx = legendre.leggauss(n + 6)

    def one(t: np.ndarray) -> tuple[np.ndarray, ...]:
        e = np.eye(n)
        P = np.array([legendre.legval(t, e[i]) for i in range(n)])
        d = np.array([legendre.legval(t, legendre.legder(e[i])) if i else 0 * t for i in range(n)])
        return P, d, (1 - t * t) * P, (1 - t * t) * d - 2 * t * P
    P, d, W, dW = one(x)
    W2, o = np.outer(wx, wx).ravel() * a * b / 4, np.zeros((n * n, len(x) ** 2))

    def two(f: np.ndarray, g: np.ndarray) -> np.ndarray:
        return np.einsum("ix,jy->ijxy", f, g).reshape(n * n, -1)

    def form(f: np.ndarray, g: np.ndarray, c: float) -> np.ndarray:
        return np.einsum("aq,bq,q->ab", f, g, c * W2, optimize=True)
    w, r = np.vstack([two(W, W), o, o]), two(P, P)
    sx, sy = np.vstack([two(dW, W) * 2 / a, o, o]), np.vstack([two(W, dW) * 2 / b, o, o])
    fx, fy = np.vstack([o, r, o]), np.vstack([o, o, r])
    rx, ry = two(d, P) * 2 / a, two(P, d) * 2 / b
    kap = [np.vstack([o, rx, o]), np.vstack([o, o, ry]), np.vstack([o, ry, rx])]
    gam = [sx + fx, sy + fy]
    K = sum(form(kap[i], kap[j], s.D[i, j]) for i in range(3) for j in range(3)) + \
        sum(form(gam[i], gam[j], s.shear_stiffness[i, j]) for i in range(2) for j in range(2))
    at = np.einsum("ip,jp->ijp", one(2 * xy[:, 0] / a - 1)[2], one(2 * xy[:, 1] / b - 1)[2]).reshape(n * n, -1)
    at = np.vstack([at, 0 * at, 0 * at])
    M = form(w, w, inertia[0]) + form(fx, fx, inertia[2]) + form(fy, fy, inertia[2]) + (at * m) @ at.T
    return K, M, [form(sx, sx, 1.0), form(sy, sy, 1.0), form(sx, sy, 1.0) + form(sy, sx, 1.0)], at, w @ W2


def test_pn2_panel_against_a_polynomial_solution() -> None:
    """Lowest frequency with the box, bifurcation under both launch loads and deflection at the box."""
    p = cp.Panel(48)
    model, q = cp.laid(p, HALF, CORE)
    s, xy = model.sections(q.numpy())[0], p.mesh.nodes[p.box][:, :2]
    m = np.full(len(xy), cp.BOX_MASS / len(xy))
    out = []
    for n in (10, 13):
        K, M, G, at, area = ritz(s, model.state(q).I[0].numpy(), xy, m, n)                          # type: ignore[index]
        g = -cp.ACC * cp.G0
        w = at.T @ np.linalg.solve(K, cp.SURFACE * g * area + at @ (m * g))
        out.append([np.sqrt(eigh(K, M, eigvals_only=True, subset_by_index=[0, 0])[0]) / (2 * np.pi),
                    1 / eigh(cp.NY * G[1], K, eigvals_only=True)[-1], 1 / eigh(-cp.NXY * G[2], K, eigvals_only=True)[-1],
                    w.min()])
    f, ctx = cp.all_margins(p, HALF, CORE), cp.state_of(p, HALF, CORE)
    fe = np.array([np.sqrt(f["frequency"]) * cp.F_MIN, f["buckling, launch 1"] * cp.BUCKLING,
                   f["buckling, launch 2"] * cp.BUCKLING, float(ctx.U[6 * p.box + 2, 0].min())])     # type: ignore[index]
    print("PN2 polynomials", out, "shell", fe, "deviation", fe / out[1] - 1)
    assert np.abs(np.array(out[0]) / out[1] - 1).max() <= 5e-3
    assert np.abs(fe / out[1] - 1).max() <= 0.01


# ------------------------------------------------------------------------------------------------- PN3, PN4 whole plies
@functools.cache
def coarse() -> dict[str, Any]:
    return cp.lightest_stack(12, tuple(range(16, 22)), (4, 5), say=lambda s: None)


def test_pn3_every_sequence_with_the_next_core() -> None:
    """All twelve sequences that the rules allow, with the core of the result and with one millimetre less, by the
    complete model on the finer mesh."""
    r, fine = coarse(), cp.Panel(24)
    allowed = [(o, *v) for o in (45.0, -45.0) for v in permutations((-o, 0.0, 90.0))]
    passes = {c: [s for s in allowed if min(cp.all_margins(fine, s, c).values()) >= 1.0] for c in (r["core"] - 1, r["core"])}
    print("PN3", r["half"], r["core"], r["panel_mass_kg"], "checked", r["checked"], "pass", passes)
    assert passes[r["core"] - 1] == [] and tuple(r["half"]) in passes[r["core"]] and len(passes[r["core"]]) <= 6
    assert r["broken_rules"] == []
    masses = [x["mass_per_area"] * cp.A * cp.B * 1e3 for x in r["excluded"]]
    assert masses == sorted(masses) and masses[-1] < r["panel_mass_kg"]
    assert r["proven"] and all(x["result"] == "excluded" and x["bound"] < 1.0 for x in r["excluded"])


@pytest.mark.slow
def test_pn4_continuous_design_against_slsqp() -> None:
    """The same functions, another optimizer, another start."""
    first, study = cp.continuous_design(12), cp.continuous_problem(12)
    calls: dict[bytes, Any] = {}

    def ev(x: np.ndarray) -> Any:
        k = np.asarray(x, float).tobytes()
        if k not in calls:
            calls[k] = study.evaluate(np.clip(x, 0, 1))
        return calls[k]
    x0, scale = np.array([0.6, 0.2, 0.5, 0.8]), ev(np.array([0.6, 0.2, 0.5, 0.8])).f0
    out = minimize(lambda x: ev(x).f0 / scale, x0, jac=lambda x: ev(x).df0 / scale, method="SLSQP", bounds=[(0, 1)] * 4,
                   constraints={"type": "ineq", "fun": lambda x: -ev(x).g, "jac": lambda x: -ev(x).dg},
                   options={"ftol": 1e-9, "maxiter": 18})            # the aggregates adapt from call to call: no exact stop
    print("PN4 GCMMA", first["panel_mass_kg"], first["active"], "SLSQP", out.fun * scale * 1e3, ev(out.x).g.max(), out.nit)
    assert ev(out.x).g.max() <= 1e-3 and first["feasible"]
    assert abs(first["panel_mass_kg"] / (out.fun * scale * 1e3) - 1) <= 2e-3
    assert first["panel_mass_kg"] <= coarse()["panel_mass_kg"]


# ------------------------------------------------------------------------------------------------- PN5 to PN7
def test_pn5_an_imperfect_panel() -> None:
    """Deflection against (λ w + λ/λ_c a)/(1 − λ/λ_c), and strength below that of the linear analysis."""
    p = cp.Panel(12)
    r = cp.beyond_buckling(p, HALF, CORE)
    path, lam = np.array(r["path"]), r["bifurcation"]
    ctx = cp.state_of(p, HALF, CORE)
    model, u = ctx.physics.model, ctx.U[:, 0].numpy()                                               # type: ignore[index]
    w, s = float(np.abs(u[2::6]).max()), model.sections(np.array([CORE]))[0]
    stress = np.asarray(s.ply_stresses(model.shell.strains(u)[:, 0]))[:, [0, 1, 2, 3, 5, 6, 7, 8]]
    linear = 1.0 / float(ply_failure_index(stress, "hashin", p.ply.strength)[0].max())              # type: ignore[arg-type]
    f = path[:, 0]
    guess = (f * w + r["amplitude_mm"] * f / lam) / (1 - f / lam)
    low = f <= 0.5 * lam + 1e-9
    print("PN5", {k: v for k, v in r.items() if k != "path"}, "deflection", np.round(path[low, 1] / guess[low] - 1, 4),
          "first ply failure of the linear analysis", linear)
    assert np.abs(path[low, 1] / guess[low] - 1).max() <= 0.08
    first = r["reached"]["first ply"]                                      # keys since SD11, which computes all limits
    assert first is not None and cp.SAFETY <= first < linear and r["capacity"] >= 1.0
    assert r["reached"]["wrinkling"] is not None and r["reached"]["wrinkling"] >= cp.SAFETY and path[-1, 2] < 0.17


def test_pn6_hole_and_delaminations() -> None:
    """The hole against the measured strength of a laminate of the same plies and shares; the rows of the delaminations
    against the index of the design."""
    p = cp.Panel(12)
    h = cp.hole_in_a_face(p, HALF, 50.0)
    ctx, G = cp.state_of(p, HALF, CORE), p.tough.matrix_tension
    rows, margins = cp.delaminations(ctx, HALF, CORE, G), cp.all_margins(p, HALF, CORE)
    index = [r["energy_over_critical"] ** 0.5 for r in rows[:-1]]
    from_design = [1 / margins[k] for k in margins if k.startswith("delamination")]
    print("PN6", h, rows, index, from_design)
    assert h["passed_largest_load"] and abs(h["strength_mpa"] / h["tested_mpa"] - 1) <= 0.12
    assert h["first_damage_mpa"] < h["strength_mpa"]
    assert np.allclose(index, from_design, rtol=1e-6)
    sizes = [r["opens_from_mm"] for r in rows]
    assert sizes == sorted(sizes) and rows[-1]["energy_over_critical"] is None


@pytest.mark.slow
def test_pn7_complete_run() -> None:
    """The example as a user starts it: the design of the coarse search, every requirement met, the mesh."""
    r = cp.run(24, say=lambda s: None)
    m, c = r["margins"], cp.all_margins(cp.Panel(24), tuple(r["whole_plies"]["half"]), r["whole_plies"]["core"])
    change = {k: m[k] / c[k] - 1 for k in m}
    print("PN7", r, "from 24 to 48 elements", {k: round(v, 4) for k, v in change.items()})
    assert min(m.values()) >= 1.0 and r["governing"] == "frequency"
    assert (r["whole_plies"]["core"], len(r["whole_plies"]["half"])) == (coarse()["core"], 4)
    assert max(abs(change[k]) for k in ("frequency", "buckling, launch 1", "buckling, launch 2")) <= 0.03
    f = r["dynamics"]["frequencies_hz"]
    assert abs((f[0] / cp.F_MIN) ** 2 / m["frequency"] - 1) <= 1e-3 and r["dynamics"]["effective_mass_share"][0][2] > 0.9


def test_pn8_a_wrong_model_is_seen() -> None:
    """Without the transverse shear of the core the polynomial solution leaves the shell by more than PN2 allows."""
    p = cp.Panel(24)
    model, q = cp.laid(p, HALF, CORE)
    s, xy = model.sections(q.numpy())[0], p.mesh.nodes[p.box][:, :2]
    stiff: Any = SimpleNamespace(D=s.D, shear_stiffness=1e3 * s.shear_stiffness)
    K, M, _, _, _ = ritz(stiff, model.state(q).I[0].numpy(), xy, np.full(len(xy), cp.BOX_MASS / len(xy)), 10)     # type: ignore[index]
    f = float(np.sqrt(eigh(K, M, eigvals_only=True, subset_by_index=[0, 0])[0]) / (2 * np.pi))
    fe = float(np.sqrt(cp.all_margins(p, HALF, CORE)["frequency"]) * cp.F_MIN)
    print("PN8 without the shear of the core", f, "shell", fe)
    assert f / fe - 1 >= 0.02
