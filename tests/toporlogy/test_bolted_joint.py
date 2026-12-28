"""Bolted joints. Preregistration: docs/foundations/prereg/TMD_T7_bolted_joint.md (BJ1-BJ9)."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
import pytest
from scipy.integrate import trapezoid

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.bolted_joint import (
    Bolt, BoltedJoint, Factors, Layer, Preload, Thread, bolt_margins, frustum_stiffness, pattern_loads, torque_preload,
)

STEEL = {"E": 200e3, "Ftu": 1100.0, "Fty": 900.0, "Fsu": 660.0}                            # round numbers, MPa


def joint(**kw: Any) -> BoltedJoint:
    b = Bolt(Thread.metric("M8"), **STEEL, alpha=kw.pop("bolt_alpha", 11e-6))
    return BoltedJoint(b, kw.pop("layers", (Layer(10.0, 70e3, 23e-6), Layer(6.0, 200e3, 11e-6))), 13.0, 8.4, **kw)


def test_bj1_thread_areas_against_the_table() -> None:
    """Nominal stress areas of the coarse series as printed in ISO 898-1 (from memory)."""
    table = {"M3": 5.03, "M4": 8.78, "M5": 14.2, "M6": 20.1, "M8": 36.6, "M10": 58.0, "M12": 84.3, "M16": 157.0,
             "M20": 245.0, "M24": 353.0}
    err = {k: Thread.metric(k).stress_area / v - 1 for k, v in table.items()}
    print("\nBJ1 " + ", ".join(f"{k} {e:+.2%}" for k, e in err.items()))
    assert max(abs(e) for e in err.values()) <= 5e-3
    assert math.isclose(Thread.metric("M8x1", 1e-3).stress_area, 39.2e-6, rel_tol=5e-3)
    for bad in ("M7", "8", "M8x9"):
        with pytest.raises(ValueError):
            Thread.metric(bad)


def test_bj2_cone_stiffness_against_an_integral() -> None:
    for a in (0.0, 20.0, 30.0, 45.0):
        z = np.linspace(0.0, 7.0, 200001)
        D = 13.0 + 2 * z * math.tan(math.radians(a))
        k = 70e3 / trapezoid(4 / (math.pi * (D ** 2 - 8.4 ** 2)), z)
        assert math.isclose(frustum_stiffness(70e3, 8.4, 13.0, 7.0, a), k, rel_tol=1e-9)
    # stack with a limit on the outer diameter, by integration of 1/(E A) with the cones from both ends
    j = joint(outer=18.0)
    z = (np.arange(400000) + 0.5) * j.grip / 400000
    D = np.minimum(13.0 + 2 * np.minimum(z, j.grip - z) * math.tan(math.radians(30)), 18.0)
    E = np.where(z < 10.0, 70e3, 200e3)
    k = 1 / float(np.sum(4 / (math.pi * (D ** 2 - 8.4 ** 2) * E)) * j.grip / 400000)
    # finite-element fit of Wileman, Choudhury & Green [wileman_choudhury_1991] for one material: k = E d 0.78952 exp(0.62914 d/L)
    one = BoltedJoint(j.bolt, (Layer(20.0, 200e3),), 12.0, 8.0)
    fit = 200e3 * 8.0 * 0.78952 * math.exp(0.62914 * 8.0 / 20.0)
    print(f"\nBJ2 stack {j.clamped_stiffness / k - 1:.1e}; cone against the finite-element fit "
          f"{one.clamped_stiffness / fit - 1:+.1%}; load factor {j.load_factor:.3f}")
    assert abs(j.clamped_stiffness / k - 1) <= 1e-6 and abs(one.clamped_stiffness / fit - 1) <= 0.25


@pytest.mark.parametrize("n", [1.0, 0.5])
def test_bj3_load_sharing_against_a_contact_solution(n: float) -> None:
    """Springs with a unilateral joint: bolt, clamped parts split by the load planes, minimised numerically."""
    j, P = joint(), 9000.0
    kb, kc = j.bolt_stiffness, j.clamped_stiffness
    sep = P / (1 - n * j.load_factor)
    err = 0.0
    for load in np.linspace(0.0, 1.5 * sep, 13):
        # bolt with the parts outside the load planes (compression, (1−n) of the flexibility) in series, parallel to the
        # unilateral parts between the planes (n of it); q = bolt load, C = contact force: q = C + load, C >= 0
        ks, ki = 1 / (1 / kb + (1 - n) / kc), kc / n
        q = P + load * ks / (ks + ki)                                     # both springs act
        q = q if q - load >= 0 else load
        want = q
        got = max(P + n * j.load_factor * load, load) if load < sep else load
        err = max(err, abs(got / want - 1))
        m = bolt_margins(j, Preload(P, P, P), load, 0.0, Factors(1.4, 1.25, 1.2))
        if n == 1.0:
            assert math.isclose(m["bolt_load"], want, rel_tol=1e-12)
    print(f"\nBJ3 n = {n}: φ {j.load_factor:.3f}, separation at {sep:.0f}, largest difference {err:.1e}")
    assert err <= 1e-12


def test_bj4_preload_range() -> None:
    P = torque_preload(25e3, 8.0, 0.2)
    p = Preload.from_nominal(P, 0.35, (0.95, 1.05), thermal=(300.0, 500.0), creep=100.0, fasteners=4)
    assert math.isclose(P, 15625.0)
    assert math.isclose(p.maximum, 1.05 * 1.35 * 15625 + 500)
    assert math.isclose(p.minimum, 0.95 * 0.65 * 15625 * 0.95 - 400)
    assert math.isclose(p.slip, 0.95 * (1 - 0.35 / 2) * 15625 * 0.95 - 400)
    j, dT = joint(), 60.0
    # thermal: compatibility of bolt and parts, solved as two springs
    d = np.linalg.solve([[1.0, -j.bolt_stiffness], [1.0, j.clamped_stiffness]],
                        [-j.bolt_stiffness * 11e-6 * 16 * dT, j.clamped_stiffness * (23e-6 * 10 + 11e-6 * 6) * dT])
    print(f"\nBJ4 warm by 60 K: preload {j.thermal_preload(dT):+.1f} N")
    assert math.isclose(j.thermal_preload(dT), d[0], rel_tol=1e-12) and j.thermal_preload(dT) > 0
    assert abs(joint(layers=(Layer(16.0, 70e3, 11e-6),)).thermal_preload(dT)) <= 1e-9


def test_bj5_margins_by_hand() -> None:
    j, f = joint(), Factors(1.4, 1.25, 1.2, 1.1)
    A, phi = Thread.metric("M8").stress_area, j.load_factor
    pre = Preload(8000.0, 18000.0, 10000.0)
    m = bolt_margins(j, pre, 4000.0, 1500.0, f)
    sep = 18000 / (1 - phi)
    pu, py = (1100 * A - 18000) / phi, (900 * A - 18000) / phi
    assert m["separates_before_rupture"] is (sep < pu)
    assert math.isclose(m["ultimate"], (1100 * A if sep < pu else pu) / (1.15 * 1.4 * 4000) - 1, rel_tol=1e-12)
    assert math.isclose(m["yield"], (900 * A if sep < py else py) / (1.15 * 1.25 * 4000) - 1, rel_tol=1e-12)
    assert math.isclose(m["separation"], 8000 / (1.15 * 1.2 * 4000) - 1, rel_tol=1e-12)
    s = bolt_margins(j, pre, 4000.0, 1500.0, f, friction=0.1)
    # reserve factor R of the slip margin: both loads times 1.15 · 1.1 · R just reach the friction limit
    R = 1.15 * 1.1 * (1 + s["slip"])
    assert math.isclose(0.1 * (10000 - R * 4000), R * 1500, rel_tol=1e-12) and "combined" not in s
    print(f"\nBJ5 ultimate {m['ultimate']:+.2f}, yield {m['yield']:+.2f}, separation {m['separation']:+.2f}, slip "
          f"{s['slip']:+.2f}, combined {m['combined']:+.2f}")
    assert bolt_margins(j, pre, 0.0, 0.0, f)["worst"] is None and bolt_margins(j, pre, -500.0, 0.0, f)["bolt_load"] == 18000


@pytest.mark.parametrize("threads", [True, False])
def test_bj6_interaction_limits(threads: bool) -> None:
    """Pure shear and pure tension at their allowable loads sit exactly on the interaction curve."""
    j, f, pre = joint(), Factors(1.4, 1.25, 1.2), Preload(5000.0, 9000.0, 5000.0)
    Ps = j.bolt.shear_ultimate(threads) / (1.15 * 1.4)
    Pt = (bolt_margins(j, pre, 1.0, 0.0, f)["ultimate"] + 1)
    a = bolt_margins(j, pre, 0.0, Ps, f, threads_in_shear=threads)
    b = bolt_margins(j, pre, Pt, 0.0, f, threads_in_shear=threads)
    c = bolt_margins(j, pre, 0.6 * Pt, 0.6 * Ps, f, threads_in_shear=threads)
    want = 1 - (0.6 ** 1.2 + 0.6 ** 2 if threads else 0.6 ** 2.5 + 0.6 ** 1.5)
    assert abs(a["combined"]) <= 1e-12 and abs(b["combined"]) <= 1e-12 and math.isclose(c["combined"], want, rel_tol=1e-9)


def test_bj7_pattern_against_a_rigid_body_on_springs() -> None:
    rng = np.random.default_rng(3)
    X = np.array([[0, 0, 0], [60, 0, 0], [60, 40, 0], [0, 40, 0], [25, 55, 0]], float) + 5.0
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    X, a = X @ Q.T, Q @ [0.0, 0.0, 1.0]
    F, M, p = rng.normal(size=3) * 1e3, rng.normal(size=3) * 4e4, rng.normal(size=3) * 30
    out = pattern_loads(X, a, F, M, p)
    # six unknowns (translation, rotation) of a rigid part on equal isotropic springs in every bolt
    S = lambda v: np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])   # noqa: E731
    K = sum((np.block([[np.eye(3), -S(x)], [S(x), -S(x) @ S(x)]]) for x in X), np.zeros((6, 6)))
    q = np.linalg.solve(K, np.r_[F, M + np.cross(p, F)])
    f = np.array([q[:3] + np.cross(q[3:], x) for x in X])
    t = f @ a
    et, es = np.abs(out["tension"] - t).max() / np.abs(t).max(), np.abs(out["shear_vector"] - (f - np.outer(t, a))).max() / 1e3
    print(f"\nBJ7 tension {et:.1e}, shear {es:.1e}")
    assert et <= 1e-10 and es <= 1e-10
    with pytest.raises(ValueError, match="row of bolts"):
        pattern_loads([[0, 0, 0], [0, 10, 0]], [1, 0, 0], [0, 0, 0], [0, 100.0, 0])
    with pytest.raises(ValueError, match="one point"):
        pattern_loads([[0, 0, 0]], [1, 0, 0], [0, 0, 0], [0, 100.0, 0])


def _cfg(**kw: Any) -> dict[str, Any]:
    step = {"type": "bolt_check", "positions": [["0 mm", "8 mm"], ["0 mm", "32 mm"]], "axis": "x", "thread": "M5", "count": 2,
            "bolt_E": "200 GPa", "bolt_Ftu": "1100 MPa", "bolt_Fty": "900 MPa", "bolt_Fsu": "660 MPa",
            "grip_thickness": ["8 mm", "6 mm"], "grip_E": ["@al_6061_t6.E", "@al_6061_t6.E"], "bearing": "8.5 mm",
            "hole": "5.3 mm", "torque": "6 N*m", "nut_factor": 0.2, "fs_ultimate": 1.4, "fs_yield": 1.25,
            "fs_separation": 1.2, **kw.pop("step", {})}
    return {"units": {"length": "mm", "force": "N"}, "material": {"catalog": "al_6061_t6"},
            "domain": {"type": "box", "shape": [20, 10], "h": "4 mm", "thickness": "12 mm"},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"name": "down", "loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]},
                                                       "force": ["0 N", "-800 N"]}]},
                           {"name": "pull", "loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]},
                                                       "force": ["1500 N", "0 N"]}]}],
            "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.6}], "run": {"max_iter": 10},
            "post": [step], **kw}


def test_bj8_check_of_a_finished_design(tmp_path: Any) -> None:
    st = build_setup(_cfg())
    res = st.study.run(max_iter=10)
    out = st.post[0][1](res, st.study, tmp_path)
    rec = json.loads((tmp_path / "bolt_check.json").read_text(encoding="utf-8"))
    F, M = np.array(rec["reaction_force"]), np.array(rec["reaction_moment"])
    print(f"\nBJ8 {out['summary']}; force {F.round(6).tolist()}, moment {M.round(3).tolist()}")
    # equilibrium: the supports receive the applied loads; moment about the pattern centre (0, 20): 800 N at x = 80 mm
    assert np.abs(F - [[0, -800, 0], [1500, 0, 0]]).max() <= 1e-6 and np.abs(M - [[0, 0, -64000], [0, 0, 0]]).max() <= 1e-4
    t = [r["tension_load"] for r in rec["bolts"]]
    assert np.allclose(t, [-64000 / 24 / 2, 64000 / 24 / 2, 375, 375]) and np.allclose(
        [r["shear_load"] for r in rec["bolts"]], [200, 200, 0, 0], atol=1e-6)
    j = BoltedJoint(Bolt(Thread.metric("M5"), **STEEL), (Layer(8.0, 1.0), Layer(6.0, 1.0)), 8.5, 5.3)
    assert rec["load_factor"] < j.load_factor and out["worst"]["worst"] == min(r["worst"] for r in rec["bolts"])
    m = _cfg()
    m["units"] = {"length": "m", "force": "N"}
    sm = build_setup(m)
    rm = sm.post[0][1](sm.study.run(max_iter=10), sm.study, None)
    assert math.isclose(rm["worst"]["worst"], out["worst"]["worst"], rel_tol=1e-6)


def test_bj9_refusals() -> None:
    def error(**kw: Any) -> str:
        with pytest.raises(ConfigError) as e:
            build_setup(_cfg(**kw))
        return str(e.value)
    assert "one of M2" in error(step={"thread": "M7"})
    assert "either preload" in error(step={"preload": "5 kN"})
    assert "one entry per clamped layer" in error(step={"grip_E": ["70 GPa"]})
    assert "reaches the yield load" in error(step={"torque": "60 N*m"})
    assert "bolt diameter <= hole" in error(step={"hole": "4 mm"})
    assert "factors of safety" in error(step={"fs_ultimate": 0.9})
    assert "no fixed node" in error(step={"where": {"type": "plane", "axis": "x", "at": "max"}})
    c = _cfg(step={k: None for k in ()})
    c.pop("units")
    c["material"], c["domain"] = {"E0": 1.0, "nu": 0.3}, {"type": "box", "shape": [6, 4]}
    c["load_cases"] = [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": [0.0, -1.0]}]}]
    c["post"][0] |= {"positions": [[0, 1], [0, 3]], "bolt_E": 200.0, "bolt_Ftu": 1.0, "bolt_Fty": 0.9, "bolt_Fsu": 0.6,
                     "grip_thickness": [1.0], "grip_E": [70.0], "bearing": 2.0, "hole": 1.1, "torque": 0.01}
    with pytest.raises(ConfigError, match="needs the units section"):
        build_setup(c)
    for bad in ((0.0, 0.1), (1.0, 1.2)):
        with pytest.raises(ValueError):
            Preload.from_nominal(*bad)
    with pytest.raises(ValueError, match="friction"):
        bolt_margins(joint(), Preload(1.0, 2.0, 1.0), 1.0, 1.0, Factors(1.4, 1.2, 1.2), friction=1.5)
