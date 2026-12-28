"""Wings that are designed against divergence and flutter (docs/foundations/prereg/FD_E07_wings_as_a_design.md, WD1 to WD10)."""
from __future__ import annotations

import math
import sys
from functools import cache
from pathlib import Path
from typing import Any

import mpmath
import numpy as np
import pytest
from _aero_references import goland_by_shooting, neutral
from test_lifting_surface import GOLAND, goland

from toporlogy.fem.aeroelastic import Critical, TypicalSection
from toporlogy.fem.flexible_wing import LatticeAir, StripAir
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.mesh.model import Elastic
from toporlogy.optimization.contract import check_responses
from toporlogy.optimization.flutter import DesignedWing, SpeedRatio
from toporlogy.optimization.sizing import FrameMass, SizedFrame, SizedGroup, sizing_study
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

sys.path.insert(0, str(Path(__file__).parents[2] / "examples" / "foundations"))
import tailored_wing as tw  # noqa: E402

RHO = 1.225


# ------------------------------------------------------------------------------------------------- WD1
def neutral_with_30_digits(b, a, m, S, I, Kh, Kt, start):
    """(U, omega) of the airfoil on two springs from the determinant of the two equations with Theodorsen's forces."""
    mp = mpmath.mp
    rho = mp.mpf(RHO)

    def F(U, w):
        k = w * b / U
        H1, H0 = mpmath.hankel2(1, k), mpmath.hankel2(0, k)
        C = H1 / (H1 + 1j * H0)
        s = 1j * w
        # L = pi rho b^2 (h'' + U t' - b a t'') + 2 pi rho U b C (h' + U t + b (1/2 - a) t')
        # Q = pi rho b^2 (b a h'' - U b (1/2 - a) t' - b^2 (1/8 + a^2) t'') + 2 pi rho U b^2 (1/2 + a) C (...)
        q, c = mp.pi * rho * b ** 2, 2 * mp.pi * rho * U * b * C
        down = s, U + b * (mp.mpf(1) / 2 - a) * s
        L = q * s ** 2 + c * down[0], q * (U * s - b * a * s ** 2) + c * down[1]
        Q = (q * b * a * s ** 2 + c * b * (mp.mpf(1) / 2 + a) * down[0],
             q * (-U * b * (mp.mpf(1) / 2 - a) * s - b ** 2 * (mp.mpf(1) / 8 + a ** 2) * s ** 2) + c * b * (mp.mpf(1) / 2 + a) * down[1])
        d = (m * s ** 2 + Kh + L[0]) * (I * s ** 2 + Kt - Q[1]) - (S * s ** 2 + L[1]) * (S * s ** 2 - Q[0])
        return d.real, d.imag
    return mpmath.findroot(F, start, tol=1e-40, maxsteps=50)


def test_wd1_the_airfoil_on_two_springs() -> None:
    sec = TypicalSection.of(20.0, 0.2, 0.25, -0.2, 40.0, 100.0, b=0.5, rho=RHO)
    air = sec.in_stream()
    c = air.flutter(RHO, np.linspace(20.0, 200.0, 10)).first
    e = air.change(c, RHO)
    unit = np.eye(2)
    ways = {"K_h": {"dK": np.outer(unit[0], unit[0])}, "K_theta": {"dK": np.outer(unit[1], unit[1])}, "m": {"dM": np.outer(unit[0], unit[0])},
            "S": {"dM": np.array([[0.0, 1.0], [1.0, 0.0]])}, "I": {"dM": np.outer(unit[1], unit[1])}}
    off = {}
    with mpmath.workdps(30):
        base = {k: mpmath.mpf(getattr(sec, k)) for k in ("m", "S", "I", "K_h", "K_theta")}

        def solve(**moved):
            v = {**base, **moved}
            return neutral_with_30_digits(mpmath.mpf(sec.b), mpmath.mpf(sec.a), v["m"], v["S"], v["I"], v["K_h"], v["K_theta"],
                                          (c.speed, c.omega))
        U, w = solve()
        off["U"], off["omega"] = float(c.speed / U - 1), float(c.omega / w - 1)
        for k, d in ways.items():
            h = abs(base[k]) * mpmath.mpf(10) ** -9
            want = (solve(**{k: base[k] + h})[0] - solve(**{k: base[k] - h})[0]) / (2 * h)
            off[k] = e.change(**d) / float(want) - 1
    print("WD1", c.speed, c.omega, off, e.residual)
    assert max(abs(v) for v in off.values()) < 1e-7
    at = sec.divergence_speed(RHO)
    d = air.divergence(RHO)[0]
    g = air.change(Critical(float(d[0]), 0.0, 0.0, "divergence", np.zeros(2), True, (0, 0), (0, 1), 0.0), RHO)
    print("WD1 divergence", d[0] / at - 1, g.change(dK=np.diag([0.0, 1.0])) / (at / (2 * sec.K_theta)) - 1, g.change(dK=np.diag([1.0, 0.0])))
    assert abs(d[0] / at - 1) < 1e-7 and abs(g.change(dK=np.diag([0.0, 1.0])) / (at / (2 * sec.K_theta)) - 1) < 1e-7


# ------------------------------------------------------------------------------------------------- WD2
def test_wd2_the_whole_of_golands_wing() -> None:
    g = GOLAND
    exact = goland_by_shooting(**g, rho=RHO)
    for name, air in (("strips", StripAir(np.linspace(0, g["L"], 41), 0.0, g["c"])),
                      ("lattice", LatticeAir(LiftingSurface.wing([(0, 0, g["c"]), (g["L"], 0, g["c"])], 6, 16)))):
        wing, out = goland(20, air), []
        for modes in (2, 4, 8):
            c = wing.in_stream(modes).flutter(RHO, np.linspace(60.0, 200.0, 8)).first
            e = wing.whole(c, RHO)
            out.append([e.speed, e.omega, c.speed, e.residual])
        v = np.array(out)
        print("WD2", name, v, np.ptp(v[:, 0]) / v[0, 0], "exact", v[0, 0] / exact[0] - 1, v[0, 1] / exact[1] - 1)
        assert np.ptp(v[:, 0]) < 1e-8 * v[0, 0] and np.ptp(v[:, 1]) < 1e-8 * v[0, 1]
        if name == "strips":
            assert abs(v[0, 0] / exact[0] - 1) < 5e-3 and abs(v[0, 1] / exact[1] - 1) < 5e-3


# ------------------------------------------------------------------------------------------------- WD3
def spar_wing(air: str) -> tuple[SizedFrame, DesignedWing]:
    """A box spar of 6 m in three groups, with half of the mass on arms behind it."""
    n, L, c = 12, 6.0, 1.8
    y = np.linspace(0.0, L, n + 1)
    X = np.vstack([np.column_stack([np.full(n + 1, 0.35 * c), y, np.zeros(n + 1)]),
                   np.column_stack([np.full(n, 0.35 * c + 0.35), y[1:], np.zeros(n)])])
    f = Frame(X, np.column_stack([np.arange(n), np.arange(1, n + 1)]), Section.box(0.3, 0.1, 0.002), Elastic(70e9, 0.33, rho=2700.0))
    f.fix([0])
    for k in range(n):
        f.rigid(k + 1, [n + 1 + k]).mass_at([n + 1 + k], 12.0 * L / n, 0.4)
    third = np.arange(n) // 4
    model = SizedFrame(f, [SizedGroup(f"g{g}", "box", np.flatnonzero(third == g).tolist(), {"h": (0.05, 0.2), "t": (0.8e-3, 5e-3)}, {"b": 0.3})
                           for g in range(3)])
    a: Any = StripAir(np.linspace(0, L, 25), 0.0, c) if air == "strips" else LatticeAir(LiftingSurface.wing([(0, 0, c), (L, 0, c)], 4, 10))
    return model, DesignedWing(model, a, RHO, np.linspace(30.0, 300.0, 10), modes=5)


@pytest.mark.parametrize("air", [pytest.param("strips", marks=pytest.mark.slow), "lattice"])
def test_wd3_a_spar(air: str) -> None:
    model, wing = spar_wing(air)
    st = sizing_study(model, SpeedRatio(wing, 120.0), [Constraint(FrameMass(), 100.0)], GCMMA())
    x = np.array([0.5, 0.4, 0.4, 0.35, 0.3, 0.25])
    for c in check_responses(st, x, directions=2, span=2e-3):
        print("WD3", air, c.name, c.value, c.error, c.order, c.verdict)
        assert c.error < 1e-5
    print("WD3", air, st.objective.last.speeds)
    assert st.objective.last.speeds


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_wd3_plies(seed: int) -> None:
    model, wing = tw.wing()
    st, rng = tw.study(model, wing), np.random.default_rng(seed)
    x = np.array([rng.uniform(0.35, 0.8) if n.startswith("angle") else rng.uniform(0.1, 0.4) for n in model.names])
    for c in check_responses(st, x, directions=2, span=1e-3):
        print("WD3", seed, c.name, c.value, c.error, c.order, c.verdict)
        assert c.error < 1e-5
    print("WD3", seed, st.constraints[0].response.last.speeds)


# ------------------------------------------------------------------------------------------------- WD4
def test_wd4_another_motion_comes_first() -> None:
    model, wing = tw.wing(speeds=np.linspace(8.0, 100.0, 14))
    st = tw.study(model, wing)
    ratio = st.constraints[0].response
    lo, hi = np.array(model.lower), np.array(model.upper)
    way = np.array([1.0 if n.startswith("angle") else 0.0 for n in model.names])

    def x_of(angle: float) -> np.ndarray:
        return (np.where(way > 0, angle, 0.15e-3) - lo) / (hi - lo)

    def gap(angle: float) -> float:
        """Speed of divergence less that of flutter."""
        st.evaluate(x_of(angle), gradients=False)
        v = {c.kind: c.speed for c in reversed(ratio.last.speeds)}
        return v.get("divergence", 1e9) - v.get("flutter", 1e9)
    seen = [gap(a) for a in np.linspace(0.0, 40.0, 9)]
    kinds = [c.kind for c in ratio.lowest]
    print("WD4", np.round(seen, 2), kinds, ratio.switches())
    assert kinds[0] == "divergence" and kinds[-1] == "flutter" and len(ratio.switches()) >= 1
    i = int(np.flatnonzero(np.diff(np.sign(seen)) > 0)[0])
    a, b = 5.0 * i, 5.0 * (i + 1)
    for _ in range(40):
        m = 0.5 * (a + b)
        a, b = (m, b) if gap(m) < 0 else (a, m)
    at, d = 0.5 * (a + b), way / 180.0                                                                      # per degree
    e = st.evaluate(x_of(at))
    r = ratio.last
    print("WD4 at", at, r.speeds)
    own = float(e.dg[0] @ d)
    h = 1e-3
    v = [st.evaluate(x_of(at + q * h), gradients=False).g[0] for q in (-2.0, -1.0, 1.0, 2.0)]
    want = (8.0 * (v[2] - v[1]) - (v[3] - v[0])) / (12.0 * h)

    def lowest(angle: float) -> float:
        st.evaluate(x_of(angle), gradients=False)
        return ratio.last.speeds[0].speed
    U = [lowest(at + q * h) for q in (-1.0, 0.0, 1.0)]
    print("WD4 slope of the value", own, want, own / want - 1, "slopes of the lowest speed", (U[1] - U[0]) / h, (U[2] - U[1]) / h)
    assert abs(own / want - 1) < 1e-5 and (U[1] - U[0]) * (U[2] - U[1]) < 0


# ------------------------------------------------------------------------------------------------- WD5 to WD9
@cache
def designs() -> dict[str, dict]:
    out = {k: tw.lightest(k) for k in ("quasi-isotropic", "balanced", "tailored")}
    for k, d in out.items():
        print("WD5", k, "mass [g]", 1e3 * d["mass"], dict(zip(d["names"], np.round(d["p"] * np.where([n.startswith("angle") for n in d["names"]], 1, 1e3), 3),
                                                           strict=True)), d["values"], "starts", np.round(1e3 * np.array(d["starts"]), 2),
              "switches", d["switches"], "evaluations", d["evaluations"])
    return out


@pytest.mark.slow
def test_wd5_the_pilot() -> None:
    d = designs()
    for k, v in d.items():
        f = tw.again(v)
        print("WD5 finer", k, f)
        assert f["speeds"][0][1] >= 0.97 * tw.SPEED and f["tip"] <= 1.03 * tw.TIP and not len(f["unsure"])
    assert d["tailored"]["mass"] < min(d["balanced"]["mass"], d["quasi-isotropic"]["mass"])


@pytest.mark.slow
def test_wd6_mass_and_speed() -> None:
    front: dict[str, dict[float, float]] = {}
    for kind in ("balanced", "tailored"):
        d = designs()[kind]
        front[kind] = {tw.SPEED: d["mass"]}
        for side in ((27.0, 24.0), (33.0, 36.0)):
            near = d["p"]
            for U in side:
                e = tw.lightest(kind, U, near=near)
                f = tw.again(e)
                front[kind][U], near = e["mass"], e["p"]
                print("WD6", kind, U, 1e3 * e["mass"], f["speeds"][:2], f["tip"], np.round(e["p"], 5))
                assert math.isfinite(e["mass"]) and f["speeds"][0][1] >= 0.97 * U and f["tip"] <= 1.03 * tw.TIP
    U = sorted(front["tailored"])
    a, b = (np.array([front[k][u] for u in U]) for k in ("tailored", "balanced"))
    print("WD6 speeds", U, "tailored", 1e3 * a, "balanced", 1e3 * b, a / b)
    assert (np.diff(a) >= -1e-3 * a[1:]).all() and (np.diff(b) >= -1e-3 * b[1:]).all() and (a < b).all()


@pytest.mark.slow
@pytest.mark.panelaero
def test_wd7_with_the_doublets_of_another_program() -> None:
    pytest.importorskip("panelaero", reason="PanelAero not installed")
    from _panelaero import grid, swinging
    d = designs()["tailored"]
    _, air = tw.wing()
    w = air.wing(d["p"])
    t = math.tan(math.radians(tw.SWEEP))
    whole = LiftingSurface.wing([(-tw.SPAN, tw.SPAN * t, tw.CHORD), (0, 0, tw.CHORD), (tw.SPAN, tw.SPAN * t, tw.CHORD)], 4, 16, mirror=0)
    half = air.air.surface
    lam, Phi = w.modes(6)
    order = [int(np.argmin(np.abs(half.points(0.25)[:, :2] - np.array([x, abs(y)])).sum(axis=1))) for x, y in whole.points(0.25)[:, :2]]
    slope, up, act = (w.R @ Phi)[order], (w.lifts(half.points(0.75)) @ Phi)[order], (w.L @ Phi)[order]
    G, right = grid(whole), whole.y > 0

    def forces(k: float) -> np.ndarray:
        x = k / (0.5 * tw.CHORD)
        return act[right].T @ (whole.area[:, None] * (swinging(G, 0.0, x) @ (slope + 1j * x * up)))[right]
    found = neutral(np.eye(6), np.diag(lam), forces, 0.5 * tw.CHORD, RHO, np.linspace(0.08, 0.6, 14))
    own = next(c for c in air.search(d["p"]).speeds if c.kind == "flutter")
    U, om = min(found, key=lambda v: abs(v[0] / own.speed - 1) + abs(v[1] / own.omega - 1))
    print("WD7", own, "PanelAero", U, om, own.speed / U - 1, own.omega / om - 1, "all", found)
    assert abs(own.speed / U - 1) <= 0.02


@pytest.mark.slow
def test_wd8_off_design() -> None:
    p = designs()["tailored"]["p"]
    U = np.linspace(3.0, 0.995 * tw.SPEED, 12)
    for height, rho in ((0, 1.225), (3, 0.909), (6, 0.660), (10, 0.414)):
        _, air = tw.wing(modes=6, rho=rho, speeds=np.linspace(8.0, 80.0, 13))
        a = air.wing(p).in_stream(6)
        m = [a.roots(float(u), rho) for u in U]
        f = a.follow(rho, U)
        print("WD8", height, "km", [(c.kind, round(c.speed, 2)) for c in air.search(p).speeds], "count", [q.grow for q in m], "largest margin",
              max(q.margin for q in m), "least damping", np.nanmin(-f.p.real / np.abs(f.p), axis=0), f.ends)
        assert all(q.grow == 0 and q.certain for q in m)
        assert (f.p.real[np.isfinite(f.p.real)] < 0.0).all()


@pytest.mark.slow
def test_wd9_after_a_push() -> None:
    p = designs()["tailored"]["p"]
    _, air = tw.wing(modes=6)
    s = air.search(p)
    c = next(v for v in s.speeds if v.kind == "flutter")
    a = air.wing(p).in_stream(6)
    T = 2.0 * math.pi / c.omega
    t, size = np.linspace(0.0, 60.0 * T, 60 * 40 + 1), {}
    for part in (0.95, 1.05):
        r = a.response(part * c.speed, RHO, t, start=(np.full(6, 1e-3), np.zeros(6)))
        n = len(t) // 3
        size[part] = np.abs(r.q[-n:]).max() / np.abs(r.q[n:2 * n]).max()
    print("WD9", c, size)
    assert size[0.95] < 0.9 and size[1.05] > 1.1


# ------------------------------------------------------------------------------------------------- WD10
def test_wd10_refusals() -> None:
    model, wing = spar_wing("strips")
    with pytest.raises(ValueError, match="ascending"):
        DesignedWing(model, wing.air, RHO, [50.0, 20.0])
    with pytest.raises(ValueError, match="has to lie above"):
        SpeedRatio(wing, 400.0)
    with pytest.raises(ValueError, match="kinds"):
        SpeedRatio(wing, 100.0, kinds=("buffet",))
    with pytest.raises(TypeError, match="SizedFrame or a LaminateModel"):
        DesignedWing(model.frame, wing.air, RHO, [20.0, 50.0])
    other = spar_wing("strips")[0]
    with pytest.raises(ValueError, match="another frame"):
        sizing_study(other, SpeedRatio(wing, 120.0), [], GCMMA()).evaluate(np.full(6, 0.5))
    a = TypicalSection.of(20.0, 0.2, 0.25, -0.2, 40.0, 100.0, b=0.5, rho=RHO).in_stream("steady")                  # no damping at all
    c = a.flutter(RHO, np.linspace(20.0, 200.0, 10)).first
    assert c.kind == "flutter"
    with pytest.raises(ValueError, match="no derivative"):
        a.change(c, RHO)
