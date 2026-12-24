"""Local limits on an imperfect shell with large deflections (docs/foundations/prereg/SD11_imperfect_panel.md)."""
from __future__ import annotations

import json
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.optimize import brentq
from test_laminate_study import held
from test_whole_plies import STEP, builder, several, small

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.laminate_build import laid_study, resolve_laminate
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.sandwich import SandwichSection
from toporlogy.execution.runner import run_setup
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh, flat_rectangle, parametric_surface
from toporlogy.fem.shell_nonlinear import NonlinearShell, imperfect
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.imperfect_panel import imperfect_panel
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, PlyMaterial, laminate_study
from toporlogy.optimization.laminate_failure import ply_failure_index
from toporlogy.optimization.laminate_responses import FrequencyRatio, LaminateMass, ply_constraints
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimization.whole_plies import exact_margins
from toporlogy.optimizers.gcmma import GCMMA

sys.path.insert(0, str(Path(__file__).parents[2] / "examples" / "foundations"))
import composite_panel as cp  # noqa: E402

E, NU, W = 7e4, 0.3, 10.0


def strip(mesh: ShellMesh, t: float, crush: float, load: Callable[[LaminatedShell], np.ndarray], ends: tuple[int, ...] = (2,),
          **case: Any) -> Study:
    """One isotropic layer, simply supported at both ends, no strain across; only σ along the strip can reach a limit."""
    big = 1e9
    m = PlyMaterial(ElasticTensor.isotropic(E, NU), 2.7e-9, (2e-5, 2e-5), OrthotropicStrength(big, crush, big, big, big, S23=big))
    fix = sorted({*held(mesh, {"left": (0, 2), "right": ends}), *(6 * k + c for k in range(mesh.nn) for c in (1, 3, 5))})
    model = LaminateModel(mesh, LayUp((DesignLayer(m, 0.0, "t"),)), [DesignVariable("t", 0.5 * t, 1.5 * t)], fix, start=[t])
    return laminate_study(model, load(model.shell), LaminateMass(), ply_constraints(model, "hashin", 1.0), GCMMA(), **case)


# ------------------------------------------------------------------------------------------------- IP1
@pytest.mark.parametrize(("L", "crush", "a0"), [(200.0, 60.0, 0.2), (60.0, 100.0, 0.1), (60.0, 300.0, 0.5)])
def test_ip1_crooked_column(L: float, crush: float, a0: float) -> None:
    """P/t + 6 P a/t² = strength with a = a₀/(1 − P/P_cr): the formula of Ayrton, Perry and Robertson."""
    t, D = 2.0, E * 8.0 / 12 / (1 - NU ** 2)
    P0 = np.pi ** 2 * D / L ** 2
    exact = brentq(lambda P: P / t + 6 * P * a0 / (1 - P / P0) / t ** 2 - crush, 0.0, P0 * (1 - 1e-12)) / P0
    mesh = flat_rectangle(L, W, 60, 1)
    st = strip(mesh, t, crush, lambda s: s.line_load(mesh.node_sets["right"], (-P0 * W, 0, 0)))
    r = imperfect_panel(st, [t], 0, a0, upto=1.0, steps=40)
    linear = 1.0 / max(1 / v for v in exact_margins(st, [t]).values())
    print("IP1", L, "exact", exact, "path", r.factor, r.factor / exact - 1, "bifurcation", r.bifurcation, "linear", linear, r.first, r.ended)
    assert abs(r.factor / exact - 1) <= 0.005 and abs(r.bifurcation - 1) <= 0.005 and r.ended == "limit"
    # control; a slender column carries nearly its Euler load however crooked it is, only the strength misleads there
    assert "fibre_compression" in str(r.first) and min(linear, r.bifurcation if L < 100 else np.inf) >= 1.1 * r.factor


# ------------------------------------------------------------------------------------------------- IP2
def separate_loop(p: cp.Panel, half: tuple[float, ...], core: float, amplitude: float = 0.5) -> dict[str, Any]:
    """The analysis of the panel example before this module existed (SD7b): plies and wrinkling from the functions of
    core, written for one panel."""
    m, q = cp.laid(p, half, core)
    C, F = m.elements(m.state(q).C), p.loads(m.shell)[:, 0]
    lam, phi = m.shell.buckling(F, 2, C=C.numpy())
    side = float(np.sign(phi[2::6, 0] @ m.shell.solve(1.0, F, C).numpy().ravel()[2::6]))
    bent = cp.Panel(p.nx, imperfect(p.mesh, side * phi[:, 0], amplitude))
    section = cp.laid(bent, half, core)[0].sections(q.numpy())[0]
    sh = LaminatedShell(bent.mesh, section, bent.fixed)
    nl, face = NonlinearShell(sh, bent.loads(sh)[:, 0]), SandwichSection(section.laminate, len(half))
    on, rows, last = [k for k in range(2 * len(half) + 1) if k != len(half)], [], None
    for f in np.arange(0.05, 1.01, 0.05):
        last = nl.load_steps([f * float(lam[0])], 1e-8, 30, last)[0]
        e = nl.strains(last.u)[0].mean(axis=1)
        index = ply_failure_index(np.asarray(section.ply_stresses(e))[:, on], "hashin", p.ply.strength)[0]      # type: ignore[arg-type]
        rows.append((last.factor, float(index.max()), float(face.wrinkling(face.face_resultants(e), cp.KNOCKDOWN).index.max())))
    r = np.array(rows)
    return {"bifurcation": float(lam[0]), "f": r[:, 0], "ply": r[:, 1], "wrinkling": r[:, 2]}


def test_ip2_the_panel_by_two_codes() -> None:
    p, half, core = cp.Panel(12), (-45.0, 45.0, 0.0, 90.0), 19.0
    old = separate_loop(p, half, core)
    r = imperfect_panel(*cp.study_of(p, half, core), 0, 0.5, upto=float(old["f"][-1]), steps=20, stop="all")
    ply = np.max([v for k, v in r.indices.items() if "layer" in k], axis=0)
    err = [float(np.abs(a / b - 1).max()) for a, b in ((ply, old["ply"]), (np.array(r.indices["zone 0 wrinkling"]), old["wrinkling"]))]
    print("IP2", r.bifurcation / old["bifurcation"] - 1, err, "reached", {k: round(v, 3) for k, v in r.reached.items() if v}, r.first)
    assert max(err) <= 1e-6 and [q[0] for q in r.points] == pytest.approx(old["f"], rel=1e-12)
    linear = exact_margins(*cp.study_of(p, half, core))
    assert all(v is None or v <= 1.5 * linear[k] * (1 + 1e-6) for k, v in r.reached.items())


# ------------------------------------------------------------------------------------------------- IP3
def test_ip3_small_loads_are_the_linear_analysis() -> None:
    """Every limit of a sandwich plate under pressure and compression, with almost no imperfection."""
    build = builder((8, 6), lambda m: [c for c in several(m) if not c.key.endswith("ratio")] + [
        Constraint(FrequencyRatio(10.0, 1), 1.0)], Nx=-12.0, p=0.003)
    st, v = build((45.0, -45.0), 5.0)
    st.F = st.F.sum(axis=1, keepdims=True)
    m, r = exact_margins(st, v), imperfect_panel(st, v, 0, 1e-6, upto=1e-3, steps=1)
    err = {k: r.indices[k][0] / 1e-3 * m[k] / c.upper - 1 for c in st.constraints if (k := c.key) in r.indices and m[k] < 1e6}
    print("IP3", len(err), "limits, largest difference", max(map(abs, err.values())), r.ended)
    assert len(err) >= 8 and max(map(abs, err.values())) <= 1e-3 and set(r.indices) == {k for k in m if k.startswith("zone")}
    assert r.first is None and r.ended == "range" and r.factor == pytest.approx(1e-3)


# ------------------------------------------------------------------------------------------------- IP4
def test_ip4_temperature_and_gravity() -> None:
    """A strip that can expand freely notices 80 K only by its new length; gravity of a lying strip is a pressure."""
    mesh, t = flat_rectangle(60.0, W, 30, 1), 2.0

    def push(s: LaminatedShell) -> np.ndarray:
        return s.line_load(mesh.node_sets["right"], (-80.0 * W, 0, 0))
    a = imperfect_panel(strip(mesh, t, 100.0, push), [t], 0, 0.1, upto=1.6, steps=16)
    b = imperfect_panel(strip(mesh, t, 100.0, push, dT0=[80.0]), [t], 0, 0.1, upto=1.6, steps=16)
    g = 2.7e-9 * t * 9.81e6
    c = imperfect_panel(strip(mesh, t, 100.0, push, gravity=[[0, 0, -9.81e6]]), [t], 0, 0.1, upto=1.6, steps=16)
    d = imperfect_panel(strip(mesh, t, 100.0, lambda s: push(s) + s.surface_load((0, 0, -g))), [t], 0, 0.1, upto=1.6, steps=16)
    print("IP4", a.factor, b.factor / a.factor - 1, c.factor, d.factor / c.factor - 1)
    longer = (1 + NU) * 2e-5 * 80.0                                       # 2.1e-3; the strain across is held
    assert abs(b.factor / a.factor - 1) <= 1.5 * longer and abs(d.factor / c.factor - 1) <= 1e-6
    assert c.factor < 0.99 * a.factor


# ------------------------------------------------------------------------------------------------- IP5
def test_ip5_an_arch_that_jumps() -> None:
    """Sine arch under a sine load: it tips over sideways when its thrust is the second Euler load, at 20 % of the limit
    load of the symmetric path. A tiny imperfection has to find that, and the solver must not go on from the far side."""
    L, h0, t = 200.0, 4.0, 1.0
    D = E * t ** 3 / 12 / (1 - NU ** 2)
    A = 12 * D / t ** 2

    def q(a: float) -> float:
        return -(np.pi / L) ** 4 * (D * (a - h0) + A / 4 * (a * a - h0 * h0) * a)
    tip, top = q(np.sqrt(h0 * h0 - 16 * D / A)), q(np.sqrt((h0 * h0 - 4 * D / A) / 3))
    mesh = parametric_surface(lambda s, r: (L * s, W * r, h0 * np.sin(np.pi * s)), 60, 1)

    def press(s: LaminatedShell) -> np.ndarray:
        p = np.sin(np.pi * mesh.nodes[mesh.facets].mean(axis=1)[:, 0] / L) * tip
        return s.surface_load(np.stack([0 * p, 0 * p, -p], 1))
    r = imperfect_panel(strip(mesh, t, 1e9, press, ends=(0, 2)), [t], 0, 1e-3, upto=1.5, steps=15)
    x = np.array(r.points)
    print("IP5 tips over at", r.factor, "of the closed form; symmetric limit", top / tip, "linear", r.bifurcation, r.ended, "deflection", x[-3:, 1])
    assert r.ended == "equilibrium" and r.first is None and 0.95 <= r.factor <= 1.005 and top / tip > 4
    assert x[-1, 1] < h0 and r.capacity == r.factor


# ------------------------------------------------------------------------------------------------- IP6
def test_ip6_from_the_file(tmp_path: Path) -> None:
    """The steps plies and imperfect one after the other against the functions; the design itself; a large deviation."""
    cfg = small(post=[STEP, {"type": "imperfect", "case": "launch_1", "amplitude": 0.5, "of": "plies", "steps": 15},
                      {"type": "imperfect", "name": "design", "amplitude": 0.5, "steps": 15},
                      {"type": "imperfect", "name": "bad", "amplitude": 8.0, "of": "plies", "steps": 15}])
    s = run_setup(build_setup(resolve_laminate(cfg), []), tmp_path)
    d, p = (json.loads((tmp_path / f"{k}.json").read_text(encoding="utf-8")) for k in ("imperfect", "plies"))
    r = imperfect_panel(*laid_study(resolve_laminate(cfg), 0.131, tuple(p["half"]), p["core"]), 0, 0.5, steps=15)
    print("IP6", s["status"], *(s["post"][k]["summary"] for k in s["post"]), sep="\n   ")
    assert d["factor"] == pytest.approx(r.factor, rel=1e-12) and d["first"] == r.first and d["capacity"] == pytest.approx(r.capacity)
    assert [s["post"][k]["passed"] for k in ("imperfect", "imperfect_3")] == [True, False] and s["status"] != "ok"
    assert d["bifurcation"] > d["factor"] and s["post"]["imperfect_2"]["file"] == "design.json"


def test_ip6_refusals() -> None:
    ok = {"type": "imperfect", "amplitude": 0.5}
    for change, path, text in (({"amplitude": None}, "post.0.amplitude", "measured or assumed"), ({"case": "x"}, "post.0.case", "load case"),
                               ({"of": "plies"}, "post.0.of", "step plies before"), ({"steps": 0}, "post.0.steps", "integer >= 1"),
                               ({"colour": 1}, "post.0.colour", "unknown key")):
        with pytest.raises(ConfigError) as e:
            resolve_laminate(small(post=[{**ok, **change}]))
        assert any(k == path and text in m for k, m in e.value.errors), e.value.errors
    with pytest.raises(ConfigError, match="no local limit"):
        resolve_laminate(small(post=[ok], constraints=[{"type": "frequency", "f_min": 60}]))
    mesh = flat_rectangle(60.0, W, 6, 1)

    def pull(s: LaminatedShell) -> np.ndarray:
        return s.line_load(mesh.node_sets["right"], (80.0 * W, 0, 0))
    st = strip(mesh, 2.0, 100.0, pull)
    for kw, text in (({"amplitude": 0.0}, "amplitude > 0"), ({"stop": "never"}, "stop first"), ({}, "no buckling mode")):
        with pytest.raises(ValueError, match=text):
            imperfect_panel(st, [2.0], 0, **{"amplitude": 0.1, **kw})                                # type: ignore[arg-type]
    st.constraints = [Constraint(FrequencyRatio(1.0, 1), 1.0)]
    with pytest.raises(ValueError, match="no local limit"):
        imperfect_panel(st, [2.0], 0, 0.1)
