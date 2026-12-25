"""From a laminate study to whole plies and sheets of core (docs/foundations/prereg/SD10_whole_plies.md)."""
from __future__ import annotations

import functools
import json
from collections.abc import Callable
from itertools import product
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from test_laminate_study import CFRP, STRENGTH, held
from test_sandwich import CORE

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.laminate_build import laid_study, resolve_laminate
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.resolve import read_config
from toporlogy.core.laminate import Laminate, Ply
from toporlogy.execution.runner import run_setup
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, laminate_study
from toporlogy.optimization.laminate_failure import first_ply_failure
from toporlogy.optimization.laminate_responses import (BucklingRatio, DisplacementRatio, FrequencyRatio, LaminateMass,
                                                       ply_constraints)
from toporlogy.optimization.sandwich_responses import sandwich_constraints
from toporlogy.optimization.stacking import Catalogue, StackingRules
from toporlogy.optimization.study import Constraint
from toporlogy.optimization.whole_plies import PlyStock, WholePlies, exact_margins, whole_plies
from toporlogy.optimizers.gcmma import GCMMA

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "research" / "laminate_panel.yaml"
T, ANGLES = 0.125, (0.0, 45.0, -45.0, 90.0)
A, B = 300.0, 200.0
Needs = Callable[[LaminateModel], list[Constraint]]


def ply(m: Any, t: float) -> Ply:
    return Ply(m.stiffness, 0.0, t, m.alpha, m.rho)


def builder(n: tuple[int, int], needs: Needs, Nx: float = -20.0, p: float = 2e-3) -> Any:
    """A plate on four edges that move freely in the plane: ``Nx`` [N/mm] in case 0, pressure in case 1. Without a core
    the variable is the thickness of the outer plies."""
    mesh = flat_rectangle(A, B, *n)
    s = mesh.node_sets
    fixed = sorted({*held(mesh, {k: (2,) for k in ("left", "right", "top", "bottom")}), 0, 1, 6 * n[0] + 1})

    def build(half: tuple[float, ...], core: float | None) -> tuple[Any, np.ndarray]:
        t = T if core is None else core
        face = tuple(DesignLayer(CFRP, a, "v" if core is None and k == 0 else T) for k, a in enumerate(half))
        lay = LayUp(face, True, None if core is None else DesignLayer(CORE, 0.0, "v"))
        m = LaminateModel(mesh, lay, [DesignVariable("v", 0.5 * t, 1.5 * t)], fixed, start=[t])
        F = np.stack([m.shell.line_load(s["right"], (Nx * B, 0, 0)) + m.shell.line_load(s["left"], (-Nx * B, 0, 0)),
                      m.shell.surface_load((0, 0, p))], axis=1)
        return laminate_study(m, F, LaminateMass(), needs(m), GCMMA()), np.array([t])
    return build


def stock(slots: tuple[int, ...], cores: tuple[float, ...] = (), rules: StackingRules = StackingRules(balanced=False)) -> PlyStock:
    return PlyStock(Catalogue(ply(CFRP, T), tuple((a,) for a in ANGLES)), rules, slots, tuple(ply(CORE, c) for c in cores))


# ------------------------------------------------------------------------------------------------- WP1
def test_wp1_exact_margins() -> None:
    """Uniform compression: first ply failure of laminate theory, lowest eigenvalues; the smooth values differ."""
    half = (45.0, 0.0, -45.0, 90.0, 0.0)

    def need(m: LaminateModel) -> list[Constraint]:
        return [*ply_constraints(m, "hashin", 1 / 1.5), Constraint(FrequencyRatio(40.0, 6), 1.0),
                Constraint(BucklingRatio(1.5, 4, cases=[0]), 1.0), Constraint(LaminateMass(), 1e-3)]
    study, v = builder((6, 4), need, Nx=-300.0, p=0.0)(half, None)
    m, sh = exact_margins(study, v), study.physics.model.shell
    lam = Laminate(tuple(Ply(CFRP.stiffness, a, T) for a in (*half, *half[::-1])))
    theory = first_ply_failure(lam, STRENGTH, "hashin", N=[-300.0, 0, 0]).load_factor / 1.5
    f, b = sh.modes(1)[0][0] / (2 * np.pi), sh.buckling(study.F[:, 0], 2)[0][0]
    smooth = float(study.evaluate((v - 0.5 * T) / T, gradients=False).values["buckling_ratio"])
    err = [min(x for k, x in m.items() if k.startswith("zone")) / theory - 1, m["frequency_ratio"] / (f / 40.0) ** 2 - 1,
           m["buckling_ratio"] / (b / 1.5) - 1, m["mass"] / (1e-3 / (10 * T * 1.57e-9 * A * B)) - 1]
    print("WP1", err, "smooth buckling", smooth * m["buckling_ratio"])
    assert np.abs(err).max() <= 1e-9 and smooth * m["buckling_ratio"] > 1.001


# ------------------------------------------------------------------------------------------------- WP2, WP4 brute force
CORES, SLOTS = (4.0, 5.0, 6.0), (1, 2, 3)


def several(m: LaminateModel) -> list[Constraint]:
    """Frequency, buckling, plies, faces, core and deflection at once."""
    s = m.shell.mesh
    mid = int(np.argmin(np.abs(s.nodes[:, 0] - A / 2) + np.abs(s.nodes[:, 1] - B / 2)))
    return [Constraint(FrequencyRatio(765.0, 4), 1.0), Constraint(BucklingRatio(8.0, 4, cases=[0]), 1.0),
            *ply_constraints(m, "hashin", 1 / 1.5), *sandwich_constraints(m, {"wrinkling": 0.5, "dimpling": 0.5}, 1 / 1.5),
            Constraint(DisplacementRatio(6 * mid + 2, 0.35, cases=[1]), 1.0)]


@functools.cache
def meshes() -> tuple[Any, Any]:
    c, f = (builder(n, several, Nx=-12.0, p=0.003) for n in ((6, 4), (12, 8)))
    return c, f


@functools.cache
def found(finer: bool) -> WholePlies:
    c, f = meshes()
    return whole_plies(c, stock(SLOTS, CORES), f if finer else None, 100)


def test_wp2_against_every_sequence() -> None:
    """All 252 laminates computed on both meshes, one by one."""
    w, best, passing = found(True), {}, {}
    for c, n in product(CORES, SLOTS):
        for h in product(ANGLES, repeat=n):
            m = min(min(exact_margins(*b(h, c)).values()) for b in meshes())
            best[n, c] = max(best.get((n, c), 0.0), m)
            if m >= 1.0:
                passing.setdefault((n, c), []).append(h)
    order = [(n, None if c is None else c.thickness) for _, n, c in stock(SLOTS, CORES).combinations()]
    first = next(k for k in order if k in passing)
    print("WP2 best of every combination", {k: round(best[k], 3) for k in order}, "found", w.half, w.core, w.checked, w.proven, w.rows)
    assert (len(w.half or ()), w.core) == first and w.half in passing[first] and w.proven
    assert [(r["plies_per_half"], r["core"]) for r in w.rows] == order[:order.index(first) + 1]
    for r in w.rows[:-1]:
        assert r["result"] == "excluded" and best[r["plies_per_half"], r["core"]] <= r["bound"] * (1 + 1e-6)
    study, v = meshes()[1](w.half, w.core)
    assert w.margins == pytest.approx(exact_margins(study, v), rel=1e-9)
    assert w.mass == pytest.approx(study.evaluate((v - study.physics.model.lower) / v, gradients=False).f0, rel=1e-12)


def test_wp4_without_the_finer_mesh() -> None:
    """Control: the search on the coarse mesh alone takes a laminate that fails on the finer one."""
    w = found(False)
    m = exact_margins(*meshes()[1](w.half or (), w.core))
    print("WP4", w.half, w.core, w.margins, "finer", min(m.values()), "with it", found(True).half, found(True).core)
    assert w.found and min(w.margins.values()) >= 1.0 > min(m.values()) and w.mass < found(True).mass


# ------------------------------------------------------------------------------------------------- WP3 no eigenvalue
def test_wp3_requirements_without_a_cut() -> None:
    """Strength alone: a combination is excluded by computing all of its sequences, and left open otherwise."""
    b = builder((2, 2), lambda m: ply_constraints(m, "hashin", 1 / 1.5), Nx=-500.0, p=0.0)
    w, short = whole_plies(b, stock((1, 2, 3, 4)), None, 100), whole_plies(b, stock((1, 2, 3)), None, 3)
    load = {n: max(first_ply_failure(Laminate(tuple(Ply(CFRP.stiffness, a, T) for a in (*h, *h[::-1]))), STRENGTH, "hashin",
                                     N=[-500.0, 0, 0]).load_factor / 1.5 for h in product(ANGLES, repeat=n)) for n in (1, 2, 3)}
    print("WP3", w.half, w.proven, w.rows, "theory", load, "short", short.found, short.proven, short.rows)
    assert w.proven and w.core is None and len(w.half or ()) == next(n for n, x in load.items() if x >= 1.0)
    assert [r["checked"] for r in w.rows[:-1]] == [4 ** r["plies_per_half"] for r in w.rows[:-1]]
    assert all(r["margin"] == pytest.approx(load[r["plies_per_half"]], rel=1e-9) for r in w.rows[:-1])
    assert not short.proven and [(r["result"], r["bound"]) for r in short.rows[:2]] == [("open", None)] * 2


# ------------------------------------------------------------------------------------------------- WP5, WP6 from a file
STEP = {"type": "plies", "thickness": 0.131, "core_step": 1, "per_half": [4, 5], "min_share": 0.1, "max_run": 2, "outer": [45, -45]}


def small(**changes: Any) -> dict[str, Any]:
    cfg = read_config(EXAMPLE)
    cfg["domain"]["n"] = [6, 4]
    return {**cfg, "post": [STEP], **changes}


def test_wp5_from_the_file(tmp_path: Path) -> None:
    """Optimisation and step as a user runs them; the finished lay-up written into a file of its own."""
    cfg = small()
    s = run_setup(build_setup(resolve_laminate(cfg), []), tmp_path)
    d = json.loads((tmp_path / "plies.json").read_text(encoding="utf-8"))
    print("WP5", s["status"], s["post"]["plies"]["summary"], len(d["combinations"]))
    assert s["status"] == "ok" and d["proven"] and s["post"]["plies"]["passed"] and d["price"] == pytest.approx(
        d["mass"] / s["objective"] - 1, rel=1e-9)
    t = d["core"]
    lay = {**d["layup"], "middle": ["honeycomb", 0, "c"]}
    again = {**cfg, "layup": lay, "variables": {"c": [0.5 * t, 1.5 * t]}, "domain": {**cfg["domain"], "n": [12, 8]}, "post": []}
    m = exact_margins(build_setup(resolve_laminate(again), []).study, [t])
    assert m == pytest.approx(d["margins"], rel=1e-9) and min(m.values()) >= 1.0 and min(m, key=m.__getitem__) == d["governing"]
    r, less = resolve_laminate(cfg), []
    for o in (45.0, -45.0):                                       # the next lighter core, every sequence of the rules
        for q in ((-o, 0.0, 90.0), (-o, 90.0, 0.0), (0.0, -o, 90.0), (90.0, -o, 0.0), (0.0, 90.0, -o), (90.0, 0.0, -o)):
            less.append(min(min(exact_margins(*laid_study(r, 0.131, (o, *q), t - 1.0, k)).values()) for k in (1, 2)))
    print("WP5 next lighter core, best of twelve", max(less))
    assert max(less) < 1.0


def test_wp5_a_stock_that_is_too_small(tmp_path: Path) -> None:
    s = run_setup(build_setup(resolve_laminate(small(post=[{**STEP, "per_half": [4, 4], "core_range": [6, 8]}])), []), tmp_path)
    d = json.loads((tmp_path / "plies.json").read_text(encoding="utf-8"))
    print("WP5", s["status"], s["post"]["plies"]["summary"])
    assert s["status"] != "ok" and s["post"]["plies"]["passed"] is False and not d["found"] and len(d["combinations"]) == 3


@pytest.mark.parametrize(("change", "path", "text"), [
    ({"thickness": None}, "post.0.thickness", "number"), ({"thickness": -1}, "post.0.thickness", "> 0"),
    ({"core_step": None}, "post.0.core_step", "required"), ({"core_range": [6.2, 6.8]}, "post.0.core_range", "no multiple of 1"),
    ({"per_half": [5, 4]}, "post.0.per_half", "fewest, most"), ({"limit": 0}, "post.0.limit", "integer >= 1"),
    ({"angles": []}, "post.0.angles", "list of angles"), ({"rule": 1}, "post.0.rule", "unknown key"),
    ({"balanced": "yes"}, "post.0.balanced", "true or false")])
def test_wp6_refused_options(change: dict[str, Any], path: str, text: str) -> None:
    with pytest.raises(ConfigError) as e:
        resolve_laminate(small(post=[{**STEP, **change}]))
    assert any(p.startswith(path) and text in m for p, m in e.value.errors), e.value.errors


def test_wp6_refused_studies() -> None:
    base, lay = small(), {"symmetric": False, "layers": [["ply", 0, "t45"], ["ply", 45, "t0"], ["honeycomb", 0, "core"], ["ply", 0, "t90"]]}
    for change, text in (({"objective": {"type": "frequency", "f_min": 60}}, "must be mass"), ({"layup": lay}, "must be symmetric"),
                         ({"zones": [{"box": [[0, 0, -1], [100, 500, 1]], "layup": base["layup"]}]}, "zones"),
                         ({"layup": {"symmetric": True, "layers": [["ply", "t45", "t0"], ["ply", 0, "t90"]], "middle": ["honeycomb", 0, "core"]}},
                          "angles of the layup are variables")):
        with pytest.raises(ConfigError, match=text):
            resolve_laminate({**base, **change})
    with pytest.raises(ValueError, match="slots >= 1"):
        stock(())
    with pytest.raises(ValueError, match="needs the density"):
        PlyStock(Catalogue(Ply(CFRP.stiffness, 0.0, T), ((0.0,),)), StackingRules(), (1,))
    with pytest.raises(ValueError, match="limit >= 1"):
        whole_plies(meshes()[0], stock((1,), (4.0,)), None, 0)
