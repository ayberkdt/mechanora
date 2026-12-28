"""AS: what a result takes for granted, and where it comes from (docs/foundations/prereg/FD_V01b_assumptions_and_sources.md)."""
from __future__ import annotations

import json
import math
import re
import subprocess
import sys
from collections import Counter
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import torch
import yaml

from toporlogy.configuration import bibliography as B
from toporlogy.configuration import claims as C
from toporlogy.configuration import ykn, ykn_contracts
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.assumptions import ASSUMPTIONS, BASIS, OF_AN_ANALYSIS
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import analyse, describe, run_analysis
from toporlogy.execution.assumed import ACCEPTED, BROKEN, HOLDS, OPEN
from toporlogy.execution.cli import main
from toporlogy.fem.mesh.findings import SMALL
from toporlogy.fem.mesh.history import follower_loads, pressure_at
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.second_order import second_order
from toporlogy.references import READING, REFERENCES, Reference

ROOT = Path(__file__).resolve().parents[2]
E = 1000.0


# ------------------------------------------------------------------------- the next terms of large displacements
def energy_of(m: ElasticModel, case: str):
    """Energy of the body of St. Venant and Kirchhoff in torch, as a function of the displacements of the nodes and the factor of
    the loads: no line of the library in it but the shape functions."""
    g, s = m.problem.geom, m.solve()
    w = torch.tensor(g.dV * (m.thickness if m.dim == 2 else 1.0))
    N, dN, x = torch.tensor(np.array(g.N)), torch.tensor(np.array(g.dNdx)), torch.tensor(np.array(g.x))
    cells, ring = torch.tensor(m.mesh.cells), m.problem.around
    of = m.material_of
    young, nu, alpha = (torch.tensor(np.array([float(getattr(v, k)) for v in m.materials])[of])[:, None] for k in ("E", "nu", "alpha"))
    warm = torch.tensor(m._warmth(s.thermal[case]) @ g.N.T) if case in s.thermal else torch.zeros_like(w)
    dead = torch.tensor(sum(np.asarray(a.vector)[:m.n] for a in m.acts if a.case == case and a.kind != "temperature"))

    def energy(u: torch.Tensor, lam: float) -> torch.Tensor:
        ue = u.reshape(-1, m.dim)[cells]
        H = torch.nn.functional.pad(torch.einsum("eai,eqaj->eqij", ue, dN), (0, 3 - m.dim, 0, 3 - m.dim))
        if ring:
            H = H + (torch.einsum("qa,ea->eq", N, ue[..., 0]) / x[..., 0])[..., None, None] * torch.diag(torch.tensor([0.0, 0.0, 1.0], dtype=torch.float64))
        e = 0.5 * (H + H.mT + H.mT @ H) - lam * (alpha * warm)[..., None, None] * torch.eye(3, dtype=torch.float64)
        mu, la = young / (2 + 2 * nu), young * nu / ((1 + nu) * (1 - 2 * nu))
        if m.plane == "stress" and m.dim == 2:
            la = 2 * mu * la / (la + 2 * mu)                                                 # free across the plane
            e = e[..., :2, :2]
        tr = e.diagonal(dim1=-2, dim2=-1).sum(-1)
        return ((0.5 * la * tr ** 2 + mu * (e ** 2).sum((-1, -2))) * w).sum() - lam * (dead @ u)
    return energy, s


def terms_of(m: ElasticModel, case: str = "load", h: float = 0.05) -> tuple[float, float]:
    """The shares of the second and the third term from four solutions of the whole nonlinear problem with ±h and ±2h times the loads."""
    energy, s = energy_of(m, case)
    T = torch.tensor(s.reduction.T.toarray())
    force = torch.func.grad(lambda z, lam: energy(T @ z, lam))
    stiffness = torch.func.hessian(lambda z, lam: energy(T @ z, lam))
    zero = torch.zeros(T.shape[1], dtype=torch.float64)
    K = stiffness(zero, 0.0)
    first = torch.linalg.solve(K, -(force(zero, 1.0)))

    def solved(lam: float) -> torch.Tensor:
        z = lam * first
        for _ in range(30):
            dz = torch.linalg.solve(stiffness(z, lam), -force(z, lam))
            z = z + dz
            if float(dz.norm()) < 1e-13 * float(z.norm()):
                return z
        raise AssertionError("no solution")
    up, down, up2, down2 = (solved(v) for v in (h, -h, 2 * h, -2 * h))
    even = [(up + down) / (2 * h ** 2), (up2 + down2) / (8 * h ** 2)]
    odd = [((up - down) / (2 * h) - first) / h ** 2, ((up2 - down2) / (4 * h) - first) / (4 * h ** 2)]
    second, third = (4 * even[0] - even[1]) / 3, (4 * odd[0] - odd[1]) / 3                                # errors of the order h⁴
    work = float(first @ K @ first)
    return float(first @ K @ second) / work, float(first @ K @ third) / work


def parts() -> dict[str, ElasticModel]:
    warm = Elastic(E, 0.3, alpha=1e-4)
    out = {}
    for plane in ("stress", "strain"):
        m = ElasticModel(rectangle(5, 2, 10.0, 2.0, "T6"), warm, plane=plane, thickness=0.7)
        out[plane] = m.fix("left").fix("right", "y").traction("top", [0.5, -2.0]).traction("right", [-3.0, 0.0]).temperature(20.0)
    out["solid"] = ElasticModel(box(3, 2, 1, 10.0, 2.0, 1.5, "H8"), warm).fix("left").traction("right", [-1.0, -0.5, 0.2])
    out["ring"] = ElasticModel(rectangle(3, 3, 3.0, 2.0, "Q9", origin=[2.0, 0.0]), warm, plane="axisymmetric").fix("bottom").traction("top", [2.0, -3.0]).temperature(50.0)
    out["cells"] = ElasticModel(rectangle(4, 2, 8.0, 2.0, "Q4"), warm).fix("left").pressure("top", 0.8)
    return out


@pytest.mark.parametrize("name", ["stress", "strain", "solid", "ring", "cells"])
def test_as1_the_terms_against_whole_solutions(name):
    m = parts()[name]
    q, want = second_order(m.solve()), terms_of(m)
    off = [abs(a - b) / max(map(abs, want)) for a, b in zip(q.terms, want, strict=True)]
    print("AS1", name, q.terms, "off", off, "size", q.size)
    assert max(off) < 1e-5 and max(map(abs, want)) > 1e-3


def strip(L: float = 100.0, h: float = 2.0, n: int = 40, nu: float = 0.0) -> ElasticModel:
    return ElasticModel(rectangle(n, 2, L, h, "Q9"), Elastic(E, nu)).fix("left")


def bent(part: float, held: bool) -> ElasticModel:
    """A cantilever with a force at its end, or a strip between two walls under an even load, whose linear deflection is about
    ``part`` of its length."""
    L, h = 100.0, 2.0
    EI, w = E * h ** 3 / 12.0, part * L
    if held:
        return strip().fix("right").traction("top", [0.0, -384.0 * EI * w / L ** 4])
    return strip().traction("right", [0.0, -3.0 * EI * w / L ** 3 / h])


def strut(part: float, side: float = 0.02) -> ElasticModel:
    """A column that is held at one end, with ``part`` of its buckling load and ``side`` times as much across."""
    P = part * math.pi ** 2 * E * 2.0 ** 3 / 12.0 / 4.0 / 100.0 ** 2
    return strip().traction("right", [-P / 2.0, -side * P / 2.0])


def exact(m: ElasticModel) -> float:
    """Change of the way of the loads in the solution with large displacements, as a part of the linear one."""
    s = m.solve()
    f, u = s.F[:m.n, 0], s.vector()
    v = PartHistory(m, large=True).run({"load": Course([0, 1], [0, 1])}, 0.25, {"end": 1.0}).vector("end")
    return float(f @ v / (f @ u)) - 1.0


def test_as2_closed_forms_of_beams():
    """Strut: the second term is 3/2 P ∫ w'² dx over the work of the loads. Strip between walls: the third one is minus twice the energy
    of the stretch ½ mean(w'²) over that work."""
    m = strut(0.05)
    s = m.solve()
    P, H = -float(s.F[0:m.n:2, 0].sum()), -float(s.F[1:m.n:2, 0].sum())
    EI, L = E * 2.0 ** 3 / 12.0, 100.0
    # w = H x² (3 L − x)/(6 EI): ∫ w'² = 2 H² L⁵/(15 EI²)
    want = 1.5 * P * 2.0 * H ** 2 * L ** 5 / (15.0 * EI ** 2) / (H ** 2 * L ** 3 / (3.0 * EI) + P ** 2 * L / (2.0 * E))
    q = second_order(s)
    m2 = bent(0.002, True)
    s2 = m2.solve()
    load = -float(s2.F[1:m2.n:2, 0].sum()) / L
    # w = q x² (L − x)²/(24 EI): ∫ w'² = q² L⁷/(30240 EI²), ∫ q w = q² L⁵/(720 EI)
    slope = load ** 2 * L ** 7 / (30240.0 * EI ** 2)
    want2 = -0.5 * E * 2.0 * slope ** 2 / L / (load ** 2 * L ** 5 / (720.0 * EI))
    q2 = second_order(s2)
    print("AS2 strut", q.terms[0], want, "strip", q2.terms[1], want2)
    assert q.terms[0] == pytest.approx(want, rel=0.01) and q2.terms[1] == pytest.approx(want2, rel=0.02)
    assert abs(q2.terms[0]) < 0.05 * abs(q2.terms[1])


@pytest.mark.parametrize("name", ["cantilever", "strip", "strut"])
def test_as3_what_it_says_beforehand(name):
    """Up to changes of a tenth the terms say what the solution with large displacements then finds."""
    out = []
    for size in {"cantilever": (0.05, 0.1, 0.25), "strip": (0.001, 0.003, 0.005), "strut": (0.02, 0.05, 0.08)}[name]:
        m = strut(size) if name == "strut" else bent(size, name == "strip")
        q, there = second_order(m.solve()), exact(m)
        out.append((size, q.softer, there))
        assert abs(q.softer - there) <= 0.25 * max(abs(there), 1e-4), out
        assert (q.softer > 0) == (there > 0)
    print("AS3", name, out)
    assert abs(out[-1][2]) > 0.03


def turned_points() -> dict[str, tuple[ElasticModel, ElasticModel]]:
    """A force on an arm: at a reference point that moves with the end of the bar, and at the end of a block that is a million times
    stiffer."""
    def bar(dim: int, arm: float) -> tuple[ElasticModel, ElasticModel]:
        L, h, n = 100.0, 10.0, 20
        size, kind = ((h,), "Q9") if dim == 2 else ((h, h), "T10")
        across, F = (2,) * (dim - 1), np.array([-0.3, -0.03, 0.012][:dim]) * (1.0 if dim == 2 else 6.0)
        make = rectangle if dim == 2 else box
        short = ElasticModel(make(n, *across, L, *size, kind), Elastic(E, 0.0)).fix("left")
        short.remote("tip", "right", at=[L + arm, *([h / 2] * (dim - 1))]).load_remote("tip", F)
        mesh = make(n + 4, *across, L + arm, *size, kind)
        hard = mesh.points[mesh.cells].mean(axis=1)[:, 0] > L
        long = ElasticModel(replace(mesh, cell_tags=hard.astype(int), regions={"bar": 0, "block": 1}),
                            {"bar": Elastic(E, 0.0), "block": Elastic(1e6 * E, 0.0)}).fix("left")
        return short, long.traction("right", F / h ** (dim - 1))
    return {"plane": bar(2, 20.0), "solid": bar(3, 20.0)}


@pytest.mark.parametrize("name", ["plane", "solid"])
def test_as4_a_force_on_an_arm(name):
    a, b = (second_order(m.solve()) for m in turned_points()[name])
    print("AS4", name, a, b)
    assert a.terms[1] is None and a.terms[0] == pytest.approx(b.terms[0], rel=1e-3)
    assert a.stress == pytest.approx(b.stress, rel=1e-3) and a.field == pytest.approx(b.field, rel=1e-3) and a.field > 1e-3


def test_as5_a_ring_in_water():
    """An oval load on a ring with a pressure outside: the ring gives way as 4/3 of what it does under a pressure that keeps its
    direction. In the terms the turning adds 2/9 of the second one."""
    ratio = []
    for t in (1.0, 0.5):
        R = 50.0
        m = rectangle(24, 2, 1.0, 1.0, "Q9")
        a, r = 0.5 * math.pi * m.points[:, 0], R - 0.5 * t + t * m.points[:, 1]
        part = ElasticModel(replace(m, points=np.column_stack([r * np.sin(a), r * np.cos(a)])), Elastic(E, 0.0)).fix("left", "x").fix("right", "y")
        p = 0.02 * 3.0 * E * t ** 3 / 12.0 / R ** 3
        part.pressure("top", p, "water")

        def oval(x, p=p):
            q = np.arctan2(x[:, 0], x[:, 1])
            return -20.0 * p * np.cos(2.0 * q)[:, None] * np.stack([np.sin(q), np.cos(q)], axis=1)
        part.traction("top", oval, "oval")
        q = second_order(part.solve().combined({"both": {"water": 1.0, "oval": 1.0}}), "both")
        ratio.append(q.pressure / q.terms[0])
    at_once = 2.0 * ratio[1] - ratio[0]                                                                  # a ring without thickness
    print("AS5", ratio, at_once, 2 / 9)
    assert at_once == pytest.approx(2.0 / 9.0, rel=0.01)


def test_as18_a_body_of_revolution_under_pressure():
    """The section of a tube, and a quarter of its ring in plane strain: the same shares."""
    a, b, p = 40.0, 50.0, 0.01 * E
    ring = ElasticModel(rectangle(8, 1, b - a, 5.0, "Q9", origin=(a, 0.0)), Elastic(E, 0.3), plane="axisymmetric")
    ring.fix("bottom", "y").fix("top", "y").pressure("left", p)
    m = rectangle(24, 8, 1.0, 1.0, "Q9")
    q, r = 0.5 * math.pi * m.points[:, 0], a + (b - a) * m.points[:, 1]
    flat = ElasticModel(replace(m, points=np.column_stack([r * np.sin(q), r * np.cos(q)])), Elastic(E, 0.3), plane="strain")
    flat.fix("left", "x").fix("right", "y").pressure("bottom", p)
    x, y = second_order(ring.solve()), second_order(flat.solve())
    print("AS18", x, y)
    assert [*x.terms, x.stress, x.field, x.pressure] == pytest.approx([*y.terms, y.stress, y.field, y.pressure], rel=1e-3)
    assert x.pressure > 1e-3
    u = np.random.default_rng(3).standard_normal((2, ring.n))
    push = [(ring.facets("left"), pressure_at(ring.mesh, ring.facets("left"), 1.0))]
    f = [follower_loads(ring.mesh, u[0] + h * u[1], push, 1.0, True)[0] for h in (-2e-2, -1e-2, 1e-2, 2e-2)]
    slope = (8.0 * (f[2] - f[1]) - (f[3] - f[0])) / 0.12
    assert np.abs(follower_loads(ring.mesh, u[0], push, 1.0, True)[1] @ u[1] - slope).max() < 1e-8 * np.abs(slope).max()


def test_as6_what_it_refuses():
    m = strip().traction("right", [0.0, -1e-3])
    s = PartHistory(m, large=True).run({"load": Course([0, 1], [0, 1])}, 0.5, {"end": 1.0})
    with pytest.raises(ModelError, match="linear solution"):
        second_order(s)
    with pytest.raises(ModelError, match="direct"):
        second_order(m.solve("iterative"))
    still = ElasticModel(rectangle(4, 4), Elastic(E, 0.3, alpha=1e-5))
    for side in ("left", "right", "bottom", "top"):
        still.fix(side)
    still.temperature(10.0)
    assert second_order(still.solve()).size == 0.0                                          # nothing expands, nothing moves


# ------------------------------------------------------------------------- the assumptions of an analysis
BAR = """
part: {type: rectangle, size: [100, 2], cells: [40, 2]}
mesh: {element: Q9}
thickness: 5
material: {E: 1000, nu: 0.0, yield: 1.0e+3}
supports: [{type: fixed, where: left, name: wall}]
loads: {load: [{type: traction, where: right, value: [0, -0.01]}]}
"""


def summary(text: str = BAR, **changes) -> dict:
    return run_analysis(read_analysis({**yaml.safe_load(text), **changes})).summary


def states(r: dict) -> dict[str, str]:
    return {q["name"]: q["state"] for q in r["assumptions"]}


def test_as7_small_displacements_are_calculated():
    """A strip between walls whose deflection is 1 % of its length, about which the old rule of thumb said nothing; a cantilever whose
    end moves by 8 % of its length, about which it warned."""
    held = summary(supports=[{"type": "fixed", "where": "left"}, {"type": "fixed", "where": "right"}],
                   loads={"load": [{"type": "traction", "where": "top", "value": [0, -384.0 * E * 8 / 12 * 1.0 / 1e8]}]})
    free = summary(loads={"load": [{"type": "traction", "where": "right", "value": [0, -3.0 * E * 8 / 12 * 8.0 / 1e6 / 2]}]})
    for r, state, part in ((held, BROKEN, 0.01), (free, HOLDS, 0.08)):
        c = r["cases"]["load"]
        assert c["largest displacement"] == pytest.approx(100 * part, rel=0.02)
        assert states(r)["small_displacements"] == state
        assert ("large_displacement" in {f["code"] for f in r["findings"]}) == (state == BROKEN)
        assert (c["second order"]["size"] > SMALL) == (state == BROKEN)
    text = "\n".join(describe(held))
    print("AS7", held["cases"]["load"]["second order"], free["cases"]["load"]["second order"], "\n", text)
    assert "DOES NOT HOLD: small_displacements" in text and "less far" in text


@pytest.mark.parametrize("name", ["linear_elastic", "dead_loads", "small_strains", "elastic_cycles", "straight_before_it_buckles"])
def test_as8_calculated_ones_can_go_both_ways(name):
    """Each assumption that the program looks at: a file where it holds (or stays open) and one where it does not."""
    push = lambda v: {"load": [{"type": "traction", "where": "right", "value": [v, 0]}]}                      # noqa: E731
    if name == "linear_elastic":
        good, bad = summary(loads=push(1.0)), summary(loads=push(1.0), material={"E": 1000, "nu": 0.0, "yield": 0.9})
        assert states(summary(loads=push(1.0), material={"E": 1000, "nu": 0.0}))[name] == OPEN
        told = next(q["looked at"] for q in bad["assumptions"] if q["name"] == name)
        assert "100 % of the volume" in told
    elif name == "dead_loads":
        good, bad = (summary(loads={"load": [{"type": "pressure", "where": "right", "value": p},                      # on the end of a strut
                                             {"type": "traction", "where": "right", "value": [0, -0.1 * p]}]}) for p in (1e-5, 8.2e-3))
    elif name == "small_strains":
        law = {"E": 1000, "nu": 0.3, "yield": 1.0, "law": {"type": "j2", "hardening": 20.0}}
        good, bad = (summary(material=law, loads=push(v), history={"loads": {"load": {"ramp": 1}}, "step": 0.5, "report": {"end": 1}}) for v in (1.2, 2.5))
    elif name == "elastic_cycles":
        steel = {"E": 1000, "nu": 0.3, "yield": 1.0, "fatigue": {"strength": 2.0, "life": 1e6, "k": 7, "range": [1e4, 1e7], "mean": "none", "source": "invented"}}
        good, bad = (summary(material=steel, loads=push(v), fatigue={"use": {"blocks": [{"loads": {"load": [-1, 1]}}]}})
                     for v in (0.5, 1.5))
    else:
        many = {"buckling": [{"case": "load", "modes": 1}]}
        good, bad = (summary(material={"E": 1000, "nu": 0.0, "yield": y}, loads=push(-0.01), **many) for y in (10.0, 1e-3))
    print("AS8", name, states(good), states(bad))
    assert states(good)[name] in (HOLDS, OPEN) and states(bad)[name] == BROKEN
    assert name in OF_AN_ANALYSIS


def test_as9_reasons_in_the_file(tmp_path):
    raw = {**yaml.safe_load(BAR), "assumptions": {"rigid_supports": "a wall of concrete", "miner": "one load only"}}
    o, folder, _ = analyse(_file(tmp_path, raw), tmp_path / "out", lambda s: None)
    got = {q["name"]: q for q in o.summary["assumptions"]}
    assert got["rigid_supports"]["state"] == ACCEPTED and got["rigid_supports"]["reason"] == "a wall of concrete"
    assert any(f["code"] == "assumption" and "miner" in f["text"] for f in o.summary["findings"])
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "takes for granted" in page and "a wall of concrete" in page and all(q["says"].split(":")[0] in page for q in got.values())
    assert json.loads((folder / "results.json").read_text(encoding="utf-8"))["assumptions"] == o.summary["assumptions"]
    for wrong, at in (({"rigid_support": "x"}, "assumptions.rigid_support"), ({"rigid_supports": ""}, "assumptions.rigid_supports"),
                      ({"rigid_supports": 3}, "assumptions.rigid_supports"), (["rigid_supports"], "assumptions")):
        with pytest.raises(ConfigError) as e:
            read_analysis({**raw, "assumptions": wrong})
        assert [k for k, _ in e.value.errors] == [at]


def _file(folder: Path, raw: dict) -> Path:
    f = folder / "part.yaml"
    f.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return f


def test_as10_a_load_that_comes_slowly():
    """The bound that the report prints for ``quasi_static``: three modes under a load that comes during t_r exceed the static answer of
    no mode by more than 1/(π f t_r); the bound is reached. And the report prints the time of 5 %."""
    rng, most = np.random.default_rng(1), 0.0
    for _ in range(200):
        f, tr = rng.uniform(1.0, 50.0), rng.uniform(0.02, 3.0)
        w, t = 2 * math.pi * f, np.linspace(tr, tr + 1.0 / f, 400)
        x = 1.0 - (np.sin(w * t) - np.sin(w * (t - tr))) / (w * tr)
        inside = np.linspace(0.0, tr, 2000)
        early = inside / tr - np.sin(w * inside) / (w * tr) - inside / tr
        over = max(float((x - 1.0).max()), float(early.max()))
        most = max(most, over * math.pi * f * tr)
        assert over <= (1.0 + 1e-9) / (math.pi * f * tr)
    r = summary(material={"E": 1000, "nu": 0.0, "rho": 1e-6}, modes=1)
    f = r["frequencies"][0]["frequency"]
    told = next(q["looked at"] for q in r["assumptions"] if q["name"] == "quasi_static")
    t = float(re.search(r"at least ([\d.e+-]+) s", told)[1])
    print("AS10", most, f, told)
    assert most > 0.99 and t == pytest.approx(1.0 / (math.pi * 0.05 * f), rel=0.05)


def test_as11_heat_and_files_without_loads():
    hot = yaml.safe_load((ROOT / "examples/analysis/hot_bracket.yaml").read_text(encoding="utf-8"))
    r = run_analysis(read_analysis(hot, ROOT / "examples/analysis")).summary
    assert {"steady_heat", "constant_heat_properties", "constant_properties"} <= set(states(r))
    only = summary(material={"E": 1000, "nu": 0.0, "rho": 1e-6}, modes=1, loads=None)
    assert set(states(only)) <= {"rigid_supports", "plane_state", "isotropic_stiffness"} and "rigid_supports" in states(only)


# ------------------------------------------------------------------------- the register
def test_as12_one_name_for_one_assumption():
    used = {a for c in C.CLAIMS for a in c.assumptions}
    assert used <= set(ASSUMPTIONS) and set(ASSUMPTIONS) == used | set(OF_AN_ANALYSIS)
    assert len({a.says for a in ASSUMPTIONS.values()}) == len(ASSUMPTIONS)
    for a in ASSUMPTIONS.values():
        assert a.basis in BASIS and a.says.endswith(".") and a.otherwise.endswith(".") and a.says.isascii() and a.otherwise.isascii(), a.id
        for t in a.shown:
            path, _, name = t.partition("::")
            assert f"def {name.split('[')[0]}(" in (ROOT / path).read_text(encoding="utf-8"), t
    conditions = [c for m in ykn_contracts.method_contracts().values() for c in m["conditions"]]
    assert len({(c["id"], c["description"], c["kind"]) for c in conditions}) == len({c["id"] for c in conditions}) == len(used)
    known = {f"A.{a}" for a in ASSUMPTIONS}
    named = re.findall(r'^condition = "([^"]+)"', "\n".join(p.read_text(encoding="utf-8") for p in (ROOT / "science/theories").glob("*.toml")), re.M)
    assert named and set(named) <= known


def test_as13_the_command(capsys):
    assert main(["assumptions"]) == 0
    assert sum(line and not line.startswith(" ") for line in capsys.readouterr().out.splitlines()) == len(ASSUMPTIONS)
    assert main(["assumptions", "linear_elastic"]) == 0
    text = capsys.readouterr().out
    assert all(f"{c.id}: " in text for c in C.resting_on("linear_elastic")) and "plane_state.theory.toml" in text and text.isascii()
    assert main(["assumptions", "linear_elastik"]) == 2 and "linear_elastic" in capsys.readouterr().err


# ------------------------------------------------------------------------- the sources
def test_as14_what_was_read():
    """No statement claims a source that nobody read, and one place says how much was read."""
    assert {r.read for r in REFERENCES.values()} <= set(READING)
    with pytest.raises(ValueError, match="read must be one of"):
        Reference("somebody_1900", "Somebody", 1900, "Something", read="sure")
    for r in REFERENCES.values():
        said = r.note.lower()
        if re.search(r"text not read|the paper itself not read|not read in this|original not read|memory, not confirmed|not looked up", said):
            assert r.read in ("not read", "abstract only"), r.key
    for spec in ykn_contracts.citation_contracts().values():
        for q in spec["citations"]:
            r = next(r for k, r in REFERENCES.items() if ykn_contracts.reference_id(k) == q["reference_id"])
            assert q["locator"] is None and q["review"] == "pending" and q["note"].endswith(f"reading: {r.read}")
            assert q["relation"] == ("implements" if r.read in ("read", "parts read") else "background")
    for n in ykn.ykn_notes(cited=[], run=None):
        if n["id"].startswith("toporlogy.source."):
            assert (n["basis"] == "source") == ("Reading: read." in n["statement"] or "Reading: parts read." in n["statement"]), n["id"]


def test_as15_used_and_on_the_shelf():
    used = B.used_references()
    store = {r["aliases"][0] for r in ykn_contracts.reference_store()}
    assert store == set(used) and all(used.values()) and 200 < len(used) < len(REFERENCES)
    page = (ROOT / "docs/kaynakca.md").read_text(encoding="utf-8")
    assert B.write_bibliography(ROOT / "docs", write=False) == [], "python -m toporlogy.configuration.bibliography --write docs"
    shelf = page.split("## Rafta duranlar")[1]
    assert all(f"`{k}`" in shelf for k in set(REFERENCES) - set(used)) and not any(f"`{k}`" in shelf for k in used)
    assert C.render_assumptions(ROOT) == (ROOT / "docs/varsayimlar.md").read_text(encoding="utf-8")


def test_as16_bibtex():
    text = B.bibtex(REFERENCES)
    entries = re.findall(r"^@(article|misc)\{([^,]+),\n((?:  .+\n)+)\}$", text, re.M)
    assert [k for _, k, _ in entries] == sorted(REFERENCES)
    kinds = Counter(kind for kind, _, _ in entries)
    for kind, key, body in entries:
        assert body.count("{") == body.count("}"), key
        fields = dict(re.findall(r"^  (\w+) = \{(.*)\},?$", body, re.M))
        r = REFERENCES[key]
        assert fields["year"] == str(r.year) and fields["title"] == "{" + r.title + "}" and fields.get("doi", "") == r.doi
        if kind == "article":
            assert fields["journal"] and re.fullmatch(r"[A-Za-z]?\d+(--[A-Za-z]?\d+)?", fields["pages"]), key
            assert r.publisher.startswith(fields["journal"].replace("\\&", "&")) and fields["volume"] in r.publisher
    print("AS16", kinds)
    assert kinds["article"] > 150


@pytest.mark.ykn
def test_as17_ykn_reads_all_of_it(tmp_path):
    """Contracts, sources and theories in YKN: no complaint, and six functions follow from the theories that name them."""
    pytest.importorskip("ykn")

    def ask(*args: str) -> str:
        r = subprocess.run([sys.executable, "-m", "ykn", *args], cwd=ROOT, capture_output=True, text=True, check=False)
        assert r.returncode == 0, r.stdout + r.stderr
        return r.stdout
    said = ask("theory", "code", "science/theories")
    linked = sum(f.read_text(encoding="utf-8").count("[code.") for f in (ROOT / "science/theories").glob("*.toml"))
    assert said.count("  follows: code.") == linked >= 7 and "agrees, not derived" not in said
    contracts = len(C.CLAIMS) + len(ykn_contracts.citation_contracts())
    built = ask("catalog", "build", "--output", str(tmp_path / "catalog.json"))
    assert f"{contracts} method(s)" in built and "0 diagnostic(s)" in built, built
