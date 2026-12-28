"""Sharp corners and means of a stress over a distance.
Registered in docs/foundations/prereg/FD_F02_notches.md (NT1 to NT10)."""
from dataclasses import replace
from math import pi
from pathlib import Path

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import run_analysis, stress_measure
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.notches import ball_means, corner_exponent, first_means, sharp_corners
from toporlogy.fem.mesh.recovery import recover_stress

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "inner_corner.yaml"


def without(mesh, gone):
    """A mesh without the cells whose centres are ``gone``, its boundary as the set "edge"."""
    m = Mesh(mesh.points, mesh.cells[~gone(mesh.cell_centroids())], mesh.element)
    m.facet_sets["edge"] = m.boundary_facets()
    return m


# ------------------------------------------------------------------------------------------------------ NT1
@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "H8", "T4", "T10"])
def test_nt1_an_l(element):
    flat = element in ("T3", "T6", "Q4", "Q9")
    whole = rectangle(8, 8, 2.0, 2.0, element) if flat else box(4, 4, 2, 2.0, 2.0, 1.0, element)
    m = without(whole, lambda c: (c[:, 0] > 1) & (c[:, 1] > 1))
    got = sharp_corners(m)
    on = np.flatnonzero((np.abs(m.points[:, :2] - 1.0) < 1e-12).all(axis=1))
    assert set(got) == set(on.tolist()) and all(abs(v - 270.0) < 1e-9 for v in got.values())
    assert not sharp_corners(whole)


@pytest.mark.parametrize("angle", [225, 270, 315])
def test_nt1_a_fan(angle):
    n = angle // 15
    w = np.radians(np.linspace(0, angle, n + 1))
    X = np.vstack([[0.0, 0.0], np.column_stack([np.cos(w), np.sin(w)])])
    got = sharp_corners(Mesh(X, np.column_stack([np.zeros(n, int), np.arange(1, n + 1), np.arange(2, n + 2)]), "T3"))
    assert list(got) == [0] and abs(got[0] - angle) < 1e-9


def test_nt1_a_crack_and_half_of_it():
    """A slit from the left to the middle: its two sides have their own nodes. In the upper half the ligament is a plane of symmetry."""
    m = rectangle(8, 8, 2.0, 2.0, "Q4")
    slit = np.flatnonzero((np.abs(m.points[:, 1] - 1) < 1e-12) & (m.points[:, 0] < 1 - 1e-12))
    X, C = np.vstack([m.points, m.points[slit]]), m.cells.copy()
    new = {int(k): len(m.points) + i for i, k in enumerate(slit)}
    for c in np.flatnonzero(m.cell_centroids()[:, 1] > 1):
        C[c] = [new.get(int(v), int(v)) for v in C[c]]
    got = sharp_corners(Mesh(X, C, "Q4"))
    assert len(got) == 1 and np.allclose(X[next(iter(got))], [1, 1]) and abs(next(iter(got.values())) - 360) < 1e-9
    half = rectangle(8, 4, 2.0, 1.0, "Q4")
    ahead = half.facets_where(lambda x: (np.abs(x[:, 1]) < 1e-12) & (x[:, 0] > 1 - 1e-12))
    got = sharp_corners(half, mirrors=ahead)
    assert not sharp_corners(half) and len(got) == 1 and np.allclose(half.points[next(iter(got))], [1, 0]) and abs(next(iter(got.values())) - 360) < 1e-9


def ring(element, n, inside=1.0, outside=5.0, turn=pi / 2, across=None):
    """A ring around the origin, its cells smaller towards the hole."""
    m = rectangle(across or n, n, 1.0, 1.0, element)
    r, q = inside * (outside / inside) ** m.points[:, 0], turn * m.points[:, 1]
    X = np.column_stack([r * np.cos(q), r * np.sin(q)])
    X[np.abs(X) < 1e-12] = 0.0
    return replace(m, points=X)


@pytest.mark.parametrize(("element", "n"), [("T3", 4), ("Q4", 4), ("T6", 2), ("Q9", 2)])
def test_nt1_a_round_hole_is_none(element, n):
    m = ring(element, n)
    flat = np.concatenate([m.facet_sets["bottom"], m.facet_sets["top"]])
    assert not sharp_corners(m) and not sharp_corners(m, mirrors=flat)


# ------------------------------------------------------------------------------------------------------ NT2
def test_nt2_exponents():
    for angle, value in ((210, 0.7520), (225, 0.6736), (240, 0.6157), (270, 0.5445), (300, 0.5122), (330, 0.5015), (180, 1.0), (360, 0.5)):
        v, w = corner_exponent(angle), np.radians(angle)
        assert abs(v - value) < 5e-5 and abs(np.sin(v * w) + v * np.sin(w)) < 1e-10
    with pytest.raises(ValueError, match="180 to 360"):
        corner_exponent(90.0)


# ------------------------------------------------------------------------------------------------------ NT3
def kirsch(X):
    """(…, 3): xx, yy, xy of a plate that is pulled along x with 1 and has a hole of radius 1."""
    x, y = X[..., 0], X[..., 1]
    r2, q = x * x + y * y, np.arctan2(y, x)
    a, b = 1 / r2, 1 / r2 ** 2
    return np.stack([1 - a * (1.5 * np.cos(2 * q) + np.cos(4 * q)) + 1.5 * b * np.cos(4 * q),
                     -a * (0.5 * np.cos(2 * q) - np.cos(4 * q)) - 1.5 * b * np.cos(4 * q),
                     -a * (0.5 * np.sin(2 * q) + np.sin(4 * q)) + 1.5 * b * np.sin(4 * q)], axis=-1)


def on_edge(field):
    """The traction of a stress field on an edge that is given with its normals."""
    def of(X, N):
        s = field(X)
        return np.stack([s[..., 0] * N[..., 0] + s[..., 2] * N[..., 1], s[..., 2] * N[..., 0] + s[..., 1] * N[..., 1]], axis=-1)
    return of


@pytest.mark.parametrize(("element", "n"), [("T6", 24), ("Q9", 16)])
def test_nt3_a_hole(element, n):
    m = ElasticModel(ring(element, n), Elastic(1000.0, 0.3)).roller("bottom").roller("top")
    m.traction("right", lambda X: on_edge(kirsch)(X, X / np.linalg.norm(X, axis=-1, keepdims=True)), case="pull")
    s = m.solve()
    r = recover_stress(s, "pull")
    top = int(np.argmin(np.linalg.norm(m.mesh.points - [0.0, 1.0], axis=1)))
    print("NT3", element, "largest", r.largest())
    assert abs(r.largest()[0] / 3.0 - 1) < 0.03 and np.allclose(r.largest()[1], [0, 1])
    planes = [(np.array([0.0, -1.0]), 0.0), (np.array([-1.0, 0.0]), 0.0)]
    g = (np.arange(1500) + 0.5) / 1500 * 2 - 1
    disc = np.stack(np.meshgrid(g, g, indexing="ij"), axis=-1).reshape(-1, 2)
    disc = disc[np.linalg.norm(disc, axis=1) <= 1.0]
    for d in (0.1, 0.3, 1.0):
        P = np.array([0.0, 1.0]) + d * disc
        want = kirsch(P[np.linalg.norm(P, axis=1) >= 1.0]).mean(axis=0)
        b = ball_means(s, r.full, np.array([top]), np.array([0]), d, "pull", planes=planes)
        off = [float(stress_measure(b.stress[0], k, "stress", 0.3) / stress_measure(want, k, "stress", 0.3) - 1) for k in ("von_mises", "max_principal", "xx")]
        print("NT3", element, d, "off", off, "cells", b.cells[0], "smooth", np.abs(b.smooth - b.stress).max(), "coarse", np.abs(b.coarse - b.stress).max())
        assert max(map(abs, off)) < 0.01 and abs(b.stress[0, 2]) < 1e-12


# ------------------------------------------------------------------------------------------------------ NT4
LAM = corner_exponent(270.0)


def corner(X):
    """(…, 3): the field that opens a corner of 270 degrees at the origin; the free quarter is x > 0, y > 0. From Airy's
    function r^(λ+1) f(θ), θ from the middle of the material."""
    x, y = X[..., 0], X[..., 1]
    r, q = np.hypot(x, y), np.arctan2(y, x) - np.radians(225.0)
    q = np.mod(q + pi, 2 * pi) - pi
    p, m = LAM + 1, LAM - 1
    c = -np.cos(p * 0.75 * pi) / np.cos(m * 0.75 * pi)
    f, f1, f2 = np.cos(p * q) + c * np.cos(m * q), -p * np.sin(p * q) - c * m * np.sin(m * q), -p * p * np.cos(p * q) - c * m * m * np.cos(m * q)
    k = r ** m / (LAM * p * (1 + c))                                                                # the hoop stress is r^(λ-1) in the middle
    rr, qq, rq = k * (f2 + p * f), k * LAM * p * f, -k * LAM * f1
    w = np.arctan2(y, x)
    C, S = np.cos(w), np.sin(w)
    return np.stack([rr * C * C + qq * S * S - 2 * rq * S * C, rr * S * S + qq * C * C + 2 * rq * S * C, (rr - qq) * S * C + rq * (C * C - S * S)], axis=-1)


def l_part(n, power=3):
    """An L of size 1 around the origin, its cells smaller towards the corner, with the exact field on its outer edges."""
    m = without(rectangle(2 * n, 2 * n, 2.0, 2.0, "Q9", (-1.0, -1.0)), lambda c: (c[:, 0] > 0) & (c[:, 1] > 0))
    at = np.linspace(-1.0, 1.0, 4 * n + 1)
    to = np.sign(at) * np.abs(at) ** power
    to[1::2] = 0.5 * (to[:-1:2] + to[2::2])                                                       # nodes on sides stay in their middle
    m = replace(m, points=np.interp(m.points, at, to))
    out = m.facets_where(lambda x: np.abs(np.abs(x).max(axis=1) - 1) < 1e-9)
    model = ElasticModel(m, Elastic(1000.0, 0.3))

    def pull(X):
        i = np.argmax(np.abs(X), axis=-1)
        N = np.zeros(X.shape)
        np.put_along_axis(N, i[..., None], np.sign(np.take_along_axis(X, i[..., None], axis=-1)), axis=-1)
        return on_edge(corner)(X, N)
    at = [int(np.argmin(np.linalg.norm(m.points - p, axis=1))) for p in ([-1, -1], [1, -1])]
    return model.fix([at[0]], "xy").fix([at[1]], "y").traction(out, pull, case="open")


def test_nt4_a_sharp_corner():
    n = 10
    s = l_part(n).solve()
    r = recover_stress(s, "open")
    X = s.model.mesh.points
    node = int(np.argmin(np.linalg.norm(X, axis=1)))
    assert sharp_corners(s.model.mesh) == {node: pytest.approx(270.0)}
    # the mean of r^(λ-1) times a function of the angle over a part of a disc: 2 / (λ+1) d^(λ-1) times the mean over the angle
    w = np.radians(90 + (np.arange(20000) + 0.5) / 20000 * 270)
    shape = corner(np.column_stack([np.cos(w), np.sin(w)])).mean(axis=0) * 2 / (LAM + 1)
    print("NT4 support forces", [np.abs(s.reaction(k, "open")[0]).max() for k in s.supports()])
    for d in (0.5, 0.1, 0.02):
        b = ball_means(s, r.full, np.array([node]), np.array([0]), d, "open")
        want = shape * d ** (LAM - 1)
        off = np.abs(b.stress[0] - want).max() / np.abs(want).max()
        print("NT4", d, b.stress[0], want, "off", off, "cells", b.cells[0])
        assert off < 0.01


def test_nt4_the_largest_stress_of_the_mesh():
    tops = []
    for n in (4, 8, 16):
        s = l_part(n, 1).solve()
        tops.append(recover_stress(s, "open").largest()[0])
    up = [tops[1] / tops[0], tops[2] / tops[1]]
    print("NT4 largest", tops, up, 2 ** (1 - LAM))
    assert all(abs(v / 2 ** (1 - LAM) - 1) < 0.10 for v in up)


# ------------------------------------------------------------------------------------------------------ NT5
@pytest.mark.parametrize(("across", "limit"), [pytest.param(28, 0.03, marks=pytest.mark.xfail(strict=True, reason="missed as registered: 4.4 % below, 28 cells across "
                                               "are too few for this radius")), (70, 0.01)])
def test_nt5_an_elliptic_hole(across, limit):
    """Half axes 2 across the load and 1 along it: 1 + 2 * 2 / 1 = 5."""
    m = ring("Q9", 28, 1.0, 60.0, across=across)
    t = np.log(np.linalg.norm(m.points, axis=1)) / np.log(60.0)
    m = replace(m, points=m.points * np.column_stack([np.ones(m.n_nodes), 2 - t]))
    model = ElasticModel(m, Elastic(1000.0, 0.3)).roller("bottom").roller("top")
    model.traction("right", lambda X: np.stack([X[..., 0], 0 * X[..., 0]], axis=-1) / np.linalg.norm(X, axis=-1, keepdims=True), case="pull")
    r = recover_stress(model.solve(), "pull")
    print("NT5", across, r.largest())
    assert abs(r.largest()[0] / 5 - 1) < limit and np.allclose(r.largest()[1], [0, 2]) and not sharp_corners(m)


# ------------------------------------------------------------------------------------------------------ NT6
@pytest.mark.parametrize(("element", "r"), [("T6", 0.25), ("T6", 0.4), ("T10", 0.3), ("T10", 0.5)])
def test_nt6_bending(element, r):
    """Stress y along x in a bar of height 2: σ (1 - z) at the depth z, whose mean is 4 r / (3 π) or 3 r / 8."""
    flat = element == "T6"
    m = rectangle(16, 8, 4.0, 2.0, element, (0.0, -1.0)) if flat else box(8, 4, 4, 4.0, 2.0, 2.0, element, (0.0, -1.0, -1.0))
    model = ElasticModel(m, Elastic(1000.0, 0.0))

    def pull(X):
        t = np.zeros(X.shape)
        t[..., 0] = X[..., 1]
        return t
    model.fix("left", "x").fix([int(np.argmin(np.linalg.norm(m.points - np.eye(m.dim)[0] * 0.0, axis=1)))], "yz"[:m.dim - 1])
    if not flat:
        model.fix([int(np.argmin(np.linalg.norm(m.points - [0.0, 0.0, 1.0], axis=1)))], "y")
    s = model.traction("right", pull, case="bend").solve()
    node = int(np.argmin(np.linalg.norm(m.points - ([2.0, 1.0] if flat else [2.0, 1.0, 0.0]), axis=1)))
    b = ball_means(s, recover_stress(s, "bend").full, np.array([node]), np.array([0]), r, "bend")
    want = 1 - (4 * r / (3 * pi) if flat else 3 * r / 8)
    size = pi * r * r / 2 if flat else 2 * pi * r ** 3 / 3
    print("NT6", element, r, b.stress[0, 0] / want - 1, b.volume[0] / size - 1, b.cells[0])
    assert abs(b.stress[0, 0] / want - 1) < 0.005


# ------------------------------------------------------------------------------------------------------ NT7
def test_nt7_two_materials():
    m = rectangle(8, 8, 4.0, 2.0, "Q9")
    m = replace(m, cell_tags=np.where(m.cell_centroids()[:, 1] > 1, 1, 0), regions={"soft": 0, "stiff": 1})
    model = ElasticModel(m, {"soft": Elastic(100.0, 0.0), "stiff": Elastic(300.0, 0.0)}).fix("left", "x").fix("bottom", "y").fix("right", "x", 0.04, case="pull")
    s = model.solve()
    node = int(np.argmin(np.linalg.norm(m.points - [2.0, 1.0], axis=1)))
    r = recover_stress(s, "pull")
    b = ball_means(s, r.full, np.array([node, node]), np.array([0, 1]), 0.7, "pull")
    first = first_means(s, np.array([node, node]), np.array([0, 1]), 0.7, "pull")
    print("NT7", b.stress, first)
    for t in (b.stress, b.smooth, b.coarse, first):
        assert np.abs(t - [[1.0, 0, 0], [3.0, 0, 0]]).max() < 1e-9


# ------------------------------------------------------------------------------------------------------ NT8
def bracket(**changes):
    import yaml
    spec = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    spec["mesh"] = {"element": "T6", "size": 3.0, "near": {"upper": 0.8, "inner": 0.8}}
    return {**spec, **changes}


def outcome(spec):
    return run_analysis(read_analysis(spec), say=lambda s: None)


def test_nt8_verdicts():
    many = [{"stress": "max_principal", "upper": u} for u in (1.0, 160.0, 1e6)]
    mean = [{"stress": "max_principal", "upper": u, "average": 1.0} for u in (1.0, 160.0)]
    # the last one was on the clamped face "top" before; its ends have no finite stress either (test_held_edges.py)
    o = outcome(bracket(limits=[*many, *mean, {"stress": "max_principal", "upper": 160.0, "where": "bottom"}]))
    got = o.summary["limits"]
    print("NT8", [(q["what"], q["value"], q["uncertainty"], q["verdict"]) for q in got])
    assert [q["verdict"] for q in got] == ["UNVERIFIED"] * 3 + ["FAIL", "PASS", "PASS"]
    assert all("270 degrees" in q["why"] and "1.37 times" in q["why"] for q in got[:3]) and all(q["why"] == "" for q in got[3:])
    found = [f for f in o.summary["findings"] if f["code"] == "sharp_corner"]
    assert len(found) == 1 and found[0]["level"] == "warning" and np.allclose(found[0]["at"], [12, 12])
    assert got[3]["what"].endswith("mean over 1") and 0 < got[3]["uncertainty"] < 0.1
    a, b = (q["cases"]["push"] for q in o.summary["results"])
    assert b["value"] == got[3]["value"] < a["value"] and b["uncertainty"] == got[3]["uncertainty"]


def test_nt8_a_fillet_is_judged():
    round_ = bracket()
    round_["part"]["outline"]["radii"] = [0, 0, 0, 3, 0, 0]
    round_["part"]["outline"]["corners"] = ["", "", "", "fillet", "", ""]
    round_["mesh"] = {"element": "T6", "size": 3.0, "near": {"fillet": 0.4}}
    o = outcome(round_)
    print("NT8 fillet", [(q["what"], q["value"], q["verdict"]) for q in o.summary["limits"]])
    assert not o.corners and [q["verdict"] for q in o.summary["limits"]] == ["PASS", "PASS"]


def test_nt8_an_index_of_failure():
    o = outcome(bracket(material={"E": 72e3, "nu": 0.33, "strength": {"tension": 500.0, "compression": 500.0}}, limits=[{"failure": "max_principal"}]))
    q = o.summary["limits"][0]
    assert q["verdict"] == "UNVERIFIED" and "sharp corner" in q["why"] and q["value"] < 1


# ------------------------------------------------------------------------------------------------------ NT9
def test_nt9_no_silent_answer():
    q = outcome(bracket(mesh={"element": "T6", "size": 3.0}, limits=[{"stress": "von_mises", "upper": 1e6, "average": 0.01}])).summary["limits"][0]
    print("NT9", q)
    assert q["verdict"] == "UNVERIFIED" and q["uncertainty"] >= 1.0 and "larger than the distance" in q["why"] and np.isfinite(q["value"])
    for bad, place, text in (({"stress": "von_mises", "average": 1.0, "take": "mean"}, "results.0.take", "max or min"), ({"stress": "von_mises", "average": 0.0}, "results.0.average", "above 0"),
                             ({"displacement": "x", "average": 1.0}, "results.0", "average")):
        with pytest.raises(ConfigError) as e:
            read_analysis(bracket(results=[bad]))
        assert place in str(e.value) and text in str(e.value)
    m = l_part(2, 1)
    s = m.solve()
    with pytest.raises(ValueError, match="distance > 0"):
        ball_means(s, recover_stress(s, "open").full, np.array([0]), np.array([0]), 0.0, "open")


def test_nt9_large_displacements():
    """The mean is taken over the undeformed part, of the true stresses."""
    spec = {"name": "bar", "part": {"type": "rectangle", "size": [4, 1], "cells": [8, 2]}, "mesh": {"element": "Q9"}, "material": {"E": 100.0, "nu": 0.0}, "supports": [{"type": "fixed", "where": "left", "components": "x"},
            {"type": "fixed", "where": "bottom", "components": "y"}], "loads": {"pull": [{"type": "traction", "where": "right", "value": [10.0, 0.0]}]},
            "history": {"step": 0.5, "report": {"end": 1.0}, "large": True}, "results": [{"stress": "xx", "average": 0.6}, {"stress": "xx"}]}
    a, b = (q["cases"]["end"]["value"] for q in outcome(spec).summary["results"])
    assert abs(a / b - 1) < 1e-9 and b > 10.0


# ------------------------------------------------------------------------------------------------------ NT10
def test_nt10_the_largest_mean_is_not_at_the_largest_stress():
    """A sharp corner beside a wide notch: next to the corner the stress is higher, over a distance it is lower."""
    spec = bracket(mesh={"element": "T6", "size": 0.55}, results=[{"stress": "max_principal", "average": 4.0}], limits=[{"stress": "max_principal", "upper": 100.0, "average": 4.0}])
    o = outcome(spec)
    m, s = o.model, o.solution
    n = m.mesh.used_nodes()
    v = stress_measure(first_means(s, n, np.zeros(len(n), int), 4.0, "push"), "max_principal", "stress", 0.33)
    q = o.summary["limits"][0]
    best = m.mesh.points[n[int(np.argmax(v))]]
    raw = o.recovered("push").largest()[1]
    print("NT10", len(n), "nodes; largest mean at", q["at"], "by all nodes", best, "largest stress at", raw, q["value"], v.max())
    assert len(n) > 10_000 and np.linalg.norm(np.array(q["at"]) - best) < 1.0 and abs(q["value"] / v.max() - 1) < 0.01
