"""HE — stresses without a value where a held face ends (preregistration: docs/foundations/prereg/FD_T01_held_edges.md)."""
import copy
import math

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.notches import held_ends, held_exponent
from toporlogy.fem.mesh.recovery import recover_stress

WEDGES = [(w, nu, p) for w in (75, 90, 135, 180, 225, 270, 360) for nu, p in ((0.3, "strain"), (0.4, "stress"))]


@pytest.mark.parametrize(("w", "nu", "plane"), WEDGES)
def test_he1_the_exponent(w, nu, plane):
    """phi = a z^s, psi = b z^s: free where the angle is 0, held where it is w. With s real a and its conjugate give one
    complex equation, whose determinant is D(s) below; it is analytic in s."""
    s, k, o = held_exponent(w, nu, plane), (3 - nu) / (1 + nu) if plane == "stress" else 3 - 4 * nu, math.radians(w)

    def D(z):
        # a [k e^{i z o} + e^{-i z o}] + conj(a) z [e^{-i z o} - e^{i (2 - z) o}] = 0 and the conjugate equation
        one = np.array([[k * np.exp(1j * z * o) + np.exp(-1j * z * o), z * (np.exp(-1j * z * o) - np.exp(1j * (2 - z) * o))],
                        [z * (np.exp(1j * z * o) - np.exp(-1j * (2 - z) * o)), k * np.exp(-1j * z * o) + np.exp(1j * z * o)]])
        return one[0, 0] * one[1, 1] - one[0, 1] * one[1, 0]

    def around(lo, hi, top):
        """How many zeros lie in lo < Re z < hi, |Im z| < top."""
        c = [complex(lo, -top), complex(hi, -top), complex(hi, top), complex(lo, top), complex(lo, -top)]
        z = np.concatenate([np.linspace(a, b, 20000, endpoint=False) for a, b in zip(c, c[1:], strict=False)])
        v = np.array([D(x) for x in z[::10]])
        return round(np.angle(np.roll(v, -1) / v).sum() / (2 * math.pi))
    assert 0.0 < s < 1.0
    assert around(1e-3, s - 1e-3, 3.0) == 0                                                   # no smaller one
    assert around(s - 1e-3, s + 1e-3, 3.0) >= 1                                               # and this is one
    if around(s - 1e-3, s + 1e-3, 1e-3) == 1:                                                 # a real one
        assert abs(D(s)) < 1e-9


def growth(build, sizes):
    top = []
    for n in sizes:
        m = build(n)
        s = m.solve()
        top.append(recover_stress(s, "p").largest()[0])
    return np.array(top[1:]) / top[:-1]


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_he2_the_stress_grows_with_the_mesh(plane):
    def pulled(n):
        m = ElasticModel(rectangle(n, n, 1.0, 1.0, "Q9"), Elastic(1000.0, 0.3), plane=plane)
        return m.fix("left").traction("right", [1.0, 0.0], case="p")
    want = 2.0 ** (1.0 - held_exponent(90.0, 0.3, plane))
    got = growth(pulled, (16, 32, 64))
    print("HE2", plane, want, got)
    assert np.abs(got / want - 1.0).max() < 0.03


def test_he2_a_rigid_face_in_an_edge():
    def pressed(n):
        m = ElasticModel(rectangle(2 * n, n, 2.0, 1.0, "Q9"), Elastic(1000.0, 0.3), plane="strain")
        m.fix("bottom").remote("punch", lambda x: (np.abs(x[:, 1] - 1.0) < 1e-9) & (np.abs(x[:, 0] - 1.0) < 0.2501))
        return m.load_remote("punch", force=[0.0, -1.0], case="p")
    got = growth(pressed, (16, 32, 64))
    print("HE2 punch", got)
    assert np.abs(got / math.sqrt(2.0) - 1.0).max() < 0.05


def test_he3_the_ends_that_are_found():
    m = box(3, 4, 2, 3.0, 2.0, 1.0, "H8")
    f = m.boundary_facets()
    c = m.points[m.facet_nodes(f)]
    left, back = f[(np.abs(c[..., 0]) < 1e-9).all(axis=1)], f[(np.abs(c[..., 1]) < 1e-9).all(axis=1)]
    x, y, z = m.points.T
    rim = (x < 1e-9) & ((y < 1e-9) | (y > 2 - 1e-9) | (z < 1e-9) | (z > 1 - 1e-9))
    got = held_ends(m, left)
    assert set(got) == set(np.flatnonzero(rim).tolist())
    assert all(w == pytest.approx(90.0) and s == pytest.approx(held_exponent(90.0, 0.3)) for w, s in got.values())
    half = held_ends(m, left, mirrors=back)
    assert set(half) == set(np.flatnonzero(rim & ~((y < 1e-9) & (z > 1e-9) & (z < 1 - 1e-9))).tolist())
    flat = rectangle(4, 4, 1.0, 1.0, "Q4")
    f = flat.boundary_facets()
    side = f[(np.abs(flat.points[flat.facet_nodes(f)][..., 0]) < 1e-9).all(axis=1)]
    assert not held_ends(flat, side, 0.0, "stress") and len(held_ends(flat, side, 0.3, "stress")) == 2
    skew = rectangle(4, 4, 1.0, 1.0, "Q4")
    skew.points[:, 0] -= skew.points[:, 1]                                         # 45 degrees at one end, 135 at the other
    got = held_ends(skew, side, 0.3, "strain")
    assert [round(w) for w, _ in got.values()] == [135] and not held_ends(flat, np.zeros((0, 2), int))


PLATE = {"name": "p", "plane": "stress", "part": {"type": "rectangle", "size": [40, 20], "cells": [16, 8]}, "mesh": {"element": "Q9"},
         "material": {"E": 70000, "nu": 0.3, "rho": 2.7e-9}, "points": {"b": {"where": {"y": "max", "x": [15, 25]}, "at": [20, 20]}},
         "supports": [{"type": "springs", "where": "bottom", "normal": 1000, "tangential": 1000}],
         "loads": {"p": [{"type": "point", "point": "b", "force": [0, -100]}]}, "limits": [{"stress": "von_mises", "upper": 100}]}


def limits(**over):
    raw = copy.deepcopy(PLATE)
    raw.update(copy.deepcopy(over))
    return run_analysis(read_analysis(raw, "."))


def test_he4_verdicts():
    o = limits()
    q = o.summary["limits"][0]
    assert q["verdict"] == "UNVERIFIED" and "held or moves as something rigid, 180 degrees" in q["why"]
    assert "held_edge" in [f["code"] for f in o.summary["findings"]]
    soft = {"b": {**PLATE["points"]["b"], "rigid": False}}
    q = limits(points=soft).summary["limits"][0]
    assert q["verdict"] == "PASS" and not q["why"]
    q = limits(limits=[{"stress": "von_mises", "upper": 100, "average": 5}]).summary["limits"][0]
    assert q["verdict"] == "PASS"
    fixed = [{"type": "fixed", "where": "left"}]
    pull = {"p": [{"type": "force", "where": "right", "force": [100, 0]}]}
    q = limits(points={}, supports=fixed, loads=pull).summary["limits"][0]
    assert q["verdict"] == "UNVERIFIED" and "90 degrees" in q["why"]
    spring = [{"type": "springs", "where": "left", "normal": 1e5, "tangential": 1e5}]
    assert limits(points={}, supports=spring, loads=pull).summary["limits"][0]["verdict"] == "PASS"
    moved = {"p": [{"type": "displacement", "where": "right", "value": [0.001, 0]}]}
    assert limits(points={}, supports=fixed, loads=moved).summary["limits"][0]["verdict"] == "UNVERIFIED"
    o = limits(points={}, supports=fixed, loads=pull, modes=3,
               response=[{"load": "p", "name": "swing", "from": 1000, "to": 20000, "damping": 0.02,
                          "watch": [{"at": [40, 10], "along": "x"}]}],
               limits=[{"response": "swing", "stress": "von_mises", "upper": 1e4}])
    assert o.summary["limits"][0]["verdict"] == "UNVERIFIED" and "90 degrees" in o.summary["limits"][0]["why"]
    o = limits(points={}, supports=fixed, loads=pull, motion={"hit": {"loads": {"p": {"hold": True}}, "until": 2e-5, "step": 5e-8}},
               limits=[{"motion": "hit", "stress": "von_mises", "upper": 100}])
    assert o.summary["limits"][0]["verdict"] == "UNVERIFIED" and "90 degrees" in o.summary["limits"][0]["why"]


def test_he5_what_is_judged():
    fixed, pull = [{"type": "fixed", "where": "left"}], {"p": [{"type": "force", "where": "right", "force": [100, 0]}]}
    away = [{"stress": "von_mises", "upper": 100, "where": {"x": [1.0, 40]}}]          # half a cell from the end and more
    q = limits(points={}, supports=fixed, loads=pull, limits=away).summary["limits"][0]
    assert q["verdict"] == "PASS" and not q["why"]
    # six-node triangles: the largest stress lies at the neighbour of the end
    part = {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [40, 20], "names": ["bottom", "right", "top", "left"]}}
    o = limits(part=part, mesh={"size": 5})
    node = o._node_at(o.summary["limits"][0]["at"])
    print("HE5", node, list(o.held_edges))
    assert o.summary["limits"][0]["verdict"] == "UNVERIFIED"
    assert o._corner_beside(node) in o.held_edges
    ends = list(o.held_edges)
    beside = np.setdiff1d(np.unique(o.model.mesh.cells[np.isin(o.model.mesh.cells, ends).any(axis=1)]), ends)
    assert all(o._at_corner(int(v)).startswith("the node next to the end") for v in beside)
    assert not any(o._at_corner(int(v), beside) for v in beside)
