"""FD_S03: products with the stiffness of a mesh without its matrix, and solutions made of them
(docs/foundations/prereg/FD_S03_matrix_free.md)."""
from __future__ import annotations

import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

from toporlogy.core.drawing import Outline, circle, path
from toporlogy.core.hyperelastic import MooneyRivlin
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.fem.elements import D_plane_strain, D_plane_stress
from toporlogy.fem.mesh import iterative, model as model_module
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.matrix_free import CellLevel, CellProducts, CellStiffness, why_not
from toporlogy.fem.mesh.mesh import box, bubbled, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, cut_open, interface_facets
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.problem import ElasticProblem, rigid_modes
from toporlogy.fem.mesh.recovery import goal_error
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined
from toporlogy.fem.mesh.stability import buckling
from toporlogy.solvers import amg
from toporlogy.solvers.amg import IterationError, padded

STEEL = Elastic(E=200e3, nu=0.3, rho=7.8e-9)
PLANE, SPACE = ("T3", "T6", "T7", "Q4", "Q9"), ("T4", "T10", "T11", "H8")
SRC = Path(__file__).resolve().parents[2] / "src"


def mesh_of(element: str, curved: bool):
    """A small uneven mesh, with straight or with curved edges."""
    plain = {"T7": "T6", "T11": "T10"}.get(element, element)
    m = rectangle(9, 7, 1.3, 1.0, plain) if element in PLANE else box(5, 4, 3, 1.3, 1.0, 0.8, plain)
    m = perturb(m, 0.15 / 9 if element in PLANE else 0.03, seed=3, curved=0.012 if curved else 0.0)
    return bubbled(m) if plain != element else m


# ------------------------------------------------------------------------------------------------------ MF1, MF2
@pytest.mark.parametrize("curved", [False, True], ids=["straight", "curved"])
@pytest.mark.parametrize("element", PLANE + SPACE)
def test_mf1_products(element, curved):
    m = mesh_of(element, curved)
    rng = np.random.default_rng(1)
    kinds = [D_plane_stress(0.3), 1e6 * D_plane_strain(0.4)] if m.dim == 2 else [isotropic_stiffness(1.0, 0.3), isotropic_stiffness(1e6, 0.4)]
    of = (m.cell_centroids()[:, 0] > 0.6).astype(int)
    factor = rng.uniform(0.1, 10.0, m.n_cells)
    own = rng.normal(size=(m.n_cells, len(kinds[0]), len(kinds[0])))
    own = own @ np.swapaxes(own, 1, 2) + np.eye(len(kinds[0]))
    X = rng.normal(size=(m.n_nodes * m.dim, 3))
    worst = 0.0
    for D, given in ((kinds[0], None), (np.stack(kinds)[of], None), (np.stack(kinds)[of] * factor[:, None, None],
                                                                     (np.stack(kinds), of, factor)), (own, None)):
        p = ElasticProblem(m, D, 0.7 if m.dim == 2 else 1.0)
        for block in (4096, 13):                                                             # one block, and many small ones
            Y = CellProducts(p, kinds=given, block=block)
            y = Y(X)
            size = (abs(p.K) @ np.abs(X)).max()
            worst = max(worst, np.abs(y - p.K @ X).max() / size)
            assert np.array_equal(Y(X[:, 1]), y[:, 1])
            straight = [b.J.shape[2] == 1 for b in Y.blocks]
            if m.ref.cell != "quad" and m.ref.cell != "hex" and block == 13 and given is None:
                assert all(straight) if not curved or m.ref.degree == 1 else not all(straight)
    print(element, curved, f"{worst:.1e}")
    assert worst < 1e-13


@pytest.mark.parametrize("element", ["T6", "Q9", "T10"])
def test_mf2_symmetric_and_rigid_motions(element):
    m = mesh_of(element, True)
    p = ElasticProblem(m, 3.0 * D_plane_stress(0.3) if m.dim == 2 else isotropic_stiffness(3.0, 0.3))
    K = CellProducts(p)
    x, y = np.random.default_rng(2).normal(size=(2, p.ndof))
    R = rigid_modes(m.points, m.dim)
    size = (abs(p.K) @ np.abs(R)).max()
    print(element, abs(x @ K(y) - y @ K(x)) / abs(x @ K(y)), np.abs(K(R)).max() / size)
    assert abs(x @ K(y) - y @ K(x)) < 1e-12 * np.linalg.norm(x) * np.linalg.norm(K(y)) and x @ K(x) > 0.0
    assert np.abs(K(R)).max() < 1e-13 * size


# ------------------------------------------------------------------------------------------------------ MF3
def tied():
    def part(n, z, tag):
        b = box(n, n, 2, 1.0, 1.0, 0.5, "T10", origin=(0, 0, z))
        return replace(b, facet_sets={f"{k}_{tag}": v for k, v in b.facet_sets.items()}, node_sets={f"{k}_{tag}": v for k, v in b.node_sets.items()})
    mesh = joined(part(3, 0.0, "a"), part(5, 0.5, "b"), tol=0.0)
    return ElasticModel(mesh, STEEL).fix("back_a").tie("back_b", "front_a").force("front_b", [1.0, 0.0, -2.0])


def pointed(rigid):
    m = ElasticModel(box(6, 3, 3, 2.0, 1.0, 1.0, "T10"), STEEL).springs("left", normal=5e4, tangential=1e4).remote("p", "right", at=[3.0, 0.5, 0.5], rigid=rigid)
    return m.load_remote("p", force=[0, 1.0, 0], moment=[2.0, 0, 1.0])


def sector():
    c, s = np.cos(np.radians(30)), np.sin(np.radians(30))
    o = Outline(path((1.0, 0.0), {"to": (2.0, 0.0), "name": "low"}, {"to": (2 * c, 2 * s), "centre": (0, 0), "name": "rim"},
                     {"to": (c, s), "name": "high"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "bore"}))
    o.hole(circle((1.5 * np.cos(np.radians(12)), 1.5 * np.sin(np.radians(12))), 0.12, "hole"))
    m = ElasticModel(extrude(mesh_outline(o, 0.2, "T6"), 0.3, n=2), STEEL)
    return m.cyclic("low", "high", 30.0).fix("bore", "z").springs("bore", tangential=1e3).spin(1000.0)


def bolted():
    rod = extrude(mesh_outline(Outline(circle((0, 0), 0.5, "rim")), 0.25, "T6"), [SweepLayer(1.0, 3), SweepLayer(2.0, 5)])
    rod = replace(rod, regions={"low": 1, "high": 2}, cell_tags=np.where(rod.cell_centroids()[:, 2] < 1.0, 1, 2))
    mesh = cut_open(rod, interface_facets(rod, "low", "high"), "bolt")
    return ElasticModel(mesh, STEEL).fix("lower").fix("upper").pretension("bolt", force=7.0)


def oblique():
    """A wedge on a slope and in a half pipe, with three materials and a factor for every cell."""
    o = Outline(path((0.0, 0.0), {"to": (3.0, 0.0), "name": "low"}, {"to": (2.0, 1.5), "name": "slope"}, {"to": (0.0, 1.5), "name": "top"},
                     {"to": "start", "centre": (-0.6, 0.75), "clockwise": True, "name": "arc"}))
    m = extrude(mesh_outline(o, 0.25, "T6"), 0.6, n=2)
    m = replace(m, regions={"a": 1, "b": 2, "c": 3}, cell_tags=1 + np.digitize(m.cell_centroids()[:, 0], (0.8, 1.6)))
    of = {"a": STEEL, "b": Elastic(E=2e3, nu=0.4), "c": Elastic(E=1.0, nu=0.45 - 1e-9)}
    return ElasticModel(m, of, factor=np.random.default_rng(5).uniform(0.5, 2.0, m.n_cells)).roller("slope").roller("arc").fix("lower", "z").pressure("top", 1.0)


def flat():
    return ElasticModel(box(6, 6, 4, 1.0, 1.0, 0.025, "T10"), STEEL).fix("left").force("right", [0, 0, -1.0])


def plate():
    m = ElasticModel(perturb(rectangle(14, 9, 2.0, 1.0, "T6"), 0.02, curved=0.01), STEEL, thickness=3.0)
    return m.fix("left").roller("bottom").fix("right", "x", 0.01).force("top", [0.0, -5.0])


MODELS = {"tie": tied, "rigid point": lambda: pointed(True), "elastic point": lambda: pointed(False), "sector": sector,
          "bolt": bolted, "oblique": oblique, "flat": flat, "plate": plate}


@pytest.mark.parametrize("name", list(MODELS))
def test_mf3_the_level_is_the_condensed_matrix(name):
    """Products, smoother and next level of :class:`CellLevel` against Tᵀ K T from the matrix."""
    m = MODELS[name]()
    names, F = m.loads()
    red = m.reduce(names)
    K, op = m.stiffness(), CellStiffness(m, (m._elasticities, m.material_of, m.factor))
    x = np.random.default_rng(4).normal(size=(m.n_total, 2))
    size = (abs(K) @ np.abs(x)).max()
    assert np.abs(op @ x - K @ x).max() < 1e-13 * size and np.array_equal(op @ x[:, 0], (op @ x)[:, 0])
    f0, f1 = red.reduce_load(K, F), red.reduce_load(op, F)
    assert np.abs(f0 - f1).max() < 1e-12 * max(np.abs(f0).max(), 1e-300)
    follow, modes = m._following(red), m._rigid()
    keep, slaves, B, X = iterative._padded_model(m.mesh, red.masters, follow, modes)
    first = iterative.linear_level(m.mesh, keep, slaves)
    A, C = padded(red.reduce_matrix(K), red.masters, m.n_total, m.dim), CellLevel(op, red.T, red.masters, slaves, first)
    y = np.random.default_rng(5).normal(size=(A.shape[0], 2))
    off = {"product": np.abs(A @ y - C @ y).max() / (abs(A) @ np.abs(y)).max()}
    G = sp.csr_matrix(first.T @ (A @ first))
    off["next level"] = abs(G - C.coarse).max() / abs(G).max()
    lab = amg._columns(A, X, 4.0)
    assert np.array_equal(lab, C.labels) and (name != "flat" or lab.max() + 1 < 0.6 * len(lab))
    P, Q = (B[red.masters][:, red.masters] for B in (amg._inverse_blocks(A, lab), amg._inverse_blocks(C.local, C.labels)))
    off["smoother"] = abs(P - Q).max() / abs(P).max()
    print(name, {k: f"{v:.1e}" for k, v in off.items()}, "cells with a matrix", m.mesh.n_cells - sum(len(b.cells) for b in C.cells.blocks), "of", m.mesh.n_cells)
    assert off["product"] < 1e-13 and off["next level"] < 1e-12 and off["smoother"] < 1e-9


# ------------------------------------------------------------------------------------------------------ MF4
def bar(n: int, contrast: float, element: str = "T10") -> ElasticModel:
    """A bar 4 : 1 : 1 of blocks of four materials, one end held, the other pushed down and pulled."""
    m = box(4 * n, n, n, 4.0, 1.0, 1.0, element)
    x = np.floor(m.cell_centroids() * [2.0, 2.0, 2.0]).astype(int)
    m = replace(m, regions={k: i for i, k in enumerate("abcd", 1)}, cell_tags=1 + np.random.default_rng(7).integers(0, 4, (8, 2, 2))[tuple(x.T)])
    E = {k: Elastic(E=200e3 * contrast ** (-i / 3), nu=0.3 - 0.05 * i) for i, k in enumerate("abcd")}
    return ElasticModel(m, E).fix("left").force("right", [0.0, 0.0, -1.0], case="down").force("right", [5.0, 0.0, 0.0], case="pull")


@pytest.mark.parametrize(("n", "contrast"), [(5, 1.0), (5, 1e3), pytest.param(5, 1e6, marks=pytest.mark.xfail(strict=True, reason=
    "missed as registered: energies 1.4e-8 apart, limit 1e-9; at this contrast the direct solution is itself 3e-9 off "
    "(test_mf4_a_contrast_of_a_million)")), (10, 1e3)])
def test_mf4_a_bar_of_blocks(n, contrast):
    m = bar(n, contrast)
    s = m.solve("iterative")
    names, F = m.loads()
    red = m.reduce(names)
    K = m.stiffness()
    Kr = red.reduce_matrix(K)
    z, report = iterative.solve_with_multigrid(m.mesh, Kr, red.reduce_load(K, F), red.masters, m._following(red), m._rigid())
    d = m.solve("direct")
    off = np.abs(s.U - d.U).max(axis=0) / np.abs(d.U).max(axis=0)
    work = [s.energy(c) / d.energy(c) - 1 for c in names]
    print(m.n, contrast, "iterations", s.info["iterations"], "with the matrix", report.iterations, "displacement", off, "energy", work)
    assert s.info["matrix"] is False and d.info["method"] == "direct"
    assert off.max() < 1e-7 and np.abs(work).max() < 1e-9 and s.info["iterations"] <= report.iterations + 1
    assert max(s.balance(c)["force error"] for c in names) < 1e-7


def test_mf4_a_contrast_of_a_million():
    """Written after the first run: both ways and the direct solver beside a solution that is refined with residuals in long
    numbers."""
    m = bar(5, 1e6)
    names, F = m.loads()
    red = m.reduce(names)
    K = red.reduce_matrix(m.stiffness())
    f = red.reduce_load(m.stiffness(), F)
    solve, a = Factorization(K, "spd").solve, K.data.astype(np.longdouble)
    best = solve(f).astype(np.longdouble)
    for _ in range(6):
        rest = np.stack([f[:, c] - np.add.reduceat(a * best[K.indices, c], K.indptr[:-1]) for c in range(2)], axis=1)
        best += solve(rest.astype(float))
    U = red.expand(best.astype(float))
    off = {}
    for way in ("iterative", "direct"):
        s = m.solve(way)
        off[way] = [float(np.abs(s.U[:, c] - U[:, c]).max() / np.abs(U[:, c]).max()) for c in range(2)]
        off[way] += [abs(float(F[:, c] @ (s.U[:, c] - U[:, c]) / (F[:, c] @ U[:, c]))) for c in range(2)]
    print(off)
    assert max(off["iterative"]) < 2e-8 and max(off["direct"]) < 2e-8


# ------------------------------------------------------------------------------------------------------ MF5
PEAK = """
import sys, time
import numpy as np
from toporlogy.fem.mesh import iterative
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel
n, way = int(sys.argv[1]), sys.argv[2]
def peak():                                          # of this process alone; getrusage starts with the one that called
    return next(int(v.split()[1]) for v in open("/proc/self/status") if v.startswith("VmHWM")) / 1e6
m = ElasticModel(box(2 * n, n, n, 2.0, 1.0, 1.0, "T10"), Elastic(1.0, 0.3)).fix("left").force("right", [0, 0, -1.0])
before, t = peak(), time.perf_counter()
if way == "cells":
    s = m.solve("iterative")
    assert s.info["matrix"] is False
    U, its = s.U, s.info["iterations"]
else:
    names, F = m.loads()
    red = m.reduce(names)
    K = m.stiffness()
    z, r = iterative.solve_with_multigrid(m.mesh, red.reduce_matrix(K), red.reduce_load(K, F), red.masters, m._following(red), m._rigid())
    U, its = red.expand(z), r.iterations
print(m.n, before, peak(), time.perf_counter() - t, its, repr(float(np.abs(U).max())))
"""


def peaks(n: int, way: str) -> list[float]:
    out = subprocess.run([sys.executable, "-c", PEAK, str(n), way], capture_output=True, text=True, timeout=1500, check=True,
                         env={"PYTHONPATH": str(SRC), "OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"})
    return [float(v) for v in out.stdout.split()]


def test_mf5_memory():
    if not sys.platform.startswith("linux"):
        pytest.skip("peak memory cannot be read on this platform")
    a, b = peaks(14, "cells"), peaks(14, "matrix")
    print("cells", a, "matrix", b)
    assert a[5] == pytest.approx(b[5], rel=1e-8) and a[4] <= b[4] + 1
    assert a[2] - a[1] < (b[2] - b[1]) / 3


@pytest.mark.slow
def test_mf5_half_a_million_unknowns():
    """Registered for a million; there the way with the matrix was killed for want of memory (8 GB) on the first run."""
    if not sys.platform.startswith("linux"):
        pytest.skip("peak memory cannot be read on this platform")
    a, b = peaks(22, "cells"), peaks(22, "matrix")
    print("cells", a, "matrix", b)
    assert a[0] > 500_000 and a[5] == pytest.approx(b[5], rel=1e-8) and a[4] <= b[4] + 1
    assert a[2] - a[1] < (b[2] - b[1]) / 3 and a[3] < 1.5 * b[3]


@pytest.mark.slow
def test_mf5_a_million_unknowns():
    if not sys.platform.startswith("linux"):
        pytest.skip("peak memory cannot be read on this platform")
    a = peaks(27, "cells")
    print("cells", a)
    assert a[0] > 950_000 and a[2] < 2.0 and a[4] <= 20


# ------------------------------------------------------------------------------------------------------ MF6
def test_mf6_who_goes_without_a_matrix(monkeypatch):
    mesh = box(4, 2, 2, 2.0, 1.0, 1.0, "T10")
    load = lambda m: m.fix("left").force("right", [0.0, 0.0, -1.0])                                       # noqa: E731
    cases = {"T10": (load(ElasticModel(mesh, STEEL)), False), "T4": (load(ElasticModel(box(4, 2, 2, 2.0, 1.0, 1.0, "T4"), STEEL)), True),
             "H8": (load(ElasticModel(box(4, 2, 2, 2.0, 1.0, 1.0, "H8"), STEEL)), True),
             "rubber": (load(ElasticModel(bubbled(mesh), Elastic(E=1.0, nu=0.499))), True),
             "T11, full": (load(ElasticModel(bubbled(mesh), Elastic(E=1.0, nu=0.3), dilatation="full")), False)}
    ring = ElasticModel(rectangle(6, 3, 1.0, 1.0, "T6", origin=(1.0, 0.0)), STEEL, plane="axisymmetric").fix("bottom", "y").pressure("left", 1.0)
    cases["ring"] = (ring, True)
    for name, (m, matrix) in cases.items():
        s = m.solve("iterative")
        d = m.solve("direct")
        assert s.info["matrix"] is matrix and (why_not(m.problem) is None) == (name not in ("rubber", "ring")), name
        assert np.abs(s.U - d.U).max() < 1e-7 * np.abs(d.U).max(), name
    m = cases["T10"][0]
    assert m.solve().info["method"] == "direct"                                                            # small: as before
    monkeypatch.setattr(model_module, "_ITERATE_3D", 100)
    assert m.solve().info["matrix"] is False
    monkeypatch.setattr(model_module, "solve_without_matrix", lambda *a, **k: (_ for _ in ()).throw(IterationError("too slow")))
    s = m.solve()
    assert s.info["method"] == "direct" and s.info["fallback"] == "too slow" and np.abs(s.U - m.solve("direct").U).max() < 1e-12
    with pytest.raises(IterationError):
        m.solve("iterative")
    with pytest.raises(ValueError, match="not for a body of revolution"):
        CellProducts(ring.problem)


def test_mf6_what_follows_a_solution():
    """Combinations, the error of a chosen result, buckling and more cases from a solution without a matrix."""
    m = ElasticModel(box(16, 2, 2, 8.0, 1.0, 1.0, "T10"), STEEL).fix("left").force("right", [-1.0, 0.0, 0.0], case="push")
    m.force("right", [0.0, 1.0, 0.0], case="bend")
    a, b = m.solve("iterative"), m.solve("direct")
    assert a.info["matrix"] is False
    for s, t in ((a, b), (a.combined({"both": {"push": 1.3, "bend": -2.0}}), b.combined({"both": {"push": 1.3, "bend": -2.0}}))):
        for case in t.names:
            f, g = s.reaction("left", case), t.reaction("left", case)
            assert np.allclose(f[0], g[0], atol=1e-7) and np.allclose(f[1], g[1], atol=1e-6)
            assert s.energy(case) == pytest.approx(t.energy(case), rel=1e-9)
            assert np.abs(s.stress(case) - t.stress(case)).max() < 1e-6 * np.abs(t.stress(case)).max()
    x, y = buckling(a, "push", 2), buckling(b, "push", 2)
    assert np.allclose(x.factors, y.factors, rtol=1e-6)
    goal = m.problem.traction(m.mesh.facet_sets["right"], [0.0, 1.0, 0.0])
    p, q = goal_error(a, goal, "bend"), goal_error(b, goal, "bend")
    print("goal", p[0], p[2], q[0], q[2], "factors", x.factors, y.factors)
    assert p[2] == pytest.approx(q[2], rel=1e-8) and p[0] == pytest.approx(q[0], rel=1e-5) and np.allclose(p[1], q[1], atol=1e-5 * abs(q[0]))


# ------------------------------------------------------------------------------------------------------ MF7
def test_mf7_a_large_problem_keeps_little(monkeypatch):
    """Above the number of cells whose points are kept, the points and the pattern wait until somebody asks; inverted cells
    are still refused at once."""
    from toporlogy.fem.mesh import problem as problem_module
    monkeypatch.setattr(problem_module, "MANY_CELLS", 40)
    m = perturb(box(4, 3, 3, 2.0, 1.0, 1.0, "T10"), 0.03, curved=0.01)
    p = ElasticProblem(m, isotropic_stiffness(1.0, 0.3))
    assert p._geom is None and "pattern" not in vars(p) and "cell_dofs" not in vars(p)
    CellProducts(p)(np.ones(p.ndof))
    assert p._geom is None and "pattern" not in vars(p)
    monkeypatch.setattr(problem_module, "MANY_CELLS", 10 ** 6)
    q = ElasticProblem(m, isotropic_stiffness(1.0, 0.3))
    assert q._geom is not None and (p.K != q.K).nnz == 0 and np.array_equal(p.geom.dNdx, q.geom.dNdx)
    assert np.array_equal(p.dofs_of(np.arange(m.n_cells)), q.cell_dofs) and np.array_equal(p.active, np.unique(q.cell_dofs))
    monkeypatch.setattr(problem_module, "MANY_CELLS", 40)
    X = m.points.copy()
    X[m.cells[100, 0]] += 3.0
    with pytest.raises(ValueError, match="inverted"):
        ElasticProblem(replace(m, points=X), isotropic_stiffness(1.0, 0.3))


# ------------------------------------------------------------------------------------------------------ MF8
def test_mf8_a_file(tmp_path):
    from test_analysis_file import run
    spec = {"part": {"type": "box", "size": [4, 1, 1], "cells": [8, 2, 2]}, "mesh": {"element": "T10"},
            "material": {"E": 1e5, "nu": 0.3, "yield": 1e3}, "supports": [{"type": "fixed", "where": "left"}],
            "loads": [{"type": "force", "where": "right", "force": [0, 0, -1]}], "limits": [{"displacement": "z", "upper": 1.0}]}
    a, b = (run(spec, solve={"method": w}) for w in ("iterative", "direct"))
    s, t = a.summary, b.summary
    json.dumps(s)
    print(s["solver"])
    assert s["solver"]["method"] == "iterative" and s["solver"]["matrix"] is False and "matrix" not in t["solver"]
    assert s["limits"][0]["value"] == pytest.approx(t["limits"][0]["value"], rel=1e-8) and s["solver"]["status"] == "converged"


def test_mf9_a_law_with_a_history_still_has_a_matrix():
    """Histories are not part of this slice: they solve as before."""
    from toporlogy.fem.mesh.part_history import Course, PartHistory
    law = MooneyRivlin(0.4, 0.1, 5.0)
    E, nu = 9 * law.kappa * law.mu0 / (3 * law.kappa + law.mu0), (3 * law.kappa - 2 * law.mu0) / (6 * law.kappa + 2 * law.mu0)
    m = ElasticModel(box(2, 1, 1, 2.0, 1.0, 1.0, "T10"), Elastic(E=E, nu=nu)).fix("left").fix("right", "x", 0.2, case="pull")
    s = PartHistory(m, law, large=True).run({"pull": Course([0, 1], [0, 1])}, 0.5, {"end": 1.0})
    assert s.reaction("left", "end")[0][0] < 0.0
