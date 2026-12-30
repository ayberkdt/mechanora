"""C02 of the foundation plan: one conformance check for every element (``docs/foundations/prereg/FD_C02_elements.md``).

* C02-1: every element of the catalogue has a case, or a written reason why not.
* C02-2: the twelve checks on all of them.
* C02-3: each check fails for the fault that it is meant for.
* C02-4: numberings of a cell that mean the same cell.
* C02-5: the seven cells of a mesh in another program (scikit-fem), through the benchmark.
* C02-6: refusals of the shell and of a wrong question.
"""
from __future__ import annotations

import dataclasses
import math
from pathlib import Path

import numpy as np
import pytest
from _element_cases import NAMES, WITHOUT, cases

from toporlogy.configuration.benchmarks import read_manifest
from toporlogy.configuration.catalog import ELEMENTS
from toporlogy.core.conformance import failed_checks
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.execution.benchmark_runs import run_benchmark
from toporlogy.fem.element_checks import ELEMENT_CHECKS, check_element, mesh_element, same_cell
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.shell import ShellMesh
from toporlogy.fem.structure import MatrixStructure

CASES = cases()
SLOW = {"mesh:T10 solid", "mesh:T10 heat", "mesh:T4 solid", "mesh:T4 heat", "mesh:T11 solid"}          # the last takes 6 GB without PARDISO
FOLDER = Path(__file__).resolve().parents[2] / "science" / "benchmarks"


def test_c02_1_every_element_has_a_case():
    names = set(CASES)
    missing = [e.id for e in ELEMENTS if f"grid {e.id}" not in names and e.id not in names
               and not any(n.startswith(f"{e.id} ") for n in names) and not any(e.id == w or (w.endswith("-") and e.id.startswith(w)) for w in WITHOUT)]
    assert not missing, f"no case for {missing} in tests/toporlogy/_element_cases.py"
    assert all(any(e.id == w or e.id.startswith(w) for e in ELEMENTS) for w in WITHOUT)
    assert {n.split()[0] for n in names if n.startswith("mesh:")} == {f"mesh:{n}" for n in NAMES}


@pytest.mark.parametrize("name", [pytest.param(n, marks=[pytest.mark.slow] if n in SLOW else []) for n in CASES])
def test_c02_2_all_elements(name):
    found = check_element(CASES[name]())
    print(name, {k: (f.value, f.note) for k, f in found.items()})
    assert set(found) == set(ELEMENT_CHECKS)
    assert not failed_checks(found), {k: (f.value, f.limit, f.note) for k, f in found.items() if f.ok is False}
    assert sum(f.ok is True for f in found.values()) >= 9, [k for k, f in found.items() if f.ok is None]


@pytest.mark.parametrize("name", sorted(SLOW))
def test_c02_2_solids_without_the_three_meshes(name):
    """The fast suite looks at everything of the large ones but the order."""
    found = check_element(dataclasses.replace(CASES[name](), errors=None))
    assert not failed_checks(found) and found["convergence"].ok is None


@pytest.mark.xfail(strict=True, reason="missed as registered: 4, 8 and 16 cells along a side are too few for the order of T3 on "
                   "this solution (l2 1.67 and 1.63, energy 0.84 and 0.82); with 16, 24, 32 it is there (FD_C02_elements.md)")
@pytest.mark.parametrize("physics", ["plane stress", "plane strain"])
def test_c02_2_t3_on_the_registered_meshes(physics):
    found = check_element(dataclasses.replace(mesh_element("T3", physics), sizes=(4, 8, 16)))
    assert not failed_checks(found)


@pytest.mark.xfail(strict=True, reason="missed as registered: a member has one shear strain, and the loads of its own inertia need one "
                   "that changes along it. The frequencies of beams with shear converge with the order two (FD_C03_frames.md)")
@pytest.mark.parametrize("name", ["beam tube", "beam rectangle", "beam in the plane"])
def test_c02_2_beams_with_shear_of_the_registered_order(name):
    assert not failed_checks(check_element(dataclasses.replace(CASES[name](), orders={"frequency": 4.0})))


def changed(case, **make):
    """The case with matrices or loads that are made wrong: ``K``, ``M``, ``F`` take (matrix, points, cells)."""
    def build(X, cells):
        s = case.build(X, cells)
        K, M = s.stiffness().toarray(), s.mass().toarray()
        names, F = s.loads()
        K = make["K"](K, X, cells) if "K" in make else K
        M = make["M"](M, X, cells) if "M" in make else M
        F = make["F"](F.copy(), X, cells) if "F" in make else F
        return MatrixStructure(s.unknowns(), K, M, dict(zip(names, F.T, strict=True)))
    return dataclasses.replace(case, build=build)


def cell_matrices(element, X, cells, D, degree=None, centre=False):
    """∫ Bᵀ D B by another rule, or with the Jacobian of the centre everywhere: the two classical mistakes."""
    ref = get(element)
    q = rule(ref.cell, kn.stiffness_degree(ref) if degree is None else degree)
    g = kn.geometry(ref, X[cells], q)
    if centre:
        J0 = kn.geometry(ref, X[cells], rule(ref.cell, 1)).J[:, :1]
        g = dataclasses.replace(g, dNdx=ref.grad(q.points)[None] @ np.linalg.inv(J0), dV=q.weights * np.linalg.det(J0))
    K = np.zeros((2 * len(X),) * 2)
    for c, k in zip(cells, kn.stiffness(g, D, 0.4), strict=True):
        n = (2 * c[:, None] + np.arange(2)).ravel()
        K[np.ix_(n, n)] += k
    return K


D2 = Elastic(2.0, 0.3).matrix(2, "stress")


def _one_entry(K, X, cells):
    K = K.copy()
    K[0, 1] *= 1 + 1e-9
    return K


def _pinned(K, X, cells):
    return K + 1e-9 * K.max() * np.eye(len(K))


def _first_node(K, X, cells):
    """A little stiffness between the first two nodes of every cell only."""
    K = K.copy()
    for c in cells:
        d = X[c[1]] - X[c[0]]
        v = np.zeros(len(K))
        v[2 * c[0]:2 * c[0] + 2], v[2 * c[1]:2 * c[1] + 2] = -d, d
        K += 1e-6 * np.outer(v, v)
    return K


def _more_together(K, X, cells):
    return K * (1 + 1e-9 * (len(cells) - 1))


def _woven(K, X, cells):
    """Stiffer along the axis x of the room, wherever the patch is turned."""
    return cell_matrices("Q4", X, cells, D2 * np.array([[1 + 1e-6, 1, 1], [1, 1, 1], [1, 1, 1]]))


def _heaped(M, X, cells):
    return np.diag(M.sum(axis=1))


def _to_the_corners(F, X, cells):
    """The weight of a T6 at its corners instead of at the middles of its edges."""
    F = F.copy()
    total = F.reshape(-1, 2, F.shape[1]).sum(axis=0)
    corners = np.unique(cells[:, :3])
    G = np.zeros_like(F.reshape(-1, 2, F.shape[1]))
    G[corners] = total / len(corners)
    return G.reshape(F.shape)


FAULTS = {
    "symmetric": lambda: changed(mesh_element("Q4", "plane stress"), K=_one_entry),
    "motions": lambda: changed(mesh_element("Q4", "plane stress"), K=_pinned),
    "no other motion": lambda: changed(mesh_element("Q4", "plane stress"), K=lambda K, X, c: cell_matrices("Q4", X, c, D2, 1)),
    "exact states": lambda: changed(mesh_element("Q4", "plane stress"), K=lambda K, X, c: cell_matrices("Q4", X, c, D2, None, True)),
    "energy": lambda: changed(mesh_element("Q4", "plane stress"), K=lambda K, X, c: 1.00001 * K),
    "mass": lambda: changed(mesh_element("Q4", "plane stress"), M=_heaped),
    "loads": lambda: changed(mesh_element("T6", "plane stress"), F=_to_the_corners),
    "assembled": lambda: changed(mesh_element("Q4", "plane stress"), K=_more_together),
    "numbering": lambda: changed(mesh_element("Q4", "plane stress"), K=_first_node),
    "turned": lambda: changed(mesh_element("Q4", "plane stress"), K=_woven),
    "refused": lambda: dataclasses.replace(mesh_element("Q4", "plane stress"), broken={"a good one": (lambda: None, kn.InvertedElementError)}),
    "convergence": lambda: dataclasses.replace(mesh_element("Q4", "plane stress"), errors=lambda n: {"l2": 0.3 / n ** 2 + 0.01, "energy": 1 / n}),
}


@pytest.mark.parametrize("check", list(ELEMENT_CHECKS))
def test_c02_3_each_check_can_fail(check):
    case = FAULTS[check]()
    found = check_element(case)
    print(check, {k: (f.value, f.note) for k, f in found.items() if f.ok is False})
    assert found[check].ok is False, (check, found[check])


def test_c02_3_what_is_not_claimed_does_not_pass():
    case = dataclasses.replace(mesh_element("T3", "plane stress"), body=None, loads={}, broken={}, errors=None, skip={"turned": "not asked"})
    found = check_element(case)
    assert {k for k, f in found.items() if f.ok is None} == {"mass", "loads", "refused", "convergence", "turned"}
    assert found["turned"].note == "not asked"
    with pytest.raises(ValueError, match="unknown check"):
        dataclasses.replace(case, skip={"weight": "no such check"})
    broken = check_element(dataclasses.replace(case, states=(dataclasses.replace(case.states[0], values=lambda X: X[:, :1]),)))
    assert broken["exact states"].ok is False and "Error" in broken["exact states"].note


@pytest.mark.parametrize("name", NAMES)
def test_c02_4_numberings(name):
    """The turns of a triangle, a square, a tetrahedron and a cube: 3, 4, 12, 24; each is an order of all nodes, and the volume
    of a cell with that order stays."""
    ref = get(name)
    ways = same_cell(ref)
    assert len(ways) == len(set(ways)) == {"tri": 3, "quad": 4, "tet": 12, "hex": 24}[ref.cell]
    rng = np.random.default_rng(0)
    X = ref.nodes @ (np.eye(ref.dim) + 0.1 * rng.normal(size=(ref.dim, ref.dim))).T
    for w in ways:
        assert sorted(w) == list(range(ref.n_nodes))
        g = kn.geometry(ref, X[None, list(w)], rule(ref.cell, 2))
        assert g.dV.sum() == pytest.approx(kn.geometry(ref, X[None], rule(ref.cell, 2)).dV.sum(), rel=1e-13)


@pytest.mark.parametrize("name", ["C02-patch", pytest.param("C02-orders", marks=pytest.mark.slow), "C02-other-code"])
def test_c02_5_benchmarks(name):
    if name == "C02-other-code":
        pytest.importorskip("skfem")
    m = read_manifest(FOLDER / f"{name}.yaml")
    r = run_benchmark(m)
    print(name, r["verdict"], r["message"], [(j["name"], j["difference"]) for j in r["judged"]])
    assert r["verdict"] == "PASS", (r["message"], [j for j in r["judged"] if not j["passed"]])


def test_c02_6_refusals():
    section = LaminateSection.isotropic(2.0, 0.3, 0.1)
    X = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
    LaminatedShell(ShellMesh(X, np.arange(4)[None]), section)
    folded = X.copy()
    folded[2] = [0.1, 0.1, 0]                                                       # the corner behind the diagonal
    for bad in (folded, X * [1, 0, 1]):
        with pytest.raises(ValueError):
            LaminatedShell(ShellMesh(bad, np.arange(4)[None]), section)
    with pytest.raises(ValueError, match="fits 3 dimensions"):
        mesh_element("H8", "plane stress")
    with pytest.raises(ValueError, match="fits 2 dimensions"):
        mesh_element("Q4", "solid")
    m = Mesh(X[:, :2], np.arange(4)[None], "Q4")
    assert ElasticModel(m, Elastic()).stiffness().shape == (8, 8) and math.isclose(ElasticModel(m, Elastic(rho=2.0)).mass().sum(), 4.0)
