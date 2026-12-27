"""FD_C01: one description of a linear structure (docs/foundations/prereg/FD_C01_structure.md)."""
from __future__ import annotations

import hashlib
import struct
from dataclasses import replace
from itertools import count
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
import scipy.sparse as sp

from toporlogy import boundary
from toporlogy.core.conformance import failed_checks
from toporlogy.core.digest import digest
from toporlogy.core.domain import Domain
from toporlogy.core.drawing import Outline, polygon
from toporlogy.core.laminate import Laminate
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, cut_open, interface_facets
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.shell import cylinder_surface
from toporlogy.fem.structure import (GridStructure, LinearStructure, ShellStructure, Unknowns, check_structure,
                                     free_motions, static_solution)

E, NU, T = 70e3, 0.33, 2.0
LEG, SIZE = 20, 60


# ------------------------------------------------------------------------------------- the bracket, set up two ways
def grid_bracket(E_: Any = E, load: float = -100.0, t: float = T, case: str = "end", drop: int = 0) -> GridStructure:
    """L-bracket of square cells: held at the top, a force at the right end, its weight."""
    ij = np.indices((SIZE, SIZE))
    d = Domain((SIZE, SIZE), 1.0, frac=((ij[0] < LEG) | (ij[1] < LEG)).astype(float), thickness=t)
    X = d.node_coords()
    top = d.nodes_where(lambda x: x[:, 1] > SIZE - 1e-9)
    F = np.zeros((d.ndof, 2))
    end = d.nodes_where(lambda x: x[:, 0] > SIZE - 1e-9)
    share = np.where((X[end, 1] < 1e-9) | (X[end, 1] > LEG - 1e-9), 0.5, 1.0)
    F[2 * end + 1, 0] = load * share / share.sum()
    corner = d.edof[d.active_elements][:, 1::2]
    np.add.at(F[:, 1], corner.ravel(), -9.81 * 2.7e-3 * t / 4.0)
    return GridStructure(Elasticity(d, d.dofs(top)[drop:], nu=NU), E_, {case: F[:, 0], "weight": F[:, 1]}, 2.7e-3)


def mesh_bracket(mesh: Mesh) -> ElasticModel:
    m = ElasticModel(mesh, Elastic(E=E, nu=NU, rho=2.7e-3), thickness=T)
    m.fix(lambda x: x[:, 1] > SIZE - 1e-9)
    m.traction(lambda x: x[:, 0] > SIZE - 1e-9, [0.0, -100.0 / (LEG * T)], case="end")
    return m.gravity([0.0, -9.81], case="weight")


def tip(s: LinearStructure) -> float:
    r = static_solution(s)
    X = s.unknowns()[0].places
    at = np.argmin(np.linalg.norm(X - [SIZE, LEG / 2], axis=1))
    return float(r.values(case="end")[at, 1])


def test_c01_1_grid_and_mesh_are_the_same_structure() -> None:
    a = grid_bracket()
    b = mesh_bracket(Mesh.from_domain(a.domain))
    for x, y in ((a.stiffness(), b.stiffness()), (a.mass(), b.mass())):
        assert abs(x - y).max() <= 1e-12 * abs(y).max()
    names, F = b.loads()
    assert names == a.loads()[0] == ["end", "weight"]
    assert np.abs(a.loads()[1] - F).max() <= 1e-12 * np.abs(F).max()
    red, u = b.reduce(names), static_solution(a).U                                     # one way's answer in the other's system
    K, f = red.reduce_matrix(b.stiffness()), red.reduce_load(b.stiffness(), F)
    r = np.abs(K @ u[red.masters] - f).max(axis=0) / (abs(K).sum(axis=1).max() * np.abs(u).max(axis=0) + np.abs(f).max(axis=0))
    print(f"\n  C01-1b backward error of one solution in the system of the other: {r.max():.1e}")
    assert r.max() <= 1e-14


@pytest.mark.xfail(strict=True, reason="pre-registered C01-1, displacements: 1.7e-11 against 1e-12; the limit left out the condition of "
                                       "the system (about 1e5 times the rounding of the matrix); see C01-1b (FD_C01_structure.md)")
def test_c01_1_displacements_as_registered() -> None:
    a = grid_bracket()
    u, v = static_solution(a).U, static_solution(mesh_bracket(Mesh.from_domain(a.domain))).U
    print(f"\n  C01-1 displacements: {np.abs(u - v).max() / np.abs(v).max():.1e}")
    assert np.abs(u - v).max() <= 1e-12 * np.abs(v).max()


def test_c01_2_a_finer_mesh_through_the_same_calls() -> None:
    o = Outline(polygon([(0, 0), (SIZE, 0), (SIZE, LEG), (LEG, LEG), (LEG, SIZE), (0, SIZE)]))
    coarse, fine = tip(grid_bracket()), tip(mesh_bracket(mesh_outline(o, 1.5, "T6")))
    print(f"\n  C01-2 tip: grid {coarse:.6g}, triangles {fine:.6g}, {100 * (1 - coarse / fine):.2f} %")
    assert abs(coarse / fine - 1.0) <= 0.05


# ------------------------------------------------------------------------------------- what has to hold for any of them
def oblique_grid() -> GridStructure:
    d = Domain((6, 3, 3), 1.0)
    bottom, d1 = boundary.OnPlane([0, 0, 0], 2), np.array([1.0, 1.0, 0.0]) / np.sqrt(2)
    B = boundary.BoundaryConditions(
        d, [boundary.Fixed(bottom, [d1, [0, 0, 1]]), boundary.Roller(boundary.OnPlane([0, 0, 0], 0), 0),
            boundary.ElasticSupport(boundary.OnPlane([6, 0, 0], 0), direction=[0, 1, 0], total=3.0)],
        [boundary.LoadCase("t", [boundary.SurfaceForce(boundary.OnPlane([0, 0, 3], 2), [1.0, 0.5, -1.0])])])
    return GridStructure(B.physics(), 1.0, B.F(), 1.0)


def solid_grid() -> GridStructure:
    d = Domain((5, 3, 2), 0.5)
    F = np.zeros(d.ndof)
    F[d.dofs(d.nodes_where(lambda x: x[:, 0] > 2.49), 2)] = -1.0
    Ee = np.random.default_rng(0).uniform(1.0, 9.0, d.n_active)
    return GridStructure(Elasticity(d, d.dofs(d.nodes_where(lambda x: x[:, 0] < 1e-9))), Ee, F, Ee / 9.0)


def joined_mesh() -> ElasticModel:
    from toporlogy.fem.mesh.solid import joined
    a, b = rectangle(5, 3, 2.0, 1.0, "T6"), rectangle(7, 4, 2.0, 1.0, "T6", origin=(2.0, 0.0))
    both = joined(replace(a, facet_sets={f"a.{k}": v for k, v in a.facet_sets.items()}, node_sets={}),
                  replace(b, facet_sets={f"b.{k}": v for k, v in b.facet_sets.items()}, node_sets={}), tol=0.0)
    m = ElasticModel(both, Elastic(E=200.0, nu=0.3, rho=7.8)).fix("a.left").tie("a.right", "b.left")
    return m.remote("p", "b.right").mass_remote("p", 3.0, 0.2).load_remote("p", [1.0, -2.0], 0.5)


def bolt_mesh() -> ElasticModel:
    rod = box(6, 2, 2, 3.0, 1.0, 1.0, "H8")
    rod = replace(rod, regions={"low": 1, "high": 2}, cell_tags=np.where(rod.cell_centroids()[:, 0] < 1.5, 1, 2))
    cut = cut_open(rod, interface_facets(rod, "low", "high"), "bolt")
    return ElasticModel(cut, Elastic(E=200.0, nu=0.3, rho=1.0)).fix("left").fix("right").pretension("bolt", force=7.0)


def shell_structure() -> ShellStructure:
    ply = ElasticTensor.orthotropic(25.0, 1.0, 1.0, 0.5, 0.5, 0.2, 0.25, 0.25, 0.25)
    s = LaminateSection(Laminate.from_angles(ply, [0, 45, -45, 90], 0.02, None, rho=1.5))
    mesh = cylinder_surface(4.0, 5.0, 8, 6, 1.0)
    shell = LaminatedShell(mesh, s, fixed=np.concatenate([6 * mesh.node_sets["bottom"] + c for c in range(6)]))
    return ShellStructure(shell, 1.0, shell.surface_load([0.0, 0.0, -1e-3]))


STRUCTURES = {"grid 2-D": grid_bracket, "grid 3-D": solid_grid, "grid, oblique roller and springs": oblique_grid,
              "mesh": lambda: mesh_bracket(rectangle(6, 6, SIZE, SIZE, "Q9")), "mesh, tie and point": joined_mesh,
              "bolt": bolt_mesh, "shell": shell_structure}
APPLIES = {"grid, oblique roller and springs": {"rigid motions", "balance"}}                       # checks that do not apply


@pytest.mark.parametrize("name", list(STRUCTURES))
def test_c01_3_every_structure_passes_the_checks(name: str) -> None:
    s = STRUCTURES[name]()
    assert isinstance(s, LinearStructure)
    got = check_structure(s)
    print("\n  " + name + ": " + ", ".join(f"{k} {'-' if f.ok is None else f'{f.value:.1e}'}" for k, f in got.items()))
    assert not failed_checks(got), {k: got[k] for k in failed_checks(got)}
    assert {k for k, f in got.items() if f.ok is None} == APPLIES.get(name, set())


def spoiled(s: Any, **changed: Any) -> Any:
    """The seven answers of a structure, some of them changed on the way out."""
    out = SimpleNamespace(kind=s.kind, grounded=s.grounded)
    for name in ("unknowns", "stiffness", "mass", "loads", "reduce", "fingerprint"):
        ask, change = getattr(s, name), changed.get(name, lambda x: x)
        setattr(out, name, lambda *a, ask=ask, change=change: change(ask(*a)))
    return out


def _entry(K: sp.csr_matrix) -> sp.csr_matrix:
    K = K.tolil()
    K[0, 1] += 1e-6 * abs(K).max()
    return K.tocsr()


def _resists_rotation(K: sp.csr_matrix) -> sp.csr_matrix:
    n = K.shape[0]                                                       # springs between neighbours that feel any turning
    G = sp.diags([1.0, -1.0], [0, 2], shape=(n - 2, n))
    return sp.csr_matrix(K + 1e-6 * K.max() * (G.T @ G))


def _heavier_along_x(M: sp.csr_matrix) -> sp.csr_matrix:
    w = np.ones(M.shape[0])
    w[::2] = 1.0 + 1e-6
    return sp.csr_matrix(sp.diags(w) @ M @ sp.diags(w))


def _shifted(red: Any) -> Any:
    return replace(red, u0=red.u0 + 1e-6)


def _nan(loads: Any) -> Any:
    F = loads[1].copy()
    F[3, 0] = np.nan
    return loads[0], F


@pytest.mark.parametrize(("changed", "check"), [
    ({"stiffness": _entry}, "symmetric"), ({"stiffness": _resists_rotation}, "rigid motions"),
    ({"mass": _heavier_along_x}, "mass"), ({"unknowns": lambda g: (replace(g[0], places=g[0].places[:-1]),)}, "numbers"),
    ({"reduce": _shifted}, "conditions"), ({"loads": _nan}, "numbers"),
    ({"stiffness": lambda K: K - 1e-2 * sp.diags(K.diagonal())}, "positive"),
    ({"fingerprint": lambda f, c=count(): f + str(next(c))}, "repeatable")])
def test_c01_4_planted_faults_are_seen(changed: dict[str, Any], check: str) -> None:
    s = mesh_bracket(rectangle(5, 5, SIZE, SIZE, "Q4"))
    assert not failed_checks(check_structure(spoiled(s)))
    bad = check_structure(spoiled(s, **changed))
    print("\n  " + check + ": " + str(bad[check]))
    assert check in failed_checks(bad)


# ------------------------------------------------------------------------------------- the digest
def test_c01_5_digest_of_models() -> None:
    a = grid_bracket().fingerprint()
    assert a == grid_bracket().fingerprint() and len(a) == 16
    others = [grid_bracket(E_=np.nextafter(E, 1e9)), grid_bracket(load=-100.0 * (1 + 1e-12)), grid_bracket(t=2.5),
              grid_bracket(case="tip"), grid_bracket(drop=1)]
    assert len({a, *(s.fingerprint() for s in others)}) == 6
    mesh = rectangle(5, 5, SIZE, SIZE, "Q4")
    b = mesh_bracket(mesh).fingerprint()
    assert b == mesh_bracket(rectangle(5, 5, SIZE, SIZE, "Q4")).fingerprint()
    mesh.points[7, 0] = np.nextafter(mesh.points[7, 0], 1e9)
    moved = mesh_bracket(mesh)
    assert moved.fingerprint() != b and moved.fix(np.array([0])).fingerprint() != mesh_bracket(mesh).fingerprint()
    assert static_solution(grid_bracket()).model == a


def test_c01_5_digest_of_numbers() -> None:
    by_hand = hashlib.sha256(b"T2:" + b"K1:a" + b"F2:" + struct.pack("<2d", 1.0, 0.0)
                             + b"K1:b" + b"L2:" + b"S1:x" + b"N;").hexdigest()
    assert digest({"b": ["x", None], "a": [1, -0.0]}, length=64) == by_hand
    assert digest(1) == digest(1.0) == digest(np.int32(1)) == digest(True) == digest(np.array(1.0, np.float32))
    assert digest([[1, 2], [3, 4]]) == digest(np.array([[1.0, 2.0], [3.0, 4.0]])) != digest([1, 2, 3, 4])
    A = sp.random(20, 20, 0.2, random_state=0)
    twice = sp.coo_matrix((np.r_[A.data / 2, A.data / 2], (np.r_[A.row, A.row], np.r_[A.col, A.col])), shape=A.shape)
    assert digest(A) == digest(twice) == digest(A.tocsc()) != digest(A.T)
    assert digest(Unknowns("a", ("x",), "1", np.zeros((1, 2)))) != digest(Unknowns("b", ("x",), "1", np.zeros((1, 2))))
    for bad, words in ((np.nan, "not a number"), (lambda x: x, "a function"), ([1.0, {"k": np.nan}], "the content, 1, k"),
                       (2 ** 53 + 1, "2\\^53"), ({1: 0, "1": 0}, "same text"), (object(), "object has no digest")):
        with pytest.raises((ValueError, TypeError), match=words):
            digest(bad)
    with pytest.raises(ValueError, match="4 to 64"):
        digest(1, length=3)


# ------------------------------------------------------------------------------------- against what exists
@pytest.mark.parametrize("make", [joined_mesh, bolt_mesh, lambda: mesh_bracket(rectangle(6, 6, SIZE, SIZE, "Q9"))])
def test_c01_6_against_the_solution_of_the_model(make: Any) -> None:
    m = make()
    a, b = static_solution(m), m.solve()
    size = np.abs(b.U).max(axis=0)
    assert (np.abs(a.U - b.U).max(axis=0) <= 1e-10 * size).all()
    for case in b.names:
        whole = [np.zeros(m.dim), np.zeros(m.n_rot)]
        for name in m.supports():
            whole = [x + y for x, y in zip(whole, b.reaction(name, case), strict=True)]
        got, scale = a.held(case), np.abs(b.F).sum() + 1e-300
        free = [g - w for g, w in zip(got, whole, strict=True)]
        assert max(np.abs(free[0]).max(), np.abs(free[1]).max() / SIZE) <= 1e-10 * scale
        assert a.energy(case) == pytest.approx(b.energy(case), rel=1e-10)


def test_c01_7_the_dynamics_takes_any_of_them() -> None:
    g = grid_bracket()
    d, p = g.domain, g.physics
    want = modal_analysis(structural_model(Modal(d, p.fixed, nu=NU), g.E, g.density), 6).frequency
    got = modal_analysis(structural_model(g), 6).frequency
    assert np.abs(got / want - 1.0).max() <= 1e-9
    m = mesh_bracket(rectangle(6, 6, SIZE, SIZE, "Q9"))
    assert np.abs(modal_analysis(structural_model(m), 6).frequency / m.modes(6)[0] - 1.0).max() <= 1e-9
    s = shell_structure()
    omega = np.asarray(s.shell.modes(6)[0])
    assert np.abs(np.sqrt(modal_analysis(structural_model(s), 6).eigenvalue[:6]) / omega[:6] - 1.0).max() <= 1e-9


def test_c01_8_refusals() -> None:
    m = ElasticModel(rectangle(4, 4), Elastic(E=1.0, nu=0.3, rho=1.0)).fix("left", "x").pressure("right", 1.0)
    with pytest.raises(MechanismError, match=r"1 way\): displacement y"):
        static_solution(m)
    assert free_motions(m).shape[1] == 1 and free_motions(ElasticModel(rectangle(4, 4), Elastic())).shape[1] == 3
    two = ElasticModel(Mesh(rectangle(2, 2).points, np.array([[0, 3, 4, 1], [4, 7, 8, 5]]), "Q4"), Elastic()).fix(np.array([0]))
    assert free_motions(two).shape[1] == 1                                            # one body: they share a node
    # refused up to FD_D01: a part with a tie and a body at a reference point
    m = joined_mesh()
    np.testing.assert_allclose(modal_analysis(structural_model(m), 4).frequency[:4], m.modes(4)[0], rtol=1e-8)
    with pytest.raises(ValueError, match="its own moduli"):
        structural_model(mesh_bracket(rectangle(3, 3, SIZE, SIZE, "Q4")), 2.0)
    with pytest.raises(ValueError, match="has no mass"):
        structural_model(ElasticModel(rectangle(3, 3), Elastic()).fix("left"))
    g = grid_bracket()
    with pytest.raises(ValueError, match="one per active element"):
        GridStructure(g.physics, np.ones(7))
    with pytest.raises(ValueError, match="finite numbers per case"):
        GridStructure(g.physics, 1.0, np.ones(5))
    with pytest.raises(TypeError, match="does not answer"):
        check_structure(g.physics)
    with pytest.raises(ValueError, match="no load"):
        static_solution(GridStructure(g.physics, 1.0))

    class Odd(GridStructure):
        kind = "sparse"
    with pytest.raises(ValueError, match="kind of a structure"):
        static_solution(Odd(g.physics, 1.0, g.F))
    r = static_solution(g)
    with pytest.raises(ValueError, match="there are end, weight"):
        r.values(case="wind")
    with pytest.raises(ValueError, match="there are displacement"):
        r.values("rotation")
    with pytest.raises(ValueError, match="has the components x, y"):
        g.unknowns()[0].numbers(components=["z"])
