"""Buckling of parts that are solid here and thin there, and panels between stiff plates
(docs/foundations/prereg/GP_G17d_mixed_buckling.md)."""
from __future__ import annotations

from math import pi
from typing import Any

import numpy as np
import pytest
import scipy.sparse as sp
from _cad_samples import box, cad_test, fuse

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.shell import flat_rectangle
from toporlogy.fem.shell_nonlinear import NonlinearShell, imperfect

E = 70e3
X = (1.0, 0.0, 0.0)


def side(p: Any, axis: int, low: bool) -> int:
    at = [f.centre[axis] for f in p.faces]
    return int(np.argmin(at) if low else np.argmax(at))


@cad_test
@pytest.mark.gmsh
def test_strap_of_three_pieces_as_a_column() -> None:
    """MB1"""
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.pieces import cut_into_pieces
    from toporlogy.fem.mesh.stability import buckling
    from toporlogy.workflow.meshing import mesh_part
    from toporlogy.workflow.mixed import MixedPart
    p = cad_part(box(occ(), 130, 10, 2), "strap")
    m = Elastic(E, 0.0, rho=2.7e-9)
    q = MixedPart(cut_into_pieces(p, [((25, 0, 0), X), ((105, 0, 0), X)]), m, ("solid", "shell", "solid"), (2.5, 4.0, 2.5))
    q.fix(side(p, 0, True)).push(side(p, 0, False), (-1.0, 0, 0))
    got, shapes = q.buckling(3)
    euler = pi ** 2 * E * (10 * 2 ** 3 / 12) / (4 * 130.0 ** 2)
    pm = mesh_part(p, 2.5)
    s = ElasticModel(pm.mesh, m).fix(pm.facets(side(p, 0, True))).force(pm.facets(side(p, 0, False)), (-1.0, 0, 0)).solve()
    one = buckling(s, n=2).factors
    print("hybrid", got, "Euler", euler, "one solid", one)
    assert got[0] == pytest.approx(euler, rel=0.01) and got[1] == pytest.approx(9 * euler, rel=0.01)
    assert got[0] == pytest.approx(one[0], rel=0.01) and shapes.shape == (q.unknowns, len(got))


@cad_test
@pytest.mark.gmsh
def test_plate_between_bars_against_another_program() -> None:
    """MB2, MB3"""
    pytest.importorskip("ngsolve", reason="ngsolve is not installed")
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.pieces import cut_into_pieces
    from toporlogy.execution.second_opinion import SecondOpinion
    from toporlogy.workflow.mixed import MixedPart
    K = occ()
    p = cad_part(fuse(K, box(K, 12, 80, 14, (-12, 0, -6.25)), box(K, 120, 80, 1.5), box(K, 12, 80, 14, (120, 0, -6.25))), "plate")
    m = Elastic(E, 0.33, rho=2.7e-9)
    a, b = side(p, 0, True), side(p, 0, False)
    cut = cut_into_pieces(p, [((3, 0, 0), X), ((117, 0, 0), X)])
    q = MixedPart(cut, m, ("solid", "shell", "solid"), (3.0, 4.0, 3.0))
    q.fix(a).push(b, (-1000.0, 0, 0))
    o = SecondOpinion(p, {"foot": [a], "top": [b]}, m, 5.0).solve(("foot",), {"press": (("top", (-1000.0, 0, 0)),)})
    got, there = q.buckling(1)[0][0], o.buckling("press")
    print("hybrid", got, "Netgen and NGSolve", there)
    assert got == pytest.approx(there, rel=0.03)
    beam = MixedPart(cut, m, ("solid", "beam", "solid"), (4.0, 30.0, 4.0))
    beam.fix(a).push(b, (-1.0, 0, 0))
    with pytest.raises(ValueError, match="beam"):
        beam.buckling()


def panel(n: int = 12, bend: float = 0.0) -> tuple[LaminatedShell, np.ndarray, sp.csr_matrix]:
    """Square plate, simply supported sides, pressed between two plates that stay straight: shell, load, motions."""
    a, t = 100.0, 1.0
    mesh = flat_rectangle(a, a, n, n)
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    if bend:
        w = np.zeros((mesh.nn, 6))
        w[:, 2] = np.sin(pi * x / a) * np.sin(pi * y / a)
        mesh = imperfect(mesh, w.ravel(), bend)
    left, right = (np.flatnonzero(np.abs(x - v) < 1e-9) for v in (0.0, a))
    rim = np.flatnonzero((np.abs(x * (a - x)) < 1e-9) | (np.abs(y * (a - y)) < 1e-9))
    mid = np.flatnonzero(np.abs(y - a / 2) < 1e-9)
    held = np.concatenate([6 * rim + 2, 6 * left, 6 * mid + 1])
    sh = LaminatedShell(mesh, LaminateSection.isotropic(E, 0.3, t), held)
    f = np.zeros(sh.ndof)
    f[6 * right[len(right) // 2]] = -1.0
    first = np.setdiff1d(np.arange(sh.ndof), held)
    lead = 6 * right[0]
    column = np.full(sh.ndof, -1)
    keep = np.setdiff1d(first, 6 * right[1:])
    column[keep] = np.arange(len(keep))
    column[6 * right] = column[lead]
    on = np.flatnonzero(column >= 0)
    return sh, f, sp.csr_matrix((np.ones(len(on)), (on, column[on])), shape=(sh.ndof, len(keep)))


def test_motions_that_pick_the_free_unknowns() -> None:
    """MB4, MB6"""
    sh, f, T = panel(6, 0.05)
    n = len(sh.free)
    pick = sp.csr_matrix((np.ones(n), (sh.free, np.arange(n))), shape=(sh.ndof, n))
    f = np.where(np.arange(sh.ndof) % 6 == 0, f, 0.0)
    one, two = (NonlinearShell(sh, f, motions=q).load_steps([200.0, 900.0, 1500.0]) for q in (None, pick))
    for a, b in zip(one, two, strict=True):
        np.testing.assert_allclose(a.u, b.u, atol=1e-9 * np.abs(a.u).max())
    again = NonlinearShell(sh, f, motions=pick).load_steps([1500.0], start=two[1])[0]
    np.testing.assert_allclose(again.u, two[2].u, atol=1e-9 * np.abs(again.u).max())
    bad = pick.tolil()
    bad[sh.fixed[0], 0] = 1.0
    with pytest.raises(ValueError, match="motions"):
        NonlinearShell(sh, f, motions=bad)
    with pytest.raises(ValueError, match="motions"):
        NonlinearShell(sh, f, motions=pick[:-6])
    with pytest.raises(ValueError, match="no unknown"):
        NonlinearShell(sh, f, motions=T).along(int(sh.fixed[0]), [0.1])


def test_plate_between_plates_that_stay_straight() -> None:
    """MB5"""
    flat, f, T = panel(12)
    K = sp.csr_matrix(T.T @ flat.assemble(flat.KE) @ T)
    fact = Factorization(sp.csr_matrix(0.5 * (K + K.T)), "spd")
    u = T @ fact.solve(T.T @ f)
    G = sp.csr_matrix(T.T @ flat.geometric_matrix(flat.resultants(u, at="gauss")[..., :3]) @ T)
    mu = largest_inverse_factors(K, G, lambda b: fact.solve(b).reshape(-1), 1)[0]
    linear = 1.0 / mu[0]
    closed = 4 * pi ** 2 * E * 1.0 / (12 * 0.91 * 100.0 ** 2) * 100.0
    assert linear == pytest.approx(closed, rel=0.02)
    bent, f, T = panel(12, 1e-3)
    nl = NonlinearShell(bent, f, motions=T)
    lead = int(np.flatnonzero(f)[0])
    short = -np.linspace(0.05, 2.0, 40) * linear * abs(u[lead])
    P = nl.along(lead, short)
    F = np.array([p.factor for p in P[-len(short):]])                                                   # the start is in the path
    slope = np.diff(np.r_[0.0, F]) / np.diff(np.r_[0.0, -short])
    k = int(np.argmax(slope < 0.75 * slope[0]))                                                    # between the two stiffnesses
    print("linear", linear, "closed", closed, "slope falls between", F[k - 1], F[k], slope[[0, -1]] / slope[0])
    before, after = np.polyfit(-short[:k - 1], F[:k - 1], 1), np.polyfit(-short[k + 1:k + 5], F[k + 1:k + 5], 1)
    knee = (after[1] - before[1]) / (before[0] - after[0])
    assert np.polyval(before, knee) == pytest.approx(linear, rel=0.02)
    print("stiffness left after buckling", after[0] / before[0])
    assert after[0] / before[0] == pytest.approx(0.408, abs=0.02)             # sides that may wave in their plane; 0.5 if straight
    lin = nl.linearize(nl._own(P[-1]), P[-1].factor)
    assert np.abs(lin.residual).max() < 1e-8 * abs(P[-1].factor)
