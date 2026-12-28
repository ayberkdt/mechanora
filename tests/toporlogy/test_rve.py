"""RV — effective properties of cells (preregistration: docs/foundations/prereg/FD_M08_effective_cells.md)."""
from dataclasses import replace

import numpy as np
import pytest

from toporlogy.core.error_budget import mesh_study
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.constraints import LinearConstraints, periodic_lattice, solve_constrained
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.nested import halved
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.fem.rve import MaterialCell, CellPhase, effective, nearest_isotropic, random_discs, size_sweep, two_phase_bounds

SOFT, STIFF, MID = CellPhase(1.0, 0.35, 6e-5, 0.3), CellPhase(200.0, 0.2, 1e-5, 40.0), CellPhase(12.0, 0.05, 2e-5, 5.0)
HOW = [("mesh", "periodic"), ("fft", "periodic"), ("mesh", "kubc"), ("mesh", "subc")]


def three(shape, seed=0):
    return MaterialCell.voxels(np.random.default_rng(seed).integers(0, 3, shape), (SOFT, STIFF, MID))


def checked(e):
    assert e.energy < 1e-6 and e.symmetry < 1e-6 and e.ordered and np.linalg.eigvalsh(e.C)[0] > 0.0
    return e


@pytest.mark.parametrize("shape", [(4, 3), (3, 2, 2)])
@pytest.mark.parametrize(("way", "bc"), HOW)
def test_rv1_a_uniform_cell(way, bc, shape):
    c = MaterialCell.voxels(np.zeros(shape, int), (MID,))
    e, d = checked(effective(c, way, bc)), len(shape)
    np.testing.assert_allclose(e.C, MID.matrix(d), atol=1e-9 * 12.0)
    np.testing.assert_allclose(e.alpha, MID.expansion(d), atol=1e-9 * 2e-5)
    assert e.k is None or np.abs(e.k - 5.0 * np.eye(d)).max() < 1e-8
    assert (e.k is None) == (bc != "periodic")


def laminate(phases, f):
    """Layers across z: equal in-plane strains, equal stresses across (Voigt xx, yy, zz, yz, xz, xy)."""
    n, m = [2, 3, 4], [0, 1, 5]                                                     # across; along
    D, a = [p.matrix(3) for p in phases], [p.expansion(3) for p in phases]
    An = [np.linalg.inv(d[np.ix_(n, n)]) for d in D]
    S = sum(w * x for w, x in zip(f, An, strict=True))
    L = sum(w * x @ d[np.ix_(n, m)] for w, x, d in zip(f, An, D, strict=True))
    Q = sum(w * (d[np.ix_(m, m)] - d[np.ix_(m, n)] @ x @ d[np.ix_(n, m)]) for w, x, d in zip(f, An, D, strict=True))
    C = np.zeros((6, 6))
    C[np.ix_(n, n)] = np.linalg.inv(S)
    C[np.ix_(n, m)] = np.linalg.inv(S) @ L
    C[np.ix_(m, n)] = C[np.ix_(n, m)].T
    C[np.ix_(m, m)] = Q + L.T @ np.linalg.inv(S) @ L
    # held in the mean and heated by 1: stresses across are the same in all layers
    b = [d @ v for d, v in zip(D, a, strict=True)]
    sn = -np.linalg.inv(S) @ sum(w * x @ v[n] for w, x, v in zip(f, An, b, strict=True))
    sm = sum(w * (d[np.ix_(m, n)] @ x @ (sn + v[n]) - v[m]) for w, x, d, v in zip(f, An, D, b, strict=True))
    s = np.zeros(6)
    s[n], s[m] = sn, sm
    k = np.array([p.k for p in phases])
    return C, np.linalg.solve(C, -s), np.diag([np.dot(f, k)] * 2 + [1.0 / np.dot(f, 1.0 / k)])


@pytest.mark.parametrize("way", ["mesh", "fft"])
def test_rv2_layers(way):
    z = np.array([0, 0, 0, 1, 2, 2, 0, 1])
    c = MaterialCell.voxels(np.broadcast_to(z, (2, 2, 8)).copy(), (SOFT, STIFF, MID))
    e = checked(effective(c, way))
    C, a, k = laminate((SOFT, STIFF, MID), np.array([4, 2, 2]) / 8.0)
    print("RV2", way, np.abs(e.C - C).max() / np.abs(C).max(), np.abs(e.alpha - a).max() / np.abs(a).max(), np.abs(e.k - k).max() / k.max())
    np.testing.assert_allclose(e.C, C, atol=1e-9 * np.abs(C).max())
    np.testing.assert_allclose(e.alpha, a, atol=1e-9 * np.abs(a).max())
    np.testing.assert_allclose(e.k, k, atol=1e-9 * k.max())


@pytest.mark.parametrize("shape", [(24, 24), (8, 8, 8)])
def test_rv3_rv4_two_solvers(shape):
    c = three(shape)
    a, b = checked(effective(c)), checked(effective(c, "fft"))
    print("RV3", shape, np.abs(a.C - b.C).max() / np.abs(a.C).max(), np.abs(a.alpha - b.alpha).max() / np.abs(a.alpha).max(), a.energy, b.energy, a.symmetry, b.info)
    np.testing.assert_allclose(b.C, a.C, atol=1e-7 * np.abs(a.C).max())
    np.testing.assert_allclose(b.alpha, a.alpha, atol=1e-7 * np.abs(a.alpha).max())
    np.testing.assert_allclose(b.k, a.k)


@pytest.mark.parametrize("shape", [(12, 9), (5, 4, 4)])
def test_rv5_boundary_conditions(shape):
    c = three(shape, 3)
    low, mid, high = (checked(effective(c, "mesh", bc)).C for bc in ("subc", "periodic", "kubc"))
    gap = [np.linalg.eigvalsh(q)[0] / np.linalg.norm(mid) for q in (mid - low, high - mid)]
    print("RV5", shape, gap)
    assert min(gap) > -1e-9 and np.linalg.norm(high - low) > 0.1 * np.linalg.norm(mid)


@pytest.mark.parametrize("shape", [(16, 16), (6, 6, 6)])
def test_rv6_levin(shape):
    of = np.random.default_rng(4).integers(0, 2, shape)
    e = checked(effective(MaterialCell.voxels(of, (SOFT, STIFF))))
    d = len(shape)
    S, S1, S2 = np.linalg.inv(e.C), np.linalg.inv(SOFT.matrix(d)), np.linalg.inv(STIFF.matrix(d))
    levin = SOFT.expansion(d) + (S - S1) @ np.linalg.solve(S2 - S1, STIFF.expansion(d) - SOFT.expansion(d))
    print("RV6", shape, np.abs(levin / e.alpha - 1.0)[:d].max(), e.alpha)
    np.testing.assert_allclose(e.alpha, levin, atol=1e-9 * 6e-5)


def test_rv7_a_heated_cell():
    c = three((10, 7), 5)
    e = effective(c)
    D = np.array([p.matrix(2) for p in c.phases])[c.phase]
    P = ElasticProblem(c.mesh, D)
    B, w = kn.strain_matrix(P.geom.dNdx), P.geom.dV
    s0 = np.einsum("eij,ej->ei", D, np.array([p.expansion(2) for p in c.phases])[c.phase])
    F = np.zeros((P.ndof, 1))
    np.add.at(F[:, 0], P.cell_dofs, np.einsum("eqkj,ek,eq->ej", B, s0, w))
    held = periodic_lattice(c.mesh, c.lattice, np.zeros((2, 2)), ncomp=2) + LinearConstraints.fix(P.ndof, np.arange(2), np.zeros((2, 1)))
    u = solve_constrained(P, F, held, redundant="drop").u[:, 0]
    s = np.einsum("eij,eqjk,ek->eqi", D, B, u[P.cell_dofs]) - s0[:, None]
    mean = np.einsum("eqi,eq->i", s, w) / w.sum()
    a = -np.linalg.solve(e.C, mean)
    print("RV7", np.abs(a - e.alpha).max() / np.abs(a).max())
    np.testing.assert_allclose(e.alpha, a, atol=1e-9 * np.abs(a).max())


def test_rv8_a_checkerboard():
    m = rectangle(4, 4, 2.0, 2.0, "Q9")
    of = np.array([(int(x) + int(y)) % 2 for x, y in m.cell_centroids()])
    v, h = [], []
    for k in range(5):
        c = MaterialCell((CellPhase(k=1.0), CellPhase(k=4.0)), of, m, 2.0 * np.eye(2))
        v.append(float(effective(c).k[0, 0]) if k < 4 else float(effective(c).k[1, 1]))
        h.append(0.5 ** k)
        m, of = halved(m), np.repeat(of, 4)
    s = mesh_study(h, v)
    print("RV8", v, s.order, s.limit, s.uncertainty)
    assert s.limit == pytest.approx(2.0, rel=2e-3) and s.uncertainty is not None and abs(v[-1] - 2.0) <= s.uncertainty


A, B = CellPhase(1.0, 0.3), CellPhase(20.0, 0.3)


def discs(n, seed):
    return MaterialCell.voxels(random_discs(n, 0.3, 4.0, seed), (A, B))


def falls(r):
    return np.polyfit(np.log([q["size"] for q in r]), np.log([q["scatter"] for q in r]), 1)[0]


@pytest.mark.parametrize(("sizes", "draws"), [
    pytest.param((24, 48, 96), 12, marks=pytest.mark.xfail(strict=True, reason=(
        "missed as registered: the scatter of the smallest cells is no larger, power -0.21 where -1 +- 0.4 was asked; three discs that do not "
        "overlap cannot cluster (FD_M08)"))), pytest.param((48, 96, 192), 24, marks=pytest.mark.slow)])
def test_rv9_the_scatter_falls(sizes, draws):
    r = size_sweep(discs, sizes, draws, lambda e: nearest_isotropic(e.C)[0], "fft", bounds=False)
    print("RV9", falls(r), [(q["size"], q["mean"], q["scatter"]) for q in r])
    assert abs(falls(r) + 1.0) < 0.4


def test_rv9_how_large_a_cell():
    r = size_sweep(discs, (24, 48, 96), 12, lambda e: nearest_isotropic(e.C)[0], "fft")
    slope = falls(r)
    gap = [q["kubc"] - q["subc"] for q in r]
    for q in r:
        print("RV9", {k: v for k, v in q.items() if k != "values"})
    print("RV9", slope, gap)
    for q in r:
        low, high = two_phase_bounds(A, B, sum(q["share"]) / 2.0, 2)[0]
        assert low <= q["mean"] <= high and q["subc"] <= q["mean"] <= q["kubc"]
    assert gap[2] < 0.5 * gap[0]


def test_rv10_bounds_and_refusals():
    a, b = CellPhase(1.0, 0.3), CellPhase(50.0, 0.2)
    for dim in (2, 3):
        for f, p in ((0.0, a), (1.0, b)):
            (K0, K1), (G0, G1) = two_phase_bounds(a, b, f, dim)
            K, G = nearest_isotropic(p.matrix(dim))
            np.testing.assert_allclose([K0, K1, G0, G1], [K, K, G, G], rtol=1e-12)
    # a sphere of b in a shell of a with the share 0.4 has the lower bulk modulus: Lame's solution of the two
    f, (Ka, Ga), (Kb, _) = 0.4, nearest_isotropic(a.matrix(3)), nearest_isotropic(b.matrix(3))
    # u = A r in the core, B r + C / r² in the shell of radius 1; pressure and displacement fit at r³ = f; u(1) = 1/3 of a unit volume strain
    M = np.array([[1.0, -1.0, -1.0 / f], [3.0 * Kb, -3.0 * Ka, 4.0 * Ga / f], [0.0, 1.0, 1.0]])
    A, B, C = np.linalg.solve(M, [0.0, 0.0, 1.0 / 3.0])
    assert two_phase_bounds(a, b, f, 3)[0][0] == pytest.approx(3.0 * Ka * B - 4.0 * Ga * C, rel=1e-12)
    v = np.zeros((3, 3), int)
    for bad, says in ((lambda: MaterialCell.voxels(v[0], (a,)), "a grid in the plane"), (lambda: MaterialCell.voxels(v + 1, (a,)), "the number of one of the 1 phases"),
                      (lambda: MaterialCell.voxels(v, (CellPhase(D=-np.eye(3)),)), "positive definite"), (lambda: MaterialCell.voxels(v, (CellPhase(D=np.eye(6)),)), r"a stiffness \(3, 3\)"),
                      (lambda: effective(MaterialCell.voxels(v, (a,)), "fft", "kubc"), "fft needs voxels and is periodic"), (lambda: effective(MaterialCell.voxels(v, (a,)), "magic"), "way: mesh"),
                      (lambda: two_phase_bounds(a, CellPhase(1.0, 0.0), 0.5), "stiffer in bulk and in shear"), (lambda: random_discs(20, 0.9, 4.0, 0, tries=2000), "no room"),
                      (lambda: size_sweep(lambda n, s: None, (4,), 2, float), "three draws")):
        with pytest.raises(ValueError, match=says):
            bad()
    c = MaterialCell.voxels(v, (a,))
    with pytest.raises(ValueError, match="fft needs voxels"):
        effective(replace(c, shape=None), "fft")
