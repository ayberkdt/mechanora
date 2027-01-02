"""Slip, Taylor factors, textures. Preregistration: docs/foundations/prereg/TMD_T9_materials.md (CR1-CR8)."""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection
from scipy.spatial.transform import Rotation
from scipy.stats import qmc

from toporlogy.core.crystal import (
    SLIP_FAMILIES, hill48_coefficients, max_schmid_factor, polycrystal_yield, r_value, random_orientations, schmid_tensors,
    slip_systems, taylor_factor, texture, yield_vertices,
)
from toporlogy.core.cyclic_plasticity import hill_matrix

PULL = np.diag([-0.5, -0.5, 1.0])


def _axis_along_z(v: tuple[int, int, int]) -> np.ndarray:
    """Orientation whose sample z axis is the crystal direction v."""
    z = np.array(v, float) / np.linalg.norm(v)
    x = np.linalg.svd(z[None])[2][1]
    return np.stack([x, np.cross(z, x), z], axis=1)


def test_cr1_single_crystals() -> None:
    """Tension along <100>, <110>, <111> of an fcc crystal: √6, 3√6/2, 3√6/2; Schmid factors 1/√6, 1/√6, √6/9."""
    g = np.stack([_axis_along_z(v) for v in ((1, 0, 0), (1, 1, 0), (1, 1, 1))])
    M, S = taylor_factor("fcc", g, PULL), max_schmid_factor("fcc", g)
    print(f"\nCR1 M {np.round(M, 6)}, Schmid {np.round(S, 6)}")
    assert np.abs(M / (math.sqrt(6) * np.array([1.0, 1.5, 1.5])) - 1).max() <= 1e-12
    assert np.abs(S - [1 / math.sqrt(6), 1 / math.sqrt(6), math.sqrt(6) / 9]).max() <= 1e-14


@pytest.mark.parametrize(("family", "n", "vertices"), [("fcc", 12, 56), ("bcc12", 12, 56), ("bcc24", 24, None),
                                                      ("bcc48", 48, None)])
def test_cr2_slip_systems_and_yield_vertices(family: str, n: int, vertices: int | None) -> None:
    """Bishop & Hill (1951) list 28 stress states and their opposites for fcc."""
    p, b = slip_systems(family)
    V, P = yield_vertices(family), schmid_tensors(family)
    load = np.abs(np.einsum("vij,sij->vs", V, P))
    active = (load > 1 - 1e-9).sum(axis=1)
    print(f"\nCR2 {family}: {len(p)} systems, {len(V)} vertices with {active.min()} to {active.max()} active systems")
    assert len(p) == n and np.abs((p * b).sum(1)).max() <= 1e-15 and load.max() <= 1 + 1e-9 and active.min() >= 5
    assert np.abs(np.trace(V, axis1=1, axis2=2)).max() <= 1e-12 and (vertices is None or len(V) == vertices)


@pytest.mark.parametrize(("family", "known"), [("fcc", 3.067), ("bcc12", 3.067), ("bcc48", 2.754)])
def test_cr3_random_polycrystal(family: str, known: float) -> None:
    """Averages for a random texture in tension as remembered from the literature."""
    M = taylor_factor(family, random_orientations(60000, 1), PULL)
    se = float(M.std() / math.sqrt(len(M)))
    print(f"\nCR3 {family}: ⟨M⟩ = {M.mean():.4f} ± {se:.4f}, literature {known}")
    assert abs(M.mean() - known) <= 0.006


SHEAR = np.array([[0, 0.5, 0], [0.5, 0, 0], [0, 0, 0]])


def test_cr4_sachs_average() -> None:
    sachs = float((1 / max_schmid_factor("fcc", random_orientations(60000, 2))).mean())
    print(f"\nCR4 Sachs {sachs:.4f} (literature 2.238)")
    assert abs(sachs - 2.238) <= 0.006


def test_cr4c_by_the_corners_of_the_yield_surface() -> None:
    """Written without the module: the twelve slip systems bound a body in the five deviatoric stresses, whose 56 corners follow from the
    intersection of its half-spaces; the most work on the strain is done in one of them; 2^17 evenly spread orientations. Tension 3.0666 and
    torsion 1.6620. (1.654 for torsion had been registered, a number from memory that no source could be found for.)"""
    r2, slip = math.sqrt(2), []
    for a in np.array([[1, 1, 1], [-1, 1, 1], [1, -1, 1], [1, 1, -1]]) / math.sqrt(3):
        for d in ([0, 1, 1], [0, 1, -1], [1, 0, 1], [1, 0, -1], [1, 1, 0], [1, -1, 0]):
            if abs(np.dot(d, a)) < 1e-12:
                slip.append(0.5 * (np.outer(d, a) + np.outer(a, d)) / r2)
    basis = np.zeros((5, 3, 3))
    basis[0], basis[1] = np.diag([1, -1, 0]) / r2, np.diag([1, 1, -2]) / math.sqrt(6)
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), 2):
        basis[k, i, j] = basis[k, j, i] = 1 / r2
    p = np.einsum("sij,bij->sb", np.array(slip), basis)
    corners = np.unique(np.round(HalfspaceIntersection(np.c_[np.r_[p, -p], -np.ones(24)], np.zeros(5)).intersections, 9), axis=0)
    u = qmc.Sobol(3, seed=0).random_base2(17)
    a, b, s, t = np.sqrt(1 - u[:, 0]), np.sqrt(u[:, 0]), 2 * np.pi * u[:, 1], 2 * np.pi * u[:, 2]                       # even in SO(3)
    R = Rotation.from_quat(np.c_[a * np.sin(s), a * np.cos(s), b * np.sin(t), b * np.cos(t)]).as_matrix()
    mean = [float((np.einsum("nia,ij,njb,kab->nk", R, e, R, basis, optimize=True) @ corners.T).max(axis=1).mean())
            for e in (np.diag([1.0, -0.5, -0.5]), SHEAR)]
    here = taylor_factor("fcc", random_orientations(200000, 33), SHEAR) / math.sqrt(3)
    print(f"\nCR4c {len(slip)} systems, {len(corners)} corners, tension {mean[0]:.4f}, torsion {mean[1]:.4f}, here {here.mean():.4f}")
    assert len(slip) == 12 and len(corners) == 56 and abs(mean[0] - 3.067) <= 0.001 and abs(mean[1] - 1.6620) <= 0.001
    assert abs(here.mean() - mean[1]) <= 4 * here.std() / math.sqrt(len(here))


def test_cr4b_post_hoc_torsion() -> None:
    """The torsion average by least slip (linear program) on 1500 orientations, by the vertices on the same ones and on
    another large sample; and the ratio of tension to shear lies between Tresca's 2 and von Mises' √3."""
    P, idx = schmid_tensors("fcc"), [(0, 0), (1, 1), (0, 1), (0, 2), (1, 2)]
    A = np.array([[p[i] for p in P] for i in idx])
    g = random_orientations(1500, 12)
    lp = [linprog(np.ones(24), A_eq=np.c_[A, -A], b_eq=[c[i] for i in idx], method="highs").fun
          for c in np.einsum("nij,jk,nlk->nil", g, SHEAR, g)]
    same = taylor_factor("fcc", g, SHEAR) / math.sqrt(3)
    big = taylor_factor("fcc", random_orientations(200000, 33), SHEAR) / math.sqrt(3)
    ratio = 3.0667 / float(big.mean())
    print(f"\nCR4b torsion {np.mean(lp):.4f} (least slip), {same.mean():.4f} (same crystals), {big.mean():.4f} ± "
          f"{big.std() / math.sqrt(len(big)):.4f}; tension / shear {ratio:.3f}")
    assert np.abs(np.array(lp) - same).max() <= 1e-9 and abs(big.mean() - 1.663) <= 0.002 and math.sqrt(3) < ratio < 2


@pytest.mark.parametrize("family", list(SLIP_FAMILIES))
def test_cr5_dual_linear_program(family: str) -> None:
    rng, P = np.random.default_rng(9), schmid_tensors(family)
    g = random_orientations(12, 3)
    err = 0.0
    idx = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 2)]
    A = np.array([[p[i] for p in P] for i in idx])
    for R in g:
        D = rng.normal(size=(3, 3))
        D = D + D.T
        D -= np.eye(3) * np.trace(D) / 3
        c = R @ D @ R.T
        r = linprog(np.ones(2 * len(P)), A_eq=np.c_[A, -A], b_eq=[c[i] for i in idx], method="highs")
        M = r.fun / math.sqrt(2 / 3 * (D ** 2).sum())
        err = max(err, abs(float(taylor_factor(family, R, D)[0]) / M - 1))
    print(f"\nCR5 {family}: least slip against largest work {err:.1e}")
    assert err <= 1e-9


def test_cr6_textures() -> None:
    """Ideal cube texture: r = 1 along and 0 at 45° to the rolling direction, equal strength along 0 and 90°; random: 1."""
    cube = texture("cube", 4, 0.0)
    rnd = random_orientations(8000, 4)
    s0, s45, s90 = (polycrystal_yield("fcc", cube, a)[0] for a in (0.0, 45.0, 90.0))
    r = [r_value("fcc", rnd, a) for a in (0.0, 45.0, 90.0)]
    q45 = polycrystal_yield("fcc", cube, 45.0)[1]
    goss = texture("goss", 2000, 8.0)
    print(f"\nCR6 cube: σ {s0:.4f}, {s45:.4f}, {s90:.4f}, width share at 45° {q45:.1e}; random r {np.round(r, 3)}; "
          f"goss σ0 {polycrystal_yield('fcc', goss, 0.0)[0]:.3f}, σ90 {polycrystal_yield('fcc', goss, 90.0)[0]:.3f}")
    assert abs(s0 - math.sqrt(6)) <= 1e-6 and abs(s0 - s90) <= 1e-6 and abs(q45) <= 1e-3
    assert max(abs(v - 1) for v in r) <= 0.05


def test_cr7_hill_coefficients() -> None:
    """Back from the coefficients: uniaxial yield along x is one, and the associated flow gives the three r-values."""
    c = hill48_coefficients(0.8, 1.3, 1.6)
    A = hill_matrix(*(c[k] for k in "FGHLMN"))
    out = []
    for a in (0.0, 45.0, 90.0):
        t = math.radians(a)
        n, w = np.array([math.cos(t), math.sin(t), 0.0]), np.array([-math.sin(t), math.cos(t), 0.0])
        s = np.outer(n, n)
        m = np.array([s[0, 0], s[1, 1], s[2, 2], 0.0, 0.0, math.sqrt(2) * s[0, 1]])
        e = A @ m
        E = np.array([[e[0], e[5] / math.sqrt(2), 0], [e[5] / math.sqrt(2), e[1], 0], [0, 0, e[2]]])
        out.append(float((w @ E @ w) / E[2, 2]))
        if a == 0.0:
            assert math.isclose(float(m @ e), 1.0, rel_tol=1e-14)
    iso = hill48_coefficients(1.0, 1.0, 1.0)
    print(f"\nCR7 r-values from the coefficients {np.round(out, 12)}")
    assert np.abs(np.array(out) - [0.8, 1.3, 1.6]).max() <= 1e-12 and [iso[k] for k in "FGHN"] == [0.5, 0.5, 0.5, 1.5]


def test_cr8_rotation_and_refusals() -> None:
    g, rng = random_orientations(50, 6), np.random.default_rng(1)
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    a, b = taylor_factor("bcc24", g, PULL), taylor_factor("bcc24", g @ Q.T, Q @ PULL @ Q.T)
    assert np.abs(a - b).max() <= 1e-12 and np.abs(g @ g.transpose(0, 2, 1) - np.eye(3)).max() <= 1e-14
    assert np.allclose(np.linalg.det(g), 1.0) and np.allclose(np.linalg.det(texture("s", 9)), 1.0)
    for bad in (np.eye(3), np.zeros((3, 3)), np.array([[0, 1.0, 0], [0, 0, 0], [0, 0, 0]])):
        with pytest.raises(ValueError, match="traceless"):
            taylor_factor("fcc", g, bad)
    with pytest.raises(ValueError, match="slip family"):
        slip_systems("hcp")
    with pytest.raises(ValueError, match="texture"):
        texture("fibre", 3)
    with pytest.raises(ValueError, match="sheet plane"):
        texture(((0, 0, 1), (0, 1, 1)), 3)
    with pytest.raises(ValueError, match="positive"):
        hill48_coefficients(0.0, 1.0, 1.0)
