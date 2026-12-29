"""Layered shell: section, element, exact elasticity, published problems (docs/foundations/prereg/SD1_laminated_shell.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import torch
from _laminate_closed_forms import angle_ply, cross_ply

from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_elasticity import BendingProfile, elasticity_bending, first_order_bending
from toporlogy.core.laminate_section import LaminateSection, equilibrium_shear, in_plane_transformed, section_matrix
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.laminated_shell import DIRECTORS, MEMBRANES, SHEARS, LaminatedShell, corner_directors
from toporlogy.fem.shell import FlatShell, ShellMesh, cylinder_surface, flat_rectangle, parametric_surface

PLY = ElasticTensor.orthotropic(25.0, 1.0, 1.0, 0.5, 0.5, 0.2, 0.25, 0.25, 0.25)
IM7 = ElasticTensor.orthotropic(171.42, 9.08, 9.08, 5.29, 5.29, 9.08 / 2.9, 0.32, 0.32, 0.45)
A = 10.0


def section(angles: Any, h: float, rho: float | None = 1.0, shear: str = "energy", ply: ElasticTensor = PLY,
            alpha: tuple[float, float] | None = None) -> LaminateSection:
    return LaminateSection(Laminate.from_angles(ply, list(angles), h / len(angles), alpha, rho=rho), shear=shear)


def surface(a: float, b: float, nx: int, ny: int, move: float = 0.0, R: float | None = None, seed: int = 4) -> ShellMesh:
    """Rectangle a × b, or the cylinder of radius R with the arc b; inner nodes moved at random by up to ``move`` cells."""
    rng = np.random.default_rng(seed)
    ds, dt = np.zeros((ny + 1, nx + 1)), np.zeros((ny + 1, nx + 1))
    ds[1:-1, 1:-1] = move / nx * rng.uniform(-1, 1, (ny - 1, nx - 1))
    dt[1:-1, 1:-1] = move / ny * rng.uniform(-1, 1, (ny - 1, nx - 1))

    def at(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        i, j = np.rint(s * nx).astype(int), np.rint(t * ny).astype(int)
        return a * (s + ds[j, i]), b * (t + dt[j, i])

    def curved(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        x, y = at(s, t)
        assert R is not None
        return x, R * np.sin(y / R), R * np.cos(y / R)

    def normal(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        y = at(s, t)[1]
        assert R is not None
        return 0 * s, np.sin(y / R), np.cos(y / R)

    if R is None:
        return parametric_surface(lambda s, t: (*at(s, t), 0 * s), nx, ny)
    return parametric_surface(curved, nx, ny, normal)


def held(mesh: ShellMesh, where: dict[str, tuple[int, ...]]) -> list[int]:
    return sorted({6 * int(k) + c for name, comps in where.items() for k in mesh.node_sets[name] for c in comps})


CROSS = {"left": (1, 2, 3), "right": (1, 2, 3), "bottom": (0, 2, 4), "top": (0, 2, 4)}
ANGLE = {"left": (0, 2, 3), "right": (0, 2, 3), "bottom": (1, 2, 4), "top": (1, 2, 4)}
QUARTER = {"left": (1, 2, 3), "right": (1, 2, 3), "bottom": (0, 2, 4), "top": (0, 1, 5)}     # arc of 90 degrees


def _corner(mesh: ShellMesh, a: str, b: str) -> int:
    return int(np.intersect1d(mesh.node_sets[a], mesh.node_sets[b])[0])


def wave(a: float, b: float, R: float | None = None, m: int = 1, n: int = 1) -> Any:
    def t(p: np.ndarray) -> np.ndarray:
        y = p[:, 1] if R is None else R * np.arctan2(p[:, 1], p[:, 2])
        nrm = np.array([[0.0, 0.0, 1.0]]) if R is None else np.stack([0 * y, np.sin(y / R), np.cos(y / R)], 1)
        return np.asarray((np.sin(m * np.pi * p[:, 0] / a) * np.sin(n * np.pi * y / b))[:, None] * nrm)
    return t


def ratio(angles: Any, h: float, n: int, kind: str, move: float = 0.0, **kw: Any) -> float:
    """Deflection at the middle node of the square plate over the closed form there."""
    s, form = section(angles, h), cross_ply if kind == "cross" else angle_ply
    mesh = surface(A, A, n, n, move)
    shell = LaminatedShell(mesh, s, held(mesh, CROSS if kind == "cross" else ANGLE), **kw)
    u = shell.solve(1.0, shell.surface_load(wave(A, A))).numpy()
    k = int(np.argmin(np.linalg.norm(mesh.nodes - [A / 2, A / 2, 0], axis=1)))
    w = form(s.matrix, A, A).load()[2] * math.sin(np.pi * mesh.nodes[k, 0] / A) * math.sin(np.pi * mesh.nodes[k, 1] / A)
    return float(u[6 * k + 2] / w)


# ------------------------------------------------------------------------------------------------- LS1, LS2, LS3 element
@pytest.mark.parametrize("membrane", MEMBRANES)
@pytest.mark.parametrize("shear", SHEARS)
@pytest.mark.parametrize("directors", DIRECTORS)
@pytest.mark.parametrize("own", [True, False], ids=["normals of the mesh", "normals averaged"])
def test_ls1_rigid_motions_of_a_warped_mesh_make_no_strain(own: bool, directors: str, shear: str, membrane: str) -> None:
    rng = np.random.default_rng(0)
    m = parametric_surface(lambda s, t: (np.sin(1.2 * s), 2 * t, np.cos(1.2 * s) + 0.3 * s * t), 5, 4)
    X = m.nodes + 0.03 * rng.normal(size=m.nodes.shape)
    mesh = ShellMesh(X, m.facets, m.node_sets, m.normals if own else None)
    shell = LaminatedShell(mesh, section([0, 35, -60, 90], 0.02), axis=(0, 1, 0), directors=directors, shear=shear,
                           membrane=membrane)
    for _ in range(3):
        t, w = rng.normal(size=3), rng.normal(size=3)
        u = np.concatenate([t + np.cross(w, X), np.tile(w, (len(X), 1))], 1).ravel()
        assert np.abs(shell.strains(u, "gauss")).max() <= 1e-12
        assert np.abs(np.einsum("eqj,ej->eq", shell.Bd, u[shell.edof])).max() <= 1e-12
    val = np.linalg.eigvalsh(shell.assemble(shell.KE).toarray())
    assert np.abs(val[:6]).max() <= 1e-12 * val[-1] < 1e-3 * val[6], (val[:8] / val[-1])


def test_ls1_an_offset_wall_on_a_curved_surface_turns_freely() -> None:
    """Found by GP_G9a: the drilling term measured the spin of the middle of the wall on the surface of reference."""
    m = parametric_surface(lambda s, t: (np.sin(1.2 * s), 2 * t, np.cos(1.2 * s) + 0.3 * s * t), 5, 4)
    X = m.nodes + 0.03 * np.random.default_rng(0).normal(size=m.nodes.shape)
    s = section([0, 35, -60, 90], 0.02)
    shell = LaminatedShell(ShellMesh(X, m.facets), LaminateSection(s.laminate, offset=0.03), axis=(0, 1, 0))
    w = np.random.default_rng(1).normal(size=3)
    u = np.concatenate([np.cross(w, X), np.tile(w, (len(X), 1))], 1).ravel()
    assert np.abs(np.einsum("eqj,ej->eq", shell.Bd, u[shell.edof])).max() <= 1e-12


def test_ls2_one_isotropic_layer_is_the_flat_shell_of_the_library() -> None:
    iso = LaminateSection.isotropic(1.0, 0.3, 0.05)
    mesh = cylinder_surface(1.0, 2.0, 12, 6, angle=2.0)
    old = FlatShell(mesh, 0.05, 0.3).KE
    for membrane in ("mitc", "bilinear"):                            # flat elements: both membranes are the same
        new = LaminatedShell(mesh, iso, axis=(0, 0, 1), directors="facet", shear="one_point", membrane=membrane).KE
        assert np.abs(new - old).max() <= 1e-12 * np.abs(old).max()
    other = LaminatedShell(mesh, iso, axis=(0, 0, 1)).KE             # control: the default element is another one
    assert np.abs(other - old).max() > 1e-3 * np.abs(old).max()


def _constant(mesh: ShellMesh, e: np.ndarray) -> np.ndarray:
    """Nodal values of the plate field with the generalised strains ``e`` everywhere."""
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    ex, ey, gxy, kx, ky, kxy, gx, gy = e
    phx, phy = kx * x + 0.5 * kxy * y, ky * y + 0.5 * kxy * x
    w = -0.5 * (kx * x ** 2 + ky * y ** 2 + kxy * x * y) + gx * x + gy * y
    return np.stack([ex * x + 0.5 * gxy * y, ey * y + 0.5 * gxy * x, w, -phy, phx, 0 * x], 1).ravel()


@pytest.mark.parametrize("membrane", MEMBRANES)
def test_ls3_patch_test_of_an_unsymmetric_laminate(membrane: str) -> None:
    mesh = surface(0.24, 0.12, 3, 3, 0.35)                           # [macneal_harder_1985]: 0.24 x 0.12 x 0.001
    s = section([0, 35, -60, 90], 0.001)
    shell = LaminatedShell(mesh, s, membrane=membrane)
    rim = np.unique(np.concatenate([mesh.node_sets[k] for k in ("left", "right", "top", "bottom")]))
    b = (6 * rim[:, None] + np.arange(6)).ravel()
    i = np.setdiff1d(np.arange(shell.ndof), b)
    K = shell.assemble(shell.KE).tocsr()
    for k in range(8):
        e = np.zeros(8)
        e[k] = 1e-3
        u = _constant(mesh, e)
        assert np.abs(shell.strains(u, "gauss") - e).max() <= 1e-9 * 1e-3                           # kinematics
        if k < 6:                                                                    # no load belongs to these fields
            ui = np.linalg.solve(K[i][:, i].toarray(), -K[i][:, b] @ u[b])
            scale = np.abs(u.reshape(-1, 6)).max(axis=0)
            scale = np.where(scale > 0, scale, np.abs(u).max())
            assert (np.abs(ui - u[i]) / scale[i % 6]).max() <= 1e-7
            r = shell.resultants(np.where(np.isin(np.arange(shell.ndof), i), 0, u) + np.bincount(i, ui, shell.ndof))
            assert np.abs(r - s.matrix @ e).max() <= 1e-6 * np.abs(s.matrix @ e).max()


def test_ls3_enhanced_membrane_bends_in_its_plane() -> None:
    """GP_G9a TS9: a cantilever of rectangles, one over its height, against the closed form with shear; the plain
    membrane is a control, distorted elements a second look."""
    E, nu, t, L, h, P = 210e3, 0.3, 2.0, 100.0, 10.0, 5.0
    want = P * L ** 3 / (3.0 * E * t * h ** 3 / 12.0) + 1.2 * P * L / (E / 2.0 / (1.0 + nu) * t * h)
    out = {}
    for membrane, lean in (("enhanced", 0.0), ("enhanced", 3.0), ("mitc", 0.0)):
        m = flat_rectangle(L, h, 10, 1)
        X = m.nodes.copy()
        inner = (X[:, 0] > 1e-9) & (X[:, 0] < L - 1e-9)
        X[inner, 0] += lean * (X[inner, 1] / h - 0.5) * np.where(np.rint(X[inner, 0] / 10.0) % 2, 1.0, -1.0)
        mesh = ShellMesh(X, m.facets, m.node_sets)
        shell = LaminatedShell(mesh, LaminateSection.isotropic(E, nu, t), held(mesh, {"left": tuple(range(6))}),
                               membrane=membrane)
        u = shell.solve(1.0, shell.line_load(mesh.node_sets["right"], (0.0, P, 0.0))).numpy()
        out[membrane, lean] = float(u[6 * mesh.node_sets["right"] + 1].mean() / want)
    print("LS3 enhanced", out)
    assert abs(out["enhanced", 0.0] - 1.0) <= 0.02 and out["enhanced", 3.0] > 0.75 and out["mitc", 0.0] < 0.75


# ------------------------------------------------------------------------------------------------- LS4, LS5 closed forms
PLATES = [([0, 90, 90, 0], "cross"), ([0, 90], "cross"), ([45, -45], "angle"), ([30, -30, 30, -30], "angle")]


@pytest.mark.parametrize("slender", [5, 10, 100, 1e3, 1e5])
@pytest.mark.parametrize("angles, kind", PLATES, ids=[str(p[0]) for p in PLATES])
def test_ls4_simply_supported_laminates(angles: list[float], kind: str, slender: float) -> None:
    h = A / slender
    e = [ratio(angles, h, n, kind) - 1 for n in (8, 16, 32)]
    order = [math.log2(abs(e[k] / e[k + 1])) for k in (0, 1)]
    moved = ratio(angles, h, 32, kind, 0.25) - 1
    print(f"LS4 {angles} a/h {slender:g}: {e[2]:+.2e}, orders {order[0]:.2f} {order[1]:.2f}, distorted {moved:+.2e}")
    assert abs(e[2]) <= 1e-3 and min(order) >= 1.9 and abs(moved) <= 2e-3


def test_ls4_control_the_full_shear_field_locks() -> None:
    r = ratio([0, 90, 90, 0], A / 1e3, 32, "cross", shear="full")
    assert r < 0.1, r


def _panel(angles: Any, slender: float, n: int, move: float = 0.0, **kw: Any) -> float:
    R, b = 1.0, np.pi / 2
    s = section(angles, R / slender)
    mesh = surface(b, b, n, n, move, R)
    shell = LaminatedShell(mesh, s, held(mesh, QUARTER), **kw)
    u = shell.solve(1.0, shell.surface_load(wave(b, b, R))).numpy().reshape(-1, 6)
    th = np.arctan2(mesh.nodes[:, 1], mesh.nodes[:, 2])
    shape = np.sin(2 * mesh.nodes[:, 0]) * np.sin(2 * th)
    wn = u[:, 1] * np.sin(th) + u[:, 2] * np.cos(th)
    return float((wn @ shape) / (shape @ shape) / cross_ply(s.matrix, b, b, R=R).load()[2])


@pytest.mark.parametrize("slender", [10, 100, 1000])
@pytest.mark.parametrize("angles", [[0, 90], [90, 0], [0, 90, 0]], ids=str)
def test_ls5_cylindrical_panels(angles: list[float], slender: float) -> None:
    e = [_panel(angles, slender, n) - 1 for n in (8, 16, 32)]
    order = [math.log2(abs(e[k] / e[k + 1])) for k in (0, 1)]
    moved = _panel(angles, slender, 32, 0.25) - 1
    print(f"LS5 {angles} R/h {slender}: {e[2]:+.2e}, orders {order[0]:.2f} {order[1]:.2f}, distorted {moved:+.2e}")
    assert abs(e[2]) <= 2e-3 and min(order) >= 1.9 and abs(moved) <= 1e-2


def test_ls5_control_flat_facets_miss_the_curvature_terms() -> None:
    """The shell of flat facets does not converge to the theory of the curved one: h/R of the terms is missing."""
    e = [abs(_panel([0, 90], 10, n, directors="facet") - 1) for n in (32, 64)]
    assert e[1] > 5e-3 and math.log2(e[0] / e[1]) < 1.0, e


# ------------------------------------------------------------------------------------------------- LS6 three dimensions
LAMINATES = [[45, -45], [0, 45, -45, 90], [30, 50, -20], [45, 0, -45, 90, 90, -45, 0, 45], [30, -30, -30, 30], [45],
             [0, 90, 90, 0], [2, 81, -64, 81, -34, -14], [59, -16, 9, -85, 46, 7], [-31, 52, -35, -8, -66, -17]]
CORE = ElasticTensor.orthotropic(0.04, 0.04, 0.5, 0.016, 0.06, 0.06, 0.25, 0.02, 0.02)
SANDWICH = Laminate((Ply(PLY, 0.0, 0.1), Ply(CORE, 0.0, 0.8), Ply(PLY, 0.0, 0.1)))


def _all(p: BendingProfile, names: tuple[str, ...]) -> np.ndarray:
    return np.stack([getattr(p, n) for n in names], -1)


@pytest.mark.parametrize("lam", [Laminate.from_angles(PLY, a, 1.0 / len(a)) for a in LAMINATES[:4]] + [SANDWICH],
                         ids=[str(a) for a in LAMINATES[:4]] + ["sandwich"])
@pytest.mark.parametrize("length", [4.0, 10.0])
def test_ls6a_the_exact_solution_satisfies_elasticity(lam: Laminate, length: float) -> None:
    """Displacements alone (Chebyshev polynomials in every ply) are differentiated and put into the full law and into
    equilibrium; the solution of these equations with these conditions is unique."""
    from numpy.polynomial import chebyshev as ch

    from toporlogy.core.laminate_elasticity import _turned
    kx, ky, n = np.pi / length, 0.7 * np.pi / length, 17
    p = elasticity_bending(lam, kx, ky, points=2 * n)
    s_max, t_max = np.abs(p.sxx).max(), np.abs(_all(p, ("sxz", "syz"))).max()
    ends, energy = [], 0.0
    for k, C in enumerate(_turned(lam)):
        z = p.z[k]
        x, J = (2 * z - z[0] - z[-1]) / (z[-1] - z[0]), 2 / (z[-1] - z[0])
        fit = lambda f: ch.chebfit(x, f, n - 1)                                                        # noqa: E731
        d = lambda f: J * ch.chebval(x, ch.chebder(fit(f)))                                            # noqa: E731
        e = np.stack([-kx * p.u[k], -ky * p.v[k], d(p.w[k]), d(p.v[k]) + ky * p.w[k], d(p.u[k]) + kx * p.w[k],
                      -(ky * p.u[k] + kx * p.v[k])])
        s = np.zeros_like(e)
        for i in ([0, 1, 2, 5], [3, 4]):
            s[i] = C[np.ix_(i, i)] @ e[i]
        for a, b, scale in ((s[0], p.sxx, s_max), (s[1], p.syy, s_max), (s[5], p.sxy, s_max), (s[2], p.szz, 1.0),
                            (s[3], p.syz, t_max), (s[4], p.sxz, t_max)):
            assert np.abs(a - b[k]).max() <= 1e-7 * scale
        assert np.abs(kx * s[0] + ky * s[5] + d(p.sxz[k])).max() <= 1e-6 * kx * s_max
        assert np.abs(kx * s[5] + ky * s[1] + d(p.syz[k])).max() <= 1e-6 * kx * s_max
        assert np.abs(kx * s[4] + ky * s[3] - d(p.szz[k])).max() <= 1e-4 * kx * t_max
        ends.append([np.array([p.u[k][q], p.v[k][q], p.w[k][q], s[4][q], s[3][q], s[2][q]]) for q in (0, -1)])
        g, w = np.polynomial.legendre.leggauss(24)
        energy += (z[-1] - z[0]) / 2 * sum(float(np.sum(w * ch.chebval(g, fit(s[r])) * ch.chebval(g, fit(e[r]))))
                                           for r in range(6))
    scale = np.array([np.abs(p.w).max()] * 3 + [t_max, t_max, 1.0])
    for low, high in zip(ends[:-1], ends[1:], strict=True):
        assert (np.abs(high[0] - low[1]) / scale).max() <= 1e-7
    assert (np.abs(ends[0][0][3:]) / scale[3:]).max() <= 1e-7
    assert (np.abs(ends[-1][1][3:] - [0, 0, 1.0]) / scale[3:]).max() <= 1e-7
    assert abs(energy / ends[-1][1][2] - 1) <= 1e-10                                 # twice the strain energy = work


PRINTED = {10: (0.559, 0.403, 0.301), 100: (0.539, 0.271, 0.339)}                   # a/h: σx, σy, τxz of [0/90/90/0]


@pytest.mark.parametrize("slender", [pytest.param(10, marks=pytest.mark.xfail(
    strict=True, reason="pre-registered LS6b failed: σy at the upper side of the 90° plies is 0.4010, printed is 0.403, "
                        "the value of the lower side; see LS6e")), 100])
def test_ls6b_stresses_printed_for_the_problem_of_pagano(slender: int) -> None:
    """Values that arXiv 1312.4032 quotes from Pagano; three digits are printed."""
    lam = Laminate.from_angles(PLY, [0, 90, 90, 0], 0.25)
    k = np.pi / slender
    p = elasticity_bending(lam, k, k, points=21)
    got = (p.sxx[-1, -1] / slender ** 2, p.syy[2, -1] / slender ** 2, p.sxz[1, -1] / slender)
    print("LS6b", slender, got, "deflection", 100 * p.deflection() / slender ** 4)
    assert np.abs(np.array(got) - PRINTED[slender]).max() <= 6e-4


@pytest.mark.parametrize("slender", list(PRINTED))
def test_ls6e_the_larger_of_the_two_sides_is_printed(slender: int) -> None:
    """Post hoc: |σy| at the lower and the upper side of the 90° plies; the load acts on the top face only."""
    k = np.pi / slender
    p = elasticity_bending(Laminate.from_angles(PLY, [0, 90, 90, 0], 0.25), k, k, points=21)
    low, high = abs(p.syy[1, 0]) / slender ** 2, abs(p.syy[2, -1]) / slender ** 2
    print("LS6e", slender, low, high)
    assert abs(max(low, high) - PRINTED[slender][1]) <= 6e-4


@pytest.mark.parametrize("ply", [PLY, IM7], ids=["E1/E2 = 25", "IM7/8552"])
@pytest.mark.parametrize("angles", LAMINATES, ids=str)
def test_ls6c_the_theory_approaches_elasticity(angles: list[float], ply: ElasticTensor) -> None:
    s = section(angles, 1.0, ply=ply)
    worst: dict[float, np.ndarray] = {}
    for length in (10.0, 20.0, 50.0):
        e = []
        for th in np.deg2rad(np.arange(0, 180, 15)):
            kx, ky = np.pi / length * np.cos(th), np.pi / length * np.sin(th)
            p = elasticity_bending(s.laminate, kx, ky, points=9)
            f = first_order_bending(s, kx, ky, places=np.linspace(-1, 1, 9))
            part = [abs(f.w[0, 0] / p.deflection() - 1)]
            part += [np.linalg.norm(_all(f, v) - _all(p, v)) / np.linalg.norm(_all(p, v))
                     for v in (("sxz", "syz"), ("sxx", "syy", "sxy"))]
            e.append(part)
        worst[length] = np.sqrt(np.mean(np.square(e), axis=0))
    order = np.log(worst[20.0] / worst[50.0]) / np.log(2.5)
    print(f"LS6c {angles}: a/h 10 " + " ".join(f"{100 * v:.2f}%" for v in worst[10.0]) + f", orders {np.round(order, 2)}")
    assert (worst[10.0] <= [0.05, 0.03, 0.10]).all() and (order >= 1.7).all()


def test_ls6d_controls_wrong_shear_models_do_not_approach_elasticity() -> None:
    k = np.pi / 50 / math.sqrt(2)
    s = section([45, -45], 1.0)
    p = elasticity_bending(s.laminate, k, 0.3 * k, points=9)
    exact = _all(p, ("sxz", "syz"))
    good, poor = (_all(first_order_bending(s, k, 0.3 * k, places=np.linspace(-1, 1, 9), recovery=r), ("sxz", "syz"))
                  for r in ("gradients", "resultants"))
    assert np.linalg.norm(good - exact) <= 0.01 * np.linalg.norm(exact)
    assert np.linalg.norm(poor - exact) >= 0.10 * np.linalg.norm(exact)
    k = np.pi / 10
    w = elasticity_bending(SANDWICH, k, k).deflection()
    one, five = (first_order_bending(LaminateSection(SANDWICH, shear=m), k, k).w[0, 0] / w - 1 for m in
                 ("energy", "constant"))
    assert abs(one) <= 0.01 and five <= -0.2, (one, five)                            # 5/6 on a sandwich: far too stiff


# ------------------------------------------------------------------------------------------------- LS7 recovery in the shell
def _field(s: LaminateSection, x: np.ndarray, y: np.ndarray, places: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """τ (points, plies, places, 2) and in-plane stresses (…, 3) of the first-order theory under sin αx sin αy: the
    difference of two waves over two."""
    k = np.pi / A
    out = []
    for sign, ky in ((0.5, -k), (-0.5, k)):
        p = first_order_bending(s, k, ky, places=places)
        th = k * x + ky * y
        out.append((sign * np.einsum("e,kpc->ekpc", -np.sin(th), _all(p, ("sxz", "syz"))),
                    sign * np.einsum("e,kpc->ekpc", np.cos(th), _all(p, ("sxx", "syy", "sxy")))))
    return out[0][0] + out[1][0], out[0][1] + out[1][1]


@pytest.mark.parametrize("slender", [5, 50])
@pytest.mark.parametrize("angles, kind", PLATES, ids=[str(p[0]) for p in PLATES])
def test_ls7_stresses_between_and_in_the_plies(angles: list[float], kind: str, slender: float) -> None:
    s, xi = section(angles, A / slender), np.linspace(-1, 1, 5)
    err = []
    for n in (8, 16, 32):
        mesh = surface(A, A, n, n)
        shell = LaminatedShell(mesh, s, held(mesh, CROSS if kind == "cross" else ANGLE))
        u = shell.solve(1.0, shell.surface_load(wave(A, A))).numpy()
        c = mesh.nodes[mesh.facets].mean(axis=1)
        tau, sig = _field(s, c[:, 0], c[:, 1], xi)
        got = shell.shear_stresses(u, list(xi))[0]
        ply = shell.ply_stresses(u)[0][:, 0]                                          # (ne, plies, 2, 3) in ply axes
        z = s.laminate
        turned = np.stack([np.einsum("ij,epj->epi", _turn(p.angle), ply[:, k]) for k, p in enumerate(z.plies)], 1)
        err.append((np.abs(got - tau).max() / np.abs(tau).max(),
                    np.abs(turned - sig[:, :, [0, -1]]).max() / np.abs(sig).max()))
    e = np.array(err)
    print(f"LS7 {angles} a/h {slender}: tau {e[:, 0]}, in-plane {e[:, 1]}")
    assert (e[2] <= [0.02, 0.005]).all() and math.log2(e[0, 1] / e[1, 1]) >= 1.8
    assert e[0, 0] / e[2, 0] >= 3.0


def _turn(angle: float) -> np.ndarray:
    """Global in-plane stresses from those in ply axes."""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    return np.array([[c * c, s * s, -2 * c * s], [s * s, c * c, 2 * c * s], [c * s, -c * s, c * c - s * s]])


# ------------------------------------------------------------------------------------------------- LS8 temperature
@pytest.mark.parametrize("dT0, dT1", [(100.0, 0.0), (0.0, 3000.0), (100.0, -2000.0)])
def test_ls8_temperature_of_a_free_unsymmetric_plate(dT0: float, dT1: float) -> None:
    s = section([0, 35, -60, 90], 0.02, alpha=(1e-7, 3e-5))
    mesh = surface(1.0, 0.7, 5, 4, 0.3)
    fixed = [6 * _corner(mesh, "left", "bottom") + c for c in range(5)] + \
        [6 * _corner(mesh, "right", "bottom") + 1]                                   # statically determined
    shell = LaminatedShell(mesh, s, fixed)
    u = shell.solve(1.0, shell.thermal_load(dT0, dT1)).numpy()
    e = s.strains(np.zeros(8), dT0, dT1)
    assert np.abs(shell.strains(u, "gauss") - e).max() <= 1e-8 * np.abs(e).max()
    assert np.abs(shell.resultants(u, dT0, dT1)[..., :6]).max() <= 1e-8 * np.abs(s.thermal(dT0, dT1)).max()
    got, clt = shell.ply_stresses(u, dT0, dT1)[0][:, 0], s.ply_stresses(e, dT0, dT1)
    assert np.abs(got - clt).max() <= 1e-7 * np.abs(clt).max()


# ------------------------------------------------------------------------------------------------- LS9 published shells
def scordelis_lo(n: int, move: float = 0.0, **kw: Any) -> float:
    """Quarter of the roof: vertical deflection in the middle of the free edge."""
    rng = np.random.default_rng(3)
    d = np.zeros((2, n + 1, n + 1))
    d[:, 1:-1, 1:-1] = move / n * rng.uniform(-1, 1, (2, n - 1, n - 1))

    def at(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        i, j = np.rint(s * n).astype(int), np.rint(t * n).astype(int)
        return np.deg2rad(40.0) * (s + d[0, j, i]), 25.0 * (t + d[1, j, i])

    mesh = parametric_surface(lambda s, t: (25 * np.sin(at(s, t)[0]), at(s, t)[1], 25 * np.cos(at(s, t)[0])), n, n,
                              lambda s, t: (np.sin(at(s, t)[0]), 0 * s, np.cos(at(s, t)[0])))
    fixed = held(mesh, {"left": (0, 4, 5), "top": (1, 3, 5), "bottom": (0, 2)})
    shell = LaminatedShell(mesh, LaminateSection.isotropic(4.32e8, 0.0, 0.25), fixed, axis=(0, 1, 0), **kw)
    u = shell.solve(1.0, shell.surface_load((0.0, 0.0, -90.0))).numpy()
    return float(-u[6 * _corner(mesh, "right", "top") + 2])


def hemisphere(n: int, move: float = 0.0, **kw: Any) -> float:
    """Quarter of the hemisphere with a hole of 18 degrees under four forces 2 (1 on the quarter model)."""
    rng = np.random.default_rng(3)
    d = np.zeros((2, n + 1, n + 1))
    d[:, 1:-1, 1:-1] = move / n * rng.uniform(-1, 1, (2, n - 1, n - 1))

    def at(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        i, j = np.rint(s * n).astype(int), np.rint(t * n).astype(int)
        th, ph = np.pi / 2 * (s + d[0, j, i]), np.deg2rad(72.0) * (t + d[1, j, i])
        return 10 * np.cos(ph) * np.cos(th), 10 * np.cos(ph) * np.sin(th), 10 * np.sin(ph)

    m = parametric_surface(at, n, n)
    mesh = ShellMesh(m.nodes, m.facets, m.node_sets, m.nodes / 10)
    a, b = _corner(mesh, "left", "bottom"), _corner(mesh, "right", "bottom")
    shell = LaminatedShell(mesh, LaminateSection.isotropic(6.825e7, 0.3, 0.04),
                           [*held(mesh, {"left": (1, 3, 5), "right": (0, 4, 5)}), 6 * a + 2], axis=(0, 0, 1), **kw)
    F = np.zeros(shell.ndof)
    F[6 * a], F[6 * b + 1] = 1.0, -1.0
    return float(shell.solve(1.0, F).numpy()[6 * a])


def twisted_beam(n: int, t: float, **kw: Any) -> tuple[float, float]:
    """Tip deflections under a unit force in the plane and across it."""
    mesh = parametric_surface(lambda s, r: (12 * s, 1.1 * (r - 0.5) * np.cos(np.pi / 2 * s),
                                            1.1 * (r - 0.5) * np.sin(np.pi / 2 * s)), 6 * n, n)
    shell = LaminatedShell(mesh, LaminateSection.isotropic(29e6, 0.22, t), held(mesh, {"left": tuple(range(6))}), **kw)
    tip = mesh.node_sets["right"]
    mid = int(tip[np.argmin(np.linalg.norm(mesh.nodes[tip][:, 1:], axis=1))])
    return tuple(float(shell.solve(1.0, shell.line_load(tip, f)).numpy()[6 * mid + c])                # type: ignore[return-value]
                 for f, c in (((0, 1.0, 0), 1), ((0, 0, 1.0), 2)))


def test_ls9a_scordelis_lo_roof() -> None:
    w = [scordelis_lo(n) for n in (16, 32, 64)]
    print("LS9a", w)
    assert abs(w[-1] / 0.3020 - 1) <= 0.005                                          # limit: Krysl 2022, 0.30200-0.30204


def test_ls9b_hemisphere() -> None:
    w = [hemisphere(n) for n in (16, 32, 64)]
    print("LS9b", w)
    assert abs(w[-1] / 0.093597 - 1) <= 0.005


@pytest.mark.parametrize("t, limits", [(0.32, (0.001754, 0.005424)), (0.0032, (0.001294e6, 0.005256e6))])
def test_ls9c_twisted_beam(t: float, limits: tuple[float, float]) -> None:
    w = twisted_beam(16, t)
    print("LS9c", t, [a / b for a, b in zip(w, limits, strict=True)])
    assert all(abs(a / b - 1) <= 0.005 for a, b in zip(w, limits, strict=True))


def test_ls9d_membrane_locking_of_distorted_elements() -> None:
    """The assumed membrane field must at least halve the error of the plain one on a distorted hemisphere."""
    plain, assumed = (abs(hemisphere(8, 0.25, membrane=m) / 0.093597 - 1) for m in ("bilinear", "mitc"))
    print("LS9d", plain, assumed)
    assert assumed <= 0.5 * plain and plain > 0.2


# ------------------------------------------------------------------------------------------------- LS10 NAFEMS R0031
def test_ls10a_nafems_laminated_strip() -> None:
    """R0031/1: three-point bending of [0/90/0/90/0/90/0]; targets 1.06 mm, 683.9 MPa, 4.1 MPa."""
    ply = ElasticTensor.orthotropic(1e5, 5e3, 5e3, 3e3, 3e3, 2e3, 0.4, 0.4, 0.3)
    s = LaminateSection(Laminate(tuple(Ply(ply, a, t) for a, t in
                                       zip([0, 90, 0, 90, 0, 90, 0], [.1, .1, .1, .4, .1, .1, .1], strict=True))))
    mesh = flat_rectangle(25.0, 5.0, 100, 20)                                        # quarter: support x = 10, load x = 25
    X = mesh.nodes
    support, middle = np.flatnonzero(np.abs(X[:, 0] - 10) < 1e-9), mesh.node_sets["right"]
    line = np.flatnonzero(np.abs(X[:, 1]) < 1e-9)
    fixed = [6 * int(k) + 2 for k in support] + [6 * int(k) + c for k in middle for c in (0, 4, 5)] + \
        [6 * int(k) + c for k in line for c in (1, 3, 5)]
    shell = LaminatedShell(mesh, s, fixed)
    u = shell.solve(1.0, shell.line_load(middle, (0, 0, -10.0 * 5 / 2))).numpy()
    c = X[mesh.facets].mean(axis=1)
    k = int(np.intersect1d(middle, line)[0])
    row = np.argsort(np.linalg.norm(c - [25, 0.125, 0], axis=1))[0]
    prev = np.argsort(np.linalg.norm(c - [24.625, 0.125, 0], axis=1))[0]
    e = shell.strains(u)[:, 0]
    at_e = e[row] + 0.5 * (e[row] - e[prev])                                         # linear to the middle line
    s11 = abs(s.ply_stresses(at_e)[0, 0, 0])
    between = np.argmin(np.linalg.norm(c - [17.5, 0.125, 0], axis=1))
    tau = abs(shell.shear_stresses(u)[0][between, 0, 2, 0])                          # top of the first ply
    print("LS10a", -u[6 * k + 2], s11, tau)
    assert abs(-u[6 * k + 2] / 1.06 - 1) <= 0.01 and abs(s11 / 683.9 - 1) <= 0.01 and abs(tau / 4.1 - 1) <= 0.015


def test_ls10b_nafems_sandwich() -> None:
    """R0031/3: square sandwich under pressure; targets 0.123 in, 34 449 psi, 13 390 psi (in the middle of the face)."""
    face = ElasticTensor.orthotropic(10e6, 4e6, 4e6, 1.875e6, 1.875e6, 1.875e6, 0.3, 0.3, 0.3)
    core = ElasticTensor.orthotropic(1.0, 1.0, 1.0, 1.0, 3e4, 1.2e4, 0.0, 0.0, 0.0)
    s = LaminateSection(Laminate((Ply(face, 0, 0.028), Ply(core, 0, 0.75), Ply(face, 0, 0.028))))
    mesh = flat_rectangle(5.0, 5.0, 24, 24)
    fixed = held(mesh, {"left": (1, 2, 3), "bottom": (0, 2, 4), "right": (0, 4, 5), "top": (1, 3, 5)})
    shell = LaminatedShell(mesh, s, fixed)
    u = shell.solve(1.0, shell.pressure_load(100.0)).numpy()
    w = u[6 * _corner(mesh, "right", "top") + 2]
    mid = shell.ply_stresses(u)[0][-1, 0, 2].mean(axis=0)                            # element next to the centre
    print("LS10b", w, mid)
    assert abs(w / 0.123 - 1) <= 0.01 and abs(mid[0] / 34449 - 1) <= 0.01 and abs(mid[1] / 13390 - 1) <= 0.01


# ------------------------------------------------------------------------------------------------- LS11 frequencies, buckling
@pytest.mark.parametrize("slender", [10, 100])
@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [0, 90]], ids=str)
def test_ls11a_frequencies(angles: list[float], slender: float) -> None:
    s = section(angles, A / slender, rho=2.0)
    assert s.mass is not None
    ref = np.sort(np.concatenate([cross_ply(s.matrix, A, A, m, n).frequencies(s.mass) for m in range(5) for n in range(5)
                                  if m or n]))[:4]                                   # with the modes in the plane
    err = []
    for n in (8, 16, 32):
        mesh = surface(A, A, n, n)
        w, _ = LaminatedShell(mesh, s, held(mesh, CROSS)).modes(4)
        err.append(np.abs(w / ref - 1))
    print("LS11a", angles, slender, *[np.round(e, 5) for e in err])
    assert err[2].max() <= 0.012 and np.log2(err[1] / err[2]).min() >= 1.8


@pytest.mark.parametrize("angles, slender", [
    ([0, 90, 90, 0], 10), ([0, 90, 90, 0], 100), ([0, 90], 10),
    pytest.param([0, 90], 100, marks=pytest.mark.xfail(
        strict=True, reason="pre-registered LS11b failed: order 1.13 of the third factor; modes (4,1) and (1,1) lie 2 % "
                            "apart and change places on coarse meshes, see LS11c"))], ids=str)
def test_ls11b_buckling_under_uniform_compression(angles: list[float], slender: float) -> None:
    s = section(angles, A / slender)
    ref = np.array(sorted(cross_ply(s.matrix, 2 * A, A, m, n).buckling(1.0, 0.0) for m in range(1, 7) for n in (1, 2, 3))[:3])
    err = []
    for n in (8, 16, 32):
        mesh = surface(2 * A, A, 2 * n, n)
        lam, _ = LaminatedShell(mesh, s, held(mesh, CROSS)).buckling(N=(-1.0, 0.0, 0.0), k=3)
        err.append(np.abs(lam / ref - 1))
    print("LS11b", angles, slender, *[np.round(e, 5) for e in err])
    assert err[2].max() <= 0.01 and np.log2(err[1] / err[2]).min() >= 1.8


@pytest.mark.parametrize("slender", [10, 100])
@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [0, 90]], ids=str)
def test_ls11c_every_buckling_mode_against_its_own_closed_form(angles: list[float], slender: float) -> None:
    """Post hoc: the mode is recognised by its shape, the first four closed forms are followed."""
    s = section(angles, A / slender)
    ref = {(m, n): cross_ply(s.matrix, 2 * A, A, m, n).buckling(1.0, 0.0) for m in range(1, 7) for n in (1, 2, 3)}
    first = sorted(ref, key=lambda k: ref[k])[:4]
    err: dict[tuple[int, int], list[float]] = {k: [] for k in first}
    for n in (16, 32):
        mesh = surface(2 * A, A, 2 * n, n)
        lam, mode = LaminatedShell(mesh, s, held(mesh, CROSS)).buckling(N=(-1.0, 0.0, 0.0), k=6)
        x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
        shapes = {k: np.sin(k[0] * np.pi * x / (2 * A)) * np.sin(k[1] * np.pi * y / A) for k in ref}
        for i in range(lam.size):
            w = mode[2::6, i]
            k = max(ref, key=lambda q: abs(w @ shapes[q]) / np.linalg.norm(shapes[q]))
            if k in err:
                err[k].append(abs(lam[i] / ref[k] - 1))
    print("LS11c", angles, slender, {k: np.round(v, 5) for k, v in err.items()})
    assert all(len(v) == 2 and v[1] <= 0.01 and math.log2(v[0] / v[1]) >= 1.8 for v in err.values())


# ------------------------------------------------------------------------------------------------- LS13 derivatives
def test_ls13_derivatives_in_angles_thicknesses_factors_and_loads() -> None:
    mesh = parametric_surface(lambda s, t: (2 * s + 0.6 * t, 1.0 * t, 0.2 * np.sin(np.pi * s) * t), 8, 4)
    shell = LaminatedShell(mesh, section([0, 45, -45, 90], 0.05), held(mesh, {"left": tuple(range(6))}))
    F0 = shell.line_load(mesh.node_sets["right"], (0.2, 0.1, 1.0))
    rng = np.random.default_rng(0)
    x = [torch.tensor(v, requires_grad=True) for v in (rng.uniform(-90, 90, (mesh.ne, 4)),
                                                       0.0125 * rng.uniform(0.7, 1.3, (mesh.ne, 4)),
                                                       rng.uniform(0.5, 1.5, mesh.ne), F0)]
    probe = torch.tensor(rng.normal(size=F0.shape) * np.abs(F0).max())

    def J(a: torch.Tensor, t: torch.Tensor, E: torch.Tensor, F: torch.Tensor) -> torch.Tensor:
        Qb, Gb = in_plane_transformed(PLY, a)
        u = shell.solve(E, F, section_matrix(Qb, Gb, t))
        gx, gy = shell.strain_gradients(u)
        tau = equilibrium_shear(Qb, t, gx, gy)
        return (u * probe).sum() + 1e-3 * (tau ** 2).sum()

    J(*x).backward()
    # steps after run 1: 3e-2 degrees and 3e-5 instead of 1e-4 and 1e-7, where rounding is 100 times the limit
    for i, (name, step) in enumerate((("angles", 3e-2), ("thicknesses", 3e-5), ("factors", 1e-3), ("loads", 3e-2))):
        d = torch.tensor(rng.normal(size=x[i].shape)) * step
        with torch.no_grad():
            at = [float(J(*[v + (e * d if k == i else 0) for k, v in enumerate(x)])) for e in (2, 1, -1, -2)]
        fd = (8 * (at[1] - at[2]) - (at[0] - at[3])) / 12                             # fourth order
        g = float((x[i].grad * d).sum())                                              # type: ignore[operator]
        print("LS13", name, g / fd - 1)
        assert abs(g / fd - 1) <= 1e-7


# ------------------------------------------------------------------------------------------------- LS15 drilling
@pytest.mark.parametrize("load", ["corner", "radial"])
@pytest.mark.parametrize("t", [0.01, 0.05])
def test_ls15_the_drilling_scale_does_not_matter(t: float, load: str) -> None:
    """Post hoc: the segment, the loads and the limit of DR1 (test_shell_drilling.py), where the shell of flat facets
    fails with 0.6 to 21 % between scales of 1e-4 and 1e-2."""
    mesh = cylinder_surface(1.0, 1.0, 16, 12, angle=np.pi / 2)
    fixed = (6 * np.arange(17)[:, None] + np.arange(6)).ravel()
    F = np.zeros(6 * mesh.nn)
    if load == "corner":
        F[6 * (mesh.nn - 1) + 2] = 1.0
    else:
        k = 8 + 17 * 12
        F[6 * k:6 * k + 2] = -mesh.nodes[k, :2] / np.linalg.norm(mesh.nodes[k, :2])
    c = {d: float(F @ LaminatedShell(mesh, LaminateSection.isotropic(1.0, 0.3, t), fixed, axis=(0, 0, 1),
                                     drill=d).solve(1.0, F).numpy()) for d in (1e-4, 1e-3, 1e-2)}
    spread = abs(c[1e-4] - c[1e-2]) / c[1e-3]
    print("LS15", t, load, c, spread)
    assert spread <= 1e-2


# ------------------------------------------------------------------------------------------------- LS14 refusals
def test_ls14_refusals() -> None:
    mesh, s = flat_rectangle(1.0, 1.0, 2, 2), section([0, 90], 0.01)
    for kw, word in (({"shear": "reduced"}, "shear"), ({"membrane": "x"}, "membrane"), ({"directors": "x"}, "directors"),
                     ({"axis": (0, 0, 1)}, "normal to the surface"), ({"drill": -1.0}, "drill"),
                     ({"section_of": [0, 0, 0, 1]}, "section_of"), ({"fixed": [999]}, "out of range")):
        with pytest.raises(ValueError, match=word):
            LaminatedShell(mesh, s, **kw)
    with pytest.raises(TypeError):
        LaminatedShell(mesh, "steel")                                                 # type: ignore[arg-type]
    shell = LaminatedShell(mesh, section([0, 90], 0.01, rho=None), held(mesh, {"left": tuple(range(6))}))
    with pytest.raises(ValueError, match="density"):
        shell.mass_matrix()
    with pytest.raises(ValueError, match="either the load F or the membrane state"):
        shell.buckling()
    with pytest.raises(ValueError, match="finite numbers"):
        shell.solve(1.0, np.full(shell.ndof, np.nan))
    with pytest.raises(ValueError, match="sections must be"):
        shell.solve(1.0, np.zeros(shell.ndof), np.eye(8))
    with pytest.raises(ValueError, match="symmetric about their own plane"):
        skew = np.asarray(PLY.stiffness(), float).copy()
        skew[0, 4] = skew[4, 0] = 0.1
        LaminateSection(Laminate.from_angles(ElasticTensor(skew), [0], 1.0))
    with pytest.raises(ValueError, match="finite period"):
        elasticity_bending(Laminate.from_angles(PLY, [0], 1.0), 0.0, 0.0)
    turned = ShellMesh(mesh.nodes, mesh.facets, mesh.node_sets, -np.tile([0.0, 0.0, 1.0], (mesh.nn, 1)))
    with pytest.raises(ValueError, match="against the numbering"):
        corner_directors(turned)


def test_ls14_a_folded_plate_keeps_its_edge() -> None:
    """Two plates at a right angle: with the limit of 30 degrees each keeps its own normal at the common edge."""
    X = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [1, 0, 1], [1, 1, 1]], float)
    mesh = ShellMesh(X, np.array([[0, 1, 2, 3], [1, 4, 5, 2]]), {})
    d = corner_directors(mesh)
    assert np.allclose(d[0], [0, 0, 1]) and np.allclose(d[1], [-1, 0, 0])
    joined = corner_directors(mesh, crease=120.0)
    assert np.allclose(joined[0, 1], np.array([-1, 0, 1]) / math.sqrt(2)) and np.allclose(joined[0, 0], [0, 0, 1])
