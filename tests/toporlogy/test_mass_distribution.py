"""Mass distributions, principal axes and balance (docs/foundations/prereg/DY1_mass_distribution.md)."""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
import torch

import toporlogy as T
from toporlogy.core.mass_properties import (MassDistribution, grid_moments, mass_properties, point_masses, polyhedron_mass,
                                            principal_axes, principal_rates)
from toporlogy.core.tensor import random_rotations, rotation_from_rotvec, rotvec_from_rotation
from toporlogy.fem.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.reference import get
from toporlogy.optimization.mass_responses import AxisTilt, CentreOfMass, InertiaComponent, SpinStability
from toporlogy.optimization.mesh_study import MeshDomain
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.shell_study import ShellDomain


def rel(a: Any, b: Any) -> float:
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.abs(a - b).max() / max(float(np.abs(b).max()), 1e-300))


def hull(V: np.ndarray) -> np.ndarray:
    """Triangles of a convex polyhedron, seen from outside counter-clockwise."""
    from scipy.spatial import ConvexHull
    h = ConvexHull(V)
    F, n = h.simplices.copy(), h.equations[:, :3]
    flip = np.einsum("fi,fi->f", np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), n) < 0
    F[flip] = F[flip][:, ::-1]
    return F


def revolved(rz: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Closed surface of a profile (r, z) from the lower to the upper pole (r = 0 at both), n points around."""
    t = 2 * np.pi * np.arange(n) / n
    rings = [np.column_stack([r * np.cos(t), r * np.sin(t), np.full(n, z)]) for r, z in rz[1:-1]]
    V = np.vstack([[[0, 0, rz[0, 1]]], *rings, [[0, 0, rz[-1, 1]]]])
    a, b, F = np.arange(n), (np.arange(n) + 1) % n, []
    F.append(np.column_stack([np.zeros(n, int), 1 + b, 1 + a]))
    for k in range(len(rings) - 1):
        o = 1 + k * n
        F += [np.column_stack([o + a, o + b, o + n + b]), np.column_stack([o + a, o + n + b, o + n + a])]
    o = 1 + (len(rings) - 1) * n
    F.append(np.column_stack([o + a, o + b, np.full(n, len(V) - 1)]))
    return V, np.vstack(F)


def torus(R: float, r: float, n: int, m: int) -> tuple[np.ndarray, np.ndarray]:
    u, v = (2 * np.pi * np.arange(k) / k for k in (n, m))
    U, W = np.meshgrid(u, v, indexing="ij")
    V = np.stack([(R + r * np.cos(W)) * np.cos(U), (R + r * np.cos(W)) * np.sin(U), r * np.sin(W)], -1).reshape(-1, 3)
    i, j = (q.ravel() for q in np.meshgrid(np.arange(n), np.arange(m), indexing="ij"))
    i1, j1 = (i + 1) % n, (j + 1) % m
    a, b, c, d = i * m + j, i1 * m + j, i1 * m + j1, i * m + j1
    return V, np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])


def cloud(rng: np.random.Generator, n: int = 40) -> MassDistribution:
    return point_masses(rng.uniform(0.1, 2.0, n), rng.normal(size=(n, 3)) * [1.0, 2.0, 0.5] + rng.normal(size=3))


def test_dm1_polyhedra_in_closed_form() -> None:
    """Box, tetrahedron, octahedron and a prism with seven sides, moved and turned, against their formulas."""
    rng, err = np.random.default_rng(1), {}
    a, b, c = 2.0, 0.7, 0.31
    e = 1.3
    n, R, H = 7, 0.9, 2.1
    t = 2 * np.pi * np.arange(n) / n
    ring = np.column_stack([R * np.cos(t), R * np.sin(t)])
    area, k = 0.5 * n * R * R * np.sin(2 * np.pi / n), 2 + np.cos(2 * np.pi / n)
    tet = e / np.sqrt(8) * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1.0]])
    octa = e / np.sqrt(2) * np.vstack([np.eye(3), -np.eye(3)])
    bodies = {
        "box": (np.array([[x, y, z] for x in (0, a) for y in (0, b) for z in (0, c)]) - [a / 2, b / 2, c / 2], a * b * c,
                np.diag([b * b + c * c, a * a + c * c, a * a + b * b]) / 12),
        "tetrahedron": (tet, e ** 3 / (6 * np.sqrt(2)), np.eye(3) * e * e / 20),
        "octahedron": (octa, np.sqrt(2) / 3 * e ** 3, np.eye(3) * e * e / 10),
        "prism": (np.vstack([np.column_stack([ring, np.full(n, s * H / 2)]) for s in (-1, 1)]), area * H,
                  np.diag([R * R * k / 12 + H * H / 12] * 2 + [R * R * k / 6]))}
    for name, (V, vol, J) in bodies.items():
        Q, s = random_rotations(1, rng)[0], rng.normal(size=3)
        got = polyhedron_mass(V @ Q.T + s, hull(V), 3.0)
        err[name] = max(rel(got.mass, 3 * vol), rel(got.centre, s), rel(got.inertia, 3 * vol * Q @ J @ Q.T))
    print("DM1", err)
    assert max(err.values()) <= 1e-13


def test_dm1b_smooth_bodies_at_second_order() -> None:
    """Sphere, cylinder, cone and torus from finer and finer surfaces."""
    def sphere(n: int) -> tuple[np.ndarray, np.ndarray]:
        s = np.linspace(-np.pi / 2, np.pi / 2, n // 2 + 1)
        return revolved(np.column_stack([np.where(np.abs(np.abs(s) - np.pi / 2) < 1e-12, 0, 1.5 * np.cos(s)), 1.5 * np.sin(s)]), n)
    r, h = 0.8, 2.5
    want: dict[str, tuple[Callable[[int], tuple[np.ndarray, np.ndarray]], float, float, float]] = {
        # radii of gyration squared about the axis and across it, height of the centre
        "sphere": (sphere, 0.4 * 1.5 ** 2, 0.4 * 1.5 ** 2, 0.0),
        "cylinder": (lambda n: revolved(np.array([[0, 0], [r, 0], [r, h], [0, h]]), n), r * r / 2, r * r / 4 + h * h / 12, h / 2),
        "cone": (lambda n: revolved(np.array([[0, 0], [r, 0], [0, h]]), n), 0.3 * r * r, 3 / 80 * (4 * r * r + h * h), h / 4),
        "torus": (lambda n: torus(2.0, 0.5, 2 * n, n), 4 + 0.75 * 0.25, (4 * 4 + 5 * 0.25) / 8, 0.0)}
    orders, last = {}, {}
    for name, (make, ka, kt, zc) in want.items():
        e = []
        for n in (24, 48, 96):
            d = polyhedron_mass(*make(n))
            e.append(rel(np.diag(d.inertia) / d.mass, [kt, kt, ka]))
            assert abs(d.centre[2] - zc) <= 1e-12 * max(1.0, h) and np.abs(d.centre[:2]).max() <= 1e-13
        orders[name], last[name] = np.log2(np.array(e[:-1]) / e[1:]), e[-1]
    print("DM1b orders", orders, "last error", last)
    assert all(o.min() >= 1.9 and o.max() <= 2.1 for o in orders.values()) and max(last.values()) <= 5e-3


def test_dm2_a_body_far_from_the_origin() -> None:
    """Shifted by a million times its size; control: moments about the origin, moved by the parallel axis theorem."""
    V, F = torus(1.0, 0.3, 40, 20)
    here, far = polyhedron_mass(V, F), np.array([1e6, -2e6, 5e5])
    there = polyhedron_mass(V + far, F)
    p, q, r = ((V + far)[F[:, k]] for k in range(3))
    vol = np.einsum("ni,ni->n", p, np.cross(q, r)) / 6
    s = p + q + r
    m, c = vol.sum(), vol @ s / (4 * vol.sum())
    S = sum((vol[:, None] * t).T @ t for t in (p, q, r, s)) / 20 - m * np.outer(c, c)
    naive = rel(np.trace(S) * np.eye(3) - S, here.inertia)
    x, w = np.random.default_rng(0).normal(size=(500, 3)), np.random.default_rng(1).uniform(size=500)
    cl = rel(point_masses(w, x + far).inertia, point_masses(w, x).inertia)
    print("DM2 surface", rel(there.inertia, here.inertia), "points", cl, "centre", np.abs(there.centre - here.centre - far).max(), "control", naive)
    assert rel(there.inertia, here.inertia) <= 1e-9 and cl <= 1e-9 and np.abs(there.centre - here.centre - far).max() <= 1e-9
    assert naive >= 1e-3


def test_dm3_sums_motions_and_momentum() -> None:
    rng, err = np.random.default_rng(3), {}
    m, x = rng.uniform(0.1, 3.0, 300), rng.normal(size=(300, 3)) * [3.0, 1.0, 0.2] + [4.0, -2.0, 1.0]
    whole = point_masses(m, x)
    parts = [point_masses(m[i], x[i]) for i in np.array_split(rng.permutation(300), 5)]
    total = parts[3] + parts[0] + parts[4] + parts[1] + parts[2]
    err["sum"] = max(rel(total.mass, whole.mass), rel(total.centre, whole.centre), rel(total.second, whole.second))
    left = whole.without(parts[2])
    keep = parts[0] + parts[1] + parts[3] + parts[4]
    err["part removed"] = max(rel(left.centre, keep.centre), rel(left.second, keep.second))
    R, t, o = random_rotations(1, rng)[0], rng.normal(size=3), rng.normal(size=3)
    moved = point_masses(m, x @ R.T + t)
    err["motion"] = max(rel(whole.moved(R, t).centre, moved.centre), rel(whole.moved(R, t).inertia, moved.inertia))
    v, w = rng.normal(size=3), rng.normal(size=3)
    y = x - o
    vel = v + np.cross(w, y)
    P, L = m @ vel, (m[:, None] * np.cross(y, vel)).sum(0)
    err["momentum"] = rel(whole.spatial(o) @ np.r_[v, w], np.r_[P, L])
    err["energy"] = rel(np.r_[v, w] @ whole.spatial(o) @ np.r_[v, w], m @ (vel ** 2).sum(1))
    a = np.array([1.0, 2.0, -0.5])
    u = a / np.linalg.norm(a)
    err["moment about a line"] = rel(whole.moment(a, o), m @ ((y ** 2).sum(1) - (y @ u) ** 2))
    own = np.array([np.diag([1.0, 2.0, 2.5]), np.eye(3)])
    two = point_masses([2.0, 1.0], [[0, 0, 0], [0, 0, 3.0]], own)
    err["own inertia"] = rel(two.inertia, own.sum(0) + 2 / 3 * 9 * np.diag([1, 1, 0]))
    err["from inertia"] = rel(MassDistribution.from_inertia(whole.mass, whole.centre, whole.inertia).second, whole.second)
    print("DM3", err)
    assert max(err.values()) <= 1e-12


def test_dm4_what_can_exist() -> None:
    """Second moment >= 0, triangle inequalities and pseudo-inertia >= 0 decide alike; every cloud of masses passes."""
    rng, count = np.random.default_rng(4), np.zeros(2, int)
    for _ in range(2000):
        Q = random_rotations(1, rng)[0]
        d = MassDistribution(1.0, rng.normal(size=3), Q @ np.diag(rng.uniform(-0.3, 1.0, 3)) @ Q.T)
        J = d.principal.moments
        triangle = J[0] + J[1] >= J[2] * (1 - 1e-12)
        w = np.linalg.eigvalsh(d.pseudo_inertia([0.3, 0.1, -1.0]))
        assert d.realizable() == triangle == bool(w[0] >= -1e-12 * w[-1])
        count[int(triangle)] += 1
    for k in range(200):
        assert cloud(rng, 1 + k % 5).realizable()
    assert not MassDistribution.from_inertia(1.0, [0, 0, 0], np.diag([1.0, 1.0, 3.0])).realizable()
    assert not MassDistribution(-1.0, [0, 0, 0], np.eye(3)).realizable()
    print("DM4 not possible, possible:", count)
    assert count.min() >= 200


def test_dm5_axes_and_how_well_they_are_known() -> None:
    rng, err, ratio = np.random.default_rng(5), 0.0, []
    for _ in range(300):
        J, Q = np.sort(rng.uniform(1.0, 2.0, 3)), random_rotations(1, rng)[0]
        p = principal_axes(Q @ np.diag(J) @ Q.T)
        gap = min(J[1] - J[0], J[2] - J[1])
        off = max(np.linalg.norm(np.cross(p.axes[:, i], Q[:, i])) for i in range(3))
        err = max(err, rel(p.moments, J), off * gap / J[2])
        assert np.linalg.det(p.axes) == pytest.approx(1.0, abs=1e-14) and p.kind == "asymmetric"
        E = rng.normal(size=(3, 3))
        E = 0.5 * (E + E.T)
        E *= rng.uniform(0.01, 0.5) * gap / np.linalg.norm(E, 2)
        q = principal_axes(Q @ np.diag(J) @ Q.T + E)
        ang = np.array([np.arcsin(min(1.0, np.linalg.norm(np.cross(p.axes[:, i], q.axes[:, i])))) for i in range(3)])
        bound = p.uncertainty(float(np.linalg.norm(E, 2)))
        assert (ang <= bound + 1e-12).all()
        ratio.append((ang / bound).max())
    print("DM5 error", err, "largest angle over its bound", max(ratio))
    assert err <= 2e-15 * 10 and max(ratio) >= 0.3
    Q = random_rotations(1, rng)[0]
    c = principal_axes(Q @ np.diag([2.0, 2.0, 1.0]) @ Q.T)
    assert c.kind == "axisymmetric" and c.groups == ((0,), (1, 2)) and np.abs(c.direction(0) @ Q[:, 2]) == pytest.approx(1.0, abs=1e-14)
    with pytest.raises(ValueError, match="no axis of its own"):
        c.direction(1)
    assert c.uncertainty(1e-9)[1] == pytest.approx(np.pi / 2) and c.uncertainty(1e-9)[0] <= 3e-9
    assert c.tilt(Q @ [1.0, 1.0, 0.0]) <= 1e-14 and c.tilt(Q @ [0.1, 0.0, 1.0]) == pytest.approx(np.arctan(0.1), rel=1e-12)
    b = principal_axes(3.0 * np.eye(3))
    assert b.kind == "spherical" and b.tilt([1.0, 2.0, 3.0]) <= 1e-15


def test_dm6_derivatives_of_moments_and_axes() -> None:
    rng, err = np.random.default_rng(6), {"moments": 0.0, "axes": 0.0, "repeated": 0.0}

    def at(J: np.ndarray, D: np.ndarray, h: float) -> np.ndarray:                                    # 4th order difference
        f = [principal_axes(J + k * h * D) for k in (-2, -1, 1, 2)]
        return np.asarray((f[0].moments - 8 * f[1].moments + 8 * f[2].moments - f[3].moments) / (12 * h))
    for _ in range(50):
        Q, D = random_rotations(1, rng)[0], rng.normal(size=(3, 3))
        J, D = Q @ np.diag([1.0, 1.7, 2.3]) @ Q.T, D + D.T
        rates, om = principal_rates(J, D)
        err["moments"] = max(err["moments"], rel(rates, at(J, D, 1e-3)))
        h, A = 1e-5, principal_axes(J).axes
        turn = []
        for s in (1, -1):
            B = principal_axes(J + s * h * D).axes
            turn.append(rotvec_from_rotation(A.T @ (B * np.sign(np.einsum("ij,ij->j", A, B)))))
        err["axes"] = max(err["axes"], rel(om, (turn[0] - turn[1]) / (2 * h)))
        K = Q @ np.diag([1.0, 2.0, 2.0]) @ Q.T
        one_sided = np.linalg.eigvalsh((Q.T @ D @ Q)[1:, 1:])
        got = (principal_axes(K + 1e-7 * D).moments - principal_axes(K).moments) / 1e-7
        err["repeated"] = max(err["repeated"], rel(got[1:], one_sided))
        with pytest.raises(ValueError, match="no derivative"):
            principal_rates(K, D)
    same = principal_rates(np.diag([1.0, 2.0, 2.0]), np.diag([0.5, 0.3, 0.3]))
    print("DM6", err)
    assert err["moments"] <= 1e-8 and err["axes"] <= 1e-7 and err["repeated"] <= 1e-5
    assert np.allclose(same[0], [0.5, 0.3, 0.3], atol=1e-15) and np.abs(same[1]).max() == 0.0


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_dm7_cells_against_their_boundary(element: str) -> None:
    """Distorted and, for quadratic elements, curved meshes: the sum over the cells against integrals over the boundary."""
    flat = element in ("T3", "T6", "Q4", "Q9")
    m = rectangle(4, 3, 2.0, 1.0, element) if flat else box(3, 2, 2, 1.5, 1.0, 0.8, element)
    m = perturb(m, 0.15, seed=2, curved=0.02 if element in ("T6", "Q9", "T10") else 0.0)
    if element in ("T6", "Q9", "T10"):                                        # a boundary that is curved too
        m = Mesh(m.points + 0.03 * np.sin(2.0 * m.points[:, ::-1]), m.cells, element)
    dim, t = m.dim, 0.3 if flat else 1.0
    mom = kn.cell_moments(m.ref, m.cell_points(), t)
    got = point_masses(mom.volume, mom.centre)
    got = MassDistribution(got.mass, got.centre, got.second + np.einsum("e,eij->ij", mom.volume, mom.second))
    f = m.boundary_facets()
    g = kn.facet_geometry(get(m.ref.facet_element), m.points[m.facet_nodes(f)], m.cell_centroids()[f[:, 0]], 12)
    x, flux = g.x.reshape(-1, dim), (np.einsum("fqi,fqi->fq", g.x, g.normal) * g.dS).ravel() * t
    M = flux.sum() / dim
    first = flux @ x / (dim + 1)
    second = (flux[:, None] * x).T @ x / (dim + 2)
    c = first / M
    S = np.zeros((3, 3))
    S[:dim, :dim] = second - M * np.outer(c, c)
    if flat:
        S[2, 2] = M * t * t / 12
    err = max(rel(got.mass, M), rel(got.centre[:dim], c), rel(got.second, S))
    print("DM7", element, err)
    assert err <= 1e-12


def old_formula(d: T.Domain, x: np.ndarray, rho0: float) -> tuple[float, np.ndarray, np.ndarray]:
    """Mass, centre and inertia element by element, as the grid function computed them before this slice."""
    M, first, parts = 0.0, np.zeros(3), []
    s = np.array([d.h, d.h, d.h if d.dim == 3 else d.thickness])
    for e in np.argwhere(d.active & ~d.void):
        m = rho0 * x[tuple(e)] * d.frac[tuple(e)] * np.prod(s)
        c = np.zeros(3)
        c[:d.dim] = d.origin + d.h * (e + 0.5)
        M, first = M + m, first + m * c
        parts.append((m, c))
    cm, I = first / M, np.zeros((3, 3))
    for m, c in parts:
        r = c - cm
        I += m * (np.diag([s[1] ** 2 + s[2] ** 2, s[0] ** 2 + s[2] ** 2, s[0] ** 2 + s[1] ** 2]) / 12 + r @ r * np.eye(3) - np.outer(r, r))
    return M, cm, I


def test_dm8_designs_on_grid_and_mesh() -> None:
    rng, err = np.random.default_rng(8), {}
    for shape in ((7, 5), (5, 4, 3)):
        frac, void = rng.uniform(0.0, 1.0, shape), rng.uniform(size=shape) < 0.1
        frac[frac < 0.15] = 0.0
        d = T.Domain(shape, 0.4, origin=[3.0, -1.0, 7.0][:len(shape)], frac=frac, void=void, thickness=0.2 if len(shape) == 2 else 1.0)
        x = rng.uniform(size=shape)
        want, got = old_formula(d, x, 2.7), mass_properties(d, x, 2.7)
        err[f"grid {len(shape)}-D"] = max(rel(got.mass, want[0]), rel(got.centre, want[1]), rel(got.inertia, want[2]))
        gear = point_masses([3.0, 1.0], [[0.0, 0.0, 1.0], [5.0, 1.0, 0.0]], np.array([np.diag([1.0, 2.0, 2.0]), np.eye(3)]))
        both = MassDistribution.from_inertia(want[0], want[1], want[2]) + gear
        q = mass_properties(d, x, 2.7, fixed=gear)
        o = np.array([1.0, 2.0, 0.5])
        err[f"with equipment {len(shape)}-D"] = max(rel(q.mass, both.mass), rel(q.centre, both.centre), rel(q.inertia, both.inertia),
                                                   rel(mass_properties(d, x, 2.7, about=o, fixed=gear).inertia, both.inertia_about(o)))
    d = T.Domain((5, 4, 3), 0.4)
    m = Mesh.from_domain(d)
    x = rng.uniform(size=d.ne)
    a = grid_moments(d).properties(x)
    b = kn.cell_moments(m.ref, m.cell_points()).properties(x)
    err["mesh of the grid"] = max(rel(b.mass, a.mass), rel(b.centre, a.centre), rel(b.inertia, a.inertia))
    print("DM8", err)
    assert max(err.values()) <= 1e-12


def test_dm9_balance_in_two_planes() -> None:
    """Corrections turn any axis into a central principal axis; the bearing forces are those of the turning masses; control:
    a correction of the static part alone leaves the couple."""
    rng, err, control = np.random.default_rng(9), np.zeros(4), []
    for _ in range(50):
        m, x = rng.uniform(0.1, 1.0, 30), rng.normal(size=(30, 3))
        p, a = rng.normal(size=3), rng.normal(size=3)
        body, u = point_masses(m, x), a / np.linalg.norm(a)
        z1, z2, speed = -1.5, 2.0, 40.0
        U = body.unbalance(p, a)
        y = x - p
        across = y - np.outer(y @ u, u)
        err[0] = max(err[0], rel(U.static, m @ across), rel(U.couple, (m * (y @ u)) @ across))
        c1, c2 = U.corrections(z1, z2)
        trim = [MassDistribution(0.01, p + z * u + c / 0.01, np.zeros((3, 3))) for z, c in ((z1, c1), (z2, c2))]
        fixed = body + trim[0] + trim[1]
        left = fixed.unbalance(p, a)
        size = float(np.abs(U.static).max() + np.abs(U.couple).max())
        err[1] = max(err[1], (np.abs(left.static).max() + np.abs(left.couple).max()) / size)
        r = fixed.centre - p
        err[2] = max(err[2], float(np.linalg.norm(np.cross(u, r))), fixed.principal.tilt(a))
        f1, f2 = U.bearing_forces(speed, z1, z2)
        acc = -speed ** 2 * across
        err[3] = max(err[3], rel(f1 + f2, m @ acc), rel(np.cross(z1 * u, f1) + np.cross(z2 * u, f2), (m[:, None] * np.cross(y, acc)).sum(0)))
        once = body + MassDistribution(0.01, p - U.static / 0.01, np.zeros((3, 3)))
        control.append(np.abs(once.unbalance(p, a).couple).max() / np.abs(U.couple).max())
    print("DM9 against sums, left over, axis, bearings", err, "control", np.median(control))
    assert err[0] <= 1e-12 and err[1] <= 1e-12 and err[2] <= 1e-10 and err[3] <= 1e-11 and np.median(control) >= 0.1


def _context(domain: Any, x: torch.Tensor) -> EvalContext:
    return EvalContext(domain=domain, xphys=x, E=x, U=None, F=None)


def test_dm10_responses_and_their_derivatives() -> None:
    """Centre, inertia, spin and tilt with equipment on a grid and a mesh; the last two against the exact axes."""
    rng, err, torch_x = np.random.default_rng(10), {}, None
    grid = T.Domain((6, 5, 4), 0.5)
    mesh = MeshDomain(perturb(box(3, 3, 2, 2.0, 1.5, 1.0, "T4"), 0.1, seed=1))
    gear = point_masses([4.0], [[1.2, 0.9, 2.5]], np.array([np.diag([0.2, 0.3, 0.4])]))
    for name, d in (("grid", grid), ("mesh", mesh)):
        x0 = rng.uniform(0.2, 1.0, d.shape)
        mom = grid_moments(grid) if name == "grid" else kn.cell_moments(mesh.mesh.ref, mesh.mesh.cell_points())
        for r in (CentreOfMass("y", 2.0, gear), InertiaComponent("x", "z", 2.0, fixed=gear), SpinStability("z", 2.0, gear), AxisTilt("z", 2.0, gear)):
            torch_x = torch.tensor(x0, requires_grad=True)
            v = r(_context(d, torch_x))
            v.backward()
            D = rng.normal(size=d.shape)
            f = [float(r(_context(d, torch.tensor(x0 + k * 1e-3 * D)))) for k in (-2, -1, 1, 2)]
            fd = (f[0] - 8 * f[1] + 8 * f[2] - f[3]) / 12e-3
            err[f"{name} {r.name}"] = abs(float((torch_x.grad.numpy() * D).sum()) / fd - 1)                    # type: ignore[union-attr]
        J = np.asarray(mom.properties(2.0 * x0.reshape(-1), fixed=gear).inertia)
        spin = float(SpinStability("z", 2.0, gear)(_context(d, torch.tensor(x0))))
        assert 0.0 <= spin - np.linalg.eigvalsh(J[:2, :2])[1] / J[2, 2] <= 1e-4
        p = principal_axes(J)
        near = int(np.argmax(np.abs(p.axes[2])))
        exact = float(np.arccos(min(1.0, abs(p.axes[2, near]))))
        tilt = float(AxisTilt("z", 2.0, gear)(_context(d, torch.tensor(x0))))
        print("DM10", name, "tilt", tilt, "exact", exact)
        assert abs(tilt - exact) <= 3 * exact ** 2 + 1e-5
    print("DM10", err)
    assert max(err.values()) <= 1e-7


def test_dm10b_tilt_to_third_order() -> None:
    """Written after the first run: the formula ½ arctan 2|q| against the exact axis for small and large tilts."""
    rng, small, large = np.random.default_rng(12), 0.0, 0.0
    d = T.Domain((1, 1, 1), 1.0)
    one = torch.ones(d.shape, dtype=torch.float64)
    for k in range(400):
        J = np.diag([*rng.uniform(1.0, 1.5, 2), 2.2 if k % 2 else 0.4])                                     # largest or smallest
        w = rng.normal(size=3) * [1, 1, 0]
        t = rng.uniform(0.0, 0.1 if k < 200 else 0.7)
        R = rotation_from_rotvec(t * w / np.linalg.norm(w))
        body = MassDistribution.from_inertia(1e9, [0.5, 0.5, 0.5], 1e9 * R @ J @ R.T)                      # the voxel weighs nothing
        p = body.principal
        exact = float(np.arccos(min(1.0, np.abs(p.axes[2]).max())))
        got = float(AxisTilt("z", 1.0, body, smooth=1e-12)(_context(d, one)))
        if t <= 0.1:
            small = max(small, abs(got - exact) / max(exact, 1e-3) ** 3)
        large = max(large, abs(got - exact))
    print("DM10b error over θ³", small, "largest error (rad) up to 40 degrees", large)
    assert small <= 3.0 and large <= 0.2


def test_dm11_from_a_file() -> None:
    """The responses with equipment from YAML have the values of the Python ones; units reach masses and positions."""
    from toporlogy.configuration.build import build
    from toporlogy.configuration.registry import ConfigError
    from toporlogy.configuration.resolve import resolve
    base: dict[str, Any] = {
        "name": "platform", "units": {"length": "mm", "force": "N"}, "domain": {"type": "box", "shape": [8, 6, 2], "h": 10.0},
        "material": {"E0": "70 GPa", "nu": 0.33, "rho": "2700 kg/m^3"},
        "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
        "load_cases": [{"name": "a", "loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"}, "force": [0, 0, -1]}]}],
        "chain": [{"type": "density_filter", "rmin": 1.5}], "optimizer": {"type": "mma"}, "run": {"max_iter": 3},
        "constraints": [{"response": "volume", "upper": 0.5}]
        + [{"response": {"type": t, **k, "masses": ["0.2 kg"], "positions": [["2 cm", 10, 30]]}, "upper": u}
           for t, k, u in (("centre_of_mass", {"axis": "x"}, 45.0), ("inertia", {"i": "x", "j": "z"}, 1.0), ("spin_stability", {}, 1.5), ("axis_tilt", {}, 1.0))]}
    study = build(resolve(base)).study
    ev = study.evaluate(np.full(study.domain.n_design, 0.5))
    d = study.domain
    gear = point_masses([0.2e-3], [[20.0, 10.0, 30.0]])                                                  # t, mm, s
    q = mass_properties(d, np.full(d.shape, 0.5), 2.7e-9, fixed=gear)
    J = np.asarray(q.inertia)
    want = [q.centre[0], J[0, 2], np.linalg.eigvalsh(J[:2, :2])[1] / J[2, 2]]
    got = [v for k, v in ev.values.items() if not k.startswith(("volume", "compliance"))]
    print("DM11", ev.values, want)
    assert rel(got[0], want[0]) <= 1e-9 and rel(got[1], want[1]) <= 1e-9 and abs(got[2] - want[2]) <= 1e-4
    bad = dict(base, constraints=[{"response": {"type": "centre_of_mass", "masses": [1.0]}, "upper": 1.0}])
    with pytest.raises(ConfigError, match="1 masses for 0 positions"):
        build(resolve(bad))


def test_dm13_report_of_the_finished_part(tmp_path: Any) -> None:
    """Written after the first run, with the step ``mass_properties``: design, design cut at one half and finished
    surface in one table; the surface against its own volume; equipment on the axis stays there."""
    from toporlogy.configuration.build import build
    from toporlogy.configuration.resolve import resolve
    gear = {"masses": [900.0], "positions": [[12.0, 4.0, 10.0]]}
    st = build(resolve({
        "name": "bracket", "domain": {"type": "box", "shape": [24, 8, 8], "h": 1.0}, "material": {"nu": 0.3, "rho": 2.0},
        "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
        "load_cases": [{"name": "a", "loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"}, "force": [0, 0, -1]}]}],
        "chain": [{"type": "density_filter", "rmin": 1.5}, {"type": "heaviside_projection", "beta": 4.0}], "constraints": [{"response": "volume", "upper": 0.5}],
        "run": {"max_iter": 12}, "post": ["finalize", {"type": "mass_properties", "axis": "z", **gear}]}))
    res = st.study.run(max_iter=12)
    st.post[0][1](res, st.study, tmp_path)
    out = st.post[1][1](res, st.study, tmp_path)
    d, c, f = out["density"], out["cut"], out["surface"]
    print("DM13", out["summary"], {k: (round(v["structure"], 1), np.round(v["centre"], 3).tolist(), round(v["tilt_deg"], 3)) for k, v in (("density", d), ("cut", c), ("surface", f))})
    whole = mass_properties(st.study.domain, res.xphys, 2.0, fixed=point_masses(gear["masses"], gear["positions"]))
    assert rel(d["mass"], whole.mass) <= 1e-12 and rel(d["inertia"], whole.inertia) <= 1e-12
    assert d["structure"] == pytest.approx(2.0 * res.xphys.sum(), rel=1e-12)
    assert abs(f["structure"] / d["structure"] - 1) <= 0.05 and np.abs(np.subtract(f["centre"], d["centre"])).max() <= 0.5
    assert d["spin"] == "does not stay" and (tmp_path / "mass_properties.json").is_file()


def test_dm12_refusals() -> None:
    V, F = torus(1.0, 0.3, 12, 8)
    with pytest.raises(ValueError, match="not closed"):
        polyhedron_mass(V, F[1:])
    twisted = F.copy()
    twisted[5] = twisted[5][::-1]
    with pytest.raises(ValueError, match="not consistently oriented"):
        polyhedron_mass(V, twisted)
    with pytest.raises(ValueError, match="point inwards"):
        polyhedron_mass(V, F[:, ::-1])
    with pytest.raises(ValueError, match="density > 0"):
        polyhedron_mass(V, F, 0.0)
    with pytest.raises(ValueError, match="symmetric"):
        principal_axes([[1, 0.1, 0], [0, 1, 0], [0, 0, 1]])
    with pytest.raises(ValueError, match="add up to zero"):
        point_masses([1.0, -1.0], [[0, 0, 0], [1, 0, 0]])
    with pytest.raises(ValueError, match="mass must be finite"):
        MassDistribution(0.0, [0, 0, 0], np.eye(3))
    with pytest.raises(ValueError, match="direction must not be zero"):
        cloud(np.random.default_rng(0)).moment([0, 0, 0])
    with pytest.raises(ValueError, match="two different planes"):
        cloud(np.random.default_rng(0)).unbalance([0, 0, 0], [0, 0, 1]).corrections(1.0, 1.0)
    from toporlogy.fem.shell import flat_rectangle
    shell = ShellDomain(flat_rectangle(1.0, 1.0, 2, 2))
    with pytest.raises(ValueError, match="needs a grid or a mesh of solid cells"):
        CentreOfMass()(_context(shell, torch.ones(4, dtype=torch.float64)))
