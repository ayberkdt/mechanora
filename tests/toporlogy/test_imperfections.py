"""DY21: behaviour after buckling, imperfections and the largest load (prereg DY21_imperfections.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import scipy.optimize as sopt
import scipy.sparse.linalg as spla

from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.cubic_model import StVKSolid
from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.imperfect import ImperfectStructure, LimitPoint
from toporlogy.fem.koiter import PostBuckling, critical_state, shape_fields, stress_stiffness
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.solvers.continuation import ArcLengthSettings, arc_length

RNG = np.random.default_rng


# ---------------------------------------------------------------------------------------------------------- structures
def ribbon(centre: np.ndarray, across: np.ndarray, layers: int = 1, closed: bool = False) -> tuple[Mesh, list[np.ndarray]]:
    """Strip of Q9 elements through the sections centre[i] ± across[i]/2, every second one between two elements; the nodes of each."""
    n = (len(centre) - 1) // 2
    r = rectangle(n, layers, float(n), float(layers), "Q9")
    i, j = (np.rint(2 * r.points[:, k]).astype(int) for k in (0, 1))
    P, cells = centre[i] + (j / (2 * layers) - 0.5)[:, None] * across[i], r.cells.copy()
    sec = [np.flatnonzero(i == k)[np.argsort(j[i == k])] for k in range(2 * n + 1)]
    if closed:
        to = np.arange(len(P))
        to[sec[-1]] = sec[0]
        keep = np.setdiff1d(np.arange(len(P)), sec[-1])
        new = np.zeros(len(P), int)
        new[keep] = np.arange(len(keep))
        cells, P, sec = new[to][cells], P[keep], [new[s] for s in sec[:-1]]
    return Mesh(P, cells, "Q9"), sec


def bars(corners: Any, n: int, closed: bool = False) -> tuple[Mesh, list[np.ndarray]]:
    """Bars of thickness 1 between the corners, n elements each, mitred joints; only the elements at a joint are oblique."""
    c = np.asarray(corners, float)
    K, m = len(c), len(c) if closed else len(c) - 1

    def normal(k: int) -> np.ndarray:
        d = c[(k + 1) % K] - c[k % K]
        return np.array([-d[1], d[0]]) / np.linalg.norm(d)

    def mitre(p: np.ndarray, q: np.ndarray) -> np.ndarray:
        return (p + q) / (1 + p @ q)
    centre, across = [], []
    for b in range(m):
        d, e = c[(b + 1) % K] - c[b], normal(b)
        a0 = mitre(normal(b - 1), e) if closed or b > 0 else e
        a1 = mitre(e, normal(b + 1)) if closed or b < m - 1 else e
        for i in range(2 * n + (b == m - 1)):
            centre.append(c[b] + i / (2 * n) * d)
            across.append(e + max(0.0, 1 - i / 2) * (a0 - e) + max(0.0, 1 - (2 * n - i) / 2) * (a1 - e))
    return ribbon(np.array(centre), np.array(across), closed=closed)


def solid(mesh: Mesh, fixed: Any, nu: float = 0.0) -> StVKSolid:
    return StVKSolid(MeshModal(MeshElasticity(MeshDomain(mesh), D_plane_stress(nu), np.sort(np.asarray(fixed, int)))))


def column(L: float, n: int) -> tuple[StVKSolid, np.ndarray]:
    """Clamped at x = 0, pressed at x = L; thickness 1."""
    mesh = rectangle(n, 1, L, 1.0, "Q9")
    x, y = mesh.points.T
    end, tip = np.flatnonzero(x < 1e-9), np.flatnonzero(x > L - 1e-9)
    so = solid(mesh, np.concatenate([2 * end, 2 * end + 1]))
    f = np.zeros(so.ndof)
    f[2 * tip[np.argsort(y[tip])]] = -np.array([1, 4, 1]) / 6
    return so, f


def arch(L: float, rise: float, n: int, spread: bool = False) -> tuple[StVKSolid, np.ndarray, Mesh, np.ndarray]:
    """Circular arch of thickness 1 on two pins, load at the top or spread over the span; the normals at the nodes."""
    R = (L * L / 4 + rise ** 2) / (2 * rise)
    a = math.asin(L / 2 / R)
    t = np.linspace(math.pi / 2 + a, math.pi / 2 - a, 2 * n + 1)
    er, middle = np.stack([np.cos(t), np.sin(t)], 1), np.array([L / 2, rise - R])
    mesh, sec = ribbon(R * er + middle, er)
    so = solid(mesh, [d for s in (sec[0], sec[-1]) for d in (2 * s[1], 2 * s[1] + 1)])
    f = np.zeros(so.ndof)
    if spread:
        w = np.zeros(2 * n + 1)
        for e in range(n):
            w[2 * e:2 * e + 3] += np.array([1, 4, 1]) / 6 / n
        f[[2 * s[1] + 1 for s in sec]] = -w
    else:
        f[2 * sec[n][1] + 1] = -1.0
    d = mesh.points - middle
    return so, f, mesh, d / np.linalg.norm(d, axis=1)[:, None]


def triangle(L: float, n: int) -> tuple[StVKSolid, np.ndarray]:
    """Closed frame, equal sides, each corner pressed to the middle; supports that carry nothing."""
    c = np.array([[0, 0], [L, 0], [L / 2, L * math.sqrt(3) / 2]])
    mesh, sec = bars(c, n, closed=True)
    corner = [sec[2 * n * k][1] for k in range(3)]
    so = solid(mesh, [2 * corner[0], 2 * corner[0] + 1, 2 * corner[1] + 1])
    f = np.zeros(so.ndof)
    for q in corner:
        r = c.mean(0) - mesh.points[q]
        f[2 * q:2 * q + 2] = r / np.linalg.norm(r)
    return so, f


def linear_buckling(so: StVKSolid, f: np.ndarray, b: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """(critical load of the linear analysis, its derivative by the widths ``b`` of the elements, mode)."""
    lu = spla.splu(so.K.tocsc())
    u = so.whole(lu.solve(f[so.free]))
    S = so._stress(so._voigt(so._gradient(u)))
    nu, Phi = largest_inverse_factors(so.K, stress_stiffness(so, S), lu.solve, 1)
    G = so._gradient(so.whole(Phi[:, 0]))
    GG = np.einsum("eqki,eqkj->eqij", G, G)
    v = so.whole(lu.solve(so._nodal(so._stress(so._voigt(GG)))[so.free]))
    d = np.einsum("eqij,eqij,eq->e", so._gradient(v), S, so.dV) - np.einsum("eqij,eqij,eq->e", S, GG, so.dV) \
        - nu[0] * np.einsum("eqij,eqij,eq->e", G, so._stress(so._voigt(G)), so.dV)
    m = so.whole(Phi[:, 0])
    return 1 / nu[0], -d / b / nu[0] ** 2, m / np.abs(m).max()


# -------------------------------------------------------------------------------------------------------------- checks
def test_ko1_column_against_the_elastica() -> None:
    """The elastica carries 1 + (π²/8)(δ/L)² beyond Euler's load; the solid differs by the square of its slenderness."""
    out = []
    for L, n in ((20.0, 24), (40.0, 48)):
        so, f = column(L, n)
        pb = PostBuckling(so, f, critical_state(so, f))
        euler = math.pi ** 2 / 12 / (4 * L * L)
        out.append((pb.load / euler - 1, pb.b * 32 * L * L / math.pi ** 2 - 1, pb.a * L, pb.h[0]))
    (p1, b1, *_), (p2, b2, *_) = out
    print("KO1 load and coefficient over the beam theory - 1", out, "extrapolated", (4 * p2 - p1) / 3, (4 * b2 - b1) / 3)
    assert abs((4 * p2 - p1) / 3) <= 2e-5 and abs((4 * b2 - b1) / 3) <= 2e-4
    assert abs(p2) <= 1e-3 and abs(b2) <= 1e-2 and all(abs(v[2]) <= 1e-7 and v[3] == 0 for v in out)


def test_ko2_a_path_that_is_known() -> None:
    """Oblique closed frame under the same dead pressure on every surface: it shrinks without a change of its shape until it buckles,
    in an asymmetric point. Both coefficients against the branch of the whole solid."""
    mesh, sec = bars([[0, 0], [40, 0], [12, 30]], 8, closed=True)
    X, p, q = mesh.points, sec[0][1], sec[16][1]
    so = solid(mesh, [2 * p, 2 * p + 1, 2 * q + 1], nu=0.3)
    f = -so._nodal(np.broadcast_to(np.eye(2), (*so.dV.shape, 2, 2)))
    st = critical_state(so, f)
    pb = PostBuckling(so, f, st)
    e = -st.u[2 * q] / 40
    shape = np.abs(st.u.reshape(-1, 2) + e * (X - X[p])).max() / np.abs(st.u).max()
    closed = (1 - e) * (e - e * e / 2) / 0.7 / st.load - 1
    I, phi = ImperfectStructure(so, f, np.zeros(so.ndof)), st.modes[so.free, 0]
    c = np.asarray(so.M @ phi)
    c /= c @ phi
    u0, out = st.u[so.free], []
    for d in (0.2, 0.1):
        s = [I._at(float(c @ u0) + k * d, c, u0 + k * d * phi, st.load)[1] / st.load for k in (-1, 1)]
        out.append(((s[1] - s[0]) / (2 * d), (s[0] + s[1] - 2) / (2 * d * d)))
    a, b = ((4 * out[1][k] - out[0][k]) / 3 for k in (0, 1))
    print("KO2 strain", e, "shape", shape, "load", closed, "a", pb.a, a, "b", pb.b, b)
    assert shape <= 1e-9 and abs(closed) <= 1e-9 and abs(pb.a / a - 1) <= 1e-4 and abs(pb.b / b - 1) <= 1e-3 and pb.a != 0


def test_ko3_two_modes_together() -> None:
    """Triangular frame: critical load against slope-deflection equations, the three weak directions of its double mode, and the largest
    load of the whole solid with the worst imperfection."""
    k = sopt.brentq(lambda k: 2 * (math.sin(k) - k * math.cos(k)) - (k - math.sin(k)), 3.5, 4.4)           # 2s = sc, c = 2
    load = []
    for L, n in ((20.0, 20), (40.0, 40), (80.0, 80)):                                    # elements as long as the bars are thick
        so, f = triangle(L, n)
        load.append(critical_state(so, f, modes=2).load / math.sqrt(3) * 12 * L * L / k ** 2)
    limit = (8 * load[2] - 6 * load[1] + load[0]) / 3
    so, f = triangle(40.0, 10)
    st = critical_state(so, f, modes=2)
    pb = PostBuckling(so, f, st)
    e, V = np.linalg.eigh(-pb.A[:2, :2, 2])                                                       # coordinates in which C is minus one
    T = V / np.sqrt(e)
    A = np.einsum("ijk,ip,jq,kr->pqr", pb.A[:2, :2, :2], T, T, T)
    size = math.sqrt(float((A ** 2).sum()))
    trace = float(np.linalg.norm(np.einsum("iik->k", A))) / size
    W, out = pb.norm(10.0), []
    for eps in (0.003, 0.01, 0.03, 0.1):
        psi, small = pb.worst(eps, W)
        p = ImperfectStructure(so, f, psi).limit(0.2)
        assert p is not None
        out.append((eps, small, p.load / st.load, (small - p.load / st.load) / (1 - p.load / st.load)))
    print("KO3 kL", k, "over beam theory", load, "limit", limit, "| values", st.values, "trace of the cubic form", trace, "| eps, small, whole,"
          " difference over loss", out)
    assert abs(limit - 1) <= 5e-3 and trace <= 1e-2 and st.values[1] <= 1e-6 * abs(e).max() * st.load
    assert abs(out[0][3]) <= 1e-3 and abs(out[1][3]) <= 5e-3 and abs(out[3][3]) <= 0.1 and out[1][2] < 0.97


def test_ko4_arch_that_loses_load() -> None:
    """Load at the top, a sag of a quarter of the rise before buckling: exponent 2/3, the whole solid, and the general path follower."""
    so, f, _, _ = arch(100.0, 10.0, 24)
    st = critical_state(so, f)
    pb, out = PostBuckling(so, f, st), []
    W = pb.norm(12.5)
    for eps in (0.0025, 0.01, 0.04):
        psi, small = pb.worst(eps, W)
        p = ImperfectStructure(so, f, psi).limit(0.3)
        assert p is not None
        out.append((eps, 1 - small, 1 - p.load / st.load))
    order = [math.log(out[i + 1][2] / out[i][2]) / math.log(4) for i in range(2)]
    I, top = ImperfectStructure(so, f, psi), int(np.flatnonzero(f)[0])
    at = int(np.searchsorted(so.free, top))
    path = arc_length(I, np.zeros(so.free.size), 0.0, ArcLengthSettings(ds=2.0, max_steps=200), lambda x, lam: x[at] < -6.0)
    y, x = path.lam, -path.component(at)
    j = int(np.argmax(y))
    peak = np.poly1d(np.polyfit(x[j - 1:j + 2], y[j - 1:j + 2], 2))
    peak = float(peak(peak.deriv().roots[0])) / st.load
    print("KO4 sag", np.abs(st.u).max(), "a", pb.a, "b", pb.b, "| eps, loss small, whole", out, "orders", order, "| path follower", 1 - peak, len(y))
    assert abs(pb.a) <= 1e-8 and pb.b < 0 and all(abs(o - 2 / 3) <= 0.03 for o in order)
    assert all(abs(v[1] / v[2] - 1) <= lim for v, lim in zip(out, (0.01, 0.01, 0.03), strict=True)) and abs((1 - peak) / out[2][2] - 1) <= 1e-2


def test_ko5_paths_of_the_small_energy() -> None:
    """Largest loads by the paths: closed form for one mode; two modes with random coefficients against the equations of a critical
    point solved from there."""
    so, f, _, _ = arch(100.0, 20.0, 8, spread=True)
    pb = PostBuckling(so, f, critical_state(so, f))
    err, kinds = [], []
    for A, B in ((0.0, -3.0), (2.0, 0.0), (1.5, -1.0), (-1.0, 0.5)):
        pb.A[0, 0, 0], pb.B[0, 0, 0, 0], pb.load = A, B, 1.0
        pb.A[0, 0, 1] = pb.A[0, 1, 0] = pb.A[1, 0, 0] = -1.0
        for at in ((0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0), (1, 0, 0, 1), (1, 0, 1, 0), (1, 1, 0, 0)):
            pb.B[at] = 0.0
        for share in (0.6, 0.9, 0.99):
            err += [float(pb.limit_loads(np.array([[g]]))[0]) - share for g in pb.needed(share) if math.isfinite(g)]
    rng = RNG(3)
    so, f = triangle(40.0, 4)
    two = PostBuckling(so, f, critical_state(so, f, modes=2))
    worst = 0.0
    for _ in range(12):
        A, B = (rng.standard_normal((3,) * k) for k in (3, 4))
        two.A = sum(np.transpose(A, p) for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))) / 6
        two.A[:2, :2, 2] = two.A[:2, 2, :2] = two.A[2, :2, :2] = -np.diag([1.0, 1.2])
        two.A[:, 2, 2] = two.A[2, :, 2] = two.A[2, 2, :] = 0.0
        Q = rng.standard_normal((3, 3))
        two.B = np.zeros((3,) * 4)
        two.B[:2, :2, :2, :2] = -np.einsum("ij,kl->ijkl", np.eye(2), np.eye(2)) + 0.2 * np.einsum("i,j,k,l->ijkl", *(Q[0, :2],) * 4)
        two.B = sum(np.transpose(two.B, p) for p in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 2, 1))) / 3
        two.load, two.mu, two.h = 1.0, np.array([0.0, 0.1]), np.zeros(2)
        g = 0.02 * rng.standard_normal((1, 2))
        load, _, places = two.follow(g)
        if not np.isfinite(load[0]):
            kinds.append("none")
            continue
        kap = np.zeros((1, 3, 3))
        kap[0, :2, 2] = -g[0]

        def critical(z: np.ndarray, g: np.ndarray = g, kap: np.ndarray = kap) -> np.ndarray:
            r, J, _ = two._terms(z[None, :2], z[None, 2], g, kap)
            return np.concatenate([r[0], J[0] @ z[3:], [z[3:] @ z[3:] - 1]])
        x0 = places[~np.isnan(places[:, 0, 0])][-1][0]
        J = two._terms(x0[None], load - 1, g, kap)[1][0]
        z = sopt.fsolve(critical, np.concatenate([x0, load - 1, np.linalg.eigh(J)[1][:, 0]]), xtol=1e-13)
        assert np.abs(critical(z)).max() <= 1e-10
        worst = max(worst, abs(1 + z[2] - load[0]))
        kinds.append("found")
    print("KO5 one mode", max(map(abs, err)), len(err), "two modes", worst, kinds)
    assert max(map(abs, err)) <= 1e-5 and len(err) == 18 and worst <= 1e-5 and kinds.count("found") >= 8


def test_ko6_the_worst_shape() -> None:
    """Of all deviations of one size: small energy, whole solid, 60 random ones, and the first buckling mode, which is what is usually
    taken. Measured by strain energy the worst shape is the mode."""
    so, f, _, normal = arch(100.0, 20.0, 16)
    st = critical_state(so, f)
    pb = PostBuckling(so, f, st)
    W, size = pb.norm(12.5), 0.1
    psi, small = pb.worst(size, W)
    first = ImperfectStructure(so, f, psi)
    start = first.limit(0.3)
    assert start is not None
    worst, p = first.worst(W, size, 0.3, start)
    rng, others = RNG(1), []
    lu = spla.splu(W.tocsc())
    for i in range(60):
        eta = lu.solve(W.diagonal() * rng.standard_normal(so.ndof)) if i % 2 else worst.psi + 0.02 * lu.solve(W.diagonal() * rng.standard_normal(so.ndof))
        q = ImperfectStructure(so, f, eta * size / math.sqrt(eta @ (W @ eta))).limit(0.3)
        others.append(math.inf if q is None else q.load / st.load)
    mode = st.modes[:, 0] * size / math.sqrt(st.modes[:, 0] @ (W @ st.modes[:, 0]))
    usual = ImperfectStructure(so, f, mode).limit(0.3)
    assert usual is not None
    off = []
    for L, n in ((20.0, 12), (40.0, 24), (80.0, 48)):
        long, g = column(L, n)
        q = PostBuckling(long, g, critical_state(long, g))
        K, m = long.K, q.state.modes[long.free, 0]
        y = spla.splu(K.tocsc()).solve(q.P[long.free, 0])
        off.append(1 - abs(float(y @ (K @ m))) / math.sqrt(float(y @ (K @ y)) * float(m @ (K @ m))))
    same = abs(float(worst.psi @ (W @ psi))) / size ** 2
    print("KO6 worst: small", small, "whole", start.load / st.load, "after iteration", p.load / st.load, "overlap", same, "size",
          math.sqrt(worst.psi @ (W @ worst.psi)), "| best of 60 others", min(others), "| first mode of the same size", usual.load / st.load,
          "| columns, energy norm: 1 - cos", off)
    assert p.load <= start.load and min(others) >= p.load / st.load * (1 - 1e-9) and same >= 0.98
    assert off[2] <= 1e-5 and all(abs(off[i] / off[i + 1] - 4) <= 0.1 for i in range(2))
    assert 1 - p.load / st.load >= 1.5 * (1 - usual.load / st.load)


def test_ko7_what_changes_the_largest_load() -> None:
    """Derivatives by widths and by the shape against differences, for a load that is lost sideways and for one that is lost by a snap;
    the sum over the widths is the load."""
    out = []
    for rise, amount in ((20.0, 0.1), (1.5, 1e-3)):
        so, f, _, _ = arch(100.0, rise, 12)
        rng = RNG(5)
        b = 1 + 0.3 * rng.uniform(-1, 1, len(so.dV))
        so = StVKSolid(so.model, b)
        lam, _, m = linear_buckling(so, f, b)
        psi = amount * m
        p = ImperfectStructure(so, f, psi).limit(0.3)
        assert p is not None
        db, dpsi, h = rng.standard_normal(len(b)), 0.02 * so.whole(rng.standard_normal(so.free.size)), 1e-3
        d1, d2 = [], []
        for k in (-2, -1, 1, 2):
            q = ImperfectStructure(StVKSolid(so.model, b * (1 + k * h * db)), f, psi).limit(0.3, p)
            r = ImperfectStructure(so, f, psi + k * h * dpsi).limit(0.3, p)
            assert q is not None and r is not None
            d1.append(q.load)
            d2.append(r.load)
        fd = [(d[0] - 8 * d[1] + 8 * d[2] - d[3]) / (12 * h) for d in (d1, d2)]
        out.append((fd[0] / (p.by_factor @ db) - 1, fd[1] / (p.by_shape @ dpsi) - 1, p.by_factor.sum() / p.load - 1, p.load / lam,
                    abs(p.mode[int(np.flatnonzero(f)[0])])))
    print("KO7 errors by width, by shape, of the sum; load over linear analysis, share of the top in the mode", out)
    assert all(abs(v[0]) <= 1e-6 and abs(v[1]) <= 1e-6 and abs(v[2]) <= 1e-10 for v in out)


def test_ko8_random_and_measured_shapes() -> None:
    """Random normal deviations of an arch: sampled loads against the closed distribution, single shapes against the whole solid with
    and without the change of the critical load, and what a measurement at nine points leaves open."""
    so, f, mesh, normal = arch(100.0, 20.0, 16)
    st = critical_state(so, f)
    pb = PostBuckling(so, f, st)
    middle = np.array([50, 20 - 72.5]) + 72.5 * normal                      # the same deviation across the thickness
    _, F = shape_fields(middle, normal, 0.1, 12.0)
    G = pb.numbers(F)
    spread = float(np.linalg.norm(G[:, 0]))
    N, z = 4000, RNG(2).standard_normal((4000, len(G)))
    alone = pb.limit_loads(z @ G[:, :1])
    shares = [(s, float((alone < s).mean()), pb.probability(s, spread)) for s in (0.93, 0.95, 0.97)]
    off = max(abs(a - b) / math.sqrt(b * (1 - b) / N) for _, a, b in shares)
    pairs = []
    for k in range(20):
        psi = F @ z[k]
        p = ImperfectStructure(so, f, psi).limit(0.3)
        assert p is not None
        pairs.append((p.load / st.load, float(pb.limit_loads(pb.numbers(psi)[None])[0]), float(alone[k])))
    e = np.array(pairs)
    rms = [float(np.sqrt(((e[:, 0] - e[:, k]) ** 2).mean())) for k in (1, 2)]
    truth = F @ z[0]
    at = np.flatnonzero((np.abs(mesh.points[:, 0][:, None] - np.linspace(5, 95, 9)).min(axis=1) < 3.2)
                        & (np.abs(np.linalg.norm(mesh.points - [50, 20 - 72.5], axis=1) - 72.5) < 1e-6))
    known = (truth.reshape(-1, 2) * normal).sum(1)[at]
    mean, left = shape_fields(middle, normal, 0.1, 12.0, (at, known, 0.002))
    after, before = pb.sample(left, 1000, 4, mean), pb.sample(F, 1000, 4)
    band = [np.quantile(v, (0.005, 0.995)) for v in (before, after)]
    print("KO8 share, sampled, closed", shares, "largest deviation over its standard error", off, "| rms against the whole solid", rms, "scatter",
          e[:, 0].std(), "| points", at.size, "99 % before", band[0], "after", band[1], "whole", pairs[0][0],
          "| left of the push", float(np.linalg.norm(pb.numbers(left)[:, 0])) / spread)
    assert off <= 4 and rms[0] <= 0.5 * rms[1] and rms[0] <= 0.1 * e[:, 0].std() + 2e-3
    assert band[1][0] - 2e-3 <= pairs[0][0] <= band[1][1] + 2e-3 and np.diff(band[1])[0] <= 0.6 * np.diff(band[0])[0]


def test_ko9_design_for_the_load_that_is_carried() -> None:
    """Widths of an arch of given volume, once for the critical load of the linear analysis and once for the largest load of the whole
    solid with the worst deviation of 0.1 thickness (root mean square)."""
    so, f, _, _ = arch(100.0, 10.0, 16)
    W = PostBuckling(so, f, critical_state(so, f)).norm(12.5)
    V, size = so.dV.sum(axis=1), 0.1

    def update(b: np.ndarray, g: np.ndarray) -> np.ndarray:
        """Optimality criteria for a load of degree one in the widths, 0.2 <= b, symmetric."""
        r = 0.5 * (g + g[::-1]) / V
        r = np.maximum(r, 1e-9 * r.max())

        def new(m: float) -> np.ndarray:
            return np.clip(b * np.sqrt(r / m), np.maximum(0.2, 0.8 * b), 1.2 * b)
        return new(sopt.brentq(lambda m: float(new(m) @ V) - V.sum(), 1e-3 * r.min(), 1e3 * r.max(), xtol=1e-16, rtol=1e-12))

    def carried(b: np.ndarray, size: float, psi: Any = None, start: Any = None, model: Any = None) -> tuple[Any, Any]:
        s = StVKSolid(so.model if model is None else model, b)
        psi = linear_buckling(s, f, b)[2] if psi is None else psi
        I = ImperfectStructure(s, f, psi * size / math.sqrt(psi @ (W @ psi)))
        return I.worst(W, size, 0.3, start)
    one = np.ones(len(V))
    b = one
    for _ in range(60):
        b = update(b, linear_buckling(StVKSolid(so.model, b), f, b)[1])
    linear, b, psi, p, history = b, one, None, None, []
    for _ in range(20):
        I, p = carried(b, size, psi, p)
        psi = I.psi
        history.append(p.load)
        b = update(b, p.by_factor / b)
    out = {}
    for name, w in (("uniform", one), ("linear", linear), ("carried", b)):
        out[name] = (linear_buckling(StVKSolid(so.model, w), f, w)[0], carried(w, 1e-3)[1].load, carried(w, size)[1].load)
    u = out["uniform"]
    gain = {k: tuple(v[i] / u[i] - 1 for i in range(3)) for k, v in out.items()}
    print("KO9 linear analysis, nearly perfect, with the worst deviation", out, "gains", gain, "| widths", np.round(linear[:8], 2), np.round(b[:8], 2),
          "| history", np.round(np.array(history) / history[0], 4))
    assert abs(linear @ V / V.sum() - 1) <= 1e-9 and abs(b @ V / V.sum() - 1) <= 1e-9
    assert gain["linear"][0] >= 0.1 and gain["linear"][1] <= 0.0 and gain["linear"][2] <= 0.03 and gain["carried"][2] >= 0.06


def test_ko10_frame_that_has_no_critical_point() -> None:
    """L-shaped frame: its column shortens and turns the joint before it buckles, so that the drawn structure has a limit point.
    Largest load against the beam theory of inextensible bars, for three slendernesses; a deviation changes it in both directions."""
    k = sopt.brentq(lambda k: 3 * (math.sin(k) - k * math.cos(k)) + k * k * math.sin(k), 3.3, 4.2)
    out = []
    for L, n in ((20.0, 8), (40.0, 12), (80.0, 20)):
        mesh, sec = bars([[0, 0], [0, L], [L, L]], n)
        so = solid(mesh, [d for s in (sec[0][1], sec[-1][1]) for d in (2 * s, 2 * s + 1)])
        f = np.zeros(so.ndof)
        f[2 * sec[2 * n][1] + 1] = -1.0
        I = ImperfectStructure(so, f, np.zeros(so.ndof))
        p = I.limit(0.02 * L)
        assert p is not None
        out.append(p.load * 12 * L * L / k ** 2)
    with pytest.raises(ValueError, match="limit point"):
        critical_state(so, f)
    W = sum(so.M.diagonal())
    psi = p.by_shape / np.abs(p.by_shape).max() * 0.05
    q = [ImperfectStructure(so, f, s * psi).limit(0.02 * L) for s in (-1, 1)]
    print("KO10 kL", k, "over beam theory", out, "limit", (8 * out[2] - 6 * out[1] + out[0]) / 3, "| with a deviation",
          [None if v is None else v.load / p.load for v in q], W)
    assert abs((8 * out[2] - 6 * out[1] + out[0]) / 3 - 1) <= 1e-2 and q[0] is not None and q[0].load < p.load
    assert q[1] is None or q[1].load > p.load


def test_ko11_refusals() -> None:
    so, f = column(20.0, 8)
    with pytest.raises(ValueError, match="only under the opposite"):
        critical_state(so, -f)
    with pytest.raises(ValueError, match="load on the free"):
        critical_state(so, 0 * f)
    tri, g = triangle(40.0, 4)
    with pytest.raises(ValueError, match="ask for 2 modes"):
        critical_state(tri, g)
    two = PostBuckling(tri, g, critical_state(tri, g, modes=2))
    with pytest.raises(ValueError, match="one mode"):
        two.needed(0.9)
    pb = PostBuckling(so, f, critical_state(so, f))
    assert pb.needed(0.9) == (-math.inf, math.inf) and pb.limit_loads(np.array([[1e-6]]))[0] == math.inf
    I = ImperfectStructure(so, f, 0.01 * pb.state.modes[:, 0])
    assert I.limit(0.3, most=10.0) is None
    with pytest.raises(ValueError, match="sideways"):
        ImperfectStructure(so, f, 0 * f).limit(0.3)
    with pytest.raises(ValueError, match="step > 0"):
        I.limit(0.0)
    with pytest.raises(ValueError, match="deviation"):
        ImperfectStructure(so, f, np.zeros(3))


def test_ko12_post_hoc_a_path_that_turns_back() -> None:
    """The symmetric path of the perfect arch winds: load and deflection turn round several times. Holding the loaded point takes away one
    negative eigenvalue of the stiffness or none, and this changes exactly where the load turns (from none to one) and where the
    deflection turns (back). Where both counts change, a path branches off sideways; the search for the largest load refuses the first."""
    so, f, _, _ = arch(100.0, 10.0, 12)
    st = critical_state(so, f)
    I, at = ImperfectStructure(so, f, 0 * f), int(np.searchsorted(so.free, int(np.flatnonzero(f)[0])))
    path = arc_length(I, np.zeros(so.free.size), 0.0, ArcLengthSettings(ds=2.0, max_steps=200), lambda x, lam: False)
    w, lam = -path.component(at), path.lam / st.load
    keep, count = np.delete(np.arange(so.free.size), at), []
    for p in path.points:
        K = I.tangent(so.whole(p.x)).toarray()
        count.append([int((np.linalg.eigvalsh(A) < 0).sum()) for A in (K, K[np.ix_(keep, keep)])])
    n = np.array(count)
    step = np.diff(n[:, 0] - n[:, 1])
    found = [np.flatnonzero(step == k) for k in (1, -1)]
    turns = [np.flatnonzero(np.diff(np.sign(np.diff(v))) != 0) + 1 for v in (lam, w)]
    side = int(np.flatnonzero((np.diff(n, axis=0) != 0).all(axis=1))[0])
    print("KO12 load turns at", np.round(lam[turns[0]], 3), "deflection turns at", np.round(w[turns[1]], 2), "| both counts change first between",
          lam[side:side + 2])
    assert len(turns[1]) >= 2 and all(len(a) == len(t) and np.abs(a - t).max() <= 1 for a, t in zip(found, turns, strict=True))
    assert lam[side] <= 1 <= lam[side + 1]
    with pytest.raises(ValueError, match="sideways"):
        I.limit(0.3)
    j = int(turns[0][0])                                                       # a start next to the maximum of the unstable path
    zero, x = np.zeros(1), [p.x for p in path.points]
    start = LimitPoint(path.lam[j], so.whole(x[j]), so.whole(x[j + 1] - x[j]), -1.0, zero, zero, zero)
    with pytest.raises(ValueError, match="sideways"):
        I.limit(0.3, start)


def test_ko13_post_hoc_in_space() -> None:
    """Square column of T10 elements: it buckles in every direction at once, and carries the same beyond in each of them."""
    out = []
    for n, k in ((8, 1), (16, 2)):
        L = 16.0
        mesh = box(n, k, k, L, 1.0, 1.0, "T10")
        x = mesh.points[:, 0]
        end, tip = np.flatnonzero(x < 1e-9), np.flatnonzero(x > L - 1e-9)
        so = StVKSolid(MeshModal(MeshElasticity(MeshDomain(mesh), D_iso(0.0), np.sort(np.concatenate([3 * end + i for i in range(3)])))))
        f = np.zeros(so.ndof)
        q = np.array([[1, 4, 1]]) / 6 if k == 1 else np.array([[1, 4, 2, 4, 1]]) / 12
        P = np.rint(2 * k * mesh.points[tip, 1:]).astype(int)
        f[3 * tip] = -q[0, P[:, 0]] * q[0, P[:, 1]]
        st = critical_state(so, f, modes=2)
        pb = PostBuckling(so, f, st)
        G = np.linalg.eigh(-pb.A[:2, :2, 2])
        R = G[1] / np.sqrt(G[0])
        B = np.einsum("ijkl,ip,jq,kr,ls->pqrs", pb.B[:2, :2, :2, :2], R, R, R, R)
        a = np.linspace(0, math.pi, 13)
        e = np.stack([np.cos(a), np.sin(a)])
        q4 = np.einsum("pqrs,pa,qa,ra,sa->a", B, e, e, e, e)
        size = np.linalg.norm((st.modes @ R @ e).reshape(-1, 3, 13), axis=1).max(axis=0)                 # largest displacement of each
        b = q4 / 6 / pb.load / size ** 2 * 32 * L * L / math.pi ** 2
        out.append((pb.load * 48 * L * L / math.pi ** 2, st.values[1] / pb.load / G[0].max(), float(b.min()), float(b.max())))
    print("KO13 load over Euler, second value, coefficient over the elastica in 13 directions: least, largest", out)
    assert abs(out[1][0] - 1) <= 0.01 and abs(out[1][1]) <= 1e-3
    assert all(abs(v / (1 - 6.6 / 256) - 1) <= 0.01 for v in out[1][2:])                          # 6.6 (t/L)² from the plane column
