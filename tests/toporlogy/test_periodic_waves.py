"""DY20: waves in periodic structures (prereg DY20_periodic_waves.md)."""
from __future__ import annotations

import json
import math
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.fem.bloch import Bands, PeriodicCell
from toporlogy.fem.elements import D_plane_strain, D_plane_stress
from toporlogy.fem.homogenization import homogenize_elasticity
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.modal import Modal
from toporlogy.optimization.band_gap import RelativeBandGap, edges
from toporlogy.optimization.dynamics import LinearMass
from toporlogy.solvers.hermitian_modes import hermitian_negative, lowest_hermitian

RNG = np.random.default_rng


def centres(M: int) -> np.ndarray:
    return np.stack(np.meshgrid(*(np.arange(M) + 0.5,) * 2, indexing="ij"), -1) / M


def cell(M: int, inside: np.ndarray, E: tuple[float, float] = (1.0, 50.0), rho: tuple[float, float] = (1.0, 7.0), nu: float = 0.3) -> PeriodicCell:
    """Unit square cell of two materials."""
    on = np.asarray(inside, bool).ravel()
    return PeriodicCell.from_grid(Domain((M, M), 1.0 / M), np.where(on, E[1], E[0]), np.where(on, rho[1], rho[0]), nu)


def square(M: int, half: float = 0.3) -> np.ndarray:
    """A square inclusion in the middle."""
    return np.abs(centres(M) - 0.5).max(-1) < half


def oblique(M: int, seed: int) -> np.ndarray:
    """A turned ellipse somewhere in the cell: no symmetry."""
    rng, y = RNG(seed), centres(M)
    a = rng.uniform(0, 1, 2)
    t = rng.uniform(0, np.pi)
    v = (y - a + 0.5) % 1 - 0.5
    r = np.stack([v @ [math.cos(t), math.sin(t)], v @ [-math.sin(t), math.cos(t)]], -1)
    s = rng.uniform(0.12, 0.45, 2)
    return np.asarray((r[..., 0] / s[0]) ** 2 + (r[..., 1] / s[1]) ** 2 < 1)


def holes(M: int, light: float = 1e-9) -> PeriodicCell:
    """A solid frame about a hole of light stiff nothing."""
    return cell(M, ~square(M, 0.3), E=(1e-6, 1.0), rho=(light, 1.0))


def blocks() -> PeriodicCell:
    """Heavy blocks joined by thin ligaments, holes between them; the void five times as fast as the solid."""
    b = np.zeros((8, 8), bool)
    b[1:7, 1:7] = b[3:5, :] = b[:, 3:5] = True
    return cell(8, b, E=(1e-6, 1.0), rho=(4e-8, 1.0))


# ---------------------------------------------------------------------------------------------------- solver
def test_bw1_the_counted_solution() -> None:
    """Values, bounds, complete groups and counts against all eigenvalues of a dense solver; repeated eigenvalues, light holes."""
    rng, worst, out, wrong, tight = RNG(0), 0.0, [], 0, 0.0
    cases = [(cell(9, square(9)), rng.uniform(-np.pi, np.pi, 2)) for _ in range(4)]
    cases += [(cell(10, np.zeros((10, 10))), np.pi * np.array(p)) for p in ((0, 0), (1, 0), (1, 1))] + [(holes(10), rng.uniform(-np.pi, np.pi, 2)), (holes(10), np.zeros(2))]
    for c, p in cases:
        K, M = c.matrices(p)
        ref = sla.eigh(K.toarray(), M.toarray(), eigvals_only=True)
        for n in (3, 7):
            r = lowest_hermitian(K, M, n, c._mass_below())
            m = len(r.lam)
            slack = 1e-14 * ref[-1]
            worst = max(worst, float(np.abs(r.lam - ref[:m]).max()) / ref[m])
            assert m >= n and ref[m] > ref[m - 1] * (1 + 1e-6) and r.factorisations > 0
            assert (r.lower <= ref[:m] + slack).all() and (r.upper >= ref[:m] - slack).all() and ref[m - 1] < r.below < ref[m]
            tight = max(tight, float((r.upper - r.lower).max()) / ref[m])
            out.append(m)
        for s in rng.uniform(0.0, ref[20], 6):
            wrong += hermitian_negative(K - s * M)[0] != int((ref < s).sum())
    print("BW1 values", worst, "width of the bounds", tight, "numbers returned", out, "wrong counts", wrong, "of", 6 * len(cases))
    assert worst <= 1e-10 and wrong == 0 and tight <= 1e-9


# ---------------------------------------------------------------------------------------------------- closed forms
def stencil(dim: int, h: float, nu: float) -> Any:
    """θ → frequencies of the uniform infinite grid, from the rows of one inner node of a free grid."""
    d = Domain((2,) * dim, h)
    m = Modal(d, [], nu=nu, element="H8" if dim == 3 else "Q4")
    n = d.n_active
    X = np.rint(np.asarray(d.node_coords()) / h).astype(int)
    mid = int(np.flatnonzero((X == 1).all(axis=1))[0])
    rows = [np.asarray(A[dim * mid:dim * mid + dim].todense()).reshape(dim, -1, dim) for A in (m.stiffness(np.ones(n)), m.mass_matrix(np.ones(n)))]

    def f(theta: np.ndarray) -> np.ndarray:
        e = np.exp(1j * ((X - 1) @ theta))
        K, M = (np.einsum("ajb,j->ab", A, e) for A in rows)
        return np.sqrt(np.maximum(sla.eigh(0.5 * (K + K.conj().T), 0.5 * (M + M.conj().T), eigvals_only=True), 0.0))
    return f


def test_bw2_a_uniform_medium() -> None:
    """A cell of one material folds the plane waves of the grid: every band, in the plane and in space."""
    out, rng = {}, RNG(1)
    for dim, M, n in ((2, 6, 72), (2, 14, 14), (3, 3, 81), (3, 5, 10)):
        c = PeriodicCell.from_grid(Domain((M,) * dim, 1.0 / M), 1.0, 1.0, 0.3)
        f = stencil(dim, 1.0 / M, 0.3)
        for name, p in (("somewhere", rng.uniform(-np.pi, np.pi, dim)), ("at rest", np.zeros(dim)), ("corner", np.full(dim, np.pi))):
            want = np.sort(np.concatenate([f((p + 2 * np.pi * np.array(m)) / M) for m in np.ndindex(*(M,) * dim)]))[:n]
            got = c.bands(p, n).omega[:n]
            out[dim, M, name] = float(np.abs(got ** 2 - want ** 2).max() / want[-1] ** 2)
    c, A = PeriodicCell.from_grid(Domain((10, 10), 0.1), 1.0, 1.0, 0.3), np.array([[10, 3], [0, 10]])                     # an oblique lattice
    f, k = stencil(2, 0.1, 0.3), np.array([0.7, -2.1])
    y = PeriodicCell(c.points, 0.1 * A, c.cells, c.Ke, c.Me, 2, c.kind, c.E, c.rho)
    want = np.sort(np.concatenate([f(0.1 * k + 2 * np.pi * np.linalg.solve(A.astype(float), np.array(m, float))) for m in np.ndindex(10, 10)]))[:12]
    out[2, 10, "oblique lattice"] = float(np.abs(y.bands(y.phase(k), 12).omega[:12] ** 2 - want ** 2).max() / want[-1] ** 2)
    print("BW2 (squares of the frequencies)", {k: f"{v:.1e}" for k, v in out.items()})
    assert max(out.values()) <= 1e-11


def layered(N: int, across: int = 1, nu: float = 0.0) -> PeriodicCell:
    x = (np.arange(N) + 0.5) / N
    E, r = np.where(x < 0.4, 1.0, 20.0), np.where(x < 0.4, 1.0, 5.0)
    return PeriodicCell.from_grid(Domain((N, across), 1.0 / N), np.repeat(E, across), np.repeat(r, across), nu)


def rytov(w: float, s: float) -> float:
    """cos φ of the layers (speeds 1 and 2, impedances 1 and 10, 0.4 and 0.6 thick), s: speed of this kind of wave over the other."""
    a, b = 0.4 * w / s, 0.6 * w / (2 * s)
    return math.cos(a) * math.cos(b) - 0.5 * (0.1 + 10.0) * math.sin(a) * math.sin(b)


def test_bw3_layers_and_other_lattices() -> None:
    """Layers against the relation from their transfer matrices: order, extrapolated frequency and group velocity; the same structure
    with another lattice vector; a cell of two cells."""
    p = 1.1
    grid = np.linspace(1e-6, 14, 14001)
    want: list[tuple[float, float]] = []
    for s in (1.0, math.sqrt(0.5)):                                                                            # along x and across it: G = E/2
        g = np.array([rytov(w, s) for w in grid]) - math.cos(p)
        for i in np.flatnonzero(g[:-1] * g[1:] < 0):
            w = sopt.brentq(lambda v, s=s: rytov(v, s) - math.cos(p), grid[i], grid[i + 1], xtol=1e-14)
            slope = (rytov(w + 1e-5, s) - rytov(w - 1e-5, s)) / 2e-5
            want.append((w, -math.sin(p) / slope))
    want = sorted(want)[:6]
    f, v = [], []
    for N in (20, 40, 80):
        c = layered(N)
        b = c.bands([p, 0.0], 6)
        f.append(b.omega[:6])
        v.append(c.group_velocity(b)[:6, 0])
    w0, v0 = (np.array([q[k] for q in want]) for k in (0, 1))
    order = np.log2((f[0] - w0) / (f[1] - w0))
    ends = [float(np.abs((4 * a[2] - a[1]) / 3 / b - 1).max()) for a, b in ((f, w0), (v, v0))]
    one, k, same = cell(8, oblique(8, 1)), np.array([0.7, -2.1]), 0.0
    for lat in ([[1.0, 1.0], [0.0, 1.0]], [[1.0, 0.0], [-2.0, 1.0]]):                                          # other vectors of the same lattice
        y = PeriodicCell(one.points, lat, one.cells, one.Ke, one.Me, 2, one.kind, one.E, one.rho)
        same = max(same, float(np.abs(y.bands(y.phase(k), 8).omega[:8] / one.bands(one.phase(k), 8).omega[:8] - 1).max()))
    two = PeriodicCell.from_grid(Domain((16, 8), 0.125), np.tile(one.E.reshape(8, 8), (2, 1)).ravel(), np.tile(one.rho.reshape(8, 8), (2, 1)).ravel(), 0.3)
    both = np.sort(np.concatenate([one.bands([0.9 + a, 0.4], 8).omega[:8] for a in (0.0, np.pi)]))[:8]
    fold = float(np.abs(two.bands([1.8, 0.4], 8).omega[:8] / both - 1).max())
    print("BW3 order", order.round(3), "extrapolated frequency and velocity", ends, "other lattice", same, "two cells", fold)
    assert (abs(order - 2) <= 0.05).all() and ends[0] <= 5e-6 and ends[1] <= 5e-5 and same <= 1e-10 and fold <= 1e-10


def lamb(k: float, n: int, nu: float = 0.3) -> np.ndarray:
    """Lowest frequencies of a free plate of thickness 1 (E = ρ = 1) at the wave number k: symmetric and antisymmetric roots."""
    cl, ct, h = math.sqrt((1 - nu) / ((1 + nu) * (1 - 2 * nu))), math.sqrt(0.5 / (1 + nu)), 0.5

    def both(w: np.ndarray) -> list[np.ndarray]:
        p, q = (np.sqrt(np.asarray((w / c) ** 2 - k * k, complex)) for c in (cl, ct))
        a = (k * k - q * q) ** 2
        return [np.real(a * np.cos(p * h) * np.sin(q * h) / q + 4 * k * k * p * np.sin(p * h) * np.cos(q * h)),
                np.real(a * np.sin(p * h) / p * np.cos(q * h) + 4 * k * k * np.cos(p * h) * q * np.sin(q * h))]
    w, out = np.linspace(1e-3, 12, 60001), []
    for j in (0, 1):
        f = both(w)[j]
        out += [sopt.brentq(lambda v, j=j: float(both(np.array(v))[j]), w[i], w[i + 1], xtol=1e-14) for i in np.flatnonzero(f[:-1] * f[1:] < 0)]
    return np.sort(out)[:n]


def test_bw4_a_plate_with_free_surfaces() -> None:
    """A strip that repeats in one direction only: guided waves against the roots of the Rayleigh-Lamb equations [lamb_1917]."""
    out = {}
    for k in (1.0, 2.5, 5.0):
        want, err = lamb(k, 5), []
        for m in (1, 2, 4):
            mesh = rectangle(m, 4 * m, 0.25, 1.0, "Q9")
            c = PeriodicCell.from_mesh(mesh, D_plane_strain(0.3), 1.0, [[0.25, 0.0]])
            err.append(np.abs(c.bands([0.25 * k], 5).omega[:5] / want - 1).max())
        out[k] = (want.round(5).tolist(), *(float(e) for e in err), float(err[1] / err[2]))
    print("BW4 (frequencies, error with 4, 8 and 16 elements through the thickness, ratio of the last two)", out)
    assert all(v[3] <= 1e-4 and v[4] >= 11 for v in out.values())


# ---------------------------------------------------------------------------------------------------- velocity
def test_bw5_group_velocity_and_its_limit() -> None:
    """Derivative against differences, also where bands meet; no wave faster than the limit; how near the fastest come."""
    rng, cells = RNG(3), {"inclusion": cell(8, square(8)), "layers": layered(8, 8, 0.3), "holes": holes(8), "uniform": cell(8, np.zeros((8, 8)))}
    diff, over, near = 0.0, 0.0, {}
    for name, c in cells.items():
        top = 0.0
        for i in range(60):
            p = rng.uniform(-np.pi, np.pi, 2) * (0.1 if i % 3 == 0 else 1.0)
            b = c.bands(p, 5)
            v = c.group_velocity(b)[:5]
            for j in range(5):
                if np.isfinite(v[j]).all():
                    r = np.abs(v[j]) / c.speed_limit(b.omega[j])
                    along = np.linalg.norm(v[j]) / c.speed_limit(b.omega[j], v[j])
                    over, top = max(over, r.max(), along), max(top, along)
            if i < 8:
                h = 1e-5
                fd = np.stack([(c.bands(p + h * e, 5).omega[:5] - c.bands(p - h * e, 5).omega[:5]) / (2 * h) for e in np.eye(2)], -1)
                ok = np.isfinite(v).all(axis=1)
                diff = max(diff, float(np.abs(v[ok] - fd[ok]).max() / np.abs(fd).max()))
        near[name] = round(float(top), 4)
    c, d = cells["uniform"], np.array([0.8, 0.6])
    b = c.bands([np.pi, 0.0], 4)                                                                          # two waves there and back
    g = b.groups[0]
    s = c.group_velocity(b, d)[list(g)]
    e = 1e-4
    one = (c.bands(b.phase + e * d, 4, b).omega[list(g)] - b.omega[list(g)]) / e
    print("BW5 against differences", diff, "largest share of the limit", near, "where bands", g, "meet: slopes", s, "one-sided", one)
    assert diff <= 1e-6 and over <= 1 + 1e-9 and np.abs(s - one).max() <= 1e-3 and near["uniform"] >= 0.95 and near["layers"] >= 0.8 and abs(s).min() > 0.1 and s[0] < 0 < s[-1]


# ---------------------------------------------------------------------------------------------------- proof
def searched(c: PeriodicCell, n: int, samples: int, seed: int) -> tuple[float, float]:
    """Largest ω_n and smallest ω_{n+1} that random samples and local searches from the best of them find."""
    P = RNG(seed).uniform([0, -np.pi], [np.pi, np.pi], (samples, 2))
    W = np.stack([c.bands(p, n + 1).omega[n - 1:n + 1] for p in P])
    out = []
    for j, sign in ((0, -1.0), (1, 1.0)):
        best = sign * float((sign * W[:, j]).min())
        for i in np.argsort(sign * W[:, j])[:3]:
            r = sopt.minimize(lambda p, j=j, sign=sign: sign * float(c.bands(p, n + 1).omega[n - 1 + j]), P[i], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-10, "maxiter": 150})
            best = sign * min(sign * best, float(r.fun))
        out.append(best)
    return out[0], out[1]


def test_bw6_a_gap_for_all_waves() -> None:
    """The enclosures against samples and searches; a cell whose bands overlap; cells without symmetry, where the edges of the zone
    promise a gap that is smaller or not there."""
    out, lies = {}, {}
    for name, c, n, tol in (("inclusion", cell(8, square(8)), 3, 0.02), ("holes", blocks(), 3, 0.05), ("oblique", cell(8, oblique(8, 4)), 2, 0.006), ("other", cell(8, oblique(8, 1)), 2, 0.02)):
        g = c.gap(n, tol)
        W = np.stack([c.bands(p, n + 1).omega[n - 1:n + 1] for p in edges(2, 24)])
        lo, hi = W[:, 0].max(), W[:, 1].min()
        lies[name] = (round(float(2 * (hi - lo) / (hi + lo)), 4), np.round(g.width, 4).tolist(), g.open, g.closed)
        if g.closed:
            continue
        a, b = searched(c, n, 300, 5)
        mid = 0.5 * (g.bottom[0] + g.top[1])
        out[name] = (g.bottom, a, g.top, b, g.solves, g.open)
        assert g.bottom[0] - 1e-6 * mid <= a <= g.bottom[1] and g.top[0] <= b <= g.top[1] + 1e-6 * mid
        assert g.bottom[1] - g.bottom[0] <= tol * mid * 1.001 and g.top[1] - g.top[0] <= tol * mid * 1.001
    u = cell(8, np.zeros((8, 8))).gap(2, 0.05)
    print("BW6 (enclosure of the largest below, found; of the smallest above, found; solutions; open)", out, "edges promise, proven", lies, "uniform closed", u.closed)
    assert all(v[5] for v in out.values()) and len(out) == 3 and u.closed and not u.open
    assert lies["oblique"][0] > 1.2 * lies["oblique"][1][1] and lies["other"][0] > 0.02 and lies["other"][3]
    with pytest.raises(RuntimeError, match="boxes of phases are open"):
        cell(8, square(8)).gap(3, 0.001, most=60)


# ---------------------------------------------------------------------------------------------------- given frequency
def through_layers(w: float, N: int, shear: bool, loss: float = 0.0) -> np.ndarray:
    """(μ, 1/μ) of the chain of linear elements of the layered cell, from 2 x 2 transfer matrices (the continuous one: [rytov_1956])."""
    x, h, T = (np.arange(N) + 0.5) / N, 1.0 / N, np.eye(2, dtype=complex)
    for soft in x < 0.4:
        E = (1.0 if soft else 20.0) * (0.5 if shear else 1.0) * (1 + 1j * loss)
        r = 1.0 if soft else 5.0
        a, b = E / h - w * w * r * h / 3, -E / h - w * w * r * h / 6                                     # force = [[a, b], [b, a]] u
        T = np.array([[-a / b, -1 / b], [b - a * a / b, -a / b]]) @ T
    return np.linalg.eigvals(T)


def test_bw7_waves_that_decay() -> None:
    """At a given frequency: layers against transfer matrices, without and with losses; the waves of the bands come back with their
    phase; waves in pairs; nothing travels in a proven gap."""
    c, worst = layered(24), 0.0
    for w in (0.9, 2.5, 6.5, 11.0):
        for loss in (0.0, 0.03):
            got = c.decay(w, 0, loss=loss)
            want = np.concatenate([through_layers(w, 24, s, loss) for s in (False, True)])
            assert len(got.mu) == 4
            worst = max(worst, max(float(np.abs(got.mu - m).min() / abs(m)) for m in want))
    i, back, pairs, rng = cell(8, square(8)), 0.0, 0.0, RNG(6)
    for _ in range(6):
        p = rng.uniform(-np.pi, np.pi, 2)
        w = float(i.bands(p, 4).omega[int(rng.integers(4))])
        q = i.decay(w, 0, p)
        back = max(back, float(np.abs(q.mu - np.exp(1j * p[0])).min()))
        some = q.mu[(np.abs(q.mu) > 1e-5) & (np.abs(q.mu) < 1e5)]
        pairs = max(pairs, max(float(np.abs(q.mu - 1 / np.conj(m)).min() * abs(m)) for m in some))
    g = i.gap(3, 0.02)
    slowest = [float(i.decay(w, j, [0.0, a] if j == 0 else [a, 0.0]).decay[0]) for w in np.linspace(g.bottom[1], g.top[0], 7) for a in (0.0, 1.3, np.pi) for j in (0, 1)]
    outside = float(i.decay(0.9 * g.bottom[0], 0, [0.0, 0.3]).decay[0])
    print("BW7 layers", worst, "phase of a band", back, "pairs", pairs, "slowest decay in the gap", min(slowest), max(slowest), "below it", outside)
    assert worst <= 1e-9 and back <= 1e-7 and pairs <= 1e-6 and min(slowest) > 1e-3 and outside <= 1e-9


def finite(b: np.ndarray, N: int, w: float, E: tuple[float, float], rho: tuple[float, float], nu: float) -> float:
    """Mean motion, with its sign, of the free end of N cells in a row between rollers, whose other end moves by one."""
    M = len(b)
    d = Domain((M * N, M), 1.0 / M)
    X = np.asarray(d.node_coords())
    top = np.flatnonzero((X[:, 1] < 1e-9) | (X[:, 1] > 1 - 1e-9))
    left, right = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > N - 1e-9)
    m = Modal(d, sorted({int(v) for v in 2 * top + 1}), nu=nu)
    on = np.tile(b.astype(bool), (N, 1)).ravel()
    A = sp.csc_matrix(m.stiffness(np.where(on, E[1], E[0])) - w * w * m.mass_matrix(np.where(on, rho[1], rho[0])))
    at = np.full(d.ndof, -1)
    at[m.free] = np.arange(len(m.free))
    held = np.setdiff1d(np.concatenate([at[2 * left], at[2 * left + 1]]), [-1])
    u = np.zeros(A.shape[0])
    u[at[2 * left]] = 1.0
    rest = np.setdiff1d(np.arange(A.shape[0]), held)
    u[rest] = spla.spsolve(A[rest][:, rest], -(A @ u)[rest])
    return float(u[at[2 * right]].mean())


def parity(q: Any, M: int) -> np.ndarray:
    """1 for waves that are mirrored in the axis of the cell like a longitudinal one, −1 for the others."""
    X = q.X.reshape(M, 2, -1)
    Y = X[(-np.arange(M)) % M] * np.array([1.0, -1.0])[:, None]
    return np.real(np.einsum("abj,abj->j", X.conj(), Y) / np.einsum("abj,abj->j", X.conj(), X))


def test_bw8_a_finite_structure() -> None:
    """What one more cell adds to a finite row of cells against the slowest wave that decays."""
    b, out = square(8), {}
    c = cell(8, b)
    g = c.gap(3, 0.03)
    for share in (0.2, 0.5, 0.8):
        w = g.bottom[1] + share * (g.top[0] - g.bottom[1])
        q = c.decay(w, 0)
        mu = q.mu[(parity(q, 8) > 0.5) & (np.abs(q.mu) < 1)][:2]                                          # both are real here
        t = [finite(b, N, w, (1.0, 50.0), (1.0, 7.0), 0.3) for N in (5, 7, 9)]
        rest = [t[i + 1] - float(mu[1].real) ** 2 * t[i] for i in (0, 1)]                                # without the second wave
        out[round(w, 3)] = (float(-math.log(abs(mu[0]))), math.log(rest[0] / rest[1]) / 2, math.log(t[0] / t[1]) / 2, float(-math.log(abs(mu[1]))), t[0])
        assert abs(mu.imag).max() == 0.0
    print("BW8 (decay of the slowest wave, of the row per cell without the second one, as it is, decay of the second one, motion after 5 cells)", out)
    assert all(abs(v[1] / v[0] - 1) <= 1e-6 for v in out.values())


# ---------------------------------------------------------------------------------------------------- effective mass
def chain(m1: float, k1: float, m2: float, k2: float) -> PeriodicCell:
    """Masses m₁ joined by springs k₁, each with a mass m₂ inside on a spring k₂."""
    spring = np.array([[1.0, -1.0], [-1.0, 1.0]])
    return PeriodicCell(np.array([[0.0], [1.0], [0.5]]), [[1.0]], np.array([[0, 1], [0, 2]]), np.stack([k1 * spring, k2 * spring]),
                        np.stack([np.diag([0.25 * m1, 0.25 * m1]), np.diag([0.5 * m1, m2])]), 1)


def test_bw9_effective_mass() -> None:
    """A chain with masses inside: bands, gap and mass in closed form; a meshed cell against the sum over its modes."""
    m1, k1, m2, k2 = 1.0, 1.0, 2.0, 0.05
    c, w0 = chain(m1, k1, m2, k2), math.sqrt(k2 / m2)

    def mass(w: float) -> float:
        return m1 + m2 * w0 ** 2 / (w0 ** 2 - w ** 2)
    err = 0.0
    for p in (0.3, 1.7, 3.0):
        for w in c.bands([p], 2).omega:
            err = max(err, abs(2 * k1 * (1 - math.cos(p)) - w * w * mass(w)))
    dyn = max(abs(c.dynamic_mass(w)[0, 0] / mass(w) - 1) for w in (0.05, 0.14, 0.17, 0.4, 2.0))
    g = c.gap(1, 1e-3)
    a = sopt.brentq(lambda w: 4 * k1 - w * w * mass(w), 1e-3, w0 * (1 - 1e-12))
    b = w0 * math.sqrt(1 + m2 / m1)
    d = Domain((8, 8), 0.125)
    on = square(8, 0.2).ravel()
    E, rho = np.where(on, 20.0, 0.3), np.where(on, 9.0, 1.0)
    X = np.asarray(d.node_coords())
    held = np.flatnonzero((np.abs(X - 0.5).max(axis=1)) > 0.5 - 1e-9)
    m = Modal(d, sorted(int(v) for v in np.concatenate([2 * held, 2 * held + 1])))
    lam, Phi = sla.eigh(m.stiffness(E).toarray(), m.mass_matrix(rho).toarray())
    R = np.tile(np.eye(2), (d.nn, 1))
    L = Phi.T @ np.stack([(m.whole_mass(rho) @ R[:, j])[m.free] for j in (0, 1)], -1)
    total = float(rho.sum() / 64)
    pc, sums = PeriodicCell.from_grid(d, E, rho), 0.0
    w1 = math.sqrt(lam[0])
    for w in (0.3 * w1, 0.97 * w1, 1.05 * w1, 2.2 * w1):
        want = total * np.eye(2) + np.einsum("j,ja,jb->ab", w * w / (lam - w * w), L, L)
        sums = max(sums, float(np.abs(pc.dynamic_mass(w) - want).max() / np.abs(want).max()))
    negative = float(pc.dynamic_mass(1.02 * w1)[0, 0])
    print("BW9 chain", err, "mass", dyn, "gap", g.bottom, a, g.top, b, "meshed cell", sums, "mass just above the resonance", negative, "at rest", total)
    assert err <= 1e-12 and dyn <= 1e-12 and sums <= 1e-9 and negative < 0
    assert g.bottom[0] - 1e-12 <= a <= g.bottom[1] and g.top[0] <= b <= g.top[1] + 1e-12 and g.open


# ---------------------------------------------------------------------------------------------------- design
def test_bw10_the_derivative_of_a_gap() -> None:
    """Derivative of the design response against differences, value below the sampled gap."""
    M, d = 10, Domain((10, 10), 0.1)
    r = RelativeBandGap(d, 3, LinearMass(d, 7.0, 1 / 7.0), 0.3)
    x = torch.tensor(np.clip(0.5 + 0.3 * RNG(0).standard_normal((M, M)), 0.05, 0.95), requires_grad=True)

    def f(z: torch.Tensor) -> torch.Tensor:
        return r(SimpleNamespace(domain=d, E=1 + 49 * z ** 3, xphys=z))
    v = f(x)
    v.backward()
    worst = 0.0
    assert x.grad is not None
    for seed in (1, 2):
        dx = torch.tensor(RNG(seed).standard_normal((M, M)))
        with torch.no_grad():
            fd = float((f(x + 1e-5 * dx) - f(x - 1e-5 * dx)) / 2e-5)
        worst = max(worst, abs(float((x.grad * dx).sum()) / fd - 1))
    f(x)
    W = np.stack([b.omega[:4] for b in r.last if isinstance(b, Bands)])
    lo, hi = W[:, 2].max(), W[:, 3].min()
    print("BW10", worst, "value", float(v.detach()), "sampled gap", 2 * (hi - lo) / (hi + lo))
    assert worst <= 1e-7 and float(v.detach()) <= 2 * (hi - lo) / (hi + lo) and len(W) == len(edges(2))


def test_bw11_long_waves() -> None:
    """Waves much longer than the cell against the homogenised stiffness and the mean density."""
    c = cell(8, square(8))
    C = homogenize_elasticity(Domain((8, 8), 0.125), c.E, 0.3).C
    out = {}
    for deg in (0, 30, 45):
        n = np.array([math.cos(math.radians(deg)), math.sin(math.radians(deg))])
        B = np.array([[n[0], 0], [0, n[1]], [n[1], n[0]]])
        want = np.sqrt(np.linalg.eigvalsh(B.T @ C @ B) / c.rho.mean())
        e = [np.abs(c.bands(s * n, 2).omega[:2] / s / want - 1).max() for s in (0.1, 0.05)]
        out[deg] = (want.round(4).tolist(), float(e[1]), math.log2(e[0] / e[1]))
    print("BW11 (speeds, deviation at 0.05 rad per cell, order)", out)
    assert all(v[1] <= 1e-3 and abs(v[2] - 2) <= 0.05 for v in out.values())


def study(n: int, stiffness: float | None, M: int = 16, iterations: int = 60, mirrors: bool = False) -> dict[str, Any]:
    cons: list[dict[str, Any]] = [{"response": "volume", "upper": 0.8}]
    if stiffness is not None:
        cons += [{"name": f"C{i}", "response": {"type": "effective_stiffness", "i": i, "j": i, "negate": True}, "upper": -stiffness} for i in (0, 1)]
    return {"material": {"E0": 1.0, "nu": 0.34, "rho": 1.0}, "domain": {"type": "box", "shape": [M, M], "h": 1.0 / M},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"}, "force": [1, 0]}]}],
            "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": 0.02},
            "chain": [{"type": "symmetry", "planes": {"x": "mid", "y": "mid"}}] * mirrors + [{"type": "density_filter", "rmin": 1.6, "periodic": True}, {"type": "heaviside_projection", "beta": 1.0}],
            "objective": {"type": "maximize", "response": {"type": "band_gap", "band": n, "density_ratio": 0.154, "per": 4}}, "constraints": cons, "optimizer": "mma",
            "schedule": {"type": "beta_continuation", "beta_max": 32, "every": 15}, "run": {"max_iter": iterations}}


def designed(stiffness: float | None) -> np.ndarray:
    s = build_setup(study(3, stiffness, mirrors=True)).study
    r2 = ((centres(16) - 0.5) ** 2).sum(-1)
    res = s.run(x0=np.asarray(s._reduce(np.clip(0.3 + 0.6 * np.exp(-r2 / 0.05), 0, 1).ravel())), max_iter=60)
    return np.asarray(res.xphys.reshape(16, 16) > 0.5)


def joined(big: int, lig: int) -> np.ndarray:
    """Blocks joined by ligaments in the middle of their sides."""
    b, lo, a = np.zeros((16, 16), bool), (16 - big) // 2, (16 - lig) // 2
    b[lo:lo + big, lo:lo + big] = b[a:a + lig, :] = b[:, a:a + lig] = True
    return b


@pytest.mark.slow
def test_bw12_demonstration_a_cell_that_stops_waves() -> None:
    """Demonstration D: a stiff heavy and a soft light material; gap proven for all waves, static stiffness, mass, a finite row of cells,
    a mesh twice as fine; what a demanded static stiffness costs, and what blocks with ligaments do."""
    E, rho, out = (0.02, 1.0), (0.154, 1.0), {}

    def static(c: PeriodicCell) -> float:
        C = homogenize_elasticity(Domain((16, 16), 1 / 16), c.E, 0.34).C
        return float(min(C[0, 0], C[1, 1]))
    for demand in (None, 0.15, 0.3):
        x = designed(demand)
        c = cell(16, x, E, rho, 0.34)
        g = c.gap(3, 0.02)
        w = 0.5 * (g.bottom[0] + g.top[1])
        out[demand] = {"width": np.round(g.width, 4).tolist(), "from": round(g.bottom[1], 4), "to": round(g.top[0], 4), "stiffness": round(static(c), 4), "mass": round(float(c.rho.mean()), 4),
                       "motion after 5 cells": abs(finite(x, 5, w, E, rho, 0.34)), "decay of the slowest wave": float(c.decay(w, 0).decay[0]), "solves": g.solves}
        print("\n".join("".join("#" if v else "." for v in row) for row in x), "\n")
    fine = cell(32, np.kron(x, np.ones((2, 2))), E, rho, 0.34).gap(3, 0.1)
    family = []
    for big, lig in ((14, 2), (14, 4), (12, 2), (12, 4), (12, 6), (10, 4), (10, 2), (8, 4)):
        c = cell(16, joined(big, lig), E, rho, 0.34)
        W = np.stack([c.bands(p, 4).omega[2:4] for p in edges(2, 4)])
        lo, hi = W[:, 0].max(), W[:, 1].min()
        family.append((big, lig, round(static(c), 3), round(2 * (hi - lo) / (hi + lo), 3)))
    best = max(v[3] for v in family if v[2] >= 0.3)
    print("BW12", json.dumps({str(k): v for k, v in out.items()}, indent=1), "mesh twice as fine", np.round(fine.width, 4), "blocks (size, ligament, stiffness, at most this gap)", family, "best that is stiff enough", best)
    a, m, b = out[None], out[0.15], out[0.3]
    assert a["width"][0] >= 0.8 and a["motion after 5 cells"] <= 1e-3 and b["motion after 5 cells"] <= 0.1
    assert m["stiffness"] >= 0.1425 and b["stiffness"] >= 0.285 and a["width"][0] > m["width"][1] and m["width"][0] > b["width"][1]
    assert b["width"][0] > best and fine.open and fine.width[1] >= 0.8 * b["width"][0]


def test_bw13_study_files(tmp_path: Any) -> None:
    """The response and the report in a study file; hertz; refusals."""
    c = study(3, None, 10, 12)
    c["domain"]["keep"] = [{"type": "box", "lo": [0.3, 0.3], "hi": [0.7, 0.7]}]
    c["post"] = [{"type": "band_structure", "density_ratio": 0.154, "band": 3, "tol": 0.05, "per": 4}]
    st = build_setup(c)
    res = st.study.run(max_iter=12)
    out = [fn(res, st.study, tmp_path) for _, fn in st.post][0]
    rec = json.loads((tmp_path / "band_structure.json").read_text())
    rows = (tmp_path / "band_structure.csv").read_text().splitlines()
    print("BW13", out["summary"], "history", [round(-v, 3) for v in res.history["f0"][::4]])
    x = np.asarray(res.xphys)
    from toporlogy.optimization.benchmark import binarize
    b = binarize(x, st.study.domain, None, 0.5)
    d = st.study.domain
    again = PeriodicCell.from_grid(d, 0.02 + 0.98 * np.asarray(b).ravel(), 0.154 + 0.846 * np.asarray(b).ravel(), 0.34).bands(np.pi * np.array(rec["phases_over_pi"][5]), 8).omega[:8] / (2 * np.pi)
    assert np.abs(again / np.array(rec["bands_hz"][5]) - 1).max() <= 1e-9 and rec["open"] and rec["band"] == 3 and len(rows) == 14
    c["post"][0].update(tol=0.001, most=60)
    late = build_setup(c)
    rest = late.post[0][1](res, st.study, None)
    assert not rest["open"] and "boxes of phases are open" in rest["undecided"]
    for bad, text in (({"density_ratio": 0.0}, "density_ratio"), ({"band": 0}, "n >= 1"), ({"phases": "corners"}, "phases")):
        q = json.loads(json.dumps(study(3, None, 10)))
        q["objective"]["response"].update(bad)
        with pytest.raises(ConfigError, match=text):
            build_setup(q)


def test_bw15_post_hoc_a_start_that_is_nearly_right() -> None:
    """The waves of the last design as the start for the next one: vectors that are good to some digits have to get better. The first
    version dropped their corrections as rounding and never settled."""
    c, worst, sizes = cell(16, square(16)), 0.0, []
    for change in (1e-3, 1e-6, 1e-9, 0.0):
        E = c.E.copy()
        E[[40, 41, 150]] *= 1 + change                                                                     # a few elements only
        for p in ([0.0, 0.0], [np.pi, 0.0], [0.4, 1.1]):
            K, M = c.matrices(p)
            r = lowest_hermitian(K, M, 6, c._mass_below(), c.with_fields(E=E).bands(p, 6).X)
            ref = sla.eigh(K.toarray(), M.toarray(), eigvals_only=True, subset_by_index=[0, 11])
            worst = max(worst, float(np.abs(r.lam - ref[:len(r.lam)]).max() / ref[6]))
            sizes.append(r.size)
    print("BW15", worst, "size of the space", sizes)
    assert worst <= 1e-10 and max(sizes) <= 120


def test_bw14_refusals() -> None:
    """Lattices that are not the period of the cell, unknowns without mass, phases of the wrong size, a direction out of the plane."""
    c = cell(4, square(4))
    for lat, text in (([[0.5, 0.0], [0.0, 1.0]], "not the period of the cell"), ([[1.1, 0.0], [0.0, 1.0]], "no two nodes"), ([[1.0, 0.0], [2.0, 0.0]], "independent")):
        with pytest.raises(ValueError, match=text):
            PeriodicCell(c.points, lat, c.cells, c.Ke, c.Me, 2, c.kind, c.E, c.rho)
    with pytest.raises(ValueError, match="mass"):
        PeriodicCell(c.points, c.lattice, c.cells, c.Ke, 0.0 * c.Me, 2, c.kind, c.E, c.rho).bands([0, 0], 2)
    with pytest.raises(ValueError, match="phase"):
        c.bands([0.0], 2)
    with pytest.raises(ValueError, match="finite and > 0"):
        c.with_fields(E=0.0)
    strip = PeriodicCell.from_grid(Domain((4, 4), 0.25), 1.0, 1.0, along=[0])
    with pytest.raises(ValueError, match="span"):
        strip.group_velocity(strip.bands([1.0], 2), [0.0, 1.0])
    assert D_plane_stress(0.3).shape == (3, 3)
