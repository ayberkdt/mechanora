"""GP_G9a: triangles for shells (docs/foundations/prereg/GP_G9a_triangle_shell.md)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.laminate import Laminate
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.blocks import cell_support
from toporlogy.fem.mesh.cells import cell_kind, cell_kinds
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.shell import ShellMesh, parametric_surface
from toporlogy.fem.shell_triangles import SixNodeShell, TriangleShell, smooth_directors
from toporlogy.fem.structure import MatrixStructure, ShellStructure, check_structure, static_solution

PLY = ElasticTensor.orthotropic(171.42, 9.08, 9.08, 5.29, 5.29, 9.08 / 2.9, 0.32, 0.32, 0.45)
UNSYMMETRIC = LaminateSection(Laminate.from_angles(PLY, [0, 35, -60, 90], 0.005, None, rho=1.0), offset=0.003)


def halves(F: np.ndarray, way: str, nx: int) -> np.ndarray:
    """Every quadrilateral in two triangles: diagonals "one way", "crossed" or "by lot"."""
    i = np.arange(len(F))
    first = {"one way": np.ones(len(F), bool), "crossed": (i % nx + i // nx) % 2 == 0,
             "by lot": np.random.default_rng(1).random(len(F)) < 0.5}[way][:, None]
    a, b, c, d = F.T
    return np.concatenate([np.where(first, np.stack([a, b, c], 1), np.stack([a, b, d], 1)),
                           np.where(first, np.stack([a, c, d], 1), np.stack([b, c, d], 1))])


def square(n: int, side: float = 1.0, move: float = 0.0) -> ShellMesh:
    d = np.zeros((2, n + 1, n + 1))
    d[:, 1:-1, 1:-1] = move / n * np.random.default_rng(3).uniform(-1, 1, (2, n - 1, n - 1))

    def at(s, t):
        i, j = np.rint(s * n).astype(int), np.rint(t * n).astype(int)
        return side * (s + d[0, j, i]), side * (t + d[1, j, i]), 0 * s
    return parametric_surface(at, n, n)


def test_ts1_rigid_motions_and_the_rules_of_structures():
    m = parametric_surface(lambda s, t: (np.sin(1.2 * s), 2 * t, np.cos(1.2 * s) + 0.3 * s * t), 5, 4)
    X = m.nodes + 0.03 * np.random.default_rng(0).normal(size=m.nodes.shape)
    for shear in ("mitc3+", "mitc3"):
        s = TriangleShell(X, halves(m.facets, "by lot", 5), UNSYMMETRIC, axis=(0, 1, 0), shear=shear)
        val = np.linalg.eigvalsh(s.stiffness().toarray())
        assert np.abs(val[:6]).max() <= 1e-10 * val[-1] and val[6] > 1e3 * np.abs(val[:6]).max(), val[:8] / val[-1]
    s.fix(m.node_sets["left"]).pressure(1.0)
    found = check_structure(s)
    assert found and all(f.ok for f in found.values()), found


def _constant(X: np.ndarray, e: np.ndarray) -> np.ndarray:
    x, y = X[:, 0], X[:, 1]
    ex, ey, gxy, kx, ky, kxy = e
    w = -0.5 * (kx * x ** 2 + ky * y ** 2 + kxy * x * y)
    return np.stack([ex * x + 0.5 * gxy * y, ey * y + 0.5 * gxy * x, w, -(ky * y + 0.5 * kxy * x),
                     kx * x + 0.5 * kxy * y, 0 * x], 1).ravel()


@pytest.mark.parametrize("mixed", [False, True], ids=["triangles", "with quadrilaterals"])
def test_ts2_patch(mixed):
    m = square(4, 0.2, 0.35)
    q = np.arange(16) % 3 == 0 if mixed else np.zeros(16, bool)
    T = TriangleShell(m.nodes, halves(m.facets, "by lot", 4)[np.tile(~q, 2)], UNSYMMETRIC)
    K = T.stiffness()
    if mixed:
        Q = LaminatedShell(ShellMesh(m.nodes, m.facets[q]), UNSYMMETRIC)
        K = K + Q.assemble(Q.KE)
    X = m.nodes
    rim = np.flatnonzero((np.abs(X[:, :2] - 0.1) > 0.1 - 1e-9).any(axis=1))
    b = (6 * rim[:, None] + np.arange(6)).ravel()
    i = np.setdiff1d(np.arange(6 * len(X)), b)
    K = K.tocsr()
    for k in range(6):
        e = np.zeros(6)
        e[k] = 1e-3
        u = _constant(X, e)
        ui = np.linalg.solve(K[i][:, i].toarray(), -K[i][:, b] @ u[b])
        scale = np.abs(u.reshape(-1, 6)).max(axis=0)
        scale = np.where(scale > 0, scale, np.abs(u).max())
        assert (np.abs(ui - u[i]) / scale[i % 6]).max() <= 1e-7
        want = UNSYMMETRIC.matrix @ np.append(e, [0.0, 0.0])
        v = u.copy()
        v[i] = ui
        assert np.abs(T.resultants(v) - want).max() <= 1e-6 * np.abs(want).max()


def plate(n: int, t: float, edge: str, way: str, shear: str = "mitc3+") -> float:
    """Deflection in the middle over that of the thin plate and what shear adds to it."""
    E, nu = 200e3, 0.3
    m = square(n)
    s = TriangleShell(m.nodes, halves(m.facets, way, n), LaminateSection.isotropic(E, nu, t), shear=shear)
    X = m.nodes
    for k in range(2):
        on = np.flatnonzero(np.abs(X[:, k] - 0.5) > 0.5 - 1e-9)
        s.fix(on, range(6) if edge == "clamped" else (0, 1, 2, 3 + k))
    s.pressure(1.0)
    w = static_solution(s).values("displacement")[np.argmin(((X[:, :2] - 0.5) ** 2).sum(axis=1)), 2]
    D, Gk = E * t ** 3 / 12.0 / (1.0 - nu ** 2), 5.0 / 6.0 * E / 2.0 / (1.0 + nu) * t
    thin = 0.00126532 if edge == "clamped" else 0.00406235
    return float(w / (thin / D + 0.0737 / Gk))       # 0.0737: the membrane under a pressure, exact for hard support


@pytest.mark.parametrize("way", ["one way", "crossed", "by lot"])
@pytest.mark.parametrize("edge", ["clamped", "simple"])
@pytest.mark.parametrize("slender", [1e2, 1e3, 1e4])
def test_ts3_no_locking(slender, edge, way):
    e = [plate(n, 1.0 / slender, edge, way) - 1.0 for n in (16, 32)]
    order = math.log2(abs(e[0] / e[1]))
    print(f"TS3 {edge} {way} {slender:g}: {e[0]:+.2e} {e[1]:+.2e}, order {order:.2f}")
    assert abs(e[1]) <= 0.01 and order >= 1.7


def test_ts4_the_control_locks():
    assert plate(16, 1e-3, "clamped", "one way", "mitc3") < 0.5


def _corner(m: ShellMesh, a: str, b: str) -> int:
    return int(np.intersect1d(m.node_sets[a], m.node_sets[b])[0])


def test_ts5_roof_and_hemisphere():
    n = 64
    m = parametric_surface(lambda s, t: (25 * np.sin(np.deg2rad(40) * s), 25 * t, 25 * np.cos(np.deg2rad(40) * s)), n, n)
    s = TriangleShell(m.nodes, halves(m.facets, "crossed", n), LaminateSection.isotropic(4.32e8, 0.0, 0.25),
                      axis=(0, 1, 0))
    for name, c in {"left": (0, 4, 5), "top": (1, 3, 5), "bottom": (0, 2)}.items():
        s.fix(m.node_sets[name], c)
    s.traction((0.0, 0.0, -90.0))
    roof = -static_solution(s).values("displacement")[_corner(m, "right", "top"), 2] / 0.3020

    def ball(a, b):
        th, ph = np.pi / 2 * a, np.deg2rad(72.0) * b
        return 10 * np.cos(ph) * np.cos(th), 10 * np.cos(ph) * np.sin(th), 10 * np.sin(ph)
    m = parametric_surface(ball, n, n)
    s = TriangleShell(m.nodes, halves(m.facets, "crossed", n), LaminateSection.isotropic(6.825e7, 0.3, 0.04),
                      axis=(0, 0, 1))
    a, b = _corner(m, "left", "bottom"), _corner(m, "right", "bottom")
    s.fix(m.node_sets["left"], (1, 3, 5)).fix(m.node_sets["right"], (0, 4, 5)).fix([a], (2,))
    s.force([a], (1, 0, 0, 0, 0, 0)).force([b], (0, -1, 0, 0, 0, 0))
    hemisphere = static_solution(s).values("displacement")[a, 0] / 0.093597
    print(f"TS5 roof {roof - 1:+.2e}, hemisphere {hemisphere - 1:+.2e}")
    assert abs(roof - 1) <= 0.01 and abs(hemisphere - 1) <= 0.02


def test_ts6_mass_and_frequency():
    rho, t, E, nu = 2.7, 0.02, 70e3, 0.33
    sec = LaminateSection.isotropic(E, nu, t, rho=rho)
    f = []
    for n in (12, 24):
        m = square(n, move=0.2)
        s = TriangleShell(m.nodes, halves(m.facets, "by lot", n), sec)
        M, X = s.mass(), m.nodes
        for c in range(3):
            v = np.zeros(6 * len(X))
            v[c::6] = 1.0
            assert v @ (M @ v) == pytest.approx(rho * t, rel=1e-12)
        spin = np.zeros((len(X), 6))                              # about z: ∫ (x² + y²)
        spin[:, 0], spin[:, 1], spin[:, 5] = -X[:, 1], X[:, 0], 1.0
        assert spin.ravel() @ (M @ spin.ravel()) == pytest.approx(rho * t * 2.0 / 3.0, rel=1e-12)
        roll = np.zeros((len(X), 6))                              # about x: ∫ (y² + z²)
        roll[:, 2], roll[:, 3] = X[:, 1], 1.0
        assert roll.ravel() @ (M @ roll.ravel()) == pytest.approx(rho * (t / 3.0 + t ** 3 / 12.0), rel=1e-12)
        for k in range(2):
            s.fix(np.flatnonzero(np.abs(X[:, k] - 0.5) > 0.5 - 1e-9), (0, 1, 2, 3 + k))
        f.append(float(modal_analysis(structural_model(s), 1).frequency[0]))
    k2, D = 2.0 * math.pi ** 2, E * t ** 3 / 12.0 / (1.0 - nu ** 2)
    Gk = 5.0 / 6.0 * E / 2.0 / (1.0 + nu) * t
    # Mindlin plate, simply supported (hard): the smaller root of the two for w and the rotation of one wave
    a, b = rho * t, rho * t ** 3 / 12.0
    A = np.array([[Gk * k2, -Gk * math.sqrt(k2)], [-Gk * math.sqrt(k2), D * k2 + Gk]])
    want = math.sqrt(np.linalg.eigvals(np.linalg.solve(np.diag([a, b]), A)).real.min()) / 2.0 / math.pi
    e = [v / want - 1.0 for v in f]
    print(f"TS6 frequency {e[0]:+.2e} {e[1]:+.2e}")
    assert abs(e[1]) <= 0.01 and math.log2(abs(e[0] / e[1])) >= 1.7


@pytest.mark.parametrize("shape", ["plate", "half cylinder"])
def test_ts7_both_kinds_share_their_nodes(shape):
    n, sec = 16, LaminateSection.isotropic(200e3, 0.3, 0.02)
    m = square(n) if shape == "plate" else parametric_surface(
        lambda s, t: (np.sin(np.pi * s) / np.pi, t, np.cos(np.pi * s) / np.pi), n, n)
    X, F = m.nodes, m.facets
    rng = np.random.default_rng(5)
    out = {}
    for name, q in {"quadrilaterals": np.ones(len(F), bool), "both": rng.random(len(F)) < 0.5,
                    "triangles": np.zeros(len(F), bool)}.items():
        T = halves(F, "crossed", n)[np.tile(~q, 2)]
        d = smooth_directors(X, {k: c for k, c in {"Q4": F[q], "T3": T}.items() if len(c)})
        K, f = None, np.zeros(6 * len(X))
        if q.any():
            Q = LaminatedShell(ShellMesh(X, F[q]), sec, axis=(0, 1, 0), directors=d["Q4"])
            K, f = ShellStructure(Q).stiffness(), f + Q.surface_load((0.0, 0.0, 1.0))
        if len(T):
            s = TriangleShell(X, T, sec, axis=(0, 1, 0), directors=d["T3"]).traction((0.0, 0.0, 1.0))
            K, f = s.stiffness() if K is None else K + s.stiffness(), f + s.loads()[1][:, 0]
        rim = np.concatenate([m.node_sets["left"], m.node_sets["right"]])
        held = (6 * rim[:, None] + np.arange(6)).ravel()
        whole = MatrixStructure(TriangleShell(X, halves(F, "crossed", n), sec, axis=(0, 1, 0)).unknowns(), K, None, f, held)
        out[name] = float(np.abs(static_solution(whole).values("displacement")).max())
    lo, hi = sorted((out["quadrilaterals"], out["triangles"]))
    print("TS7", shape, out)
    assert lo * 0.995 <= out["both"] <= hi * 1.005


def six(X: np.ndarray, T: np.ndarray, move: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Triangles with a node in the middle of every edge, moved by ``move`` of its length."""
    edges = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    one, back = np.unique(edges, axis=0, return_inverse=True)
    mid = X[one].mean(axis=1)
    if move:
        inner = np.bincount(back.ravel()) == 2
        d = np.random.default_rng(7).uniform(-move, move, (len(one), 1)) * (X[one[:, 1]] - X[one[:, 0]])
        mid[inner] += d[inner]
    return np.concatenate([X, mid]), np.column_stack([T, len(X) + back.reshape(3, -1).T])


def test_ts10_six_nodes_rigid_patch_mass():
    m = parametric_surface(lambda s, t: (np.sin(1.2 * s), 2 * t, np.cos(1.2 * s) + 0.3 * s * t), 4, 3)
    X, c = six(m.nodes + 0.03 * np.random.default_rng(0).normal(size=m.nodes.shape), halves(m.facets, "by lot", 4))
    val = np.linalg.eigvalsh(SixNodeShell(X, c, UNSYMMETRIC, axis=(0, 1, 0)).stiffness().toarray())
    assert np.abs(val[:6]).max() <= 1e-10 * val[-1] and val[6] > 1e3 * np.abs(val[:6]).max(), val[:8] / val[-1]
    m = square(4, 0.2, 0.35)
    X, c = six(m.nodes, halves(m.facets, "by lot", 4), 0.08)
    s = SixNodeShell(X, c, UNSYMMETRIC)
    K = s.stiffness().tocsr()
    rim = np.flatnonzero((np.abs(X[:, :2] - 0.1) > 0.1 - 1e-9).any(axis=1))
    b = (6 * rim[:, None] + np.arange(6)).ravel()
    i = np.setdiff1d(np.arange(6 * len(X)), b)
    for k in range(6):
        u = _constant(X, 1e-3 * np.eye(6)[k])
        ui = np.linalg.solve(K[i][:, i].toarray(), -K[i][:, b] @ u[b])
        scale = np.abs(u.reshape(-1, 6)).max(axis=0)
        scale = np.where(scale > 0, scale, np.abs(u).max())
        assert (np.abs(ui - u[i]) / scale[i % 6]).max() <= 1e-7, k
        v = u.copy()
        v[i] = ui
        W = 0.5 * v @ (K @ v)
        assert pytest.approx(0.5 * 0.04 * 1e-6 * UNSYMMETRIC.matrix[k, k], rel=1e-6) == W
    M = s.mass()
    move = np.zeros((len(X), 6))
    move[:, 2] = 1.0
    turn = np.column_stack([-X[:, 1], X[:, 0], 0 * X[:, 0], 0 * X[:, 0], 0 * X[:, 0], 0 * X[:, 0]])
    rho_t = 4 * 0.005
    assert move.ravel() @ (M @ move.ravel()) == pytest.approx(rho_t * 0.04, rel=1e-12)
    assert turn.ravel() @ (M @ turn.ravel()) == pytest.approx(rho_t * 0.04 * 2 * 0.04 / 3, rel=1e-12)


def plate_six(n: int, t: float, edge: str, way: str) -> float:
    E, nu = 200e3, 0.3
    m = square(n)
    X, c = six(m.nodes, halves(m.facets, way, n))
    s = SixNodeShell(X, c, LaminateSection.isotropic(E, nu, t))
    for k in range(2):
        on = np.flatnonzero(np.abs(X[:, k] - 0.5) > 0.5 - 1e-9)
        s.fix(on, range(6) if edge == "clamped" else (0, 1, 2, 3 + k))
    s.pressure(1.0)
    w = static_solution(s).values("displacement")[np.argmin(((X[:, :2] - 0.5) ** 2).sum(axis=1)), 2]
    D, Gk = E * t ** 3 / 12.0 / (1.0 - nu ** 2), 5.0 / 6.0 * E / 2.0 / (1.0 + nu) * t
    return float(w / ((0.00126532 if edge == "clamped" else 0.00406235) / D + 0.0737 / Gk))


@pytest.mark.parametrize("way", ["one way", "crossed", "by lot"])
@pytest.mark.parametrize("edge", ["clamped", "simple"])
@pytest.mark.parametrize("slender", [1e2, 1e3, 1e4])
def test_ts11_six_nodes_do_not_lock(slender, edge, way):
    e = [plate_six(n, 1.0 / slender, edge, way) - 1.0 for n in (8, 16)]
    order = math.log2(abs(e[0] / e[1]))
    print(f"TS11 {edge} {way} {slender:g}: {e[0]:+.2e} {e[1]:+.2e}, order {order:.2f}")
    assert abs(e[1]) <= 0.01 and order >= 1.7


def test_ts12_six_nodes_bend_in_their_plane():
    E, nu, t, L, h, P = 210e3, 0.3, 2.0, 100.0, 10.0, 5.0
    want = P * L ** 3 / (3.0 * E * t * h ** 3 / 12.0) + 1.2 * P * L / (E / 2.0 / (1.0 + nu) * t * h)
    m = parametric_surface(lambda a, b: (L * a, h * b, 0 * a), 10, 1)
    X, c = six(m.nodes, halves(m.facets, "one way", 10))
    s = SixNodeShell(X, c, LaminateSection.isotropic(E, nu, t))
    s.fix(np.flatnonzero(X[:, 0] < 1e-9))
    end = np.flatnonzero(X[:, 0] > L - 1e-9)
    part = np.where(np.abs(X[end, 1] - 0.5 * h) < 1e-9, 4.0, 1.0) / 6.0
    for k, q in zip(end, part):
        s.force([k], [0.0, P * q, 0.0, 0.0, 0.0, 0.0])
    v = static_solution(s).values("displacement")[end, 1] @ part / want
    print(f"TS12: {v:.4f}")
    assert abs(v - 1.0) <= 0.03


def test_ts8_the_table_of_cells_is_true():
    sec, table = LaminateSection.isotropic(1.0, 0.3, 0.1), cell_support()
    for k in cell_kinds():
        e = cell_kind(k)
        X = np.zeros((e.n_nodes, 3))
        X[:, :e.dim] = e.nodes
        cell, took = np.arange(e.n_nodes)[None], False
        for make in (lambda c, X=X: TriangleShell(X, c, sec), lambda c, X=X: SixNodeShell(X, c, sec),
                     lambda c, X=X: LaminatedShell(ShellMesh(X, c), sec)):
            try:
                make(cell)
                took = e.dim == 2
            except (ValueError, IndexError):
                pass
        assert table[k]["shell"] == took, k
