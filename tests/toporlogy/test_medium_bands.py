"""RB1: bounds of the waves of a periodic medium, for all phases at once (prereg RB1_medium_bands.md)."""
from __future__ import annotations

import itertools
import json
import math
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.optimize as sopt

from toporlogy.configuration.build import build_setup
from toporlogy.core.domain import Domain
from toporlogy.fem import pixel_medium as pm
from toporlogy.fem.bloch import PeriodicCell
from toporlogy.fem.elements import D_iso, D_plane_strain, D_plane_stress
from toporlogy.fem.pixel_medium import PixelMedium, bounding_element
from toporlogy.solvers.phase_cover import PhaseFamily, PhaseWaves, cover_phases

RNG = np.random.default_rng
HEX = np.array([[1.0, 0.0], [0.5, 0.75 ** 0.5]])


# ---------------------------------------------------------------------------------------------------- one pixel
def fine(C: Any, A: np.ndarray, cells: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Energy, mass and moments Λ of the conforming functions of second degree on a pixel cut into cells^d, assembled from
    products of one-dimensional matrices: independent of the module except for the order of the moments."""
    dim, C = len(A), pm._law(C, len(A))
    A = A / abs(np.linalg.det(A)) ** (1 / dim)
    n, h = 2 * cells + 1, 1.0 / cells
    S, M, B = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    s = np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]]) / (3 * h)
    m = np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]]) * h / 30
    b = np.array([[-3, -4, 1], [4, 0, -4], [-1, 4, 3]]) / 6                                                   # ∫ N_a′ N_b
    for e in range(cells):
        on = np.ix_(range(2 * e, 2 * e + 3), range(2 * e, 2 * e + 3))
        S[on] += s
        M[on] += m
        B[on] += b
    one = M @ np.ones(n)
    x = M @ (np.linspace(-0.5, 0.5, n) * math.sqrt(12))
    iA, nc = np.linalg.inv(A), len(C)
    nt = 1 if nc == dim else dim
    T = [pm._traction(e, nc) for e in np.eye(dim)]
    K = np.zeros((n ** dim * nt,) * 2)
    for j, k in itertools.product(range(dim), repeat=2):                                        # derivatives along the sides
        parts = [S if a == j == k else B if a == j else B.T if a == k else M for a in range(dim)]
        D = sum(iA[i, j] * iA[q, k] * T[i] @ C @ T[q].T for i in range(dim) for q in range(dim))
        G = parts[0]
        for p in parts[1:]:
            G = np.kron(G, p)
        K += np.kron(G, D)
    mass = M
    for _ in range(dim - 1):
        mass = np.kron(mass, M)

    def product(v: list[np.ndarray]) -> np.ndarray:
        out = v[0]
        for w in v[1:]:
            out = np.kron(out, w)
        return out
    rows = [product([one] * dim)] + [product([x if a == j else one for a in range(dim)]) for j in range(dim)]
    for a, end in itertools.product(range(dim), (0, n - 1)):
        rest = [j for j in range(dim) if j != a]
        for f in [None, *rest]:
            rows.append(product([np.eye(n)[end] if j == a else x if j == f else one for j in range(dim)]))
    return K, np.kron(mass, np.eye(nt)), np.kron(np.array(rows), np.eye(nt))


PIXELS = {"scalar": (1.0, np.eye(2), 10), "scalar, 60 degrees": (1.0, HEX, 10), "plane stress": (D_plane_stress(0.3), np.eye(2), 8),
          "plane strain, skew": (D_plane_strain(0.4), np.array([[1.0, 0.1], [0.3, 0.8]]), 8), "scalar in space": (1.0, np.eye(3), 3),
          "solid": (D_iso(0.3), np.eye(3), 2)}


def test_mb1_the_inequality_holds_for_every_function_on_a_pixel() -> None:
    """a − sb − Z(Λ) on a fine space of functions has no negative eigenvalue; for s = 0 the fields with linear strains lose nothing.
    Without the last term of the mass the inequality is false: the check would see it."""
    out = {}
    for name, (C, A, cells) in PIXELS.items():
        e = bounding_element(C, A)
        K, M, L = fine(C, A, cells)
        inside = np.diag((np.arange(len(e.K)) < e.inner).astype(float))
        worst, blind = [], []
        for eta in (0.0, 0.05, 0.3, 0.7):
            s = eta / e.k0
            for rest, into in ((e.rest, worst), (0.0 * e.rest, blind)):
                Z = e.K - s * (inside + 2.0 / (1.0 - eta) * rest)
                into.append(float(sla.eigh(K - s * M - L.T @ Z @ L, K + (1.0 + s) * M, eigvals_only=True, subset_by_index=[0, 0])[0]))
        X = RNG(0).standard_normal((40, len(A)))                                                 # quadratic polynomials
        n = 2 * cells + 1
        t = np.stack(np.meshgrid(*[np.linspace(-0.5, 0.5, n)] * len(A), indexing="ij"), -1).reshape(-1, len(A))
        u = np.stack([np.kron((t @ x) ** 2 + t @ x[::-1], np.eye(1 if np.ndim(C) == 0 else len(A))[i % (1 if np.ndim(C) == 0 else len(A))])
                      for i, x in enumerate(X)], 1)
        a = np.einsum("in,ij,jn->n", u, K, u)
        exact = np.abs(np.einsum("in,ij,jn->n", L @ u, e.K, L @ u) / a - 1).max()
        out[name] = (min(worst), exact, blind)
        assert min(worst) > -1e-9 and exact < 1e-8 and blind[0] > -1e-9 and max(blind[1:]) < -1e-3
    print("MB1 (least eigenvalue, quadratic fields, least eigenvalues without the last term)", out)


def test_mb2_the_constants_of_the_element() -> None:
    """k₁ against a closed form, k₀ against functions that have no moments: above, and not far above."""
    square, cube = bounding_element(1.0, np.eye(2)), bounding_element(1.0, np.eye(3))
    first = 1.0 / (2.0 * np.pi ** 2)                                     # cos πx cos πy, orthogonal to the linear polynomials
    out: dict[str, Any] = {"k1": (square.k1 / first, cube.k1 / first)}
    assert 1.0 <= square.k1 / first <= 1.03 and 1.0 <= cube.k1 / first <= 1.15
    for name, (C, A, cells) in PIXELS.items():
        K, M, L = fine(C, A, cells)
        Z = sla.null_space(L)
        low = float(sla.eigh(Z.T @ M @ Z, Z.T @ K @ Z, eigvals_only=True)[-1])                    # sup |w|²/a(w, w) of fewer w
        e = bounding_element(C, A)
        out[name] = (e.k0, e.k0 / low)
        assert 1.0 <= e.k0 / low <= (1.15 if len(A) == 2 else 1.75)
    a, b = bounding_element(D_plane_stress(0.3), np.eye(2), 4), bounding_element(D_plane_stress(0.3), np.eye(2), 10)
    out["parts 4, 10"] = (a.k0, b.k0)
    print("MB2", out)
    assert b.k0 < a.k0
    for wrong in (lambda: bounding_element(1.0, [[1, 0], [1, 1e-4]]), lambda: bounding_element([[1, 2], [2, 1]], np.eye(2)),
                  lambda: bounding_element(np.eye(4), np.eye(2)), lambda: bounding_element(1.0, np.eye(2), 1)):
        with pytest.raises(ValueError):
            wrong()


# ---------------------------------------------------------------------------------------------------- one phase
def plane_waves(phase: Any, lattice: np.ndarray, C: Any, nu: float | None, n: int, reach: int = 4) -> np.ndarray:
    """λ of the uniform medium: Christoffel's equation for every reciprocal vector."""
    dim, C = len(lattice), pm._law(C, len(lattice))
    G = 2 * np.pi * np.array(list(itertools.product(range(-reach, reach + 1), repeat=dim)))
    k = (np.asarray(phase) + G) @ np.linalg.inv(lattice).T
    if len(C) == dim:
        return np.sort(np.einsum("ki,ij,kj->k", k, C, k))[:n]
    B = np.stack([sum(q[i] * pm._traction(e, len(C)) for i, e in enumerate(np.eye(dim))) for q in k])
    return np.sort(np.linalg.eigvalsh(B @ C @ np.swapaxes(B, 1, 2)).ravel())[:n]


def test_mb3_uniform_media() -> None:
    """Plane waves lie between the bounds, for every lattice, law and phase; the bounds close with the fourth power of the pixels."""
    out = {}
    for name, C, lattice, sizes in (("plane stress", D_plane_stress(0.3), np.eye(2), (4, 8, 16)), ("plane strain, 60 degrees", D_plane_strain(0.4), HEX, (4, 8, 16)),
                                    ("scalar, oblong", 1.0, np.diag([1.0, 0.6]), (4, 8, 16)), ("solid", D_iso(0.25), np.eye(3), (2, 3, 4))):
        dim, gaps, sides = len(lattice), [], []
        for N in sizes:
            m = PixelMedium(np.full((N,) * dim, 2.0), np.full((N,) * dim, 3.0), C, lattice)
            worst = [0.0, 0.0]
            for p in RNG(1).uniform(-np.pi, np.pi, (3, dim)):
                exact = plane_waves(p, lattice, C, None, 6) * 2.0 / 3.0
                lo, up = (v ** 2 / exact - 1.0 for v in m.bands(p, 6))
                assert (lo <= 1e-9).all() and (up >= -1e-9).all()
                worst = [min(worst[0], float(lo.min())), max(worst[1], float(up.max()))]
            gaps.append(worst)
            sides.append(N)
        order = [math.log(gaps[-2][i] / gaps[-1][i]) / math.log(sides[-1] / sides[-2]) for i in (0, 1)]
        out[name] = (np.array(gaps).round(7).tolist(), np.round(order, 2).tolist())
        assert min(order) >= (3.7 if dim == 2 else 3.2) and abs(gaps[-1][0]) <= (6e-4 if dim == 2 else 0.05)
    print("MB3 (lower, upper) relative to the plane waves; orders", out)


def layered(phase: Any, h: float, E: tuple[float, float], rho: tuple[float, float], top: float, height: float = 1.0) -> list[float]:
    """ω below ``top`` of scalar waves in two layers, 1 long, the first h thick, cell 1 x height: roots of the closed relation for every
    wave number along the layers."""
    out = []
    for m in range(-3, 4):
        k2 = (phase[1] + 2 * np.pi * m) / height

        def f(w: float, k2: float = k2) -> float:
            q = [np.sqrt(complex(r * w * w / e - k2 * k2)) + 1e-14 for e, r in zip(E, rho, strict=True)]
            a, b, z = q[0] * h, q[1] * (1 - h), E[0] * q[0] / (E[1] * q[1])
            return float((np.cos(a) * np.cos(b) - 0.5 * (z + 1 / z) * np.sin(a) * np.sin(b)).real - math.cos(phase[0]))
        grid = np.linspace(1e-3, top, 4001)
        v = np.array([f(w) for w in grid])
        out += [sopt.brentq(f, a, b, xtol=1e-13) for a, b, x, y in zip(grid[:-1], grid[1:], v[:-1], v[1:], strict=True) if x * y < 0]
    return sorted(out)


def test_mb4_layered_media() -> None:
    """Scalar waves of all directions in two layers, and pressure and shear waves across them, against closed relations."""
    E, rho, out = (1.0, 20.0), (1.0, 5.0), []
    x = (np.arange(8) + 0.5) / 8
    soft = np.repeat((x < 0.375)[:, None], 8, 1)
    m = PixelMedium(np.where(soft, E[0], E[1]), np.where(soft, rho[0], rho[1]), 1.0)
    for p in ((0.7, 0.4), (2.5, -1.9), (3.0, 3.0)):
        exact = np.array(layered(p, 0.375, E, rho, 14.0))[:6]
        lo, up = m.bands(p, 6)
        out.append((float((lo / exact - 1).min()), float((up / exact - 1).max())))
        assert (lo <= exact * (1 + 1e-9)).all() and (up >= exact * (1 - 1e-9)).all()
    C = D_plane_stress(0.3)
    thin = PixelMedium(np.where(soft, E[0], E[1])[:, :1], np.where(soft, rho[0], rho[1])[:, :1], C, np.diag([1.0, 0.125]))
    for p in (0.7, 2.5):
        w = np.sort([v for c in (C[0, 0], C[2, 2]) for v in layered((p, 0.0), 0.375, (E[0] * c, E[1] * c), rho, 12.0, 0.125)])
        only = np.array([v for v in w if v < 10.0])[:4]
        lo, up = thin.bands((p, 0.0), 4)
        out.append((float((lo / only - 1).min()), float((up / only - 1).max())))
        assert (lo <= only * (1 + 1e-9)).all() and (up >= only * (1 - 1e-9)).all()
    print("MB4 (lower, upper) relative to the closed relations", out)
    assert min(v[0] for v in out) > -0.01 and max(v[1] for v in out) < 0.01


def test_mb5_refinement_holes_and_corner_contacts() -> None:
    """The same medium with finer pixels: every lower bound lies below every upper one, and they approach each other, with stiff corners, with
    holes, with floating pieces. Pieces that touch at a corner are not joined: the medium has them free, elements do not."""
    C, out = D_plane_stress(0.3), {}
    a = np.zeros((4, 4), bool)
    a[1:3, 1:4] = True
    frame = np.ones((4, 4), bool)
    frame[1:3, 1:3] = False
    alone = np.zeros((4, 4), bool)
    alone[:2, :3] = True
    for name, on, soft in (("stiff inclusion", a, (1.0, 1.0)), ("holes", frame, (0.0, 0.0)), ("floating", alone, (0.0, 0.0))):
        lows, ups = [], []
        for k in (1, 2, 4):
            x = np.kron(on, np.ones((k, k))) > 0
            lo, up = PixelMedium(np.where(x, 50.0, soft[0]), np.where(x, 7.0, soft[1]), C).bands((1.0, 0.5), 6)
            lows.append(lo)
            ups.append(up)
        width = [float((u - v)[3:].max() / u[3:].max()) for u, v in zip(ups, lows, strict=True)]
        out[name] = np.round(width, 4).tolist()
        assert (np.max(lows, 0) <= np.min(ups, 0) + 1e-7).all() and width[2] < 0.75 * width[1] < 0.75 * width[0]
    check = np.zeros((8, 8))
    check[:4, :4] = check[4:, 4:] = 1.0
    lo, up = PixelMedium(check, check, C).bands((1.0, 0.5), 6)
    out["touching at corners"] = (lo.tolist(), up.round(3).tolist())
    print("MB5 widths with 4, 8, 16 pixels a side", out)
    assert lo.max() < 1e-3 and up.min() > 0.1
    with pytest.raises(ValueError, match="too large"):
        PixelMedium(np.ones((2, 2)), np.ones((2, 2)), 1.0).bounding(1e4)
    for wrong in (lambda: PixelMedium(np.ones((2, 2)), np.zeros((2, 2)), 1.0), lambda: PixelMedium(np.ones(4), np.ones(4), 1.0),
                  lambda: PixelMedium(-np.ones((2, 2)), np.ones((2, 2)), 1.0), lambda: PixelMedium(np.ones((2, 2)), np.ones((2, 2)), 1.0, np.eye(3))):
        with pytest.raises(ValueError):
            wrong()


def test_mb6_symmetry_of_the_medium() -> None:
    """The group is found, no more and no less, wherever the picture lies in the cell; ω(gφ) = ω(φ)."""
    M, C = 8, D_plane_stress(0.3)
    square = np.zeros((M, M))
    square[1:5, 2:6] = 1.0
    rect, wheel, ell = np.zeros((M, M)), np.zeros((M, M)), np.zeros((M, M))
    rect[1:5, 2:4] = 1.0
    wheel[1:4, 2] = wheel[4, 1:4][::1] = 0.0
    for r in range(4):                                                                               # four arms, no mirror
        arm = np.zeros((M, M))
        arm[4:7, 4] = arm[6, 5] = 1.0
        wheel = np.maximum(wheel, np.rot90(arm, r))
    ell[2:6, 3] = ell[5, 4] = 1.0
    turned = C.copy()
    turned[0, 0] *= 1.3                                                                               # stiffer along one axis
    cases = {"square": (square, C, None, 8), "square, stiffer along x": (square, turned, None, 4), "rectangle": (rect, C, None, 4),
             "wheel": (wheel, C, None, 4), "ell": (ell, C, None, 1), "uniform, 60 degrees": (np.zeros((M, M)), C, HEX, 4)}
    out = {}
    for name, (x, law, lattice, size) in cases.items():
        m = PixelMedium(1.0 + 20.0 * x, 1.0 + 4.0 * x, law, lattice)
        group = m.symmetry()
        p = np.array([1.1, 0.4])
        w = m.bands(p, 5)[1]
        off = max(float(np.abs(m.bands(g @ p, 5)[1] - w).max()) for g in group)
        out[name] = (len(group), off)
        assert len(group) == size and off < 1e-6
    x = np.zeros((4, 4, 4))
    x[:2, :2, :2] = 1.0
    assert len(PixelMedium(1.0 + x, 1.0 + x, D_iso(0.3)).symmetry()) == 48
    print("MB6 (size of the group, largest difference of ω)", out)


def test_mb8_materials_with_different_laws() -> None:
    """A list of laws: the same law twice changes nothing; two layers with other Poisson ratios against closed relations; the picture of the laws
    counts for the symmetry; derivatives."""
    x = np.zeros((6, 6), int)
    x[1:4, 1:4] = 1
    E, rho = 1.0 + 9.0 * x, 1.0 + 2.0 * x
    A, B = D_plane_strain(0.45), D_plane_strain(0.1)
    p = np.array([0.7, -1.2])
    one, two = PixelMedium(E, rho, A), PixelMedium(E, rho, [A, A], which=x)
    same = max(float(np.abs(a / b - 1).max()) for a, b in zip(one.bands(p, 5), two.bands(p, 5), strict=True))
    h = (np.arange(8) + 0.5) / 8 < 0.375
    thin = PixelMedium(np.where(h, 1.0, 20.0)[:, None], np.where(h, 1.0, 5.0)[:, None], [A, B], np.diag([1.0, 0.125]), np.where(h, 0, 1)[:, None])
    out = []
    for phase in (0.7, 2.5):
        exact = np.sort([v for i in (0, 2) for v in layered((phase, 0.0), 0.375, (A[i, i], 20.0 * B[i, i]), (1.0, 5.0), 30.0, 0.125)])[:4]
        lo, up = thin.bands((phase, 0.0), 4)
        out.append((float((lo / exact - 1).min()), float((up / exact - 1).max())))
        assert (lo <= exact * (1 + 1e-9)).all() and (up >= exact * (1 - 1e-9)).all() and max(-out[-1][0], out[-1][1]) < 0.02
    m, y = PixelMedium(np.ones((6, 6)), np.ones((6, 6)), [A, B], which=x), x.copy()
    y[4, 5] = 1
    sizes = [len(PixelMedium(np.ones((6, 6)), np.ones((6, 6)), [A, B], which=v).symmetry()) for v in (x, y)]
    rng, slopes = RNG(0), []
    u, v = rng.standard_normal((6, 6)), rng.standard_normal((6, 6))
    for limit in (None, 200.0):
        def lam(t: float, limit: float | None = limit) -> tuple[Any, PixelMedium]:
            q = m.with_fields(E + t * u, rho + t * v)
            return (q.conforming() if limit is None else q.bounding(limit)).lowest(p, 4, 2.0, tol=1e-8), q
        W, q = lam(0.0)
        c = np.array([0.3, 1.0, -0.4, 0.2])
        dE, dr = q.slopes(W, c, limit)
        fd = float(c @ (lam(1e-5)[0].lam - lam(-1e-5)[0].lam)) / 2e-5
        slopes.append(fd / float((dE * u + dr * v).sum()) - 1.0)
    print("MB8 same law twice", same, "layers (lower, upper)", out, "groups", sizes, "derivatives", slopes)
    assert same < 1e-9 and sizes[0] == 8 and sizes[1] < 8 and np.abs(slopes).max() < 1e-6
    for wrong in (lambda: PixelMedium(E, rho, [A, 1.0], which=x), lambda: PixelMedium(E, rho, [A, B], which=x + 1), lambda: PixelMedium(E, rho, [A, B], which=x[:2])):
        with pytest.raises(ValueError):
            wrong()


# ---------------------------------------------------------------------------------------------------- all phases
def network(m: int, seed: int) -> PhaseFamily:
    """Random pencil: 7 unknowns a cell, 9 elements on 3 unknowns in cells next to each other, any phase field."""
    rng = RNG(seed)
    n, ne = 7, 9
    A, B = rng.standard_normal((ne, 3, 2)), rng.standard_normal((ne, 3, 3))
    dofs = np.vstack([np.arange(7), (np.arange(7) + 3) % 7, (np.arange(7) + 5) % 7]).T
    dofs = np.vstack([dofs, rng.permutation(7)[:3][None], rng.permutation(7)[:3][None]])
    shift = np.repeat(rng.integers(-1, 2, (ne, 3))[:, :, None], m, 2) * (rng.random((ne, 3, m)) < 0.6)
    X = rng.uniform(0, 1, (n, m))
    x = X[dofs] + shift
    J = np.moveaxis(x - x.mean(1, keepdims=True), 2, 0)[..., None] * np.eye(3)
    return PhaseFamily(A @ np.swapaxes(A, 1, 2), 0.3 * B @ np.swapaxes(B, 1, 2) + 0.4 * np.eye(3), np.arange(ne), dofs, shift, J, X,
                       np.arange(ne))


def random_medium(seed: int, limit: float = 12.0) -> tuple[PhaseFamily, PhaseFamily]:
    """Both pencils of scalar waves in 2 x 2 x 2 voxels of eight materials, on a skew lattice."""
    rng = RNG(seed)
    m = PixelMedium(rng.uniform(1, 10, (2, 2, 2)), rng.uniform(1, 5, (2, 2, 2)), 1.0, np.eye(3) + 0.2 * rng.standard_normal((3, 3)))
    return m.conforming(), m.bounding(limit)


def dense(F: PhaseFamily, p: np.ndarray) -> np.ndarray:
    K, M = F.pencil(p)
    return np.asarray(sla.eigh(K.toarray(), M.toarray(), eigvals_only=True))


def test_pc1_random_pencils_against_a_search() -> None:
    """One, two and three phases: the bound proven for all lies on the right side of the best that a grid and local searches find, as near
    as asked; the boxes leave nothing out."""
    out = []
    for m, seed in [*itertools.product((1,), range(6)), *itertools.product((2, 3), range(3))]:
        F = network(m, seed) if m < 3 else random_medium(seed)[seed % 2]
        side = {1: 200, 2: 24, 3: 7}[m]
        P = np.stack(np.meshgrid(*[np.linspace(-np.pi, np.pi, side, endpoint=False)] * m, indexing="ij"), -1).reshape(-1, m)
        W = np.stack([dense(F, p)[:3] for p in P])
        for n, above in ((1, False), (1, True), (2, True)):
            k, sign = (n, 1.0) if above else (n - 1, -1.0)
            best = float((sign * W[:, k]).min())
            for i in np.argsort(sign * W[:, k])[:4]:
                r = sopt.minimize(lambda p, k=k, sign=sign, F=F: sign * float(dense(F, p)[k]), P[i], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-12})
                best = min(best, float(r.fun))
            c = cover_phases(F, n, above, 0.03, extra=2)
            met = float(dense(F, c.at)[k])
            best = sign * min(best, sign * met)
            out.append((m, n, above, c.value / best - 1.0, c.best / met - 1.0, c.solves))
            assert c.proven and c.complete() and c.margin > 0.0
            assert -0.0301 <= sign * (c.value / best - 1.0) <= 1e-9 and -1e-9 <= c.best / met - 1.0 <= 1e-5
    e = np.array([[abs(v[3]), abs(v[4]), v[5]] for v in out])
    print("PC1", len(out), "covers; (bound / best found - 1, value met / eigenvalue there - 1, solutions) largest", e.max(0), "median", np.median(e, 0))


def test_pc2_inside_the_boxes() -> None:
    """Both covers of a medium: at random phases in every box no eigenvalue of the pencil, all computed, is on the wrong side; the forms that the
    tests bound are bounded, box by box."""
    x = np.zeros((4, 4), bool)
    x[1:3, 1:3] = True
    m = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3))
    g = m.gap(3, 0.01)
    rng, least = RNG(0), []
    for c, F in ((g.below, m.conforming()), (g.above, next(f for (name, _), f in m._families.items() if name == "bounding"))):
        P, h = c.centres()
        k, sign = (3, 1.0) if c.above else (2, -1.0)
        spare = [sign * (dense(F, p + rng.uniform(-1, 1, 2) * w)[k] / c.value - 1.0) for p, w in zip(P, h, strict=True) for _ in range(3)]
        least.append((len(P), min(spare)))
        assert min(spare) > 0.0 and c.complete(m.symmetry()) and not c.complete()
    print("PC2 (boxes, least distance to the bound)", least, "gap", g.bottom, g.top)
    assert g.open and g.width[0] <= g.width[1]


def test_pc3_with_and_without_symmetry() -> None:
    """The covers of the full zone and of a part of it agree; what is not a symmetry is refused or leads to other numbers."""
    x = np.zeros((6, 6), bool)
    x[1:5, 2:5] = True
    m = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3))
    F, group = m.conforming(), m.symmetry()
    a, b = (cover_phases(F, 2, False, 0.02, group=g) for g in (group, ()))
    print("PC3", len(group), "operations:", a.value, a.solves, "none:", b.value, b.solves)
    assert abs(a.best / b.best - 1) < 1e-3 and abs(a.value / b.value - 1) < 2e-3 and a.complete(group) and b.complete() and a.solves < b.solves
    for wrong in ([np.array([[1, 1], [0, 1]])], [np.eye(3)]):
        with pytest.raises(ValueError, match="signed permutations"):
            cover_phases(F, 2, False, group=wrong)


def test_pc4_targets_and_waves_that_are_missing() -> None:
    """A target that a wave contradicts is not proven and the wave is shown; a wave left out of the known ones is noticed by the count; the end
    of the budget is an error."""
    F = network(2, 0)
    c = cover_phases(F, 1, True, 0.02, extra=2)
    ok, no = cover_phases(F, 1, True, target=0.97 * c.best, extra=2), cover_phases(F, 1, True, target=1.01 * c.best, extra=2)
    assert ok.proven and ok.value >= 0.97 * c.best and ok.complete()
    assert not no.proven and dense(F, no.at)[1] <= 1.01 * c.best and not no.complete()
    W = F.lowest(np.array([1.0, 0.5]), 5, 1.0, tol=1e-9)
    s = 0.9 * float(W.lam[1])
    assert F.stays_above(W, 1, s, 1e-3, 1.0) is not None
    seen = []
    for j in range(1, 4):                                                                              # forget wave j
        on = np.delete(np.arange(5), j)
        V = PhaseWaves(W.phase, W.lam[on], W.X[:, on], W.residual[on], W._MX[:, on], W._turn, W._data, W._factor)
        seen.append(F.stays_above(V, 1, s, 1e-3, 1.0))
    print("PC4 without one wave", seen, "met", c.best, "refuted at", no.at)
    assert seen == [None] * 3
    with pytest.raises(RuntimeError, match="boxes of phases are open"):
        cover_phases(F, 1, True, 1e-3, extra=2, most=12)
    with pytest.raises(ValueError):
        cover_phases(F, 7, True)


def test_pc5_the_cost_of_a_tolerance() -> None:
    """Exact to second order: a hundredth of the tolerance does not take three times the solutions."""
    x = np.zeros((8, 8), bool)
    x[1:6, 1:6] = True
    m = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3))
    F, group, out = m.conforming(), m.symmetry(), []
    for tol in (0.02, 0.002, 0.0002):
        c = cover_phases(F, 3, False, tol, group=group)
        out.append((tol, c.value, c.best, c.solves))
        assert c.best < c.value <= c.best * (1 + 1.02 * tol)
    print("PC5 (tol, bound, met, solutions)", out)
    assert out[2][3] < 3 * out[0][3]


def test_pc6_the_example_of_hoang_plum_and_wieners() -> None:
    """−∇·∇u = λεu, ε = 1 in a square of 7/8, 5 around it. They computed 17.26 and 19.19 for the ends of the third gap and proved the interval
    (18.2, 18.25), with interval arithmetic, which is not done here."""
    c = (np.arange(16) + 0.5) / 16
    inside = np.minimum(c, 1 - c) > 1 / 16
    eps = np.where(inside[:, None] & inside[None, :], 1.0, 5.0)
    g = PixelMedium(np.ones((16, 16)), eps, 1.0).gap(3, 0.0005)
    low, high = np.array(g.bottom) ** 2, np.array(g.top) ** 2
    print("PC6 λ₃ at most", low, "λ₄ at least", high, "mesh", g.mesh, "solutions", g.solves, "margins", g.below.margin, g.above.margin)
    assert low[0] < 17.27 and low[1] > 17.26 and high[0] < 19.20 and high[1] > 19.19
    assert low[1] < 17.3 and high[0] > 19.15 and g.solves < 200


def test_pc7_medium_and_mesh() -> None:
    """The gap of a mesh of bilinear elements and that of the medium: finer meshes run into the enclosures of the medium."""
    x = np.zeros((8, 8), bool)
    x[2:6, 2:6] = True
    E, rho, C = np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3)
    g = PixelMedium(E, rho, C).gap(3, 0.004)
    out = []
    for k in (1, 2, 4):
        up = np.ones((k, k))
        c = PeriodicCell.from_grid(Domain((8 * k, 8 * k), 1.0 / (8 * k)), np.kron(E, up).ravel(), np.kron(rho, up).ravel(), 0.3)
        out.append((float(c.bands(g.at_bottom, 4).omega[2]), float(c.bands(g.at_top, 4).omega[3])))
    print("PC7 enclosures", g.bottom, g.top, "mesh parts", g.mesh, "bilinear elements, 8, 16, 32", out)
    assert out[0][0] > out[1][0] > out[2][0] >= g.bottom[0] and out[0][1] > out[1][1] > out[2][1] >= g.top[0]
    assert abs(out[2][0] / g.bottom[1] - 1) < 0.02 and abs(out[2][1] / g.top[1] - 1) < 0.02


def test_pc8_rounding_of_the_count() -> None:
    """The bound of the error of a factorisation is above the error, and far below what the boxes have to spare."""
    x = np.zeros((6, 6), bool)
    x[1:4, 1:4] = True
    m = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3))
    F, w = m.bounding(20.0), 3.7
    W = F.lowest(np.array([1.0, 0.5]), 8, w)
    t = 1.01 * float(W.lam[-1])
    A = F._csr(W._data[0] - t * W._data[1])
    f = F._lu(W._data[0] - t * W._data[1])
    B = A.toarray()[np.ix_(F._perm, F._perm)]
    error = float(np.linalg.norm(B - (f.L @ f.U).toarray(), 2))
    bound = F._error(f, W._data, t)
    e = W._data[0] / w + w * W._data[1]
    least = float(np.linalg.eigvalsh(F._csr(e).toarray())[0])
    print("PC8 error", error, "bound", bound, "against E", bound / F._least(w), "least of E", least, "bounded by", F._least(w))
    assert error <= bound and bound / F._least(w) < 1e-6 and F._least(w) <= least


def test_pc10_every_phase_has_a_box() -> None:
    """A small enough box passes at every phase where the inequality holds: where waves meet, on the lines of symmetry, with a large rounding
    error of the count. (The first version cut boxes for ever where two waves lay close under the count.)"""
    x, y = np.zeros((6, 6), bool), np.zeros((2, 2, 2), bool)
    x[1:4, 1:4] = y[0, 0, 0] = True
    out = []
    for m, n in ((PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3)), 3), (PixelMedium(1.0 + 9.0 * y, 1.0 + 2.0 * y, 1.0), 2)):
        d = m.dim
        ends = np.pi * np.array(list(itertools.product((0.0, 1.0), repeat=d)))
        t = np.linspace(0, np.pi, 9)
        lines = np.concatenate([np.stack([t] * d, 1), *(np.outer(t, e) for e in np.eye(d))])
        P = np.vstack([ends, lines, RNG(3).uniform(-np.pi, np.pi, (20, d))])
        up = min(float(m.conforming().lowest(p, n + 1, 3.0).lam[n]) for p in P)
        low = m.bounding(up)
        for F, above in ((m.conforming(), False), (low, True)):
            w, spare, missed = math.sqrt(up), [], 0
            for p in P:
                for seed in range(3):
                    W = F.lowest(p, n + 8 if above else n + 1, w, None, 1e-3, seed)
                    lam = float(W.lam[n] if above else W.lam[n - 1])
                    if lam < 1e-6:
                        break
                    v = F.stays_above(W, n, 0.995 * lam, 1e-4, w) if above else F.stays_below(W, n, 1.005 * lam, 1e-4, w)
                    if v is not None:
                        spare.append(v)
                        break
                    missed += 1
                else:
                    pytest.fail(f"no box at {p}")
            out.append((d, above, len(spare), min(spare), missed))
            assert min(spare) > 1e-3
    F = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_plane_stress(0.3)).bounding(20.0)
    W = F.lowest(np.array([1.0, 0.5]), 10, 3.7)
    old, s, seen = PhaseFamily._error, 0.9 * float(W.lam[3]), []
    try:
        for r in (0.0, 1e-4, 1e-2, 1.0):
            PhaseFamily._error = lambda self, f, data, t, r=r: r * self._least(3.7)                                        # type: ignore[method-assign, misc]
            seen.append(F.stays_above(W, 3, s, 0.05, 3.7))
    finally:
        PhaseFamily._error = old                                                                                             # type: ignore[method-assign]
    print("PC10 (phases, above, boxes, least to spare, waves missed)", out, "with rounding errors 0, 1e-4, 1e-2, 1 of E", seen)
    assert seen[0] >= seen[1] > seen[2] and seen[1] > 0.9 * seen[0] and seen[3] < 0.0


def test_pc11_an_extremum_that_shows_itself_late(monkeypatch: pytest.MonkeyPatch) -> None:
    """Without the search for the extreme value in front, boxes meet better values on the way: the target follows them and the cover ends. (It
    did not always: boxes went on being asked for the first target.)"""
    from toporlogy.solvers import phase_cover
    monkeypatch.setattr(phase_cover, "_followed", lambda *a: None)
    out = []
    for seed in range(3):
        rng = RNG(seed)
        m = PixelMedium(rng.uniform(1, 50, (4, 4)), rng.uniform(1, 7, (4, 4)), D_plane_stress(0.3))
        for n, above in ((2, False), (2, True), (3, False)):
            F = m.conforming()
            c = cover_phases(F, n, above, 0.004, extra=8)
            out.append((n, above, c.solves, c.value / c.best - 1.0))
            assert c.complete() and 0.0 < (1.0 - c.value / c.best if above else c.value / c.best - 1.0) <= 0.00401
    print("PC11 (n, above, solutions, distance)", out)


def test_pc9_report_of_a_study(tmp_path: Any) -> None:
    """band_structure with ``medium``: the enclosures of the medium lie below those of the mesh, in hertz."""
    M = 8
    raw: dict[str, Any] = {"material": {"E0": 1.0, "nu": 0.34, "rho": 1.0}, "domain": {"type": "box", "shape": [M, M], "h": 1.0 / M},
           "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
           "load_cases": [{"loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"}, "force": [1, 0]}]}],
           "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": 0.02}, "chain": [], "optimizer": "mma",
           "objective": {"type": "maximize", "response": {"type": "band_gap", "band": 3, "density_ratio": 0.154}},
           "constraints": [{"response": "volume", "upper": 0.9}], "run": {"max_iter": 1},
           "post": [{"type": "band_structure", "density_ratio": 0.154, "band": 3, "per": 2, "tol": 0.02, "medium": True}]}
    s = build_setup(raw)
    x0 = np.full((M, M), 0.1)
    x0[1:7, 1:7] = 0.9
    rec = s.post[0][1](s.study.run(x0=x0.ravel(), max_iter=1), s.study, tmp_path)
    a, b = rec, rec["medium"]
    print("PC9", a["summary"])
    assert b["open"] and b["highest_below_hz"][0] <= a["highest_below_hz"][1] and b["lowest_above_hz"][0] <= a["lowest_above_hz"][1]
    assert json.loads((tmp_path / "band_structure.json").read_text())["medium"]["open"] and "of the medium itself" in a["summary"]


@pytest.mark.slow
def test_mb7_a_gap_in_space() -> None:
    """Three dimensions: a heavy stiff cube in 27 voxels, a gap of the medium between the bands 6 and 7 for all directions."""
    x = np.zeros((3, 3, 3), bool)
    x[:2, :2, :2] = True
    m = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_iso(0.3))
    g = m.gap(6, 0.02)
    print("MB7", g.bottom, g.top, "width", g.width, "mesh", g.mesh, "solutions", g.solves, "boxes", len(g.below.boxes), len(g.above.boxes))
    assert g.open and g.below.complete(m.symmetry()) and g.above.complete(m.symmetry()) and g.width[0] > 0.2
