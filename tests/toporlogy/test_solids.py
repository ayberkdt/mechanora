"""GA3: more shapes, triangle surfaces, the distance of a drawing (docs/foundations/prereg/GA3_solid_meshes.md)."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial import ConvexHull, cKDTree

from toporlogy.core.drawing import Outline, circle, path, polygon, slot
from toporlogy.geometry import (
    Ball,
    Box,
    Cylinder,
    HalfSpace,
    Polygon,
    _point_triangle_distance,
    voxelize,
    winding_number,
    write_stl,
)
from toporlogy.solids import (
    Blended,
    Cone,
    Extruded,
    Grown,
    Hollow,
    Placed,
    Revolved,
    Torus,
    TriangleSurface,
    mirrored,
    moved,
    pattern,
    scaled,
    turned,
)

PROFILE = Outline(path((0.0, 0.0), {"to": (0.8, 0.0)}, {"to": (0.8, 0.4), "radius": 0.2}, {"to": (0.3, 0.9), "radius": -0.6},
                       {"to": (0.0, 0.9)}, {"to": "start"}))
RING = Outline(polygon([(0.4, 0.0), (0.9, 0.0), (0.9, 0.5), (0.4, 0.3)], radii=[0.0, 0.1, 0.1, 0.0])).hole(circle((0.65, 0.2), 0.08))
EXACT = {
    "torus": (Torus([0.1, 0.0, 0.2], [1, 1, 0], 0.7, 0.2), 2 * np.pi ** 2 * 0.7 * 0.04),
    "cone": (Cone([0, 0, 0], [0.3, 0.2, 0.9], 0.6, 0.2), np.pi * np.sqrt(0.94) * (0.36 + 0.12 + 0.04) / 3),
    "tip": (Cone([0, 0, 0], [0, 0, 1], 0.5, 0.0), np.pi * 0.25 / 3),
    "turned box": (turned(Box([0, 0, 0], [1, 0.6, 0.4]), 35.0, [1, 2, 3], about=[0.5, 0.3, 0.2]), 0.24),
    "mirrored cone": (mirrored(Cone([0, 0, 0], [0, 0, 1], 0.5, 0.2), [1, 0, 1], [0.2, 0, 0]), np.pi * (0.25 + 0.1 + 0.04) / 3),
    "scaled ball": (scaled(Ball([0.2, 0, 0], 0.5), 1.7, about=[1, 0, 0]), 4 / 3 * np.pi * 0.85 ** 3),
    "grown box": (Grown(Box([0, 0, 0], [0.8, 0.6, 0.4]), 0.1),
                  0.192 + 2 * 0.1 * (0.48 + 0.32 + 0.24) + np.pi * 0.01 * 1.8 + 4 / 3 * np.pi * 1e-3),
    "extruded": (Extruded(PROFILE, 0.1, 0.5), 0.4 * PROFILE.area),
    "extruded polygon": (Extruded(Polygon([(0, 0), (1, 0), (0.2, 0.8)]), 0.0, 0.5), 0.2),
    "revolved": (Revolved(PROFILE), None), "revolved ring": (Revolved(RING), None),
    "hollow ball": (Hollow(Ball([0, 0, 0], 0.8), 0.2), 4 / 3 * np.pi * (0.512 - 0.216)),
}
BOUND = {
    "blend": Blended(Box([0, 0, 0], [1, 1, 0.3]), Cylinder([0.5, 0.5, 0], [0.5, 0.5, 1], 0.2), 0.2),
    "blended cut": Blended(Box([0, 0, 0], [1, 1, 1]), Ball([1, 1, 1], 0.6), 0.2, "difference"),
    "blended common": Blended(Box([0, 0, 0], [1, 1, 1]), Ball([0.5, 0.5, 0.5], 0.6), 0.2, "intersection"),
    "shrunk": Grown(Box([0, 0, 0], [1, 1, 1]) - Ball([1, 1, 1], 0.5), -0.1),
    "pattern": pattern(Ball([1.0, 0, 0], 0.2), 6, degrees=60.0), "row": pattern(Ball([0, 0, 0], 0.2), 3, step=[0.5, 0, 0]),
}


def surface_points(s, n=60):
    """Points on the zero level, from sign changes along the lines of a grid."""
    lo, hi = s.bbox()
    pad = 0.05 * (hi - lo).max()
    lo, hi = lo - pad, hi + pad
    axes = [np.linspace(lo[i], hi[i], n) for i in range(len(lo))]
    G = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
    v = s.sdf(G.reshape(-1, len(lo))).reshape(G.shape[:-1])
    out = []
    for ax in range(len(lo)):
        a = [slice(None)] * len(lo)
        b = list(a)
        a[ax], b[ax] = slice(0, -1), slice(1, None)
        on = v[tuple(a)] * v[tuple(b)] < 0
        A, B = G[tuple(a)][on], G[tuple(b)][on]
        fa = v[tuple(a)][on]
        for _ in range(45):
            M = (A + B) / 2
            fm = s.sdf(M)
            same = fm * fa > 0
            A, B = np.where(same[:, None], M, A), np.where(same[:, None], B, M)
        out.append((A + B) / 2)
    return np.concatenate(out), float(((hi - lo) / (n - 1)).max())


def check_shape(s, rng, exact):
    lo, hi = s.bbox()
    size = float((hi - lo).max())
    P = rng.uniform(lo - 0.3 * size, hi + 0.3 * size, (20000, len(lo)))
    d = s.sdf(P)
    Q = P + rng.normal(size=P.shape) * size * rng.choice([1e-3, 0.03, 0.3], (len(P), 1))
    assert (np.abs(s.sdf(Q) - d) <= np.linalg.norm(Q - P, axis=1) * (1 + 1e-9) + 1e-12 * size).all()
    out = ((lo - 1e-9 * size > P) | (hi + 1e-9 * size < P)).any(axis=1)
    assert (d[out] > 0).all()
    X, h = surface_points(s)
    near, _ = cKDTree(X).query(P)
    assert (np.abs(d) <= near + 1e-9 * size).all()                              # never more than the distance
    if exact:
        assert (near - np.abs(d)).max() < 2 * h
        e = 1e-5 * size                                                          # and it falls with slope one
        g = np.stack([(s.sdf(P + e * v) - s.sdf(P - e * v)) / (2 * e) for v in np.eye(len(lo))], axis=1)
        assert (np.abs(np.linalg.norm(g, axis=1) - 1.0) < 1e-3).mean() > 0.995


@pytest.mark.parametrize("name", list(EXACT))
def test_sm7_exact_shapes(name):
    s, vol = EXACT[name]
    check_shape(s, np.random.default_rng(3), exact=True)
    if vol is None:                                                              # Pappus: ∫ 2π r dA over the profile
        n = 1200
        lo, hi = s.profile.bbox()
        x, y = (lo[i] + (hi[i] - lo[i]) * (np.arange(n) + 0.5) / n for i in range(2))
        G = np.stack(np.meshgrid(x, y, indexing="ij"), axis=-1).reshape(-1, 2)
        vol = 2 * np.pi * (G[:, 0] * (s.profile.signed_distance(G) < 0)).sum() * np.prod(hi - lo) / n ** 2
    v = voxelize(s, 0.03)
    assert float(v.frac.sum()) * 0.03 ** 3 == pytest.approx(vol, rel=0.01)


@pytest.mark.parametrize("name", list(BOUND))
def test_sm7_bounds(name):
    check_shape(BOUND[name], np.random.default_rng(4), exact=False)


def test_sm7_blends_and_copies():
    a, b = HalfSpace([0, 0, 0], [1, 0, 0]), HalfSpace([0, 0, 0], [0, 1, 0])               # x < 0 and y < 0
    d = Blended(a, b, 0.4).sdf(np.array([[0.1, 0.1, 0.0], [0.4, 0.0, 5.0], [-3.0, 2.0, 0.0]]))
    assert np.allclose(d, [0.0, 0.0, -3.0], atol=1e-15)                               # r/4 on the diagonal, tangent at r
    s = Box([0, 0, 0], [1, 2, 3])
    assert np.allclose(turned(s, 90.0).bbox(), [[-2, 0, 0], [0, 1, 3]], atol=1e-15)
    assert np.allclose(moved(HalfSpace([0, 0, 0], [0, 0, 1]), [0, 0, 1]).bbox()[1], [np.inf, np.inf, np.inf])
    for make, match in ((lambda: Placed(s, np.diag([1, 1, 2.0]), np.zeros(3)), "rotation"), (lambda: Placed(s, np.eye(2), [0, 0]), "must be"),
                        (lambda: turned(s, 10.0, "w"), "an axis is"), (lambda: scaled(s, 0.0), "factor"),
                        (lambda: mirrored(s, [0, 0, 0]), "not zero"), (lambda: pattern(s, 2), "exactly one"),
                        (lambda: Hollow(s, 0.1, 0.2), "a wall needs"), (lambda: Blended(s, s, 0.0), "r > 0"),
                        (lambda: Blended(s, Polygon([(0, 0), (1, 0), (0, 1)]), 1.0), "different dimension"),
                        (lambda: Torus([0, 0, 0], [0, 0, 1], 0.2, 0.3), "0 < r < R"), (lambda: Cone([0, 0, 0], [0, 0, 1], 0, 0), "a cone"),
                        (lambda: Extruded(RING, 1.0, 1.0), "hi must"), (lambda: Revolved(Outline(circle((0, 0), 1.0))), "crosses the axis")):
        with pytest.raises(ValueError, match=match):
            make()


def boundary_of(X, hull):
    F = hull.simplices.copy()
    n = np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])
    turn = (n * hull.equations[:, :3]).sum(axis=1) < 0
    F[turn] = F[turn][:, ::-1]
    return F


def test_sm8_triangle_surfaces(tmp_path):
    rng = np.random.default_rng(8)
    X = np.array([[x, y, z] for x in (0, 1) for y in (0, 0.6) for z in (0, 0.4)], float)
    F = boundary_of(X, ConvexHull(X))
    exact = Box([0, 0, 0], [1, 0.6, 0.4])
    for s in (TriangleSurface(X, F), TriangleSurface(X, F[:, ::-1])):                      # inside out is turned back
        P = rng.uniform(-0.05, 1.05, (20000, 3)) * [1, 0.65, 0.45]
        near = np.abs(exact.sdf(P)) < 0.5 / 64
        assert near.sum() > 500 and np.abs(s.sdf(P) - np.clip(exact.sdf(P), -s.band, s.band)).max() < 1e-12
        assert np.array_equal(s.sdf(P) < 0, exact.sdf(P) < 0)
        check_shape(s, rng, exact=False)
    write_stl(tmp_path / "box.stl", X, F)
    s = TriangleSurface.from_stl(tmp_path / "box.stl", scale=10.0)
    assert np.allclose(s.bbox(), [[0, 0, 0], [10, 6, 4]], atol=1e-5)
    assert float(voxelize(s - Cylinder([5, 3, -1], [5, 3, 5], 1.0), 0.25).frac.sum()) * 0.25 ** 3 == pytest.approx(
        240 - 4 * np.pi, rel=0.01)
    with pytest.raises(ValueError, match="not closed"):
        TriangleSurface(X, F[1:])


@pytest.mark.parametrize("seed", range(3))
def test_sm8_concave_surfaces_against_brute_force(seed):
    """A ball of triangles with a random radius per corner: many concave edges and corners."""
    rng = np.random.default_rng(seed)
    U = rng.normal(size=(60, 3))
    U /= np.linalg.norm(U, axis=1)[:, None]
    F = boundary_of(U, ConvexHull(U))
    V = U * rng.uniform(0.5, 1.0, 60)[:, None]
    s = TriangleSurface(V, F, cells=32)
    P = np.concatenate([rng.uniform(-1.1, 1.1, (3000, 3)), V[rng.integers(60, size=500)] + rng.normal(scale=0.01, size=(500, 3))])
    T = V[F]
    k = np.repeat(np.arange(len(P)), len(F))
    t = np.tile(np.arange(len(F)), len(P))
    d = _point_triangle_distance(P[k], T[t, 0], T[t, 1], T[t, 2]).reshape(len(P), -1).min(axis=1)
    inside = winding_number(P, V, F) > 0.5
    got = s.sdf(P)
    assert np.array_equal(got < 0, inside)
    assert (d < s.band).sum() > 1000 and np.abs(np.abs(got) - np.minimum(d, s.band)).max() < 1e-10
    with pytest.raises(ValueError, match="band must be at least"):
        TriangleSurface(V, F, band=1e-3)


def test_sm10_the_distance_of_a_drawing():
    drawings = [PROFILE, RING, Outline(slot((0, 0), (1, 0.4), 0.3)).hole(circle((0.5, 0.2), 0.1)),
                Outline(path((0, 0), {"to": (2, 0)}, {"to": (0, 0), "centre": (1, 0)})),
                Outline(path((1, 0), {"to": (0, 1), "centre": (0, 0), "clockwise": True}, {"to": (0, 0)}, {"to": "start"}))]
    for o in drawings:
        check_shape(SimpleNamespace(sdf=o.signed_distance, bbox=o.bbox), np.random.default_rng(1), exact=True)
        lo, hi = o.bbox()
        n = 900
        x, y = (lo[i] + (hi[i] - lo[i]) * (np.arange(n) + 0.5) / n for i in range(2))
        G = np.stack(np.meshgrid(x, y, indexing="ij"), axis=-1).reshape(-1, 2)
        assert (o.signed_distance(G) < 0).mean() * np.prod(hi - lo) == pytest.approx(o.area, rel=1e-3)
