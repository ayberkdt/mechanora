"""Edges and corners where exact faces of a shape meet (toporlogy.post.edges). 1 January 2027: the rims of bolt holes were cut off by the new mesh of a
finished surface; the walls of three holes had 78 to 85 % of their area in the cells that a stiffness is asked of, and the arm of the seventh
demonstrator came out 2 % too soft. The limits were written before the first run."""
from __future__ import annotations

import numpy as np
import pytest

from toporlogy import Domain
from toporlogy.post import Bound, Cut, CylinderPrimitive, finalize
from toporlogy.post import mesh as M
from toporlogy.post import smooth as SM
from toporlogy.post.edges import exact_faces, with_edges
from toporlogy.post.primitives import BoxPrimitive, PlanePrimitive, SpherePrimitive, element_fraction
from toporlogy.post.sdf import Grid

E = 0.75


def contoured(phi, roles, lo, hi, e=E, shift=0.37):
    """The surface φ = 0 as contouring and smoothing leave it: points on the faces, hardly any on the edges between them."""
    at = np.asarray(lo, float) - (2.0 + shift) * e
    g = Grid(at, e, tuple(int(np.ceil((b - a) / e)) + 3 for a, b in zip(at, hi, strict=True)))
    V, F = M.extract(phi(g.points()).reshape(g.shape), g)
    feats = SM.Features(roles, 0.5 * e, 60.0)
    feats.update(V, F)
    return SM.relax(V, F, 8, features=feats, phi=phi, phi_step=1e-3 * e, max_move=e), F


def sides(V, F):
    s = np.unique(np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1), axis=0)
    return s, np.linalg.norm(V[s[:, 0]] - V[s[:, 1]], axis=1)


def along(V, F, here) -> float:
    """Length of the sides of triangles whose two ends and middle are at ``here``."""
    s, long = sides(V, F)
    return float(long[here(V[s[:, 0]]) & here(V[s[:, 1]]) & here(0.5 * (V[s[:, 0]] + V[s[:, 1]]), 0.1)].sum())


def sound(V, F) -> float:
    """Closed, without triangles that cut each other; the least angle in degrees."""
    assert M.is_watertight(F, len(V)) and not len(M.crossings(V, F))
    return M.quality(V, F)["min_angle_deg"]


BOX = BoxPrimitive((0.0, 0.0, 0.0), (20.0, 14.0, 6.0))
HOLES = [CylinderPrimitive((6.0, 7.0, 0.0), (0, 0, 1), 3.0, 40.0), CylinderPrimitive((15.0, 7.0, 0.0), (0, 0, 1), 1.9, 40.0),
         CylinderPrimitive((6.0, 7.0, 6.0), (0, 0, 1), 4.5, 4.0)]                            # two bores, one with room for the head of a bolt


def plate(X):
    return np.maximum.reduce([BOX.sdf(X), *(-c.sdf(X) for c in HOLES)])


@pytest.mark.parametrize("shift", [0.0, 0.21, 0.5])
def test_rims_of_bores_and_edges_of_a_box(shift: float) -> None:
    """All edges of a plate with two bores and a counterbore, for three places of the grid: 99 % of their length are sides of triangles, no triangle has less
    than 10 degrees, and volume and walls are those of the shape."""
    V, F = contoured(plate, [Bound(BOX, functional=True), *(Cut(c) for c in HOLES)], BOX.lo, BOX.hi, shift=shift)
    shapes = [BOX, *HOLES]
    W, G, held = with_edges(V, F, shapes, plate, E)
    least, before = sound(W, G), along(V, F, lambda X, tol=1e-6: (np.abs(np.hypot(X[:, 0] - 6, X[:, 1] - 7) - 3) < tol) & (np.abs(X[:, 2]) < tol))
    found = {}
    for name, (c, r, z) in {"bore below": ((6, 7), 3.0, 0.0), "bore above": ((6, 7), 3.0, 4.0), "room below": ((6, 7), 4.5, 4.0), "room above": ((6, 7), 4.5, 6.0),
                            "small below": ((15, 7), 1.9, 0.0), "small above": ((15, 7), 1.9, 6.0)}.items():
        def rim(X, tol=1e-6, c=c, r=r, z=z):
            return (np.abs(np.hypot(X[:, 0] - c[0], X[:, 1] - c[1]) - r) < tol) & (np.abs(X[:, 2] - z) < 1e-6)
        found[name] = along(W, G, rim) / (2 * np.pi * r)
    lo, hi = np.asarray(BOX.lo), np.asarray(BOX.hi)

    def border(X, tol=1e-6):
        return (np.minimum(np.abs(X - lo), np.abs(X - hi)) < 1e-6).sum(axis=1) >= 2
    found["box"] = along(W, G, border) / (4 * 40.0)
    n, a = M.face_normals(W, G), M.area(W, G, per_face=True)
    c = W[G].mean(axis=1)
    r = c[:, :2] - [6.0, 7.0]
    wall = (np.abs(np.hypot(*r.T) - 3.0) < 0.1) & (np.abs(np.einsum("ij,ij->i", n[:, :2], r)) > 0.9 * np.hypot(*r.T))
    exact = 20 * 14 * 6 - np.pi * (9 * 4 + 4.5 ** 2 * 2 + 1.9 ** 2 * 6)
    print("edges", shift, {k: round(v, 4) for k, v in found.items()}, "rim before", round(before, 2), "least angle", round(least, 1),
          "wall", a[wall].sum() / (2 * np.pi * 3 * 4), "volume", M.enclosed_volume(W, G) / exact)
    assert min(found.values()) > 0.985 and max(found.values()) < 1.0 + 1e-9
    assert least > 10.0 and abs(M.enclosed_volume(W, G) / exact - 1.0) < 0.01
    assert abs(a[wall].sum() / (2 * np.pi * 3 * 4) - 1.0) < 0.01 and held.sum() > 0.9 * len(W)


def test_a_strip_narrower_than_half_a_cell_gets_no_edge() -> None:
    """A step of a quarter of a cell in a block: no mesh of this size can have its face, and points that were put onto its edges would only make triangles
    without a height. The step of a whole cell beside it gets its edges."""
    low, high = BoxPrimitive((0, 0, 0), (16, 10, 5)), {}
    for name, step in (("quarter", 0.25 * E), ("whole", E)):
        cut = BoxPrimitive((8.0, -1.0, 5.0 - step), (20.0, 11.0, 9.0))

        def phi(X, cut=cut):
            return np.maximum(low.sdf(X), -cut.sdf(X))
        V, F = contoured(phi, [Bound(low, functional=True), Cut(cut)], low.lo, low.hi)
        W, G, _ = with_edges(V, F, [low, cut], phi, E)
        high[name] = along(W, G, lambda X, tol=1e-6: (np.abs(X[:, 0] - 8.0) < 1e-6) & (np.abs(X[:, 2] - 5.0) < 1e-6)) / 10.0
        print("step", name, "edge", high[name], "least angle", sound(W, G))
        assert sound(W, G) > (10.0 if name == "whole" else 5.0)
    assert high["quarter"] < 0.05 and high["whole"] > 0.99


@pytest.mark.parametrize("seed", [8, 11, 32, 39])
def test_where_edges_crowd_together_nothing_gets_worse(seed: int) -> None:
    """Blocks with up to four random cuts, whose edges come closer to each other than half a cell. Without the places that are left alone these four had 3 to
    14 triangles that cut each other afterwards; of 140 such shapes none has now, and the volume is off by 0.1 to 0.3 % where it was 0.5 to 3 %."""
    rng = np.random.default_rng(seed)
    hi, cuts = rng.uniform(7, 16, 3), []
    for _ in range(int(rng.integers(1, 5))):
        c, k = rng.uniform(0.1, 0.9, 3) * hi, rng.integers(0, 4)
        if k < 2:
            a = np.eye(3)[rng.integers(0, 3)] if rng.random() < 0.6 else rng.normal(size=3)
            cuts.append(CylinderPrimitive(tuple(c), tuple(a), float(rng.uniform(1.2, 3.5)), None if rng.random() < 0.5 else float(rng.uniform(3, 12))))
        elif k == 2:
            cuts.append(SpherePrimitive(tuple(c), float(rng.uniform(1.5, 4))))
        else:
            w = rng.uniform(1.5, 5, 3)
            cuts.append(BoxPrimitive(tuple(c - w / 2), tuple(c + w / 2)))
    box = BoxPrimitive((0, 0, 0), tuple(hi))

    def phi(X):
        return np.maximum.reduce([box.sdf(X), *(-q.sdf(X) for q in cuts)])
    V, F = contoured(phi, [Bound(box, functional=True), *(Cut(q) for q in cuts)], box.lo, box.hi, shift=float(rng.random()))
    least = sound(V, F)
    W, G, _ = with_edges(V, F, [box, *cuts], phi, E)
    real = float((phi(rng.uniform(0, 1, (400_000, 3)) * hi) < 0).mean() * hi.prod())
    before, after = (M.enclosed_volume(*q) / real - 1.0 for q in ((V, F), (W, G)))
    print("crowded", seed, "least angle", round(least, 1), "->", round(sound(W, G), 1), "volume", round(before, 4), "->", round(after, 4))
    assert sound(W, G) >= min(least, 5.0) - 1e-6 and abs(after) < 0.008 and abs(after) < abs(before)


def test_faces_of_exact_shapes() -> None:
    """Every place on the surface of a shape lies on one of its faces or more, and the normal of the face is the gradient of the distance."""
    rng = np.random.default_rng(3)
    X = rng.uniform(-4, 4, (4000, 3))
    for shape, count in ((BoxPrimitive((-2, -1, -3), (1, 2, 2)), 6), (CylinderPrimitive((0.2, 0.1, 0), (1, 2, 2), 1.5, 3.0), 3),
                         (CylinderPrimitive((0, 0, 0), (0, 1, 0), 1.2), 1), (SpherePrimitive((0, 0.5, 0), 2.0), 1), (PlanePrimitive((0, 0, 0), (1, 1, 0)), 1)):
        faces = exact_faces(shape)
        P = shape.project(X, 12)
        P = P[np.abs(shape.sdf(P)) < 1e-9]
        on = np.stack([(np.abs(f.off(P)) < 1e-7) & (f.beyond(P) < 1e-7) for f in faces], axis=1)
        assert len(faces) == count and len(P) > 1000 and on.any(axis=1).all()
        once = np.flatnonzero(on.sum(axis=1) == 1)
        n = np.stack([f.normal(P[once]) for f in faces], axis=1)[np.arange(len(once)), on[once].argmax(axis=1)]
        assert np.abs(np.abs(np.einsum("ij,ij->i", n, shape.grad(P[once]))) - 1.0).max() < 1e-6
    assert exact_faces(object()) == []                                                                                             # type: ignore[arg-type]


def test_walls_that_hold_a_part_keep_their_area() -> None:
    """A block that is held at two bolt holes: the walls in the cells of the finished density have the area of the drawn ones within 2 % (78 to 85 % before)."""
    pytest.importorskip("gmsh")
    from toporlogy.fem.mesh.model import Elastic
    from toporlogy.workflow import reshape as R
    d = Domain((12, 8, 5), h=2.0)
    holes = [Cut(CylinderPrimitive((x, 8.0, 5.0), (0, 0, 1), 3.0, 30.0), name=f"bolt {i}") for i, x in enumerate((6.0, 18.0), 1)]
    share = element_fraction(d, lambda X: np.maximum(-np.ones(len(X)), np.max([-h.shape.sdf(X) for h in holes], axis=0)))
    done = finalize(d, share, preserve=[Bound(BoxPrimitive((0, 0, 0), (24, 16, 10)), functional=True, name="block"), *holes])
    seen, real = {}, R._calculated

    def spy(mesh, where, free, duty, ask):
        for name, f in where.items():
            c = mesh.points[mesh.facet_nodes(f)][:, :3]
            seen[name] = 0.5 * np.linalg.norm(np.cross(c[:, 1] - c[:, 0], c[:, 2] - c[:, 0]), axis=1).sum() / (2 * np.pi * 3 * 10)
        return real(mesh, where, free, duty, ask)
    R._calculated = spy
    try:
        m = R.mechanics_of_field(done, R.Duty(("bolt 1",), {"pull": (("bolt 2", (100.0, 0.0, 0.0)),)}, Elastic(70e3, 0.3)), 1.5, ())
    finally:
        R._calculated = real
    print("walls", seen, "compliance", m.total)
    assert set(seen) == {"bolt 1", "bolt 2"} and all(0.98 < v < 1.005 for v in seen.values())
