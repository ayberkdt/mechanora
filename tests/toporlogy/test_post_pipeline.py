"""toporlogy.post.finalize on analytic shapes and a synthetic two-member topology.

Pre-registered acceptance (assignment, 13 Nov 2026): volume after the whole pipeline within 0.5 % of the exact
solid, bore radius within 1 % of nominal over the full face, watertight closed manifold, Hausdorff distance to the
raw iso-surface small relative to the fine grid step, thin neck kept (one body) by the adaptive opening.
"""
from __future__ import annotations

import numpy as np
import pytest

from toporlogy import Domain
from toporlogy.post import Cut, CylinderPrimitive, Keep, PostParams, finalize, manufacturing_checks
from toporlogy.post.primitives import BoxPrimitive, element_fraction



def _common(res, exact: float) -> None:
    r = res.report
    assert r["edges"]["open"] == 0 and r["edges"]["non_manifold"] == 0
    assert r["edges"]["misoriented"] == 0 and r["edges"]["non_manifold_vertices"] == 0
    assert abs(r["volume_mesh"] / exact - 1) < 0.005
    h_f = res.grid.h
    assert r["vs_raw"]["hausdorff_final_to_ref"] < 0.6 * h_f
    assert r["vs_raw"]["hausdorff_ref_to_final"] < 0.6 * h_f
    assert r["quality"]["min_angle_deg"] > 15.0
    assert r["topology_mesh"]["bodies"] == r["topology_grid"]["bodies"]


def test_sphere() -> None:
    d = Domain((16, 16, 16), h=1.0)
    c, R = np.array([8.0, 8.0, 8.0]), 5.5
    x = element_fraction(d, lambda X: np.linalg.norm(X - c, axis=1) - R)
    res = finalize(d, x)
    exact = 4 / 3 * np.pi * R ** 3
    _common(res, exact)
    rad = np.linalg.norm(res.V - c, axis=1)
    assert np.abs(rad - R).max() < 0.02 * R
    assert res.report["topology_mesh"]["euler"] == 1


def test_tube_cylinder_with_hole() -> None:
    """Free outer cylinder (from the density), exact coaxial hole (Cut)."""
    d = Domain((14, 14, 10), h=1.0)
    c = np.array([7.0, 7.0, 5.0])
    outer, inner = CylinderPrimitive(c, (0, 0, 1), 5.5), CylinderPrimitive(c, (0, 0, 1), 2.5)
    solid = lambda X: np.maximum(np.maximum(outer.sdf(X), -inner.sdf(X)), np.abs(X[:, 2] - 5.0) - 3.0)  # noqa: E731
    x = element_fraction(d, solid)
    res = finalize(d, x, preserve=[Cut(inner, name="hole")])
    exact = np.pi * (5.5 ** 2 - 2.5 ** 2) * 6.0
    _common(res, exact)
    hole = next(i for i in res.report["interfaces"] if i["name"] == "hole")
    assert hole["radius_rel_error_max"] < 0.01
    assert res.report["topology_mesh"]["tunnels"] == 1


def test_plate_with_bore() -> None:
    d = Domain((16, 16, 6), h=1.0)
    c, R = np.array([8.0, 8.0, 3.0]), 3.5
    bore = CylinderPrimitive(c, (0, 0, 1), R)
    plate = lambda X: np.maximum(np.maximum(1 - X[:, 2], X[:, 2] - 5), -bore.sdf(X))  # noqa: E731
    x = element_fraction(d, plate)
    res = finalize(d, x, preserve=[Cut(bore, name="bore")])
    exact = 16 * 16 * 4 - np.pi * R * R * 4
    _common(res, exact)
    b = next(i for i in res.report["interfaces"] if i["name"] == "bore")
    assert abs(b["radius_mean"] / R - 1) < 0.01
    assert b["radius_rel_error_max"] < 0.01 and b["vertices"] > 200
    env = next(i for i in res.report["interfaces"] if i["name"] == "envelope")
    assert max(abs(env["distance_min"]), abs(env["distance_max"])) < 0.1 * res.grid.h
    ck = manufacturing_checks(res, min_wall=3.5)
    assert ck.passed, ck.table()
    assert abs(ck.measured["wall_ray"]["p5"] - 4.0) < 0.1


def test_neck_keeps_one_body() -> None:
    """Two bars joined by a 2×2-element neck (half thickness h); the start radius 1.6 h would cut it."""
    d = Domain((30, 10, 10), h=1.0)
    bar1, bar2 = BoxPrimitive((1, 2, 2), (13, 8, 8)), BoxPrimitive((17, 2, 2), (29, 8, 8))
    neck = BoxPrimitive((12, 4, 4), (18, 6, 6))
    solid = lambda X: np.minimum(np.minimum(bar1.sdf(X), bar2.sdf(X)), neck.sdf(X))  # noqa: E731
    x = element_fraction(d, solid)
    pads = [Keep(BoxPrimitive((1, 2, 2), (3, 8, 8)), name="support pad"), Keep(BoxPrimitive((27, 2, 2), (29, 8, 8)), name="load pad")]
    res = finalize(d, x, preserve=pads, params=PostParams(r_open=1.6))
    op = res.report["opening"]
    assert op["trials"][0]["accepted"] is False
    assert op["trials"][0]["topology"]["bodies"] == 2          # the first radius would have split the part
    assert op["topology_before"]["bodies"] == 1
    assert 0 < op["r_used"] < 1.0
    assert res.report["topology_mesh"]["bodies"] == 1
    assert res.report["topology_grid"]["bodies"] == 1


@pytest.mark.parametrize("smoothing", ["sinc"])
def test_sinc_and_decimation(smoothing: str) -> None:
    d = Domain((12, 12, 12), h=1.0)
    c, R = np.array([6.0, 6.0, 6.0]), 4.0
    x = element_fraction(d, lambda X: np.linalg.norm(X - c, axis=1) - R)
    res = finalize(d, x, params=PostParams(smoothing=smoothing, target_faces=4000))
    r = res.report
    assert r["decimation"]["applied"] and len(res.F) < 6000
    assert r["edges"]["open"] == 0 and r["edges"]["non_manifold"] == 0
    assert abs(r["volume_mesh"] / (4 / 3 * np.pi * R ** 3) - 1) < 0.01


# ------------------------------------------------------------------------------------- PR-05: CAD envelope
@pytest.mark.parametrize("source", ["csg", "stl"])
def test_cad_envelope_follows_the_curved_part_surface(source: str) -> None:
    """Full-density cylinder (no volume matching): the finished side face is the envelope. Measured 24 Nov 2026 at
    h_f = 1/3: envelope="voxel" max |r − R| = 0.113 (0.34 h_f), "cad" from the CSG shape 0.0025 (0.008 h_f)."""
    import pyvista as pv

    from toporlogy import geometry as G
    R, H, c = 5.3, 6.0, np.array([0.37, 0.21])
    shape = G.Cylinder((c[0], c[1], 0.0), (c[0], c[1], H), R)
    d = G.voxelize(shape, 1.0, padding=1)
    if source == "csg":
        part = shape
    else:                                       # 192-gon: within R·(1 − cos(π/192)) = 7e-4 of the cylinder
        cy = pv.Cylinder(center=(c[0], c[1], H / 2), direction=(0, 0, 1), radius=R, height=H, resolution=192,
                         capping=True).triangulate()
        part = (np.asarray(cy.points, float), np.asarray(cy.faces).reshape(-1, 4)[:, 1:])
    err = {}
    for env in ("voxel", "cad"):
        res = finalize(d, np.ones(d.shape), params=PostParams(upsample=3, envelope=env, volume_match="none"),
                       part=part if env == "cad" else None)
        side = np.abs(res.V[:, 2] - H / 2) < 2.0
        err[env] = float(np.abs(np.hypot(res.V[side, 0] - c[0], res.V[side, 1] - c[1]) - R).max())
        h_f = res.grid.h
    assert err["cad"] < 0.25 * h_f
    assert err["cad"] < 0.1 * err["voxel"]
    print(f"\n  {source}: max |r - R| voxel {err['voxel']:.4f}, cad {err['cad']:.4f} (h_f {h_f:.3f})")


def test_cad_envelope_needs_the_part_geometry() -> None:
    d = Domain((6, 6, 6), h=1.0, frac=np.full((6, 6, 6), 0.5))
    with pytest.raises(ValueError, match="needs the part geometry"):
        finalize(d, np.ones(d.shape), params=PostParams(upsample=2, envelope="cad"))
    with pytest.raises(ValueError, match=r'"voxel" \| "cad"'):
        finalize(d, np.ones(d.shape), params=PostParams(upsample=2, envelope="exact"))


def test_yaml_envelope_cad_needs_a_csg_or_stl_domain() -> None:
    from pathlib import Path

    import yaml

    from toporlogy.configuration.build import build_setup
    from toporlogy.configuration.registry import ConfigError
    ex = Path(__file__).resolve().parents[2] / "examples"
    raw = yaml.safe_load((ex / "lbracket_bore3d.yaml").read_text(encoding="utf-8"))      # domain type csg
    for st in raw["post"]:
        if st["type"] == "finalize":
            st["envelope"] = "cad"
    assert "finalize" in [n for n, _ in build_setup(raw).post]
    raw = yaml.safe_load((ex / "cantilever3d.yaml").read_text(encoding="utf-8"))         # domain type box
    raw["post"] = [{"type": "finalize", "envelope": "cad"}]
    with pytest.raises(ConfigError, match="envelope: cad needs the part geometry"):
        build_setup(raw)


@pytest.mark.parametrize("edge", [1.0, 0.5])
def test_a_new_mesh_has_the_edges_of_its_envelope(edge: float) -> None:
    """31 December 2026. Contouring cut every edge of the design space off, by up to a cell of the new mesh, and with it the corners of the members that
    lie along it: of the cantilever r1 of the sweep the first cells of T10 meshes of 1 h had lost 12 % there, and the stiffness hung on their size."""
    d = Domain((16, 8, 8), h=1.0)
    c = d.element_centers().reshape(-1, 3)
    x = np.ones(len(c))
    x[(np.abs(c[:, 1] - 4) < 2) & (np.abs(c[:, 2] - 4) < 2)] = 0.0                                              # a box tube
    r = finalize(d, x, params=PostParams(sigma=0.3))
    from toporlogy.post import mesh as M
    from toporlogy.post.pipeline import remesh
    from toporlogy.post.smooth import least_angles
    V, F, info = remesh(r, edge=edge)
    assert info["edge"] == edge and M.is_watertight(F, len(V)) and M.mesh_topology(V, F)["euler"] == M.mesh_topology(r.V, r.F)["euler"]
    lo, hi = np.zeros(3), np.array([16.0, 8.0, 8.0])
    on = (np.abs(V - lo) < 1e-9) | (np.abs(V - hi) < 1e-9)
    along = np.sort(V[on[:, 1] & on[:, 2] & (V[:, 1] < 1) & (V[:, 2] < 1)][:, 0])
    print("box tube, edge", edge, "points along one edge", len(along), "corners", int(on.all(axis=1).sum()), "volume", M.enclosed_volume(V, F) / r.report["volumes"]["shape"] - 1)
    assert along[0] == 0.0 and along[-1] == 16.0 and np.diff(along).max() < 2.1 * edge and on.all(axis=1).sum() == 8
    assert abs(M.enclosed_volume(V, F) / r.report["volumes"]["shape"] - 1) < 2e-3 and least_angles(V, F).min() > 10.0
    # every point of a face lies in it, and the triangles over an edge are gone
    n = M.face_normals(V, F)
    whole = np.array([on[f].any(axis=0).any() and np.abs(q).max() > 1 - 1e-9 for f, q in zip(F, n, strict=True)])
    beside = on[F].any(axis=2).all(axis=1) & ((V[F] - lo < 0.9 * edge) | (hi - V[F] < 0.9 * edge)).all(axis=1).sum(axis=1).__ge__(2)
    assert whole[beside].all()


def test_the_grid_of_a_new_mesh_keeps_off_the_faces_of_boxes() -> None:
    """31 December 2026. The planes of the grid lay in the faces of the design space whenever the length of an edge divided it: contouring made triangles
    without a size there, which smoothing turned over where a wall runs into the face (the stool at an edge of 1 mm: 29 folds, and gmsh refused it)."""
    from toporlogy.post import Bound
    from toporlogy.post import mesh as M
    from toporlogy.post.pipeline import _start, remesh
    from toporlogy.post.smooth import least_angles
    rng = np.random.default_rng(5)
    for e in (1.0, 0.75, 0.625):
        for lo, hi in ((np.zeros(3), np.array([32.0, 32.0, 40.0])), (rng.uniform(-3, 0, 3), rng.uniform(9, 20, 3))):
            at = _start(lo - 2 * e, e, [Bound(BoxPrimitive(tuple(lo), tuple(hi)), functional=True)])
            planes = [np.abs((v - at) / e - np.round((v - at) / e)) for v in (lo, hi)]
            assert (at <= lo - 2 * e).all() and (lo - 3 * e < at).all() and np.min(planes) > 0.24        # two faces: a quarter of a cell at worst
    d = Domain((16, 8, 10), h=1.0)
    c = d.element_centers().reshape(-1, 3)
    arch = finalize(d, np.clip(np.hypot(c[:, 0] - 8, c[:, 2]) - 6.0, 0, 1), params=PostParams(sigma=0.3))
    for edge in (1.0, 0.5):                                                                              # it thins out towards the floor
        V, F, info = remesh(arch, edge=edge)
        print("arch, edge", edge, "least angle", round(float(least_angles(V, F).min()), 2))
        assert info["edge"] == edge and not len(M.crossings(V, F)) and least_angles(V, F).min() > 15.0      # 10.3 and 12.7 degrees before


def test_a_shape_that_nearly_touches_itself_is_meshed_at_the_size_asked_for() -> None:
    """31 December 2026. Whether two balls that nearly touch are one or two for a grid is chance, at every spacing. The spacing was halved until it came out
    right, which made eight times the cells of the stool; now the grid is moved by a part of a cell first."""
    from toporlogy.post import mesh as M
    from toporlogy.post.pipeline import remesh
    d = Domain((22, 12, 12), h=1.0)
    c = d.element_centers().reshape(-1, 3)
    ball = lambda x: np.linalg.norm(c - np.array([x, 6.0, 6.0]), axis=1) - 4.5                                       # noqa: E731
    res = finalize(d, np.clip(0.5 - np.minimum(ball(6.0), ball(16.0)), 0, 1), params=PostParams(sigma=0.0, keep_bodies="all", r_close=0.0, r_open=0.0))
    ref, at_once = M.mesh_topology(res.V, res.F), 0
    assert ref["bodies"] == 2 and not res.report["crossings"]
    sizes = np.linspace(0.8, 1.3, 11)
    for edge in sizes:
        V, F, info = remesh(res, edge=float(edge))
        t = M.mesh_topology(V, F)
        assert (t["bodies"], t["euler"]) == (2, 2.0) and not len(M.crossings(V, F)) and info["edge"] == edge, info
        at_once += len(info["tries"]) == 1
    print("right at the first place of the grid:", at_once, "of", len(sizes), "sizes")
    assert at_once < len(sizes)


def _near_misses():
    ball = lambda P, x: np.linalg.norm(P - np.array([x, 0.0, 0.0]), axis=1) - 4.0                                    # noqa: E731
    bore = lambda P, x: np.hypot(P[:, 0] - x, P[:, 1]) - 3.0                                                         # noqa: E731
    plate = lambda P: np.maximum.reduce([np.abs(P[:, 0]) - 8, np.abs(P[:, 1]) - 5, np.abs(P[:, 2]) - 2])             # noqa: E731
    return {"two balls 0.3 apart": lambda P: np.minimum(ball(P, -4.15), ball(P, 4.15)),
            "two balls joined over 0.2": lambda P: np.minimum(ball(P, -3.9), ball(P, 3.9)),
            "two bores with a wall of 0.3": lambda P: np.maximum.reduce([plate(P), -bore(P, -3.15), -bore(P, 3.15)])}


@pytest.mark.parametrize("name", list(_near_misses()))
def test_smoothing_leaves_no_triangles_that_cut_each_other(name: str) -> None:
    """31 December 2026. Where a gap or a wall is thinner than a cell, the points slid through each other. The finished bracket of the study had such a
    place, and so had every new mesh of it; nothing looked for them."""
    from toporlogy.post import mesh as M
    from toporlogy.post import sdf as S
    from toporlogy.post import smooth as SM
    phi, n = _near_misses()[name], np.array([22, 22, 16])
    g = S.Grid(-0.5 * n + np.array([0.13, 0.21, 0.37]), 1.0, tuple(int(k) + 1 for k in n))
    V, F = M.extract(phi(g.points()).reshape(g.shape), g)
    plain, kept = (SM.relax(V, F, 8, phi=phi, phi_step=1e-3, max_move=1.0, check=c) for c in (False, True))
    print(name, "cuts: contoured", len(M.crossings(V, F)), "smoothed", len(M.crossings(plain, F)), "with the check", len(M.crossings(kept, F)))
    assert not len(M.crossings(V, F)) and len(M.crossings(plain, F)) and not len(M.crossings(kept, F))
    off = np.abs(phi(kept))                                                 # held back: where the contoured mesh had them, and only at that place
    print("    off the shape:", round(100 * float((off > 1e-6).mean()), 1), "% of the points, by at most", round(float(off.max()), 3), "; contoured", round(float(np.abs(phi(V)).max()), 3))
    assert off.max() <= np.abs(phi(V)).max() and (off > 1e-6).mean() < 0.05


def test_triangles_that_cut_each_other_are_found() -> None:
    """31 December 2026. Against every pair tried by itself, for triangles of very different sizes."""
    from toporlogy.post import mesh as M
    rng = np.random.default_rng(3)
    T = rng.uniform(0, 1, (240, 1, 3)) + rng.uniform(-1, 1, (240, 3, 3)) * np.repeat([0.03, 0.1, 0.4], 80)[:, None, None]
    V, F = T.reshape(-1, 3), np.arange(720).reshape(-1, 3)

    def through(p, q, t) -> bool:                                                                     # the side p q and the triangle t
        A = np.stack([q - p, t[0] - t[1], t[0] - t[2]], axis=1)
        s, u, v = np.linalg.solve(A, t[0] - p)
        return 0 < s < 1 and u > 0 and v > 0 and u + v < 1

    one_by_one = {(i, j) for i in range(240) for j in range(i) if any(through(T[a][k], T[a][k - 1], T[b]) for a, b in ((i, j), (j, i)) for k in range(3))}
    found = M.crossings(V, F)
    assert len(one_by_one) > 150 and {(max(p), min(p)) for p in found.tolist()} == one_by_one and len(found) == len(one_by_one)
    # neighbours in a plane do not cut each other; one that is folded back onto the other lies on it
    V = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    F = np.array([[0, 1, 2], [2, 1, 3]])
    assert not len(M.crossings(V, F))
    V[3] = [0.2, 0.2, 0.0]
    assert len(M.crossings(V, F)) == 1
