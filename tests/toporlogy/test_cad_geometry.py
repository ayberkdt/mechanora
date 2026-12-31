"""Exact geometry: topology, measures, queries and triangles of CAD parts (prereg docs/foundations/prereg/GP_G1_geometry.md,
GK1 to GA4)."""
from __future__ import annotations

import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from _cad_samples import Known, box, cad_test, compound, known_parts, rod

SRC = Path(__file__).resolve().parents[2] / "src"
pi = math.pi


@pytest.fixture(scope="module")
def K():
    from toporlogy.cad.kernel import occ
    return occ()


@pytest.fixture(scope="module")
def parts(K) -> dict[str, tuple[Known, object]]:
    from toporlogy.cad.model import cad_part
    return {k.name: (k, cad_part(k.shape, k.name)) for k in known_parts(K)}


@pytest.fixture(scope="module")
def lens(K):
    from toporlogy.cad.model import cad_part, placement
    from toporlogy.cad.queries import common_part
    ball = cad_part(K.BRepPrimAPI_MakeSphere(3.0).Shape(), "ball")
    return common_part(ball, ball.moved(placement(None, (2.0, 0.0, 0.0))))


NAMES = ("box", "plate with a hole", "ball", "ring", "frustum", "cone with a tip", "hollow ball", "tube", "two crossed rods",
         "rounded box", "elliptic prism", "ball of splines", "plate with five holes", "two boxes")


def run(code: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run([sys.executable, "-c", f"import sys; sys.path.insert(0, {str(SRC)!r})\n" + code], capture_output=True, text=True, timeout=300)


def test_gk1_without_the_package_everything_else_works_and_the_call_names_it():
    r = run("""
sys.modules['OCP'] = None
import toporlogy, toporlogy.geometry, toporlogy.fem.mesh.cad, toporlogy.cad, toporlogy.cad.model, toporlogy.cad.queries, toporlogy.cad.tessellation
from toporlogy.cad.kernel import cad_kernel, NoCadKernel
try:
    cad_kernel()
except NoCadKernel as e:
    print('said', e)
""")
    assert r.returncode == 0, r.stderr
    assert "toporlogy[cad]" in r.stdout and "cadquery-ocp" in r.stdout


CAD = """
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import cad_part
def cad():
    K = occ(); return cad_part(K.BRepPrimAPI_MakeSphere(3.0).Shape()).volume
"""
SOLVE = """
def solve():
    import numpy as np, scipy.sparse as sp
    from toporlogy.solvers import pardiso
    A = sp.diags([np.full(999, -1.0), np.full(1000, 2.0), np.full(999, -1.0)], [-1, 0, 1], format='csr')
    b = np.ones(1000)
    if pardiso.available():
        import pypardiso
        x = pypardiso.spsolve(A, b)
    else:
        import scipy.sparse.linalg as sla
        x = sla.spsolve(A.tocsc(), b)
    return float(abs(A @ x - b).max())
def net():
    import torch
    a = torch.rand(200, 200, dtype=torch.float64); return float((torch.linalg.solve(a, a) - torch.eye(200, dtype=torch.float64)).abs().max())
"""


@cad_test
@pytest.mark.parametrize("order", ["cad solve net", "net cad solve", "solve net cad"])
def test_gk2_the_kernel_beside_torch_and_pardiso(order):
    calls = f"for f in {order!r}.split() * 2: print((f, dict(cad=cad, solve=solve, net=net)[f]()))"
    r = run(CAD + SOLVE + calls)
    assert r.returncode == 0, r.stderr[-2000:]
    got = [eval(line) for line in r.stdout.splitlines()]                                    # noqa: S307 - our own output
    assert len(got) == 6
    for name, value in got:
        assert abs(float(value) - (36 * pi if name == "cad" else 0.0)) < 1e-8


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_gt1_relations_are_the_same_from_both_sides(parts, name):
    _, p = parts[name]
    for f in p.faces:
        assert all(f.id in p.edge_faces[e] for e in p.face_edges[f.id])
        assert all(f.id in p.neighbours(g) and p.common_edges(f.id, g) == p.common_edges(g, f.id) for g in p.neighbours(f.id))
        assert all(f.id in p.solid_faces(s) for s in p.face_solids[f.id])
    for e in p.edges:
        assert all(e.id in p.face_edges[f] for f in p.edge_faces[e.id])
        assert all(e.id in p.vertex_edges[v] for v in (e.start, e.end) if v is not None)
    for v in p.vertices:
        assert all(v.id in (p.edges[e].start, p.edges[e].end) for e in p.vertex_edges[v.id])
    for s in p.solids:
        assert all(s.id in p.face_solids[f] for f in p.solid_faces(s.id))
    assert sorted(w for f in p.faces for w in f.wires) == list(range(len(p.wires)))


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_gt2_handles_by_the_formula_and_by_the_triangles(parts, name):
    from toporlogy.cad.tessellation import triangles_of
    k, p = parts[name]
    assert p.handles() == k.handles and len(p.solids) == k.solids
    t = triangles_of(p, 0.02 * float((p.box[1] - p.box[0]).max()))
    assert t.euler == 2 * len(p.shells) - 2 * k.handles


@cad_test
@pytest.mark.parametrize("y", [10.0, 8.5])
def test_gt2_a_circle_that_touches_the_outline_of_its_face(K, y):
    """The circle of the rod touches the side of the plate at one corner of the other box: both wires are one border."""
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.tessellation import triangles_of
    p = cad_part(K.BRepAlgoAPI_Fuse(box(K, 20.0, 20.0, 5.0), rod(K, 3.0, 5.0, (3.0, y, 0.0))).Shape(), "plate and rod")
    two = [f for f in p.faces if len(f.wires) > 1]
    touching = [f for f in two if len({v for w in f.wires for e, _ in p.wires[w].edges for v in (p.edges[e].start, p.edges[e].end)})
                < sum(len({v for e, _ in p.wires[w].edges for v in (p.edges[e].start, p.edges[e].end)}) for w in f.wires)]
    assert touching and triangles_of(p, 0.05).euler == 2                       # otherwise the case is none
    assert p.handles() == 0


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_gt3_every_edge_is_used_once_in_each_sense(parts, name):
    _, p = parts[name]
    use = {e.id: 0 for e in p.edges if not e.degenerate}
    count = dict.fromkeys(use, 0)
    for f in p.faces:
        assert all(p.wires[w].closed for w in f.wires)
        for loop in p.loops(f.id):
            for e, s in loop:
                if e in use:
                    use[e] += s
                    count[e] += 1
    assert set(count.values()) == {2} and set(use.values()) == {0} and p.closed


@cad_test
def test_gt4_numbers_of_entities(parts):
    known = [(k, p) for k, p in parts.values() if k.counts]
    assert len(known) >= 8
    for k, p in known:
        n = p.counts
        assert (n["vertices"], n["edges"], n["faces"], n["wires"]) == k.counts, k.name


@cad_test
@pytest.mark.parametrize("name", ["plate with a hole", "ring", "frustum", "two crossed rods", "plate with five holes"])
def test_gt5_nothing_changes_under_a_rigid_motion(parts, name):
    from toporlogy.cad.model import placement
    _, p = parts[name]
    rng = np.random.default_rng(7)
    J = np.sort(np.linalg.eigvalsh(p.mass().second))
    for _ in range(3):
        R = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        R = R * np.sign(np.linalg.det(R))
        t = rng.uniform(-100, 100, 3)
        q = p.moved(placement(R, t))
        assert q.counts == p.counts
        assert np.allclose([e.length for e in q.edges], [e.length for e in p.edges], rtol=1e-10, atol=1e-12)
        assert np.allclose([f.area for f in q.faces], [f.area for f in p.faces], rtol=1e-10)
        assert [f.inside for f in q.faces] == [f.inside for f in p.faces]
        assert abs(q.volume / p.volume - 1.0) < 1e-10
        assert np.allclose(np.sort(np.linalg.eigvalsh(q.mass().second)), J, rtol=1e-10)
        assert np.abs(q.mass().centre - (R @ p.mass().centre + t)).max() < 1e-9


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_gm1_volume_area_centre_and_second_moments(parts, name):
    k, p = parts[name]
    assert abs(p.volume / k.volume - 1.0) < 1e-9 and abs(p.area / k.area - 1.0) < 1e-9
    if k.body is not None:
        m, size = p.mass(), float((p.box[1] - p.box[0]).max())
        assert abs(m.mass / k.body.mass - 1.0) < 1e-9 and np.abs(m.centre - k.body.centre).max() < 1e-9 * size
        assert np.abs(m.second - k.body.second).max() < 1e-9 * np.trace(k.body.second)


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_gm2_inside_or_outside(parts, name):
    from toporlogy.cad.queries import inside_part
    k, p = parts[name]
    lo, hi = p.box
    P = np.random.default_rng(3).uniform(lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo), (7000, 3))
    if k.distance is not None:
        P = P[np.abs(k.distance(P)) > 1e-6]
    got = inside_part(p, P)
    assert (got != 0).all() and ((got == 1) == k.inside(P)).all()


@cad_test
@pytest.mark.parametrize("name", ["box", "ball", "ring", "hollow ball", "tube", "rounded box", "two boxes", "ball of splines"])
def test_gm3_signed_distance_and_nearest_point(parts, name):
    from toporlogy.cad.queries import nearest_on
    k, p = parts[name]
    lo, hi = p.box
    P = np.random.default_rng(4).uniform(lo - 0.3 * (hi - lo), hi + 0.3 * (hi - lo), (500, 3))
    n = nearest_on(p, P)
    limit = 1e-6 if name == "ball of splines" else 1e-9
    assert np.abs(n.distance - k.distance(P)).max() < limit
    assert np.abs(k.distance(n.point)).max() < limit
    assert np.abs(np.linalg.norm(P - n.point, axis=1) - np.abs(n.distance)).max() < limit
    assert np.abs(n.point + n.distance[:, None] * n.normal - P)[n.face >= 0].max() < limit
    assert n.how == ("kernel" if name == "ball of splines" else "closed_form") and 0.0 < n.error <= 1e-5


def bends_by_differences(at, x: np.ndarray, h: float = 1e-4) -> np.ndarray:
    """Principal curvatures from the change of the normal along two directions of the surface."""
    n = at(x[None]).normal[0]
    a = np.cross(n, np.eye(3)[np.abs(n).argmin()])
    a /= np.linalg.norm(a)
    b = np.cross(n, a)
    S = np.empty((2, 2))
    for j, t in enumerate((a, b)):
        up, down = at((x + h * t)[None]), at((x - h * t)[None])
        dn, dx = up.normal[0] - down.normal[0], up.point[0] - down.point[0]
        S[:, j] = (dn @ a / (dx @ t), dn @ b / (dx @ t))
    return np.sort(np.linalg.eigvals(S).real)[::-1]


@cad_test
def test_gm4_normals_and_curvatures(parts):
    from toporlogy.cad.queries import at_face
    rng = np.random.default_rng(5)
    seen = set()
    for name, kind, inside, limit in (("plate with a hole", "plane", None, 1e-9), ("plate with a hole", "cylinder", False, 1e-9), ("tube", "cylinder", True, 1e-9),
                                      ("frustum", "cone", True, 1e-9), ("ball", "sphere", True, 1e-9), ("hollow ball", "sphere", False, 1e-9),
                                      ("ring", "torus", True, 1e-9), ("ball of splines", "bspline", None, 1e-6)):
        _, p = parts[name]
        for f in (f for f in p.faces if f.kind == kind and f.inside is inside):
            seen.add((kind, inside))
            T = rng.normal(size=(20, 3)) + np.asarray(f.centre)
            a = at_face(p, f.id, T)
            assert np.abs(np.linalg.norm(a.normal, axis=1) - 1.0).max() < 1e-12
            assert np.abs(np.einsum("nki,ni->nk", a.ways, a.normal)).max() < 1e-7
            r = np.hypot(a.point[:, 0], a.point[:, 1])
            if kind == "plane":
                want, N = np.zeros((20, 2)), None
            elif name == "plate with a hole":
                want, N = np.tile([0.0, -0.2], (20, 1)), np.c_[(20, 15) - a.point[:, :2], np.zeros(20)] / 5.0
            elif name == "tube":
                want, N = np.tile([1 / 6, 0.0], (20, 1)), np.c_[a.point[:, :2], np.zeros(20)] / 6.0
            elif kind == "cone":                                            # normal (7, 2)/√53 in the plane (r, z); 1/R = n_r / r
                N = np.c_[7 * a.point[:, :2] / r[:, None], np.full(20, 2.0)] / math.sqrt(53)
                want = np.c_[7 / math.sqrt(53) / r, np.zeros(20)]
            elif kind == "torus":
                e = np.c_[a.point[:, :2] / r[:, None], np.zeros(20)]
                N = (a.point - 5 * e) / 2.0
                want = np.c_[np.full(20, 0.5), np.einsum("ij,ij->i", N, e) / r]
            else:
                R, s = (6.0, -1.0) if name == "hollow ball" else (3.0, 1.0)
                want, N = np.full((20, 2), s / R), s * a.point / R
            assert np.abs(a.bends - want).max() < limit, (name, kind)
            if N is not None:
                assert np.abs(a.normal - N).max() < limit, (name, kind)
            if kind != "bspline":
                for x, k in zip(a.point[:3], a.bends[:3], strict=True):
                    assert np.abs(bends_by_differences(lambda y, p=p, f=f: at_face(p, f.id, y), x) - k).max() < 1e-6, (name, kind)
    assert len(seen) == 8


@cad_test
def test_gm5_distance_and_common_volume_of_two_parts(K):
    from toporlogy.cad.model import cad_part, placement
    from toporlogy.cad.queries import between, common_part
    ball = cad_part(K.BRepPrimAPI_MakeSphere(3.0).Shape(), "ball")
    block = cad_part(box(K, 4, 4, 4, (-2, -2, -2)), "block")
    at = lambda p, *t: p.moved(placement(None, t))                                                        # noqa: E731
    assert abs(between(ball, at(ball, 5, 6, 7)).distance - (math.sqrt(110) - 6)) < 1e-9
    assert abs(between(block, at(ball, 7, 0.5, 1)).distance - 2.0) < 1e-9                                 # in front of a face
    assert abs(between(block, at(ball, 7, 8, 9)).distance - (math.sqrt(25 + 36 + 49) - 3)) < 1e-9         # at a corner
    a, b = cad_part(rod(K, 1, 40, (0, 0, -20)), "a"), cad_part(rod(K, 2, 40, (-20, 5, 3), (1, 0, 0)), "b")
    assert abs(between(a, b).distance - 2.0) < 1e-9
    ring = cad_part(K.BRepPrimAPI_MakeTorus(5.0, 1.0).Shape(), "ring")
    assert abs(between(ring, at(ball, 0, 0, 0)).distance - 1.0) < 1e-9
    apart = between(ball, at(ball, 5, 6, 7))
    assert apart.state == "apart" and abs(np.linalg.norm(apart.points[0] - apart.points[1]) - apart.distance) < 1e-9
    touch = between(block, at(block, 4, 1, 0))
    assert touch.state == "touching" and touch.volume == 0.0
    over = between(block, at(block, 3, 1, 0))
    assert over.state == "overlapping" and abs(over.volume / 12.0 - 1.0) < 1e-9
    assert common_part(block, at(block, 40, 0, 0)) is None


LENS = pi * (4 * 3 + 2) * (2 * 3 - 2) ** 2 / 12.0


@cad_test
def test_gm5_common_volume_of_two_balls(lens):
    """Missed by 4.4e-9 until 31 December 2026: the kernel puts the circle where they meet as a spline on both of them, right to its
    tolerance of 1e-7 mm. The circle in space is exact, and our own integration takes it from there now."""
    assert abs(lens.volume / LENS - 1.0) < 1e-9


@cad_test
@pytest.mark.parametrize("angle", [0.0, 0.1, 0.5, 0.9])
def test_gm5b_cuts_in_general_positions_against_closed_forms(K, angle):
    """Circles and ellipses that are no lines of constant u or v on their face: 1e-13, where the fitted splines gave 1e-9."""
    from toporlogy.cad.model import cad_part, placement
    from toporlogy.cad.queries import common_part
    c, s = math.cos(angle), math.sin(angle)
    M = np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])
    half = cad_part(box(K, 40, 40, 40, (0, 0, 0)), "half")

    def above(shape, foot, turn=1.0):                                    # the part on one side of a plane through ``foot``
        R = M @ np.diag([1.0, turn, turn])
        return common_part(cad_part(shape, "part"), half.moved(placement(R, np.asarray(foot) - R @ np.array([20.0, 20.0, 0.0]))))
    cut = above(rod(K, 2, 10, (0, 0, 0)), (0, 0, 5))
    assert abs(cut.volume / (20 * pi) - 1) < 1e-13                                                  # a rod cut at an angle
    assert max(abs(f.area / (20 * pi) - 1) for f in cut.faces if f.kind == "cylinder") < 1e-13
    assert min(abs(f.area * c / (4 * pi) - 1) for f in cut.faces if f.kind == "plane") < 1e-13
    cap = above(K.BRepPrimAPI_MakeSphere(3.0).Shape(), M @ np.array([0.0, 0.0, 1.0]))
    assert abs(cap.volume / (28 * pi / 3) - 1) < 1e-13                                     # a cap of the height 2
    cone = K.BRepPrimAPI_MakeCone(3.0, 1.0, 6.0).Shape()
    if angle <= 0.5:                                                                       # two pieces of a cone make it up
        both = above(cone, (0, 0, 3)).volume + above(cone, (0, 0, 3), -1.0).volume
        assert abs(both / (26 * pi) - 1) < 1e-13


@cad_test
def test_gm7_the_error_that_is_said_covers_the_true_one(parts, lens):
    for name, (k, p) in parts.items():
        assert abs(p.volume - k.volume) <= p.errors["volume"] + 1e-15 * k.volume and abs(p.area - k.area) <= p.errors["area"] + 1e-15 * k.area, name
        assert p.errors["volume"] < 1e-6 * k.volume and p.errors["area"] < 1e-6 * k.area, name
    assert abs(lens.volume / LENS - 1.0) <= lens.errors["volume"] / LENS < 1e-6


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_mi1_our_own_integration_on_every_face(parts, name):
    """Without the kernel's rules, on all kinds of faces."""
    from toporlogy.cad.measures import face_integrals, solid_moments
    k, p = parts[name]
    m = [face_integrals(f) for f in p.parts_of_shape["faces"]]
    assert abs(sum(x.area for x in m) / k.area - 1.0) < 1e-11
    assert sum(x.error[0] for x in m) < 1e-11 * k.area
    o = np.array([1.0, -2.0, 0.5])
    V, first, second, error = solid_moments(p.parts_of_shape["faces"], [f.sense for f in p.faces], o)
    assert abs(V / k.volume - 1.0) < 1e-11 and error < 1e-10 * k.volume
    if k.body is not None:
        c = first / V
        assert np.abs(o + c - k.body.centre).max() < 1e-10
        assert np.abs(second - V * np.outer(c, c) - k.body.second).max() < 1e-10 * np.trace(k.body.second)


@cad_test
def test_mi2_splines_without_the_kernel(K, parts):
    """Points and tangents of rational and ordinary splines against the kernel, and derivatives against differences."""
    from toporlogy.cad.measures import spline_surface
    from toporlogy.cad.splines import SplineSurface, spline_basis
    _, p = parts["ball of splines"]
    f = p.parts_of_shape["faces"][0]
    s, a = spline_surface(K.as_face(f)), K.BRepAdaptor_Surface(K.as_face(f), False)
    rng = np.random.default_rng(9)
    u, v = rng.uniform(0, 2 * pi, 300), rng.uniform(-pi / 2, pi / 2, 300)
    S, Su, Sv = s.at(u, v)
    q, du, dv = K.gp_Pnt(), K.gp_Vec(), K.gp_Vec()
    for i in range(300):
        a.D1(float(u[i]), float(v[i]), q, du, dv)
        assert np.abs(S[i] - (q.X(), q.Y(), q.Z())).max() < 1e-13 * 10
        assert max(np.abs(Su[i] - (du.X(), du.Y(), du.Z())).max(), np.abs(Sv[i] - (dv.X(), dv.Y(), dv.Z())).max()) < 1e-12 * 10
    knots = np.array([0, 0, 0, 0, 0.2, 0.5, 0.5, 0.9, 1, 1, 1, 1.0])
    x = rng.uniform(0.01, 0.99, 200)
    first, B = spline_basis(knots, 3, x, 3)
    assert np.abs(B[:, 0].sum(1) - 1).max() < 1e-14 and np.abs(B[:, 1:].sum(2)).max() < 1e-11 and (B[:, 0] > -1e-15).all()
    P = rng.normal(size=8)
    row = first[:, None] + np.arange(4)
    val = lambda y: np.einsum("nj,nj->n", spline_basis(knots, 3, y)[1][:, 0], P[spline_basis(knots, 3, y)[0][:, None] + np.arange(4)])   # noqa: E731
    h = 1e-6
    keep = np.abs(x[:, None] - np.unique(knots)).min(1) > 2 * h
    assert np.abs(np.einsum("nj,nj->n", B[:, 1], P[row]) - (val(x + h) - val(x - h)) / (2 * h))[keep].max() < 1e-6
    assert np.abs(np.einsum("nj,nj->n", B[:, 2], P[row]) - (val(x + 1e-4) - 2 * val(x) + val(x - 1e-4)) / 1e-8)[np.abs(x[:, None] - np.unique(knots)).min(1) > 2e-4].max() < 1e-4
    flat = SplineSurface((3, 2), knots, np.array([0, 0, 0, 1, 1, 1.0]), rng.normal(size=(8, 3, 3)))
    i, C = flat.basis(x, x)
    assert np.abs(np.einsum("nk,nkx->nx", C, flat.poles.reshape(-1, 3)[i]) - flat.at(x, x)[0]).max() < 1e-13
    with pytest.raises(ValueError, match="do not go with"):
        SplineSurface((3, 2), knots, np.array([0, 0, 0, 1, 1, 1.0]), np.zeros((7, 3, 3)))
    with pytest.raises(ValueError, match="knots"):
        spline_basis(np.array([0, 1.0, 0.5]), 1, 0.2)


@cad_test
def test_gm6_wrong_input_is_named(K, parts):
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.queries import at_face, inside_part, nearest_on
    from toporlogy.cad.tessellation import NotClose, triangles_of
    _, p = parts["box"]
    sheet = cad_part(p.parts_of_shape["faces"][0], "sheet")
    with pytest.raises(ValueError, match="without a solid"):
        inside_part(sheet, np.zeros((1, 3)))
    with pytest.raises(ValueError, match="without a solid"):
        sheet.mass()
    with pytest.raises(ValueError, match=r"\(n, 3\)"):
        nearest_on(p, np.zeros((4, 2)))
    with pytest.raises(ValueError, match="finite"):
        inside_part(p, np.array([[0.0, np.nan, 0.0]]))
    with pytest.raises(KeyError, match="lid"):
        at_face(p, "lid", np.zeros((1, 3)))
    with pytest.raises(ValueError, match="rotation"):
        p.moved(np.diag([1.0, 1.0, -1.0, 1.0]))
    with pytest.raises(ValueError, match="positive"):
        triangles_of(p, 0.0)
    with pytest.raises(ValueError, match="twice"):
        p.named({0: "a", 1: "a"})
    with pytest.raises(NotClose, match="asked for"):
        triangles_of(parts["hollow ball"][1], 0.01, rounds=1)
    with pytest.raises(ValueError, match="triangles"):
        triangles_of(parts["ring"][1], 1e-9)
    assert nearest_on(sheet, np.array([[5.0, 15.0, 5.0]])).distance[0] == pytest.approx(5.0, abs=1e-12)


@cad_test
@pytest.mark.parametrize("share", [1e-2, 1e-3])
@pytest.mark.parametrize("name", NAMES)
def test_ga1_to_ga3_triangles_keep_their_distance(parts, name, share):
    from toporlogy.cad.tessellation import triangles_of
    k, p = parts[name]
    want = share * float((p.box[1] - p.box[0]).max())
    t = triangles_of(p, want)
    assert t.deviation <= want == t.asked and t.closed and set(t.face.tolist()) == set(range(len(p.faces)))
    X = t.points[t.cells]
    volume = float(np.einsum("ti,ti->", X[:, 0], np.cross(X[:, 1], X[:, 2]))) / 6.0
    assert abs(volume - k.volume) <= 1.05 * k.area * max(t.deviation, 1e-9)
    if k.distance is not None and t.deviation > 0.0:
        rng = np.random.default_rng(6)
        w = rng.dirichlet(np.ones(3), 20000)
        A = np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1)
        at = rng.choice(len(X), 20000, p=A / A.sum())
        assert np.abs(k.distance(np.einsum("nk,nkx->nx", w, X[at]))).max() <= 1.1 * t.deviation + 1e-9


@cad_test
@pytest.mark.parametrize("name", ["box", "ball", "ring", "hollow ball", "tube", "rounded box"])
def test_ga4_the_part_as_a_signed_distance(parts, name):
    from toporlogy.cad.tessellation import as_shape
    k, p = parts[name]
    s = as_shape(p, 2e-3 * float((p.box[1] - p.box[0]).max()))
    lo, hi = p.box
    P = np.random.default_rng(8).uniform(lo - s.band, hi + s.band, (8000, 3))
    d = k.distance(P)
    P, d = P[np.abs(d) < 0.95 * s.band][:2000], d[np.abs(d) < 0.95 * s.band][:2000]
    assert len(P) > 1000 and np.abs(s.sdf(P) - d).max() <= s.deviation + 1e-9


@cad_test
def test_ga4_a_part_in_the_shapes_of_the_library(K):
    """A CAD part cut by an implicit one, as voxels: the volume is that of the closed form."""
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.tessellation import as_shape
    from toporlogy.geometry import Ball, voxelize
    s = as_shape(cad_part(compound(K, box(K, 8, 8, 8)), "cube"), 1e-3) - Ball((4.0, 4.0, 4.0), 3.0)
    d = voxelize(s, 0.25)
    assert abs(float(np.asarray(d.frac).sum()) * d.h ** 3 / (512 - 36 * pi) - 1.0) < 5e-3
