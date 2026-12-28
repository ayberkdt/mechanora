"""IM — motions and forces across an interface (preregistration: docs/foundations/prereg/FD_C07_interface_map.md)."""
import math
from dataclasses import replace

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spl

from toporlogy.fem.interface_map import MAPS, MeshFace, interface_map
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.structure import resultant


def pair(element, gap=0.0, curved=False, n=(3, 5)):
    """Two bodies above each other with different meshes: the lower face of the upper one and the upper face of the lower one."""
    if element in ("T3", "T6", "Q4", "Q9"):
        a, b = rectangle(n[0], 2, 1.0, 1.0, element), rectangle(n[1], 2, 1.0, 1.0, element)
        lower, upper, up = "top", "bottom", np.array([0.0, 1.0])
    else:
        a, b = box(n[0], n[0], 2, 1.0, 1.0, 1.0, element), box(n[1], n[1] - 1, 2, 1.0, 1.0, 1.0, element)
        lower, upper, up = "front", "back", np.array([0.0, 0.0, 1.0])
    out = []
    for k, m in enumerate((a, b)):
        m = perturb(m, 0.05, seed=k + 1)
        X = m.points + k * (1.0 + gap) * up
        if curved:
            X = X + (0.1 * np.sin(2.0 * X[:, :1]) + (0.05 * X[:, 1:2] ** 2 if len(up) == 3 else 0.0)) * up
        out.append(replace(m, points=X))
    return MeshFace(out[1], out[1].facet_sets[upper]), MeshFace(out[0], out[0].facet_sets[lower])


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_im1_im2_work_and_rigid_motions(element):
    for gap in (0.0, 0.05):
        for curved in (False, True):
            to, source = pair(element, gap, curved)
            for kind in ("mortar", "nearest"):
                q = interface_map(kind, to, source, **({"tol": 0.2} if kind == "mortar" else {})).check()
                print("IM1", element, gap, curved, kind, q)
                assert q["work"] < 1e-10 and q["rigid"] < 1e-10 and q["force"] < 1e-8 and q["moment"] < 1e-8
            if gap:
                bare = interface_map("mortar", to, source, tol=0.2, arms=False).check()
                assert bare["rigid"] > 0.01 and bare["force"] < 1e-8
    for name in MAPS:
        assert name in ("mortar", "nearest", "rigid", "mean", "section")                        # "section": test_lifting_surface.py


@pytest.mark.parametrize("element", ["T6", "Q4", "T4", "T10", "H8"])
def test_im3_a_constant_traction(element):
    to, source = pair(element)
    d = to.mesh.dim
    t = np.array([0.3, -0.2, 1.0])[:d]
    f, g = (ElasticModel(q.mesh, Elastic(1.0, 0.3)).problem.traction(q.facets, t) for q in (to, source))
    back = interface_map("mortar", to, source).force(f)
    print("IM3", element, np.abs(back - g).max() / np.abs(g).max())
    assert np.abs(back - g).max() < 1e-10 * np.abs(g).max()


@pytest.mark.parametrize(("element", "order"), [("T4", 1.8), ("H8", 1.8), ("T10", 2.7)])
@pytest.mark.parametrize("kind", ["mortar", "nearest"])
def test_im4_a_wave(element, order, kind):
    err = []
    for n in ((3, 4), (6, 8), (12, 16)):
        to, source = pair(element, n=n)

        def wave(X):
            return np.column_stack([np.sin(3 * X[:, 0]) * np.cos(2 * X[:, 1]), np.cos(3 * X[:, 0] + X[:, 1]), np.sin(2 * X[:, 0] * X[:, 1])])
        got = interface_map(kind, to, source).motion(wave(source.mesh.points).ravel()).reshape(-1, 3)
        nodes = np.unique(to.nodes)
        err.append(math.sqrt(((got - wave(to.mesh.points))[nodes] ** 2).sum(axis=1).mean()))
    rate = np.log2(np.array(err[:-1]) / np.array(err[1:]))
    print("IM4", element, kind, err, rate)
    assert rate[-1] > order


def halves(gap=0.0):
    """A bar of two halves with different meshes."""
    a, b = box(4, 3, 3, 20.0, 10.0, 10.0, "H8"), box(5, 4, 5, 20.0, 10.0, 10.0, "H8")
    return a, replace(b, points=b.points + [20.0 + gap, 0.0, 0.0])


def both(a, b):
    """The two halves as one mesh whose parts do not share a node."""
    return Mesh(np.vstack([a.points, b.points]), np.vstack([a.cells, b.cells + a.n_nodes]), a.element)


def test_im5_two_systems_make_one():
    """u_b on the interface = T u_a: the reduced system of the two halves against the tie in one model."""
    a, b = halves()
    ma = ElasticModel(a, Elastic(1000.0, 0.3)).fix("left")
    mb = ElasticModel(b, Elastic(1000.0, 0.3)).traction("right", [0.5, 1.0, -2.0], case="F")
    m = interface_map("mortar", MeshFace(b, b.facet_sets["left"]), MeshFace(a, a.facet_sets["right"]))
    free = np.setdiff1d(np.arange(ma.n), 3 * np.repeat(a.node_sets["left"], 3) + np.tile(np.arange(3), len(a.node_sets["left"])))
    own = np.setdiff1d(np.arange(mb.n), m.given)
    S = sp.bmat([[sp.eye(ma.n, format="csr")[:, free], None], [m.T[:, free], sp.eye(mb.n, format="csr")[:, own]]], format="csr")
    K, F = sp.block_diag([ma.stiffness(), mb.stiffness()], format="csr"), np.concatenate([np.zeros(ma.n), mb.loads()[1][:, 0]])
    u = S @ spl.spsolve((S.T @ K @ S).tocsc(), S.T @ F)
    n = a.n_nodes
    one = both(a, b)
    whole = ElasticModel(one, Elastic(1000.0, 0.3))
    left = np.flatnonzero(np.abs(one.points[:, 0]) < 1e-9)
    one.node_sets["held"] = left
    whole.fix("held").traction(lambda x: np.abs(x[:, 0] - 40.0) < 1e-9, [0.5, 1.0, -2.0], case="F")

    def face(of, first):
        ids = np.arange(of.n_nodes) + first
        q = {frozenset(ids[v]) for v in of.facet_nodes(of.facet_sets["left" if first else "right"]).tolist()}
        every = one.boundary_facets()
        return np.array([f for f, v in zip(every, one.facet_nodes(every), strict=True) if frozenset(v.tolist()) in q])
    whole.tie(face(b, n), face(a, 0))
    v = whole.solve().displacement("F").ravel()
    print("IM5", np.abs(u - v).max() / np.abs(v).max())
    assert np.abs(u - v).max() < 1e-9 * np.abs(v).max()


def test_im6_a_tie_over_a_gap():
    a, b = halves(gap=0.5)
    one = both(a, b)
    m = ElasticModel(one, Elastic(1000.0, 0.3))
    ends = {"held": np.abs(one.points[:, 0]) < 1e-9, "every": np.ones(one.n_nodes, bool)}
    one.node_sets["held"] = np.flatnonzero(ends["held"])

    def at(x0):
        return lambda x: np.abs(x[:, 0] - x0) < 1e-9
    m.fix("held").traction(at(40.5), [0.5, 1.0, -2.0], case="F")
    m.tie(m.facets(at(20.5)), m.facets(at(20.0)), tol=1.0)
    s = m.solve()
    q = s.balance("F")
    print("IM6", q)
    assert q["force error"] < 1e-8 and q["moment error"] < 1e-8
    turn = np.array([[0.0, -0.3, 0.2], [0.3, 0.0, -0.1], [-0.2, 0.1, 0.0]])
    c = m.constraints(["F"])[0]
    glued = [i for i, label in enumerate(c.labels) if "tie" in str(label)]
    left = np.abs(c.C[glued] @ (one.points @ turn.T).ravel()).max()
    assert left < 1e-9 * 40.0


def test_im7_a_point():
    _, face = pair("T10")
    p = np.array([0.4, 0.7, 3.0])
    rng = np.random.default_rng(3)
    r, m = interface_map("rigid", face, p), interface_map("mean", p, face)
    assert max(r.check().values()) < 1e-12 and max(m.check().values()) < 1e-12
    f = np.zeros(r.T.shape[0])
    f[r.given] = rng.standard_normal(len(r.given))
    F, M = resultant((face.group,), f, p)
    assert np.abs(r.force(f) - np.concatenate([F, M])).max() < 1e-12 * np.abs(f).sum()
    q = rng.standard_normal(6)
    back = m.force(q)
    F, M = resultant((face.group,), back, p)
    assert np.abs(np.concatenate([F, M]) - q).max() < 1e-12 * 10
    assert np.abs(m.motion(r.motion(q)) - q).max() < 1e-12 * 10


def test_im8_what_it_refuses():
    to, source = pair("T4")
    other = pair("H8")[1]
    with pytest.raises(ValueError, match="do not go together"):
        interface_map("mortar", to, other)
    with pytest.raises(ValueError, match="farther than"):
        interface_map("nearest", [[0.5, 0.5, 9.0]], source, tol=0.1)
    with pytest.raises(ValueError, match="mortar | nearest"):
        interface_map("glue", to, source)
    line = MeshFace(source.mesh, source.facets[:0])
    with pytest.raises(ValueError, match="does not know how it turns"):
        interface_map("mean", [0.0, 0.0, 0.0], line)
