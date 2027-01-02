"""CB — parts reduced one by one (preregistration: docs/foundations/prereg/FD_D02_component_modes.md)."""
import math
from dataclasses import replace

import numpy as np
import pytest
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spl

from toporlogy.core.damping import StructuralLoss
from toporlogy.fem.component_modes import join_parts, link, reduce_part, synthesis
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.interface_map import MeshFace, interface_map
from toporlogy.fem.mesh.constraints import LinearConstraints
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.modal_analysis import StructuralModel, modal_analysis, structural_model

STEEL = Elastic(210000.0, 0.3, rho=7.85e-9)
TAU = 2.0 * math.pi


def whole(structures, links, parts=None):
    """The parts joined without any reduction; ``parts``: factors of their stiffness."""
    offset = np.cumsum([0, *(s.ndof for s in structures)])
    n = int(offset[-1])
    rows = []
    for q in links:
        A = sp.coo_matrix(q.T)
        m = A.shape[0]
        rows.append(sp.csr_matrix((np.concatenate([np.ones(m), -A.data]), (np.concatenate([np.arange(m), A.row]), np.concatenate(
            [offset[q.to] + q.rows, offset[q.source] + q.columns[A.col]]))), shape=(m, n)))
    C = sp.vstack(rows, format="csr")
    free = np.concatenate([s.free + a for s, a in zip(structures, offset, strict=False)])
    red = LinearConstraints(C, np.zeros((C.shape[0], 1))).eliminate(free, redundant="drop")

    def spread(A, s):
        E = sp.csr_matrix((np.ones(s.free.size), (s.free, np.arange(s.free.size))), shape=(s.ndof, s.free.size))
        return E @ A @ E.T
    f = [1.0] * len(structures) if parts is None else parts
    K = [red.T.T @ sp.block_diag([spread(s.K, s) * (1.0 if j == i else 0.0) for j, s in enumerate(structures)], format="csr") @ red.T
         for i in range(len(structures))]
    M = sp.block_diag([sp.csr_matrix(s.whole) for s in structures], format="csr")
    model = StructuralModel(sp.csr_matrix(sum(a * k for a, k in zip(f, K, strict=True))), sp.csr_matrix(red.T.T @ M @ red.T), M,
                            red.masters, np.vstack([s.nodes for s in structures]), 3, None, None, sp.csr_matrix(red.T),
                            join_groups(structures, offset))
    return model, K


def join_groups(structures, offset):
    from toporlogy.fem.component_modes import _groups
    return tuple(replace(g, first=g.first + int(a), owner=f"{i}") for i, (s, a) in enumerate(zip(structures, offset, strict=False))
                 for g in _groups(s))


def bar(sizes, element="H8", held=True):
    """Blocks in a row whose meshes do not fit, with the links between them."""
    x, meshes, models = 0.0, [], []
    for i, (n, length) in enumerate(sizes):
        m = box(*n, length, 30.0, 12.0, element)
        meshes.append(replace(m, points=m.points + [x, 0.0, 0.0]))
        models.append(ElasticModel(meshes[-1], STEEL))
        x += length
    if held:
        models[0].fix("left")
    links = [link(i + 1, i, interface_map("mortar", MeshFace(b, b.facet_sets["left"]), MeshFace(a, a.facet_sets["right"])))
             for i, (a, b) in enumerate(zip(meshes, meshes[1:], strict=False))]
    return [structural_model(m) for m in models], links


CASES = {"H8": ([((8, 4, 2), 100.0), ((9, 5, 3), 140.0)], "H8"), "T10": ([((3, 2, 1), 100.0), ((4, 3, 1), 140.0)], "T10"),
         "three": ([((5, 3, 2), 70.0), ((6, 4, 2), 80.0), ((5, 3, 3), 90.0)], "H8")}


@pytest.fixture(scope="module")
def built():
    out = {}
    for name, (sizes, element) in CASES.items():
        s, links = bar(sizes, element)
        w, _ = whole(s, links)
        out[name] = s, links, w, modal_analysis(w, 14)
    return out


def test_cb1_static_answers(built):
    s, links, w, _ = built["H8"]
    rng = np.random.default_rng(0)
    F = np.zeros((w.ndof, 3))
    a, b = s[0].ndof, s[1].ndof
    F[links[0].columns, 0] = rng.standard_normal(len(links[0].columns))
    F[a + links[0].rows, 1] = rng.standard_normal(len(links[0].rows))
    F[:, 2] = rng.standard_normal(a + b)
    j = synthesis(s, links, modes=0, loads={0: F[:a, 2:], 1: F[a:, 2:]})
    exact = w.on_all(spl.spsolve(sp.csc_matrix(w.K), w.on_free(F)))
    got = j.model.on_all(np.linalg.solve(j.model.K.toarray(), j.model.on_free(F)))
    print("CB1", j.model.free.size, w.free.size, np.abs(got - exact).max(axis=0) / np.abs(exact).max(axis=0))
    assert (np.abs(got - exact).max(axis=0) < 1e-9 * np.abs(exact).max(axis=0)).all()


def test_cb2_rigid_motions():
    s, links = bar(CASES["H8"][0], held=False)
    q = links[0]
    p = reduce_part(s[1], q.rows, modes=4)
    R = s[1].rigid([100.0, 0.0, 0.0])
    u = s[1].on_all(p.basis[:, :p.p] @ R[p.boundary])
    print("CB2", np.abs(u - R).max() / np.abs(R).max())
    assert np.abs(u - R).max() < 1e-9 * np.abs(R).max()
    j = synthesis(s, links, modes=8)
    r, exact = modal_analysis(j.model, 8), modal_analysis(whole(s, links)[0], 8)
    print("CB2 frequencies", r.frequency, exact.frequency[6:8])
    assert np.abs(r.frequency[:6]).max() < 1e-4 * r.frequency[6]
    np.testing.assert_allclose(r.body.A, exact.body.A, atol=1e-9 * np.abs(exact.body.A).max())
    np.testing.assert_allclose(r.body.centre, [120.0, 15.0, 6.0], rtol=1e-9)
    assert r.total[0] == pytest.approx(240.0 * 30.0 * 12.0 * STEEL.rho, rel=1e-9)
    assert np.abs(r.effective[:6].sum(axis=0) / r.total - 1.0).max() < 1e-6


@pytest.mark.parametrize("name", list(CASES))
@pytest.mark.parametrize("modes", [0, 3, 8, 20])
def test_cb3_cb10_bounds(built, name, modes):
    s, links, _, exact = built[name]
    j = synthesis(s, links, modes=modes)
    f = exact.frequency[:12]
    low, up = j.frequencies(12)
    cut = math.sqrt(j.cutoff) / TAU
    theta, lam = up ** 2, f ** 2
    below = up < cut
    print("CB3", name, modes, f"{j.model.free.size} of {exact.modes.shape[0]}, cutoff {cut:.0f}", "too high by %",
          np.round(100 * (up / f - 1.0), 5), "lower bound too low by %", np.round(100 * (1.0 - low / f), 5))
    assert (up >= f * (1.0 - 1e-8)).all()
    assert (low <= f * (1.0 + 1e-8)).all()
    assert below.any() and (low[below] > 0.0).all() and (low[~below] == 0.0).all()
    assert (((theta - lam) / lam)[below] <= (theta / (cut ** 2 - theta))[below] * (1.0 + 1e-8) + 1e-8).all()


TWICE = ("missed as registered: with all modes up to twice the band the fifth frequency is 3.2 % too high and the response "
         "with a loss factor of 0.02 is off by 13 % of its largest value; the rule of thumb is no proof (FD_D02)")


def band_of(built, **how):
    s, links, w, exact = built["H8"]
    hi = 1.02 * exact.frequency[4]
    how = {k: v * TAU * hi if k in ("up_to", "band") else v for k, v in how.items()}
    j = synthesis(s, links, **how)
    low, up = j.frequencies(5)
    end = s[0].ndof + s[1].ndof - 1
    tip = s[1].ndof - 1
    j2 = synthesis(s, links, **how, also={1: [tip]})
    F = np.zeros((w.ndof, 1))
    F[end] = 1.0
    om = TAU * np.linspace(0.02 * hi, hi, 60)
    loss = StructuralLoss(0.02)
    there, here = (FrequencyResponse(m, loss).direct(om, F, F).value[0, 0] for m in (w, j2.model))
    told = j2.change_of_response(om, F, F, [loss, loss])[0, 0]
    off = np.abs(here - there)
    part = (off > 1e-4 * np.abs(there)) & (off < 0.1 * np.abs(there))
    ratio = np.abs(told[part]) / off[part]
    print("CB4", how, j.model.free.size, up / exact.frequency[:5] - 1.0, off.max() / np.abs(there).max(), part.sum(), ratio)
    return np.abs(up / exact.frequency[:5] - 1.0).max(), off.max() / np.abs(there).max(), ratio


def test_cb4_what_the_estimate_tells(built):
    ratio = band_of(built, up_to=2.0)[2]
    assert ratio.size > 5 and ratio.min() > 0.8 and ratio.max() < 1.25


def test_cb4c_all_modes_up_to_twice_the_band_prove_nothing(built):
    """A common rule. The lowest modes that it leaves out move the interface too much: more than the registered 2 % in the frequencies or in the
    response. ``band`` and ``error`` ask for what is meant (CB4b)."""
    frequency, response, _ = band_of(built, up_to=2.0)
    print("CB4c", frequency, response)
    assert 0.02 < max(frequency, response) < 0.5


def test_cb4b_a_band_with_a_proof(built):
    """After the first run: the program looks for the modes that prove what is asked."""
    frequency, response, _ = band_of(built, band=1.0, error=2e-4)
    assert frequency < 2e-4 and response < 0.02


def test_cb5_a_free_beam_of_two_halves():
    E, rho, L, n, sec = 210e9, 7800.0, 2.0, 12, Section.rectangle(0.02, 0.03)
    parts = []
    for k in range(2):
        X = np.zeros((n + 1, 3))
        X[:, 0] = np.linspace(0.0, L / 2, n + 1) + k * L / 2
        parts.append(structural_model(Frame(X, [[i, i + 1] for i in range(n)], sec, Elastic(E, 0.3, rho=rho), shear=False)))
    q = link(1, 0, np.eye(6), rows=np.arange(6), columns=6 * n + np.arange(6))
    j = synthesis(parts, [q], modes=6)
    r = modal_analysis(j.model, 10)
    b = [sopt.brentq(lambda x: math.cos(x) * math.cosh(x) - 1.0, a, c) for a, c in ((4.0, 5.0), (7.0, 8.0))]
    exact = np.sort([x * x / (TAU * L * L) * math.sqrt(E * I / (rho * sec.A)) for x in b for I in (sec.Iy, sec.Iz)])
    print("CB5", j.model.free.size, r.frequency[6:10] / exact - 1.0)
    assert np.abs(r.frequency[6:10] / exact - 1.0).max() < 2e-3
    assert np.abs(r.frequency[:6]).max() < 1e-4 * exact[0]


def table():
    """A plate of thin cells on four legs whose feet are held."""
    E, rho = 210000.0, 7.85e-9
    plate = box(12, 12, 1, 600.0, 600.0, 8.0, "H8")
    top = ElasticModel(plate, Elastic(E, 0.3, rho=rho), thin=True)
    X = plate.points
    structures, links = [structural_model(top)], []
    for k, (x, y) in enumerate(((50.0, 50.0), (550.0, 50.0), (550.0, 550.0), (50.0, 550.0))):
        leg = Frame(np.column_stack([np.full(9, x), np.full(9, y), np.linspace(-500.0, 0.0, 9)]), [[i, i + 1] for i in range(8)],
                    Section.tube(30.0, 3.0), Elastic(E, 0.3, rho=rho)).fix(0)
        structures.append(structural_model(leg))
        under = np.flatnonzero((np.abs(X[:, 2]) < 1e-9) & (np.abs(X[:, 0] - x) < 51.0) & (np.abs(X[:, 1] - y) < 51.0))
        R = top_motions(X[under], [x, y, 0.0])
        links.append(link(0, k + 1, R, rows=(3 * under[:, None] + np.arange(3)).ravel(), columns=6 * 8 + np.arange(6)))
    return structures, links


def top_motions(X, about):
    from toporlogy.fem.body_motion import rigid_motions
    return rigid_motions(X, about)


def test_cb6_a_plate_on_four_legs():
    s, links = table()
    exact = modal_analysis(whole(s, links)[0], 10).frequency[:10]
    j = synthesis(s, links, up_to=2.0 * TAU * exact[-1])
    low, up = j.frequencies(10)
    print("CB6", j.model.free.size, sum(q.free.size for q in s), exact, up / exact - 1.0, low / exact - 1.0)
    assert np.abs(up / exact - 1.0).max() < 0.02
    assert (low <= exact * (1.0 + 1e-8)).all() and (up >= exact * (1.0 - 1e-8)).all()


def test_cb7_one_part_at_two_places():
    base, links = table()
    one = [reduce_part(base[0], np.unique(np.concatenate([q.rows for q in links])), modes=20)]
    legs = [reduce_part(q, 6 * 8 + np.arange(6), modes=5) for q in base[1:]]
    a, b = join_parts([*one, *legs], links), join_parts([*one, *[legs[0]] * 4], links)
    fa, fb = a.frequencies(10), b.frequencies(10)
    print("CB7", np.abs(np.array(fa) / np.array(fb) - 1.0).max())
    assert np.abs(np.array(fa) / np.array(fb) - 1.0).max() < 1e-9


@pytest.mark.parametrize(("how", "least", "most"), [("twice", 0.02, 0.06), ("proven", 0.0, 0.02)], ids=["twice the band", "proven"])
def test_cb8_two_dampings(built, how, least, most):
    """Loss factors of 0.005 and 0.1. With all modes up to twice the band the response is off by 3.6 % of its largest value (2 % were registered), with those
    that prove what is asked by less than 2 %."""
    s, links, w, exact = built["H8"]
    hi = 1.02 * exact.frequency[3]
    way = {"up_to": 2.0 * TAU * hi} if how == "twice" else {"band": TAU * hi, "error": 5e-5}
    j = synthesis(s, links, also={1: [s[1].ndof - 1]}, **way)
    g = [StructuralLoss(0.005), StructuralLoss(0.1)]
    F = np.zeros((w.ndof, 1))
    F[-1] = 1.0
    om = TAU * np.linspace(0.05 * hi, hi, 40)
    _, K = whole(s, links)
    there = FrequencyResponse(w, parts=list(zip(K, g, strict=True))).direct(om, F, F).value[0, 0]
    here = FrequencyResponse(j.model, parts=[(sp.csr_matrix(j.stiffness_of(i)), g[i]) for i in range(2)]).direct(om, F, F).value[0, 0]
    print("CB8", np.abs(here - there).max() / np.abs(there).max())
    assert least < np.abs(here - there).max() / np.abs(there).max() < most


def test_cb9_across_the_interface(built):
    s, links, _, _ = built["H8"]
    j = synthesis(s, links, modes=8)
    r = modal_analysis(j.model, 3)
    q = links[0]
    for k in range(3):
        z = r.modes[:, k]
        ua, ub = z[:s[0].ndof], z[s[0].ndof:]
        assert np.abs(ub[q.rows] - q.T @ ua[q.columns]).max() < 1e-9 * np.abs(z).max()
        x = np.linalg.lstsq(j.model.follow, z, rcond=None)[0]
        force = [(p.K - r.eigenvalue[k] * p.M) @ (j.select[j.first[i]:j.first[i + 1]] @ x) for i, p in enumerate(j.parts)]
        on_a, on_b = force[0][j.parts[0].at(q.columns)], force[1][j.parts[1].at(q.rows)]
        print("CB9", k, np.abs(on_a + q.T.T @ on_b).max() / np.abs(on_a).max())
        assert np.abs(on_a + q.T.T @ on_b).max() < 1e-6 * np.abs(on_a).max()


def test_cb11_what_it_refuses(built):
    s, links, _, _ = built["H8"]
    q = links[0]
    with pytest.raises(ValueError, match="modes .a number. or up_to"):
        reduce_part(s[1], q.rows)
    with pytest.raises(ValueError, match="free degrees of freedom"):
        reduce_part(s[0], [0, 0], modes=1)
    with pytest.raises(ValueError, match="still moves"):
        reduce_part(s[1], q.rows[:2], modes=1)
    with pytest.raises(ValueError, match="not one of the boundary"):
        join_parts([reduce_part(s[0], q.columns[3:], modes=1), reduce_part(s[1], q.rows, modes=1)], links)
    with pytest.raises(ValueError, match="one of modes, up_to and band"):
        synthesis(s, links, modes=3, band=1e4)
    with pytest.raises(ValueError, match="numbers"):
        link(0, 1, np.eye(3), rows=[1, 2])
