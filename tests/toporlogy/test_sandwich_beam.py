"""SB — sandwich beams in bending (preregistration: docs/foundations/prereg/FD_L04_sandwich_beam.md). Invented materials."""
import math
from dataclasses import replace

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.sandwich import CoreData, SandwichSection
from toporlogy.core.sandwich_beam import WAYS, Bending, CoreCurve, SandwichBeam, failure_map
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.mesh.homogenization import homogenize_mesh_elasticity
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel

EF, NU = 70000.0, 0.3
B = 30.0


def section(Ec, tf=1.0, tc=20.0, core=None):
    face = ElasticTensor.isotropic(EF, NU)
    return SandwichSection(Laminate((Ply(face, 0, tf), Ply(core or ElasticTensor.isotropic(Ec, NU), 0, tc), Ply(face, 0, tf))), 1)


def solid(Ec, test, tf=1.0, tc=20.0, h=2.0, up=10, holes=None):
    """Half of the beam between its middle and its end in plane stress; the pads press with even pressures that balance."""
    pad = test.pad
    lx = test.span / 2 + pad
    nx = round(lx / h)
    ys = np.concatenate([[0.0, tf / 2], tf + tc * np.arange(up + 1) / up, [tf + tc + tf / 2, 2 * tf + tc]])
    mesh = rectangle(nx, len(ys) - 1, lx, 1.0, "Q9")
    y = mesh.points[:, 1] * (len(ys) - 1)
    mesh = replace(mesh, points=np.column_stack([mesh.points[:, 0], np.interp(y, np.arange(len(ys)), ys)]))
    c = mesh.cell_centroids()
    core = (c[:, 1] > tf) & (c[:, 1] < tf + tc)
    if holes is not None:
        keep = ~(core & holes(c[:, 0], c[:, 1] - tf))
        mesh = Mesh(mesh.points, mesh.cells[keep], "Q9")
        core = core[keep]
    mesh = replace(mesh, cell_tags=core.astype(int), regions={"faces": 0, "core": 1})
    m = ElasticModel(mesh, {"faces": Elastic(EF, NU), "core": Elastic(Ec, NU)}, plane="stress", thickness=B)
    H, L, a = 2 * tf + tc, test.span, test.inner
    m.fix(lambda x: np.abs(x[:, 0]) < 1e-9, "x")
    m.fix(lambda x: (np.abs(x[:, 0] - L / 2) < 1e-6) & (np.abs(x[:, 1] - H) < 1e-9), "y")

    def on(y0, x0):
        return lambda x: (np.abs(x[:, 1] - y0) < 1e-9) & (np.abs(x[:, 0] - x0) < pad / 2 + 1e-6)
    share = 1.0 if a > 0.0 else 2.0                                             # of one roller only half a pad is drawn
    m.pressure(on(H, a / 2), 0.5 * share / (pad * B), case="P").pressure(on(0.0, L / 2), 0.5 / (pad * B), case="P")
    return m, H


def sag(m, u, H, L):
    X = m.mesh.points

    def at(x, y):
        return int(np.argmin(np.hypot(X[:, 0] - x, X[:, 1] - y)))
    return float(u[at(L / 2, H), 1] - u[at(0.0, 0.0), 1])                        # both on the side where nothing presses


@pytest.mark.parametrize("Ec", [100.0, 1000.0])
@pytest.mark.parametrize(("span", "inner"), [(200.0, 0.0), (400.0, 0.0), (400.0, 160.0)])
def test_sb1_stiffness(Ec, span, inner):
    test = Bending(span, inner, 20.0)
    m, H = solid(Ec, test)
    s = m.solve()
    k = 1.0 / sag(m, s.displacement("P"), H, span)
    beam = SandwichBeam(section(Ec), B)
    share = beam.shear_part(test) * beam.stiffness(test)
    print("SB1", Ec, span, inner, beam.stiffness(test) / k - 1.0, "by shear", share)
    assert beam.stiffness(test) == pytest.approx(k, rel=0.05)
    # SB2: half way between the load and the support
    x, q = 0.5 * (inner / 2 + span / 2), s.full_stress("P")
    c, dV = m.mesh.cell_centroids(), m.problem.geom.dV
    near = np.abs(c[:, 0] - x) < 1.01

    def mean(which, k):
        pick = near & which
        return float((q[pick][..., k] * dV[pick]).sum() / dV[pick].sum())
    tau = mean((c[:, 1] > 1.0) & (c[:, 1] < 21.0), 3 if q.shape[2] == 4 else 2)
    low, top = mean(c[:, 1] < 1.0, 0), mean(c[:, 1] > 21.0, 0)
    M = -0.5 * (span / 2 - x) / B                                                              # the lower face is pulled
    N = beam.section.face_resultants(beam._stiff()[2] * M)[:, 0] / 1.0
    print("SB2", tau * 2 * B * beam.distance, low / N[0], top / N[1])
    assert abs(tau) * 2 * B * beam.distance == pytest.approx(1.0, rel=0.03)
    assert low / N[0] == pytest.approx(1.0, rel=0.03) and top / N[1] == pytest.approx(1.0, rel=0.03)


def a_core_with_holes(span, cells):
    """Stiffness of the beam with the repeated cell over that of the drawing; square cells with square holes of 0.6 of their size."""
    E, a, hole = 2000.0, 20.0 / cells, 12.0 / cells

    def open_(x, y):
        return (np.abs(np.mod(x, a) - a / 2) < hole / 2) & (np.abs(np.mod(y, a) - a / 2) < hole / 2)
    cell = rectangle(20, 20, a, a, "Q9")
    c = cell.cell_centroids()
    r = homogenize_mesh_elasticity(cell, E * D_plane_stress(NU), [[a, 0], [0, a]], np.where(open_(c[:, 0], c[:, 1]), 1e-9, 1.0))
    S = np.linalg.inv(r.C)
    Ex, G, nu = 1.0 / S[0, 0], 1.0 / S[2, 2], -S[0, 1] / S[0, 0]
    core, test = ElasticTensor.orthotropic(Ex, Ex, 1.0 / S[1, 1], G, G, G, 0.0, nu, 0.0), Bending(span, 0.0, 20.0)
    m, H = solid(E, test, h=a / 10, up=10 * cells, holes=open_)
    k = 1.0 / sag(m, m.solve().displacement("P"), H, span)
    beam = SandwichBeam(section(E, core=core), B)
    print("SB3", span, cells, Ex / E, G / E, nu, beam.stiffness(test) / k - 1.0)
    return beam.stiffness(test) / k


@pytest.mark.parametrize("cells", [4, 8])
def test_sb3_a_core_with_holes(cells):
    """Eight over the height: after the first run."""
    assert a_core_with_holes(400.0, cells) == pytest.approx(1.0, rel=0.05)


def test_sb3b_few_cells_in_a_short_beam_are_stiffer_than_the_repeated_one():
    """The faces hold the rows of cells next to them, which one repeated cell knows nothing of. In a beam of half the length, where the shear of the core
    counts more, the drawing is 8.5 % stiffer with four cells over the height and 5.5 % with eight (5 % were registered)."""
    four, eight = (1.0 - a_core_with_holes(200.0, n) for n in (4, 8))
    assert 0.06 <= four <= 0.11 and 0.03 <= eight <= 0.8 * four


def test_sb4_a_core_that_yields():
    Ec, sy, hard = 100.0, 1.0, 20.0
    G, ty = Ec / 2 / (1 + NU), sy / math.sqrt(3.0)
    Gt = G * (hard / 3) / (G + hard / 3)
    shear = CoreCurve((ty / G, ty / G + 0.5), (ty, ty + 0.5 * Gt), "J2 in pure shear")
    test = Bending(400.0, 160.0, 20.0)
    beam = SandwichBeam(section(Ec), B, shear=shear)
    first = 2.0 * B * beam.distance * ty
    raw = {"name": "beam", "units": {"length": "mm", "force": "N"}, "plane": "stress", "thickness": B,
           "parts": {k: {"type": "drawing", "outline": {"type": "polygon", "points": p, "names": q}} for k, p, q in (
               ("bottom", [[0, 0], [190, 0], [210, 0], [220, 0], [220, 1], [0, 1]], ["", "", "", "", "bottom_top", "mid"]),
               ("core", [[0, 1], [220, 1], [220, 21], [0, 21]], ["core_low", "", "core_top", "mid"]),
               ("top", [[0, 21], [220, 21], [220, 22], [200, 22], [90, 22], [70, 22], [0, 22]], ["top_low", "", "", "", "", "", "mid"]))},
           "mesh": {"size": 4}, "materials": {"bottom": {"E": EF, "nu": NU}, "top": {"E": EF, "nu": NU},
                                              "core": {"E": Ec, "nu": NU, "yield": sy, "law": {"type": "j2", "hardening": hard}}},
           "connections": [{"type": "tie", "from": "bottom.bottom_top", "to": "core.core_low"}, {"type": "tie", "from": "top.top_low", "to": "core.core_top"}],
           "supports": [{"type": "roller", "where": f"{k}.mid"} for k in ("bottom", "core", "top")] + [
               {"type": "fixed", "where": {"x": 200, "y": 22}, "components": "y"}],
           "loads": {"P": [{"type": "pressure", "where": {"y": 22, "x": [70, 90]}, "value": 0.5 / (20 * B)},
                           {"type": "pressure", "where": {"y": 0, "x": [190, 210]}, "value": 0.5 / (20 * B)}]},
           "history": {"loads": {"P": {"table": [[0, 0], [1, 1.25 * first]]}}, "step": 0.05,
                       "report": {f"t{i}": 0.1 * i for i in range(1, 11)}},
           "results": [{"displacement": "y", "at": [0, 0], "name": "sag"}]}
    o = run_analysis(read_analysis(raw, "."))
    m, names = o.model, [f"t{i}" for i in range(1, 11)]
    got = np.array([sag(m, o.solution.displacement(n), 22.0, 400.0) for n in names])
    P = 0.125 * first * np.arange(1, 11)
    want = beam.curve(test, P)
    print("SB4", first, np.round(want / got - 1.0, 4), got[-1] / (P[-1] / beam.stiffness(test)))
    assert np.abs(want / got - 1.0).max() < 0.05
    assert got[-1] > 1.3 * P[-1] / beam.stiffness(test)                                              # it did yield


def test_sb5_the_measured_curve():
    c = CoreCurve((0.02, 0.05, 0.6, 0.7), (1.5, 1.2, 1.4, 5.0), "foam, along the rise")
    assert c.strength == 1.5 and c.strain[0] == 0.0
    assert c.strain_at(0.75) == pytest.approx(0.01, rel=1e-12) and c.strain_at(1.5) == pytest.approx(0.02, rel=1e-12)
    assert math.isnan(c.strain_at(1.6)) and math.isnan(c.stress_at(0.8))
    want = 0.5 * 0.02 * 1.5 + 0.5 * 0.03 * 2.7 + 0.5 * 0.55 * 2.6 + 0.5 * 0.05 * (1.4 + 3.2)
    assert c.energy(0.65) == pytest.approx(want, rel=1e-12)
    with pytest.raises(ValueError, match="ends at the strain"):
        c.energy(0.71)
    for e, s in (((0.1,), (1.0,)), ((0.1, 0.05), (1.0, 1.0)), ((0.1, 0.2), (0.0, 1.0))):
        with pytest.raises(ValueError):
            CoreCurve(e, s)
    assert CoreCurve((0.1, 0.2), (1.0, 2.0)).strength == 2.0


def test_sb6_ways_of_failing():
    Ec, tf, tc = 100.0, 0.5, 40.0
    s, test = section(Ec, tf, tc), Bending(500.0, 0.0, (25.0, 30.0))
    crush = CoreCurve((0.02, 0.5), (1.5, 1.5))
    beam = SandwichBeam(s, B, CoreData(1.2, 0.9, 6.0), crush, faces=(300.0, 250.0), knockdown=0.5)
    P = {w.name: w.load for w in beam.modes(test)}
    D = beam._stiff()[0]
    face = EF * (0.5 * (tc + tf)) / D * 0.25 * (test.span - 12.5) / B                               # mean stress per load
    assert P["face tension"] == pytest.approx(300.0 / face, rel=1e-9) and P["face compression"] == pytest.approx(250.0 / face, rel=1e-9)
    G = Ec / 2 / (1 + NU)
    # a half space moved at its surface by the face, whose middle lies t/2 above: a + 2 (k t/2) b + (k t/2)^2 a, with
    # a = 4 G k (1 - nu)/(3 - 4 nu) and b = 2 G k (1 - 2 nu)/(3 - 4 nu); the least of bend k^2 + that/k^2 over k
    bend, k = EF * tf ** 3 / 12 / (1 - NU ** 2), np.linspace(0.1, 1.0, 20001)
    a, b = 4 * G * k * (1 - NU) / (3 - 4 * NU), 2 * G * k * (1 - 2 * NU) / (3 - 4 * NU)
    n = float((bend * k ** 2 + (a + k * tf * b + (0.5 * k * tf) ** 2 * a) / k ** 2).min())
    assert P["wrinkling"] == pytest.approx(0.5 * n / tf / face, rel=0.02)
    assert P["dimpling"] == pytest.approx(0.5 * 24 * bend / 36.0 / tf / face, rel=1e-9)
    assert P["core shear"] == pytest.approx(2 * B * (tc + tf) * 1.2, rel=1e-9)
    assert P["core crushing"] == pytest.approx(1.5 * B * 25.0, rel=1e-9)
    four = {w.name: w.load for w in beam.modes(replace(test, inner=100.0))}
    assert four["core crushing"] == pytest.approx(1.5 * B * 50.0, rel=1e-9)
    # the border of the map: 4 B d t s / L = 2 B d q at t = q L / (2 s)
    plain = SandwichBeam(section(Ec), B, CoreData(1.2, 0.9), faces=(300.0, 300.0))
    t = 1.2 * 500.0 / (2 * 300.0)
    m = failure_map(plain, test, [0.95 * t, 1.05 * t], [10.0, 20.0, 40.0])
    print("SB6", m.text())
    assert (m.way[0] == WAYS.index("face tension")).all() and (m.way[1] == WAYS.index("core shear")).all()
    assert m.missing == ("dimpling", "core crushing") and "not checked: dimpling, core crushing" in m.text()


def test_sb7_what_is_missing():
    test, s = Bending(300.0), section(100.0)
    bare = SandwichBeam(s, B)
    ways = {w.name: w for w in bare.modes(test)}
    assert list(ways) == list(WAYS) and [n for n, w in ways.items() if w.load is not None] == ["wrinkling"]
    card = bare.card(test, 100.0)
    assert set(card["not checked"]) == set(WAYS) - {"wrinkling"} and "crush" in card["not checked"]["core crushing"]
    assert card["deflection"] == pytest.approx(100.0 / bare.stiffness(test)) and 0.0 < card["by shear"] < 1.0
    for turned, S in ((90, 0.9), (180, 1.2), (30, None)):
        plies = list(s.laminate.plies)
        plies[1] = replace(plies[1], angle=float(turned))
        w = {w.name: w for w in SandwichBeam(SandwichSection(Laminate(tuple(plies)), 1), B, CoreData(1.2, 0.9)).modes(test)}["core shear"]
        assert w.load == (None if S is None else pytest.approx(2 * B * 21.0 * S)) and (S is not None or "30 degrees" in w.missing)
    with pytest.raises(ValueError, match="twice"):
        SandwichBeam(s, B, CoreData(1.2, 0.9), shear=CoreCurve((0.01, 0.1), (1.0, 1.1)))
    with pytest.raises(ValueError, match="measured shear curve"):
        bare.curve(test, [1.0])
    wide = SandwichBeam(s, B, wide=True)
    assert 1.05 < wide._stiff()[0] / bare._stiff()[0] < 1.0 / (1 - NU ** 2) * 1.001
