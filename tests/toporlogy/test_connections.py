"""BJ — bolts, pins, springs (preregistration: docs/foundations/prereg/FD_T04_connections.md)."""
import math
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml

from _calculix import CCX, deck, tables
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import _index, _reserve, run_analysis
from toporlogy.fem.mesh.crack_front import open_crack
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError, cut_open, interface_facets
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.stability import buckling
from toporlogy.fem.modal_analysis import modal_analysis, structural_model

E = 200000.0
FILE = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "bolted_joint.yaml"


def merged(parts, tags, groups):
    """Rectangles as one mesh; nodes at one place are one node within a group."""
    X = np.vstack([p.points for p in parts])
    first = np.cumsum([0, *(p.n_nodes for p in parts)])
    C = np.vstack([p.cells + a for p, a in zip(parts, first, strict=False)])
    T = np.concatenate([np.full(p.n_cells, t) for p, t in zip(parts, tags, strict=True)])
    g = np.concatenate([np.full(p.n_nodes, 1000.0 * k) for p, k in zip(parts, groups, strict=True)])
    _, keep, back = np.unique(np.round(np.column_stack([X, g]), 6), axis=0, return_index=True, return_inverse=True)
    return Mesh(X[keep], back.ravel()[C], parts[0].element, T)


def joint(contact=True, F0=1000.0, stiff=1e7):
    """A body of revolution: shank r < 4 between two plates, sleeve 6 < r < 10 around it, length 20; ν = 0 and stiff
    plates 1 mm thick, on which the pull acts evenly."""
    def part(r0, r1, z0, z1, nr, nz):
        m = rectangle(nr, nz, r1 - r0, z1 - z0, "Q9")
        return replace(m, points=m.points + [r0, z0])
    rs = ((0.0, 4.0, 4), (4.0, 6.0, 2), (6.0, 10.0, 4))
    parts, tags, groups = [], [], []
    for r0, r1, n in rs:
        for z0, z1, t in ((-1.0, 0.0, 2), (20.0, 21.0, 3)):
            parts.append(part(r0, r1, z0, z1, n, 2))
            tags.append(2)
            groups.append(1 if z0 < 0.0 or not contact else 1)
    parts += [part(0.0, 4.0, 0.0, 10.0, 4, 4), part(0.0, 4.0, 10.0, 20.0, 4, 4), part(6.0, 10.0, 0.0, 20.0, 4, 8)]
    tags += [0, 1, 3]
    groups += [1, 1, 2 if contact else 1]
    m = merged(parts, tags, groups)
    m = replace(m, regions={"low": 0, "high": 1, "plate": 2, "sleeve": 3})
    m = open_crack(m, interface_facets(m, "low", "high"), "bolt", below=True)
    soft, hard = Elastic(E, 0.0, rho=7.85e-9), Elastic(stiff * E, 0.0, rho=7.85e-9)
    M = ElasticModel(m, {"low": soft, "high": soft, "plate": hard, "sleeve": soft}, plane="axisymmetric")
    f = m.boundary_facets()
    c = m.points[m.facet_nodes(f)].mean(axis=1)
    of = m.cell_tags[f[:, 0]]

    def pick(z, tag):
        return f[(np.abs(c[:, 1] - z) < 1e-9) & (of == tag) & (c[:, 0] > 5.9)]
    if contact:
        M.contact(pick(20.0, 3), pick(20.0, 2), name="top").contact(pick(0.0, 3), pick(0.0, 2), name="bottom")
    M.fix(lambda x: np.abs(x[:, 1] + 1.0) < 1e-9, "y")
    M.pretension("bolt", force=F0, case="tighten")
    M.traction(lambda x: np.abs(x[:, 1] - 21.0) < 1e-9, [0.0, 1.0 / (math.pi * 100.0)], case="pull")
    return M


def test_bj1_a_joint_that_opens():
    F0 = 1000.0
    s = joint(F0=F0).solve()
    kb, kc = 16.0, 100.0 - 36.0
    phi = kb / (kb + kc)
    loads = [0.3 * F0, 0.8 * F0, 1.2 * F0, 1.3 * F0, 2.0 * F0]
    s = s.combined({f"P{i}": {"tighten": 1.0, "pull": p} for i, p in enumerate(loads)})
    for i, p in enumerate(loads):
        want = F0 + phi * p if p < F0 / (1.0 - phi) else p
        got = s.bolt("bolt", f"P{i}")
        press = s.touch[f"P{i}"]["top"].press.sum()
        print("BJ1", p, got["tension"] / want - 1.0, press / max(want - p, 1.0), got["shear"], got["bending"])
        assert got["tension"] == pytest.approx(want, rel=1e-6)
        assert press == pytest.approx(want - p, abs=1e-6 * F0)
        assert s.remote("bolt", f"P{i}")[1] == pytest.approx(want, rel=1e-6)


def test_bj2_without_contact():
    """The closed form is that of rigid plates. Plates a hundred thousand and a million times as stiff as the shank leave 2.4e-4 and 2.4e-5 to their own strain,
    one tenth for ten times the stiffness; led on to rigid plates, what is left is the square of the first. (1e-8 had been registered with plates
    1e7 times as stiff, where the rounding of the equations is 5e-8 and the strain of the plates 2e-6.)"""
    phi, off = 16.0 / 80.0, []
    for stiff in (1e5, 1e6):
        s = joint(contact=False, stiff=stiff).solve()
        off.append(s.bolt("bolt", "pull")["tension"] / phi - 1.0)
        print("BJ2", stiff, s.bolt("bolt", "tighten")["tension"] / 1000.0 - 1.0, off[-1], s.remote("bolt", "pull"))
        assert s.bolt("bolt", "tighten")["tension"] == pytest.approx(1000.0, rel=1e-8)
        assert abs(s.remote("bolt", "pull")[0]) < 1e-12
    assert off[0] / off[1] == pytest.approx(10.0, rel=0.01) and off[1] < 1e-4
    assert abs(10.0 * off[1] - off[0]) / 9.0 < 3.0 * off[0] ** 2


def rod(cut=True):
    m = box(2, 2, 8, 4.0, 4.0, 40.0, "H8")
    tag = (m.cell_centroids()[:, 2] > 20.0).astype(int)
    m = replace(m, cell_tags=tag, regions={"low": 0, "high": 1})
    return cut_open(m, interface_facets(m, "low", "high"), "bolt") if cut else m


def test_bj3_a_length_that_stays():
    steel = Elastic(E, 0.3, rho=7.85e-9)

    def held(mesh):
        return ElasticModel(mesh, steel).fix("back").fix("front")
    a = held(rod()).pretension("bolt", force=500.0, case="t").gravity([0.0, 0.0, -1e7], case="g")
    s = a.solve()
    shortening = s.remote("bolt", "t")[0]
    b = held(rod()).pretension("bolt", shortening=shortening, case="t").gravity([0.0, 0.0, -1e7], case="g").solve()
    solid = held(rod(False)).gravity([0.0, 0.0, -1e7], case="g").solve()
    d = [np.abs(s.displacement(k) - b.displacement(k)).max() / np.abs(b.displacement(k)).max() for k in ("t", "g")]
    top = np.abs(np.abs(s.displacement("g")).max() / np.abs(solid.displacement("g")).max() - 1.0)
    fa, fb = (modal_analysis(structural_model(held(m).pretension("bolt", force=1.0) if i == 0 else held(m)), 5).frequency[:5]
              for i, m in enumerate((rod(), rod(False))))
    print("BJ3", d, top, fa / fb - 1.0, s.remote("bolt", "t"))
    assert max(d) < 1e-9 and top < 1e-9
    assert np.abs(fa / fb - 1.0).max() < 1e-6
    assert s.remote("bolt", "t")[1] == pytest.approx(500.0, rel=1e-9)


def test_bj4_balance_in_space():
    """Two plates and a square bolt in space, pulled apart and aside."""
    def at(m, dx):
        return replace(m, points=m.points + dx)
    shank = [at(box(2, 2, 2, 6.0, 6.0, 8.0, "H8"), [7.0, 7.0, 0.0]), at(box(2, 2, 2, 6.0, 6.0, 8.0, "H8"), [7.0, 7.0, 8.0])]
    heads = [at(box(4, 4, 2, 12.0, 12.0, 4.0, "H8"), [4.0, 4.0, z]) for z in (-4.0, 16.0)]
    solid = []
    for z in (0.0, 8.0):
        p = at(box(10, 10, 2, 20.0, 20.0, 8.0, "H8"), [0.0, 0.0, z])
        c = p.cell_centroids()
        hole = (np.abs(c[:, 0] - 10.0) < 4.0) & (np.abs(c[:, 1] - 10.0) < 4.0)
        used = np.unique(p.cells[~hole])
        new = np.full(p.n_nodes, -1)
        new[used] = np.arange(len(used))
        solid.append(Mesh(p.points[used], new[p.cells[~hole]], "H8"))
    # a thread of 3 mm cells fits the 3 mm cells of the heads
    mesh = merged([*shank, *heads, *solid], [0, 1, 0, 1, 2, 3], [1, 1, 1, 1, 2, 3])
    mesh = replace(mesh, regions={"low": 0, "high": 1, "under": 2, "over": 3})
    mesh = cut_open(mesh, interface_facets(mesh, "low", "high"), "bolt")
    m = ElasticModel(mesh, Elastic(E, 0.3))
    f = mesh.boundary_facets()
    c, of = mesh.points[mesh.facet_nodes(f)].mean(axis=1), mesh.cell_tags[f[:, 0]]

    def pick(z, tag):
        return f[(np.abs(c[:, 2] - z) < 1e-9) & (of == tag)]
    m.contact(pick(8.0, 3), pick(8.0, 2), friction=0.3, name="plates")
    m.contact(pick(16.0, 1), pick(16.0, 3), friction=0.3, name="head").contact(pick(0.0, 0), pick(0.0, 2), friction=0.3, name="nut")
    m.fix(lambda x: (np.abs(x[:, 0]) < 1e-9) & (x[:, 2] < 7.9))
    m.pretension("bolt", force=5000.0, case="tighten")
    m.traction(lambda x: (np.abs(x[:, 0] - 20.0) < 1e-9) & (x[:, 2] > 7.9), [2.0, 1.0, 6.0], case="pull")
    s = m.solve().combined({"both": {"tighten": 1.0, "pull": 1.0}})
    b = s.balance("both")
    t = s.touch["both"]
    pull = 160.0 * np.array([2.0, 1.0, 6.0])
    through = t["plates"].force + t["head"].force * -1.0                              # on the plate above: from below and the head
    print("BJ4", b["force error"], b["moment error"], s.bolt("bolt", "both"), {k: v.told()["friction used"] for k, v in t.items()}, through + pull)
    assert b["force error"] < 1e-8 and b["moment error"] < 1e-8
    np.testing.assert_allclose(through, -pull, atol=1e-5 * np.abs(pull).max())
    assert s.bolt("bolt", "both")["tension"] > 5000.0 and s.bolt("bolt", "both")["bending"] > 0.0
    assert s.bolt("bolt", "tighten")["tension"] == pytest.approx(5000.0, rel=1e-9)


def two_bars():
    a, b = rectangle(20, 2, 100.0, 10.0, "Q9"), rectangle(20, 2, 100.0, 10.0, "Q9")
    b = replace(b, points=b.points + [100.0, 0.0])
    mesh = Mesh(np.vstack([a.points, b.points]), np.vstack([a.cells, b.cells + a.n_nodes]), "Q9")
    m = ElasticModel(mesh, Elastic(E, 0.3)).fix(lambda x: np.abs(x[:, 0]) < 1e-9)
    f = mesh.boundary_facets()
    c = mesh.points[mesh.facet_nodes(f)].mean(axis=1)
    on = np.abs(c[:, 0] - 100.0) < 1e-9
    m.remote("A", f[on & (f[:, 0] < a.n_cells)], [100.0, 5.0]).remote("B", f[on & (f[:, 0] >= a.n_cells)], [100.0, 5.0])
    return m, mesh


def test_bj5_a_pin_and_a_rigid_joint():
    m, mesh = two_bars()
    m.joint("A", "B", "rz").remote("C", lambda x: np.abs(x[:, 0] - 200.0) < 1e-9, [200.0, 5.0]).fix_remote("C", ["uy"])
    m.load_remote("B", force=[0.0, -100.0], case="F")
    s = m.solve()
    end = s.reaction("fix C", "F", about=[100.0, 5.0])
    print("BJ5 pin", s.remote("A", "F"), s.remote("B", "F"), end)
    # a bar on a pin and a roller carries nothing: the load on the pin goes through the held bar alone
    assert abs(end[0][1]) < 1e-9 * 100.0
    np.testing.assert_allclose(s.remote("A", "F")[:2], s.remote("B", "F")[:2], rtol=1e-9)
    assert abs(s.remote("A", "F")[2] - s.remote("B", "F")[2]) > 1e-4
    r, _ = two_bars()
    r.joint("A", "B").traction(lambda x: np.abs(x[:, 0] - 200.0) < 1e-9, [0.0, -1.0], case="F")
    one = ElasticModel(rectangle(40, 2, 200.0, 10.0, "Q9"), Elastic(E, 0.3)).fix("left").traction("right", [0.0, -1.0], case="F").solve()
    tip = r.solve().displacement("F")[:, 1].min()
    print("BJ5 rigid", tip / one.displacement("F")[:, 1].min() - 1.0)
    assert tip == pytest.approx(one.displacement("F")[:, 1].min(), rel=1e-3)
    with pytest.raises(ModelError, match="all motions free"):
        r.joint("A", "B", ["ux", "uy", "rz"])


def test_bj6_springs_in_series():
    a, b = box(1, 1, 1, 1.0, 1.0, 1.0, "H8"), box(1, 1, 1, 1.0, 1.0, 1.0, "H8")
    mesh = Mesh(np.vstack([a.points, b.points + [3.0, 0.0, 0.0]]), np.vstack([a.cells, b.cells + 8]), "H8")
    m = ElasticModel(mesh, Elastic(1000.0, 0.0))
    m.remote("A", lambda x: np.abs(x[:, 0] - 1.0) < 1e-9).remote("B", lambda x: np.abs(x[:, 0] - 3.0) < 1e-9)
    k1, k2, F = 100.0, 40.0, 7.0
    m.spring_remote("A", {"ux": k1}).fix_remote("A", ["uy", "uz", "rx", "ry", "rz"])
    m.spring_between("A", "B", {"ux": k2, "uy": 1e3, "uz": 1e3, "rx": 1e3, "ry": 1e3, "rz": 1e3})
    m.load_remote("B", force=[F, 0.0, 0.0], case="F")
    s = m.solve()
    print("BJ6", s.remote("A", "F")[0], s.remote("B", "F")[0])
    assert s.remote("A", "F")[0] == pytest.approx(F / k1, rel=1e-9)
    assert s.remote("B", "F")[0] == pytest.approx(F * (1.0 / k1 + 1.0 / k2), rel=1e-9)
    b = s.balance("F")
    assert b["force error"] < 1e-9 and b["moment error"] < 1e-9
    with pytest.raises(ModelError, match="two different points"):
        m.spring_between("A", "A", {"ux": 1.0})


def test_bj7_the_reserve_of_a_bolt():
    for N, V in ((0.3, 0.0), (0.0, 0.4), (0.3, 0.2), (0.9, 0.9), (0.05, 0.7)):
        r = _reserve(N, V)
        assert _index(r * N, r * V) == pytest.approx(1.0, rel=1e-9)
    assert _reserve(0.25, 0.0) == pytest.approx(4.0, rel=1e-9)
    assert _reserve(0.0, 0.0) == math.inf


def test_bj8_from_a_file(tmp_path):
    o = run_analysis(read_analysis(FILE))
    r = o.summary
    t = r["results"][0]["cases"]
    print("BJ8", {k: v["value"][0] for k, v in t.items()}, [(v["what"], v["verdict"], v["reserve"]) for v in r["limits"]])
    assert t["tighten"]["value"][0] == pytest.approx(36000.0 / (0.2 * 10.0), rel=1e-9)
    assert [v["verdict"] for v in r["limits"]] == ["PASS", "PASS"]
    assert "torque_makes_the_force" in {q["name"] for q in r["assumptions"]}
    text = FILE.read_text(encoding="utf-8")
    p = tmp_path / "a.yaml"
    p.write_text(text.replace("tension: 46 kN", "tension: 15 kN").replace("closed: 0.05", "closed: 0.5"))
    assert [v["verdict"] for v in run_analysis(read_analysis(p)).summary["limits"]] == ["FAIL", "FAIL"]
    for old, new, says in ((", nut_factor: 0.2", "", "needs diameter and nut_factor"), ("torque: 36 N*m", "force: 5 kN, torque: 36 N*m", "needs one of force"),
                           ("cut: bolt.middle", "cut: bolt.middl", "no line or face"), ("bolt: screw, tension", "bolt: scew, tension", 'no bolt "scew"')):
        assert old in text
        p.write_text(text.replace(old, new))
        with pytest.raises((ConfigError, ValueError), match=says):
            read_analysis(p).mesher()


def test_bj9_a_bolt_that_yields_loses_its_preload():
    """Added after the first run: a rod tightened between two walls, pulled by one of them beyond its yield stress and let
    back. It keeps its length, not its force."""
    L, A, Et, sy, H = 40.0, 16.0, 200000.0, 400.0, 5000.0
    m = ElasticModel(rod(), Elastic(Et, 0.3)).fix("back", "z").fix(lambda x: np.abs(x).max(axis=1) < 1e-9).fix(
        lambda x: np.linalg.norm(x - [4.0, 0.0, 0.0], axis=1) < 1e-9, "y")
    m.fix("front", "z", value=0.06, case="pull").pretension("bolt", force=0.75 * sy * A, case="tighten")
    law = PhysicalJ2(Et / (3 * (1 - 0.6)), Et / 2.6, sy, hardening=H)
    h = PartHistory(m, law)
    ways = {"tighten": Course([0, 1], [0, 1]), "pull": Course([0, 1, 2, 3], [0, 0, 1, 0])}
    report = {"tight": 1.0, "pulled": 2.0, "after": 3.0}
    s = h.run(ways, 0.25, report)
    e0, d = 0.75 * sy / Et, 0.06 / L
    ep = (Et * (e0 + d) - sy) / (Et + H)
    want = [0.75 * sy, Et * (e0 + d - ep), Et * (e0 - ep)]
    got = [s.bolt("bolt", k)["tension"] / A for k in report]
    print("BJ9", got, want, s.remote("bolt", "after"), s.multiplier_residual)
    np.testing.assert_allclose(got, want, rtol=1e-8)
    assert s.remote("bolt", "after")[0] == pytest.approx(s.remote("bolt", "tight")[0], rel=1e-9)
    # the same history in two parts, with its state in a file between them
    one = PartHistory(m, law)
    one.run(ways, 0.25, {"tight": 1.0, "on": 1.5})
    two = PartHistory(m, law).restore(one.checkpoint()).run(ways, 0.25, {"pulled": 2.0, "after": 3.0})
    np.testing.assert_allclose(two.U[:, -1], s.U[:, -1], rtol=0.0, atol=1e-12 * np.abs(s.U).max())
    # loosened, it has no force and any length
    ways["tighten"] = Course([0, 1, 3, 4], [0, 1, 1, 0])
    ways["pull"] = Course([0, 1, 2, 3, 5], [0, 0, 1, 0, 1])
    loose = PartHistory(m, law).run(ways, 0.25, {"loose": 4.0, "moved": 5.0})
    assert abs(loose.bolt("bolt", "loose")["tension"]) < 1e-6 * A * sy and abs(loose.bolt("bolt", "moved")["tension"]) < 1e-6 * A * sy
    assert loose.remote("bolt", "moved")[0] == pytest.approx(loose.remote("bolt", "loose")[0] - 0.03, rel=1e-6)   # the wall is half way at t = 4


def test_bj10_what_has_no_contact():
    """Added after the first run: ways past the solver of the contact that would leave it out."""
    m = joint()
    with pytest.raises(ModelError, match="faces that touch"):
        m.modes(2)
    with pytest.raises(ValueError, match="faces that touch"):
        structural_model(m)
    with pytest.raises(ModelError, match="faces that touch"):
        PartHistory(m)
    with pytest.raises(ModelError, match="faces that touch"):
        buckling(m.solve(), "pull")


@pytest.mark.skipif(CCX is None, reason="ccx (CalculiX) is not installed")
def test_bj11_calculix(tmp_path):
    """Added after the first run, limit written before this comparison: the pre-tension section of the other program, tightened
    in one step and frozen in the next, where the rod is pulled at its side. H8: through tetrahedra the section of version
    2.21 passed on 166 (C3D4) and 147 (C3D10) of the 500 N in this mesh."""
    F = 500.0

    def cube(cut):
        m = box(2, 2, 4, 4.0, 4.0, 20.0, "H8")
        m = replace(m, cell_tags=(m.cell_centroids()[:, 2] > 10.0).astype(int), regions={"low": 0, "high": 1})
        f = interface_facets(m, "low", "high")
        return (cut_open(m, f, "bolt") if cut else m), f
    mesh, _ = cube(True)
    s = ElasticModel(mesh, Elastic(E, 0.3)).fix("back").fix("front").pretension("bolt", force=F, case="t").traction(
        "right", [30.0, 0.0, 20.0], case="pull").solve().combined({"both": {"t": 1.0, "pull": 1.0}})
    whole, f = cube(False)
    m = ElasticModel(whole, Elastic(E, 0.3)).traction("right", [30.0, 0.0, 20.0], case="pull")
    f = f[whole.cell_tags[f[:, 0]] == 0]
    n, load = whole.n_nodes, m.loads()[1][:, 0]
    ends = "\n".join(str(i + 1) for i in np.flatnonzero((whole.points[:, 2] < 1e-9) | (whole.points[:, 2] > 20.0 - 1e-9)))
    text = (f"*NODE, NSET=PULL\n{n + 1},0.,0.,0.\n*MATERIAL, NAME=M\n*ELASTIC\n{E},0.3\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n"
            f"*NSET, NSET=ENDS\n{ends}\n*BOUNDARY\nENDS,1,3\n*PRE-TENSION SECTION, SURFACE=CUTS, NODE={n + 1}\n0.,0.,1.\n")
    step = (f"*STEP\n*STATIC\n*CLOAD\n{n + 1},1,{F}\n*NODE PRINT, NSET=NALL\nU\n*END STEP\n*STEP\n*STATIC\n*BOUNDARY, FIXED\n{n + 1},1,1\n"
            "*CLOAD\n" + "\n".join(f"{i // 3 + 1},{i % 3 + 1},{load[i]:.12g}" for i in np.flatnonzero(load)) + "\n*NODE PRINT, NSET=NALL\nU\n*END STEP")
    p = deck(tmp_path, Mesh(whole.points, whole.cells, "H8", whole.cell_tags, {"CUTS": f}, {}, {}), step, text)
    subprocess.run([CCX, "-i", p.stem], cwd=p.parent, capture_output=True, timeout=600, check=True)
    steps = p.with_suffix(".dat").read_text().split("S T E P")[1:]
    got = [next(v for k, v in tables(q).items() if "displacements" in k)[:n, 1:4] for q in steps]
    side = np.abs(mesh.points[:, 2] - 10.0) > 1e-6                                   # the cut has its nodes twice in ours
    order = [int(np.argmin(np.abs(whole.points - x).sum(axis=1))) for x in mesh.points[side]]
    for k, v in zip(("t", "both"), got, strict=True):
        u = s.displacement(k)[side]
        print("BJ11", k, np.abs(u - v[order]).max() / np.abs(v).max(), np.abs(v).max())
        assert np.abs(u - v[order]).max() < 1e-4 * np.abs(v).max()


def test_bj12_a_pull_that_is_let_go_again():
    """Found by demonstrator E (docs/foundations/prereg/FD_V08_demonstrators.md): with friction, a state whose loads have come back to
    nothing under a tight bolt was refused, since only the loads said what counts as small."""
    raw = yaml.safe_load(FILE.read_text(encoding="utf-8"))
    for c in raw["connections"]:
        if c["type"] == "contact":
            c["friction"] = 0.15
    pull = raw["loads"]["pull"][0]
    raw["loads"]["let go"] = [{**pull, "force": [0, "-9 kN"]}]
    raw["combinations"] = {"far": {"tighten": 1, "pull": 3}, "back": {"tighten": 1, "pull": 3, "let go": 3}}
    raw["limits"], raw["mesh"]["size"] = [], 2.0
    s = run_analysis(read_analysis(raw), lambda q: None).solution
    b = s.balance("back")
    print("BJ12", s.info["without a state"], s.bolt("screw", "far")["tension"], s.bolt("screw", "back")["tension"], b["force error"], b["moment error"])
    assert not s.info["without a state"] and s.bolt("screw", "far")["tension"] == pytest.approx(27000.0, rel=1e-9)
    assert 0.9 * 18000.0 < s.bolt("screw", "back")["tension"] < 18000.0
    assert b["force error"] < 1e-8 and b["moment error"] < 1e-8
