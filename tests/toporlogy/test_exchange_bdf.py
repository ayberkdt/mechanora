"""GP_G9c: bulk data of Nastran (docs/foundations/prereg/GP_G9c_nastran.md)."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from _exchange_models import FIBRES, STEEL, bricks, flat, frame, solid
from _nastran_files import decks, models, old_names, results
from toporlogy.exchange.bulk_data import KNOWN_ONLY, SILENT_CARDS, BulkDataError, bulk_cards, real_number, real_text
from toporlogy.exchange.model import (Axes, CellBlock, EngineeringModel, Equation, Held, PlyData, LoadData, Material, Rigid, SectionData,
                                      Step, differences)
from toporlogy.exchange.nastran import CARDS, read_bdf
from toporlogy.exchange.nastran_write import write_bdf
from toporlogy.exchange.solving import NotTakenIn, solve_step, structure_of
from toporlogy.fem.mesh.cells import cell_kind

TURNED = Axes.through((0.0, 0.0, 0.0), (1.0, 0.4, 0.2), (-0.3, 1.0, 0.1))
ROUND = Axes("cylindrical", [20.0, -15.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0])


# ------------------------------------------------------------------------------------------------- NB1 ways to write
def test_nb1_numbers():
    rng = np.random.default_rng(1)
    v = rng.choice([-1.0, 1.0], 4000) * 10.0 ** rng.uniform(-9, 9, 4000)
    for width, limit in ((8, 5e-4), (16, 1e-10)):
        t = [real_text(x, width) for x in v]
        assert max(map(len, t)) <= width and all("." in x for x in t)
        assert np.abs([real_number(x) / y - 1.0 for x, y in zip(t, v, strict=True)]).max() <= limit
    assert [real_text(x, 8) for x in (0.0, 1.0, -0.5, 7.0e-4, 2e5)] == ["0.", "1.", "-.5", ".0007", "2.+5"]
    for text, x in (("1.5-3", 1.5e-3), ("1.D+3", 1e3), ("-.7+2", -70.0), ("4", 4.0), ("1.E5", 1e5), ("+3.", 3.0)):
        assert real_number(text) == pytest.approx(x, rel=1e-15)
    for text in ("", "a", "1.5-", "1..2", "nan", "inf", "1e", "0x10"):
        with pytest.raises(ValueError):
            real_number(text)


CONTROL = "SOL 101\nCEND\nSPC = 7\nLOAD = 3\nBEGIN BULK\n"
SMALL = CONTROL + """GRID           1              0.      0.      0.
GRID           2             10.      0.      0.       5
GRID           3             10.     10.   1.5-3
GRID           4              0.     10.      0.
CQUAD4         8      20       1       2       3       4     30.
PCOMP         20     -1.
              30      .5      0.     YES      30     1.5     90.     YES
MAT8          30   1.4+5    1.+4      .3    5.+3    4.+3    3.+3   1.6-9
CORD2R         5              0.      0.      0.      0.      1.      1.
              1.      0.      0.
SPC1           7  123456       1       4
FORCE          3       2       5     2.5      0.      1.      0.
FORCE          3       3       0     2.5      0.      1.      0.
ENDDATA
"""


def _again(text: str, way: str) -> str:
    """The cards of a deck in another way to write."""
    head, bulk = text.split("BEGIN BULK\n")
    out = []
    for c in bulk_cards(list(enumerate(bulk.replace("ENDDATA\n", "").splitlines(), 1))):
        n = 8 if way == "commas" else 4
        rows = [c.fields[i:i + n] for i in range(0, max(len(c.fields), 1), n)]
        star = "" if way == "commas" else "*"
        for i, r in enumerate(rows):
            name = (c.name if i == 0 else "") + star
            out.append(",".join([name, *r]) if way != "large" else (f"{name:<8}" + "".join(f"{x:<16}" for x in r)).rstrip())
    return head + "BEGIN BULK\n" + "\n".join(out) + "\nENDDATA\n"


def test_nb1_the_same_deck_in_five_ways(tmp_path):
    ways = {"small": SMALL, **{w: _again(SMALL, w) for w in ("commas", "commas and star", "large")}}
    low = _again(SMALL, "commas").replace(",", "\t").split("BEGIN BULK")
    ways["small letters, tabs, remarks"] = low[0] + "BEGIN BULK" + low[1].lower().replace(
        "mat8", "$ a remark, with, commas\nmat8").replace("\n\t", "\n+\t")
    got = {}
    for name, text in ways.items():
        path = tmp_path / "deck.bdf"
        path.write_text(text)
        got[name], said = read_bdf(path)
        assert not said.of("unknown", "unsupported"), (name, said.lines())
        assert got[name].mistakes() == []
    first = got.pop("small")
    assert len(first.sections[0].layers) == 2 and first.sections[0].offset == 0.0
    assert first.node_axes == {"CORD 5": pytest.approx(np.array([2]))}
    for name, m in got.items():
        assert differences(first, m, leave=("source",)) == [], name


# ------------------------------------------------------------------------------------------------- NB2 round trips
def alike(a: EngineeringModel, b: EngineeringModel, step: int) -> tuple[float, float]:
    """Largest relative difference of stiffness, mass and load on the nodes of ``a``; that of the solution."""
    s, t = structure_of(a, None, step), structure_of(b, None, step)
    n = len(a.nodes.ids)
    rows = (6 * b.rows(a.nodes.ids)[:, None] + np.arange(6)).ravel()
    out = 0.0
    for f in (lambda q: q.stiffness(), lambda q: q.mass()):
        A, B = f(s).tocsr()[:6 * n][:, :6 * n], f(t).tocsr()[rows][:, rows]
        out = max(out, abs(A - B).max() / abs(A).max() if abs(A).max() else abs(B).max())
    F, G = s.loads()[1][:6 * n], t.loads()[1][rows]
    out = max(out, float(np.abs(F - G).max() / np.abs(F).max()) if np.abs(F).max() else float(np.abs(G).max()))
    x, y = solve_step(a, step=step), solve_step(b, step=step)
    if x.shape is not None and y.shape is not None:
        u, v = x.shape.at(a.nodes.ids), y.shape.at(a.nodes.ids)
        return out, float(np.abs(u - v)[:, :3].max() / np.abs(u[:, :3]).max())
    p, q = (r.frequencies if len(r.frequencies) else r.factors for r in (x, y))
    return out, float(np.abs(p / q - 1.0).max())


def there_and_back(m: EngineeringModel, tmp_path: Path, accept: tuple[str, ...] = ()) -> EngineeringModel:
    q = m
    for fields in ("small", "free", "large"):
        path = tmp_path / f"{fields}.bdf"
        said = write_bdf(path, m, fields)
        assert not said.of("unsupported", "unknown"), said.lines()
        q, read = read_bdf(path)
        assert not read.of("unsupported", "unknown") and q.mistakes() == [], read.lines()
        assert [s.kind for s in q.steps if s.name[-7:] != ": loads"] == [s.kind for s in m.steps]
        steps = [i for i, s in enumerate(q.steps) if s.name[-7:] != ": loads"]
        for i, j in enumerate(steps):
            other = EngineeringModel(**{**q.__dict__, "steps": [q.steps[k] for k in steps]})
            d = alike(m, other, i)
            print(f"NB2 {m.name}, {fields}, step {j}: {d[0]:.1e} {d[1]:.1e}")
            assert d[0] <= (2e-3 if fields == "small" else 1e-9) and d[1] <= (1e-2 if fields == "small" else 1e-7)
    return q


def turned_ends(m: EngineeringModel, **axes: Axes) -> EngineeringModel:
    """Conditions and forces of a model in directions of the nodes; a given displacement."""
    a = np.unique(m.steps[0].held[0].nodes)
    b = m.steps[0].loads[1].nodes if len(m.steps[0].loads) > 1 and m.steps[0].loads[1].kind == "force" else \
        m.steps[0].loads[0].nodes
    m.axes |= axes
    names = list(axes)
    m.node_axes = {names[0]: a, names[-1]: b} if len(names) > 1 else {names[0]: np.concatenate([a, b])}
    m.steps[0].held.append(Held(b[:2], np.array([1, 1]), np.array([0.03, 0.03])))
    return m


@pytest.mark.parametrize("kind", ["T4", "T10", "H8", "H20", "W6", "W15", "P5", "P13"])
def test_nb2_solids(kind, tmp_path):
    m = solid(kind, "CHEXA8" if kind == "H8" else "")
    for b in m.blocks:
        b.asked = "CHEXA8" if b.kind == "H8" else ""
    there_and_back(turned_ends(m, turned=TURNED, round=ROUND), tmp_path)


def test_nb2_fibres_and_warmth(tmp_path):
    there_and_back(solid("H20", material=FIBRES, axes=TURNED), tmp_path)
    m = solid("T10")
    n = m.nodes.ids
    m.warmth = [LoadData("temperature", n, values=np.full(len(n), 20.0))]
    m.steps[0].loads.append(LoadData("temperature", n, values=20.0 + m.nodes.points[:, 0]))
    there_and_back(m, tmp_path)


@pytest.mark.parametrize("bow", [0.0, 8.0])
@pytest.mark.parametrize("kind", ["T3", "Q4", "T6", "Q8"])
def test_nb2_shells(kind, bow, tmp_path):
    m = flat(kind, n=6, bow=bow)
    m.sections[0].offset = 0.4
    there_and_back(turned_ends(m, turned=TURNED), tmp_path)
    m = flat(kind, n=6, bow=bow, layers=True)
    m.sections[0].offset = -0.2
    m.axes["ply"] = TURNED
    q = there_and_back(m, tmp_path)
    assert [y.angle for y in q.sections[0].layers] == [0.0, 90.0, 45.0]


def test_nb2_plies_without_directions(tmp_path):
    """Direction 1 is the global x there; on a wall across x it is the global z."""
    m = flat("Q4", n=4, layers=True)
    m.sections[0].axes = ""
    there_and_back(m, tmp_path)
    m = flat("Q4", n=4, layers=True)
    m.sections[0].axes = ""
    m.nodes.points = m.nodes.points[:, [2, 0, 1]]
    m.steps[0].loads[0].values = np.roll(m.steps[0].loads[0].values, 1, axis=1) * [1, 1, 1, 0, 0, 0]
    there_and_back(m, tmp_path)


@pytest.mark.parametrize("shape, values", [("rectangle", {"b": 6.0, "h": 10.0}), ("rod", {"d": 8.0}), ("tube", {
    "d": 12.0, "t": 1.0}), ("box", {"b": 9.0, "h": 14.0, "t": 1.0}), ("", {
        "A": 60.0, "Iy": 180.0, "Iz": 500.0, "Iyz": 40.0, "J": 450.0, "ky": 0.7, "kz": 0.6})])
def test_nb2_beams(shape, values, tmp_path):
    m = frame("L2", shape, values)
    m.steps[0].loads.append(LoadData("traction", elements=[3, 4], sides=[0, 0], values=[[0.1, 0.2, -0.3], [0.0, 0.0, 0.4]]))
    m.steps[0].loads.append(LoadData("gravity", values=[[0.0, 0.0, -9.81e6]]))
    there_and_back(m, tmp_path)


def truss() -> EngineeringModel:
    """Bars, springs, masses, a rigid body, a mean motion and an equation, in one model."""
    m = frame("L2", "rectangle", {"b": 6.0, "h": 10.0}, n=4)
    X = np.concatenate([m.nodes.points, [[0.0, 150.0, 0.0], [230.0, 160.0, 10.0], [230.0, 140.0, -10.0], [215.0, 150.0, 5.0],
                                         [215.0, 150.0, 5.0]]])
    m.nodes = type(m.nodes)(np.arange(1, len(X) + 1), X)
    n = len(m.blocks[0].ids)
    tip = int(m.steps[0].loads[0].nodes[0])
    a, b, c, d, e = range(len(X) - 4, len(X) + 1)
    e1 = n + 1
    m.blocks += [CellBlock("L2", [e1], [[a, tip]]), CellBlock("L2", [e1 + 1], [[d, e]]), CellBlock("V1", [e1 + 2], [[b]]),
                 CellBlock("V1", [e1 + 3], [[c]]), CellBlock("L2", [e1 + 4], [[a, 2]])]
    m.element_sets |= {k: np.array([e1 + i]) for i, k in enumerate(("rod", "spring", "ground", "ball", "axial"))}
    m.sections += [SectionData("bar", "rod", next(iter(m.materials)), values={"A": 3.0}),
                   SectionData("spring", "spring", values={"k0": 40.0, "k1": 50.0, "k2": 60.0, "k3": 7e3, "k4": 8e3, "k5": 9e3},
                           axes="own"),
                   SectionData("spring", "ground", values={"k": 25.0, "component": 2.0}),
                   SectionData("mass", "ball", values={"m": 2e-4, "Ixx": 0.02, "Iyy": 0.03, "Izz": 0.04, "Ixy": 0.001, "Ixz": -0.002,
                                                   "Iyz": 0.003}), SectionData("spring", "axial", values={"k": 90.0})]
    m.axes["own"] = TURNED
    m.rigid = [Rigid(tip, [b, c]), Rigid(d, [3, 4, 5], kind="mean", weights=[1.0, 2.0, 1.0])]
    m.equations = [Equation([2, 3, 4], [1, 1, 1], [1.0, -2.0, 1.0])]
    held = m.steps[0].held[0]
    more = Held(np.concatenate([np.full(3, a), np.full(6, e)]), np.concatenate([np.arange(3), np.arange(6)]), np.zeros(9))
    for s in m.steps:
        s.held = [held, more]
    m.steps[0].loads.append(LoadData("gravity", values=[[0.0, 0.0, -9.81e6]]))
    m.name = "truss"
    return m


def test_nb2_points_and_constraints(tmp_path):
    q = there_and_back(truss(), tmp_path)
    assert {s.kind for s in q.sections} == {"beam", "bar", "spring", "mass"} and len(q.equations) == 1


def test_nb2_buckling_and_modes_under_load(tmp_path):
    m = frame("L2", "rectangle", {"b": 6.0, "h": 10.0}, n=8)
    tip = m.steps[0].loads[0]
    tip.values = np.array([[0.0, -100.0, 0.0, 0.0, 0.0, 0.0]])
    m.steps = [Step("gives way", "buckling", m.steps[0].held, [tip], count=2)]
    there_and_back(m, tmp_path)
    m = frame("L2", "rectangle", {"b": 6.0, "h": 10.0}, n=8)
    m.steps[1].after = m.steps[0].name
    there_and_back(m, tmp_path)


def test_nb2_what_cannot_be_said_is_said(tmp_path):
    m = flat("Q4", "plane stress", n=2)
    said = write_bdf(tmp_path / "a.bdf", m)
    assert {f.word for f in said.of("unsupported")} >= {"plane stress"}
    m = truss()
    m.equations[0].value = 0.1
    m.steps[0].large = True
    said = write_bdf(tmp_path / "a.bdf", m)
    assert {f.word for f in said.of("unsupported")} == {"equation", f"step {m.steps[0].name}"}


# ------------------------------------------------------------------------------------------------- NB3 pyNastran
def _sums(m: EngineeringModel, step: int = 0) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
    """Force and moment of the loads, mass, centre and inertia about it."""
    s = structure_of(m, None, step)
    X = m.nodes.points
    F = s.loads()[1][:6 * len(X), 0].reshape(-1, 6)
    M = s.mass().tocsr()[:6 * len(X)][:, :6 * len(X)]
    six = np.zeros((6 * len(X), 6))
    for i in range(3):
        six[i::6, i] = six[3 + i::6, 3 + i] = 1.0
        six.reshape(len(X), 6, 6)[:, :3, 3 + i] = np.cross(np.eye(3)[i], X)
    G = six.T @ (M @ six)
    mass = float(G[0, 0])
    c = np.array([G[1, 5], G[2, 3], G[0, 4]]) / mass
    J = G[3:, 3:] - mass * ((c @ c) * np.eye(3) - np.outer(c, c))
    return F[:, :3].sum(axis=0), (F[:, 3:] + np.cross(X, F[:, :3])).sum(axis=0), mass, c, J


@pytest.mark.parametrize("fields", ["small", "large", "free"])
def test_nb3_pynastran_reads_what_is_written_here(fields, tmp_path):
    old_names()
    bdf = pytest.importorskip("pyNastran.bdf.bdf")
    from pyNastran.bdf.mesh_utils.loads import sum_forces_moments
    from pyNastran.bdf.mesh_utils.mass_properties import mass_properties
    worst = {}
    cases = {k: solid(k) for k in ("T4", "T10", "H8", "H20", "W6", "W15")} | {k: flat(k, n=6, bow=8.0) for k in ("T3", "Q4")}
    cases |= {"beam": frame("L2", "rectangle", {"b": 6.0, "h": 10.0}, n=6), "plies": flat("Q4", n=6, layers=True)}
    for name, m in cases.items():
        m.steps = m.steps[:1]
        m.steps[0].loads = [w for w in m.steps[0].loads if w.kind != "spin"]
        if name in REGULAR:                                 # pyNastran has the volume of warped bricks by a rule of thumb
            m.nodes.points = REGULAR[name]
        path = tmp_path / f"{name}.bdf"
        write_bdf(path, m, fields)
        q = bdf.read_bdf(str(path), debug=None)
        tol = 2e-3 if fields == "small" else 1e-9
        assert sorted(q.nodes) == sorted(m.nodes.ids.tolist())
        X = np.array([q.nodes[k].get_position() for k in m.nodes.ids.tolist()])
        assert np.abs(X - m.nodes.points).max() <= tol * np.ptp(m.nodes.points)
        assert sorted(q.elements) == sorted(e for b in m.blocks for e in b.ids.tolist())
        for b in m.blocks:
            for e, n in zip(b.ids.tolist(), b.nodes.tolist(), strict=True):
                assert set(q.elements[e].node_ids) == set(n)
        F, M, mass, c, J = _sums(m)
        f, g = sum_forces_moments(q, np.zeros(3), 1, include_grav=True)
        got, middle, I = mass_properties(q)
        big = np.abs(F).max()
        size = np.ptp(m.nodes.points)
        out = [np.abs(f - F).max() / big, np.abs(g - M).max() / (big * size), abs(got / mass - 1.0),
               np.abs(middle - c).max() / size]
        worst[name] = [float(v) for v in out]
        print("NB3", fields, name, " ".join(f"{v:.1e}" for v in out), "inertia", np.round(np.diag(J), 6), I[:3])
    for name, out in worst.items():
        assert max(out) <= (2e-3 if fields == "small" else 1e-9), (name, out)


def _regular(kind: str) -> np.ndarray:
    """The nodes of the block of a kind without the moves of its inner nodes."""
    m, straight = solid(kind), bricks(move=0.0)
    X = m.nodes.points.copy()
    X[:straight.n_nodes] = straight.points
    b = m.blocks[0]
    e = cell_kind(kind)
    for j in range(e.n_vertices, e.n_nodes):
        ends = [a for a in range(e.n_vertices) for c in range(a) if np.allclose(e.nodes[j], 0.5 * (e.nodes[a] + e.nodes[c]))]
        other = [c for a in range(e.n_vertices) for c in range(a) if np.allclose(e.nodes[j], 0.5 * (e.nodes[a] + e.nodes[c]))]
        r = m.rows(b.nodes)
        X[r[:, j]] = 0.5 * (X[r[:, ends[0]]] + X[r[:, other[0]]])
    return X


REGULAR = {k: _regular(k) for k in ("H8", "H20", "W6", "W15")}


def canonical(m: EngineeringModel) -> dict[str, Any]:
    """The content of a model without names and order."""
    where = {int(k): x for k, x in zip(m.nodes.ids.tolist(), m.nodes.points, strict=True)}
    of = {e: s for s in m.sections for e in m.element_sets[s.elements].tolist()}
    out: dict[str, Any] = {"nodes": where, "elements": {}, "steps": []}

    def law(name: str) -> list[float]:
        q = m.materials[name]
        return [*q.values.values(), *q.matrix.ravel(), q.density, *q.expansion]
    for b in m.blocks:
        for e, n in zip(b.ids.tolist(), b.nodes.tolist(), strict=True):
            s = of[e]
            a = m.axes[s.axes] if s.axes else None
            out["elements"][e] = ([b.kind, b.asked, s.kind, s.shape], n, np.array([
                s.thickness, s.offset, *s.values.values(), *s.up, *(law(s.material) if s.material else []),
                *(v for y in s.layers for v in (*law(y.material), y.thickness, y.angle)),
                *([] if a is None else [*a.x, *a.z])]))
    for s in m.steps:
        held = {(n, c): v for h in s.held for n, c, v in zip(h.nodes.tolist(), h.components.tolist(), h.values.tolist(),
                                                           strict=True)}
        loads: dict[Any, np.ndarray] = {}
        for w in s.loads:
            names = list(zip(w.elements.tolist(), w.sides.tolist(), strict=False)) if len(w.sides) else w.nodes.tolist() or [0]
            for k, v in zip(names, np.atleast_2d(w.values) if w.kind in ("gravity", "spin") else w.values, strict=True):
                loads[w.kind, k] = loads.get((w.kind, k), 0.0) + np.atleast_1d(v)
        out["steps"].append((s.kind, held, loads, s.count))
    out["rigid"] = sorted([r.lead, r.kind, sorted(r.nodes.tolist()), list(r.components)] for r in m.rigid)
    return out


def apart(a: Any, b: Any, place: str = "") -> list[tuple[float, str]]:
    """[(relative difference, place)] of two canonical models."""
    if isinstance(a, dict):
        if set(a) != set(b):
            return [(np.inf, f"{place}: {sorted(map(str, set(a) ^ set(b)))[:4]}")]
        return [q for k in a for q in apart(a[k], b[k], f"{place}/{k}")]
    if isinstance(a, list | tuple) and any(isinstance(v, dict | list | tuple | np.ndarray | str) for v in a):
        if len(a) != len(b):
            return [(np.inf, f"{place}: {len(a)} and {len(b)}")]
        return [q for i, (x, y) in enumerate(zip(a, b, strict=True)) for q in apart(x, y, f"{place}[{i}]")]
    if isinstance(a, str):
        return [] if a == b else [(np.inf, f"{place}: {a} and {b}")]
    x, y = np.atleast_1d(np.asarray(a, float)), np.atleast_1d(np.asarray(b, float))
    if x.shape != y.shape:
        return [(np.inf, f"{place}: {x.shape} and {y.shape}")]
    top = float(np.abs(x).max(initial=0.0))
    return [(float(np.abs(x - y).max(initial=0.0)) / top if top else float(np.abs(y).max(initial=0.0)), place)]


def test_nb3_files_of_others_by_pynastran(tmp_path):
    old_names()
    bdf = pytest.importorskip("pyNastran.bdf.bdf")
    files, count, bad = decks(), 0, []
    for path in files:
        try:
            m, _ = read_bdf(path)
            q = bdf.read_bdf(str(path), debug=None, xref=False, validate=False)
        except Exception:                                           # one of the two programs does not take the file
            continue
        if path.name == "pload1.bdf":                               # it fills an empty P2 with P1; MSC takes zero (NB5)
            continue
        for size, double, limit in ((8, False, 1e-5), (16, False, 1e-5), (16, True, 1e-10)):
            new = tmp_path / "again.bdf"
            try:
                q.write_bdf(str(new), size=size, is_double=double, interspersed=False, close=True)
            except Exception:
                count -= size == 8                                                 # pyNastran does not write what it read
                break
            other, said = read_bdf(new)
            d = max(apart(canonical(m), canonical(other)), default=(0.0, ""))
            if d[0] > limit:
                bad.append((path.name, size, double, d))
        count += 1
    print(f"NB3: {count} of {len(files)} files read by both, written by pyNastran in three ways; apart: {bad}")
    assert count >= 50 and not bad


# ------------------------------------------------------------------------------------------------- NB4, NB5 MSC and NX
def comparable() -> list[tuple[Path, Any, Any]]:
    """Files whose model is taken in and has results beside it."""
    out = []
    for path in decks():
        if not path.with_suffix(".op2").is_file():
            continue
        try:
            m, said = read_bdf(path)
        except BulkDataError:
            continue
        if m.steps and not said.of("unsupported", "unknown"):
            out.append((path, m, said))
    return out


def in_directions(m: EngineeringModel, ids: np.ndarray, v: np.ndarray) -> np.ndarray:
    """(n, 6) of global axes in the directions of the nodes, as Nastran prints them."""
    out = v.copy()
    for name, nodes in m.node_axes.items():
        on = np.isin(ids, nodes)
        if on.any():
            R = m.axes[name].at(m.nodes.points[m.rows(ids[on])])
            out[on] = np.concatenate([np.einsum("nij,nj->ni", R, v[on, :3]), np.einsum("nij,nj->ni", R, v[on, 3:])], axis=1)
    return out


def in_global(m: EngineeringModel, ids: np.ndarray, v: np.ndarray) -> np.ndarray:
    out = v.copy()
    for name, nodes in m.node_axes.items():
        on = np.isin(ids, nodes)
        if on.any():
            R = m.axes[name].at(m.nodes.points[m.rows(ids[on])])
            out[on] = np.concatenate([np.einsum("nij,ni->nj", R, v[on, :3]), np.einsum("nij,ni->nj", R, v[on, 3:])], axis=1)
    return out


def on_axis(m: EngineeringModel, ids: np.ndarray) -> np.ndarray:
    """Nodes on the axis of the system that they move in: their directions are not defined there."""
    out = np.zeros(len(ids), bool)
    for name, nodes in m.node_axes.items():
        a = m.axes[name]
        if a.kind == "cylindrical":
            on = np.flatnonzero(np.isin(ids, nodes))
            d = m.nodes.points[m.rows(ids[on])] - a.origin
            out[on] = np.linalg.norm(np.cross(d, a.z), axis=1) <= 1e-6 * np.abs(d).max(initial=0.0)
    return out


def group(m: EngineeringModel, said: Any) -> tuple[str, float]:
    kinds = {b.asked for b in m.blocks if b.asked}
    if any(k in ("CQUAD4", "CTRIA3", "CQUADR", "CTRIAR", "CHEXA8", "CPENTA6", "CPYRAM5", "CQUAD8", "CTRIA6") for k in kinds):
        return "shells and bricks", 0.05
    return ("bars by name", 0.02) if any(f.word in ("PBARL", "PBEAML") for f in said.of("approximate")) else ("same", 1e-5)


LUMPED = ("beam_modes/broken/beam_modes.dat", "sol_101_elements/mode_solid_shell_bar.bdf")
PRISM = "unit/pload4/cpenta.bdf"


def compared(path: Path, m: EngineeringModel, said: Any, like: str = "nastran") -> tuple[list[tuple[int, str, float, float]], list[float]]:
    """[(step, what, difference, limit)] and the differences of the sums of supports, for one file. ``like``: where the mass of the elements is."""
    r = results(path.with_suffix(".op2"))
    what, limit = group(m, said)
    out, sums = [], []
    numbers = sorted(set(r.moved) | set(r.frequencies))
    for i, s in enumerate(m.steps):
        n = numbers[i] if len(numbers) == len(m.steps) else i + 1
        a = solve_step(m, said, step=i, like=like)
        if s.kind == "static" and n in r.moved:
            ids, u = r.moved[n]
            on = np.isin(ids, m.nodes.ids)
            own = in_directions(m, ids[on], a.shape.at(ids[on]))
            off, top = np.abs(own[:, :3] - u[on][:, :3]), float(np.abs(u[on][:, :3]).max())
            d = float(off[~on_axis(m, ids[on])].max(initial=0.0)) / (top or 1.0)
            out.append((i + 1, f"{what}, displacements", d, limit))
            if n in r.held:
                ids, f = r.held[n]
                f = in_global(m, ids, f)
                X = m.nodes.points[m.rows(ids)]
                total = np.concatenate([f[:, :3].sum(axis=0), (f[:, 3:] + np.cross(X, f[:, :3])).sum(axis=0)])
                mine = np.concatenate(a.held)
                size = float(np.linalg.norm(np.ptp(m.nodes.points, axis=0))) or 1.0
                top = max(float(np.abs(f[:, :3]).max()), float(np.abs(f[:, 3:]).max()) / size, 1e-300)
                sums.append(float(max(np.abs(total[:3] - mine[:3]).max() / top,
                                      np.abs(total[3:] - mine[3:]).max() / (top * size))))
        elif s.kind == "modes" and n in r.frequencies:
            k = min(len(a.frequencies), len(r.frequencies[n]), 5)
            d = float(np.abs(a.frequencies[:k] / r.frequencies[n][:k] - 1.0).max())
            out.append((i + 1, f"{what}, {k} frequencies", d, 0.02))
    return out, sums


def test_nb4_nb5_results_of_msc_and_nx():
    """All files that are taken in; what is compared for which file is printed."""
    sums, bad, used, left = [], [], 0, []
    for path, m, said in comparable():
        name = str(path.relative_to(models()))
        try:
            found, held = compared(path, m, said)
        except (NotTakenIn, RuntimeError) as e:                          # membranes, warm shells; pyNastran stops at a file
            left.append(f"{name}: {type(e).__name__} {str(e)[:70]}")
            continue
        used += 1
        sums += held
        for i, what, d, limit in found:
            print(f"NB5 {name} {i}: {what} {d:.1e}")
            if d > limit and name != PRISM:
                bad.append((name, i, what, d))
    print(f"NB4: {len(sums)} sums of supports, largest difference {max(sums):.1e}; {used} files; left out: {left}")
    assert used >= 20 and len(sums) >= 60 and max(sums) <= 1e-5 and not bad, bad


@pytest.mark.parametrize("name", LUMPED)
def test_nb5_missed(name):
    """Missed until 31 December 2026, by 26 and 14 %: Nastran puts the mass of the elements on their nodes, and of the inertia of rotation it keeps that
    of a CBEAM about its axis alone. With the same mass (``like="nastran"``) the first twist of the beam agrees to 4e-6 and all are within
    1 %; with a consistent mass they are as far off as before."""
    path = models() / name
    found, own = (compared(path, *read_bdf(path), like)[0] for like in ("nastran", ""))
    print("NB5", name, found, own)
    assert max(d / limit for _, _, d, limit in found) <= 1.0 and max(d for _, _, d, _ in own) > 0.1


def test_nb5b_a_single_prism_of_the_first_degree():
    """One CPENTA6 alone is 5 to 75 % away from that of Nastran, whose prism has reduced shear and further terms against locking; the one here has
    neither. Take prisms of the second degree, or cells small enough."""
    path = models() / PRISM
    d = np.array([v for _, _, v, _ in compared(path, *read_bdf(path))[0]])
    d = d[d > 0.0]                                                                              # some steps have no load
    print("NB5b", np.unique(np.round(d, 3)))
    assert len(d) >= 10 and 0.03 <= d.min() <= 0.1 and 0.5 <= d.max() <= 0.9


# ------------------------------------------------------------------------------------------------- NB6, NB7
def test_nb6_every_card_is_in_the_report():
    files, cards, unread = decks(), 0, []
    assert not set(CARDS) & (set(KNOWN_ONLY) | set(SILENT_CARDS))
    for path in files:
        try:
            _, said = read_bdf(path)
        except BulkDataError as e:
            unread.append((path.name, str(e)[:90]))
            continue
        bulk = "BEGIN" not in path.read_text(errors="replace").upper()
        words, unknown = said.words(), {f.word for f in said.of("unknown")}
        names = set()
        for row in path.read_text(errors="replace").splitlines():
            t = row.split("$")[0].rstrip()
            if re.match(r"\s*BEGIN\b", t, re.I):
                bulk = True
            elif re.match(r"\s*ENDDATA", t, re.I):
                break
            elif bulk and t and t[0].isalpha() and not re.match(r"INCLUDE", t, re.I):
                names.add(re.split(r"[,\s*]", t[:8].upper())[0])
        cards += len(names)
        seen = {w.split(" ")[0] for w in words}
        assert names <= seen, (path.name, names - seen)
        assert {n for n in names if n not in CARDS and n not in KNOWN_ONLY and n not in SILENT_CARDS} <= unknown, path.name
    print(f"NB6: {len(files)} files, {cards} names of cards; not read: {unread}")
    assert len(files) >= 80 and len(unread) <= 5


GOOD = CONTROL + "GRID,1,,0.,0.,0.\nGRID,2,,1.,0.,0.\nCROD,1,1,1,2\nPROD,1,1,2.\nMAT1,1,1.+5,,.3\nSPC1,7,123456,1\nFORCE,3,2,0,1.,1.\n"


@pytest.mark.parametrize("text, says", [
    (GOOD.replace("CROD,1,1,1,2", "CROD,1,1,1,9"), "no GRID 9"),
    (GOOD.replace("GRID,2,,1.,0.,0.", "GRID,2,,1.x,0.,0."), "line 7.*no number"),
    (GOOD.replace("GRID,2,,1.,0.,0.", "GRID,2,4,1.,0.,0."), "coordinate system 4"),
    (GOOD.replace("MAT1,1,1.+5,,.3", "MAT1,2,1.+5,,.3"), "no material 1"),
    (GOOD + "GRID,2,,1.,0.,0.\n", "given 2 times"), (GOOD + "CROD,1,1,1,2\n", "is taken"),
    (GOOD + "MPC,1,1,1,1.,,,,,+A\n+B,2,1,1.\n", "does not belong"), (GOOD + "SPC1,7,17,1\n", "from 1 to 6"),
    (CONTROL + "  ,1,2\n", "continuation without a card"), (CONTROL, "no bulk data"), ("SOL 101\nCEND\n", "without BEGIN"),
    (GOOD + "CORD2R,4,,0.,0.,0.,0.,0.,1.\n,0.,0.,2.\n", "on a line"), (GOOD + "\0\0\1", "not a text file"),
    (GOOD + "INCLUDE '../b.bdf'\n", "others are not opened"), (GOOD + "INCLUDE '/etc/hostname'\n", "others are not opened"),
    (GOOD.replace("FORCE,3,2", "FORCE,3,5"), "no GRID 5")])
def test_nb7_files_as_untrusted_data(text, says, tmp_path):
    (tmp_path / "b.bdf").write_text("GRID,77,,0.,0.,0.\n")
    folder = tmp_path / "inner"
    folder.mkdir()
    (folder / "a.bdf").write_text(text)
    with pytest.raises(BulkDataError, match=says):
        read_bdf(folder / "a.bdf")


def test_nb7_include_beside_the_file(tmp_path):
    (tmp_path / "a.bdf").write_text(GOOD + "INCLUDE 'b.bdf'\n")
    (tmp_path / "b.bdf").write_text("GRID,77,,0.,0.,3.\n")
    m, said = read_bdf(tmp_path / "a.bdf")
    assert m.nodes.ids.tolist() == [1, 2, 77] and "INCLUDE" in said.words()
    (tmp_path / "b.bdf").write_text("INCLUDE 'a.bdf'\n")
    with pytest.raises(BulkDataError, match="include each other|2 times"):
        read_bdf(tmp_path / "a.bdf")


# ------------------------------------------------------------------------------------------------- what the cards mean
def test_nb2_offsets_masses_and_a_bush_with_a_length(tmp_path):
    """Closed forms: a mass beside its node, a bar beside its nodes, a bush whose forces turn its ends."""
    text = """SOL 101
CEND
SPC = 1
LOAD = 1
BEGIN BULK
PARAM,WTMASS,2.
GRID,1,,0.,0.,0.
GRID,2,,100.,0.,0.
CBAR,1,1,1,2,0.,1.,0.
,,,0.,5.,0.,0.,5.,0.
PBAR,1,1,100.,1000.,2000.,1500.
MAT1,1,2.+5,,.25,1.-9
CONM2,2,2,,3.-3,0.,0.,4.
,.1,.01,.2,.02,.03,.3
SPC1,1,123456,1
FORCE,1,2,0,1000.,1.,0.,0.
ENDDATA
"""
    (tmp_path / "a.bdf").write_text(text)
    m, said = read_bdf(tmp_path / "a.bdf")
    a = solve_step(m, said)
    E, A, I, L, y = 2e5, 100.0, 1000.0, 100.0, 5.0
    tip = a.shape.at([2])[0]
    turn = 1000.0 * y * L / (E * I)                                   # the force passes the axis at a distance of 5 mm
    assert tip[5] == pytest.approx(turn, rel=1e-9)
    assert tip[0] == pytest.approx(1000.0 * L / (E * A) + y * turn, rel=1e-9)
    s = structure_of(m, said)
    T = s.reduce(["load"]).T
    M = (T.T @ s.mass() @ T).toarray()
    F, _, mass, c, J = _sums(EngineeringModel(**{**m.__dict__, "rigid": []}))
    assert mass == pytest.approx(2.0 * (100.0 * 100.0 * 1e-9 + 3e-3), rel=1e-12) and M.shape == (6, 6)
    text = """SOL 101
CEND
SPC = 1
LOAD = 1
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,10.,0.,0.
CBUSH,1,1,1,2,0.,1.,0.,
,.3
PBUSH,1,K,100.,200.,300.,4.+4,5.+4,6.+4
SPC1,1,123456,1
FORCE,1,2,0,5.,0.,1.,0.
ENDDATA
"""
    (tmp_path / "b.bdf").write_text(text)
    m, said = read_bdf(tmp_path / "b.bdf")
    tip = solve_step(m, said).shape.at([2])[0]
    arm = 7.0                                                         # the spring sits at 3 of 10
    assert tip[5] == pytest.approx(5.0 * arm / 6e4, rel=1e-9)
    assert tip[1] == pytest.approx(5.0 / 200.0 + 5.0 * arm ** 2 / 6e4, rel=1e-9)


def test_nb2_materials_and_steel():
    assert STEEL.values["E"] == 210e3 and isinstance(FIBRES, Material) and PlyData("a", 1.0).angle == 0.0
