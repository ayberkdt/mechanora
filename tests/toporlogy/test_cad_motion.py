"""GP_G11b: derivatives by a dimension of a CAD part (docs/foundations/prereg/GP_G11b_derivatives_by_dimensions.md)."""
from __future__ import annotations

import math
import warnings
from pathlib import Path
from dataclasses import replace
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test, meshed_by_gmsh
from _cad_templates import DESIGNS, P, box, cut, flat, named, rod, round_, rounded
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.parameters import TemplateDesign
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.optimization.contract import check_responses
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import Compliance
from toporlogy.optimization.shape import ShapeModel, ShapeStress, ShapeVolume, shape_study
from toporlogy.optimization.shape_modes import ShapeBuckling, ShapeFrequency
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.workflow.cad_motion import TopologyChanged, motions, moved_mesh
from toporlogy.workflow.meshing import PartMesh, mesh_part

pytestmark = meshed_by_gmsh
STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)


def plate(length: float, width: float, thick: float, radius: float, at: float, fillet: float) -> CadPart:
    K = occ()
    s = cut(K, box(K, (0, 0, 0), (length, width, thick)), rod(K, (at, width / 2, -1), (0, 0, 1), radius, thick + 2))
    s = rounded(K, s, fillet, lambda p, q: abs(p[0] - length) < 1e-6 and abs(q[0] - length) < 1e-6 and abs(p[2] - q[2]) > 1e-6)
    return named(cad_part(s, "plate"), {"root": flat(0, 0.0), "end": flat(0, length), "top": flat(2, thick),
                                        "bore": round_(2, (at, width / 2), radius)})


PLATE = TemplateDesign(plate, [P("length", 60.0, "mm", 30.0, 100.0), P("width", 30.0, "mm", 20.0, 50.0), P("thick", 6.0, "mm", 2.0, 20.0),
                               P("radius", 6.0, "mm", 2.0, 14.0), P("at", 25.0, "mm", 10.0, 50.0), P("fillet", 5.0, "mm", 1.0, 12.0)])


def volume(m: Mesh) -> float:
    return float(kn.geometry(m.ref, m.cell_points(), rule("tet", 6)).dV.sum())


def on(pm: PartMesh, region: str) -> np.ndarray:
    return np.concatenate([pm.mesh.facet_sets[f"face {k}"] for k in pm.part.faces_called(region)])


@cad_test
@pytest.mark.parametrize("name", ["plate", *DESIGNS])
def test_cm1_volume_by_every_dimension(name: str) -> None:
    d = PLATE if name == "plate" else DESIGNS[name]
    made = d.make()
    pm = mesh_part(made.part(), 6.0)
    m = motions(d, made, pm)
    here, kernel = {}, {}
    for p in d.parameters:
        if p.lower == p.upper:
            continue
        e = 1e-3
        here[p.name] = (volume(moved_mesh(pm.mesh, m, {p.name: e})) - volume(moved_mesh(pm.mesh, m, {p.name: -e}))) / (2 * e)
        kernel[p.name] = (d.make({p.name: p.value + e}).part().volume - d.make({p.name: p.value - e}).part().volume) / (2 * e)
    top = max(abs(v) for v in kernel.values())
    off = {k: abs(here[k] - kernel[k]) / top for k in kernel}
    print("CM1", name, {k: (round(here[k], 4), round(kernel[k], 4)) for k in kernel}, "worst", max(off.values()), "doubt", max(m.doubt.values()))
    assert max(off.values()) < 2e-3


@cad_test
def test_cm2_speeds_of_a_drawing_board() -> None:
    made = PLATE.make()
    pm = mesh_part(made.part(), 6.0)
    m = motions(PLATE, made, pm)
    X = pm.mesh.points
    bore = np.unique(pm.mesh.facet_nodes(on(pm, "bore")))
    inner = bore[(X[bore, 2] > 1e-9) & (X[bore, 2] < 6.0 - 1e-9)]                                         # without the rims
    out = X[inner, :2] - [25.0, 15.0]
    out /= np.linalg.norm(out, axis=1, keepdims=True)
    worst = [np.abs(m.fields["radius"][inner, :2] - out).max()]                                   # grows along its radius
    worst.append(np.abs((m.fields["at"][inner, :2] * out).sum(axis=1) - out[:, 0]).max())          # moves: x along the normal
    top = np.unique(pm.mesh.facet_nodes(on(pm, "top")))
    worst.append(np.abs(m.fields["thick"][top, 2] - 1.0).max())
    rim = np.intersect1d(top, bore)
    both = m.fields["radius"][rim] + 0.7 * m.fields["thick"][rim]
    r = X[rim, :2] - [25.0, 15.0]
    r /= np.linalg.norm(r, axis=1, keepdims=True)
    worst.append(np.abs(np.column_stack([(both[:, :2] * r).sum(axis=1) - 1.0, both[:, 2] - 0.7])).max())
    print("CM2", worst)
    assert len(inner) > 10 and len(rim) > 10 and max(worst) < 1e-6


def _study(name: str, size: float) -> tuple[Any, list[str]]:
    d = DESIGNS[name]
    made = d.make()
    pm = mesh_part(made.part(), size)
    m = motions(d, made, pm)
    held, load, force = {"column": ("foot", "head", (100.0, 0.0, -2e4)), "bracket": ("bolts", "bore", (0.0, 300.0, -600.0)),
                         "journal": ("root", "end", (900.0, 0.0, 0.0)), "hanger": ("root", "bore", (9e3, 900.0, 0.0))}[name]
    E = ElasticModel(pm.mesh, STEEL)
    E.fix(on(pm, held)).force(on(pm, load), force)
    F = E.loads()[1]
    fixed = (3 * E.nodes(on(pm, held))[:, None] + np.arange(3)).ravel()
    names = list(m.fields)
    s = ShapeModel(pm.mesh, STEEL.matrix(3, "stress"), fixed, m.fields, -0.4, 0.4, least_quality=0.01)
    con = [Constraint(ShapeVolume(), 1.0), Constraint(ShapeFrequency(500.0, STEEL.rho, 3), 1.0),
           Constraint(Aggregated(ShapeStress(100.0), "pnorm", 10.0, weighted=True), 1.0)]
    if name == "column":
        con.append(Constraint(ShapeBuckling(3.0), 1.0))
    return shape_study(s, F, Compliance(), con, GCMMA()), names


@cad_test
@pytest.mark.parametrize("name, size", [("column", 20.0), pytest.param("bracket", 14.0, marks=pytest.mark.slow),
                                        pytest.param("journal", 14.0, marks=pytest.mark.slow),
                                        pytest.param("hanger", 12.0, marks=pytest.mark.slow)])
def test_cm3_taylor_remainders(name: str, size: float) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        study, names = _study(name, size)
        wide = {"span": 0.1, "levels": 5} if name == "column" else {"span": 2e-2, "levels": 6}        # record, after the first run
        found = check_responses(study, np.full(len(names), 0.5), directions=1, tol=1e-5, **wide)                 # type: ignore[arg-type]
    for c in found:
        print("CM3", name, c.name, c.value, "error", c.error, "order", c.order, c.label, c.verdict)
        assert c.verdict == "as described" and c.label == "smooth" and c.error < 1e-5
        assert math.isnan(c.order) or c.order >= 1.9
    assert sum(not math.isnan(c.order) for c in found) >= len(found) - 1


def by_new_meshes(name: str, dimension: str, reach: float, meshes: int, degree: int) -> tuple[list[float], list[float], list[float]]:
    """Slopes of the compliance and of the first frequency over a dimension, each over its value: by the motion of one mesh, by a curve
    through ``meshes`` new ones, and how far the largest of these is from the curve, over the change that it describes."""
    d = DESIGNS[name]
    x0 = next(p.value for p in d.parameters if p.name == dimension)
    size = {"hanger": 5.0, "bracket": 6.0, "journal": 7.0, "column": 9.0}[name]
    held, load, force = {"column": ("foot", "head", (300.0, 0.0, 0.0)), "bracket": ("bolts", "bore", (0.0, 300.0, -600.0)),
                         "journal": ("root", "end", (900.0, 0.0, 0.0)), "hanger": ("root", "bore", (9e3, 900.0, 0.0))}[name]

    def solved(x: float) -> tuple[PartMesh, ElasticModel, Any]:
        pm = mesh_part(d.make({dimension: x}).part(), size)
        E = ElasticModel(pm.mesh, STEEL)
        E.fix(on(pm, held)).force(on(pm, load), force)
        return pm, E, E.solve()
    steps = x0 * np.linspace(-reach, reach, meshes)
    C, f = [], []
    for h in steps:
        pm, E, s = solved(x0 + h)
        C.append(float(s.F[:, 0] @ s.U[:, 0]))
        f.append(float(E.modes(1)[0][0]))
    curves = [np.polyfit(steps, np.array(q) / q[meshes // 2], degree) for q in (C, f)]
    want = [float(c[-2]) for c in curves]
    scatter = [float(np.abs(np.polyval(c, steps) - np.array(q) / q[meshes // 2]).max() / abs(c[-2] * reach * x0)) for c, q in zip(curves, (C, f), strict=True)]
    made = d.make({dimension: x0})
    pm, E, _ = solved(x0)
    m = motions(d, made, pm, [dimension])
    fixed = (3 * E.nodes(on(pm, held))[:, None] + np.arange(3)).ravel()
    s = ShapeModel(pm.mesh, STEEL.matrix(3, "stress"), fixed, m.fields, -0.5, 0.5, least_quality=0.01)
    freq = ShapeFrequency(1.0, STEEL.rho, 1)
    e = shape_study(s, E.loads()[1], Compliance(), [Constraint(freq, 1.0)], GCMMA()).evaluate(np.array([0.5]))
    got = [float(e.df0[0]) / e.f0, -0.5 * float(e.dg[0, 0]) / (float(e.g[0]) + 1.0)]             # (1/f)² was the response
    print("CM4", name, dimension, "compliance", got[0], want[0], "frequency", got[1], want[1], "scatter", scatter)
    return got, want, scatter


@cad_test
@pytest.mark.slow
@pytest.mark.parametrize("name, dimension", [("hanger", "thickness"), ("journal", "small"), ("column", "flange")])
def test_cm4_against_new_meshes(name: str, dimension: str) -> None:
    got, want, _ = by_new_meshes(name, dimension, 0.04, 5, 2)
    assert all(abs(a / b - 1.0) < 0.05 for a, b in zip(got, want, strict=True))


@cad_test
@pytest.mark.slow
@pytest.mark.ngsolve
def test_cm4b_a_rib_against_cells_of_the_third_degree(tmp_path: Path) -> None:
    """31 December 2026, in place of CM4 for the rib of the bracket (11 and 45 % off, limit 5 %). A millimetre of rib changes the compliance by 1.7 %, and
    five meshes of the second degree scatter by a tenth and by nearly half of what they should measure: they are no reference. Cells
    of the third degree in another program are one, and the limit of CM4 holds against them."""
    pytest.importorskip("ngsolve", reason="NGSolve not installed")
    from _ngsolve_judge import by_others
    from toporlogy.cad.files import write_cad
    got, _, scatter = by_new_meshes("bracket", "rib", 0.04, 5, 2)
    d, x0 = DESIGNS["bracket"], next(p.value for p in DESIGNS["bracket"].parameters if p.name == "rib")
    C, f = [], []
    for x in (0.95 * x0, x0, 1.05 * x0):
        part = d.make({"rib": x}).part()
        where = {k: [(part.faces[i].centre, part.faces[i].area) for i in part.faces_called(k)] for k in ("bolts", "bore")}
        q = by_others(write_cad(part, tmp_path / "part.step"), where, ("bolts",), {"load": (("bore", (0.0, 300.0, -600.0)),)}, STEEL.E, STEEL.nu,
                      STEEL.rho, 8.0, 3, 1)
        C.append(q["compliance"]["load"])
        f.append(q["frequency"][0])
    want = [(a[2] - a[0]) / (0.1 * x0 * a[1]) for a in (C, f)]
    print("CM4b compliance", got[0], want[0], "frequency", got[1], want[1], "scatter of five meshes", scatter)
    assert all(abs(a / b - 1.0) < 0.05 for a, b in zip(got, want, strict=True)) and max(scatter) > 0.2


@cad_test
def test_cm5_a_block_in_tension() -> None:
    def draw(a: float, b: float, c: float) -> CadPart:
        return named(cad_part(box(occ(), (0, 0, 0), (a, b, c)), "block"), {"x0": flat(0, 0.0), "y0": flat(1, 0.0), "z0": flat(2, 0.0),
                                                                          "x1": flat(0, a)})
    d = TemplateDesign(draw, [P("a", 40.0), P("b", 14.0), P("c", 9.0)])
    made = d.make()
    pm = mesh_part(made.part(), 7.0)
    m = motions(d, made, pm)
    E = ElasticModel(pm.mesh, STEEL)
    fixed = np.concatenate([3 * E.nodes(on(pm, f"{q}0")) + i for i, q in enumerate("xyz")])
    E.fix(on(pm, "x0")).force(on(pm, "x1"), (5000.0, 0.0, 0.0))
    s = ShapeModel(pm.mesh, STEEL.matrix(3, "stress"), fixed, m.fields, -1.0, 1.0)
    e = shape_study(s, E.loads()[1], Compliance(), [Constraint(ShapeVolume(), 1.0)], GCMMA()).evaluate(np.full(3, 0.5))
    C = 5000.0 ** 2 * 40.0 / (210e3 * 14.0 * 9.0)
    want = np.array([C / 40.0, -C / 14.0, -C / 9.0]) * 2.0                                     # the study's x goes over 2 mm
    got = np.array([e.df0[list(m.fields).index(q)] for q in "abc"])
    print("CM5", e.f0 / C - 1, got / want - 1)
    assert abs(e.f0 / C - 1) < 1e-9 and np.abs(got / want - 1).max() < 1e-8


@cad_test
def test_cm6_a_change_of_topology_is_refused() -> None:
    def refused(d: TemplateDesign, values: dict[str, float], name: str) -> None:
        made = d.make(values)
        assert made.ok, made.why
        with pytest.raises(TopologyChanged, match=name):
            motions(d, made, mesh_part(made.part(), 8.0), [name], steps={name: 0.04})
    refused(PLATE, {"radius": 13.0, "width": 26.03, "fillet": 3.0}, "width")                    # the hole comes out at the sides

    def two(gap: float) -> CadPart:
        K = occ()
        return cad_part(cut(K, box(K, (0, 0, 0), (60, 30, 6)), rod(K, (20, 15, -1), (0, 0, 1), 6, 8),
                            rod(K, (32 + gap, 15, -1), (0, 0, 1), 6, 8)), "two holes")
    refused(TemplateDesign(two, [P("gap", 0.01, "mm", -5.0, 9.0)]), {}, "gap")

    def eaten(r: float) -> CadPart:
        K = occ()
        s = box(K, (0, 0, 0), (20, 10, 6))
        return cad_part(rounded(K, s, r, lambda p, q: abs(p[0] - 20) < 1e-6 and abs(q[0] - 20) < 1e-6 and abs(p[2] - q[2]) > 1e-6), "round")
    refused(TemplateDesign(eaten, [P("r", 4.99, "mm", 1.0, 8.0)]), {}, "r")                    # the face between two roundings goes


@cad_test
def test_cm7_at_a_bound() -> None:
    made = PLATE.make()
    pm = mesh_part(made.part(), 8.0)
    a = motions(PLATE, made, pm)
    tight = TemplateDesign(plate, [P(p.name, p.value, "mm", p.value if i % 2 else p.lower, p.upper if i % 2 else p.value)
                                   for i, p in enumerate(PLATE.parameters)], name="plate")
    b = motions(tight, tight.make(), pm)
    worst = max(float(np.abs(a.fields[k] - b.fields[k]).max()) for k in a.fields)
    print("CM7", worst, a.steps, b.doubt)
    assert set(a.fields) == set(b.fields) and worst < 1e-5


@cad_test
def test_cm8_at_a_bound_with_a_side_that_was_made_straight() -> None:
    """Found with problem B of GP_G11c: where a mesher or ``straightened`` puts the middle of a side on its chord, that node lies beside the
    face. The one-sided weights of a bound do not add up to nothing, and its distance over the step became a speed of 764 mm for 1 mm."""
    d = DESIGNS["bracket"]
    low = {p.name: p.lower for p in d.parameters if p.name == "corner"}
    made = d.make(low)
    pm = mesh_part(made.part(), 6.0)
    round_ones = [f.id for f in made.part().faces if f.kind == "cylinder" and abs(f.form.radius - low["corner"]) < 1e-9]
    X, moved = pm.mesh.points.copy(), 0
    on = np.unique(np.concatenate([pm.mesh.facet_nodes(pm.mesh.facet_sets[f"face {f}"]) for f in round_ones]))
    for i, (a, b) in enumerate(np.array(pm.mesh.ref._edges)):
        m, p, q = pm.mesh.cells[:, 4 + i], pm.mesh.cells[:, a], pm.mesh.cells[:, b]
        k = np.isin(m, on) & (np.linalg.norm(0.5 * (X[p] + X[q]) - X[m], axis=1) > 1e-3)
        moved += len(np.unique(m[k]))
        X[m[k]] = 0.5 * (X[p[k]] + X[q[k]])
    beside = replace(pm, mesh=replace(pm.mesh, points=X))
    a, b = (motions(d, made, q, ["corner"], check=False).fields["corner"] for q in (pm, beside))
    print("CM8", moved, "middles made straight, largest speeds", np.abs(a).max(), np.abs(b).max(), "apart", np.abs(a - b).max())
    assert moved > 5 and np.abs(b).max() < 1.05 * np.abs(a).max() and np.abs(a - b).max() < 0.25 * np.abs(a).max()
