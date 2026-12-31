"""Shells of thin parts against solids (docs/foundations/prereg/GP_G6b_middle_surfaces.md)."""
from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _cad_samples import box, cut, fuse, needs_cad, prism, rod
from _thin_parts import ball, bent, cone, drawn_out, pocket

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.shell import flat_rectangle
from toporlogy.fem.structure import static_solution
from toporlogy.workflow.thin import joint_zone

ZONES = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G6b_joint_zones.json"
ALU = Elastic(E=70e3, nu=0.33, rho=2.7e-9)
X = (1.0, 0.0, 0.0)


def new_parts(K: Any) -> dict[str, tuple[Any, int, float, float, float]]:
    """{name: (shape, axis, root, tip, size of the shell)}: none of them was used before."""
    tee = cut(K, fuse(K, rod(K, 30.0, 120.0), rod(K, 15.0, 50.0, (0, 0, 60.0), X)), rod(K, 28.5, 120.0), rod(K, 13.5, 50.0, (0, 0, 60.0), X))
    panel = cut(K, box(K, 180, 122, 32), *(pocket(K, 2 + i * 89.0, 2 + j * 60.0, 87.0, 58.0, 5.0, 2.0) for i in range(2) for j in range(2)))
    return {
        "tee panel": (fuse(K, box(K, 240, 160, 2), box(K, 240, 2, 40, (0, 79, 2))), 0, 0.0, 240.0, 5.0),
        "bent sheet": (drawn_out(K, bent(3.0, 1.5, 50.0, 40.0), 90.0), 2, 0.0, 90.0, 2.5),
        "tapered tube": (cut(K, rod(K, 30.0, 90.0), cone(K, 28.8, 27.0, 90.0)), 2, 0.0, 90.0, 4.0),
        "flanged pipe": (cut(K, fuse(K, rod(K, 25.0, 90.0), rod(K, 60.0, 2.0)), rod(K, 23.0, 100.0, (0, 0, -5))), 2, 90.0, 0.0, 4.0),
        "half vessel": (cut(K, fuse(K, rod(K, 40.0, 70.0), ball(K, 40.0)), fuse(K, rod(K, 38.0, 80.0), ball(K, 38.0))), 2, 70.0, -40.0, 4.0),
        "hat": (prism(K, HAT, 200.0), 2, 0.0, 200.0, 4.0),
        "stepped plate": (fuse(K, box(K, 70, 90, 1.5), box(K, 60, 90, 3.0, (70, 0, 0))), 0, 0.0, 130.0, 4.0),
        "pipe tee": (tee, 2, 0.0, 120.0, 3.5),
        "pocketed panel": (panel, 0, 0.0, 180.0, 5.0),
        # held back until the joints were made stiffer after the first run
        "channel": (prism(K, CHANNEL, 160.0), 2, 0.0, 160.0, 4.0),
        "cross": (prism(K, CROSS, 150.0), 2, 0.0, 150.0, 4.0),
    }


CHANNEL = [(0, 0), (60, 0), (60, 2.5), (2.5, 2.5), (2.5, 42.5), (45, 42.5), (45, 45), (0, 45)]
CROSS = [(-1.25, -30), (1.25, -30), (1.25, -2), (40, -2), (40, 2), (1.25, 2), (1.25, 30), (-1.25, 30), (-1.25, 2), (-40, 2), (-40, -2), (-1.25, -2)]
HAT = [(0, 0), (31.5, 0), (31.5, 38.5), (68.5, 38.5), (68.5, 0), (100, 0), (100, 1.5), (70, 1.5), (70, 40), (30, 40), (30, 1.5), (0, 1.5)]


def solid_of_quadratic_cells(name: str, part: Any, size: float = 1.0) -> Any:
    """The solid in T10 cells: a section drawn here, pushed along the part or turned about its axis, so that the walls
    have good cells; parts that are neither are meshed by gmsh. ``size``: over the size used."""
    from toporlogy.core.drawing import Outline, Side, polygon
    from toporlogy.fem.mesh.planar import mesh_outline
    from toporlogy.fem.mesh.solid import extrude, revolve
    from toporlogy.workflow.meshing import mesh_part

    def turned(points: Any, h: float, n: int) -> Any:
        return revolve(mesh_outline(Outline(points), h * size, "T6", layers=1.0), 360.0, round(n / size))

    def pushed(o: Outline, h: float, height: float, n: int, order: tuple[int, int, int], flip: float = 0.0) -> Any:
        m = extrude(mesh_outline(o, h * size, "T6", layers=1.0), height, round(n / size))
        P = m.points.copy()
        P[:, 2] = flip - P[:, 2] if flip else P[:, 2]
        return replace(m, points=P[:, order], facet_sets={})
    quarter = [Side((38.0, 0.0), (0.0, -38.0), "", (0.0, 0.0), -np.pi / 2), Side((0.0, -38.0), (0.0, -40.0)), Side((0.0, -40.0), (40.0, 0.0), "", (0.0, 0.0), np.pi / 2)]
    made = {
        "tee panel": lambda: pushed(Outline(polygon([(0, 0), (160, 0), (160, 2), (81, 2), (81, 42), (79, 42), (79, 2), (0, 2)])), 3.2, 240.0, 38, (2, 0, 1)),
        "hat": lambda: pushed(Outline(polygon(HAT)), 2.6, 200.0, 36, (0, 1, 2)),
        "channel": lambda: pushed(Outline(polygon(CHANNEL)), 2.2, 160.0, 42, (0, 1, 2)),
        "cross": lambda: pushed(Outline(polygon(CROSS)), 2.4, 150.0, 36, (0, 1, 2)),
        "stepped plate": lambda: pushed(Outline(polygon([(0, 0), (130, 0), (130, 3), (70, 3), (70, 1.5), (0, 1.5)])), 2.2, 90.0, 20, (0, 2, 1), 90.0),
        "tapered tube": lambda: turned(polygon([(28.8, 0), (30, 0), (30, 90), (27, 90)]), 2.6, 48),
        "flanged pipe": lambda: turned(polygon([(23, 0), (60, 0), (60, 2), (25, 2), (25, 90), (23, 90)]), 2.6, 40),
        "half vessel": lambda: turned([Side((40.0, 0.0), (40.0, 70.0)), Side((40.0, 70.0), (38.0, 70.0)), Side((38.0, 70.0), (38.0, 0.0)), *quarter], 2.8, 40),
    }
    if name in made:
        return made[name]()
    return mesh_part(part, {"bent sheet": 2.4, "pipe tee": 3.0, "pocketed panel": 4.5}[name] * size).mesh


def compared(name: str, size: float = 1.0, shell_size: float = 1.0) -> tuple[Any, Any, dict[str, float]]:
    """The shell, the solid and by how much their answers differ."""
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import field_at
    from toporlogy.workflow.thin import shell_of
    shape, axis, root, tip, h = new_parts(occ())[name]
    p = cad_part(shape, name)
    s = shell_of(p, ALU, h * shell_size)
    mesh = solid_of_quadratic_cells(name, p, size)

    def across(at: float) -> list[int]:
        return [f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and abs(f.centre[axis] - at) < 1e-9]
    b = mesh.boundary_facets()
    mid = mesh.points[mesh.facet_nodes(b)[:, :3]].mean(axis=1)

    def solid_face(at: float) -> Any:
        return b[np.abs(mid[:, axis] - at) < 1e-6]
    for f in across(root):
        s.fix(f)
    m = ElasticModel(mesh, ALU).fix(solid_face(root))
    if name == "half vessel":
        inside = [f.id for f in p.faces if f.inside is False and f.kind in ("sphere", "cylinder")]
        for f in inside:
            s.press(f, 0.5, "pressure")
        r = np.where(mid[:, 2] > 0, np.hypot(mid[:, 0], mid[:, 1]), np.linalg.norm(mid, axis=1))
        m.pressure(b[(r < 38.3) & (mid[:, 2] < 70 - 1e-6)], 0.5, case="pressure").gravity((0, 9810.0, 0), case="gravity")
        s.accelerate((0, 9810.0, 0), "gravity")
    else:
        if name == "flanged pipe":
            far = [f.id for f in p.faces if f.kind == "cylinder" and abs(f.form.radius - 60) < 1e-9]
            there = b[np.hypot(mid[:, 0], mid[:, 1]) > 59.5]
        else:
            far, there = across(tip), solid_face(tip)
        for i, c in enumerate("xyz"):
            for f in far:
                s.push(f, np.eye(3)[i] * 100.0 * p.faces[f].area / sum(p.faces[k].area for k in far), c)
            m.force(there, np.eye(3)[i] * 100.0, case=c)
    a, q = s.solve(), static_solution(m, "direct")
    off = {}
    for c in a.cases:
        i, j = a.cases.index(c), q.cases.index(c)
        off[c] = float(a.F[:, i] @ a.U[:, i]) / float(q.F[:, j] @ q.U[:, j]) - 1
        # the displacements of the middle surface in both, as fields
        u, v = a.values("displacement", c), field_at(mesh, q.values("displacement", c)[:mesh.n_nodes], s.mesh.nodes)
        on = np.isfinite(v).all(axis=1)
        assert on.mean() > 0.95
        off["field " + c] = float(np.linalg.norm(u[on] - v[on]) / np.linalg.norm(v[on]))
    off |= {f"f{i + 1}": x / y - 1 for i, (x, y) in enumerate(zip(s.modes(4)[0], m.modes(4)[0], strict=True))}
    print(name, "elements", s.mesh.ne, "cells", m.mesh.n_cells, {k: f"{v:+.2%}" for k, v in off.items()}, "rest", round(s.middle.rest, 4), s.middle.notes)
    return s, m, off


MISSED = {"flanged pipe": "the corner of a pipe and its flange is stiffer than two sheets that meet: +5 % under an axial load",
          "pocketed panel": "a force on a wall between round corners of 2.5 thicknesses bends the shell 16 % more"}


def judged(off: dict[str, float]) -> dict[str, float]:
    """The work of the loads and the frequencies. A pressure acts on the inner face; how far that has moved against the
    middle is nothing that a shell knows, so there the middle surfaces are compared."""
    return {k: v for k, v in off.items() if k != "pressure" and (not k.startswith("field") or k == "field pressure")}


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
@pytest.mark.slow
@pytest.mark.parametrize("name", [pytest.param(n, marks=pytest.mark.xfail(strict=True, raises=AssertionError, reason=f"GP_G6b MS4 missed: {MISSED[n]}")) if n in MISSED else n for n in (
    "tee panel", "bent sheet", "tapered tube", "flanged pipe", "half vessel", "hat", "stepped plate", "pipe tee", "pocketed panel")])
def test_ms4_shells_against_solids(name: str) -> None:
    s, _, off = compared(name)
    if s.mass / (ALU.rho * s.middle.part.volume) != pytest.approx(1 - s.middle.rest, abs=0.005):
        raise RuntimeError("the mass of the shell is not what its walls make up")
    assert max(abs(v) for v in judged(off).values()) < 0.02, off


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
@pytest.mark.slow
@pytest.mark.parametrize("name", ["channel", "cross"])
def test_ms4_held_back(name: str) -> None:
    s, _, off = compared(name)
    worst = max(abs(v) for v in judged(off).values())
    assert worst < 0.02 or (s.middle.notes and worst < 0.05), off


def test_ms10_zones_of_joints() -> None:
    known = json.loads(ZONES.read_text(encoding="utf-8"))
    off = []
    for t1, t2, r, total in known["corners"]:
        mine = joint_zone(t1, t2, False, r) / t1 ** 3 + joint_zone(t2, t1, False, r) / t2 ** 3
        off.append((mine - total) / max(total, 0.3))
    for w, f, r, web, plate in known["tees"]:                      # what counts is length/t³: a moment into the web, one along the plate
        a, b = joint_zone(w, f, True, r), joint_zone(f, w, False, r)
        off.append((a / w ** 3 + 0.5 * b / f ** 3) / (web / w ** 3 + 0.5 * plate / f ** 3) - 1)
        off.append((b - plate) / max(plate, 0.3 * f))
    print("zones, formula against plane elasticity:", np.round(off, 3).tolist())
    assert max(map(abs, off)) < 0.15


def test_ms6_a_reference_surface_beside_the_middle() -> None:
    E, nu, t, rho = 70e3, 0.3, 2.0, 2.7e-9
    mesh = flat_rectangle(100.0, 60.0, 10, 6)
    held = np.concatenate([6 * mesh.node_sets["left"] + c for c in range(6)])
    got = []
    for e in (0.0, 2.0, -1.3):
        cut_ = LaminateSection.isotropic(E, nu, t, alpha=2e-5, rho=rho, offset=e)
        s = LaminatedShell(mesh, cut_, held)
        f = np.zeros(s.ndof)
        tip = mesh.node_sets["right"]
        F = np.array([300.0, 20.0, 10.0])
        # at the middle of the wall, which lies e above the nodes
        f.reshape(-1, 6)[tip, :3] = F
        f.reshape(-1, 6)[tip, 3:] = np.cross([0, 0, e], F)
        f += s.thermal_load(50.0, 5.0)
        u = np.asarray(s.solve(1.0, f))
        U = u.reshape(-1, 6)
        middle = U[:, :3] + np.cross(U[:, 3:], [0, 0, e])
        stress = s.ply_stresses(u, 50.0, 5.0)[0]
        got.append((middle, U[:, 3:], stress, s.modes(6)[0], s.mass))
    for q in got[1:]:
        for a, b in zip(q, got[0], strict=True):
            assert np.abs(np.asarray(a) - np.asarray(b)).max() < 1e-9 * np.abs(np.asarray(b)).max()


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
def test_ms7_loads_and_supports_by_the_faces_of_the_solid() -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.thin import shell_of
    K = occ()
    p = cad_part(cut(K, rod(K, 30.0, 100.0), rod(K, 27.0, 100.0)), "tube")
    name = {next(f.id for f in p.faces if f.kind == "cylinder" and f.inside): "outside", next(f.id for f in p.faces if f.kind == "cylinder" and not f.inside): "inside",
            next(f.id for f in p.faces if f.kind == "plane" and f.centre[2] < 1): "root", next(f.id for f in p.faces if f.kind == "plane" and f.centre[2] > 99): "tip"}
    p = p.named(name)
    s = shell_of(p, ALU, 5.0).fix("root")
    assert len(s.fixed) == 6 * len(s.nodes_on("root")) and np.abs(s.mesh.nodes[s.nodes_on("root"), 2]).max() < 1e-9
    out = np.einsum("ei,ei->e", s.normal, s.mesh.nodes[s.mesh.facets].mean(axis=1) * [1, 1, 0])
    assert (np.sign(out) == s.sides("outside")).all() and (s.sides("inside") == -s.sides("outside")).all()
    # pressure from inside pushes outwards everywhere; on half of the tube it adds up to p · 2 r h
    s.press("inside", 0.8, "p")
    f = s.cases["p"].reshape(-1, 6)[:, :3]
    r = s.mesh.nodes * [1, 1, 0]
    assert (np.einsum("ni,ni->n", f, r) > 0).all() and np.abs(f.sum(axis=0)).max() < 1e-9 * np.abs(f).sum()
    # by facets of a cylinder: chords instead of arcs, the projected area is the same
    half = s.mesh.nodes[:, 0] > 1e-9
    on = np.abs(s.mesh.nodes[:, 0]) < 1e-6
    assert f[half, 0].sum() + 0.5 * np.abs(f[on, 0]).sum() == pytest.approx(0.8 * 2 * 27.0 * 100, rel=0.02)
    s.push("tip", (10.0, 20.0, 30.0), "q")
    g = s.cases["q"].reshape(-1, 6)
    assert g[:, :3].sum(axis=0) == pytest.approx([10.0, 20.0, 30.0], rel=1e-12)
    assert set(np.flatnonzero(np.abs(g).sum(axis=1))) == set(s.nodes_on("tip"))
    with pytest.raises(ValueError, match="on no side"):
        s.sides("tip")
    with pytest.raises(ValueError, match="no edge"):
        s.nodes_on("outside")
    with pytest.raises(ValueError, match="has no face"):
        s.nodes_on("nowhere")
    assert s.mass == pytest.approx(ALU.rho * p.volume, rel=2e-3)
    # a thick and a thin half: the force on their common edge is shared by thickness and acts at the middle of the wall
    q = cad_part(fuse(K, box(K, 80, 30, 2), box(K, 80, 30, 4, (0, 30, 0))), "two halves")
    q = q.named({f.id: "tip" for f in q.faces if f.kind == "plane" and abs(f.centre[0] - 80) < 1e-9})
    s = shell_of(q, ALU, 5.0).push("tip", (600.0, 0.0, 0.0))
    g, Y = s.cases["load"].reshape(-1, 6), s.mesh.nodes
    F, about = g[:, :3].sum(axis=0), (np.cross(Y, g[:, :3]) + g[:, 3:]).sum(axis=0)
    area = np.array([2 * 30, 4 * 30])
    want = np.cross(np.array([80, (15 * area[0] + 45 * area[1]) / 180, (1 * area[0] + 2 * area[1]) / 180]), F)
    assert pytest.approx([600.0, 0, 0]) == F and about == pytest.approx(want, rel=1e-9)
