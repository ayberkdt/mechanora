"""Shells of thin parts against solids (docs/foundations/prereg/GP_G6b_middle_surfaces.md)."""
from __future__ import annotations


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

ALU = Elastic(E=70e3, nu=0.33, rho=2.7e-9)
X = (1.0, 0.0, 0.0)


def new_parts(K: Any) -> dict[str, tuple[Any, int, float, float, float, float]]:
    """{name: (shape, axis, root, tip, size of the shell, size of the solid)}: none of them was used before."""
    tee = cut(K, fuse(K, rod(K, 30.0, 120.0), rod(K, 15.0, 50.0, (0, 0, 60.0), X)), rod(K, 28.5, 120.0), rod(K, 13.5, 50.0, (0, 0, 60.0), X))
    panel = cut(K, box(K, 180, 122, 32), *(pocket(K, 2 + i * 89.0, 2 + j * 60.0, 87.0, 58.0, 5.0, 2.0) for i in range(2) for j in range(2)))
    return {
        "tee panel": (fuse(K, box(K, 240, 160, 2), box(K, 240, 2, 40, (0, 79, 2))), 0, 0.0, 240.0, 5.0, 6.0),
        "bent sheet": (drawn_out(K, bent(3.0, 1.5, 50.0, 40.0), 90.0), 2, 0.0, 90.0, 2.5, 3.0),
        "tapered tube": (cut(K, rod(K, 30.0, 90.0), cone(K, 28.8, 27.0, 90.0)), 2, 0.0, 90.0, 4.0, 4.0),
        "flanged pipe": (cut(K, fuse(K, rod(K, 25.0, 90.0), rod(K, 60.0, 2.0)), rod(K, 23.0, 100.0, (0, 0, -5))), 2, 90.0, 0.0, 4.0, 4.0),
        "half vessel": (cut(K, fuse(K, rod(K, 40.0, 70.0), ball(K, 40.0)), fuse(K, rod(K, 38.0, 80.0), ball(K, 38.0))), 2, 70.0, -40.0, 4.0, 4.0),
        "hat": (prism(K, [(0, 0), (31.5, 0), (31.5, 38.5), (68.5, 38.5), (68.5, 0), (100, 0), (100, 1.5), (70, 1.5), (70, 40), (30, 40), (30, 1.5), (0, 1.5)], 200.0), 2, 0.0, 200.0, 4.0, 5.0),
        "stepped plate": (fuse(K, box(K, 70, 90, 1.5), box(K, 60, 90, 3.0, (70, 0, 0))), 0, 0.0, 130.0, 4.0, 4.5),
        "pipe tee": (tee, 2, 0.0, 120.0, 3.5, 4.0),
        "pocketed panel": (panel, 0, 0.0, 180.0, 5.0, 6.0),
    }


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
@pytest.mark.slow
@pytest.mark.parametrize("name", ["tee panel", "bent sheet", "tapered tube", "flanged pipe", "half vessel", "hat", "stepped plate", "pipe tee", "pocketed panel"])
def test_ms4_shells_against_solids(name: str) -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import mesh_part
    from toporlogy.workflow.thin import shell_of
    shape, axis, root, tip, h, H = new_parts(occ())[name]
    p = cad_part(shape, name)

    def across(at: float) -> list[int]:
        return [f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and abs(f.centre[axis] - at) < 1e-9]
    ends = {k: "root" for k in across(root)}
    if name == "half vessel":
        ends |= {f.id: "inside" for f in p.faces if f.inside is False and f.kind in ("sphere", "cylinder")}
    elif name == "flanged pipe":
        ends |= {f.id: "rim" for f in p.faces if f.kind == "cylinder" and abs(f.form.radius - 60) < 1e-9}
    else:
        ends |= {k: "tip" for k in across(tip)}
    p = p.named(ends)
    s = shell_of(p, ALU, h).fix("root")
    m = ElasticModel(mesh_part(p, H).mesh, ALU).fix("root")
    far = {"flanged pipe": "rim"}.get(name, "tip")
    if name == "half vessel":
        s.press("inside", 0.5, "pressure").accelerate((0, 9810.0, 0), "gravity")
        m.pressure("inside", 0.5, case="pressure").gravity((0, 9810.0, 0), case="gravity")
    else:
        for i, c in enumerate("xyz"):
            s.push(far, np.eye(3)[i] * 100.0, c)
            m.force(far, np.eye(3)[i] * 100.0, case=c)
    a, b = s.solve(), static_solution(m)
    off = {}
    for c in a.cases:
        i, j = a.cases.index(c), b.cases.index(c)
        off[c] = float(a.F[:, i] @ a.U[:, i]) / float(b.F[:, j] @ b.U[:, j]) - 1
    off |= {f"f{i + 1}": x / y - 1 for i, (x, y) in enumerate(zip(s.modes(4)[0], m.modes(4)[0], strict=True))}
    print(name, "elements", s.mesh.ne, "cells", m.mesh.n_cells, {k: f"{v:+.2%}" for k, v in off.items()}, "rest", round(s.middle.rest, 4), s.middle.notes)
    assert s.mass / (ALU.rho * p.volume) == pytest.approx(1 - s.middle.rest, abs=0.005)
    assert max(abs(v) for v in off.values()) < 0.02, off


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
            assert np.abs(np.asarray(a) - np.asarray(b)).max() < 1e-7 * np.abs(np.asarray(b)).max()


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
    assert f[half, 0].sum() + 0.5 * np.abs(f[on, 0]).sum() == pytest.approx(0.8 * 2 * 28.5 * 100, rel=0.02)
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
