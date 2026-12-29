"""Parts of solid, thin and slender pieces (docs/foundations/prereg/GP_G6c_joined.md)."""
from __future__ import annotations

from math import pi
from typing import Any

import numpy as np
import pytest
from _cad_samples import box, cut, fuse, needs_cad, prism, rod
from _thin_parts import cone

from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.structure import check_structure, static_solution

STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
X, Y, Z = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)


def across(p: Any, axis: int, at: float) -> list[int]:
    return [f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and abs(f.centre[axis] - at) < 1e-6]


def quarter(K: Any) -> Any:
    """A block, and a bar of 8 x 10 bent by a quarter of a circle of 90."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt
    w = K.BRepBuilderAPI_MakePolygon()
    for y, z in ((-4, -5), (4, -5), (4, 5), (-4, 5)):
        w.Add(gp_Pnt(0.0, float(y), float(z)))
    w.Close()
    bend = BRepPrimAPI_MakeRevol(K.BRepBuilderAPI_MakeFace(w.Wire()).Face(), gp_Ax1(gp_Pnt(0, 0, 90), gp_Dir(0, -1, 0)), pi / 2).Shape()
    return fuse(K, box(K, 25, 30, 30, (-25, -15, -15)), bend)


def parts(K: Any) -> dict[str, tuple[Any, tuple[int, float], tuple[int, float], list[Any], tuple[str, ...], tuple[float, ...], float]]:
    """{name: (shape, root, tip, planes, kinds, sizes, size of the solid)}: none of them was used before."""
    i = [(0, 0), (40, 0), (40, 3), (21.5, 3), (21.5, 57), (40, 57), (40, 60), (0, 60), (0, 57), (18.5, 57), (18.5, 3), (0, 3)]
    return {
        "strap between lugs": (fuse(K, box(K, 25, 30, 20), box(K, 100, 30, 3, (25, 0, 8.5)), box(K, 25, 30, 20, (125, 0, 0))), (0, 0.0), (0, 150.0), [((34, 0, 0), X), ((116, 0, 0), X)], ("solid", "shell", "solid"), (5.0, 4.0, 5.0), 3.2),
        "block with two arms": (fuse(K, box(K, 40, 40, 30), box(K, 90, 40, 3, (40, 0, 13.5)), box(K, 10, 120, 10, (15, 40, 10))), (2, 0.0), (0, 130.0), [((50, 0, 0), X), ((0, 55, 0), Y)], ("solid", "beam", "shell"), (5.0, 20.0, 5.0), 3.6),
        "I beam": (prism(K, i, 900.0), (2, 0.0), (2, 900.0), [((0, 0, 180.0), Z)], ("shell", "beam"), (6.0, 60.0), 5.5),
        "portal": (fuse(K, box(K, 25, 90, 25), box(K, 200, 10, 12, (25, 5, 6)), box(K, 200, 10, 12, (25, 75, 6)), box(K, 25, 90, 25, (225, 0, 0))), (0, 0.0), (0, 250.0), [((40, 0, 0), X), ((210, 0, 0), X)], ("solid", "beam", "beam", "solid"), (6.0, 30.0, 30.0, 6.0), 4.5),
        "pipe in a hub": (cut(K, fuse(K, rod(K, 45.0, 15.0), rod(K, 25.0, 115.0)), rod(K, 23.0, 130.0, (0, 0, -5))), (2, 0.0), (2, 115.0), [((0, 0, 24.0), Z)], ("solid", "shell"), (3.5, 4.0), 3.2),
        "bent bar on a block": (quarter(K), (0, -25.0), (2, 90.0), [((12, 0, 0), X)], ("solid", "beam"), (4.0, 12.0), 3.6),
    }


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
@pytest.mark.slow
@pytest.mark.parametrize("name", ["strap between lugs", "block with two arms", pytest.param("I beam", marks=pytest.mark.xfail(
    strict=True, raises=AssertionError, reason="GP_G6c JS5 missed: a mode that twists the open section is 12 % low, because the frame has no warping")), "portal", "pipe in a hub", "bent bar on a block"])
def test_js5_mixed_parts_against_solids(name: str) -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.pieces import cut_into_pieces
    from toporlogy.workflow.meshing import mesh_part
    from toporlogy.workflow.mixed import MixedPart
    shape, root, tip, planes, kinds, sizes, H = parts(occ())[name]
    p = cad_part(shape, name)
    p = p.named({across(p, *root)[0]: "root", across(p, *tip)[-1]: "tip"})
    c = cut_into_pieces(p, planes)
    kinds_ = kinds
    if name == "block with two arms":                                             # pieces come in the order along x
        kinds_ = tuple("shell" if q.volume < 11000 and q.box[1][0] > 100 else "beam" if q.box[1][1] > 100 else "solid" for q in c.pieces)
        sizes = tuple({"solid": 5.0, "beam": 20.0, "shell": 5.0}[k] for k in kinds_)
    m = MixedPart(c, STEEL, kinds_, sizes).fix("root")
    q = ElasticModel(mesh_part(p, H).mesh, STEEL).fix("root")
    for i, k in enumerate("xyz"):
        m.push("tip", np.eye(3)[i] * 100.0, k)
        q.force("tip", np.eye(3)[i] * 100.0, case=k)
    laws = check_structure(m.structure)
    a, b = m.solve(), static_solution(q, "direct")
    off = {}
    for k in "xyz":
        i, j = a.cases.index(k), b.cases.index(k)
        off[k] = float(a.F[:, i] @ a.U[:, i]) / float(b.F[:, j] @ b.U[:, j]) - 1
    off |= {f"f{i + 1}": x / y - 1 for i, (x, y) in enumerate(zip(m.modes(4)[0], q.modes(4)[0], strict=True))}
    print(name, "unknowns", m.unknowns, "against", q.n_total, {k: f"{v:+.2%}" for k, v in off.items()}, m.notes)
    if any(v.ok is False for v in laws.values()):
        raise RuntimeError(str(laws))
    assert max(abs(v) for v in off.values()) < 0.01, off


@needs_cad
@pytest.mark.cad
def test_js7_pieces_of_a_part() -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part, placement
    from toporlogy.cad.pieces import cut_into_pieces
    K, rng = occ(), np.random.default_rng(21)
    shapes = [(box(K, 90, 40, 30), [((30, 0, 0), X), ((60, 0, 0), (1, 0.2, 0.1))], 3), (cut(K, rod(K, 30.0, 100.0), rod(K, 26.0, 100.0)), [((0, 0, 40), Z), ((0, 0, 0), X)], 4),
              (cut(K, cone(K, 30.0, 15.0, 60.0), rod(K, 6.0, 60.0)), [((0, 0, 20), (0.1, 0, 1))], 2), (cut(K, box(K, 80, 50, 10), rod(K, 8.0, 30.0, (40, 25, -5))), [((40, 0, 0), X)], 2)]
    for shape, planes, n in shapes:
        q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
        R, t = q * np.sign(np.linalg.det(q)), rng.uniform(-50, 50, 3)
        p = cad_part(shape, "p").moved(placement(R, t))
        p = p.named({f.id: f"face {f.id}" for f in p.faces})
        before = p.fingerprint
        c = cut_into_pieces(p, [(R @ np.array(o, float) + t, R @ np.array(d, float)) for o, d in planes])
        assert len(c.pieces) == n and p.fingerprint == before
        assert sum(q.volume for q in c.pieces) == pytest.approx(p.volume, rel=1e-9)
        for f, at in zip(p.faces, c.images, strict=True):
            assert sum(c.pieces[i].faces[k].area for i, k in at) == pytest.approx(f.area, rel=1e-9)
            for i in {i for i, _ in at}:
                own = [k for j, k in at if j == i]
                if len(own) == 1:
                    assert c.pieces[i].faces[own[0]].name == f"face {f.id}"
        for i, a, j, b in c.cuts:
            one, two = c.pieces[i].faces[a], c.pieces[j].faces[b]
            assert one.area == pytest.approx(two.area, rel=1e-12) and np.allclose(one.centre, two.centre)
        used = sum(c.pieces[i].faces[a].area for i, a, _, _ in c.cuts)
        surface = sum(f.area for q in c.pieces for f in q.faces)
        assert surface == pytest.approx(sum(f.area for f in p.faces) + 2 * used, rel=1e-9)


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
def test_js8_pieces_that_do_not_fit() -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.pieces import cut_into_pieces
    from toporlogy.workflow.mixed import MixedPart
    p = cad_part(box(occ(), 100, 10, 10), "bar")
    c = cut_into_pieces(p, [((50, 0, 0), X)])
    with pytest.raises(ValueError, match="both of the kind solid"):
        MixedPart(c, STEEL, ("solid", "solid"), (5.0, 5.0))
    with pytest.raises(ValueError, match="a size and a kind"):
        MixedPart(c, STEEL, ("solid", "plate"), (5.0, 5.0))
    m = MixedPart(c, STEEL, ("solid", "beam"), (5.0, 25.0))
    with pytest.raises(ValueError, match="has no face"):
        m.fix("root")
    side = next(f.id for f in p.faces if abs(f.form.axis[2]) > 0.5)
    with pytest.raises(ValueError, match="no end of it"):
        m.push(side, (0, 0, 1.0))
    with pytest.raises(ValueError, match="at least one plane"):
        cut_into_pieces(p, [])
