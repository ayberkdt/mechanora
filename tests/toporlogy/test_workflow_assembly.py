"""From an assembly to its vibration, each part reduced once (docs/foundations/prereg/GP_G8b_assembly_model.md)."""
from __future__ import annotations

from functools import cache
from typing import Any

import numpy as np
import pytest
from _cad_samples import box as block
from _cad_samples import cad_test, compound, fuse

from toporlogy.fem.mesh.model import Elastic

AL = Elastic(E=70e3, nu=0.33, rho=2.7e-9)
STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
pytestmark = [pytest.mark.gmsh]


def frame(turn: np.ndarray | None = None) -> Any:
    """A plate with two equal brackets."""
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part, placement
    K = occ()
    plate = cad_part(block(K, 120, 80, 6), "plate")
    side = next(f.id for f in plate.faces if f.kind == "plane" and abs(f.form.axis[0]) > 0.9 and f.centre[0] < 1e-6)
    parts = {"plate": plate.named({side: "seat"}), "bracket": cad_part(fuse(K, block(K, 30, 40, 5), block(K, 5, 40, 45)), "bracket")}
    return CadAssembly(parts, CadNode("frame", np.eye(4) if turn is None else turn, children=(
        CadNode("plate", part="plate"), CadNode("left", placement(t=(10, 20, 6.0)), "bracket"),
        CadNode("right", placement(np.diag([-1.0, -1.0, 1.0]), (110, 60, 6.0)), "bracket"))))


def joined(turn: np.ndarray | None = None, sizes: tuple[float, float] = (9.0, 7.0)) -> Any:
    from toporlogy.workflow.assembly_model import AssemblyModel
    m = AssemblyModel(frame(turn), {"plate": AL, "bracket": STEEL}, dict(zip(("plate", "bracket"), sizes, strict=True)))
    for c in m.candidates(0.1):
        m.glue(c)
    return m.fix("frame/plate", "seat")


@cache
def solved() -> Any:
    m = joined()
    return m, m.vibration(4000.0)


@cad_test
def test_av1_av2_av4_a_frame() -> None:
    m, v = solved()
    w = m.whole(len(v.low))
    print("low", v.low.round(3), "high", v.high.round(3), "whole", w.round(3), "sizes", [p.size for p in v.reduced.parts], "of", m.unknowns)
    assert len(v.low) >= 5 and np.all(w >= v.low * (1 - 1e-8)) and np.all(w <= v.high * (1 + 1e-8))
    assert ((v.high - v.low) / v.high).max() <= 1e-3
    assert len(v.reduced.parts) == 3 and v.reduced.parts[1] is v.reduced.parts[2] and not v.notes
    Q = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    T = np.eye(4)
    T[:3, :3], T[:3, 3] = Q * np.sign(np.linalg.det(Q)), (30, -50, 7)
    u = joined(T)
    assert np.abs(u.whole(5) / w[:5] - 1).max() < 1e-7


@cad_test
def test_av3_against_one_mesh(tmp_path: Any) -> None:
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.fem.mesh.cad import cad_mesh
    from toporlogy.fem.mesh.model import ElasticModel
    a = frame()
    whole = cad_part(compound(occ(), *(a.placed(i.path).shape for i in a.instances)), "whole")
    mesh, _ = cad_mesh(write_cad(whole, tmp_path / "whole.brep"), 5.0, "T10")                # cuts and joins the bodies
    mid = mesh.points[mesh.cells].mean(axis=1)
    mesh.cell_tags = (mid[:, 2] > 6.0).astype(np.int64)
    mesh.regions = {"plate": 0, "brackets": 1}
    m = ElasticModel(mesh, {"plate": AL, "brackets": STEEL})
    b = mesh.boundary_facets()
    m.fix(b[mesh.points[mesh.facet_nodes(b)[:, :3]].mean(axis=1)[:, 0] < 1e-9])
    one, parts = m.modes(5)[0], joined(sizes=(5.0, 5.0)).whole(5)
    print("one mesh", np.round(one, 2), "parts", parts.round(2), "off", np.round(parts / one - 1, 4))
    assert np.abs(parts / one - 1).max() < 0.015


@cad_test
def test_av5_shapes() -> None:
    from toporlogy.fem.interface_map import interface_map
    m, v = solved()
    for mode in range(3):
        for a, i, b, j in m.joints:
            x, y = m.paths.index(a), m.paths.index(b)
            T = interface_map("mortar", m._face(x, i), m._face(y, j))
            u, w = (v.shape(mode, p).reshape(-1) for p in (a, b))
            assert np.abs(u[T.given] - (T.T @ w)[T.given]).max() < 1e-8 * np.abs(u).max()
        mass = 0.0
        for p, i in zip(m.paths, m.instances, strict=True):
            u = (v.shape(mode, p) @ i.place[:3, :3]).reshape(-1)
            mass += float(u @ (m._structures[i.part].M @ u))
        assert mass == pytest.approx(1.0, rel=1e-8)


@cad_test
@pytest.mark.slow
def test_av1_a_box_of_ribs() -> None:
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part, placement
    from toporlogy.workflow.assembly_model import AssemblyModel
    K = occ()
    spar, rib = cad_part(block(K, 300, 4, 40), "spar"), cad_part(block(K, 3, 60, 40), "rib")
    whole = CadAssembly({"spar": spar, "rib": rib}, CadNode("box", children=(
        CadNode("front", placement(t=(0, -4.0, 0)), "spar"), CadNode("rear", placement(t=(0, 60.0, 0)), "spar"),
        *(CadNode(f"rib {k}", placement(t=(20.0 + 65 * k, 0, 0)), "rib") for k in range(5)))))
    m = AssemblyModel(whole, AL, {"spar": 14.0, "rib": 12.0})
    found = m.candidates(0.1)
    assert len(found) == 10 and all(c.kind == "plane on plane" and c.area == pytest.approx(120, rel=1e-6) for c in found)
    for c in found:
        m.glue(c)
    root = next(f.id for f in spar.faces if f.kind == "plane" and abs(f.form.axis[0]) > 0.9 and f.centre[0] < 1e-6)
    for s in ("box/front", "box/rear"):
        m.fix(s, root)
    v = m.vibration(600.0)
    w = m.whole(len(v.low))
    print("box", v.low.round(3), v.high.round(3), "whole", w.round(3), "unknowns", m.unknowns, "reduced", v.reduced.model.free.size)
    assert np.all(w >= v.low * (1 - 1e-8)) and np.all(w <= v.high * (1 + 1e-8)) and ((v.high - v.low) / v.high).max() <= 1e-3
    assert len({id(p) for p in v.reduced.parts}) == 2 and len(v.low) >= 4


@cad_test
def test_av6_nothing_by_itself() -> None:
    from toporlogy.workflow.assembly_model import AssemblyModel
    m = AssemblyModel(frame(), {"plate": AL, "bracket": STEEL}, {"plate": 20.0, "bracket": 15.0})
    found = m.candidates(0.1)
    assert len(found) == 2 and m.open == found and not m.joints
    with pytest.raises(ValueError, match="no part is joined or held"):
        m.vibration(100.0)
    m.glue(found[0])
    assert m.open == found[1:] and any("not decided, free of each other" in n for n in m.notes) and any("is joined to nothing" in n for n in m.notes)
    with pytest.raises(ValueError, match="no part at"):
        m.fix("frame/plat", 0)
    with pytest.raises(ValueError, match="no material for the part 'bracket'"):
        AssemblyModel(frame(), {"plate": AL}, 20.0)
    with pytest.raises(ValueError, match="no size for the part 'plate'"):
        AssemblyModel(frame(), AL, {"bracket": 15.0})
    with pytest.raises(ValueError, match="not glued to itself"):
        m.glue(("frame/plate", 0), ("frame/plate", 1))
