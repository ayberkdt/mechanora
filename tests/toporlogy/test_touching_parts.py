"""Parts of an assembly that touch and bolts that are tightened (docs/foundations/prereg/GP_G17c_touching_parts.md)."""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _cad_samples import box as block
from _cad_samples import cad_test, cut, fuse, rod

from toporlogy.fem.mesh.model import Elastic

STEEL = Elastic(E=205e3, nu=0.3, rho=7.85e-9)
SOFT = Elastic(E=70e3, nu=0.0, rho=2.7e-9)
pytestmark = [pytest.mark.gmsh]


def assembly(parts: dict[str, Any], places: list[tuple[str, str, Any]]) -> Any:
    """``places``: (name of the instance, part, 4 x 4 or a shift)."""
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.model import placement
    return CadAssembly(parts, CadNode("j", np.eye(4), children=tuple(
        CadNode(n, np.asarray(t, float) if np.ndim(t) == 2 else placement(t=t), p) for n, p, t in places)))


def at(part: Any, axis: int, value: float) -> int:
    return next(f.id for f in part.faces if f.kind == "plane" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and
                abs(f.centre[axis] - value) < 1e-9)


@cad_test
def test_two_blocks_pressed() -> None:
    """TP1"""
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.touching_parts import touching_parts
    K = occ()
    low, high = cad_part(block(K, 20, 20, 10), "low"), cad_part(block(K, 20, 20, 8), "high")
    a = assembly({"low": low, "high": high}, [("low", "low", (0, 0, 0)), ("high", "high", (0, 0, 10))])
    found = contact_candidates(a, 0.1)
    assert len(found) == 1
    t = touching_parts(a, {"low": SOFT, "high": Elastic(210e3, 0.0)}, {"low": 7.0, "high": 5.0}, {"seam": found[0]}, friction=0.2, found=found)
    foot, top = t.face("j/low", at(low, 2, 0.0)), t.face("j/high", at(high, 2, 8.0))
    t.model.fix(foot).pressure(top, 30.0, case="press").traction(top, (3.0, 0.0, 0.0), case="aside")
    s = t.model.solve().combined({"both": {"press": 1, "aside": 1}})
    seam = s.touch["press"]["seam"]
    assert abs(seam.force[2]) == pytest.approx(30.0 * 400, rel=1e-9) and seam.closed and not t.notes
    X = t.mesh.points[:, 2]
    np.testing.assert_allclose(s.displacement("press")[:, 2], -30 * (np.minimum(X, 10) / 70e3 + np.maximum(X - 10, 0) / 210e3), atol=1e-12)
    assert abs(s.touch["both"]["seam"].force[0]) == pytest.approx(3.0 * 400, rel=1e-9)                        # sticks: 0.1 < 0.2
    lone = touching_parts(a, SOFT, 9.0, {}, found=found)
    assert len(lone.left) == 1 and "not decided" in lone.notes[0]
    glued = touching_parts(a, SOFT, 9.0, {}, glued={"seam": found[0]})
    glued.model.fix(glued.face("j/low", at(low, 2, 0.0))).pressure(glued.face("j/high", at(high, 2, 8.0)), -30.0)
    assert glued.model.solve().displacement()[:, 2].max() == pytest.approx(30 * 18 / 70e3, rel=1e-9)
    for bad, word in (({"touch": {"x": found[0]}, "glued": {"x": found[0]}}, "twice"), ({"touch": {"x": found[0]}, "friction": {}}, "friction")):
        with pytest.raises(ValueError, match=word):
            touching_parts(a, SOFT, 9.0, **bad)
    with pytest.raises(ValueError, match="material"):
        touching_parts(a, {"low": SOFT}, 9.0, {})


@cad_test
def test_a_tightened_bolt_against_the_body_of_revolution(tmp_path: Path) -> None:
    """TP2: demonstrator E of the foundation plan as a drawing, two round plates of 24 x 12 with holes of 5.5 on a bolt
    of 5; without friction, since both meshes can be finer then."""
    from toporlogy.cad.contacts import contact_candidates, pin_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.touching_parts import touching_parts
    K = occ()
    plate = cad_part(cut(K, rod(K, 24, 12), rod(K, 5.5, 14, (0, 0, -1))), "plate")
    bolt = cad_part(fuse(K, rod(K, 5, 24), rod(K, 8.5, 8, (0, 0, 24)), rod(K, 8.5, 8, (0, 0, -8))), "bolt")
    a = assembly({"plate": plate, "bolt": bolt}, [("under", "plate", (0, 0, 0)), ("over", "plate", (0, 0, 12)), ("bolt", "bolt", (0, 0, 0))])
    found = contact_candidates(a, 0.6)
    pins = pin_candidates(a, found)
    flat = [c for c in found if c.kind == "plane on plane"]
    assert len(pins) == 1 and len(pins[0].head) == 2 and len(flat) == 3
    names = {("plates" if "bolt" not in "".join(c.parts) else "head" if c.place[2] > 12 else "nut"): c for c in flat}
    t = touching_parts(a, STEEL, {"plate": 4.0, "bolt": 2.4}, names, {"screw": pins[0]}, 0.0, found=found)
    rim = next(f.id for f in plate.faces if f.kind == "cylinder" and f.inside)
    side = max((f for f in bolt.faces if f.kind == "cylinder"), key=lambda f: (f.form.radius, f.centre[2])).id
    X = t.mesh.points
    for path, face, r in (("j/under", rim, 24), ("j/over", rim, 24), ("j/bolt", side, 8.5)):                  # no motion as a whole
        on = t.model.nodes(t.face(path, face))
        for way, c in (((r, 0), "y"), ((-r, 0), "y"), ((0, r), "x")):
            t.model.fix(np.array([on[np.linalg.norm(X[on][:, :2] - way, axis=1).argmin()]]), c)
    t.model.fix(t.face("j/under", rim), "z")
    t.tighten("screw", 18000.0)
    t.model.force(t.face("j/over", rim), (0, 0, 13500.0), case="pull")
    s = t.model.solve().combined({"pulled": {"tighten": 1, "pull": 1}})
    b = s.bolt("screw", "tighten")
    assert b["tension"] == pytest.approx(18000.0, rel=1e-9)
    for name in names:
        assert abs(s.touch["tighten"][name].force[2]) == pytest.approx(18000.0, rel=1e-6)
    assert max(s.balance("pulled")[k] for k in ("force error", "moment error")) < 1e-8
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples" / "demonstrators"))
    import e_bolted_connection as E
    from common import Demonstrator
    P = Demonstrator("e_bolted_connection", True, tmp_path).part
    r = E.calculated(E.joint(P, 0.8, friction=0.0))
    flat = r.bolt("screw", "tighten")["shortening"], r.bolt("screw", "pull 0.75")["tension"]
    print("shortening", b["shortening"], flat[0], "tension pulled", s.bolt("screw", "pulled")["tension"], flat[1])
    assert abs(b["shortening"]) == pytest.approx(abs(flat[0]), rel=0.05)
    assert s.bolt("screw", "pulled")["tension"] - 18000.0 == pytest.approx(flat[1] - 18000.0, rel=0.05)
    assert sum("shaft in bore" in q for q in t.notes) == 2


@cad_test
def test_two_places_of_one_bolt() -> None:
    """TP3, TP4"""
    from toporlogy.cad.contacts import contact_candidates, pin_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import SizeRule
    from toporlogy.workflow.touching_parts import touching_parts
    K = occ()
    plate = cad_part(cut(K, block(K, 80, 40, 10), *(rod(K, 4.4, 12, (x, 20, -1)) for x in (20, 60))), "plate")
    bolt = cad_part(fuse(K, rod(K, 4, 20), rod(K, 7, 6, (0, 0, 20)), rod(K, 7, 6, (0, 0, -6))), "bolt")
    down = np.diag([1.0, -1.0, -1.0, 1.0])
    down[:3, 3] = (60, 20, 20)                                                           # the second one stands on its head
    a = assembly({"plate": plate, "bolt": bolt}, [("low", "plate", (0, 0, 0)), ("high", "plate", (0, 0, 10)), ("one", "bolt", (20, 20, 0)), ("two", "bolt", down)])
    found = contact_candidates(a, 0.5)
    pins = {p.pin: p for p in pin_candidates(a, found)}
    assert set(pins) == {"j/one", "j/two"}
    touch = {f"seat {i}": c for i, c in enumerate(c for c in found if c.kind == "plane on plane")}
    t = touching_parts(a, STEEL, {"plate": 9.0, "bolt": 4.0}, touch, {"one": pins["j/one"], "two": pins["j/two"]}, 0.2, found=found)
    assert len(t.meshes) == 2 and set(t.mesh.regions) == {"j/low", "j/high", "j/one", "j/two"}
    t.model.fix(t.face("j/low", at(plate, 0, 0.0))).fix(t.face("j/low", at(plate, 0, 80.0)))
    t.tighten("one", 8000.0)
    t.tighten("two", 8000.0)
    s = t.model.solve()
    A, B = s.bolt("one"), s.bolt("two")
    print({k: (A[k], B[k]) for k in A})
    assert A["tension"] == pytest.approx(8000.0, rel=1e-9) and B["tension"] == pytest.approx(8000.0, rel=1e-9)
    assert abs(A["shortening"]) == pytest.approx(abs(B["shortening"]), rel=0.02)                  # meshes are not mirrored
    with pytest.raises(ValueError, match="no bolt"):
        t.tighten("three", 1.0)
    with pytest.raises(ValueError, match="is a bolt already"):
        touching_parts(a, STEEL, 6.0, {}, {"one": pins["j/one"], "again": pins["j/one"]})
    with pytest.raises(ValueError, match="cut as a bolt"):
        touching_parts(a, STEEL, 6.0, {}, {"one": pins["j/one"]}, plans={"bolt": (SizeRule((0,), 1.0, "thread"),)})
    loose = touching_parts(a, STEEL, 8.0, {}, {"one": pins["j/one"]})
    assert "two halves" in loose.notes[-1]


@cad_test
def test_smaller_cells_at_faces() -> None:
    """TP5"""
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import SizeRule
    from toporlogy.workflow.touching_parts import touching_parts
    K = occ()
    low, high = cad_part(block(K, 20, 20, 10), "low"), cad_part(block(K, 20, 20, 8), "high")
    a = assembly({"low": low, "high": high}, [("low", "low", (0, 0, 0)), ("high", "high", (0, 0, 10))])
    found = contact_candidates(a, 0.1)
    side = at(low, 0, 20.0) if any(abs(f.centre[0] - 20.0) < 1e-9 for f in low.faces) else at(low, 0, 10.0)
    sizes = {"low": 7.0, "high": 5.0}
    plain = touching_parts(a, SOFT, sizes, {"seam": found[0]}, friction=0.2)
    fine = touching_parts(a, SOFT, sizes, {"seam": found[0]}, friction=0.2, plans={"low": (SizeRule((side,), 2.0, "looked at"),)})
    area = [t.model.problem.facet_geometry(t.mesh.facet_sets[t.face("j/low", side)])[0].dS.sum(axis=1).max() for t in (plain, fine)]
    assert area[1] < 0.5 * 2.6 ** 2 < area[0] and fine.meshes["high"].mesh.n_cells == plain.meshes["high"].mesh.n_cells
    fine.model.fix(fine.face("j/low", at(low, 2, 0.0))).pressure(fine.face("j/high", at(high, 2, 8.0)), 30.0)
    np.testing.assert_allclose(fine.model.solve().displacement()[:, 2], -30 * fine.mesh.points[:, 2] / 70e3, atol=1e-12)
    with pytest.raises(ValueError, match="no part"):
        touching_parts(a, SOFT, sizes, {}, plans={"middle": ()})


@cad_test
def test_a_pin_without_seats_is_no_bolt() -> None:
    """TP4"""
    from toporlogy.cad.contacts import contact_candidates, pin_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.touching_parts import touching_parts
    K = occ()
    ear = cad_part(cut(K, block(K, 20, 20, 6), rod(K, 4.1, 8, (10, 10, -1))), "ear")
    pin = cad_part(rod(K, 4, 24), "pin")
    a = assembly({"ear": ear, "pin": pin}, [("a", "ear", (0, 0, 2)), ("b", "ear", (0, 0, 12)), ("pin", "pin", (10, 10, 0))])
    pins = pin_candidates(a, contact_candidates(a, 0.3))
    assert len(pins) == 1 and not pins[0].head
    with pytest.raises(ValueError, match="seat at both ends"):
        touching_parts(a, STEEL, 4.0, {}, {"pin": pins[0]})
