"""Layers of a panel, found in its assembly (docs/foundations/prereg/GP_G17e_stacks.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
from _cad_samples import box, cad_test, prism


def together(parts: dict[str, Any], places: list[tuple[str, str, Any]], turn: np.ndarray | None = None) -> Any:
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.model import placement
    return CadAssembly(parts, CadNode("p", np.eye(4) if turn is None else turn, children=tuple(
        CadNode(n, placement(t=t), p) for n, p, t in places)))


def stacks(a: Any) -> Any:
    from toporlogy.cad.contacts import contact_candidates, stack_candidates
    return stack_candidates(a, contact_candidates(a, 0.05))


def plate(t: float, name: str, a: float = 60.0, b: float = 40.0) -> Any:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    return cad_part(box(occ(), a, b, t), name)


@cad_test
def test_five_plates_in_any_order() -> None:
    """SK1"""
    t = {"skin": 1.2, "foam": 14.0, "film": 0.3, "back": 2.0}
    parts = {k: plate(v, k) for k, v in t.items()}
    row = ["skin", "film", "foam", "film", "back"]
    z = np.cumsum([0.0, *(t[k] for k in row)])
    places = [(f"{i}{k}", k, (3.0, 5.0, z[i])) for i, k in enumerate(row)]
    rng = np.random.default_rng(4)
    for _ in range(3):
        Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        T = np.eye(4)
        T[:3, :3], T[:3, 3] = Q * np.sign(np.linalg.det(Q)), rng.normal(size=3) * 50
        got = stacks(together(parts, [places[k] for k in rng.permutation(5)], T))
        assert len(got) == 1
        s = got[0]
        flip = float(s.axis @ T[:3, 2]) < 0
        order = [p.partition("/")[2][1:] for p in s.parts]
        assert (order[::-1] if flip else order) == row and abs(abs(float(s.axis @ T[:3, 2])) - 1) < 1e-9
        np.testing.assert_allclose(s.thickness, [t[k] for k in order], rtol=1e-9)
        assert len(s.joints) == 4 and s.outer[0][0] == s.parts[0] and s.outer[1][0] == s.parts[-1]
        assert not {s.outer[0], s.outer[1]} & {(p, f) for c in s.joints for p, f in zip(c.parts, c.faces, strict=True)}


@cad_test
def test_what_is_no_stack() -> None:
    """SK2"""
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    a, b = plate(2.0, "a"), plate(3.0, "b")
    small = plate(2.0, "small", 50.0)
    assert len(stacks(together({"a": a, "b": b}, [("1", "a", (0, 0, 0)), ("2", "b", (0, 0, 2))]))) == 1
    assert not stacks(together({"a": a, "small": small}, [("1", "a", (0, 0, 0)), ("2", "small", (0, 0, 2))]))
    assert not stacks(together({"a": a, "b": b}, [("1", "a", (0, 0, 0)), ("2", "b", (0, 0, 2.01))]))
    assert not stacks(together({"a": a, "b": b}, [("1", "a", (0, 0, 0)), ("2", "b", (4, 0, 2))]))
    under = cad_part(box(occ(), 60, 2, 40), "under")
    for far, n in ((3.0, 1), (5.0, 0)):                                                                              # a plate, a wedge
        upper = cad_part(prism(occ(), [(0, 0), (60, 0), (60, far), (0, 3)], 40.0), "upper")
        assert len(stacks(together({"under": under, "upper": upper}, [("1", "under", (0, 0, 0)), ("2", "upper", (0, 2, 0))]))) == n
    side = plate(3.0, "side", 30.0)
    got = stacks(together({"a": a, "b": b, "side": side}, [("1", "a", (0, 0, 0)), ("2", "b", (0, 0, 2)), ("3", "a", (0, 0, 5)), ("4", "side", (60, 0, 2))]))
    assert [len(s.parts) for s in got] == [3]


@cad_test
def test_two_sandwiches() -> None:
    """SK3"""
    f, c = plate(1.0, "face"), plate(10.0, "core")
    places = [(f"{k}{i}", p, (100.0 * i, 0, z)) for i in (0, 1) for k, p, z in (("low", "face", 0), ("core", "core", 1), ("high", "face", 11))]
    got = stacks(together({"face": f, "core": c}, places))
    assert len(got) == 2 and all(len(s.parts) == 3 and np.allclose(s.thickness, [1, 10, 1], atol=1e-9) for s in got)
    assert not {p for p in got[0].parts} & {p for p in got[1].parts}
