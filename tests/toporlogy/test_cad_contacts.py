"""Assemblies, their mass, and which faces may touch (docs/foundations/prereg/GP_G8a_candidates.md)."""
from __future__ import annotations

import math
import time
from typing import Any

import numpy as np
import pytest
from _cad_samples import box as block
from _cad_samples import cad_test, cut, fuse, rod


def turned(rng: Any, shift: float = 50.0) -> np.ndarray:
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    T = np.eye(4)
    T[:3, :3] = Q * np.sign(np.linalg.det(Q))
    T[:3, 3] = rng.uniform(-shift, shift, 3)
    return T


@cad_test
def test_as1_mass_of_nested_assemblies() -> None:
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K, rng = occ(), np.random.default_rng(8)
    a, b, c, r, h = 12.0, 7.0, 3.0, 2.5, 20.0
    parts = {"block": cad_part(block(K, a, b, c), "block"), "rod": cad_part(rod(K, r, h), "rod")}
    rho = {"block": 7.85e-9, "rod": 2.7e-9}
    own = {"block": (rho["block"] * a * b * c, np.array([a, b, c]) / 2, np.diag([b * b + c * c, a * a + c * c, a * a + b * b]) / 12),
           "rod": (rho["rod"] * math.pi * r * r * h, np.array([0, 0, h / 2]), np.diag([(3 * r * r + h * h) / 12, (3 * r * r + h * h) / 12, r * r / 2]))}
    for _ in range(20):
        leaves: list[tuple[str, np.ndarray]] = []

        def group(depth: int, T: np.ndarray, leaves: list[tuple[str, np.ndarray]] = leaves) -> CadNode:
            P = turned(rng, 30)
            if depth == 0:
                name = ["block", "rod"][int(rng.integers(2))]
                leaves.append((name, T @ P))
                return CadNode(name, P, name)
            return CadNode(f"group {depth}", P, children=tuple(group(depth - 1, T @ P) for _ in range(int(rng.integers(2, 4)))))
        whole = CadAssembly(parts, group(3, np.eye(4)))
        assert [i.part for i in whole.instances] == [n for n, _ in leaves] and whole.levels == 4
        assert all(np.abs(i.place - T).max() < 1e-12 for i, (_, T) in zip(whole.instances, leaves, strict=True))
        m = sum(own[n][0] for n, _ in leaves)
        g = sum(own[n][0] * (T[:3, :3] @ own[n][1] + T[:3, 3]) for n, T in leaves) / m
        J = np.zeros((3, 3))
        for n, T in leaves:
            mass, middle, unit = own[n]
            d = T[:3, :3] @ middle + T[:3, 3] - g
            J += mass * (T[:3, :3] @ unit @ T[:3, :3].T + (d @ d) * np.eye(3) - np.outer(d, d))
        got = whole.mass(rho)
        assert got.mass == pytest.approx(m, rel=1e-9) and np.abs(got.centre - g).max() < 1e-9 * 50
        assert np.abs(got.inertia - J).max() < 1e-9 * np.abs(J).max()
        assert set(whole.parts) == {"block", "rod"} and sum(whole.used.values()) == len(leaves)
    with pytest.raises(KeyError, match="no density for"):
        whole.mass({"block": 1.0})


def two(a: Any, b: Any, T: np.ndarray) -> Any:
    """Two parts in one place, the whole turned by T."""
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.model import cad_part
    return CadAssembly({"a": cad_part(a, "a"), "b": cad_part(b, "b")}, CadNode("whole", T, children=(CadNode("a", part="a"), CadNode("b", part="b"))))


@cad_test
def test_cc1_blocks() -> None:
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    K, rng = occ(), np.random.default_rng(21)
    for k in range(60):
        g = 0.0 if k % 3 == 0 else float(rng.uniform(-0.3, 0.4))
        s, u, v = rng.uniform(5, 20, 3), rng.uniform(-4, 4, 2), rng.uniform(5, 20, 3)
        whole = two(block(K, *s), block(K, *v, (u[0], u[1], s[2] + g)), turned(rng))
        shared = [min(s[i], u[i] + v[i]) - max(0.0, u[i]) for i in (0, 1)]
        found = [c for c in contact_candidates(whole, 0.5) if c.kind == "plane on plane" and abs(c.normal @ (whole.root.place[:3, 2])) > 0.999]
        assert len(found) == 1, (k, g, [str(c) for c in found])
        c = found[0]
        assert abs(c.gap - g) < 1e-9 and c.exact and c.parts == ("whole/a", "whole/b")
        assert c.area == pytest.approx(shared[0] * shared[1], rel=1e-6)
        assert c.normal @ whole.root.place[:3, 2] == pytest.approx(1.0, abs=1e-9)
        assert c.overlap == pytest.approx(max(0.0, -g) * shared[0] * shared[1], rel=1e-6, abs=1e-6)
        assert ("overlap in the drawing" in c.may_be) == (g < 0) and ("bonded" in c.may_be) == (g == 0)
        # sides that stick into each other look at each other, too; nothing else is there
        rest = [q for q in contact_candidates(whole, 0.5) if q is not c and q.faces != c.faces]
        assert all(q.gap < 0.5 for q in rest) and (g < 0 or not rest)


@cad_test
def test_cc2_shafts() -> None:
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    K, rng = occ(), np.random.default_rng(5)
    off = []
    for k in range(40):
        r, play = float(rng.uniform(4, 9)), float(rng.uniform(-0.05, 0.2))
        e = 0.0 if k % 2 else float(rng.uniform(0, 0.8)) * abs(play)
        L, z = float(rng.uniform(8, 20)), float(rng.uniform(-6, 6))
        whole = two(rod(K, r, 25, (e, 0, 0)), cut(K, block(K, 40, 40, L, (-20, -20, z)), rod(K, r + play, L + 2, (0, 0, z - 1))), turned(rng))
        found = [c for c in contact_candidates(whole, 0.3) if c.kind == "shaft in bore"]
        assert len(found) == 1
        c = found[0]
        assert abs(c.gap - (play - e)) < 1e-9, (play, e, c.gap)
        length = min(25.0, z + L) - max(0.0, z)
        area = 2 * math.pi * r * length
        smaller = min(2 * math.pi * r * 25, 2 * math.pi * (r + play) * L)
        off.append((c.area - area * (1 if smaller == 2 * math.pi * r * 25 else (r + play) / r)) / c.area_error)
        assert ("press fit" in c.may_be) == (play - e < -1e-6)
    print("areas off, in standard errors", np.round(np.sort(off), 1))
    assert np.abs(off).max() < 4


@cad_test
def test_cc3_a_bolted_joint() -> None:
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.contacts import contact_candidates, pin_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part, placement
    K = occ()
    plate = cad_part(cut(K, block(K, 40, 30, 6), rod(K, 4.5, 6, (20, 15, 0))), "plate")
    bolt = cad_part(fuse(K, rod(K, 4, 22), rod(K, 6.5, 4, (0, 0, 22))), "bolt")
    nut = cad_part(cut(K, rod(K, 7, 5), rod(K, 4, 5)), "nut")
    whole = CadAssembly({"plate": plate, "bolt": bolt, "nut": nut}, CadNode("joint", children=(
        CadNode("low", part="plate"), CadNode("high", placement(t=(0, 0, 6.0)), "plate"),
        CadNode("bolt", placement(t=(20, 15, -10.0)), "bolt"), CadNode("nut", placement(t=(20, 15, -5.0)), "nut"))))
    found = contact_candidates(whole, 0.6)
    print("\n".join(map(str, found)))
    seen = {(c.parts[0].split("/")[1], c.parts[1].split("/")[1], c.kind): c for c in found}
    assert len(seen) == len(found) and set(seen) == {
        ("low", "high", "plane on plane"), ("low", "bolt", "shaft in bore"), ("high", "bolt", "shaft in bore"),
        ("high", "bolt", "plane on plane"), ("low", "nut", "plane on plane"), ("bolt", "nut", "shaft in bore")}
    hole = math.pi * 4.5 ** 2
    assert seen["low", "high", "plane on plane"].area == pytest.approx(1200 - hole, rel=1e-6)
    assert seen["high", "bolt", "plane on plane"].area == pytest.approx(math.pi * 6.5 ** 2 - hole, rel=1e-6)
    assert seen["low", "nut", "plane on plane"].area == pytest.approx(math.pi * 49 - hole, rel=1e-6)
    assert abs(seen["low", "bolt", "shaft in bore"].gap - 0.5) < 1e-9 and abs(seen["bolt", "nut", "shaft in bore"].gap) < 1e-9
    pins = pin_candidates(whole, found)
    assert len(pins) == 1 and pins[0].pin == "joint/bolt" and [h[0] for h in pins[0].holes] == ["joint/nut", "joint/low", "joint/high"]
    assert pins[0].head and pins[0].may_be == ("bolt", "rivet") and pins[0].radius == 4.0


@cad_test
def test_cc4_points_and_lines() -> None:
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    K, rng = occ(), np.random.default_rng(2)
    for g in (0.0, 0.07, 0.31):
        ball = K.BRepPrimAPI_MakeSphere(K.gp_Pnt(20, 15, 8 + 5 + g), 5.0).Shape()
        found = contact_candidates(two(block(K, 40, 30, 8), ball, turned(rng)), 0.4)
        assert len(found) == 1 and abs(found[0].gap - g) < 1e-9 and found[0].kind in ("point", "surface on surface"), [str(c) for c in found]
        found = contact_candidates(two(block(K, 40, 30, 8), rod(K, 5, 20, (10, 15, 13 + g), (1, 0, 0)), turned(rng)), 0.4)
        assert len(found) == 1 and abs(found[0].gap - g) < 1e-9 and found[0].kind == "line", [str(c) for c in found]
        # what is near is a strip beside the line, and no more is claimed
        wide = 2 * math.sqrt(2 * 5 * max(0.4 - g, 0))
        assert found[0].area <= 1.3 * 20 * wide + 4 * found[0].area_error


@cad_test
def test_cc5_nothing_is_invented() -> None:
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    K = occ()
    side = contact_candidates(two(block(K, 10, 10, 5), block(K, 10, 10, 5, (10.2, 0, 0)), np.eye(4)), 0.3)
    assert len(side) == 1 and side[0].kind == "plane on plane" and abs(side[0].gap - 0.2) < 1e-9                      # the two ends only
    edge = contact_candidates(two(block(K, 10, 10, 5), block(K, 10, 10, 5, (10, 0, 5)), np.eye(4)), 0.3)
    assert not edge, [str(c) for c in edge]
    assert not contact_candidates(two(block(K, 10, 10, 5), block(K, 10, 10, 5, (0, 0, 5.4)), np.eye(4)), 0.3)
    with pytest.raises(ValueError, match="above 0"):
        contact_candidates(two(block(K, 1, 1, 1), block(K, 1, 1, 1), np.eye(4)), 0.0)


@cad_test
def test_cc6_the_sweep() -> None:
    from toporlogy.cad.contacts import _boxes_near
    rng = np.random.default_rng(3)
    lo = rng.uniform(0, 100, (300, 3))
    B = np.stack([lo, lo + rng.uniform(1, 12, (300, 3))], axis=1)
    away = np.maximum(np.maximum(B[:, None, 0] - B[None, :, 1], B[None, :, 0] - B[:, None, 1]), 0.0)
    want = {(i, j) for i, j in zip(*np.nonzero(np.linalg.norm(away, axis=2) <= 0.7), strict=True) if i < j}
    assert set(_boxes_near(B, 0.7)) == want and len(want) > 100


@cad_test
def test_cc_many_parts() -> None:
    """A wall of 8 × 8 bricks: every joint between neighbours, and the time."""
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part, placement
    K = occ()
    brick = cad_part(block(K, 20, 10, 6), "brick")
    whole = CadAssembly({"brick": brick}, CadNode("wall", children=tuple(CadNode(f"{i} {j}", placement(t=(20.1 * i, 0, 6.0 * j)), "brick") for i in range(8) for j in range(8))))
    t = time.perf_counter()
    found = contact_candidates(whole, 0.2)
    print(len(found), "candidates between 64 bricks in", round(time.perf_counter() - t, 2), "s")
    assert sum(c.gap == pytest.approx(0.1, abs=1e-9) for c in found) == 7 * 8 and sum(abs(c.gap) < 1e-9 for c in found) == 8 * 7
    assert len(found) == 112


@cad_test
def test_cc7_a_face_without_triangles(monkeypatch: pytest.MonkeyPatch) -> None:
    """CC7: such a face, in a drawing of others, ended the whole search (found by GP_G15a). And the places of a part are made once."""
    from dataclasses import replace

    from _cad_samples import box
    from toporlogy.cad import contacts, walls
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    p = cad_part(box(K, 10, 8, 6), "block")
    whole = walls.places_on(p, 50)
    real = walls.triangles_of

    def without(part: Any, *a: Any, **k: Any) -> Any:
        t = real(part, *a, **k)
        keep = t.face != 2
        return replace(t, cells=t.cells[keep], face=t.face[keep])
    monkeypatch.setattr(walls, "triangles_of", without)
    got = walls.places_on(p, 50)
    np.testing.assert_allclose(got[2], np.repeat(np.asarray(p.faces[2].centre)[None], 50, axis=0), atol=1e-12)
    assert len(got) == len(whole) == 6 and all(len(q) == 50 for q in got)
    monkeypatch.undo()
    asked: list[str] = []

    def counted(part: Any, *a: Any) -> Any:
        asked.append(part.name)
        return walls.places_on(part, *a)
    monkeypatch.setattr(contacts, "places_on", counted)
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.model import placement
    ball = cad_part(K.BRepPrimAPI_MakeSphere(2.0).Shape(), "ball")
    a = CadAssembly({"block": p, "ball": ball}, CadNode("j", np.eye(4), children=(
        CadNode("block", np.eye(4), "block"), CadNode("one", placement(t=(2.5, 4, 8.01)), "ball"), CadNode("two", placement(t=(7.5, 4, 8.01)), "ball"))))
    found = contacts.contact_candidates(a, 0.1)
    assert len(found) == 2 and all(abs(c.gap - 0.01) < 1e-9 for c in found) and len(asked) <= 3
