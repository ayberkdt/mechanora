"""GP_G10c: CAD solids of patches with exact faces (docs/foundations/prereg/GP_G10c_solid_of_patches.md)."""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test, freecad_test, here
from _designs import DUTY, NAMES, finished
from test_dual_surface import counted_volume
from toporlogy.cad.files import read_cad, write_cad
from toporlogy.cad.findings import examine
from toporlogy.cad.patches import fitted_net
from toporlogy.cad.reconstruct import exact_faces_there, solid_of_patches, tool_solid, with_exact_faces
from toporlogy.post.dual_surface import dual_surface, evened
from toporlogy.post.primitives import Cut, Keep

SIZE = 3.0
some = [n if n in ("cantilever", "crank") else pytest.param(n, marks=pytest.mark.slow) for n in NAMES]


@lru_cache(maxsize=2)
def rebuilt(name: str) -> Any:
    from toporlogy.workflow.rebuild import rebuild
    return rebuild(finished(name), SIZE, name=name)


def _patches(phi: Any, h: float, box: float) -> Any:
    def slope(X: np.ndarray) -> np.ndarray:
        return np.stack([phi(X + 1e-4 * e) - phi(X - 1e-4 * e) for e in np.eye(3)], axis=1) / 2e-4

    def onto(X: np.ndarray) -> np.ndarray:
        for _ in range(4):
            G = slope(X)
            X = X - (phi(X) / (G * G).sum(axis=1))[:, None] * G
        return X
    s = evened(dual_surface(phi, [-box] * 3, [1.013 * box] * 3, h), phi, 8)
    return fitted_net(s.V, s.Q, onto, lambda X: slope(X) / np.linalg.norm(slope(X), axis=1, keepdims=True), fair=1e-3)


def _worst(part: Any) -> list[str]:
    return [f.code for f in examine(part) if f.level in ("error", "warning")]


@cad_test
def test_rb1_solids_of_patches() -> None:
    def ball(X: np.ndarray) -> np.ndarray:
        return np.asarray(np.linalg.norm(X, axis=1) - 10.0)

    def ring(X: np.ndarray) -> np.ndarray:
        return np.asarray(np.hypot(np.hypot(X[:, 0], X[:, 1]) - 10.0, X[:, 2]) - 4.0)
    for name, phi, box, h, exact, handles in (("ball", ball, 11.7, 3.0, 4 / 3 * math.pi * 1000, 0),
                                              ("ring", ring, 15.9, 2.0, 2 * math.pi ** 2 * 10 * 16, 1)):
        p = solid_of_patches(_patches(phi, h, box).poles, name)
        print("RB1", name, p.counts, p.volume / exact - 1, _worst(p))
        assert p.closed and len(p.solids) == 1 and p.handles() == handles and not _worst(p) and abs(p.volume / exact - 1) < 2e-3

    def bars(X: np.ndarray) -> np.ndarray:                                       # a rounded triangle with a spoke each way
        d = [np.hypot(X[:, i], X[:, j]) - 2.0 for i, j in ((0, 1), (1, 2), (0, 2))]
        inner = np.min(d, axis=0)
        frame = np.abs(np.linalg.norm(X, axis=1) - 9.0) - 1.6
        out = np.minimum(np.maximum(inner, np.linalg.norm(X, axis=1) - 9.0), frame)
        return np.asarray(np.maximum(out, 0.0) + np.minimum(out, 0.0))
    s = dual_surface(bars, [-11.3] * 3, [11.4] * 3, 0.8)
    q = evened(s, bars, 5)
    p = solid_of_patches(fitted_net(q.V, q.Q, lambda X: X, fair=1e-2).poles, "spokes")
    print("RB1 spokes", s.report, p.counts, p.handles() if p.closed else None)
    assert p.closed and p.handles() == s.report["handles"]


@cad_test
def test_rb2_exact_faces_in_a_ball() -> None:
    def ball(X: np.ndarray) -> np.ndarray:
        return np.asarray(np.linalg.norm(X, axis=1) - 10.0)
    raw = solid_of_patches(_patches(ball, 2.5, 11.7).poles, "ball")
    plate = tool_solid("box", "plate", lo=(-6, -6, 8), hi=(6, 6, 12))
    floor = tool_solid("beyond", "floor", origin=(0, 0, -5), normal=(0, 0, -1), size=40)
    bore = tool_solid("cylinder", "bore", origin=(1.0, 0.5, -30), axis=(0, 0, 1), radius=2.5, height=60)
    p = with_exact_faces(raw, [plate], [floor], [bore])
    there = exact_faces_there(p, [plate, floor, bore], 1e-9, 1e-9)
    print("RB2", {k: (len(v.faces), v.area, v.turn, v.shift, v.radius) for k, v in there.items() if v.there}, _worst(p))
    assert not _worst(p) and p.handles() == 1
    disc = math.pi * (100 - 25) - math.pi * 2.5 ** 2
    assert there["floor"].there and abs(there["floor"].area / disc - 1) < 3e-3
    assert abs(there["plate +z"].area / (144.0 - math.pi * 2.5 ** 2) - 1) < 1e-9
    assert there["bore"].there and abs(there["bore"].area / (2 * math.pi * 2.5 * 17.0) - 1) < 1e-9            # from -5 to 12
    assert max(max(v.turn, v.shift, v.radius) for v in there.values() if v.there) < 1e-9


@cad_test
@pytest.mark.parametrize("name", some)
def test_rb3_rb4_rb5_designs(name: str) -> None:
    r, m = finished(name), rebuilt(name)
    lo, hi = np.round(r.V.min(axis=0), 3), np.round(r.V.max(axis=0), 3)
    true = counted_volume(r.implicit, lo, hi, 0.2)
    areas = np.array([f.area for f in m.part.faces])
    print("RB3", name, {k: v for k, v in m.report.items() if k != "surface"}, "volume against counting", m.part.volume / true - 1,
          "faces below 0.1 mm2", int((areas < 0.1).sum()), sorted({f.code for f in examine(m.part)}))
    assert not _worst(m.part) and m.part.closed and len(m.part.solids) == 1 and m.report["same topology"]
    assert abs(m.part.volume / true - 1) < 3e-3
    held, cases = DUTY[name]
    must = {*held, *(q for c in cases.values() for q, _ in c), *(x.name for x in r.roles if isinstance(x, Cut))}
    for q in sorted(must):
        e = m.regions[q]
        assert e.there and max(e.turn, e.shift, e.radius) < 1e-9, q
        role = next(x for x in r.roles if x.name and (q == x.name or q.startswith(x.name + " ")))
        if e.form.kind == "plane":
            side = np.asarray(role.shape.hi, float) - np.asarray(role.shape.lo, float)
            drawn = float(side.prod() / side[np.abs(np.asarray(e.form.axis)).argmax()])
            print("RB4", q, len(e.faces), "area", e.area, "drawn", drawn)
            assert abs(e.area / drawn - 1) < 1e-9, q
        else:
            boss = [x.shape for x in r.roles if isinstance(x, Keep) and x.shape.kind == "cylinder"
                    and np.linalg.norm(np.cross(np.subtract(x.shape.center, role.shape.center), role.shape.axis)) < 1e-9]
            least = 2 * math.pi * role.shape.radius * (boss[0].length or 0.0)
            print("RB5", q, len(e.faces), "area", e.area, "in the boss", least)
            assert e.area > least * (1 - 1e-6), q


def in_freecad(name: str, folder: Path) -> tuple[Any, Any, float]:
    """The rebuilt part, FreeCAD's reading of its file, and by how much FreeCAD's volume is off; all but this is judged here."""
    from toporlogy.cad.freecad import read_by_freecad
    m = rebuilt(name)
    f = write_cad(m.part, folder / f"{name}.step")
    whole, said = read_by_freecad(f)
    (got,) = said.values()
    off = got["volume"] / m.part.volume - 1
    print("RB6 FreeCAD", name, len(got["solids"]), "solid", got["valid"], off, got["faces"], "faces")
    assert len(whole.parts) == 1 and len(got["solids"]) == 1 and got["valid"] and got["faces"] == len(m.part.faces)
    back = next(iter(read_cad(f).parts.values()))
    assert abs(back.volume / m.part.volume - 1) < 1e-6 and len(back.faces) == len(m.part.faces)
    return m, back, off


@freecad_test
@pytest.mark.parametrize("name", [p for n, p in zip(NAMES, some, strict=True) if n not in ("stool", "bracket")])
def test_rb6_other_programs_take_it(name: str, tmp_path: Path) -> None:
    assert abs(in_freecad(name, tmp_path)[2]) < 1e-6


@freecad_test
@pytest.mark.slow
@pytest.mark.parametrize("name", ["stool", "bracket"])
def test_rb6b_the_plain_rule_of_freecad(name: str, tmp_path: Path) -> None:
    """31 December 2026, in place of RB6 for two designs (1e-6). FreeCAD takes both solids whole, but its volumes are 2.1e-6 and 1.1e-6
    beside ours, because they are those of the plain rule of the kernel, to 1e-9. The adaptive rule of the same kernel, on the solid
    read back from the file, agrees with ours: the miss is in the number, not in the solid. The bracket passed RB6 by a little until
    its surface got the edges of its envelope that day."""
    from toporlogy.cad.kernel import occ
    K = occ()
    m, back, off = in_freecad(name, tmp_path)
    plain, adaptive = K.GProp_GProps(), K.GProp_GProps()
    K.BRepGProp.VolumeProperties_s(back.shape, plain)
    K.BRepGProp.VolumeProperties_s(back.shape, adaptive, 1e-6, True, False)
    print("RB6b", name, "plain rule", plain.Mass() / back.volume - 1, "adaptive rule", adaptive.Mass() / m.part.volume - 1)
    assert 0.9e-6 < abs(off) < 4e-6 and abs(plain.Mass() / back.volume - 1 - off) < 1e-8
    assert abs(adaptive.Mass() / m.part.volume - 1) < 1e-9


@cad_test
@pytest.mark.slow
def test_rb6_why_the_stool_is_off(tmp_path: Path) -> None:
    """After the second run: the miss is in the integration that FreeCAD uses, not in the solid or in the file."""
    from toporlogy.cad.kernel import occ
    K = occ()
    p = read_cad(write_cad(rebuilt("stool").part, tmp_path / "stool.step")).one()
    plain, adaptive = K.GProp_GProps(), K.GProp_GProps()
    K.BRepGProp.VolumeProperties_s(p.shape, plain)
    K.BRepGProp.VolumeProperties_s(p.shape, adaptive, 1e-6, True, False)
    print("RB6 stool, plain rule", plain.Mass() / p.volume - 1, "adaptive rule", adaptive.Mass() / p.volume - 1)
    assert 1e-6 < abs(plain.Mass() / p.volume - 1) < 4e-6 and abs(adaptive.Mass() / p.volume - 1) < 1e-9


@cad_test
@pytest.mark.parametrize("name", some)
def test_rb6_two_meshers(name: str, tmp_path: Path) -> None:
    here("gmsh")
    from toporlogy.fem.mesh import kernels as kn
    from toporlogy.fem.mesh.quadrature import rule
    from toporlogy.workflow.meshing import mesh_part
    m = rebuilt(name)
    mesh = mesh_part(m.part, 2.5).mesh
    V = float(kn.geometry(mesh.ref, mesh.cell_points(), rule("tet", 4)).dV.sum())
    print("RB6 gmsh", name, mesh.n_cells, V / m.part.volume - 1)
    assert abs(V / m.part.volume - 1) < 1e-3
    here("ngsolve")
    import ngsolve as ng
    from netgen.occ import OCCGeometry
    other = ng.Mesh(OCCGeometry(str(write_cad(m.part, tmp_path / "part.step"))).GenerateMesh(maxh=2.5, grading=0.4))
    other.Curve(2)
    W = ng.Integrate(ng.CoefficientFunction(1.0), other)
    print("RB6 Netgen", name, other.ne, W / m.part.volume - 1)
    assert abs(W / m.part.volume - 1) < 1e-3


@cad_test
def test_rb7_what_cannot_be_is_said() -> None:
    from dataclasses import replace

    from toporlogy.post.primitives import GridPrimitive
    from toporlogy.workflow.rebuild import rebuild
    r = finished("crank")
    bent = [replace(x, shape=GridPrimitive(r.phi, r.grid.origin, r.grid.h, name="envelope")) if x.role == "bound" else x for x in r.roles]
    with pytest.raises(ValueError, match="box"):
        rebuild(replace(r, roles=bent), SIZE)
    with pytest.raises(ValueError, match="out of reach"):
        rebuild(r, SIZE, volume=1e6)
    with pytest.raises(ValueError, match="beyond the envelope"):
        rebuild(r, 30.0)
    f = _patches(lambda X: np.linalg.norm(X, axis=1) - 10.0, 4.0, 11.7)
    with pytest.raises(ValueError, match="do not close"):
        solid_of_patches(f.poles[1:])
    with pytest.raises(ValueError, match="kind"):
        tool_solid("pyramid")
