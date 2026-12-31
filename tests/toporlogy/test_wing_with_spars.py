"""A wing whose skin stands on spars, with air on the skin alone (docs/foundations/prereg/GP_G17f_wing_with_spars.md, BW1 to
BW8)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from _aero_references import goland_by_shooting
from test_lifting_surface import GOLAND, goland

from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.flexible_wing import FlexibleWing, LatticeAir, StripAir
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.shell import ShellMesh
from toporlogy.optimization.contract import check_responses
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.flutter import DesignedWing, SpeedRatio
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, PlyMaterial, laminate_study
from toporlogy.optimization.laminate_responses import LaminateMass
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

sys.path.insert(0, str(Path(__file__).parents[2] / "examples" / "foundations"))
import tailored_wing as tw  # noqa: E402

RHO, SPAN, CHORD, FRONT, REAR, HEIGHT, WALL = 1.225, 1.2, 0.12, 0.03, 0.09, 0.008, 1.0e-3
E, NU, DENSITY = 70e9, 0.33, 2700.0


def box_mesh(along: int = 20, over: int = 1, box: int = 4, deep: int = 1) -> tuple[ShellMesh, np.ndarray]:
    """Skin over the chord at z = 0, a lower skin and two spars, in rows along the span; 0 skin, 1 lower skin, 2 spars."""
    X, cells, zone, known = [], [], [], {}

    def node(x: float, y: float, z: float) -> int:
        key = (round(x, 9), round(y, 9), round(z, 9))
        if key not in known:
            known[key] = len(X)
            X.append(key)
        return known[key]
    y = np.linspace(0.0, SPAN, along + 1)
    top = np.concatenate([np.linspace(0, FRONT, over + 1), np.linspace(FRONT, REAR, box + 1)[1:], np.linspace(REAR, CHORD, over + 1)[1:]])
    low, z = np.linspace(FRONT, REAR, box + 1), np.linspace(-HEIGHT, 0.0, deep + 1)
    lines = [(0, [(x, 0.0) for x in top]), (1, [(x, -HEIGHT) for x in low]), (2, [(FRONT, v) for v in z]), (2, [(REAR, v) for v in z])]
    for k, line in lines:
        for (x0, z0), (x1, z1) in zip(line[:-1], line[1:], strict=True):
            for a, b in zip(y[:-1], y[1:], strict=True):
                cells.append([node(x0, a, z0), node(x1, a, z1), node(x1, b, z1), node(x0, b, z0)])
                zone.append(k)
    return ShellMesh(np.array(X), np.array(cells)), np.array(zone)


def metal() -> PlyMaterial:
    G = E / (2 * (1 + NU))
    return PlyMaterial(ElasticTensor.orthotropic(E, E, E, G, G, G, NU, NU, NU), DENSITY, name="as metal")


def box_wing(ply: PlyMaterial, angles=(0.0,), panels=(4, 10), mesh=(24, 1, 4, 1), modes: int = 6, speeds=None, loss=0.0):
    m, zone = box_mesh(*mesh)
    held = (6 * np.flatnonzero(m.nodes[:, 1] < 1e-12)[:, None] + np.arange(6)).ravel()
    ups = [LayUp(tuple(DesignLayer(ply, a, f"{w} {abs(a):g}") for a in angles), symmetric=True) for w in ("skin", "lower", "spar")]
    names = [f"{w} {a:g}" for w in ("skin", "lower", "spar") for a in sorted({abs(a) for a in angles})]
    model = LaminateModel(m, ups, [DesignVariable(n, 0.05e-3, 2e-3) for n in names], held, zone, axis=(0.0, 1.0, 0.0))
    air = LatticeAir(LiftingSurface.wing([(0.0, 0.0, CHORD), (SPAN, 0.0, CHORD)], *panels))
    U = np.linspace(40.0, 400.0, 13) if speeds is None else speeds
    return model, DesignedWing(model, air, RHO, U, modes, skin=np.flatnonzero(zone == 0), loss=loss), zone


def as_beam(panels=(4, 10), members: int = 24) -> FlexibleWing:
    """The same section as a beam, by hand: Bernoulli's bending and Bredt's torsion. The section is alike on both sides of
    the middle of the chord, where its centre of mass and its shear centre are."""
    t, wide, z = WALL, REAR - FRONT, np.array([0.0, -HEIGHT, -0.5 * HEIGHT])
    A = np.array([CHORD * t, wide * t, 2 * HEIGHT * t])
    flat = float(A @ (z - A @ z / A.sum()) ** 2) + 2 * t * HEIGHT ** 3 / 12
    edge = t * (CHORD ** 3 + wide ** 3) / 12 + 2 * t * HEIGHT * (0.5 * wide) ** 2
    J = 4 * (wide * HEIGHT) ** 2 / (2 * (wide + HEIGHT) / t) + 2 * FRONT * t ** 3 / 3
    X = np.column_stack([np.full(members + 1, 0.5 * CHORD), np.linspace(0, SPAN, members + 1), np.zeros(members + 1)])
    # the axes of a member: y' and z' as the frame has them; both bending stiffnesses are set by where they act
    f = Frame(X, np.column_stack([np.arange(members), np.arange(1, members + 1)]),
              Section(float(A.sum()), Iz=flat, Iy=edge, J=J, ky=1.0, kz=1.0), Elastic(E, NU, rho=DENSITY))
    f.fix([0])
    return FlexibleWing(f, LatticeAir(LiftingSurface.wing([(0.0, 0.0, CHORD), (SPAN, 0.0, CHORD)], *panels)))


# ------------------------------------------------------------------------------------------------- BW1
def test_bw1_all_elements_by_number_are_the_flat_wing() -> None:
    model, wing = tw.wing()
    same = DesignedWing(model, wing.air, wing.rho, wing.speeds, wing.modes, skin=np.arange(model.shell.mesh.ne)[::-1])
    kinds = set()
    for angle in (12.0, 40.0):
        p = np.where([v.startswith("angle") for v in model.names], angle, 0.2e-3)
        a, b = wing.search(p).speeds, same.search(p).speeds
        off = [abs(u.speed / v.speed - 1) for u, v in zip(a, b, strict=True)]
        print("BW1", angle, [(c.kind, c.speed) for c in a], off)
        kinds |= {c.kind for c in a}
        assert max(off) < 1e-9
    assert kinds == {"flutter", "divergence"}


# ------------------------------------------------------------------------------------------------- BW2
def test_bw2_only_the_skin_moves_the_air() -> None:
    model, wing, zone = box_wing(metal())
    m, sh, P = model.shell.mesh, model.shell, wing.base.air.surface.points(0.5)
    L, free = wing.base.lifts(P), np.asarray(sh.free)
    touched = np.unique(free[np.unique(L.indices)] // 6)
    x0, turn = 0.3 * CHORD, 1e-3                                                        # about an axis along the span
    u = np.zeros((len(m.nodes), 6))
    u[:, 0], u[:, 2], u[:, 4] = m.nodes[:, 2] * turn, -(m.nodes[:, 0] - x0) * turn, turn
    seen, want = L @ u.ravel()[free], -(P[:, 0] - x0) * turn
    inside = P[:, 1] > SPAN / 20                                                        # the first row of elements is held
    print("BW2", len(touched), len(np.unique(m.facets[zone == 0])), np.abs(seen - want)[inside].max() / turn / CHORD)
    assert set(touched.tolist()) <= set(np.unique(m.facets[zone == 0]).tolist())
    assert np.abs(seen - want)[inside].max() < 1e-12 * turn * CHORD


# ------------------------------------------------------------------------------------------------- BW3
def test_bw3_against_a_beam_with_the_section_by_hand() -> None:
    model, wing, _ = box_wing(metal(), mesh=(100, 1, 4, 1), modes=8)
    shell, beam, U = wing.wing(np.full(3, WALL / 2)), as_beam(), np.linspace(40.0, 280.0, 13)
    free, M = np.asarray(model.shell.free), shell.s.M

    def edgewise(v: np.ndarray) -> float:
        """Share of the kinetic energy in the plane of the wing."""
        u = np.where(free % 6 == 0, v, 0.0)
        return float(np.real(u.conj() @ (M @ u)) / np.real(v.conj() @ (M @ v)))
    f = [np.sqrt(w.modes(4)[0]) / (2 * np.pi) for w in (shell, beam)]
    found = []
    for w in (shell, beam):
        edges = [w.whole(c, RHO) for c in w.in_stream(8).flutter(RHO, U).points if c.begins and c.kind == "flutter"]
        found.append([(e.speed, e.omega / (2 * np.pi), edgewise(np.asarray(e.right)) if w is shell else 0.0) for e in edges])
    first = [min(s for s, _, plane in one if plane < 0.1) for one in found]
    turned = [w.divergence().speed(RHO) for w in (shell, beam)]
    print("BW3 frequencies", *f, "flutter", found, "divergence", turned)
    assert np.abs(f[0] / f[1] - 1).max() < 0.03
    assert abs(first[0] / first[1] - 1) < 0.03 and abs(turned[0] / turned[1] - 1) < 0.04


# ------------------------------------------------------------------------------------------------- BW4
@pytest.mark.parametrize("seed", [1, pytest.param(2, marks=pytest.mark.slow)])
def test_bw4_derivatives_by_the_plies_of_skin_and_spars(seed: int) -> None:
    model, wing, _ = box_wing(tw.ply(), (0.0, 45.0, -45.0), (3, 6), (8, 1, 3, 1), 5, np.linspace(30.0, 240.0, 8), 0.02)
    st = laminate_study(model, model.shell.pressure_load(np.zeros(model.shell.mesh.ne)), LaminateMass(), [Constraint(SpeedRatio(wing, 120.0), 1.0)], GCMMA())
    x = np.random.default_rng(seed).uniform(0.02, 0.08, len(model.names))
    for c in check_responses(st, x, directions=2, span=1e-3):
        print("BW4", seed, c.name, c.value, c.error, c.order, c.verdict)
        assert c.error < 1e-5
    e = st.evaluate(x)
    print("BW4", st.constraints[0].response.last.speeds, dict(zip(model.names, np.round(e.dg[0], 4), strict=True)))
    assert st.constraints[0].response.last.speeds and np.abs(e.dg[0]).min() > 0.0                       # every wall counts


# ------------------------------------------------------------------------------------------------- BW5
def test_bw5_what_is_no_flat_skin() -> None:
    model, wing, zone = box_wing(metal())
    for skin in (np.arange(len(zone)), np.flatnonzero(zone != 1), np.flatnonzero(zone == 2), [], None):
        with pytest.raises(ValueError, match="lies flat"):
            DesignedWing(model, wing.air, RHO, wing.speeds, skin=skin)


# ------------------------------------------------------------------------------------------------- BW6
@pytest.mark.parametrize("loss", [0.02, 0.1])
def test_bw6_golands_wing_with_a_loss_factor(loss: float) -> None:
    """Against the exact equations with EI (1 + ig) and GJ (1 + ig), integrated along the span."""
    g = {**GOLAND, "EI": GOLAND["EI"] * (1 + 1j * loss), "GJ": GOLAND["GJ"] * (1 + 1j * loss)}
    exact, bare = goland_by_shooting(**g, rho=RHO), goland_by_shooting(**GOLAND, rho=RHO)
    wing = goland(20, StripAir(np.linspace(0, GOLAND["L"], 41), 0.0, GOLAND["c"]))
    c = wing.in_stream(6, damping=0.5 * loss).flutter(RHO, np.linspace(60.0, 200.0, 8)).first
    e = wing.whole(c, RHO, loss=loss)
    more = wing.whole(c, RHO, loss=loss * 1.001).speed - wing.whole(c, RHO, loss=loss * 0.999).speed
    own = float(np.real(e.factor * 1j * (e.left.conj() @ (wing.s.K @ e.right))))
    print("BW6", loss, "whole", e.speed, e.omega, "exact", exact, "without", bare, "residual", e.residual, "dU/dg", own, more / (0.002 * loss))
    assert abs(e.speed / exact[0] - 1) < 5e-3 and abs(e.omega / exact[1] - 1) < 5e-3 and e.residual < 1e-10
    assert exact[0] > bare[0] and abs(own / (more / (0.002 * loss)) - 1) < 1e-5


# ------------------------------------------------------------------------------------------------- BW7
def test_bw7_the_motion_in_the_plane_of_the_wing_ends_with_a_little_damping() -> None:
    speeds = np.linspace(40.0, 280.0, 13)
    q, out = np.full(3, WALL / 2), {}
    for loss in (0.0, 0.01):
        _, wing, _ = box_wing(metal(), mesh=(60, 1, 4, 1), modes=8, speeds=speeds, loss=loss)
        out[loss] = [c for c in wing.search(q).speeds if c.kind == "flutter"]
    beam = as_beam()
    want = beam.whole(beam.in_stream(8).flutter(RHO, speeds).first, RHO)
    print("BW7", out, want.speed, want.omega)
    assert out[0.0][0].speed < 0.8 * want.speed                                                 # in its own plane
    assert abs(out[0.01][0].speed / want.speed - 1) < 0.05 and abs(out[0.01][0].omega / want.omega - 1) < 0.05


# ------------------------------------------------------------------------------------------------- BW8
def test_bw8_the_search_in_the_whole_structure_ends(monkeypatch) -> None:
    """An edge is found in a few rounds and not in forty; where the whole structure has none, that is said after some rounds; a motion that is
    slower than any at which the air was solved is the divergence as some modes see it."""
    from dataclasses import replace

    import toporlogy.fem.flexible_wing as fw
    rounds, solver = [], fw.LinearSolver
    monkeypatch.setattr(fw, "LinearSolver", lambda *a, **k: rounds.append(1) or solver(*a, **k))
    _, wing, _ = box_wing(metal(), loss=0.02)
    q = np.full(3, 0.5 * WALL)
    a = wing.wing(q).in_stream(wing.modes, damping=0.5 * wing.loss)
    c = next(p for p in a.flutter(RHO, wing.speeds).points if p.begins and p.kind == "flutter")
    w = wing.wing(q)
    rounds.clear()
    e = w.whole(c, RHO, loss=wing.loss)
    needed = len(rounds)
    rounds.clear()
    with pytest.raises(ValueError, match="more modes"):
        w.whole(replace(c, omega=1e-3 * c.omega), RHO, loss=wing.loss)
    print("BW8 speed", e.speed, "by modes", c.speed, "rounds", needed, "without an edge", len(rounds), "left over", e.residual)
    assert needed <= 10 and len(rounds) <= 20 and e.residual < 1e-9
    whole = fw.FlexibleWing.whole

    def never(self, edge, *b, **k):
        if edge.kind == "flutter":
            raise ValueError("no")
        return whole(self, edge, *b, **k)
    monkeypatch.setattr(fw.FlexibleWing, "whole", never)
    r = wing.search(q)
    assert r.left_out and not r.slow
    flutter = type(a).flutter
    monkeypatch.setattr(type(a), "flutter", lambda self, *b: (lambda f: replace(f, points=[replace(p, omega=1e-3 * p.omega) for p in f.points]))(flutter(self, *b)))
    r = wing.search(q)
    assert r.slow and not r.left_out
