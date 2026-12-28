"""Structures that shake with the fluid beside them, what gets through a wall, and both in time
(docs/foundations/prereg/FD_A04_wet_structures.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
from _wet_references import PlateOverABox, SlabBeforeATube, ball_in_water, pipe, through_layers
from scipy.special import j1

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.acoustics import SoundMedium, SoundModel
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.vibroacoustics import (NotCoupled, Passage, WetStructure, directivity, insertion_loss, passage, power_level,
                                               radiation_efficiency, transmission_loss)
from toporlogy.fem.shell import flat_rectangle

AIR, WATER = SoundMedium(1.2, 340.0), SoundMedium(1000.0, 1480.0)
STEEL = Elastic(210e9, 0.3, rho=7850.0)
TH = 0.05                                                                                         # width of plane parts


def at(axis: int, place: float) -> Any:
    return lambda x: np.abs(x[:, axis] - place) < 1e-9


def near(radius: float) -> Any:
    return lambda x: np.abs(np.hypot(x[:, 0], x[:, 1]) - radius) < 1e-6 * radius


def pieces(*meshes: Mesh) -> Mesh:
    """Several meshes as one, not connected."""
    first = np.cumsum([0, *(m.n_nodes for m in meshes)])
    return Mesh(np.vstack([m.points for m in meshes]), np.vstack([m.cells + k for m, k in zip(meshes, first, strict=False)]),
                meshes[0].element)


def slab(x0: float, t: float, E: float = 70e9, rho: float = 2700.0, k: float = 0.0, rows: int = 1, H: float = 0.02) -> ElasticModel:
    """A slab across a tube that can only move along it, on a foundation ``k`` per area at its back."""
    m = ElasticModel(rectangle(1, rows, t, H, "Q9", (x0, 0.0)), Elastic(E, 0.0, rho=rho), "strain", TH)
    m.roller("bottom")
    m.roller("top")
    if k:
        m.springs("left", normal=k)
    return m


def tube(x0: float, L: float, cells: int, fluid: SoundMedium, rows: int = 1, H: float = 0.02) -> SoundModel:
    return SoundModel(rectangle(cells, rows, L, H, "Q9", (x0, 0.0)), fluid, TH)


# ------------------------------------------------------------------------------------------------- VA1
@pytest.mark.parametrize("fluid", [AIR, WATER], ids=["air", "water"])
def test_va1_a_slab_on_springs_before_a_closed_tube(fluid: SoundMedium) -> None:
    t, k, L = 0.02, 4.8e7, 1.0
    for rows in (1, 3):                                                       # the second mesh of the fluid does not match
        part = slab(0.0, t, k=k)
        part.traction("left", [1.0, 0.0], "push")
        w = WetStructure(part, tube(t, L, 24, fluid, rows))
        w.join("left", "right", "face")
        exact = SlabBeforeATube(70e9, 2700.0, t, k, fluid.rho, fluid.c, L)
        r = w.modes(3)
        f = exact.frequencies(3, 3 * fluid.c)
        for x in (60.0, 0.5 * (f[0] + f[1]), 0.5 * (f[1] + f[2])):
            a = w.at(x, "push")
            u, p = exact.answer(x, 1.0)
            tip = int(np.argmin(np.abs(part.mesh.points - [t, 0.0]).sum(axis=1)))
            got = np.array([a.u[2 * tip] / u, a.sound.pressure([[t + L, 0.01]])[0] / p])
            print("VA1", fluid.c, rows, f"{x:.1f} Hz", np.abs(got - 1))
            assert np.abs(got - 1).max() <= 0.01
        print("VA1", fluid.c, rows, r.frequencies / f - 1, "zero", r.zero)
        assert np.abs(r.frequencies / f - 1).max() <= 0.01 and r.zero == 1


# ------------------------------------------------------------------------------------------------- VA2
def _strip(cells: int = 40, h: float = 0.01, y: float = 0.3) -> ElasticModel:
    m = ElasticModel(rectangle(cells, 2, 1.0, h, "Q9", (0.0, y)), STEEL, "strain", TH)
    m.fix(lambda x: (np.abs(x[:, 1] - y - h / 2) < 1e-9) & ((x[:, 0] < 1e-9) | (x[:, 0] > 1 - 1e-9)), "y")
    m.fix(lambda x: (np.abs(x[:, 1] - y - h / 2) < 1e-9) & (x[:, 0] < 1e-9), "x")
    m.traction("top", [0.0, 1.0], "pull")
    return m


@pytest.mark.parametrize("cells", [(40, 12), (27, 9)], ids=["same", "other"])
def test_va2_a_flexible_wall_over_a_box_of_water(cells: tuple[int, int]) -> None:
    part = _strip()
    w = WetStructure(part, SoundModel(rectangle(*cells, 1.0, 0.3, "Q9"), WATER, TH))
    w.join("top", "bottom")
    D = 210e9 * 1e-6 / 12 / 0.91
    exact = PlateOverABox((1.0,), 0.3, D, 78.5, WATER.rho, WATER.c, 40, 80)
    f = exact.frequencies(5)
    r = w.modes(5)
    print("VA2", cells, r.frequencies, r.frequencies / f - 1, "zero", r.zero)
    assert np.abs(r.frequencies[:5] / f - 1).max() <= 0.01 and r.zero == 1
    P = np.array([[0.2, 0.05], [0.9, 0.25], [0.55, 0.15]])
    for x in (30.0, 80.0, 180.0, 330.0):
        p, q = w.at(x, "pull").sound.pressure(P), exact.pressure(x, 1.0, P)
        print("VA2", x, p.real, q, np.abs(p - q).max() / np.abs(q).max())
        assert np.abs(p - q).max() <= 0.02 * np.abs(q).max()


def test_va2_a_plate_of_shell_elements_over_a_box_of_water() -> None:
    """A shell in space whose faces are given by their numbers."""
    mesh = flat_rectangle(1.0, 0.8, 20, 16)
    rim = np.unique(np.concatenate([mesh.node_sets[s] for s in ("left", "right", "bottom", "top")]))
    held = np.concatenate([6 * rim + 2, 6 * np.arange(mesh.nn), 6 * np.arange(mesh.nn) + 1])           # only bending
    part = LaminatedShell(mesh, LaminateSection.isotropic(210e9, 0.3, 0.01, rho=7850.0), held)
    w = WetStructure(part, SoundModel(box(16, 12, 8, 1.0, 0.8, 0.5, "H8", (0.0, 0.0, -0.5)), WATER))
    w.join("front", ("Q4", mesh.facets))
    f = PlateOverABox((1.0, 0.8), 0.5, 210e9 * 1e-6 / 12 / 0.91, 78.5, WATER.rho, WATER.c, 12, 24).frequencies(4)
    r = w.modes(4)
    print("VA2 shell", r.frequencies, r.frequencies[:4] / f - 1)
    assert np.abs(r.frequencies[:4] / f - 1).max() <= 0.03 and r.zero == 1


# ------------------------------------------------------------------------------------------------- VA3, VA4
def test_va3_what_the_wall_gives_the_fluid_gets() -> None:
    part = _strip()
    fluid = SoundModel(rectangle(27, 9, 1.0, 0.3, "Q9"), SoundMedium(1000.0, 1480.0, 0.02), TH)
    fluid.lining("left", (1.5 + 0.5j) * 1.48e6, "felt")
    fluid.moves("bottom", lambda x: 1e-6 * (1 + 1j * x[:, 0]), "drum")
    w = WetStructure(part, fluid, loss=0.03)
    w.join("top", "bottom", "face")
    r = w.at(140.0, "pull")
    out, size = r.power(), 0.0
    size = max(abs(v) for k, v in out.items() if k != "rest")
    through = r.crossing()["face"]
    # the same power from the side of the structure: force and loss, and the force of the fluid on the wall by both meshes
    fg, _ = fluid.problem.facet_geometry(fluid.facets("top"))
    p = np.einsum("qa,fa->fq", fg.N, r.sound.p[fluid.mesh.facet_nodes(fluid.facets("top"))])
    push, about = TH * np.sum(p * fg.dS), TH * np.sum(p * fg.dS * fg.x[..., 0])
    nodal = (w.joints[0].A @ r.sound.p).reshape(-1, 2)[:, 1]
    print("VA3", out, "through", through, out["force"] + out["loss"], "force", push, -nodal.sum(), "moment", about,
          -(nodal * part.mesh.points[:, 0]).sum())
    assert abs(out["rest"]) <= 1e-10 * size and out["loss"] < 0 and out["felt"] < 0 and out["fluid"] < 0
    assert abs(through - out["force"] - out["loss"]) <= 1e-10 * size
    assert abs(push + nodal.sum()) <= 1e-10 * abs(push) and abs(about + (nodal * part.mesh.points[:, 0]).sum()) <= 1e-10 * abs(about)


def test_va4_a_light_fluid_leaves_the_structure_alone() -> None:
    part, light = _strip(), SoundMedium(1e-8, 1480.0)
    w = WetStructure(part, SoundModel(rectangle(40, 12, 1.0, 0.3, "Q9"), light, TH))
    w.join("top", "bottom")
    both, alone = w.modes(3).frequencies, part.modes(3)[0]
    print("VA4", both, alone)
    assert np.abs(both[:3] / alone - 1).max() <= 1e-6
    r = w.at(70.0, "pull")                                                    # and the sound is that of a wall that is moved
    one = SoundModel(w.fluid.mesh, light, TH)
    one.moves("top", lambda x: -2j * math.pi * 70.0 * _deflection(part, r.u, x))
    P = [[0.2, 0.05], [0.9, 0.25]]
    a, b = r.sound.pressure(P), one.at(70.0).pressure(P)
    print("VA4", a, b)
    assert np.abs(a / b - 1).max() <= 1e-6


def _deflection(part: ElasticModel, u: np.ndarray, x: np.ndarray) -> np.ndarray:
    """uy of the lower face of the strip at x, from the quadratic functions of its cells of 1/40."""
    nodes = part.nodes("bottom")
    nodes = nodes[np.argsort(part.mesh.points[nodes, 0])]
    v, s = u[2 * nodes + 1], x[:, 0] * 40.0
    e = np.clip(np.floor(s).astype(int), 0, 39)
    t = 2 * (s - e) - 1
    return 0.5 * t * (t - 1) * v[2 * e] + (1 - t * t) * v[2 * e + 1] + 0.5 * t * (t + 1) * v[2 * e + 2]


# ------------------------------------------------------------------------------------------------- VA5
def _ring(a: float, b: float, nr: int, nt: int, half: bool = False) -> Mesh:
    """Q9 cells between two circles about the origin, x >= 0 from below to above, or (``half``) y >= 0."""
    m = rectangle(nr, nt, 1.0, 1.0, "Q9")
    r, t = a + (b - a) * m.points[:, 0], math.pi * (m.points[:, 1] - (0.0 if half else 0.5))
    X = np.stack([r * np.cos(t), r * np.sin(t)], 1)
    X[np.abs(X) < 1e-14] = 0.0
    return Mesh(X, m.cells, "Q9")


def test_va5_a_ball_in_the_sea() -> None:
    """A hollow steel ball that a pressure inside makes breathe: the water adds mass and takes sound away."""
    a, b = 0.98, 1.0
    part = ElasticModel(_ring(a, b, 1, 20), STEEL, "axisymmetric")
    part.pressure(near(a), 1.0, "inside")
    for f in (300.0, 700.0):
        fluid = SoundModel(_ring(b, 2.6, 12, 14), WATER, around=True)
        fluid.absorb_outside(ball=([0.0, 0.0], 1.8))
        w = WetStructure(part, fluid)
        w.join(near(b), near(b), "skin")
        r = w.at(f, "inside")
        exact = ball_in_water(f, 1.0, 210e9, 0.3, 7850.0, a, b, WATER.rho, WATER.c)
        u = r.u.reshape(-1, 2)[part.nodes(near(b))]
        n = part.mesh.points[part.nodes(near(b))] / b
        radial = np.einsum("ni,ni->n", u, n)
        k = 2 * math.pi * f / WATER.c
        away = 2 * math.pi * b ** 2 * WATER.rho * WATER.c * abs(2 * math.pi * f * exact) ** 2 * (k * b) ** 2 / (1 + (k * b) ** 2)
        far = r.sound.beyond([[0.0, 0.0, 30.0]], turns=96)[0]
        ideal = -WATER.rho * (2 * math.pi * f) ** 2 * exact * b ** 2 / (1 + 1j * k * b) * np.exp(-1j * k * (30.0 - b)) / 30.0
        print("VA5", f, "radial", np.abs(radial / exact - 1).max(), "power", r.crossing()["skin"] / away, r.power()["rest"], "far",
              abs(far / ideal - 1))
        assert np.abs(radial / exact - 1).max() <= 0.02 and abs(r.crossing()["skin"] / away - 1) <= 0.03 and abs(far / ideal - 1) <= 0.03


# ------------------------------------------------------------------------------------------------- VA6, VA7
def _cylinder(ratio: float, k: float) -> tuple[WetStructure, float, float]:
    """Upper half of a stiff ring on springs in a narrow ring of water; mass of the water that it moves over its own mass."""
    a, b, inner = 0.05, 0.1, 0.03
    added = WATER.rho * math.pi * a ** 2 * (b ** 2 + a ** 2) / (b ** 2 - a ** 2) / 2
    own = added / ratio
    part = ElasticModel(_ring(inner, a, 2, 24, True), Elastic(2e11, 0.3, rho=own / (math.pi * (a ** 2 - inner ** 2) / 2)), "strain", TH)
    part.roller(at(1, 0.0))
    part.springs(near(inner), normal=k, tangential=k)
    part.traction(near(inner), [1.0, 0.0], "push")
    w = WetStructure(part, SoundModel(_ring(a, b, 6, 24, True), WATER, TH))
    w.join(near(a), near(a))
    return w, own, k * math.pi * inner


@pytest.mark.parametrize("ratio", [0.5, 3.0])
def test_va6_the_mass_that_water_adds(ratio: float) -> None:
    w, own, k = _cylinder(ratio, 1e5)
    f = w.modes(1)
    dry = math.sqrt(k / own) / (2 * math.pi)
    print("VA6", ratio, f.frequencies[0], dry, (dry / f.frequencies[0]) ** 2 - 1, "zero", f.zero)
    assert (dry / f.frequencies[0]) ** 2 - 1 == pytest.approx(ratio, rel=0.01) and f.zero == 1


def test_va7_two_solvers_in_turns() -> None:
    heavy, own, k = _cylinder(3.0, 1e5)
    f = math.sqrt(k / own) / (2 * math.pi)
    for x in (0.3 * f, 3.0 * f):
        one, two = heavy.at(x, "push"), heavy.in_turns(x, "push")
        print("VA7", x, len(two.rounds), "rounds", np.abs(two.u - one.u).max() / np.abs(one.u).max(), two.power()["rest"])
        assert np.abs(two.u - one.u).max() <= 1e-6 * np.abs(one.u).max()
        assert np.abs(two.sound.p - one.sound.p).max() <= 1e-6 * np.abs(one.sound.p).max()
    with pytest.raises(NotCoupled, match="too heavy") as e:                          # each round: w^2 m_a / |k - w^2 m|
        heavy.in_turns(3.0 * f, "push", accelerate=False)
    grows = e.value.rounds[-1] / e.value.rounds[-2]
    print("VA7 plain", grows, 3.0 * 9.0 / 8.0)
    assert grows == pytest.approx(3.0 * 9.0 / 8.0, rel=0.05)
    light, _, _ = _cylinder(0.5, 1e5)
    a, b = light.at(3.0 * f, "push"), light.in_turns(3.0 * f, "push", accelerate=False)
    assert np.abs(a.u - b.u).max() <= 1e-6 * np.abs(a.u).max()


@pytest.mark.parametrize(("ratio", "comes"), [(0.5, True), (2.0, False)])
def test_va8_turns_in_time_are_not_saved_by_a_small_step(ratio: float, comes: bool) -> None:
    """Every plain round multiplies the rest by the ratio of the masses, while water hardly gives way within a step."""
    out = {}
    for dt in (2e-3, 5e-4):
        w, _, _ = _cylinder(ratio, 1e5)
        both = w.history("push", dt, 5, lambda u, v, p: (u.copy(), p.copy()))
        good = w.history("push", dt, 5, lambda u, v, p: (u.copy(), p.copy()), rounds="accelerated")
        gap = max(np.abs(a - b).max() / np.abs(b).max() for a, b in zip(good.watched[-1], both.watched[-1], strict=True))
        if comes:
            log = w.history("push", dt, 5, rounds="plain").rounds[0]
        else:
            with pytest.raises(NotCoupled, match="too heavy") as e:
                w.history("push", dt, 5, rounds="plain")
            log = e.value.rounds
        out[dt] = log[6] / log[5]
        print("VA8", ratio, dt, "factor of a round", out[dt], "rounds", [len(r) for r in good.rounds], "gap", gap, good.residual)
        assert gap <= 1e-6 and out[dt] == pytest.approx(ratio, rel=0.05)


# ------------------------------------------------------------------------------------------------- VA9, VA10
def _walls(starts: list[float], t: float, behind: float = 0.3, open_end: bool = True, cells: float = 0.02) -> tuple[Any, float]:
    """Slabs of aluminium across a tube with air: a wave comes from the left."""
    ends = [0.0, *(s + t for s in starts)], [*starts, starts[-1] + t + behind]
    air = SoundModel(pieces(*(rectangle(max(2, round((b - a) / cells)), 1, b - a, 0.02, "Q9", (a, 0.0)) for a, b in zip(*ends, strict=True))),
                     AIR, TH)
    coming = air.plane_wave(at(0, 0.0), 1.0, "wave")
    if open_end:
        air.leaves(at(0, ends[1][-1]), name="out")
    part = ElasticModel(pieces(*(rectangle(1, 1, t, 0.02, "Q9", (s, 0.0)) for s in starts)), Elastic(70e9, 0.0, rho=2700.0), "strain", TH)
    part.roller(at(1, 0.0))
    part.roller(at(1, 0.02))
    w = WetStructure(part, air)
    for i, s in enumerate(starts):
        w.join(at(0, s), at(0, s), f"front {i}")
        w.join(at(0, s + t), at(0, s + t), f"back {i}")
    return w, coming


def test_va9_one_wall_and_two_walls() -> None:
    f, t, m = np.array([50.0, 80.0, 160.0, 315.0, 630.0, 1000.0]), 0.004, 10.8
    alu, gap = (2700.0, math.sqrt(70e9 / 2700.0), t), (AIR.rho, AIR.c, 0.1)
    one, coming = _walls([0.3], t)
    two, _ = _walls([0.3, 0.3 + t + 0.1], t)
    a, b = passage(one, f, "wave", coming, "out"), passage(two, f, "wave", coming, "out")
    law = 10 * np.log10(1 + (2 * math.pi * f * m / (2 * AIR.rho * AIR.c)) ** 2)
    ea, eb = through_layers(f, [alu], AIR.rho, AIR.c), through_layers(f, [alu, gap, alu], AIR.rho, AIR.c)
    print("VA9 one", a.loss, "mass law", a.loss - law, "exact", a.loss - ea, "\n    two", b.loss, b.loss - eb)
    assert np.abs(a.loss - law).max() <= 1.0 and np.abs(a.loss - ea).max() <= 0.1 and np.abs(b.loss - eb).max() <= 0.1
    for r in (a, b):
        assert np.abs(r.rest).max() <= 1e-10 * coming and np.abs(r.taken).max() <= 1e-9 * coming              # nothing takes sound here


def test_va10_loss_by_insertion_is_another_number() -> None:
    """Before an endless tube both are the same, before a closed one they are not."""
    f, P = [160.0, 400.0, 630.0], [[0.45, 0.01]]
    free, same = {}, {}
    for end in (True, False):
        w, coming = _walls([0.3], 0.004, open_end=end)
        empty = SoundModel(rectangle(30, 1, 0.604, 0.02, "Q9"), AIR, TH)
        empty.plane_wave("left", 1.0, "wave")
        if end:
            empty.leaves("right", name="out")
            same = passage(w, f, "wave", coming, "out", P).loss
        free[end] = np.array([float(insertion_loss(empty.at(x).pressure(P), w.at(x).sound.pressure(P))[0]) for x in f])
    print("VA10 transmission", same, "insertion, open", free[True], "closed", free[False])
    assert np.abs(free[True] - same).max() <= 0.1 and np.abs(free[False] - same).max() >= 3.0


# ------------------------------------------------------------------------------------------------- VA11
@pytest.mark.parametrize("ka", [1.0, 3.0])
def test_va11_a_piston_in_a_wall(ka: float) -> None:
    a = 0.1
    k = ka / a
    f = k * AIR.c / (2 * math.pi)
    m = SoundModel(rectangle(16, 16, 0.4, 0.4, "Q9"), AIR, around=True)
    m.moves(lambda x: (np.abs(x[:, 1]) < 1e-12) & (x[:, 0] < a + 1e-9), 1.0, "piston")
    m.absorb_outside(box=([0.0, 0.0], [0.3, 0.3]))
    r = m.at(f)
    s = radiation_efficiency(r.power()["piston"], AIR.rho, AIR.c, math.pi * a ** 2, 0.5)
    q = np.radians([0.001, 20.0, 40.0, 60.0, 80.0])
    X = 100.0 * np.column_stack([np.sin(q), np.zeros(5), np.cos(q)])
    p = r.beyond(X, lambda x: (np.abs(x[:, 1]) < 1e-12) & (x[:, 0] < a + 1e-9), rigid_planes=[(1, 0.0)], turns=96)
    ideal = 2 * j1(ka * np.sin(q)) / (ka * np.sin(q))
    print("VA11", ka, "efficiency", s, 1 - j1(2 * ka) / ka, "directivity", directivity(p), 20 * np.log10(ideal))
    assert s == pytest.approx(1 - j1(2 * ka) / ka, rel=0.01)
    assert np.abs(np.abs(p) / np.abs(p[0]) - ideal).max() <= 0.01
    assert abs(p[0]) == pytest.approx(AIR.rho * AIR.c * k * a ** 2 / 2 / 100.0, rel=0.01)                 # ideal pressure on the axis


# ------------------------------------------------------------------------------------------------- VA12
def test_va12_bands_and_tables() -> None:
    """A band is the sum of its powers: half of it lets a hundredth through and half of it a ten thousandth."""
    lo, hi = 1000 * 10 ** -0.05, 1000 * 10 ** 0.05
    f = np.linspace(700.0, 1450.0, 15001)
    through = np.where(f < 0.5 * (lo + hi), 1e-2, 1e-4)
    r = Passage(f, np.ones(len(f)), 1 - through, through, 0 * f, 0 * f, np.zeros((len(f), 0)), np.zeros((0, 2)), {})
    bands = dict((round(m), v) for m, v in r.bands())
    print("VA12", bands)
    assert set(bands) == {794, 1000, 1259} and bands[794] == pytest.approx(20.0) and bands[1259] == pytest.approx(40.0)
    assert bands[1000] == pytest.approx(-10 * math.log10(0.5 * (1e-2 + 1e-4)), abs=0.01)
    whole, a, b = 0.5 * (lo + hi), 1000 * 10 ** -0.15, 1000 * 10 ** 0.15
    assert r.bands(1) == [(1000.0, pytest.approx(-10 * math.log10((1e-2 * (whole - a) + 1e-4 * (b - whole)) / (b - a)), abs=0.01))]
    few = f > 800.0                                                                      # the band about 794 Hz is cut
    cut = Passage(f[few], r.coming[few], r.back[few], through[few], 0 * f[few], 0 * f[few], r.pressure[few], r.places, {})
    assert [round(m) for m, _ in cut.bands()] == [1000, 1259] and cut.bands(1) == []
    w, coming = _walls([0.3], 0.004)
    text = passage(w, [200.0, 100.0], "wave", coming, "out", [[0.45, 0.01]]).table()
    print(text)
    for piece in ("frequency [Hz]", "through [W]", "density 1.2, speed of sound 340", "degrees out of step", "loss factor 0", "| 100 |",
                  "place 1: 0.45, 0.01"):
        assert piece in text
    assert float(power_level(1e-12)) == 0.0 and float(transmission_loss(1.0, 0.01)) == pytest.approx(20.0)
    with pytest.raises(ValueError, match="powers > 0"):
        transmission_loss(1.0, 0.0)
    with pytest.raises(ModelError, match="there are no borders"):
        passage(w, [100.0], "wave", coming, "exit")


# ------------------------------------------------------------------------------------------------- VA13
def _pushed(dt: float, force: Any = "push", ideal: Any = None, E: float = 2.1e15, end: float = 4e-4) -> tuple[Any, np.ndarray]:
    """Stress s at once on a slab with the mass m per area: v = s/(rho c) (1 - exp(-rho c t/m)), and this wave runs away.
    History, and the largest errors of the velocity and of the pressure at 0, 0.2 and 0.5 m over the stress."""
    t, rho, L = 0.01, 7850.0, 0.5
    m, z = rho * t, WATER.rho * WATER.c
    part = slab(0.0, t, E, rho)                                                         # so stiff that no wave in it is seen
    part.traction("left", [1.0, 0.0], "push")
    water = tube(t, L, 50, WATER)
    water.leaves("right")
    w = WetStructure(part, water)
    w.join("left", "right")
    if callable(force):
        whole = part.loads()[1][:, 0]
        force = (lambda time, shape=force: shape(time) * whole)
    tip = int(np.argmin(np.abs(part.mesh.points - [t, 0.0]).sum(axis=1)))
    places = [int(np.argmin(np.abs(water.mesh.points - [t + x, 0.0]).sum(axis=1))) for x in (0.0, 0.2, L)]
    r = w.history(force, dt, round(end / dt), lambda u, v, p: [z * v[2 * tip], *p[places]])
    answer = ideal or (lambda s: -np.expm1(-z * s / m))
    exact = np.stack([answer(np.maximum(r.t - x / WATER.c, 0.0)) for x in (0.0, 0.0, 0.2, L)], 1)
    return r, np.abs(np.array(r.watched) - exact).max(axis=0)


def test_va13_a_push_on_a_slab_before_endless_water() -> None:
    r, e = _pushed(2e-6)
    print("VA13", e, "residual", r.residual)
    assert max(r.residual) <= 1e-10 and e[0] <= 0.01 and e[1:3].max() <= 0.02


@pytest.mark.xfail(strict=True, reason="pre-registered VA13 FAILED on the first run: the balance of the energy is open by 1.8e-8 (limit "
                   "1e-10), rounding in a free slab ten thousand times stiffer than steel; 2e-13 in the pipe of VA14")
def test_va13_energy_of_a_very_stiff_slab() -> None:
    r, _ = _pushed(8e-6)
    print("VA13 energy", r.gap())
    assert r.gap() <= 1e-10


@pytest.mark.xfail(strict=True, reason="pre-registered VA13 FAILED on the first run: half a metre away, after 50 cells, the kink at the "
                   "front is off by 3.2 % (limit 2 %); a smooth push is met to 1 % (VA17)")
def test_va13_the_front_half_a_metre_away() -> None:
    _, e = _pushed(2e-6)
    print("VA13 front", e[3])
    assert e[3] <= 0.02


@pytest.mark.xfail(strict=True, reason="pre-registered VA13 FAILED on the first run: order 1.1 (limit 1.8) for a push that comes at once: "
                   "the slab itself rings with 0.04 % of the velocity; the order for a smooth push is that of VA17")
def test_va13_order_for_a_push_at_once() -> None:
    err = [_pushed(dt)[1][0] for dt in (8e-6, 4e-6)]
    print("VA13 order", math.log2(err[0] / err[1]))
    assert math.log2(err[0] / err[1]) >= 1.8


# ------------------------------------------------------------------------------------------------- VA17
def test_va17_a_smooth_push() -> None:
    """The same slab under s(t) = sin(pi t/T)^2 for a time T = 200 us: m dv/dt + rho c v = s, in closed form."""
    T, a = 2e-4, WATER.rho * WATER.c / 78.5
    b = 2 * math.pi / T

    def answer(s: np.ndarray) -> np.ndarray:                                         # rho c v at the time s after the start
        def until(x: Any) -> Any:
            return 0.5 * (1 - np.exp(-a * x)) - 0.5 * a * (a * np.cos(b * x) + b * np.sin(b * x) - a * np.exp(-a * x)) / (a * a + b * b)
        return np.asarray(np.where(s < T, until(np.minimum(s, T)), until(T) * np.exp(-a * np.maximum(s - T, 0.0))))
    err = [_pushed(dt, lambda t: math.sin(math.pi * t / T) ** 2 if t < T else 0.0, answer, 2.1e13, 6e-4)[1] for dt in (8e-6, 4e-6, 2e-6)]
    order = np.log2(err[0] / err[1])
    print("VA17", err, "order", order)
    assert err[-1].max() <= 0.01 and order.min() >= 1.8


# ------------------------------------------------------------------------------------------------- VA14
def _pipe(L: float, cells: int) -> tuple[WetStructure, float, float, float, float]:
    a, b = 0.05, 0.052
    part = ElasticModel(rectangle(1, cells, b - a, L, "Q9", (a, 0.0)), STEEL, "axisymmetric")
    part.fix(lambda x: x[:, 0] > 0.0, "y")
    w = WetStructure(part, SoundModel(rectangle(4, cells, a, L, "Q9"), WATER, around=True))
    w.join("right", "left", "wall")
    c, soft = pipe(210e9, 0.3, a, b, WATER.rho, WATER.c)
    return w, c, soft, a, b


def test_va14_natural_frequencies_of_a_pipe() -> None:
    w, c, _, _, _ = _pipe(2.0, 40)
    f = w.modes(3).frequencies[:3]
    print("VA14", c, f / (np.arange(1, 4) * c / 4.0) - 1)
    assert np.abs(f / (np.arange(1, 4) * c / 4.0) - 1).max() <= 0.01


def test_va14_water_hammer() -> None:
    """Water that flows in at one end at once: pressure rho c' v behind a front with the speed c' of the soft pipe."""
    w, c, soft, a, _ = _pipe(2.0, 80)
    w.fluid.moves("bottom", 1.0, "valve")
    ramp, dt = 2e-4, 1e-5
    axis = int(np.argmin(np.abs(w.fluid.mesh.points - [0.0, 1.0]).sum(axis=1)))
    wall = int(np.argmin(np.abs(w.s.nodes - [a, 1.0]).sum(axis=1)))
    r = w.history(None, dt, 140, lambda u, v, p: (p[axis], u[2 * wall]), walls=lambda t: min(t / ramp, 1.0))
    p, u = np.array(r.watched).T
    jump = WATER.rho * c
    i = int(np.argmax(p >= 0.5 * jump))
    arrives = r.t[i - 1] + (0.5 * jump - p[i - 1]) / (p[i] - p[i - 1]) * dt
    late = r.t > 1.0 / c + 2 * ramp
    print("VA14 jump", p[late].mean() / jump, p[late].min() / jump, p[late].max() / jump, "arrives", arrives / (1.0 / c + ramp / 2),
          "wall", u[late].mean() / (jump * soft), "energy", r.gap(), "sound speed", c)
    assert abs(p[late].mean() / jump - 1) <= 0.02 and arrives == pytest.approx(1.0 / c + ramp / 2, rel=0.02)
    assert u[late].mean() == pytest.approx(jump * soft, rel=0.03) and r.gap() <= 1e-10


# ------------------------------------------------------------------------------------------------- VA15
@pytest.mark.ngsolve
def test_va15_a_wall_between_two_rooms_by_another_code() -> None:
    pytest.importorskip("ngsolve", reason="NGSolve not installed")
    from _ngsolve_sound import wall_between_rooms
    Z = (0.8 + 0.4j) * WATER.rho * WATER.c
    P = np.array([[0.3, 0.55], [0.8, 0.1], [1.3, 0.6], [1.7, 0.25]])
    part = ElasticModel(rectangle(2, 40, 0.02, 0.8, "Q9", (1.0, 0.0)), STEEL, "strain")
    part.fix("bottom")
    part.fix("top")
    for f in (60.0, 150.0, 420.0):
        water = SoundModel(pieces(rectangle(20, 16, 1.0, 0.8, "Q9"), rectangle(16, 16, 0.78, 0.8, "Q9", (1.02, 0.0))), WATER)
        water.moves(at(0, 0.0), 1e-3, "drum")
        water.lining(at(0, 1.8), Z, "end")
        w = WetStructure(part, water)
        w.join(at(0, 1.0), "left", "near side")
        w.join(at(0, 1.02), "right", "far side")
        r = w.at(f)
        p, u = wall_between_rooms(P, f, (WATER.rho, WATER.c), (210e9, 0.3, 7850.0), Z, 1e-3)
        here = r.sound.pressure(P)
        mid = int(np.argmin(np.abs(part.mesh.points - [1.01, 0.4]).sum(axis=1)))
        print("VA15", f, np.abs(here - p).max() / np.abs(p).max(), abs(r.u[2 * mid] / u[0] - 1))
        assert np.abs(here - p).max() <= 0.01 * np.abs(p).max() and abs(r.u[2 * mid] / u[0] - 1) <= 0.01


# ------------------------------------------------------------------------------------------------- VA16
def test_va16_refusals() -> None:
    part = slab(0.0, 0.02, k=1e7)
    air = tube(0.02, 1.0, 10, AIR)
    w = WetStructure(part, air)
    with pytest.raises(ModelError, match="touch nowhere"):
        w.modes(2)
    with pytest.raises(ModelError, match="apart"):
        w.join("left", "left")
    w.join("left", "right", "face")
    with pytest.raises(ModelError, match="two joints"):
        w.join("left", "right", "face")
    with pytest.raises(ModelError, match="nothing moves"):
        w.at(100.0)
    with pytest.raises(ModelError, match="no load case"):
        w.at(100.0, "pull")
    with pytest.raises(ModelError, match="one for every unknown"):
        w.at(100.0, np.ones(3))
    with pytest.raises(ModelError, match="thick"):
        WetStructure(part, SoundModel(rectangle(2, 2), AIR, 1.0))
    with pytest.raises(ModelError, match="dimensions"):
        WetStructure(part, SoundModel(box(1, 1, 1), AIR))
    with pytest.raises(ModelError, match="bodies of revolution"):
        WetStructure(part, SoundModel(rectangle(2, 2), AIR, around=True))
    with pytest.raises(ValueError, match="loss"):
        WetStructure(part, air, loss=1.0)
    with pytest.raises(ModelError, match="loss factor belongs"):
        lossy = WetStructure(part, air, loss=0.1)
        lossy.join("left", "right")
        lossy.history(None, 1e-5, 2)
    air.lining("right", lambda omega: 400.0 + 1j * omega, "felt")
    with pytest.raises(ModelError, match="the same real number"):
        w.history(None, 1e-5, 2)
    with pytest.raises(ModelError, match="closed fluid"):
        w.modes(2)
    with pytest.raises(ValueError, match="accelerated or plain"):
        w.history(None, 1e-5, 2, rounds="fast")
    with pytest.raises(ModelError, match="not flat"):
        SoundModel(_ring(1.0, 2.0, 2, 4), AIR, around=True).plane_wave(near(1.0), 1.0)
