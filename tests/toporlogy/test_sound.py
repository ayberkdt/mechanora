"""Sound in cavities, at absorbing walls and into the open (docs/foundations/prereg/FD_A01_sound.md)."""
from __future__ import annotations

import math
import warnings
from typing import Any

import numpy as np
import pytest
from scipy.special import hankel2, spherical_jn, spherical_yn

from toporlogy.core.drawing import Outline, polygon
from toporlogy.core.validity import ValidityWarning
from toporlogy.fem.mesh.acoustics import (SoundField, SoundMedium, SoundModel, dry_air, sound_level, total_level)
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.planar import mesh_outline

AIR = SoundMedium(1.2, 340.0)
RC = AIR.rho * AIR.c


def h1(x: Any) -> Any:
    """Spherical Hankel function of the second kind of the order 1: a wave that leaves, with e^{i omega t}."""
    return spherical_jn(1, x) - 1j * spherical_yn(1, x)


def dh1(x: Any) -> Any:
    return spherical_jn(1, x, True) - 1j * spherical_yn(1, x, True)


# ------------------------------------------------------------------------------------------------- AC1
@pytest.mark.parametrize(("element", "n"), [("H8", (20, 15, 10)), ("T10", (6, 5, 4)), ("Q9", (12, 9)), ("T6", (12, 9))])
def test_ac1_natural_frequencies_of_a_box(element: str, n: tuple[int, ...]) -> None:
    L = (2.0, 1.5, 1.0)[:len(n)]
    m = SoundModel((box if len(n) == 3 else rectangle)(*n, *L, element), AIR)
    r = m.modes(12)
    idx = np.stack(np.meshgrid(*[np.arange(12)] * len(n), indexing="ij"), -1).reshape(-1, len(n))
    exact = np.sort(0.5 * AIR.c * np.sqrt(((idx / np.array(L)) ** 2).sum(axis=1)))[:len(r.frequencies)]
    err = np.abs(r.frequencies[1:] / exact[1:] - 1)
    print("AC1", element, "zero", r.frequencies[0], "exact", exact[1:4], "largest error", err.max())
    assert r.frequencies[0] == 0.0 and np.ptp(r.shapes[:, 0]) <= 1e-6 * np.abs(r.shapes[:, 0]).max()
    assert err.max() <= 0.01 and r.proof.negative == 0


def test_ac1_a_cube_has_equal_frequencies() -> None:
    r = SoundModel(box(8, 8, 8, 1.0, 1.0, 1.0, "H8"), AIR).modes(4)                # tetrahedra are not the same along x, y and z
    print("AC1 cube", r.frequencies, [g.tolist() for g in r.proof.groups])
    assert [len(g) for g in r.proof.groups][:2] == [1, 3] and np.ptp(r.frequencies[1:4]) <= 1e-3 * r.frequencies[1]
    two = SoundModel(rectangle(8, 8, 1.0, 1.0, "Q9"), AIR)
    two.pressure("top")                                                             # an open side: a quarter of a wave
    f = two.modes(3).frequencies
    assert f[0] == pytest.approx(AIR.c / 4, rel=1e-4) and f[1] == pytest.approx(AIR.c / 2 * math.sqrt(1.25), rel=1e-3)


# ------------------------------------------------------------------------------------------------- AC2
def _tube(element: str, cells: int, L: float = 1.0, fluid: Any = AIR) -> SoundModel:
    m = SoundModel(rectangle(cells, 1, L, 0.02, element), fluid, 0.05)
    m.moves("left", 1e-3)
    return m


@pytest.mark.parametrize(("element", "cells", "order"), [("Q4", (40, 80), 1.9), ("Q9", (10, 20), 3.8)])
def test_ac2_a_piston_in_a_tube(element: str, cells: tuple[int, int], order: float) -> None:
    f, L = 300.0, 1.0
    k = 2 * math.pi * f / AIR.c
    for end in ("rigid", "soft"):
        err = []
        for n in cells:
            m = _tube(element, n)
            if end == "soft":
                m.pressure("right", 0.0)
            r = m.at(f)
            x = m.mesh.points[:, 0]
            exact = -1j * RC * 1e-3 * np.cos(k * (L - x)) / math.sin(k * L) if end == "rigid" else \
                1j * RC * 1e-3 * np.sin(k * (L - x)) / math.cos(k * L)
            err.append(float(np.abs(r.p - exact).max() / np.abs(exact).max()))
            P = np.column_stack([np.linspace(0.05, 0.95, 7), np.full(7, 0.013)])
            v = r.velocity(P)[:, 0]
            back = 1e-3 * np.sin(k * (L - P[:, 0])) / math.sin(k * L) if end == "rigid" else \
                1e-3 * np.cos(k * (L - P[:, 0])) / math.cos(k * L)
        print("AC2", element, end, err, "order", math.log2(err[0] / err[1]), "velocity", np.abs(v - back).max() / np.abs(back).max())
        assert err[1] <= 0.01 and math.log2(err[0] / err[1]) >= order
        assert np.abs(v - back).max() <= 0.05 * np.abs(back).max()


# ------------------------------------------------------------------------------------------------- AC3
def _reflection(r: SoundField, f: float, L: float = 1.0) -> complex:
    """From the pressures at two places of a tube: p = P (e^{-ikx} + R e^{ikx}) with x from the wall."""
    k = 2 * math.pi * f / AIR.c
    a, b = 0.55, 0.62
    pa, pb = r.pressure([[a, 0.01], [b, 0.01]])
    xa, xb = a - L, b - L
    M = np.array([[np.exp(-1j * k * xa), np.exp(1j * k * xa)], [np.exp(-1j * k * xb), np.exp(1j * k * xb)]])
    P, back = np.linalg.solve(M, [pa, pb])
    return complex(back / P)


@pytest.mark.parametrize("Z", [1.0, 3.0, 0.5 - 1.2j, 0.05 + 2j, 1e6])
def test_ac3_what_a_wall_sends_back(Z: complex) -> None:
    for f in (200.0, 700.0):
        m = _tube("Q9", 30)
        m.lining("right", Z * RC)
        r = m.at(f)
        R, exact = _reflection(r, f), (Z - 1) / (Z + 1)
        k = 2 * math.pi * f / AIR.c
        P = -1e-3 * RC / (np.exp(1j * k) * -1 + exact * np.exp(-1j * k))                             # incoming wave
        lost = 1 - abs(R) ** 2
        share = -r.power()["right"] / (abs(P) ** 2 / (2 * RC) * 0.02 * 0.05)
        print("AC3", Z, f, R, exact, "absorbed", lost, "from the power", share)
        assert abs(R - exact) <= 0.01 and -1e-3 <= lost <= 1 + 1e-9 and abs(share - (1 - abs(exact) ** 2)) <= 0.01


def test_ac3_a_wall_that_depends_on_the_frequency() -> None:
    """A thin plate on a spring in front of a tube: r + i(w m - s/w); at its resonance it takes the most."""
    r0, mass, s = 0.8 * RC, 0.5, 0.5 * (2 * math.pi * 400.0) ** 2
    lost = []
    for f in (250.0, 400.0, 600.0):
        m = _tube("Q9", 30)
        m.lining("right", lambda w: r0 + 1j * (w * mass - s / w))
        R = _reflection(m.at(f), f)
        z = (r0 + 1j * (2 * math.pi * f * mass - s / (2 * math.pi * f))) / RC
        assert abs(R - (z - 1) / (z + 1)) <= 0.01
        lost.append(1 - abs(R) ** 2)
    print("AC3 resonator", lost)
    assert lost[1] > max(lost[0], lost[2]) and lost[1] == pytest.approx(1 - (0.2 / 1.8) ** 2, abs=0.01)


# ------------------------------------------------------------------------------------------------- AC4
def test_ac4_the_ledger_of_the_power() -> None:
    mesh = rectangle(24, 16, 1.2, 0.8, "Q9")
    m = SoundModel(mesh, SoundMedium(1.2, 340.0, 0.01), 0.3)
    m.moves("left", lambda x: 1e-3 * (1 + 1j * x[:, 1]), "drum")
    m.source([0.71, 0.33], 2e-4 - 1e-4j, "horn")
    m.lining("top", (2 + 1j) * RC, "felt")
    m.absorb_outside(box=([0.0, 0.0], [1.0, 0.8]))
    r = m.at(500.0)
    w = r.power()
    given = _tube("Q9", 20)
    given.movers.clear()
    given.pressure("left", 1.0 - 2.0j)
    given.lining("right", 1.7 * RC)
    q = given.at(410.0).power()
    print("AC4", w, q)
    size = sum(abs(v) for k, v in w.items() if k != "rest")
    assert set(w) == {"drum", "horn", "felt", "fluid", "layer", "rest"} and abs(w["rest"]) <= 1e-10 * size
    assert w["felt"] < 0 and w["fluid"] < 0 and w["layer"] < 0 and w["drum"] + w["horn"] > 0
    assert abs(q["rest"]) <= 1e-10 * q["given pressure"] and q["given pressure"] > 0


# ------------------------------------------------------------------------------------------------- AC5, AC6
def _shell(a: float, b: float, nr: int, nt: int, half: bool = False) -> Mesh:
    """Section x >= 0 of the space between two spheres (Q9, curved), from the axis above to the axis below or the plane."""
    m = rectangle(nr, nt, 1.0, 1.0, "Q9")
    r, t = a + (b - a) * m.points[:, 0], (0.5 if half else 1.0) * math.pi * (1.0 - m.points[:, 1])
    X = np.stack([r * np.sin(t), r * np.cos(t)], 1)
    X[np.abs(X) < 1e-14] = 0.0
    return Mesh(X, m.cells, "Q9")


def _sphere(a: float, b: float, nr: int, nt: int, velocity: Any, open_way: str, inner: float = 0.0, half: bool = False) -> SoundModel:
    mesh = _shell(a, b, nr, nt, half)
    m = SoundModel(mesh, AIR, around=True)
    m.moves(lambda x: np.hypot(x[:, 0], x[:, 1]) < a * (1 + 1e-9), velocity, "ball")
    if open_way == "border":
        m.leaves(lambda x: np.hypot(x[:, 0], x[:, 1]) > b * (1 - 1e-9), [0.0, 0.0], "away")
    else:
        m.absorb_outside(ball=([0.0, 0.0], inner))
    return m


@pytest.mark.parametrize("ka", [0.5, 2.0, 5.0])
@pytest.mark.parametrize("open_way", ["border", "layer"])
def test_ac5_a_sphere_that_breathes(ka: float, open_way: str) -> None:
    a = 0.1
    k = ka / a
    f = k * AIR.c / (2 * math.pi)
    m = _sphere(a, 0.3, 12, 16, 1.0, open_way, 0.2)
    r = m.at(f)
    P = np.array([[0.12, 0.05], [0.0, 0.17], [0.09, -0.15]])
    R = np.linalg.norm(P, axis=1)
    exact = RC * 1j * ka / (1 + 1j * ka) * a / R * np.exp(-1j * k * (R - a))
    err = np.abs(r.pressure(P) / exact - 1)
    power = 4 * math.pi * a ** 2 * RC * ka ** 2 / (1 + ka ** 2) / 2
    far = r.beyond([[3.0, 0.0, 4.0], [0.0, 0.0, -5.0]], turns=96)
    efar = np.abs(far / (RC * 1j * ka / (1 + 1j * ka) * a / 5.0 * np.exp(-1j * k * (5.0 - a))) - 1)
    print("AC5", ka, open_way, "near", err.max(), "power", r.power()["ball"] / power, "at 5 m", efar.max())
    assert err.max() <= 0.01 and abs(r.power()["ball"] / power - 1) <= 0.01 and efar.max() <= 0.01


def test_ac6_a_sphere_that_shakes() -> None:
    """A dipole: the border for one wave is not exact here, the layer does not care."""
    a, out = 0.1, {}
    for ka in (0.5, 2.0):
        k = ka / a
        f = k * AIR.c / (2 * math.pi)
        P = np.array([[0.12, 0.05], [0.0, 0.17], [0.09, -0.15]])
        R = np.linalg.norm(P, axis=1)
        exact = -1j * RC / dh1(ka) * h1(k * R) * P[:, 1] / R
        for way in ("border", "layer"):
            r = _sphere(a, 0.3, 12, 16, [0.0, 1.0], way, 0.2).at(f)
            out[ka, way] = float(np.abs(r.pressure(P) - exact).max() / np.abs(exact).max())
        far = r.beyond([[3.0, 0.0, 4.0], [5.0, 0.0, 0.0]], turns=96)
        ideal = -1j * RC / dh1(ka) * h1(k * 5.0) * 0.8
        out[ka, "at 5 m"] = float(abs(far[0] / ideal - 1))
        assert abs(far[1]) <= 1e-3 * abs(ideal)                                           # nothing beside a dipole
    print("AC6", out)
    assert max(v for (_, w), v in out.items() if w != "border") <= 0.01
    assert out[0.5, "border"] > 3 * out[0.5, "layer"]


# ------------------------------------------------------------------------------------------------- AC7
def test_ac7_the_layer_around_a_box() -> None:
    """A line source in the plane: error with the number of cells across the layer and with the frequency."""
    P = np.array([[0.31, 0.02], [0.33, 0.31], [-0.22, -0.34], [0.01, 0.38]])
    out: dict[tuple[float, int], float] = {}
    for f in (170.0, 680.0, 1360.0):
        k = 2 * math.pi * f / AIR.c
        exact = 1j * 2 * math.pi * f * AIR.rho * -0.25j * hankel2(0, k * np.linalg.norm(P, axis=1))
        for n in (1, 2, 4):
            h = 0.05
            half = 0.4 + n * h
            m = SoundModel(rectangle(round(2 * half / h), round(2 * half / h), 2 * half, 2 * half, "Q9", (-half, -half)), AIR)
            m.source([0.0, 0.0], 1.0)
            m.absorb_outside(box=([-0.4, -0.4], [0.4, 0.4]))
            out[f, n] = float(np.abs(m.at(f).pressure(P) / exact - 1).max())
    print("AC7", {k: round(v, 5) for k, v in out.items()})
    assert max(out[f, 4] for f in (170.0, 680.0, 1360.0)) <= 0.03 and max(out[f, 2] for f in (170.0, 680.0)) <= 0.03
    assert all(out[f, 4] <= out[f, 1] for f in (170.0, 680.0))


# ------------------------------------------------------------------------------------------------- AC8
def test_ac8_a_rigid_floor() -> None:
    """Half a sphere that breathes on a floor is a whole one: mesh of the half, images for the far field."""
    a, ka = 0.1, 2.0
    k = ka / a
    f = k * AIR.c / (2 * math.pi)
    r = _sphere(a, 0.3, 12, 8, 1.0, "layer", 0.2, half=True).at(f)
    X = np.array([[2.0, 0.0, 1.5], [0.0, 0.0, 2.5]])
    exact = RC * 1j * ka / (1 + 1j * ka) * a / 2.5 * np.exp(-1j * k * (2.5 - a))
    with_floor = r.beyond(X, rigid_planes=[(1, 0.0)], turns=96)
    power = 2 * math.pi * a ** 2 * RC * ka ** 2 / (1 + ka ** 2) / 2
    print("AC8", np.abs(with_floor / exact - 1), r.power()["ball"] / power)
    assert np.abs(with_floor / exact - 1).max() <= 0.01 and abs(r.power()["ball"] / power - 1) <= 0.01


# ------------------------------------------------------------------------------------------------- AC9
@pytest.mark.ngsolve
def test_ac9_a_cabin_by_another_code() -> None:
    """A room with a sloping wall, a lining and a vibrating piece of floor, against NGSolve with cells of order 5."""
    pytest.importorskip("ngsolve", reason="NGSolve not installed")
    from _ngsolve_sound import cabin
    corners = [(0.0, 0.0), (0.6, 0.0), (1.4, 0.0), (2.0, 0.0), (2.0, 0.8), (1.5, 1.3), (0.0, 1.3)]
    Z, f = (1.5 - 0.7j) * RC, 260.0
    m = SoundModel(mesh_outline(Outline(polygon(corners)), 0.06, "T6"), AIR)
    m.moves(lambda x: (np.abs(x[:, 1]) < 1e-9) & (x[:, 0] > 0.6 - 1e-9) & (x[:, 0] < 1.4 + 1e-9), 1e-3, "panel")
    m.lining(lambda x: np.abs(x[:, 1] - 1.3) < 1e-9, Z, "roof")
    P = np.array([[0.3, 0.9], [1.0, 0.6], [1.7, 0.4], [1.2, 1.1]])
    here, there = m.at(f).pressure(P), cabin(corners, P, f, AIR.rho, AIR.c, Z, 1e-3)
    print("AC9", np.abs(here / there - 1))
    assert np.abs(here - there).max() <= 0.01 * np.abs(there).max()


# ------------------------------------------------------------------------------------------------- AC10, AC11, AC12
@pytest.mark.parametrize(("element", "cells"), [("Q4", 60), ("Q9", 16)])
def test_ac10_how_far_a_wave_gets_out_of_step(element: str, cells: int) -> None:
    """The phase at the end of a tube of six waves against the estimate; a coarse mesh gives a warning."""
    L, f = 2.04, 1000.0
    m = _tube(element, cells, L)
    m.leaves("right")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ValidityWarning)
        p = m.at(f).pressure([[L, 0.01]])[0]
    k = 2 * math.pi * f / AIR.c
    late = abs(math.degrees(np.angle(p / (RC * 1e-3 * np.exp(-1j * k * L)))))
    print("AC10", element, "measured", late, "estimated", m.lag(f))
    assert 0.5 <= late / m.lag(f) <= 2.0
    with pytest.warns(ValidityWarning, match="out of step"):
        m2 = _tube("Q4", 20, L)
        m2.leaves("right")
        m2.at(f)


def test_ac11_two_fluids() -> None:
    """A wave from one fluid into another at a right angle: T = 2 Z2/(Z1 + Z2)."""
    mesh = rectangle(60, 1, 2.0, 0.02, "Q9")
    mesh.cell_tags = (mesh.cell_centroids()[:, 0] > 1.0).astype(np.int64)
    mesh.regions = {"near": 0, "far": 1}
    other = SoundMedium(3.0, 200.0)
    m = SoundModel(mesh, {"near": AIR, "far": other})
    m.moves("left", 1e-3)
    m.leaves("right")
    f = 250.0
    r = m.at(f)
    Z2, k, k2 = other.rho * other.c, 2 * math.pi * f / AIR.c, 2 * math.pi * f / other.c
    R, T = (Z2 - RC) / (Z2 + RC), 2 * Z2 / (Z2 + RC)
    P = RC * 1e-3 / (np.exp(1j * k) - R * np.exp(-1j * k))                       # v at the piston from both waves
    exact = T * P * np.exp(-1j * k2 * 0.7)
    got = r.pressure([[1.7, 0.01]])[0]
    print("AC11", got, exact)
    assert abs(got / exact - 1) <= 0.01


def test_ac12_levels_and_refusals() -> None:
    a = dry_air()
    assert a.rho == pytest.approx(1.2041, abs=1e-3) and a.c == pytest.approx(343.2, abs=0.1)
    assert float(sound_level(20e-6 * math.sqrt(2))) == pytest.approx(0.0, abs=1e-12)
    assert float(total_level([60.0, 60.0])) == pytest.approx(63.0103, abs=1e-4) and float(sound_level(0.0)) == -math.inf
    mesh = rectangle(10, 10, 1.0, 1.0, "Q4")
    m = SoundModel(mesh, AIR)
    with pytest.raises(ModelError, match="nothing makes a sound"):
        m.at(100.0)
    m.moves("left", 1e-3)
    with pytest.raises(ModelError, match="is taken"):
        m.moves("left", 1e-3)
    with pytest.raises(ModelError, match="outside the fluid"):
        m.source([2.0, 0.5], 1.0)
    with pytest.raises(ModelError, match="not round"):
        m.leaves("right", [0.0, 0.0])
    with pytest.raises(ModelError, match="both sides"):
        m.absorb_outside(box=([0.0, 0.0], [0.75, 1.0]))
    with pytest.raises(ModelError, match="inside the mesh"):
        m.absorb_outside(box=([-1.0, 0.0], [0.7, 1.0]))
    m.lining("right", -1.0 * RC)
    with pytest.raises(ModelError, match="real part"):
        m.at(100.0)
    with pytest.raises(ModelError, match="keeps its sound"):
        m.modes(3)
    with pytest.raises(ValueError, match="rho > 0"):
        SoundMedium(0.0, 340.0)
    with pytest.raises(ModelError, match="for each point"):
        SoundModel(mesh, AIR).moves("top", lambda x: np.ones((3, 3)))
