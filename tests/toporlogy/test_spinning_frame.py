"""GP_G17a: a shaft of beams that turns (docs/foundations/prereg/GP_G17a_spinning_frame.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.model import Elastic, ModelError
from toporlogy.fem.spinning_frame import SpinningFrame

E, NU, RHO, L, D = 210e3, 0.3, 7.85e-9, 600.0, 40.0


def shaft(turn: np.ndarray | None = None, back: bool = False, n: int = 24) -> Frame:
    X = np.column_stack([np.linspace(0, L, n + 1), np.zeros((n + 1, 2))]) @ (np.eye(3) if turn is None else turn).T
    m = np.stack([np.arange(n), np.arange(1, n + 1)], axis=1)
    f = Frame(X, m[:, ::-1] if back else m, Section.tube(D), Elastic(E=E, nu=NU, rho=RHO), shear=False)
    return f.fix(0, ["x", "y", "z", "rx"]).fix(n, ["y", "z"]) if turn is None else f.fix(0, ["x", "y", "z"]).fix(n, ["x", "y", "z"])


def by_hand(k: int, rate: float) -> tuple[float, float]:
    s, b = Section.tube(D), k * math.pi / L
    a, g, c = RHO * s.A + RHO * s.Iy * b * b, 2 * RHO * s.Iy * b * b * rate, E * s.Iy * b ** 4
    root = math.sqrt(g * g + 4 * a * c)
    return (g + root) / (2 * a), (root - g) / (2 * a)


def test_sf1_sf2_round_shaft_on_two_pins() -> None:
    s, worst = SpinningFrame(shaft()), 0.0
    for rate in (0.0, 800.0, 3000.0):
        m = s.modes(rate, 9)
        for k in (1, 2, 3):
            for sense, w in zip((1, -1), by_hand(k, rate), strict=True):
                at = np.abs(m.lam.imag / w - 1)
                i = int(np.argmin(at + (0.0 if rate == 0.0 else 9.0 * (m.whirl * sense < 0.5))))
                worst = max(worst, float(at[i]))
    sec, b = Section.tube(D), np.arange(1, 4) * math.pi / L
    want = np.sqrt(E * sec.Iy * b ** 4 / (RHO * sec.A - RHO * sec.Iy * b * b))
    got = s.critical_speeds(3)
    print("SF1", worst, "SF2", got.speeds / want - 1)
    assert worst < 2e-3 and np.abs(got.speeds / want - 1).max() < 1e-4 and (got.whirl > 0.999).all()
    assert abs(s.G + s.G.T).max() < 1e-12 * abs(s.G).max()


@pytest.mark.parametrize("thick", [10.0, 300.0])
def test_sf3_overhung_disc(thick: float) -> None:
    R, l = 100.0, 250.0
    m = RHO * math.pi * R * R * thick
    Id, Ip = m * (3 * R * R + thick * thick) / 12, m * R * R / 2
    f = Frame([[0, 0, 0], [l, 0, 0]], [[0, 1]], Section.tube(D), Elastic(E=E, nu=NU), shear=False).fix(0)
    f.mass_at(1, m, np.diag([Ip, Id, Id]))
    s = SpinningFrame(f, discs={1: Ip})
    EI = E * math.pi * D ** 4 / 64
    k = np.array([[12 * EI / l ** 3, -6 * EI / l ** 2], [-6 * EI / l ** 2, 4 * EI / l]])                    # deflection, tilt
    worst = 0.0
    for rate in (0.0, 300.0, 900.0, 2000.0, 6000.0):
        # (k11 − mω²)(k22 − Id ω² + Ip Ω ω) = k12², ω of both signs: forward above zero
        r = np.roots([m * Id, -m * Ip * rate, -(m * k[1, 1] + Id * k[0, 0]), Ip * rate * k[0, 0], np.linalg.det(k)])
        r = np.sort(np.abs(r.real))
        q = s.modes(rate, 8)
        bend = np.sort(q.lam.imag[np.linalg.norm(q.shapes[1, 1:3], axis=0) > 1e-6 * np.abs(q.shapes[1]).max(axis=0)])
        worst = max(worst, float(np.abs(bend[:4] / r - 1).max()))
    # ω = Ω: a line in Ω²
    c = np.roots([m * (Id - Ip), -(m * k[1, 1] + (Id - Ip) * k[0, 0]), np.linalg.det(k)])
    want = np.sort(np.sqrt(c[c > 0]))
    got = s.critical_speeds(4).speeds
    print("SF3", thick, worst, got, want)
    assert worst < 1e-9 and len(got) == len(want) == (1 if Ip > Id else 2) and np.abs(got / want - 1).max() < 1e-9


def test_sf4_bearings_that_differ() -> None:
    m, ky, kz = 5e-3, 2000.0, 5000.0                                                    # tonnes, N/mm for each of two bearings
    f = Frame([[0, 0, 0], [100, 0, 0], [200, 0, 0]], [[0, 1], [1, 2]], Section.tube(60.0), Elastic(E=1e9, nu=0.0), shear=False)
    f.fix(0, ["x", "rx"]).spring([0, 2], {"y": ky, "z": kz}).mass_at(1, m, 1e-3 * np.eye(3))
    s = SpinningFrame(f)
    EI = 1e9 * math.pi * 60.0 ** 4 / 64
    soft = 200.0 ** 3 / (48 * EI)
    want = np.sqrt(1 / (m * (1 / (2 * np.array([ky, kz])) + soft)))
    got = s.critical_speeds(2, forward=False).speeds
    e, sense = 1e-4, []
    for rate in (0.7 * want[0], 0.5 * (want[0] + want[1]), 1.4 * want[1]):
        u = s.unbalance(rate, 1, e)[1]
        amp = e * rate ** 2 / (m * (want ** 2 - rate ** 2))
        # y = cos, z = sin of the turning unbalance: signs apart mean that the orbit runs backward
        assert np.abs(np.abs(u[1:3]) / np.abs(amp) - 1).max() < 1e-9
        sense.append(float(np.sign((u[1] * np.conj(u[2])).imag)))
    first = sense[0]
    print("SF4", got / want - 1, sense)
    assert np.abs(got / want - 1).max() < 1e-9 and sense == [first, -first, first]


@cad_test
@pytest.mark.slow
def test_sf5_beside_the_solid() -> None:
    pytest.importorskip("gmsh")
    from _cad_templates import cut, joined, rod
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.fem.elements import D_iso
    from toporlogy.fem.rotating import Bearing, RotatingStructure
    from toporlogy.optimization.mesh_responses import MeshModal
    from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
    from toporlogy.workflow.meshing import mesh_part
    from toporlogy.workflow.slender import beam_of
    K = occ()
    s: Any = joined(K, rod(K, (0, 0, 0), (0, 0, 1), 15, 400), rod(K, (0, 0, 100), (0, 0, 1), 20, 200), rod(K, (0, 0, 180), (0, 0, 1), 80, 20))
    part = cad_part(cut(K, s, rod(K, (0, 0, -1), (0, 0, 1), 6, 402)), "rotor")
    steel, k = Elastic(E=E, nu=NU, rho=RHO), 2e4
    b = beam_of(part, steel, 40)
    b.frame.fix(0, ["z", "rz"]).spring([0, b.end], {"x": k, "y": k})
    beams = SpinningFrame(b.frame)
    m = mesh_part(part, 14.0).mesh
    X = m.points
    ends = [np.flatnonzero(np.abs(X[:, 2] - z) < 1e-6) for z in (0.0, 400.0)]
    modal = MeshModal(MeshElasticity(MeshDomain(m), D_iso(NU), np.zeros(0, np.int64)), sigma=-1.0)
    solid = RotatingStructure(modal, E, RHO, bearings=[Bearing(n, k) for n in ends], point=(0.0, 0.0, 0.0))
    one, two = beams.critical_speeds(1).speeds[0], solid.critical_speeds(1)[0][0]
    q, r = beams.modes(0.8 * two, 4), solid.modes(0.8 * two, 8)
    on = np.abs(r.whirl) > 0.5
    seen = np.sort(2 * math.pi * r.seen_from_outside[on])[:2]
    ours = np.sort(q.lam.imag[np.abs(q.whirl) > 0.5])[:2]
    print("SF5 critical", one, two, one / two - 1, "whirl", ours / seen - 1, "volume", sum(
        c.section.A * l for c, l in zip(b.sections, b.frame.L, strict=True)) / part.volume - 1)
    assert abs(one / two - 1) < 0.03 and np.abs(ours / seen - 1).max() < 0.03


def test_sf6_other_ways_round() -> None:
    a = SpinningFrame(shaft())
    m, n = a.modes(1500.0, 4), a.modes(-1500.0, 4)
    assert np.allclose(m.lam.imag, n.lam.imag, rtol=1e-9) and np.allclose(m.whirl, -n.whirl, atol=1e-6) and abs(m.whirl).min() > 0.99
    q = np.linalg.qr(np.random.default_rng(0).normal(size=(3, 3)))[0]
    for back in (False, True):
        t = SpinningFrame(shaft(q, back))                                                               # held in x at both ends
        ref = SpinningFrame(shaft(np.eye(3)))
        x, y = t.modes(1500.0, 4), ref.modes(1500.0, 4)
        assert np.allclose(x.lam.imag, y.lam.imag, rtol=1e-8) and np.allclose(x.whirl, y.whirl, atol=1e-6)
    f = Frame([[0, 0], [1, 0]], [[0, 1]], Section.rectangle(1.0, 1.0), Elastic(E=1.0, rho=1.0))
    with pytest.raises(ModelError, match="plane"):
        SpinningFrame(f)
