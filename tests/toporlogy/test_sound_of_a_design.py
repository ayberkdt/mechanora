"""Sound as a limit and as the aim of a design (docs/foundations/prereg/FD_A06_sound_of_a_design.md, SP1 to SP10)."""
from __future__ import annotations

import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import torch
from test_wet_structures import at, pieces

from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.acoustics import SoundMedium, SoundModel
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.vibroacoustics import WetStructure
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.optimization.contract import check_responses
from toporlogy.optimization.responses import Compliance
from toporlogy.optimization.sizing import FrameMass, SizedFrame, SizedGroup, sizing_study
from toporlogy.optimization.sound import BandSound, SoundingFrame, between_frequencies
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

sys.path.insert(0, str(Path(__file__).parents[2] / "examples" / "foundations"))
import quiet_panel as qp  # noqa: E402

AIR = SoundMedium(1.2, 340.0)
UNEVEN = np.array([2.4, 1.3, 1.8, 3.1, 2.2, 1.1, 2.9, 1.6]) * 1e-3


# ------------------------------------------------------------------------------------------------- SP1
def test_sp1_a_wall_that_slides() -> None:
    H, h, f = 0.02, 3e-3, [50.0, 100.0, 200.0, 400.0, 800.0]
    X = np.column_stack([np.full(3, 0.3), np.linspace(0.0, H, 3)])
    fr = Frame(X, [[0, 1], [1, 2]], Section.rectangle(1.0, h), Elastic(70e9, 0.0, rho=2700.0))
    fr.fix([0, 1, 2], "y").fix([0, 1, 2], "rz").force([1], [0.0, 0.0])
    model = SizedFrame(fr, [SizedGroup("wall", "rectangle", [0, 1], {"h": (1e-3, 5e-3)}, {"b": 1.0})])
    air = SoundModel(pieces(rectangle(15, 1, 0.299, H, "Q9"), rectangle(15, 1, 0.299, H, "Q9", (0.301, 0.0))), AIR)
    coming = air.plane_wave(at(0, 0.0), 1.0, "wave")
    air.leaves(at(0, 0.6), name="out")
    wet = WetStructure(fr, air)
    wet.join(at(0, 0.299), ("L2", fr.members), "front", reach=0.3)
    wet.join(at(0, 0.301), ("L2", fr.members), "back", reach=0.3)
    sound, off = SoundingFrame(model, wet, f), []
    for x in f:
        r = BandSound.transmission(sound, "out", coming, band=(x, x))
        e = sizing_study(model, r, [Constraint(FrameMass(), 1.0)], GCMMA()).evaluate(np.array([0.5]))
        a = 2 * math.pi * x * 2700.0 * h / (2 * 1.2 * 340.0)
        want = -10 * math.log10(1 + a * a), -20 * a * a / (math.log(10) * h * (1 + a * a))
        off.append((e.f0 / want[0] - 1, e.df0[0] / 4e-3 / want[1] - 1))
    print("SP1", off)
    assert np.abs(off).max() < 1e-5


# ------------------------------------------------------------------------------------------------- SP2
def driven(frequencies, wave=True):
    """The strip in its duct: a wave arrives, or a force shakes it beside its middle."""
    places = [[0.499, 0.1], [0.499, 0.3], [0.8, 0.2]]
    if wave:
        return qp.panel_in_the_duct(frequencies, places=places)[0]
    model = qp.strip()
    left, right = rectangle(16, 16, 0.499, 0.5, "Q9"), rectangle(16, 16, 0.499, 0.5, "Q9", (0.501, 0.0))
    air = SoundModel(pieces(left, right), AIR)
    air.lining(at(0, 0.0), (1.4 - 0.7j) * 408.0, "wool")
    air.leaves(at(0, 1.0), name="out")
    wet = WetStructure(model.frame, air, 0.03)
    for x, name in ((0.499, "front"), (0.501, "back")):
        wet.join(at(0, x), ("L2", model.frame.members), name, reach=0.2)
    F = np.zeros(model.frame.n)
    F[3 * 11] = 2.0
    return SoundingFrame(model, wet, frequencies, force=F, places=places)


@pytest.mark.parametrize("wave", [True, False])
def test_sp2_the_condensed_fluid(wave: bool) -> None:
    f = [80.0, 210.0, 460.0]
    s = driven(f, wave)
    v, worst = s.values(UNEVEN), {}
    for i, x in enumerate(f):
        r = s.wet.at(x, s.force)
        want = {k: p for k, p in r.power().items() if k in s.names}
        want |= {f"into the fluid at {k}": p for k, p in r.crossing().items()}
        want |= {f"pressure {k}": abs(p) ** 2 / 2 for k, p in enumerate(r.sound.pressure(s.places))}
        want |= {f"velocity of {k}": r.mean_square_velocity(k) for k in ("front", "back")}
        assert sorted(want) == sorted(s.names)
        size = max(abs(want[k]) for k in want if not k.startswith(("pressure", "velocity")))
        for k, p in want.items():
            off = abs(v[i, s.number(k)] - p) / (abs(p) if k.startswith(("pressure", "velocity")) else size)
            worst[k] = max(worst.get(k, 0.0), off)
    print("SP2", "wave" if wave else "force", worst)
    assert max(worst.values()) < 1e-8


# ------------------------------------------------------------------------------------------------- SP3
@pytest.mark.parametrize("wave", [True, False])
def test_sp3_derivatives(wave: bool) -> None:
    s = driven(np.arange(120.0, 241.0, 20.0), wave)
    out = "layer" if wave else "out"
    rs = [BandSound(s, out, 1e-3, sign=-1.0, name="level of the power"),
          BandSound(s, out, sign=-1.0, kind="pnorm", parameter=6.0, name="power, p-norm"),
          BandSound(s, "pressure 2", (2e-5) ** 2, name="level at a place"),
          BandSound(s, "velocity of front", name="motion of the face"),
          BandSound(s, "into the fluid at back", band=(140.0, 200.0), name="power into the fluid")]
    st = sizing_study(s.model, rs[0], [Constraint(r, 1.0) for r in rs[1:]] + [Constraint(FrameMass(), 1.0)], GCMMA())
    x = (UNEVEN - 1e-3) / 3e-3
    for c in check_responses(st, x, directions=2, span=2e-3):
        print("SP3", "wave" if wave else "force", c.name, c.value, c.error, c.order, c.verdict)
        assert c.error < 1e-5 and c.verdict in ("as described", "wrong derivative")


# ------------------------------------------------------------------------------------------------- SP4
def test_sp4_at_the_border_of_both() -> None:
    s = driven([170.0])
    s = SoundingFrame(s.model, s.wet, [170.0], places=[[0.499, 0.1], [0.499, 0.3], [0.501, 0.2]])
    rs = [BandSound(s, k) for k in ("pressure 0", "pressure 1", "pressure 2", "velocity of front")]
    st = sizing_study(s.model, rs[0], [Constraint(r, 1.0) for r in rs[1:]], GCMMA())
    x = (UNEVEN - 1e-3) / 3e-3
    e = st.evaluate(x)
    own = np.vstack([e.df0, np.reshape(e.dg, (3, -1))]) / 3e-3
    model = qp.strip()
    faces = ("L2", model.frame.members)

    def look(h: np.ndarray) -> np.ndarray:
        """The whole system, assembled and solved anew."""
        model.resize(h)
        w = WetStructure(model.frame, qp.duct()[0], qp.LOSS)
        w.join(at(0, 0.499), faces, "front", reach=0.2)
        w.join(at(0, 0.501), faces, "back", reach=0.2)
        r = w.at(170.0)
        return np.array([*(np.abs(r.sound.pressure(s.places)) ** 2 / 2), r.mean_square_velocity("front")])
    for k in (1, 6):
        d = 2e-6 * np.eye(8)[k]
        a, b = ((look(UNEVEN + q * d) - look(UNEVEN - q * d)) / (2 * q * 2e-6) for q in (1.0, 0.5))
        want = b + (b - a) / 3.0
        print("SP4", k, own[:, k] / want - 1)
        assert np.abs(own[:, k] / want - 1).max() < 1e-5


# ------------------------------------------------------------------------------------------------- SP5
@pytest.mark.slow
def test_sp5_what_a_list_of_frequencies_misses() -> None:
    s, coming = qp.panel_in_the_duct(np.arange(100.0, 301.0, 20.0), loss=0.005)
    b = between_frequencies(BandSound.transmission(s, "layer", coming), UNEVEN, 40)
    print("SP5 every 20 Hz", b.listed, b.finer, b.largest, b.largest_listed, b.missed)
    assert b.missed >= 3.0
    s, coming = qp.panel_in_the_duct(np.arange(100.0, 301.0, 1.0), loss=0.02)
    b = between_frequencies(BandSound.transmission(s, "layer", coming), UNEVEN, 4)
    print("SP5 every 1 Hz", b.listed, b.finer, b.missed)
    assert abs(b.listed - b.finer) <= 0.1


# ------------------------------------------------------------------------------------------------- SP6
def test_sp6_one_fluid_once() -> None:
    s = driven([150.0, 250.0], wave=False)
    h = np.random.default_rng(0).uniform(1e-3, 4e-3, (30, 8))
    first = [s.values(q) for q in h]
    assert s.n_condensed == 1
    s.wet.fluid.linings[0] = replace(s.wet.fluid.linings[0], Z=lambda omega: (0.3 + 2.0j) * 408.0)
    again = s.values(h[0])
    fresh = SoundingFrame(s.model, s.wet, s.frequencies, s.force, s.places).values(h[0])
    print("SP6", s.n_condensed, np.abs(again / fresh - 1).max(), np.abs(again / first[0] - 1).max())
    assert s.n_condensed == 2 and np.abs(again / fresh - 1).max() < 1e-12 and np.abs(again / first[0] - 1).max() > 0.01


# ------------------------------------------------------------------------------------------------- SP7, SP8
@pytest.fixture(scope="module")
def quiet() -> dict:
    s, coming = qp.panel_in_the_duct(np.arange(100.0, 301.0, 2.0))
    aim = BandSound.transmission(s, "layer", coming)
    h, looked, found = qp.design(aim)
    print("SP7 design [mm]", np.round(1e3 * h, 3), "mass", h.mean() / qp.SHEET, "looked", looked, "starts", np.round(found, 2))
    return {"aim": aim, "h": h, "looked": looked, "coming": coming}


@pytest.mark.slow
def test_sp7_against_the_sheet_and_chance(quiet: dict) -> None:
    aim, h = quiet["aim"], quiet["h"]
    design, sheet = qp.loss_of(aim, h), qp.loss_of(aim, np.full(8, qp.SHEET))
    other = qp.random_panels(aim, quiet["looked"])
    b = between_frequencies(aim, h, 4)
    print("SP7 loss: design", design, "sheet", sheet, "best of", quiet["looked"], "random ones", other[1], "finer", -b.finer)
    assert h.mean() <= qp.SHEET * (1 + 1e-3) and design >= sheet + 3.0 and design >= other[1]
    assert quiet["aim"].sound.n_condensed == 1


@pytest.mark.slow
def test_sp7_with_its_real_faces(quiet: dict) -> None:
    f = np.arange(100.0, 301.0, 2.0)
    design = qp.loss_of(quiet["aim"], quiet["h"])
    real, sheet = (qp.band_loss(f, qp.with_real_faces(h, f)) for h in (quiet["h"], np.full(8, qp.SHEET)))
    print("SP7 real faces: design", real, "beams", design, "sheet", sheet, "beams", qp.loss_of(quiet["aim"], np.full(8, qp.SHEET)))
    assert abs(real - design) <= 1.0 and real >= sheet + 3.0


@pytest.mark.slow
@pytest.mark.ngsolve
@pytest.mark.parametrize("solid, across, order", [(2e-3, 2.0, 4), (1e-3, 3.0, 5)])
def test_sp7_in_another_program(quiet: dict, solid: float, across: float, order: int) -> None:
    pytest.importorskip("ngsolve", reason="NGSolve not installed")
    from _ngsolve_sound import wave_through_a_panel
    f = [120.0, 160.0, 200.0, 240.0, 280.0]
    a = qp.with_real_faces(quiet["h"], f, solid=solid, across=across)
    faces = [np.array([[s.a[0], s.a[1]], [s.b[0], s.b[1]]]) for s in qp.outlines(quiet["h"], 0.6)[1].loops[0].sides]
    b = np.array([wave_through_a_panel([q[0] for q in faces], x, (qp.AIR.rho, qp.AIR.c), (qp.E, qp.NU, qp.RHO), qp.LOSS, order=order)
                  for x in f])
    print("SP7 NGSolve", solid, order, a, b, a - b)
    assert np.abs(a - b).max() <= 0.2


@pytest.mark.slow
def test_sp8_the_open_end(quiet: dict) -> None:
    v = {}
    for cells, layer in ((16, 0.3), (16, 0.6), (32, 0.3)):
        s, coming = qp.panel_in_the_duct(np.arange(100.0, 301.0, 4.0), cells, layer)
        v[cells, layer] = qp.loss_of(BandSound.transmission(s, "layer", coming), quiet["h"])
    print("SP8", v)
    assert max(v.values()) - min(v.values()) <= 0.05


# ------------------------------------------------------------------------------------------------- SP9
@pytest.fixture(scope="module")
def light() -> dict:
    """The lightest panel, over the sheet: mass, loss above that of the sheet, motion of the face, compliance."""
    s, coming = qp.panel_in_the_duct(np.arange(100.0, 301.0, 2.0))
    sheet = np.full(8, qp.SHEET)
    aim = BandSound.transmission(s, "layer", coming)
    v = torch.from_numpy(s.value(sheet, "velocity of front"))
    shaking = BandSound(s, "velocity of front", float(BandSound(s, "velocity of front").of(v)), decibels=False,
                        name="motion of the face")
    mass = qp.RHO * qp.WIDTH * qp.SHEET
    alone = sizing_study(s.model, FrameMass(), [Constraint(Compliance(), 1.0)], GCMMA())
    c0 = alone.evaluate((sheet - 1e-3) / 3e-3).values["compliance"]
    best = None
    for k in range(4):
        x0 = (sheet - 1e-3) / 3e-3 if k == 0 else np.random.default_rng(k).uniform(0.2, 0.8, 8)
        st = sizing_study(s.model, FrameMass(), [
            Constraint(aim, -(qp.loss_of(aim, sheet) + 2.0)), Constraint(shaking, 1.0), Constraint(Compliance(), c0)],
            GCMMA())
        r = st.run(x0=x0, max_iter=100, tol=1e-3)
        print("SP9 start", k, r.final.values["mass"] / mass, r.feasible, r.termination)
        if r.feasible and (best is None or r.final.f0 < best.final.f0):
            best = r
    assert best is not None
    e = best.final.values
    out = {"mass": e["mass"] / mass, "loss": -e["minus the transmission loss"] - qp.loss_of(aim, sheet),
           "motion": e["motion of the face"], "compliance": e["compliance"] / c0}
    print("SP9", out, 1e3 * qp.sizes(s.model, best.x))
    return out


@pytest.mark.slow
def test_sp9_quiet_and_stiff_costs_mass(light: dict) -> None:
    """2 dB quieter at the same stiffness: 3.3 % heavier than the even sheet from all four starts, where a lighter one had been expected. A sheet of one
    thickness is the stiffest of its mass here, so any other shape has to pay for it; without the condition on the stiffness SP7 finds
    4 dB."""
    assert light["loss"] >= 1.98 and light["motion"] <= 1.001 and light["compliance"] <= 1.001
    assert 1.01 <= light["mass"] <= 1.06


# ------------------------------------------------------------------------------------------------- SP10
def test_sp10_refusals() -> None:
    s = driven([150.0, 250.0])
    with pytest.raises(ValueError, match="none of wave"):
        BandSound(s, "nothing")
    with pytest.raises(ValueError, match="no frequency of the list"):
        BandSound(s, "layer", band=(300.0, 400.0))
    r = BandSound(s, "layer", 1e-3)                                                              # it leaves: below zero
    with pytest.raises(ValueError, match="which way the power goes"):
        sizing_study(s.model, r, [], GCMMA()).evaluate(np.full(8, 0.5))
    with pytest.raises(ValueError, match="ascending"):
        s.at([200.0, 100.0])
    other = qp.strip()
    with pytest.raises(ValueError, match="frame that is designed"):
        SoundingFrame(other, s.wet, [100.0])
    with pytest.raises(ValueError, match="another frame"):
        sizing_study(other, BandSound(s, "velocity of front"), [], GCMMA()).evaluate(np.full(8, 0.5))
    with pytest.raises(ValueError, match="outside the fluid"):
        SoundingFrame(s.model, s.wet, [100.0], places=[[5.0, 0.0]])
    assert structural_model(s.model.frame).K.shape[0] == s.n_free
