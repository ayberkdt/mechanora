"""A panel that lets less sound through and is not heavier: the thickness goes up and down along it.

    python examples/foundations/quiet_panel.py                    # about 2 min
    python examples/foundations/quiet_panel.py --json panel.json

A strip of aluminium, 0.5 m wide and held at both ends, closes a duct of the same height. A plane wave arrives; between
100 and 300 Hz as little as possible is to go on behind the panel. The strip has sixteen steps of thickness, symmetric
about its middle, from 1 to 4 mm, and may be as heavy as a sheet of 2 mm.

Steps: (1) the uniform sheet; (2) designs from several starts (:func:`toporlogy.optimization.sizing.sizing_study` with
:class:`toporlogy.optimization.sound.BandSound`), the best one is kept; (3) as many random panels of the same mass as
the optimizer looked at; (4) the band at more frequencies; (5) the design again as a solid with its real faces, in
other air.

**What is assumed.** The loss factor 0.02 stands for the losses at the mounting and is a guess: a sheet of aluminium
alone has much less, and the resonances are then sharper. The sound arrives at a right angle in a plane model: panels in
a room hear it from all directions, and a real one has two widths. This shows the method and is not a drawing for use.

Checks: ``docs/foundations/prereg/FD_A06_sound_of_a_design.md``.
"""
from __future__ import annotations

import argparse
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import torch

from toporlogy.core.drawing import Outline, polygon
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.acoustics import SoundMedium, SoundModel
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.vibroacoustics import WetStructure
from toporlogy.optimization.sizing import FrameMass, SizedFrame, SizedGroup, sizing_study
from toporlogy.optimization.sound import BandSound, SoundingFrame, between_frequencies
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

AIR = SoundMedium(1.2, 340.0)
E, NU, RHO = 70e9, 0.33, 2700.0                                                                          # aluminium
WIDTH, SHEET, THIN, THICK, LOSS = 0.5, 2e-3, 1e-3, 4e-3, 0.02
STEPS, BAND = 16, (100.0, 300.0)
MIDDLE, OPEN = 0.5, 1.0                                                  # place of the panel; the layer begins at OPEN


def beside(x: float) -> Any:
    return lambda X: np.abs(X[:, 0] - x) < 1e-9


def together(*parts: Mesh) -> Mesh:
    """One mesh of pieces that do not touch."""
    start = np.cumsum([0, *(len(m.points) for m in parts)])
    return Mesh(np.vstack([m.points for m in parts]),
                np.vstack([m.cells + s for m, s in zip(parts, start, strict=False)]), parts[0].element)


def duct(cells: int = 16, layer: float = 0.3, gap: float = 1e-3) -> tuple[SoundModel, float]:
    """The air on both sides, squares of ``WIDTH / cells``, and the power that the wave brings."""
    left = rectangle(cells, cells, MIDDLE, WIDTH, "Q9")
    n = round(layer / WIDTH * cells)
    right = rectangle(cells + n, cells, OPEN - MIDDLE + n * WIDTH / cells, WIDTH, "Q9", (MIDDLE, 0.0))
    left.points[:, 0] *= (MIDDLE - gap) / MIDDLE
    x = right.points[:, 0]
    right.points[:, 0] = np.where(x < OPEN, OPEN - (OPEN - x) * (OPEN - MIDDLE - gap) / (OPEN - MIDDLE), x)
    air = SoundModel(together(left, right), AIR)
    coming = air.plane_wave(beside(0.0), 1.0, "wave")
    air.absorb_outside(box=((0.0, 0.0), (OPEN, WIDTH)))
    return air, coming


def strip(per: int = 2) -> SizedFrame:
    """The panel as beams, ``per`` for every step; thicknesses from the edge to the middle are the design."""
    m = STEPS * per
    X = np.column_stack([np.full(m + 1, MIDDLE), np.linspace(0.0, WIDTH, m + 1)])
    stiff = Elastic(E / (1.0 - NU ** 2), NU / (1.0 - NU), rho=RHO)                                      # plane strain
    f = Frame(X, np.column_stack([np.arange(m), np.arange(1, m + 1)]), Section.rectangle(1.0, SHEET), stiff)
    f.fix([0, m]).line_load(np.arange(m), [1.0, 0.0], case="pressure")
    step = np.arange(m) // per
    half = np.minimum(step, STEPS - 1 - step)
    return SizedFrame(f, [SizedGroup(f"step {g + 1}", "rectangle", np.flatnonzero(half == g).tolist(),
                                     {"h": (THIN, THICK)}, {"b": 1.0}) for g in range(STEPS // 2)])


def panel_in_the_duct(frequencies: Sequence[float], cells: int = 16, layer: float = 0.3, loss: float = LOSS,
                      places: Any = None) -> tuple[SoundingFrame, float]:
    """The strip between both sides of the air, and the power that arrives."""
    model = strip()
    air, coming = duct(cells, layer)
    wet = WetStructure(model.frame, air, loss)
    faces = ("L2", model.frame.members)
    wet.join(beside(MIDDLE - 1e-3), faces, "front", reach=0.2)
    wet.join(beside(MIDDLE + 1e-3), faces, "back", reach=0.2)
    return SoundingFrame(model, wet, frequencies, places=places), coming


def sizes(model: SizedFrame, x: Any) -> np.ndarray:
    """The sizes of a design vector in [0, 1]."""
    lo, hi = np.array(model.lower), np.array(model.upper)
    return np.asarray(lo + np.asarray(x) * (hi - lo))


def loss_of(response: BandSound, h: Any) -> float:
    """Transmission loss of the band for the thicknesses ``h``."""
    v = response.sound.values(h)[response.rows, response.column]
    return -float(response.of(torch.from_numpy(v)))


def design(response: BandSound, starts: int = 6, most: int = 80, seed: int = 0) -> tuple[np.ndarray, int, list[float]]:
    """The best of the designs from ``starts`` starts: thicknesses, designs that were looked at, loss of every one."""
    model, rng = response.sound.model, np.random.default_rng(seed)
    n, sheet = len(model.names), RHO * WIDTH * SHEET
    best, looked, found = None, 0, []
    for k in range(starts):
        x0 = np.full(n, (SHEET - THIN) / (THICK - THIN)) if k == 0 else rng.uniform(0.0, 1.0, n)
        study = sizing_study(model, response, [Constraint(FrameMass(), sheet)], GCMMA())
        r = study.run(x0=x0, max_iter=most, tol=1e-3)
        looked += study.n_evaluations
        found.append(-r.final.values[response.name] if r.feasible else -np.inf)
        if best is None or found[-1] > best[0]:
            best = found[-1], sizes(model, r.x)
    assert best is not None
    return best[1], looked, found


def random_panels(response: BandSound, n: int, seed: int = 1) -> tuple[np.ndarray, float]:
    """The best of ``n`` random panels that weigh what the sheet weighs."""
    rng, best = np.random.default_rng(seed), (np.zeros(0), -np.inf)
    k = len(response.sound.model.names)
    while n:
        h = rng.uniform(THIN, THICK, k)
        h = THIN + (h - THIN) * (SHEET - THIN) / (h.mean() - THIN)
        if h.max() > THICK:
            continue
        n -= 1
        v = loss_of(response, h)
        if v > best[1]:
            best = h, v
    return best


def outlines(h: Any, layer: float) -> tuple[Outline, Outline, Outline]:
    """Air before the panel, panel, air behind it, with the real faces of the thicknesses ``h``."""
    t = np.concatenate([h, np.asarray(h)[::-1]])
    y = np.linspace(0.0, WIDTH, STEPS + 1)
    face = [(0.5 * float(a), float(q)) for a, lo, hi in zip(t, y, y[1:], strict=False) for q in (lo, hi)]
    keep = [face[0]]
    for a, b, c in zip(face, face[1:], face[2:], strict=False):
        if b not in (a, c) and not a[0] == b[0] == c[0]:
            keep.append(b)
    keep.append(face[-1])
    front, back = ([(MIDDLE + s * d, q) for d, q in keep] for s in (-1.0, 1.0))
    n, end = len(keep) - 1, OPEN + layer
    solid = Outline(polygon([*front, *back[::-1]], [*["front"] * n, "high", *["back"] * n, "low"]))
    before = Outline(polygon([(0.0, 0.0), *front, (0.0, WIDTH)], ["floor", *["front"] * n, "ceiling", "wave"]))
    behind = Outline(polygon([(end, 0.0), (end, WIDTH), *back[::-1]], ["end", "ceiling", *["back"] * n, "floor"]))
    behind.line(polygon([(OPEN, 0.0), (OPEN, WIDTH)], closed=False), "open")
    return before, solid, behind


def real_panel(h: Any, layer: float = 0.6, size: float = 0.04, solid: float = 1e-3, across: float = 3.0
               ) -> tuple[ElasticModel, WetStructure, float]:
    """The panel as a solid of T6 cells, the same between air of T6 cells, and the power that arrives. ``size``: of the
    cells of the air, ``solid``: of those of the panel, with at least ``across`` over the thickness."""
    before, body, behind = outlines(h, layer)
    m = mesh_outline(body, solid, "T6", layers=across)
    a, b = (mesh_outline(o, size, "T6", near={k: 5e-3}, layers=0.0) for o, k in ((before, "front"), (behind, "back")))
    part = ElasticModel(m, Elastic(E, NU, rho=RHO), "strain").fix("low").fix("high")
    both = together(a, b)
    both.facet_sets.update(front=a.facet_sets["front"], wave=a.facet_sets["wave"],
                           back=b.facet_sets["back"] + np.array([a.n_cells, 0]))
    air = SoundModel(both, AIR)
    coming = air.plane_wave("wave", 1.0, "in")
    air.absorb_outside(box=((0.0, 0.0), (OPEN, WIDTH)))
    wet = WetStructure(part, air, LOSS)
    wet.join("front", "front", reach=0.05)
    wet.join("back", "back", reach=0.05)
    return part, wet, coming


def with_real_faces(h: Any, frequencies: Sequence[float], **how: float) -> np.ndarray:
    """Transmission loss at every frequency of :func:`real_panel`."""
    _, wet, coming = real_panel(h, **how)
    return np.array([10.0 * np.log10(coming / -wet.at(float(f)).power()["layer"]) for f in frequencies])


def band_loss(frequencies: Any, losses: Any) -> float:
    """The transmission loss of a band from those at its frequencies: the powers are added."""
    f, w = np.asarray(frequencies, float), 10.0 ** (-0.1 * np.asarray(losses, float))
    return float(-10.0 * np.log10(np.sum(0.5 * np.diff(f) * (w[1:] + w[:-1])) / (f[-1] - f[0])))


def main() -> None:
    q = argparse.ArgumentParser(description=(__doc__ or "").split("\n")[0])
    q.add_argument("--json", help="write the results to this file")
    q.add_argument("--starts", type=int, default=6)
    a = q.parse_args()
    listed = np.arange(BAND[0], BAND[1] + 1.0, 2.0)
    sound, coming = panel_in_the_duct(listed)
    aim = BandSound.transmission(sound, "layer", coming)
    sheet = np.full(STEPS // 2, SHEET)
    h, looked, found = design(aim, a.starts)
    other = random_panels(aim, looked)
    finer = between_frequencies(aim, h, 4)
    few = np.arange(BAND[0], BAND[1] + 1.0, 4.0)
    real = [band_loss(few, with_real_faces(v, few)) for v in (sheet, h)]
    out = {"thickness of the steps [mm]": [round(1e3 * float(v), 3) for v in h],
           "mass over the sheet": float(np.mean(h) / SHEET), "designs looked at": looked,
           "transmission loss, 100 to 300 Hz [dB]": {
               "uniform sheet": loss_of(aim, sheet), "design": loss_of(aim, h),
               "every start": [float(v) for v in found], "best of as many random panels": other[1],
               "design at four times as many frequencies": -finer.finer,
               "with real faces, uniform sheet": real[0], "with real faces, design": real[1]}}
    print(json.dumps(out, indent=2))
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
