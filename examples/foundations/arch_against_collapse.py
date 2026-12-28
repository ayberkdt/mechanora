"""An arch that is pressed down: widths chosen against the load at which it really gives way, and against its linear
buckling load instead.

    python examples/foundations/arch_against_collapse.py                      # about 5 min
    python examples/foundations/arch_against_collapse.py --json arch.json

A strip of aluminium, 2 mm thick, spans 200 mm, rises 6 mm in the middle and is held at both ends. It has to carry 100 N
in the middle without snapping through. Its width may change along the span between 5 and 30 mm, the same on both
sides; as little metal as possible is asked for.

Linear buckling says when a perfect arch that does not move would leave its shape. This arch flattens while it is
pressed, and no real one has the drawn shape: here it deviates by 0.14 mm (root mean square) in the shape that takes
away most of its load, of all that are no shorter than some 20 mm. Both together halve what linear buckling promises.

Steps: (1) one width for the whole arch; (2) the lightest widths by linear buckling
(:class:`toporlogy.optimization.buckling.BucklingKS`); (3) the lightest widths by the load at which the deviating arch
gives way (:class:`toporlogy.optimization.collapse.CollapseLoad`); (4) the same for a load that may also stand 10 mm
beside the middle; (5) every arch again with half the cell size, with the load at five places, leaning by 5 degrees, and
with twice the deviation.

**What is assumed.** Plane stress at every place: the width changes slowly. The arch stays elastic, which the strains at
its largest load confirm. Its ends do not give way, which no real mounting does, and it is pushed by a dead load without
inertia. The size of the deviation is a number for this example and nothing that was measured.

Checks: ``docs/foundations/prereg/FD_O04_limit_states.md``.
"""
from __future__ import annotations

import argparse
import json
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import torch

from toporlogy.core.material_data import engineering_material
from toporlogy.design.chain import Chain, Embed
from toporlogy.design.interp import SIMP
from toporlogy.design.manufacturing import Tying
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.optimization.buckling import BucklingKS
from toporlogy.optimization.collapse import CollapseLoad, ShapeDeviation
from toporlogy.optimization.mesh_responses import MeshBuckling
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity, MeshFilterLink, MeshVolume
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA

SPAN, THICKNESS, RISE = 200.0, 2.0, 6.0                                                                    # mm
LOAD, NARROW, WIDE = 100.0, 5.0, 30.0                                                                      # N, mm
SMOOTH, OFF, LENGTH = 15.0, 0.2, 20.0       # mm: filter of the widths, size and shortest length of the deviation
BESIDE, LEAN = 10.0, 5.0                                                                       # mm, degrees


class Widths(torch.nn.Module):
    """0 to 1 → share of the largest width, from ``least`` to 1."""

    def __init__(self, least: float) -> None:
        super().__init__()
        self.least = float(least)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.least + (1.0 - self.least) * x


class Arch:
    """The arch on ``columns`` × ``through`` cells of nine nodes under ``loads`` of 1 N: mm beside the middle, degrees
    from straight down."""

    def __init__(self, columns: int = 40, through: int = 1, loads: Sequence[tuple[float, float]] = ((0.0, 0.0),)
                 ) -> None:
        metal = engineering_material("al_6061_t6")
        self.E, self.nu, self.density = 1e-6 * metal.at("E"), metal.at("nu"), 1e-6 * metal.at("rho")  # MPa, g/mm³
        self.yields = 1e-6 * metal.at("Fcy") / self.E                                                      # strain
        m = rectangle(columns, through, SPAN, THICKNESS, "Q9")
        x, t = m.points[:, 0].copy(), m.points[:, 1] - 0.5 * THICKNESS
        turn = np.arctan(RISE * math.pi / SPAN * np.cos(math.pi * x / SPAN))
        m.points[:, 0], m.points[:, 1] = x - t * np.sin(turn), RISE * np.sin(math.pi * x / SPAN) + t * np.cos(turn)
        self.mesh, self.x, self.columns = m, x, columns
        self.domain: Any = MeshDomain(m)
        self.at = x[m.cells].mean(axis=1)                                                    # along the span, per cell
        ends = np.flatnonzero((x < 1e-9) | (x > SPAN - 1e-9))
        self.elastic = MeshElasticity(self.domain, D_plane_stress(self.nu), np.sort(np.r_[2 * ends, 2 * ends + 1]))
        share = np.zeros(2 * through + 1)
        for k in range(through):                                                             # even over the section
            share[2 * k:2 * k + 3] += np.array([1.0, 4.0, 1.0]) / (6.0 * through)
        self.load = np.zeros((self.domain.ndof, len(loads)))
        for j, (beside, lean) in enumerate(loads):
            on = np.flatnonzero(np.abs(x - 0.5 * SPAN - beside) < 1e-9)
            if len(on) != len(share):
                raise ValueError(f"no section of the mesh lies {beside:g} mm beside the middle")
            on, a = on[np.argsort(t[on])], math.radians(lean)
            self.load[2 * on, j], self.load[2 * on + 1, j] = share * math.sin(a), -share * math.cos(a)
        self.wave = np.zeros(self.domain.ndof)                              # where the search for the worst one begins
        self.wave[1::2] = np.sin(2.0 * math.pi * x / SPAN)

    def deviation(self, size: float = OFF) -> ShapeDeviation:
        return ShapeDeviation(size * self.wave, True, LENGTH)

    def collapse(self, case: int = 0, size: float = OFF) -> CollapseLoad:
        """The largest load has to be LOAD."""
        return CollapseLoad(self.elastic, LOAD, self.deviation(size), 0.2 * THICKNESS, most=5.0 * RISE, case=case)

    def study(self, by: str, cases: Sequence[int] = (0,), mirrored: bool = True, least: float = NARROW) -> Study:
        """Least metal for LOAD ``by`` collapse or by linear buckling."""
        d, k = self.domain, np.rint(self.at / SPAN * self.columns - 0.5).astype(int)
        k = np.minimum(k, self.columns - 1 - k) if mirrored else k
        first = np.unique(k, return_index=True)[1]
        chain = Chain([Tying(d, [first[k]]), Embed(d), MeshFilterLink(d, SMOOTH), Widths(least / WIDE)])
        limits = [Constraint(self.collapse(c), 1.0, name=f"collapse {c}") for c in cases] if by == "collapse" else [
            Constraint(BucklingKS(4, 100.0, c, 1.0), 1.0 / LOAD, name=f"buckling {c}") for c in cases]
        return Study(d, self.elastic, self.load, chain, SIMP(d, self.E * WIDE, 1.0, 1e-12), MeshVolume(d), limits,
                     GCMMA(move=0.2))

    def widths(self, study: Study, x: np.ndarray) -> np.ndarray:
        """(columns, 2): place along the span and width there, mm."""
        w = WIDE * study.evaluate(x, gradients=False).xphys.reshape(-1)
        order = np.argsort(self.at[:self.columns])
        return np.column_stack([self.at[:self.columns][order], w[:self.columns][order]])

    def judge(self, table: np.ndarray, size: float = OFF, case: int = 0) -> dict[str, float]:
        """A width for every place of the span: grams, linear buckling load and the load at which it gives way, N."""
        w = np.interp(self.at, table[:, 0], table[:, 1])
        c = self.collapse(case, size)
        top = c.limit(self.E * w, self.load[:, case])
        U = self.elastic.solve(torch.from_numpy(self.E * w), self.load[:, [case]]).numpy()[:, 0]
        mu = MeshBuckling(self.elastic).modes(self.E * w, self.E * w, U, 1)[0]
        return {"mass": float(self.density * w @ self.domain.cell_volume), "buckling": float(1.0 / mu[0]),
                "collapse": math.inf if top is None else top.load, "strain": c.strain()}


def lightest(arch: Arch, by: str, cases: Sequence[int] = (0,), **options: Any) -> dict[str, Any]:
    s = arch.study(by, cases, **options)
    r = s.run(np.full(s.n_var, 0.6), max_iter=80, tol=2e-3)
    return {"widths": arch.widths(s, r.x), "study": s, "result": r}


def main(argv: Sequence[str] | None = None) -> dict[str, Any]:
    p = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    p.add_argument("--json", help="write the numbers to this file")
    a = p.parse_args(argv)
    arch, fine = Arch(loads=[(0.0, 0.0), (BESIDE, 0.0)]), Arch(80, 2, loads=[
        (0.0, 0.0), (0.5 * BESIDE, 0.0), (BESIDE, 0.0), (0.0, LEAN)])
    flat = np.array([[0.0, 1.0], [SPAN, 1.0]])
    even = flat * [1.0, LOAD / arch.judge(flat)["collapse"]]                             # the load goes with the width
    tables = {"one width": even, "by linear buckling": lightest(arch, "buckling")["widths"],
              "by collapse": lightest(arch, "collapse")["widths"],
              "by collapse, two places": lightest(arch, "collapse", (0, 1))["widths"]}
    out: dict[str, Any] = {}
    print(f"required: {LOAD:g} N. Mass [g], linear buckling load, load at which the arch gives way [N]; the same 5 and "
          f"10 mm beside the middle, leaning by {LEAN:g} degrees, twice the deviation; mass if it is widened until "
          "it holds in the middle [g]")
    for name, w in tables.items():
        q = fine.judge(w)
        other = [fine.judge(w, case=k)["collapse"] for k in (1, 2, 3)] + [fine.judge(w, 2.0 * OFF)["collapse"]]
        out[name] = {**q, "other": other, "widths": w.tolist()}
        print(f"{name:>24}: {q['mass']:6.2f} g  {q['buckling']:7.1f}  {q['collapse']:6.1f}  "
              + "  ".join(f"{v:6.1f}" for v in other)
              + f"  {q['mass'] * LOAD / q['collapse']:6.2f} g   strain {q['strain']:.2e} of {fine.yields:.2e}")
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


if __name__ == "__main__":
    main()
