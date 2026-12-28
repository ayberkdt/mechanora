"""A wing that is swept forward and turns nose down when it bends up: angles and thicknesses of the plies for the least
mass at which it neither diverges nor flutters.

    python examples/foundations/tailored_wing.py                     # about 4 min
    python examples/foundations/tailored_wing.py --json wing.json

The wing of a wind-tunnel model: a flat plate of carbon fibre plies, 300 mm from the root to the tip, 75 mm deep,
swept forward by 30 degrees and held at the root. Bending turns a wing that is swept forward into the wind, and at a low
speed it turns away: divergence. Plies whose fibres point ahead of the span couple bending with a turn the other way.
How much of it is best, and for how much mass, is what is asked here.

Requirements: no divergence and no flutter below 30 m/s at sea level, which is 1.2 times the speed that is flown; the
tip moves by no more than 30 mm under an even load of 100 Pa.

Design: three angles of a symmetric lay-up, the same over the whole wing, and three thicknesses in each of two halves
of the span. Compared with: a lay-up of 0, 45, -45 and 90 degrees with plies of one thickness, and the best thicknesses
of 0 and of balanced 45 and -45 degrees. Then every wing again on finer meshes.

**What is measured and what is assumed.** Stiffness of the ply: the measured values of IM7/8552 in
``measured/im7_8552_ply_camanho_2007``. Its density, G23 and nu23 are round numbers. Plies of any thickness and angle
are a first step, not a lay-up that can be made. Air without viscosity, a thin flat wing, no damping of the structure,
no tunnel walls; nothing here was measured on a wing. It is no clearance for flight.

Checks: ``docs/foundations/prereg/FD_E07_wings_as_a_design.md``.
"""
from __future__ import annotations

import argparse
import json
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.flexible_wing import LatticeAir
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.shell import ShellMesh, flat_rectangle
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.flutter import DesignedWing, SpeedRatio
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, PlyMaterial, laminate_study
from toporlogy.optimization.laminate_responses import DisplacementRatio, LaminateMass
from toporlogy.optimization.measured_data import read_measured
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA

HERE = Path(__file__).resolve().parent
SPAN, CHORD, SWEEP = 0.3, 0.075, -30.0                                                              # m, m, degrees
AIR, SPEED = 1.225, 30.0                                                                            # kg/m³, m/s
LOAD, TIP = 100.0, 0.030                                                                            # Pa, m
ASSUMED = {"G23": 3.13e9, "nu23": 0.45, "density": 1570.0}
THINNEST, THICKEST = 0.05e-3, 0.5e-3                                                                # of a layer, m


def ply() -> PlyMaterial:
    d = read_measured(HERE / "measured" / "im7_8552_ply_camanho_2007")
    v = {k: d.value(k) for k in d.text("quantity")}
    E1, E2, G12, nu = (v[k] for k in ("E1", "E2", "G12", "nu12"))
    return PlyMaterial(ElasticTensor.orthotropic(E1, E2, E2, G12, G12, ASSUMED["G23"], nu, nu, ASSUMED["nu23"]),
                       ASSUMED["density"], name="IM7/8552")


def plate(along: int, across: int) -> ShellMesh:
    """x with the wind, y along the span."""
    m = flat_rectangle(CHORD, SPAN, across, along)
    X = m.nodes.copy()
    X[:, 0] += X[:, 1] * math.tan(math.radians(SWEEP))
    return ShellMesh(X, m.facets, m.node_sets, m.normals)


def layers(kind: str, half: int) -> tuple[DesignLayer, ...]:
    """The lower half of the lay-up of one half of the span; angles count from the span towards the nose."""
    p = ply()
    if kind == "tailored":
        return tuple(DesignLayer(p, f"angle {i}", f"layer {i}, half {half}") for i in (1, 2, 3))
    if kind == "balanced":
        return tuple(DesignLayer(p, a, f"layer {i}, half {half}") for i, a in ((1, 0.0), (2, 45.0), (2, -45.0)))
    return tuple(DesignLayer(p, a, "ply") for a in (0.0, 45.0, -45.0, 90.0))


def wing(kind: str = "tailored", mesh: tuple[int, int] = (10, 3), panels: tuple[int, int] = (4, 8), modes: int = 4,
         speeds: Sequence[float] | None = None, rho: float = AIR) -> tuple[LaminateModel, DesignedWing]:
    """Structure and air. ``mesh``: elements along the span and the chord, ``panels``: along the chord and the span."""
    m = plate(*mesh)
    held = (6 * m.node_sets["bottom"][:, None] + np.arange(6)).ravel()
    middle = m.nodes[m.facets].mean(axis=1)[:, 1]
    ups = [LayUp(layers(kind, h), symmetric=True) for h in (1, 2)]
    names = sorted({n for y in ups for n in y.names})
    v = [DesignVariable(n, *((-90.0, 90.0) if n.startswith("angle") else (THINNEST, THICKEST))) for n in names]
    model = LaminateModel(m, ups, v, held, np.where(middle < 0.5 * SPAN, 0, 1), axis=(0.0, 1.0, 0.0))
    tip = SPAN * math.tan(math.radians(SWEEP))
    air = LatticeAir(LiftingSurface.wing([(0.0, 0.0, CHORD), (SPAN, tip, CHORD)], *panels))
    U = np.linspace(8.0, 60.0, 10) if speeds is None else speeds
    return model, DesignedWing(model, air, rho, U, modes)


def study(model: LaminateModel, air: DesignedWing, required: float = SPEED) -> Study:
    """The least mass within the requirements."""
    sh = model.shell
    corner = int(np.argmax(sh.mesh.nodes[:, 1] - 1e-6 * sh.mesh.nodes[:, 0]))
    return laminate_study(model, sh.pressure_load(LOAD), LaminateMass(), [
        Constraint(SpeedRatio(air, required), 1.0), Constraint(DisplacementRatio([6 * corner + 2], TIP), 1.0)], GCMMA())


def lightest(kind: str, required: float = SPEED, starts: int = 3, most: int = 60, seed: int = 0,
             near: Any = None) -> dict[str, Any]:
    """The lightest feasible design from several starts, or from the design ``near``, with the mass of every start."""
    model, air = wing(kind)
    s, rng, best, masses, switches = study(model, air, required), np.random.default_rng(seed), None, [], 0
    lo, hi = np.array(model.lower), np.array(model.upper)
    angle = np.array([n.startswith("angle") for n in model.names])
    for k in range(starts if angle.any() and near is None else 1):
        p = near if near is not None else np.where(
            angle, 0.0 if k == 0 else rng.uniform(-60.0, 60.0, len(lo)), 0.25e-3)
        r = s.run(x0=(p - lo) / (hi - lo), max_iter=most, tol=1e-3)
        ratio = s.constraints[0].response
        assert isinstance(ratio, SpeedRatio)
        switches += len(ratio.switches())
        ratio.lowest.clear()
        masses.append(r.final.f0 if r.feasible else math.inf)
        if best is None or masses[-1] < best[0]:
            best = masses[-1], lo + r.x * (hi - lo), dict(r.final.values)
    assert best is not None
    return {"kind": kind, "p": best[1], "names": model.names, "mass": best[0], "values": best[2], "starts": masses,
            "switches": switches, "evaluations": s.n_evaluations}


def again(design: dict[str, Any], mesh: tuple[int, int] = (20, 6), panels: tuple[int, int] = (6, 16), modes: int = 8,
          rho: float = AIR) -> dict[str, Any]:
    """The same plies on finer meshes and with more modes: critical speeds, tip and mass."""
    model, air = wing(design["kind"], mesh, panels, modes, rho=rho)
    s = study(model, air)
    x = (design["p"] - np.array(model.lower)) / (np.array(model.upper) - np.array(model.lower))
    v = s.evaluate(np.clip(x, 0.0, 1.0), gradients=False).values
    r = air.search(design["p"])
    return {"speeds": [(c.kind, c.speed, c.omega / (2.0 * math.pi)) for c in r.speeds], "unsure": r.report.unsure,
            "tip": v["displacement_ratio"] * TIP, "mass": v["mass"]}


def main() -> None:
    q = argparse.ArgumentParser(description=(__doc__ or "").split("\n")[0])
    q.add_argument("--json", help="write the results to this file")
    q.add_argument("--starts", type=int, default=3)
    a = q.parse_args()
    out: dict[str, Any] = {}
    for kind in ("quasi-isotropic", "balanced", "tailored"):
        d = lightest(kind, starts=a.starts)
        f = again(d)
        plies = {n: round(float(v) * (1.0 if n.startswith("angle") else 1e3), 3)
                 for n, v in zip(d["names"], d["p"], strict=True)}
        out[kind] = {"mass [g]": 1e3 * d["mass"], "design [degrees, mm]": plies,
                     "of every start [g]": [1e3 * m for m in d["starts"]], "on finer meshes": f["speeds"][:2],
                     "tip [mm]": 1e3 * f["tip"]}
    print(json.dumps(out, indent=2, default=float))
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=2, default=float) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
