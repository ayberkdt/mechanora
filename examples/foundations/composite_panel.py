"""A sandwich panel of a small satellite, from the loads to a stack of plies that can be laid, with one result for every
way in which it can fail.

    python examples/foundations/composite_panel.py                     # about 4 min
    python examples/foundations/composite_panel.py --cells 12          # coarse, about 1.5 min
    python examples/foundations/composite_panel.py --json panel.json --figure panel.png

The panel, 800 × 500 mm, closes a bay of the satellite and rests on frames along its four edges; in its middle sits an
electronics box of 12 kg. Faces of carbon fibre plies, core of honeycomb.

Load cases: launch with 150 N/mm along the short side and 20 g normal to the panel; launch with a shear flow of 60 N/mm
and 20 g the other way; 70 K below the temperature of manufacture with 10 K between the two faces.

Requirements: lowest frequency 60 Hz with the box, bifurcation at 1.5 times the launch loads, factor 1.5 on every
strength and on the growth of delaminations, and only half of the theoretical load for wrinkling and dimpling.

Steps: (1) thicknesses of the ply groups and of the core as continuous variables; (2) whole plies, sequences and core
sheets in steps of 1 mm, lightest combination first, every lighter one excluded, accepted only when it passes on a finer
mesh; (3) all requirements with the real stack on that mesh; (4) an imperfect panel with large deflections; (5) damage
around a hole of 8 mm in a face; (6) delaminations under the outer plies; (7) random vibration and a shock of the
frame: the acceleration of the box takes the place of the 20 g, and the strengths are checked again. Steps 1 to 3 take
the residual stresses of manufacture as a case of their own, steps 4 and 5 leave them out.

**What is measured and what is assumed.** Stiffness, strength and fracture energies of the ply are the measured values
of IM7/8552 in ``measured/im7_8552_ply_camanho_2007``. Everything in :data:`ASSUMED` is a round number of the usual
size: the third direction of the ply, its density and expansion, and all data of the honeycomb. For a real panel they
have to come from data sheets and tests. The loads are invented, and were chosen so that more than one requirement
decides. This is a demonstration of the method and not a design for use: no inserts, no joints, no acoustic load, no
fatigue, no moisture.

Checks: ``docs/foundations/prereg/SD7b_composite_panel.md``, step 7 ``SD9_base_motion.md``.
"""
from __future__ import annotations

import argparse
import json
import math
from collections.abc import Callable
from itertools import product
from pathlib import Path
from typing import Any

import numpy as np
import torch

from toporlogy.core.laminate import Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.ply_damage import PlyElasticity, PlyToughness, matrix_friction, transverse_shear_strength
from toporlogy.core.random_vibration import PSD
from toporlogy.core.sandwich import CoreData, SandwichSection
from toporlogy.core.shock import half_sine
from toporlogy.core.sublaminate import Sublaminate
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.laminate_damage import NotchedLaminate, transfer_length
from toporlogy.fem.shell import ShellMesh, flat_rectangle
from toporlogy.fem.shell_nonlinear import NonlinearShell, imperfect
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import (LaminateModel, LaminatePhysics, LayUp, DesignLayer, PlyMaterial,
                                                    laminate_study)
from toporlogy.optimization.laminate_failure import ply_failure_index
from toporlogy.optimization.laminate_responses import (BucklingRatio, DelaminationIndex, FrequencyRatio,
                                                       InterlaminarIndex, LaminateMass, PlyIndex, ply_constraints)
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.measured_data import read_measured
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.sandwich_responses import SANDWICH_MODES, SandwichIndex, sandwich_constraints
from toporlogy.optimization.stacking import Catalogue, StackingRules, StackingSearch, broken_rules, shell_check
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA

HERE = Path(__file__).resolve().parent
# MPa, t/mm³, 1/K, mm; besides these E3 = E2, G13 = G12, nu13 = nu12, S13 = S12
ASSUMED: dict[str, Any] = {
    "G23": 3130.0, "nu23": 0.45, "S23": 80.0, "ply density": 1.57e-9, "ply expansion": (-0.5e-6, 26e-6),
    "core Ez, GL, GW": (1000.0, 310.0, 150.0), "core density": 5e-11, "core S13, S23": (1.5, 0.85), "core cell": 4.8,
    "core expansion": (23e-6, 23e-6)}
PLY_T = 0.131                                                             # mm, nominal, from the data set
A, B = 800.0, 500.0                                                       # mm
BOX_MASS, BOX = 12e-3, 160.0                                              # t, mm
G0 = 9806.65                                                              # mm/s²
NY, NXY, ACC, DT0, GRADIENT = 150.0, 60.0, 20.0, -70.0, 10.0              # N/mm, N/mm, g, K, K between the faces
F_MIN, BUCKLING, SAFETY, KNOCKDOWN = 60.0, 1.5, 1.5, 0.5
SURFACE = 8e-9                                       # t/mm²: inertia of the panel with cables and small equipment
RANDOM = ((20.0, 50.0, 800.0, 2000.0), (0.01, 0.04, 0.04, 0.01))                                   # Hz, g²/Hz
SHOCK, DAMPING = (10.0, 0.011), 0.05                                                               # half sine: g, s
ANGLES = ((0.0,), (45.0,), (-45.0,), (90.0,))
RULES = StackingRules(balanced=True, min_share=0.1, max_run=2, max_turn=None, outer=(45.0, -45.0))


def materials() -> tuple[PlyMaterial, PlyMaterial, PlyElasticity, PlyToughness, OrthotropicStrength]:
    """Ply, core, and what the damage analysis needs (N, mm, t, s)."""
    d = read_measured(HERE / "measured" / "im7_8552_ply_camanho_2007")
    v = {k: d.value(k) for k in d.text("quantity")}                                       # SI
    E1, E2, G12 = (v[k] / 1e6 for k in ("E1", "E2", "G12"))
    nu = v["nu12"]
    X = [v[k] / 1e6 for k in ("Xt", "Xc", "Yt", "Yc", "S12")]
    ply = PlyMaterial(ElasticTensor.orthotropic(E1, E2, E2, G12, G12, ASSUMED["G23"], nu, nu, ASSUMED["nu23"]),
                      ASSUMED["ply density"], ASSUMED["ply expansion"], OrthotropicStrength(*X, S23=ASSUMED["S23"]),
                      "IM7/8552")
    Ez, GL, GW = ASSUMED["core Ez, GL, GW"]
    core = PlyMaterial(ElasticTensor.orthotropic(1.0, 1.0, Ez, 1.0, GL, GW, 0.0, 0.0, 0.0), ASSUMED["core density"],
                       ASSUMED["core expansion"], None, "honeycomb",
                       CoreData(*ASSUMED["core S13, S23"], ASSUMED["core cell"]))
    tough = PlyToughness(v["G_fibre_tension"] / 1e3, v["G_fibre_compression"] / 1e3, v["G_opening"] / 1e3,
                         v["G_sliding"] / 1e3 / math.cos(math.radians(53.0)), v["G_sliding"] / 1e3)
    return ply, core, PlyElasticity(E1, E2, G12, nu), tough, OrthotropicStrength(
        *X, S23=transverse_shear_strength(X[3]))


class Panel:
    """Mesh, supports, box and load cases for ``cells`` elements along the long side. ``mesh``: the same mesh with a
    different shape. ``fixed``: no deflection on the four edges, and in the plane only what stops a rigid motion;
    ``held``: no motion of the four edges at all."""

    def __init__(self, cells: int = 24, mesh: ShellMesh | None = None) -> None:
        self.nx, self.ny = cells, max(2, round(cells * B / A / 2) * 2)
        flat = flat_rectangle(A, B, self.nx, self.ny)
        self.mesh = flat if mesh is None else mesh
        s, near = flat.node_sets, np.abs(flat.nodes[:, :2] - (0.5 * A, 0.5 * B)) <= 0.5 * BOX + 1e-6
        edge = np.unique(np.concatenate([s[k] for k in ("left", "right", "bottom", "top")]))
        self.fixed = sorted({6 * int(k) + 2 for k in edge} | {6 * int(k) + 1 for k in s["bottom"]} | {0})
        self.held = sorted(6 * int(k) + c for k in edge for c in range(3))
        self.box = np.flatnonzero(near.all(axis=1))
        self.ply, self.core, self.elastic, self.tough, self.damage_strength = materials()

    def model(self, layup: LayUp, variables: list[DesignVariable], held: bool = False) -> LaminateModel:
        m = LaminateModel(self.mesh, layup, variables, self.held if held else self.fixed)
        m.shell.add_point_mass(self.box, BOX_MASS)
        return m

    def loads(self, sh: LaminatedShell, acc: float = ACC) -> np.ndarray:
        """(6 nn, 3) forces of the three cases, with ``acc`` [g] normal to the panel."""
        s = self.mesh.node_sets

        def normal(g: float) -> np.ndarray:
            f = sh.surface_load((0.0, 0.0, SURFACE * g * G0))
            f[6 * self.box + 2] += BOX_MASS * g * G0 / self.box.size
            return f
        one = sh.line_load(s["top"], (0.0, -NY * A, 0.0)) + normal(-acc)
        two = sh.line_load(s["top"], (NXY * A, 0, 0)) + sh.line_load(s["bottom"], (-NXY * A, 0, 0)) + \
            sh.line_load(s["right"], (0, NXY * B, 0)) + sh.line_load(s["left"], (0, -NXY * B, 0)) + normal(acc)
        return np.stack([one, two, 0.0 * one], axis=1)

    @staticmethod
    def temperatures(thickness: float) -> tuple[list[float], list[float]]:
        return [0.0, 0.0, DT0], [0.0, 0.0, GRADIENT / thickness]


# ------------------------------------------------------------------------------------------------- 1 continuous design
def continuous_problem(cells: int) -> Study:
    """Mass and all requirements over the thicknesses of the groups ±45, 0, 90 of a face and of the core."""
    p = Panel(cells)
    v = [DesignVariable("t45", 0.05, 0.8), DesignVariable("t0", 0.05, 0.8), DesignVariable("t90", 0.05, 0.8),
         DesignVariable("c", 6.0, 40.0)]
    face = tuple(DesignLayer(p.ply, a, t) for a, t in ((45.0, "t45"), (-45.0, "t45"), (0.0, "t0"), (90.0, "t90")))
    m = p.model(LayUp(face, True, DesignLayer(p.core, 0.0, "c")), v)
    dT0, dT1 = p.temperatures(20.0)
    c = [Constraint(FrequencyRatio(F_MIN, 6), 1.0), Constraint(BucklingRatio(BUCKLING, 4, cases=[0, 1]), 1.0),
         Constraint(Aggregated(DelaminationIndex(p.tough.matrix_tension), "pmean", 20.0, adaptive=0.5,
                               name="delamination"), 1.0 / SAFETY),
         *ply_constraints(m, "hashin", 1.0 / SAFETY),
         *sandwich_constraints(m, {"wrinkling": KNOCKDOWN, "dimpling": KNOCKDOWN}, 1.0 / SAFETY)]
    return laminate_study(m, p.loads(m.shell), LaminateMass(), c, GCMMA(), dT0, dT1)


def continuous_design(cells: int, iterations: int = 60) -> dict[str, Any]:
    """The lightest continuous design from one start, and the requirements that decide."""
    st = continuous_problem(cells)
    out = st.run(np.array([0.3, 0.3, 0.3, 0.6]), max_iter=iterations, tol=1e-5)
    q = st.interp(torch.tensor(np.asarray(out.x))).tolist()
    ev = st.evaluate(np.asarray(out.x), gradients=False)
    use = {k.key: float(g) + 1.0 for k, g in zip(st.constraints, ev.g, strict=True)}
    return {"thicknesses": dict(zip(("t45", "t0", "t90", "c"), q, strict=True)), "panel_mass_kg": float(ev.f0) * 1e3,
            "feasible": bool(out.feasible), "iterations": out.iterations,
            "active": sorted(k for k, g in use.items() if g > 0.97)}


# ------------------------------------------------------------------------------------------------- 2 whole plies
def laid(p: Panel, half: tuple[float, ...], core: float, held: bool = False) -> tuple[LaminateModel, torch.Tensor]:
    """The model of a finished stack; its only variable is the thickness of the core."""
    face = tuple(DesignLayer(p.ply, a, PLY_T) for a in half)
    v = DesignVariable("c", 0.5 * core, 1.5 * core)
    return (p.model(LayUp(face, True, DesignLayer(p.core, 0.0, "c")), [v], held),
            torch.tensor([float(core)], dtype=torch.float64))


def state_of(p: Panel, half: tuple[float, ...], core: float, acc: float = ACC) -> EvalContext:
    """Displacements of the three load cases of a finished stack."""
    m, q = laid(p, half, core)
    phys = LaminatePhysics(m, *p.temperatures(2 * len(half) * PLY_T + core))
    return EvalContext(None, None, q, phys.solve(q, p.loads(m.shell, acc)), physics=phys)       # type: ignore[arg-type]


def all_margins(p: Panel, half: tuple[float, ...], core: float, acc: float = ACC) -> dict[str, float]:
    """Capacity over requirement (≥ 1: met) of every way to fail, from the complete model of the stack. The entry of the
    frequency is the square of its ratio."""
    ctx = state_of(p, half, core, acc)
    m = ctx.physics.model
    f, b = FrequencyRatio(F_MIN, 6), BucklingRatio(BUCKLING, 4, cases=[0, 1])
    f(ctx)
    b(ctx)
    out = {"frequency": float((f.last[0] / F_MIN) ** 2), "buckling, launch 1": float(b.last[0][0]) / BUCKLING,
           "buckling, launch 2": float(b.last[1][0]) / BUCKLING}
    ply = PlyIndex("hashin", modes="all")
    worst = ply.table(ctx)[0].max(axis=0)
    out.update({k.replace("_", " "): 1.0 / (SAFETY * float(v)) for k, v in zip(ply.mode_names(m), worst, strict=True)})
    for k in SANDWICH_MODES:
        s = SandwichIndex(k, KNOCKDOWN if k != "crimping" else 1.0)
        out[k] = 1.0 / (SAFETY * float(s(ctx).max()))
    out["core shear"] = 1.0 / (SAFETY * float(InterlaminarIndex(part="core")(ctx).max()))
    out["shear between the plies"] = 1.0 / (SAFETY * float(InterlaminarIndex(part="faces")(ctx).max()))
    d = DelaminationIndex(p.tough.matrix_tension)
    worst = d.table(ctx)[0]
    for n in range(1, len(half)):
        top = max(float(w) for w, (k, _, _) in zip(worst, d.interfaces(m), strict=True) if k == n)
        out[f"delamination, {n} outer {'ply' if n == 1 else 'plies'}"] = 1.0 / (SAFETY * top)
    return out


def whole_plies(cells: int, cores: tuple[int, ...] = tuple(range(6, 41)), plies: tuple[int, ...] = (4, 5, 6, 7, 8),
                say: Callable[[str], None] = print) -> dict[str, Any]:
    """The lightest combination of plies per face and core sheet, lightest first (module notes). The search runs on
    ``cells`` elements along the panel. A stack that passes there is computed again on twice as many; when it fails, the
    search asks for as much more as the finer mesh takes away."""
    p, fine, checked, rows = Panel(cells), Panel(2 * cells), 0, []
    ply = Ply(p.ply.stiffness, 0.0, PLY_T, p.ply.alpha, p.ply.rho)
    unit = (2 * PLY_T * ASSUMED["ply density"] * A * B * 1e3, ASSUMED["core density"] * A * B * 1e3)   # kg per ply, mm
    m, q = laid(p, (45.0, -45.0, 0.0, 90.0), 20.0)
    C = m.elements(m.state(q).C)
    u = m.shell.solve(1.0, p.loads(m.shell), C)
    N = [np.einsum("eij,eqj->eqi", C.numpy()[:, :3], m.shell.strains(u[:, c].numpy(), "gauss"))
         for c in (0, 1)]                                                 # hardly depends on the stack: held in one way
    for n, c in sorted(product(plies, cores), key=lambda v: v[0] * unit[0] + v[1] * unit[1]):
        def further(section: LaminateSection, n: int = n, c: int = c) -> dict[str, float]:
            half = tuple(float(v.angle) for v in section.laminate.plies[:n])
            own = ("frequency", "buckling, launch 1", "buckling, launch 2")
            return {k: v for k, v in all_margins(p, half, c).items() if k not in own}
        core = Ply(p.core.stiffness, 0.0, float(c), p.core.alpha, p.core.rho)
        check = shell_check(m.shell, [(v, BUCKLING) for v in N], F_MIN, 4, further)
        s = StackingSearch(Catalogue(ply, ANGLES), n, RULES, check, core)
        need, final, r = 1.0, 0.0, s.run(rounds=40, enough=1.0)           # a bound below it excludes all sequences
        while final < 1.0 and r.margin >= need:
            final = min(all_margins(fine, r.half, c).values())
            if final < 1.0:
                need = 1.0001 * r.margin / final
                r = s.run(rounds=40, enough=need)
        checked += r.checked
        why = "taken" if final >= 1.0 else ("no sequence is stiff enough" if r.bound < need else
                                            f"best sequence fails by {min(r.margins, key=r.margins.__getitem__)}")
        rows.append({"plies": n, "core": c, "panel_mass_kg": n * unit[0] + c * unit[1], "margin": r.margin,
                     "bound": r.bound, "needed": need, "checked": r.checked, "result": why})
        say(f"  {n} plies, core {c} mm, {rows[-1]['panel_mass_kg']:.3f} kg: {why} (margin {r.margin:.3f}, bound "
            f"{r.bound:.3f}, needed {need:.3f}, {r.checked} checked)")
        if final >= 1.0:
            return {"half": r.half, "core": float(c), "panel_mass_kg": rows[-1]["panel_mass_kg"], "checked": checked,
                    "excluded": rows[:-1], "broken_rules": broken_rules(r.half, RULES, (0.0, 45.0, -45.0, 90.0), False)}
    raise RuntimeError("no combination of the lists meets the requirements")


# ------------------------------------------------------------------------------------------------- 3 to 6
def dynamics(p: Panel, half: tuple[float, ...], core: float, modes: int = 8) -> dict[str, Any]:
    """Frequencies, and effective masses as shares of the total along x, y, z, with the edges held in the plane too, as
    by a stiff frame. More supports never lower a frequency, so the requirement was checked on the softer side."""
    m, q = laid(p, half, core, True)
    s = m.state(q)
    assert s.I is not None
    C, I = m.elements(s.C).numpy(), m.elements(s.I).numpy()
    w, phi = m.shell.modes(modes, C=C, I=I)
    mass, total = m.shell.effective_masses(phi, I=I)
    return {"frequencies_hz": (w / (2 * np.pi)).tolist(), "effective_mass_share": (mass / total).tolist(),
            "total_mass_kg": total * 1e3}


def vibration(p: Panel, half: tuple[float, ...], core: float, modes: int = 12) -> dict[str, Any]:
    """Acceleration of the box when the frame moves normal to the panel, in g: three times the root mean square under
    random vibration, and the largest value of a half-sine shock with its upper bound from the shock spectrum. The box
    is most of the mass: the larger of the two takes the place of the 20 g in the launch cases, and the smallest
    capacity over requirement of the strengths and local instabilities is found again."""
    m, q = laid(p, half, core, True)
    s = m.state(q)
    assert s.I is not None
    b = m.shell.base_motion((0.0, 0.0, 1.0), modes, DAMPING, m.elements(s.C).numpy(), m.elements(s.I).numpy())
    rows, dt = 6 * p.box + 2, SHOCK[1] / 200
    rms = float(b.rms(PSD(*RANDOM), 1000)[1][rows].max())
    pulse = np.r_[half_sine(SHOCK[0], SHOCK[1], dt), np.zeros(1600)]
    peak, bound = (float(np.abs(v).max()) for v in (b.history(pulse, dt, rows), b.shock(pulse, dt, "abs")[1][rows]))
    acc = max(3.0 * rms, peak)
    again = {k: v for k, v in all_margins(p, half, core, acc).items() if k != "frequency"}
    worst = min(again, key=again.__getitem__)
    return {"box_rms_g": rms, "box_3_sigma_g": 3.0 * rms, "shock_box_g": peak, "shock_bound_g": bound,
            "acceleration_g": acc, "margin": again[worst], "governing": worst}


def beyond_buckling(p: Panel, half: tuple[float, ...], core: float, amplitude: float = 0.5) -> dict[str, Any]:
    """Launch case 1 with large deflections on a panel with an imperfection in its first buckling shape, towards the
    side to which the load bends it: load factors of the first ply failure and of the wrinkling of a face, and the
    bifurcation of the perfect panel."""
    m, q = laid(p, half, core)
    C, F = m.elements(m.state(q).C), p.loads(m.shell)[:, 0]
    lam, phi = m.shell.buckling(F, 2, C=C.numpy())
    side = float(np.sign(phi[2::6, 0] @ m.shell.solve(1.0, F, C).numpy().ravel()[2::6]))
    bent = Panel(p.nx, imperfect(p.mesh, side * phi[:, 0], amplitude))
    section = laid(bent, half, core)[0].sections(q.numpy())[0]
    sh = LaminatedShell(bent.mesh, section, bent.fixed)
    nl, face = NonlinearShell(sh, bent.loads(sh)[:, 0]), SandwichSection(section.laminate, len(half))
    st = p.ply.strength
    assert st is not None
    on, rows, last = [k for k in range(2 * len(half) + 1) if k != len(half)], [], None
    for f in np.arange(0.05, 1.26, 0.05):                                                        # of the bifurcation
        try:
            last = nl.load_steps([f * float(lam[0])], 1e-8, 30, last)[0]
        except RuntimeError:
            break
        e = nl.strains(last.u)[0].mean(axis=1)
        index = ply_failure_index(np.asarray(section.ply_stresses(e))[:, on], "hashin", st)[0]
        wrinkle = face.wrinkling(face.face_resultants(e), KNOCKDOWN).index
        rows.append((last.factor, float(np.abs(last.u[2::6]).max()), float(index.max()), float(wrinkle.max()),
                     last.rotation))
        if min(rows[-1][2:4]) >= 1.0:
            break
    r = np.array(rows)

    def at(k: int) -> float | None:
        j = np.flatnonzero(r[:, k] >= 1.0)
        i = int(j[0]) if j.size else 0
        return float(np.interp(1.0, r[i - 1:i + 1, k], r[i - 1:i + 1, 0])) if i > 0 else None
    return {"bifurcation": float(lam[0]), "amplitude_mm": amplitude, "first_ply_failure": at(2), "wrinkling": at(3),
            "largest_factor_computed": float(r[-1, 0]), "deflection_mm": float(r[-1, 1]), "rotation": float(r[-1, 4]),
            "path": r.tolist()}


def principal(N: np.ndarray) -> np.ndarray:
    """(..., 2) principal values of the membrane forces (..., 3)."""
    mean, r = 0.5 * (N[..., 0] + N[..., 1]), np.hypot(0.5 * (N[..., 0] - N[..., 1]), N[..., 2])
    return np.stack([mean - r, mean + r], axis=-1)


def hole_in_a_face(p: Panel, half: tuple[float, ...], tension: float, diameter: float = 8.0) -> dict[str, float]:
    """Progressive damage of a face around a hole in tension along x, against the largest principal ``tension`` [N/mm]
    of the faces. Compression is left out: the repository has no measured strength to check the model there. For equal
    shares of 0, 45, −45 and 90 the strength that was measured on a laminate of 24 such plies is returned too."""
    n, s = len(half), p.damage_strength
    layers = [(a, half.count(a) / n) for a in sorted(set(half))]
    m = NotchedLaminate(diameter, 6 * diameter, 18 * diameter, layers, p.elastic, s, p.tough,
                        transfer_length(s, PLY_T), 0.3, 20, spacing=PLY_T, wide="weaken", friction=matrix_friction(s))
    r = m.run(np.r_[np.arange(1, 9) * 0.0005, 0.004 + np.arange(1, 400) * 0.001])
    stress = tension / (n * PLY_T)
    begins = float(r.stress[int(np.argmax(r.dissipated.sum(axis=1) > 0.0))])
    out = {"strength_mpa": r.strength, "first_damage_mpa": begins, "face_stress_mpa": stress,
           "margin": r.strength / (SAFETY * stress), "passed_largest_load": float(r.ok)}
    if len(layers) == 4 and len({v for _, v in layers}) == 1:
        d = read_measured(HERE / "measured" / "im7_8552_open_hole_camanho_2007")
        near = np.flatnonzero(np.abs(d.column("diameter") * 1e3 - diameter) < 1e-9)
        if near.size:
            out["tested_mpa"] = float(d.column("strength")[near[0]] / 1e6)
    return out


def delaminations(ctx: EvalContext, half: tuple[float, ...], core: float, G: float) -> list[dict[str, Any]]:
    """For every interface of the faces: smallest circular delamination that opens at the required factor on the loads,
    and the bound of the energy release rate over the critical value ``G``. The last row, the face from the core, has no
    critical value in the data."""
    lam = ctx.physics.model.sections(np.array([core]))[0].laminate
    T, rows = Panel.temperatures(lam.thickness), []
    assert ctx.U is not None
    e = [ctx.physics.model.shell.strains(ctx.U[:, c].numpy())[:, 0, :6] for c in range(3)]
    for n in range(1, len(half) + 1):
        size, energy = [], []
        for top in (False, True):
            s = Sublaminate(lam, n, top)
            N = SAFETY * np.concatenate([s.forces(e[c], T[0][c], T[1][c]) for c in range(3)])
            size.append(float(s.opening(N).min()))
            energy.append(float(s.growth(N).max()))
        rows.append({"outer_plies": n, "opens_from_mm": min(size), "energy_n_mm": max(energy),
                     "energy_over_critical": max(energy) / G if n < len(half) else None})
    return rows


def run(cells: int = 24, say: Callable[[str], None] = print) -> dict[str, Any]:
    say("1 continuous thicknesses")
    first = continuous_design(cells)
    say(f"  {first['panel_mass_kg']:.3f} kg, {({k: round(v, 3) for k, v in first['thicknesses'].items()})} mm, active: "
        f"{', '.join(first['active'])}")
    say("2 whole plies, lightest combination first")
    second = whole_plies(cells, say=say)
    half, core = tuple(second["half"]), second["core"]
    say(f"  face {half}, core {core:g} mm, {second['panel_mass_kg']:.3f} kg")
    fine = Panel(2 * cells)
    third, dyn, ctx = all_margins(fine, half, core), dynamics(fine, half, core), state_of(fine, half, core)
    say("3 capacity over requirement with the real stack on the finer mesh")
    for k, v in third.items():
        say(f"  {k:32s} {v:8.2f}")
    say(f"  frequencies {np.round(dyn['frequencies_hz'][:4], 1)} Hz; share of the mass that moves normal to the panel "
        f"{np.round(np.array(dyn['effective_mass_share'])[:4, 2], 3)}")
    fourth = beyond_buckling(Panel(cells), half, core)
    say("4 launch case 1 with an imperfection of {amplitude_mm} mm: bifurcation {bifurcation:.2f}, first ply failure "
        "{first_ply_failure:.2f}, wrinkling {wrinkling:.2f} times the load".format(**fourth))
    forces = SandwichIndex("wrinkling").face_resultants(ctx)[0].numpy()
    fifth = hole_in_a_face(fine, half, float(principal(forces).max()))
    say("5 hole of 8 mm in a face in tension: strength {strength_mpa:.0f} MPa, stress {face_stress_mpa:.0f} MPa, "
        "capacity over requirement {margin:.2f}".format(**fifth) +
        ("; tested with 24 such plies: {tested_mpa:.0f} MPa".format(**fifth) if "tested_mpa" in fifth else ""))
    sixth = delaminations(ctx, half, core, fine.tough.matrix_tension)
    say("6 delaminations at 1.5 times the loads")
    for r in sixth:
        g = r["energy_over_critical"]
        say(f"  under {r['outer_plies']}: opens from {r['opens_from_mm']:.1f} mm, energy at most "
            f"{r['energy_n_mm']:.4f} N/mm" +
            (f", {g:.2f} of the critical value" if g is not None else " (face from core: critical value not known)"))
    seventh = vibration(fine, half, core)
    say("7 moving frame: box at {box_3_sigma_g:.1f} g (three times the rms of random vibration) and {shock_box_g:.1f} "
        "g (shock, at most {shock_bound_g:.1f}); with {acceleration_g:.1f} g in the launch cases the smallest capacity "
        "over requirement is {margin:.2f} ({governing})".format(**seventh))
    fourth.pop("path")
    return {"assumed": ASSUMED, "continuous": first, "whole_plies": second, "margins": third, "dynamics": dyn,
            "beyond_buckling": fourth, "hole": fifth, "delaminations": sixth, "vibration": seventh,
            "governing": min(third, key=third.__getitem__)}


def figure(result: dict[str, Any], path: str, most: float = 6.0) -> None:
    """Capacity over requirement of every way to fail."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, soft = "#191919", "#666666"
    names = {"frequency": "lowest frequency (squared)", "crimping": "shear crimping of the core"}
    v = {names.get(k, k): x for k, x in result["margins"].items()}
    for key, name in (("first_ply_failure", "first ply"), ("wrinkling", "wrinkling")):
        if result["beyond_buckling"][key] is not None:
            v[f"{name}, large deflections"] = result["beyond_buckling"][key] / SAFETY
    v["hole of 8 mm in a face, tension"] = result["hole"]["margin"]
    v["random vibration and shock"] = result["vibration"]["margin"]
    rows = sorted(v.items(), key=lambda q: q[1], reverse=True)
    beyond, rows = [(k, x) for k, x in rows if x > most], [(k, x) for k, x in rows if x <= most]
    fig, ax = plt.subplots(figsize=(9.0, 0.32 * len(rows) + 1.5), layout="constrained")
    ax.barh([k for k, _ in rows], [x for _, x in rows], height=0.62, color="#257de0")
    for i, (_, x) in enumerate(rows):
        ax.text(x + 0.05, i, f"{x:.2f}", va="center", color=ink, fontsize=9)
    ax.plot([1.0, 1.0], [-0.6, len(rows) - 0.4], color=ink, lw=1.2)
    ax.text(1.0, len(rows) - 0.35, "required", ha="center", va="bottom", color=ink, fontsize=9)
    w = result["whole_plies"]
    face = "/".join(f"{a:g}" for a in w["half"])
    ax.set_title(f"Capacity over requirement: {w['panel_mass_kg']:.2f} kg, faces [{face}], core {w['core']:g} mm\n",
                 loc="left", fontsize=11, color=ink)
    ax.set_xlabel("above the scale: " + ", ".join(f"{k} {x:.0f}" for k, x in reversed(beyond)), loc="left", fontsize=9,
                  color=soft)
    ax.set_xticks([])
    ax.tick_params(length=0, labelsize=9, labelcolor=ink)
    for side in ax.spines.values():
        side.set_visible(False)
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cells", type=int, default=24)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--figure", default="")
    a = ap.parse_args()
    result = run(a.cells)
    if a.json:
        a.json.write_text(json.dumps(result, indent=1, default=float) + "\n", encoding="utf-8")
    if a.figure:
        figure(result, a.figure)
