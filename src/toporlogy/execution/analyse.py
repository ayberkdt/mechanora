"""Run an analysis file and write what came out: ``python -m toporlogy analyse FILE [--out DIR]``.

The folder gets ``results.json`` (every number of the summary), ``fields.vtu`` (displacements, smooth stresses and
estimated errors for ParaView) and ``report.html`` (:mod:`toporlogy.execution.analysis_report`); with
``output: {store: true}`` also ``results.h5`` (:mod:`toporlogy.execution.stored_results`).

**Problems.** Everything that is wrong with a file, its mesh or its model comes as one
:class:`~toporlogy.configuration.registry.ConfigError` with the place in the file: unknown keys and values out of range,
a drawing that crosses itself, a missing support, supports that contradict each other.

**Verdicts.** A limit is about the magnitude of a value, for ``max_principal`` about the largest tension and for
``min_principal`` about the largest compression. It is ``PASS`` or ``FAIL`` only if the uncertainty of the value does
not reach the limit. For a stress the uncertainty is the difference between the single cells and the smooth stress at
its largest place (:func:`~toporlogy.fem.mesh.recovery.local_spread`), for a displacement the estimated energy error,
for a natural frequency half the square of it, for a temperature the estimated error of the heat flux times the range of
the temperature, in time also the error of the steps. Otherwise, and where the largest stress still grows with every
refinement, the verdict is ``UNVERIFIED``. No verdict says that a part is safe: it compares the numbers of this model
with the limit of the file.

**Histories.** With a section ``history`` the states at the times of its report take the place of the load cases.
``results.json`` has every step with its iterations, the largest displacement, stress and plastic strain, the reactions
and the energies, ``history.csv`` has the same as a table. A limit is judged at the times of the report only, not at
the states beyond them. If the history ends early, a limit that is kept so far is ``UNVERIFIED``. The steps of heat in
time (``heat.time``) are in ``heat.csv``; a limit on its hottest or coldest place holds for all of them.

**Digests.** ``results.json`` holds the digest of the file and, for every load case, of the part and the loads that its
numbers belong to (:meth:`~toporlogy.fem.mesh.model.ElasticModel.case_digests`); a combination has one of its factors
and cases. Two results with the same digest are results of the same problem.

**Evidence** (:func:`rests_on`): the main claims of the library that speak of what this calculation used, what they do
not show, and whether their tests were passed by the code on this machine (:mod:`toporlogy.configuration.claims`).
"""
from __future__ import annotations

import csv
import json
import time
from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import replace
from functools import cached_property
from pathlib import Path
from typing import Any

import numpy as np
import torch

from toporlogy.configuration.analysis import (
    ON_A_PLANE,
    ONE_STRENGTH,
    OWN_STRESSES,
    YIELDING,
    Analysis,
    axis_of,
    place_text,
    read_analysis,
    select,
    touching,
)
from toporlogy.configuration.claims import CLAIMS, claim_state, confirmed_run, label
from toporlogy.configuration.fatigue_section import programme
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.digest import digest
from toporlogy.core.material import Strength
from toporlogy.execution.assumed import assumed, assumed_line
from toporlogy.execution.part_breaking import break_part, breaking_findings, breaking_limit, describe_breaking
from toporlogy.execution.part_fatigue import life_findings, life_limit, worst_life
from toporlogy.execution.part_growth import crack_growth, describe_growth, growth_findings, growth_limit
from toporlogy.execution.part_motion import MotionOutcome, describe_motion, follow, motion_findings, motion_limit
from toporlogy.execution.part_modal_test import (
    compare_with_test,
    describe_modal_test,
    modal_test_findings,
    modal_test_limit,
)
from toporlogy.execution.record import environment
from toporlogy.execution.runs import new_folder
from toporlogy.execution.vibration import Shaken, shake
from toporlogy.fem.mechanisms import MechanismError, SolveResidualError
from toporlogy.fem.mesh.adapt_history import history_error, refine_history
from toporlogy.fem.mesh.breaking import BrokenPart
from toporlogy.fem.mesh.constraints import ConstraintError
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.findings import Finding, check_history, check_mesh, check_model, check_solution
from toporlogy.fem.mesh.goals import GoalError
from toporlogy.fem.mesh.heat_model import HeatHistory, HeatSolution
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.crack_front import FrontResponse, stress_intensities
from toporlogy.fem.mesh.directions import own_stress
from toporlogy.fem.mesh.joints import JointStress, joint_stress
from toporlogy.fem.mesh.notches import (ball_means, corner_exponent, first_means, held_ends, interface_ends, planes_of,
                                        sharp_corners)
from toporlogy.fem.mesh.part_history import HistorySolution
from toporlogy.fem.mesh.sections import LineStress, linearized, section_forces
from toporlogy.fem.mesh.recovery import (
    Adapted,
    ErrorEstimate,
    RecoveredStress,
    adapt,
    estimate_error,
    local_spread,
    recover_stress,
    smooth_field,
    spread_of,
    von_mises_of,
)
from toporlogy.fem.mesh.kernels import DegenerateElementError, Geometry, InvertedElementError
from toporlogy.fem.mesh.life import largest_amplitude
from toporlogy.fem.mesh.second_order import SecondOrder, second_order
from toporlogy.fem.mesh.stability import (
    Buckling,
    buckling,
    deviated,
    mode_errors,
    modes_under,
    vibrating,
    yielded_before,
)
from toporlogy.fem.mesh.touching import ContactSolution, ContactStuck
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.optimization.strength import Criterion
from toporlogy.solvers.amg import IterationError

__all__ = ["LINE_PARTS", "Outcome", "analyse", "check", "describe", "failure_index", "history_rows", "line_measure",
           "rests_on", "run_analysis", "stress_measure"]

_JUDGED = {"upper": "largest pressure", "closed": "share that touches", "friction_used": "share of the friction used"}
_COUNTED = 60_000                                      # unknowns; the modes of larger models are not counted
_FELL = 0.99                                       # of a largest force; less than that is a fall and no wobble
_TAKEN = 0.2                                      # share of the given stresses that is worth a word if it was lost
CRACK_PARTS = ("K_I", "K_II", "K_III", "all modes")
NAMES = {"von_mises": "von Mises stress", "max_principal": "largest principal stress",
         "min_principal": "smallest principal stress", "size": "displacement",
         "plastic": "equivalent plastic strain", "tresca": "Tresca stress",
         "mean": "mean of the normal stresses", "normal": "normal stress", "shear": "shear stress"}
FAILS = {"von_mises": "von Mises", "tresca": "Tresca", "max_principal": "principal stresses",
         "mohr_coulomb": "Mohr-Coulomb", "drucker_prager": "Drucker-Prager", "raghava": "Raghava"}
_VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
_MANY = 150                                            # nodes whose mean over a distance is calculated with a fine rule
EXIT_OK, EXIT_CHECK = 0, 1


def _six(s: np.ndarray, plane: str, nu: Any) -> np.ndarray:
    """All six components of Voigt stresses (…, 3, 4 or 6). Of three in the plane σ_zz is zero (stress) or ν (σ_xx +
    σ_yy) (strain, elastic and not heated); of four zz is the third, in a body of revolution around the axis."""
    if s.shape[-1] == 3:
        zz = nu * (s[..., 0] + s[..., 1]) if plane == "strain" else np.zeros(s.shape[:-1])
        return np.stack([s[..., 0], s[..., 1], zz, 0 * zz, 0 * zz, s[..., 2]], axis=-1)
    if s.shape[-1] == 4:
        return np.concatenate([s[..., :3], np.zeros((*s.shape[:-1], 2)), s[..., 3:]], axis=-1)
    return s


def stress_measure(s: np.ndarray, what: str, plane: str, nu: Any, direction: Any = None) -> np.ndarray:
    """One number from Voigt stresses (…, 3, 4 or 6): ``von_mises``, ``tresca`` (largest less smallest principal
    stress), ``max_principal``, ``min_principal``, ``mean``, a component (``xx`` … ``xy``), or on the plane with the
    normal ``direction`` the stress at a right angle to it (``normal``) and the size of that along it (``shear``)."""
    if what == "von_mises":
        return von_mises_of(s, plane, nu)
    full = _six(s, plane, nu)
    names = ("xx", "yy", "zz", "yz", "xz", "xy")
    if what in names:
        return np.asarray(full[..., names.index(what)])
    if what == "mean":
        return np.asarray(full[..., :3].mean(axis=-1))
    T = np.zeros((*full.shape[:-1], 3, 3))
    for k, (i, j) in enumerate(_VOIGT):
        T[..., i, j] = T[..., j, i] = full[..., k]
    if what in ON_A_PLANE:
        n = axis_of(direction)
        t = T @ n
        across = t @ n
        return np.asarray(across if what == "normal" else np.linalg.norm(t - across[..., None] * n, axis=-1))
    p = np.linalg.eigvalsh(T)
    return np.asarray(p[..., 2] - p[..., 0] if what == "tresca" else p[..., 2 if what == "max_principal" else 0])


def measure_in_axes(s: np.ndarray, what: str, axes: np.ndarray) -> np.ndarray:
    """One number from Voigt stresses (…, 6) in the axes (…, 3, 3) of the material: ``s11``, ``s22`` or ``s12``."""
    return np.asarray(own_stress(s, axes)[..., {"s11": 0, "s22": 1, "s12": 5}[what]])


def _joint_name(q: Mapping[str, Any]) -> str:
    mean = "" if q.get("average") is None else f", mean over {q['average']:g}"
    return f"{q['joint']} stress between {' and '.join(q['between'])}{mean}"


def place_of_normal(q: Mapping[str, Any]) -> str:
    """The ``direction`` of a result as text."""
    v = q["direction"]
    return v if isinstance(v, str) else "(" + ", ".join(f"{x:g}" for x in v) + ")"


def failure_index(s: np.ndarray, kind: str, plane: str, nu: Any, tension: float, compression: float) -> np.ndarray:
    """How close Voigt stresses (…, 3, 4 or 6) bring a material with these strengths to failure: 1 where it fails, in
    proportion to the stresses (:mod:`toporlogy.optimization.strength`)."""
    full = _six(s, plane, nu)
    with torch.no_grad():
        i = Criterion(kind, Strength(tension, compression), eps=0.0).index(torch.as_tensor(full.reshape(-1, 6)))
    return np.asarray(i.numpy().reshape(full.shape[:-1]))


LINE_PARTS = ("membrane", "membrane + bending, first end", "membrane + bending, second end", "all, first end",
              "all, second end")


def line_measure(T: np.ndarray, what: str) -> np.ndarray:
    """One number for each tensor (…, 3, 3) in the axes of a line: ``von_mises``, ``max_principal``, ``min_principal``
    or the normal stress ``through``, ``along`` or ``across``."""
    own = ("through", "along", "across")
    if what in own:
        return np.asarray(T[..., own.index(what), own.index(what)])
    return stress_measure(np.stack([T[..., i, j] for i, j in _VOIGT], axis=-1), what, "solid", 0.0)


def rests_on(a: Analysis, iterative: bool = False) -> list[dict[str, Any]]:
    """The claims that speak of what an analysis uses: statement, whether the code on this machine passed their tests,
    and what they do not show. A part from a mesh file brings no claim about its mesh."""
    kinds = {p.spec["type"] for p in a.parts}
    laws = {m["law"]["type"] for m in a.spec["materials"].values() if m["law"] is not None}
    use = {"mesh_elements": a.is_elastic, "part_analysis": a.is_elastic, "public_benchmarks": True,
           "drawn_meshes": bool(kinds & {"drawing", "extruded", "revolved"}),
           "filled_solids": any(p.free for p in a.parts),
           "cad_meshes": any(p.source is not None for p in a.parts),
           "estimated_error": bool(a.spec["loads"]) and a.spec["history"] is None, "large_models": iterative,
           "error_of_a_goal": a.spec["solve"]["goal"] is not None, "error_beyond_yield": a.spec["history"] is not None,
           "thin_cells": any(p.mesh["thin"] for p in a.parts),
           "stress_intensities": bool(a.spec["cracks"]), "crack_growth": bool(a.spec["growth"]),
           "breaking_parts": bool(a.spec["breaking"]), "modes_of_a_test": bool(a.spec["modal_test"]),
           "vibration_of_parts": bool(a.spec["response"]) or bool(a.spec["modes"]) and a.is_elastic,
           "interface_transfer": any(c["type"] == "tie" for c in a.spec["connections"]),
           "parts_that_touch": bool(touching(a.spec)), "parts_in_motion": bool(a.spec["motion"]),
           "bolts_keep_their_length": any(c["type"] == "bolt" for c in a.spec["connections"]),
           "walls_that_turn_far": any(p.mesh["thin"] for p in a.parts) and a.spec["history"] is not None,
           "stresses_before_the_loads": bool(a.spec["residual"]),
           "layered_walls": any(m["orthotropic"] for m in a.spec["materials"].values()),
           "part_stability": bool(a.spec["buckling"]) or a.spec["modes_under"] is not None,
           "part_beyond_limit": a.spec["history"] is not None and a.spec["history"]["beyond"] is not None,
           "mean_stress": any(q.get("average") for q in [*a.spec["results"], *a.spec["limits"]]),
           "heat_in_parts": a.spec["heat"] is not None,
           "heat_radiation": a.spec["heat"] is not None and (bool(a.spec["heat"]["joints"]) or any(
               b["type"] in ("radiation", "room") for b in a.spec["heat"]["boundaries"])),
           "work_and_heat": a.heats_itself,
           "heat_in_time": a.spec["heat"] is not None and (a.spec["heat"]["time"] is not None or any(
               isinstance(m["k"], Mapping) for m in a.spec["materials"].values())),
           "part_life": any(q["kind"] == "life" for q in a.spec["limits"]) or bool(a.spec["fatigue"]) and not a.spec[
               "growth"], "nearly_incompressible": a.holds_volume,
           "thermal_stress": any(isinstance(m[k], Mapping) for m in a.spec["materials"].values()
                                 for k in ("E", "alpha", "yield")),
           "history_newton": a.spec["history"] is not None,
           "directional_yield": "hill" in laws,
           "chaboche_update": "chaboche" in laws, "finite_j2": "j2" in laws and bool(a.spec["history"]["large"]),
           "ellipticity_limits": bool(laws - set(YIELDING))}
    run = confirmed_run()
    out = []
    for c in CLAIMS:
        if use.get(c.id):
            s = claim_state(c, run)
            out.append({"claim": c.id, "state": label(s), "because": list(s.reasons[:3]), "statement": c.statement,
                        "shown for": c.scope, "not shown": c.not_shown})
    return out


class Outcome:
    """Everything a run knows: the analysis, the solution with its combinations, smooth stresses, the summary."""

    def __init__(self, analysis: Analysis, solution: ModelSolution | None, model: ElasticModel,
                 adapted: Adapted | None, frequencies: np.ndarray, shapes: np.ndarray, seconds: float,
                 buckled: Sequence[Buckling] = (), crooked: Sequence[dict[str, Any]] = (),
                 shaken: Sequence[Shaken] = (), masses: np.ndarray | None = None,
                 say: Callable[[str], None] = lambda s: None, followed: Sequence[MotionOutcome] = (), at_rest: str = ""
                 ) -> None:
        self.analysis, self.solution, self.model, self.adapted = analysis, solution, model, adapted
        self.followed, self.at_rest = list(followed), at_rest
        self.say = say
        self.frequencies, self.shapes, self.buckled = frequencies, shapes, list(buckled)
        self.shaken, self.masses = list(shaken), masses
        self.crooked = list(crooked)
        self.stress: dict[str, RecoveredStress] = {}
        self.lines: dict[tuple[Any, ...], tuple[LineStress, ...]] = {}
        self.joints: dict[tuple[str, ...], JointStress] = {}
        self.fronts: dict[tuple[str, str], list[FrontResponse]] = {}
        self.strain: dict[str, np.ndarray] = {}
        self.fails: dict[tuple[str, str], np.ndarray] = {}
        self.means: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        self.lives: dict[tuple[str, str, str], dict[str, Any]] = {}
        self.grown: dict[str, dict[str, Any]] = {}
        self.broken: dict[str, BrokenPart] = {}
        self.seconds = seconds
        self.notes = list(adapted.notes) if adapted else []
        self.summary = self._summary()

    # ------------------------------------------------------------------ values
    def _error(self, case: str, r: RecoveredStress) -> ErrorEstimate:
        """Estimated error of the energy; of a state of a history with its strains, which the stress alone does not
        tell."""
        assert self.solution is not None
        return (estimate_error if self.history is None else history_error)(self.solution, case, r)

    def recovered(self, case: str) -> RecoveredStress:
        assert self.solution is not None
        if case not in self.stress:
            self.stress[case] = recover_stress(self.solution, case)
        return self.stress[case]

    @property
    def history(self) -> HistorySolution | None:
        """The solution, if it is that of a history."""
        return self.solution if isinstance(self.solution, HistorySolution) else None

    def plastic(self, case: str) -> np.ndarray:
        """Smooth equivalent plastic strain (n_cells, nodes per cell), as the smooth stress."""
        assert self.history is not None
        h, m = self.history, self.model
        if case not in self.strain:
            def own(degree: int) -> np.ndarray:
                p = h.plastic_strain(case, degree)
                return np.zeros((m.mesh.n_cells, 1, 1)) if p is None else p[..., None]
            self.strain[case] = np.maximum(smooth_field(m.mesh, own, m.material_of)[..., 0], 0.0)
        return self.strain[case]

    @cached_property
    def yields(self) -> list[Any]:
        """The yield stress of every material: a number, None, or one for every node of a part that is warm."""
        return self.analysis.yields(self.model)

    def strengths(self, kind: str) -> list[tuple[Any, Any] | None]:
        """(tension, compression) of every material for a criterion of failure; None: the file does not say. For the
        nodes where a yield stress depends on the temperature."""
        out: list[tuple[Any, Any] | None] = []
        for v, own in zip(self.analysis.spec["materials"].values(), self.yields, strict=True):
            q = v.get("strength") or {}
            t, c = q.get("tension"), q.get("compression")
            if kind in ONE_STRENGTH:
                t = c = t or c or own
            out.append(None if t is None or c is None else (t, c))
        return out

    def _index(self, s: np.ndarray, kind: str, cells: np.ndarray) -> np.ndarray:
        """The index of stresses (cells, nodes, k), each with the strengths of its material; NaN without them."""
        m = self.model
        out, of = np.full(s.shape[:-1], np.nan), m.material_of[cells]
        for i, pair in enumerate(self.strengths(kind)):
            on = of == i
            if pair is None or not on.any():
                continue
            warm = isinstance(pair[0], np.ndarray)                              # a yield stress: an index of one number
            out[on] = failure_index(s[on], kind, m.plane, m.materials[i].nu, *((1.0, 1.0) if warm else pair)) / (
                pair[0][m.mesh.cells[cells[on]]] if warm else 1.0)
        return out

    def failure(self, case: str, kind: str) -> np.ndarray:
        """(n_cells, nodes per cell) index of failure from the smooth stress."""
        if (case, kind) not in self.fails:
            self.fails[case, kind] = self._index(self.recovered(case).full, kind, np.arange(self.model.mesh.n_cells))
        return self.fails[case, kind]

    def criteria(self) -> list[str]:
        """The criteria of failure that the file asks for."""
        return list(dict.fromkeys(q["failure"] for key in ("limits", "results") for q in self.analysis.spec[key]
                                  if q["kind"] == "failure"))

    def line(self, case: str, q: Mapping[str, Any]) -> tuple[LineStress, ...]:
        """The stresses of a line through a wall and the two others that show how much the mesh matters."""
        assert self.solution is not None
        a, b = q["line"]
        key = (case, tuple(a), tuple(b))
        if key not in self.lines:
            smooth = self.recovered(case)
            self.lines[key] = tuple(linearized(self.solution, a, b, case, smooth, k)
                                    for k in ("smooth", "cells", "corner"))
        return self.lines[key]

    def _nodes(self, q: Mapping[str, Any]) -> np.ndarray | None:
        """Nodes that a result or a limit is about (None: all)."""
        if q.get("where") is not None:
            return np.asarray(select(self.model, q["where"], False))
        if q.get("at") is not None:
            used = self.model.mesh.used_nodes()
            return used[[int(np.argmin(np.linalg.norm(self.model.mesh.points[used] - np.asarray(q["at"]), axis=1)))]]
        return None

    def stress_values(self, case: str, q: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(values, places, (cell, node of the cell)) of a stress measure at the nodes that a result is about."""
        r, axes = self.recovered(case), self.model.axes
        if q["stress"] in OWN_STRESSES:
            assert axes is not None
            return self._chosen(measure_in_axes(r.full, q["stress"], axes[:, None]), q)
        return self._chosen(stress_measure(r.full, q["stress"], r.plane, r.nu[:, None], q.get("direction")), q)

    @cached_property
    def layer_ends(self) -> set[int]:
        """Nodes at the surface where layers with directions of their own end."""
        m = self.model
        return set() if m.axes is None else set(interface_ends(m.mesh, m.material_of, self._mirrors[0]).tolist())

    @cached_property
    def corners(self) -> dict[int, float]:
        """Nodes at sharp corners that turn inwards, with the angle of the material around them."""
        return sharp_corners(self.model.mesh, mirrors=self._mirrors[0]) if self.analysis.is_elastic else {}

    @cached_property
    def held_edges(self) -> dict[int, tuple[float, float]]:
        """Nodes where a face that is held in all directions, or moves as something rigid, ends at a free one and the
        stress has no finite value: angle of the material there and how the stress grows."""
        m, s = self.model, self.analysis.spec
        if not self.analysis.is_elastic:
            return {}

        def whole(q: Mapping[str, Any]) -> bool:
            return q["components"] == "all" or set("xyz"[:m.dim]) <= set(q["components"])
        every = [c["where"] for c in s["supports"] if c["type"] == "fixed" and whole(c)]
        every += [q["where"] for v in s["loads"].values() for q in v if q["type"] == "displacement" and whole(q)]
        every += [p["where"] for p in s["points"].values() if p["rigid"]]
        held = [np.zeros((0, 2), int)]
        for where in every:
            try:
                f = np.asarray(select(m, where, True))
            except ModelError:                                                                             # nodes only
                continue
            held.append(f[m.mesh.is_boundary(f)])
        nu = np.array([0.3 if v.D is not None else float(v.nu) for v in m.materials])[m.material_of]
        plane = "stress" if m.dim == 2 and m.plane == "stress" and not m.around else "strain"
        return held_ends(m.mesh, np.unique(np.concatenate(held), axis=0), nu, plane, self._mirrors[0])

    @cached_property
    def _mirrors(self) -> tuple[np.ndarray, list[tuple[np.ndarray, float]]]:
        """Facets that a support keeps in their plane and lets slide there, as in a plane of symmetry; the planes."""
        m, out = self.model, [np.zeros((0, 2), int)]
        normals = [np.zeros((0, m.mesh.dim))]
        for c in self.analysis.spec["supports"]:
            if c["type"] != "roller" and not (c["type"] == "fixed" and len(c["components"]) == 1):
                continue
            try:
                f = np.asarray(select(m, c["where"], True))
            except ModelError:                                                                             # nodes only
                continue
            f = f[m.mesh.is_boundary(f)]                                    # a line inside is no plane of symmetry
            normal = m.problem.facet_geometry(f, flat=True)[0].normal
            flat = np.ptp(normal, axis=1).max(axis=1) < 1e-6
            if c["type"] == "fixed":
                flat &= np.abs(normal[:, 0, "xyz".index(c["components"][0])]) > 1.0 - 1e-6
            out.append(f[flat])
            normals.append(normal[flat, 0])
        facets = np.concatenate(out)
        return facets, planes_of(m.mesh, facets, np.concatenate(normals))

    def _at_corner(self, node: int, among: np.ndarray | None = None) -> str:
        """Why the stress at this node is not a stress of the part, or nothing. The largest stress of a mesh can lie
        at the node next to a corner; that counts as the corner if it is among the nodes that are judged (None: all).
        """
        near = self._corner_beside(node, among)
        if near is not None and near != node:
            return "the node next to " + self._at_corner(near)
        if node not in self.corners and node in self.held_edges:
            w, power = self.held_edges[node]
            return (f"the end of a face that is held or moves as something rigid, {w:.0f} degrees of material beside "
                    f"it: the stress has no finite value there, in cells of half the size it is about "
                    f"{2.0 ** (1.0 - power):.2f} times as large. A face that is held softly has one (`springs`, a "
                    "point with `rigid: false`), and so has a mean over a distance (`average`)")
        if node not in self.corners:
            return ("the end of a joint between two layers at the surface: the stress between them has no finite value "
                    "there in general. A mean over a distance has one (`average`)") if node in self.layer_ends else ""
        w = self.corners[node]
        grows = f"in cells of half the size it is about {2.0 ** (1.0 - corner_exponent(w)):.2f} times as large"
        helps = "A round corner has one, and so has a mean over a distance (`average`)"
        if w >= 240.0:
            return (f"a sharp corner with {w:.0f} degrees of material around it: the stress has no finite value there, "
                    f"{grows}. {helps}")
        return (f"a corner with {w:.0f} degrees of material around it. If the drawing is round there, the cells are "
                f"too large to follow it; if it is sharp, the stress has no finite value, {grows}. {helps}")

    def _corner_beside(self, node: int, among: np.ndarray | None = None) -> int | None:
        """The node itself, or one in a cell with it, at which the stress has no finite value."""
        known = {*self.corners, *self.held_edges}
        if not known or node in known:
            return node if known else None
        cells = self.model.mesh.cells
        beside = np.unique(cells[(cells == node).any(axis=1)])
        if among is not None:
            beside = np.intersect1d(beside, among)
        found = [v for v in beside.tolist() if v in known]
        X = self.model.mesh.points
        return min(found, key=lambda v: float(np.linalg.norm(X[v] - X[node]))) if found else None

    def _node_at(self, place: Any) -> int:
        X, used = self.model.mesh.points, self.model.mesh.used_nodes()
        return int(used[np.argmin(np.linalg.norm(X[used] - np.asarray(place), axis=1))])

    def averaged(self, case: str, q: Mapping[str, Any], sign: float | None = 1.0
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(values, places, uncertainties) of a measure of the mean stress over the distance ``q["average"]``
        (:mod:`toporlogy.fem.mesh.notches`) at the nodes that a result is about; of many nodes those with the largest
        value by a first estimate, times ``sign`` or, for None, in magnitude."""
        key = repr((case, sign, [q.get(k) for k in ("stress", "average", "direction", "where", "at", "region")]))
        if key in self.means:
            return self.means[key]
        s, m, r = self.solution, self.model, self.recovered(case)
        assert s is not None
        index, nu = self._chosen(np.zeros(m.mesh.cells.shape), q)[2], np.array([v.nu for v in m.materials])
        pairs, one = np.unique(np.column_stack([m.mesh.cells[index[:, 0], index[:, 1]], m.material_of[index[:, 0]]]),
                               axis=0, return_index=True)
        only = np.asarray(m.mesh.region(q["region"])) if q.get("region") else None
        own = r.full[index[one, 0], index[one, 1]]                                         # the stress at the node
        axes = m.axes[index[one, 0]] if q["stress"] in OWN_STRESSES and m.axes is not None else None

        def measure(t: np.ndarray) -> np.ndarray:
            if axes is not None:
                return measure_in_axes(t, q["stress"], axes)
            return stress_measure(t, q["stress"], r.plane, nu[pairs[:, 1]], q.get("direction"))
        if len(pairs) > _MANY:
            t = first_means(s, pairs[:, 0], pairs[:, 1], q["average"], case, only)
            v = measure(np.where(np.isnan(t), own, t))                             # NaN: cells larger than the distance
            some = np.sort(np.argsort(np.abs(v) if sign is None else sign * v)[-_MANY:])
            pairs, own, axes = pairs[some], own[some], None if axes is None else axes[some]
        b = ball_means(s, r.full, pairs[:, 0], pairs[:, 1], q["average"], case, only, self._mirrors[1])
        v = measure(np.where(np.isnan(b.stress), own, b.stress))
        others = [measure(np.nan_to_num(t)) for t in (b.smooth, b.coarse)]
        off = np.maximum(*(np.abs(o - v) for o in others)) / np.maximum(np.abs(v), 1e-300)
        off = np.where(np.isnan(b.coarse).any(axis=1), 1.0, np.where(v == 0.0, 0.0, off))
        self.means[key] = v, m.mesh.points[pairs[:, 0]], off
        return self.means[key]

    def _chosen(self, v: np.ndarray, q: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Those of the values ``v`` (n_cells, nodes per cell) that a result is about."""
        mesh = self.model.mesh
        on = np.ones(v.shape, bool)
        nodes = self._nodes(q)
        if nodes is not None:
            on &= np.isin(mesh.cells, nodes)
        if q.get("region"):
            on &= np.isin(np.arange(mesh.n_cells), mesh.region(q["region"]))[:, None]
        return v[on], mesh.points[mesh.cells[on]], np.argwhere(on)

    def displacement_values(self, case: str, q: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray]:
        assert self.solution is not None
        u = self.solution.displacement(case)
        nodes = self._nodes(q)
        nodes = self.model.mesh.used_nodes() if nodes is None else nodes
        what = q["displacement"]
        v = np.linalg.norm(u[nodes], axis=1) if what == "size" else u[nodes, "xyz".index(what)]
        return v, self.model.mesh.points[nodes]

    @staticmethod
    def _take(v: np.ndarray, x: np.ndarray, how: str) -> tuple[float, list[float] | None]:
        if how == "mean":
            return float(v.mean()), None
        i = int(np.argmax(v) if how == "max" else np.argmin(v))
        return float(v[i]), [float(c) for c in x[i]]

    # ------------------------------------------------------------------ life
    def six_of(self, cases: Sequence[str]) -> np.ndarray:
        """(cases, n_cells, nodes per cell, 6) smooth stresses with all their components."""
        r = [self.recovered(c) for c in cases]
        return np.stack([_six(v.full, v.plane, v.nu[:, None]) for v in r])

    def six_of_cells(self, cases: Sequence[str], geometry: Geometry, cells: np.ndarray) -> np.ndarray:
        """(cases, cells, points, 6) stresses of single cells, as calculated."""
        assert self.solution is not None
        return np.stack([_six(self.solution.full_stress(c, geometry=geometry, cells=cells), self.model.plane, 0.0)
                         for c in cases])

    def life(self, name: str, q: Mapping[str, Any]) -> dict[str, Any]:
        """The worst place of a programme of loads among those that a limit is about
        (:func:`toporlogy.execution.part_fatigue.worst_life`)."""
        key = (name, repr(q.get("where")), repr(q.get("region")))
        if key not in self.lives:
            self.lives[key] = worst_life(self, name, self._chosen(np.zeros(self.model.mesh.cells.shape), q)[2])
        return self.lives[key]

    def growth(self, name: str) -> dict[str, Any]:
        """How a crack grows under a programme (:func:`toporlogy.execution.part_growth.crack_growth`)."""
        if name not in self.grown:
            self.grown[name] = crack_growth(self.analysis, name, self.say)
        return self.grown[name]

    # ------------------------------------------------------------------ summary
    def _summary(self) -> dict[str, Any]:
        a, m, s = self.analysis, self.model, self.solution
        mesh = m.mesh
        yields = [float(v[np.unique(mesh.cells[m.material_of == i])].min()) if isinstance(v, np.ndarray) else v
                  for i, v in enumerate(self.yields)] if a.is_elastic else []                  # of the warmest place
        findings = check_model(m) if a.is_elastic else check_mesh(mesh)
        if not a.is_elastic and a.spec["heat"] is not None and a.spec["heat"]["joints"]:
            findings = [Finding("note", f.code, f.text.replace("the body is open there, unless a connection closes it",
                                                               "heat passes there as heat.joints says"), f.place)
                        if f.code == "gap" else f for f in findings]
        out: dict[str, Any] = {
            "name": a.name, "units": list(a.units.names) if a.units else None,
            "mesh": {"element": mesh.element, "cells": mesh.n_cells, "nodes": len(mesh.used_nodes()),
                     "unknowns": m.n_total, "regions": list(mesh.regions)},
            "digests": self._digests(), "cases": {}, "results": [], "limits": [], "frequencies": []}
        kernels = {p.solid.by for p in a.parts if p.solid is not None}
        if kernels:
            out["mesh"]["made by"] = ", ".join(sorted(kernels))
        if m.factor is not None:
            out["stiffness"] = {"at": a.spec["heat"]["state"] or "heat", "least": float(m.factor.min()),
                                "most": float(m.factor.max())}
        if a.spec["records"]:
            out["records"] = {k or "material": v for k, v in a.spec["records"].items()}
        for k, v in a.spec["records"].items():
            gone = [key for key in v["left out"] if key != "c" and a.spec["materials"][k].get(key) in (None, 0.0)]
            if gone:
                findings.append(Finding("note", "left_out", f"{k or 'material'}: the record {v['id']} has no value of "
                                        f"{', '.join(gone)}" + ("" if v["at"] is None else f" at {v['at']:g} K")
                                        + "; nothing took its place"))
        largest: dict[str, tuple[float, Any]] = {}
        second: dict[str, SecondOrder] = {}
        if s is not None:
            if isinstance(s, ContactSolution):
                out["contacts"] = {case: {k: v.told() for k, v in s.touch[case].items()} for case in s.names}
                findings += self._contact_findings(s)
            elif self.history is None and s.info.get("method") == "direct":
                second = {case: second_order(s, case) for case in s.names}
            out["solver"] = {k: v for k, v in s.info.items() if k not in ("report", "solve")}
            if s.info.get("solve") is not None:
                out["solver"].update(status=s.info["solve"].status, backward_error=s.info["solve"].backward_error)
            for case in s.names:
                r = self.recovered(case)
                top, place = r.largest()
                largest[case] = (top, place)
                e = self._error(case, r)
                empty = self.history is not None and top < 1e-6 * max(q["von Mises"] for q in self.history.log)
                u = np.linalg.norm(s.displacement(case), axis=1)
                k = int(np.argmax(u))
                b = s.balance(case)
                out["cases"][case] = {
                    "largest displacement": float(u[k]), "at": [float(v) for v in mesh.points[k]],
                    "largest von Mises stress": top, "stress at": [float(v) for v in place],
                    "stress spread": 0.0 if empty else local_spread(s, r, case),                # a state without stress
                    "energy error": 0.0 if empty else e.relative, "energy": s.energy(case),
                    "balance error": max(b["force error"], b["moment error"]),
                    "reactions": {name: self._reaction(name, case) for name in s.supports()},
                    "points": {name: [float(v) for v in s.remote(name, case)] for name in m.points}}
                if case in second:
                    q = second[case]
                    out["cases"][case]["second order"] = {"size": q.size, "softer": q.softer, "stress": q.stress,
                                                          "pressure": q.pressure}
            h = self.history
            findings += check_solution(s, yields if h is None or not any(
                v["law"] for v in a.spec["materials"].values()) else None, largest, second)
            if h is not None:
                findings += check_history(h)
                out["history"] = self._history(h)
                if self.crooked:
                    out["imperfection"] = self.crooked
                    findings += [Finding("warning", "not_measured", f"{q['beyond']} of {q['nodes']} nodes have no "
                                         f"point of {q['file']} near them and took the value of the nearest one")
                                 for q in self.crooked if q.get("beyond")]
                    findings += [Finding("note", "deviation", f"the deviation has the shape {q['shape']} of "
                                         f"{q['case']!r}; shapes {', '.join(map(str, q['together']))} buckle at the "
                                         "same load, and another mixture of them can carry less")
                                 for q in self.crooked if len(q.get("together", ())) > 1]
                if h.settled is not None:
                    given = a.measured_stresses
                    assert given is not None
                    out["residual"] = {**vars(h.settled),
                                       "files": [v["file"] for v in a.spec["residual"] if v["file"]]}
                    findings += [Finding("warning", "not_measured", f"{far} of {n} points for the stresses before the "
                                         f"loads have no point of {name} near them and took the value of the nearest "
                                         "one") for name, (far, n) in given.beyond.items() if far]
                    if h.settled.changed > _TAKEN:
                        findings.append(Finding(
                            "warning", "out_of_balance", "the stresses before the loads are not in balance with each "
                            f"other: {100 * h.settled.changed:.0f} % of the field (measured by its energy) was taken "
                            "away before the part stood still. What is left is the nearest field that can be there; a "
                            "measurement of one component or of a part of the section needs the others"))
                for case in h.names:
                    state = h.state(case)
                    out["cases"][case].update({"time": state.t, "work": state.work, "energy imbalance":
                                               h.imbalance(case), "state": state.digest})
                    if state.plastic is not None:
                        out["cases"][case]["largest plastic strain"] = float(self.plastic(case).max())
            findings += self._sharp()
            findings += [Finding("warning", "coarse", f"case {k!r}: the mesh misses about "
                                 f"{100 * c['energy error']:.0f} % of the energy norm; stresses are rough values. "
                                 "Smaller cells or solve.error help")
                         for k, c in out["cases"].items() if c["energy error"] > 0.1]
        if self.heat is not None:
            out["heat"] = self._heat_summary()
            findings += self._heat_findings(out["heat"])
        under = a.spec["modes_under"]
        errors = mode_errors(m, self.frequencies, self.shapes, *(() if under is None else (s, under)))
        for i, f in enumerate(self.frequencies):
            out["frequencies"].append({"mode": i + 1, "frequency": float(f), "error": float(errors[i])})
            if self.masses is not None:                                  # shares of the mass along the axes; counted
                out["frequencies"][-1]["mass"] = [float(v) for v in self.masses[i]]
        if under is not None:
            out["frequencies under"] = under
            if s is not None and any(q.kind == "spin" and s.made_of[under].get(str(q.case)) for q in m.acts):
                findings.append(Finding("warning", "coriolis", f"the natural frequencies under {under!r} are those in "
                                        "the turning frame without the forces of Coriolis"))
        if self.shaken:
            out["response"] = [q.told for q in self.shaken]
            findings += [*(f for q in self.shaken for f in q.findings), *self._sharp(out["response"])]
        if self.followed:
            size = float(np.ptp(m.mesh.points[m.mesh.used_nodes()], axis=0).max())
            out["motion"] = [q.told for q in self.followed]
            findings += [*(f for q in self.followed for f in motion_findings(q.told, size)),
                         *self._sharp(out["motion"])]
            if self.at_rest:
                findings.append(Finding("note", "no_state_at_rest", "the loads have no state at rest, only the motion "
                                        f"was calculated: {self.at_rest}"))
        if len(self.frequencies):
            out["modes counted"] = self.masses is not None
        out["buckling"] = []
        for shape in self.buckled:
            told, more = self._buckling(shape, yields)
            out["buckling"].append(told)
            findings += more
        if a.spec["breaking"]:
            out["breaking"] = []
            for q in a.spec["breaking"]:
                told, self.broken[q["case"]] = break_part(a, q, self.say)
                out["breaking"].append(told)
                findings += breaking_findings(told)
        if a.spec["modal_test"]:
            size = float(np.ptp(m.mesh.points[m.mesh.used_nodes()], axis=0).max())
            out["modal_test"] = [{**compare_with_test(a, name, m, self.frequencies, self.shapes, self.say),
                                  "size": size} for name in a.spec["modal_test"]]
            findings += [f for t in out["modal_test"] for f in modal_test_findings(t)]
        if a.spec["growth"]:
            out["growth"] = [self.growth(name) for name in a.spec["growth"]]
            findings += [f for t in out["growth"] for f in growth_findings(t)]
        if a.spec["fatigue"] and any(v.get("fatigue") for v in a.spec["materials"].values()):
            out["fatigue"] = [self.life(name, {}) for name in a.spec["fatigue"]]
            by = dict(zip(a.spec["materials"], yields, strict=True))
            findings += [f for t in out["fatigue"] for f in life_findings(t, by, self.history is not None)]
        for q in a.spec["results"]:
            out["results"].append(self._result(q))
        for q in a.spec["limits"]:
            out["limits"].append(self._limit(q, out))
        if self.adapted is not None:
            out["refinement"] = {"reached": self.adapted.reached, "rounds": [
                {"cells": t.cells, "unknowns": t.unknowns, "error": t.error, "largest stress": t.stress,
                 "at": list(t.place), **({} if t.goal is None else {"goal": t.goal, "goal error": t.goal_error})}
                for t in self.adapted.steps]}
            if a.spec["solve"]["goal"] is not None:
                last, asked = self.adapted.steps[-1], a.goal(self.model)
                out["refinement"]["goal"] = {"name": asked.name, "case": asked.case, "value": last.goal,
                                             "error": last.goal_error}
            findings += [Finding("warning", "refinement", n) for n in self.notes]
        out["findings"] = [f.told() for f in findings]
        out["assumptions"] = assumed(self, out)
        out["findings"] += [f.told() for f in self._reasons(out["assumptions"])]
        out["evidence"] = rests_on(a, s is not None and s.info.get("method") == "iterative")
        out["seconds"] = self.seconds
        bad = any(v["verdict"] != "PASS" for v in out["limits"]) or any(f.level == "error" for f in findings) or (
            self.adapted is not None and not self.adapted.reached)
        out["status"] = "check" if bad else "ok"
        return out

    def _reasons(self, rows: Sequence[Mapping[str, Any]]) -> list[Finding]:
        """Reasons of the file for assumptions that this analysis does not make."""
        made = {q["name"] for q in rows}
        return [Finding("note", "assumption", f"assumptions.{k}: this analysis does not make that assumption")
                for k in self.analysis.spec["assumptions"] if k not in made]

    def _sharp(self, told: Sequence[Mapping[str, Any]] | None = None) -> list[Finding]:
        """Load cases, or responses and motions of which this is ``told``, whose largest stress lies at a sharp corner
        or at the end of a held face."""
        found: dict[int, list[str]] = {}
        if not (self.corners or self.held_edges):
            return []
        for case in self.solution.names if told is None and self.solution is not None else ():
            v = self.recovered(case).von_mises()
            c, a = np.unravel_index(int(np.argmax(v)), v.shape)
            found.setdefault(int(self.model.mesh.cells[c, a]), []).append(case)
        for t in told or ():
            found.setdefault(self._node_at(t["stress"]["at"]), []).append(t["name"])
        near = {node: self._corner_beside(node) for node in found}
        if self.analysis.spec["cracks"]:                                     # that a crack has an infinite one is known
            near = {n: k for n, k in near.items() if k is not None and self.corners.get(k, 0.0) < 359.0}
        return [Finding("warning", "sharp_corner" if near[node] in self.corners else "held_edge",
                        f"the largest stress of {', '.join(map(repr, cases))} lies at " + self._at_corner(node),
                        tuple(float(v) for v in self.model.mesh.points[node]))
                for node, cases in found.items() if near.get(node) is not None]

    def digest_of(self, case: str) -> str:
        """The digest of what a case or a combination says: of a history the one of the accepted state."""
        if self.history is not None:
            return self.history.state(case).digest
        return str(self._digests()["cases"][case])

    def _digests(self) -> dict[str, Any]:
        s = self.solution
        out: dict[str, Any] = {"file": self.analysis.digest, "cases": {}}
        if self.history is not None:
            out["cases"] = self.history.digests()
        elif s is not None:
            one = self.model.case_digests()
            both = self.analysis.spec["combinations"]
            out["cases"] = {k: one[k] if k in one else digest({one[c]: f for c, f in both[k].items()})
                            for k in s.names}
        return out

    @staticmethod
    def _history(h: HistorySolution) -> dict[str, Any]:
        """Every step, and how the history went as a whole."""
        return {"large": h.large, "stopped": h.stopped or None, "steps": len(h.log),
                "iterations": sum(q["iterations"] for q in h.log), "rejected": sum(q["rejected"] for q in h.log),
                "times": {k: s.t for k, s in h.states.items()},
                "factors at the end": {k: c(h.log[-1]["t"]) for k, c in zip(h.part.cases, h.part.courses, strict=True)},
                "beyond": None if h.beyond is None else {
                    **{k: v for k, v in vars(h.beyond).items() if k != "names"}, "states": list(h.beyond.names),
                    "factors": [h.part.courses[h.part.cases.index(h.beyond.case)](q["t"]) for q in h.log]},
                "most": _most_carried(h),
                "log": [{**q, "outside": [str(x) for x in q["outside"]],
                         **{k: None if q[k] != q[k] else q[k] for k in ("stored", "dissipated")}} for q in h.log]}

    @property
    def heat(self) -> HeatSolution | None:
        """The solution of the section ``heat``."""
        h: HeatSolution | None = self.model.heat
        return h

    @property
    def heat_history(self) -> HeatHistory | None:
        """The solution of the section ``heat`` in time."""
        h: HeatHistory | None = self.model.heat_history
        return h

    def heat_states(self) -> dict[str, HeatSolution]:
        """The temperatures by name: one state, or those at the times of the report."""
        return self.heat_history.states if self.heat_history is not None else {} if self.heat is None else {
            "heat": self.heat}

    def _heat_summary(self) -> dict[str, Any]:
        n, past = self.model.mesh.used_nodes(), self.heat_history
        X, states = self.model.mesh.points, self.heat_states()
        errors = {k: s.estimate_error() for k, s in states.items()}
        size = max(float(np.hypot(e.energy, e.total)) for e in errors.values())
        if all(np.ptp(s.T[n]) <= 1e-9 * np.abs(s.T[n]).max() for s in states.values()):       # equally warm: no flux
            size = 0.0

        def place(i: int) -> list[float]:
            return [float(v) for v in X[i]]
        every: dict[str, dict[str, Any]] = {}
        for k, s in states.items():
            hot, cold = n[int(np.argmax(s.T[n]))], n[int(np.argmin(s.T[n]))]
            every[k] = {"hottest": float(s.T[hot]), "at": place(hot), "coldest": float(s.T[cold]),
                        "coldest at": place(cold), "heat into the part": dict(s.power),
                        "energy error": errors[k].total / size if size > 0.0 else 0.0, "balance error": s.balance}
            if joints := s.joints():
                every[k]["joints"] = joints
        m = next(iter(states.values())).model
        rooms = {"rooms": r} if (r := m.rooms()) else {}
        if past is None:
            return {**every["heat"], **rooms}
        for k, s in states.items():
            every[k] = {"time": s.t, **every[k], "stored": s.stored, "time error": past.time_error[k]}
        last = max(every.values(), key=lambda v: v["time"])
        (hottest, t1, i1, _), (coldest, t0, i0, _) = past.extreme(n, True), past.extreme(n, False)
        over = max(past.log, key=lambda q: q["overshoot"])
        return {"hottest": hottest, "at": place(i1), "hottest time": t1, "coldest": coldest, "coldest at": place(i0),
                "coldest time": t0, "heat into the part": last["heat into the part"],
                "energy error": max(v["energy error"] for v in every.values()),
                "balance error": max(q["balance"] for q in past.log),
                **({} if "missing" not in past.log[0] else {"energy": {
                    **{k: past.log[-1][f"sum of {k}"] for k in ("work", "heat", "stored", "rest", "kelvin", "warmth")},
                    "missing": max(q["missing"] for q in past.log)}}),
                "overshoot": {"size": over["overshoot"], "time": over["t"]}, "states": every, "log": past.log, **rooms}

    @staticmethod
    def _heat_findings(h: Mapping[str, Any]) -> list[Finding]:
        out, wide = [], h["hottest"] - h["coldest"]
        if h["energy error"] > 0.1:
            out.append(Finding("warning", "coarse", f"heat: the mesh misses about {100 * h['energy error']:.0f} % of "
                               "the heat flux; smaller cells help"))
        for name, r in h.get("rooms", {}).items():
            if (r["rows"] or 0.0) > 0.05:
                out.append(Finding("warning", "coarse", f"heat: from one facet of {name} {100 * r['rows']:.0f} % of "
                                   "the view was missed or counted twice before the correction; smaller cells at its "
                                   "faces help, or the room has a hole and needs surroundings"))
        if "states" not in h:
            return out
        known = {k: s["time error"] for k, s in h["states"].items()}
        if None in known.values():
            out.append(Finding("warning", "time_steps", "heat: a single step leads to the first time of the report, "
                               "and its error is not known; a shorter heat.time.step tells it"))
        worst = max(known, key=lambda k: known[k] or 0.0)
        if (known[worst] or 0.0) > 0.05 * wide:
            out.append(Finding("warning", "time_steps", f"heat: at {worst!r} the time steps are off by about "
                               f"{known[worst]:.3g}, {100 * known[worst] / wide:.0f} % of the temperatures between "
                               "the coldest and the hottest; a shorter heat.time.step helps"))
        if h["overshoot"]["size"] > 0.01 * wide:
            out.append(Finding("warning", "overshoot", f"heat: at t = {h['overshoot']['time']:.4g} a calculated "
                               f"temperature is {h['overshoot']['size']:.3g} beyond what the boundaries and the start "
                               "allow: after a sudden change the cells at the surface are too large for the first "
                               "steps. Later times are not touched by it; smaller cells there or longer steps avoid "
                               "it"))
        return out

    def _temperature_limit(self, q: Mapping[str, Any], h: Mapping[str, Any]) -> dict[str, Any]:
        """A limit on a temperature; in a history the hottest and the coldest are those of all steps."""
        past, up, take = self.heat_history, q["upper"] is not None, q["temperature"]
        nodes, X = self._nodes(q), self.model.mesh.points
        nodes = self.model.mesh.used_nodes() if nodes is None else nodes
        limit, case, exact, step = q["upper"] if up else q["lower"], "heat", False, 0.0 if past is None else None
        assert self.heat is not None
        held = self.heat.model.held_nodes()
        if past is not None and take != "mean":
            value, t, i, step = past.extreme(nodes, take == "max")
            at: list[float] | None = [float(v) for v in X[i]]
            case, exact = f"heat at t = {t:.4g}", t == 0.0 or i in held
        else:                                                  # one state, or the one with the least room for a mean
            every = {k: self._take(s.T[nodes], X[nodes], take) for k, s in self.heat_states().items()}
            name = (max if up else min)(every, key=lambda k: every[k][0])
            value, at = every[name]
            if past is None:
                exact = at is not None and bool(np.isin(nodes[value == self.heat.T[nodes]], held).all())
            else:
                case, step = name, past.time_error[name]
        room = limit - value if up else value - limit
        unsure = 0.0 if exact else h["energy error"] * (h["hottest"] - h["coldest"]) + (step or 0.0)
        out = {"what": f"{take} temperature", "value": value, "limit": limit,
               "uncertainty": unsure / abs(value) if value else 0.0, "reserve": None, "case": case, "at": at,
               "verdict": "PASS" if room >= unsure else "FAIL" if room < -unsure else "UNVERIFIED"}
        if step is None and not exact:
            out.update(verdict="UNVERIFIED", uncertainty=1.0, why="the error of a single time step is not known")
        return out

    def _reaction(self, name: str, case: str) -> dict[str, list[float]]:
        assert self.solution is not None
        F, M = self.solution.reaction(name, case)
        return {"force": [float(v) for v in F], "moment about the origin": [float(v) for v in M]}

    def _buckling(self, b: Buckling, yields: Sequence[Any]) -> tuple[dict[str, Any], list[Finding]]:
        """The factors of one case, and what they mean for the rest of the calculation."""
        assert self.solution is not None
        out = {"case": b.case, "held": b.held, "factors": [float(v) for v in b.factors],
               "errors": [float(v) for v in b.errors], "together": [[i + 1 for i in g] for g in b.groups],
               "reverse": b.reverse, "counted": b.counted,
               "turning pressure": None if b.turning is None else [float(v) for v in b.turning],
               "straight pressure": None if b.turning is None else [float(v) for v in b.straight]}
        what = f"buckling under {b.case!r}" + (f" with {b.held!r} held" if b.held is not None else "")
        said = [Finding(f.level, f"buckling_{f.code}", f"{what}: {f.text}", f.place) for f in b.findings]
        if not len(b.factors):
            said.append(Finding("note", "buckling_none", f"{what}: these loads do not buckle the part in their own "
                                "direction" + ("" if b.reverse is None else "; turned around they do at "
                                               f"{b.reverse:.4g} times their size")))
            return out, said
        first = float(b.factors[0])
        if first <= 1.0:
            said.append(Finding("error", "buckled", f"{what}: the first factor is {first:.4g}; the part has buckled "
                                "before the loads have their size, and the displacements and stresses of this case are "
                                "not those of a real part"))
        elif first < 10.0:
            said.append(Finding("warning" if first < 3.0 else "note", "second_order", f"{what}: at {first:.4g} times "
                                "the load a part that is a little crooked, or is bent as well, moves up to "
                                f"{1.0 / (1.0 - 1.0 / first):.3g} times as far as this linear solution says"))
        share = yielded_before(self.solution, b, yields)
        if share > 0.01:
            said.append(Finding("warning", "yields_first", f"{what}: at the first factor {first:.4g} the von Mises "
                                f"stress is above the yield stress in {100 * share:.0f} % of the volume; the part "
                                "yields first and carries less than this factor says"))
        return out, said

    def _result(self, q: Mapping[str, Any]) -> dict[str, Any]:
        s, kind = self.solution, q["kind"]
        if kind in ("contact", "bolt"):
            return self._connection(q)
        place = "" if q.get("where") is None else f" at {place_text(q['where'])}"
        if kind == "temperature":
            nodes, X = self._nodes(q), self.model.mesh.points
            nodes = self.model.mesh.used_nodes() if nodes is None else nodes
            each = {k: self._take(h.T[nodes], X[nodes], q["temperature"]) for k, h in self.heat_states().items()}
            return {"name": q.get("name") or f"{q['temperature']} temperature{place}", "kind": kind,
                    "cases": {k: {"value": value, "at": at} for k, (value, at) in each.items()}}
        assert s is not None
        measure = str(q.get("stress"))
        on = f" on the plane with the normal {place_of_normal(q)}" if measure in ON_A_PLANE else ""
        if kind == "crack":
            return {"kind": kind, "name": q.get("name") or f"stress intensities of crack {q['crack']}",
                    "cases": {c: self.crack(c, q["crack"]) for c in s.names}}
        if kind in ("section", "line"):
            return self._through(q)
        mean = f", mean over {q['average']:g}" if q.get("average") else ""
        plain = {"reaction": f"reaction of {q.get('reaction')}", "point": f"point {q.get('point')}",
                 "stress": f"{q.get('take')} {NAMES.get(measure, 'stress ' + measure)}{on}{mean}{place}",
                 "strain": f"{q.get('take')} {NAMES.get(str(q.get('strain')))}{place}",
                 "failure": f"{q.get('take')} index of failure ({FAILS.get(str(q.get('failure')))}){place}",
                 "displacement": f"{q.get('take')} displacement {q.get('displacement')}{place}",
                 "joint": _joint_name(q) if kind == "joint" else ""}
        name = q.get("name") or plain[kind]
        out: dict[str, Any] = {"name": name, "kind": kind, "cases": {}}
        for case in s.names:
            if kind == "reaction":
                F, M = s.reaction(q["reaction"], case, q["about"])
                out["cases"][case] = {"value": [float(v) for v in F], "moment": [float(v) for v in M]}
            elif kind == "point":
                out["cases"][case] = {"value": [float(v) for v in s.remote(q["point"], case)]}
            elif kind == "joint":
                worst = self.joint(case, q)
                out["cases"][case] = {k: worst[k] for k in ("value", "at", "uncertainty")}
            elif q.get("average"):
                v, x, doubt = self.averaged(case, q, 1.0 if q["take"] == "max" else -1.0)
                value, at = self._take(v, x, q["take"])
                i = int(np.argmax(v) if q["take"] == "max" else np.argmin(v))
                out["cases"][case] = {"value": value, "at": at, "uncertainty": float(doubt[i])}
            else:
                v, x = self.stress_values(case, q)[:2] if kind == "stress" else self._chosen(
                    self.plastic(case), q)[:2] if kind == "strain" else self._chosen(np.nan_to_num(self.failure(
                        case, q["failure"])), q)[:2] if kind == "failure" else self.displacement_values(case, q)
                value, at = self._take(v, x, q["take"])
                out["cases"][case] = {"value": value, "at": at}
        return out

    def _connection(self, q: Mapping[str, Any]) -> dict[str, Any]:
        """What a contact or a bolt carries in every case, with the names of the parts."""
        s, kind = self.solution, q["kind"]
        assert s is not None
        out: dict[str, Any] = {"kind": kind, "name": q.get("name") or f"{kind} {q[kind]}", "cases": {}}
        for case in s.names:
            told: Mapping[str, Any] = s.bolt(q["bolt"], case) if kind == "bolt" else {}
            keys: tuple[str, ...] = ("tension", "shear", "bending", "shortening")
            if isinstance(s, ContactSolution) and kind == "contact":
                told, keys = s.touch[case][q["contact"]].told(), ("normal force", "friction", "largest pressure",
                                                                  "closed", "largest gap", "friction used")
            out["cases"][case] = {"value": [float(told[k]) for k in keys], "parts": list(keys), "at": told.get("at")}
        return out

    def _connection_limit(self, q: Mapping[str, Any], out: Mapping[str, Any]) -> dict[str, Any]:
        """The worst case of a contact or a bolt against its limit."""
        s, kind = self.solution, q["kind"]
        assert s is not None
        asked = [c for c in q.get("cases") or self._judged() if c in s.names]
        told: dict[str, Any] = {"what": f"{kind} {q[kind]}", "value": None, "limit": None, "safety": q["safety"],
                                "uncertainty": 0.0, "reserve": None, "verdict": "UNVERIFIED",
                                "case": ", ".join(q.get("cases") or []), "at": None, "why": ""}
        if not asked:
            return told
        rows = []
        for case in asked:
            unsure = float(out["cases"][case]["energy error"])
            if kind == "bolt":
                b = s.bolt(q["bolt"], case)
                N, V = max(b["tension"], 0.0) / q["tension"], b["shear"] / q["shear"] if q["shear"] else 0.0
                rows.append((_reserve(N, V), case, _index(N, V), unsure, None))
                continue
            assert isinstance(s, ContactSolution)
            t = s.touch[case][q["contact"]].told()
            if q["upper"] is not None:
                rows.append((q["upper"] / max(t["largest pressure"], 1e-300), case, t["largest pressure"], unsure,
                             t["at"]))
            elif q["closed"] is not None:
                rows.append((t["closed"] / q["closed"], case, t["closed"], unsure, None))
            else:
                rows.append((q["friction_used"] / max(t["friction used"], 1e-300), case, t["friction used"], unsure,
                             None))
        reserve, case, value, unsure, at = min(rows, key=lambda r: r[0])
        if kind == "bolt":
            told |= {"what": f"bolt {q['bolt']}, tension and shear together", "limit": 1.0}
        else:
            key = next(k for k in ("upper", "closed", "friction_used") if q[k] is not None)
            told |= {"what": f"{_JUDGED[key]} of {q['contact']}", "limit": q[key]}
        r = reserve / q["safety"]
        told |= {"value": value, "uncertainty": unsure, "reserve": r if np.isfinite(r) and r < 1e6 else None,
                 "case": case, "at": at,
                 "verdict": "PASS" if r * (1.0 - unsure) >= 1.0 else "FAIL" if r * (1.0 + unsure) < 1.0 else
                 "UNVERIFIED"}
        return told

    @staticmethod
    def _contact_findings(s: ContactSolution) -> list[Finding]:
        found = [Finding("warning", "no_state", f"case {k!r} has no state at rest alone: {v}. It is left out")
                 for k, v in s.info["without a state"].items()]
        followed = {p.name for p in s.model.contacts if p.at is not None}
        for case in s.names:
            for name, c in s.touch[case].items():
                far = float(np.linalg.norm(c.slip[c.status != 0], axis=1).max(initial=0.0))
                size = float(np.sqrt(np.median(c.area))) if s.model.dim == 3 else float(np.median(c.area))
                if far > 0.5 * size and name not in followed:
                    found.append(Finding("warning", "slides_far", f"case {case!r}: {name} slides by {far:.3g}, more "
                                         "than half a cell; its faces keep the partners that they have at the start, "
                                         "so this is a rough answer (`sliding: finite` finds the partners again)"))
                if not c.press.any():
                    found.append(Finding("note", "apart", f"case {case!r}: the faces of {name} do not touch"))
        return found

    def _through(self, q: Mapping[str, Any]) -> dict[str, Any]:
        """Forces in a cut, or the parts of the stress along a line, with their names."""
        assert self.solution is not None
        out: dict[str, Any] = {"kind": q["kind"], "cases": {}}
        if q["kind"] == "section":
            place = ", ".join(f"{v:.4g}" for v in q["section"])
            out["name"] = q.get("name") or f"cut at ({place})"
            for case in self.solution.names:
                f = section_forces(self.solution, q["section"], q["normal"], case, q["region"], q["about"], q["up"])
                at = [float(v) for v in f.centroid[:f.dim]]
                out["cases"][case] = {"value": [float(v) for v in f.values], "parts": list(f.names), "at": at,
                                      "area": f.area, "offset": f.offset}
            return out
        what = str(q["stress"])
        out["name"] = q.get("name") or f"{NAMES.get(what, 'stress ' + what)} through the wall"
        for case in self.solution.names:
            r = self.line(case, q)[0]
            v = [float(x) for name in ("membrane", "linear", "total") for x in line_measure(r.part(name), what)]
            out["cases"][case] = {"value": v, "parts": list(LINE_PARTS), "at": None, "thickness": r.thickness}
        return out

    def crack(self, case: str, name: str) -> dict[str, Any]:
        """The place of a crack at which the most energy is set free, with K_I, K_II, K_III and K = √(E′ G) there
        (:mod:`toporlogy.fem.mesh.crack_front`), how much K changes with the radius or differs from the J-integral, and
        the numbers along all fronts."""
        assert self.solution is not None
        if (case, name) not in self.fronts:
            self.fronts[case, name] = stress_intensities(self.solution, name, case,
                                                         self.analysis.spec["cracks"][name]["radii"])
        out: dict[str, Any] = {"value": None, "fronts": []}
        for r in self.fronts[case, name]:
            k, f = r.mean, r.front
            each = np.sqrt((r.K[..., 0] ** 2 + r.K[..., 1] ** 2) + r.K[..., 2] ** 2 * r.E / (2.0 * r.mu))
            total = np.sqrt((k[:, 0] ** 2 + k[:, 1] ** 2) + k[:, 2] ** 2 * r.E / (2.0 * r.mu))
            i = int(np.argmax(np.where(f.ends, -1.0, total)))
            top = max(float(total.max()), 1e-300)
            unsure = max(float(np.ptp(each[1:, i]) if len(each) > 1 else 0.0), abs(
                float(np.sqrt(max(r.energy[i], 0.0) * r.E)) - float(total[i]))) / top
            shut = np.flatnonzero((k[:, 0] < -0.02 * top) & ~f.ends)
            if out["value"] is None or total[i] > out["value"][3]:
                out |= {"value": [*(float(v) for v in k[i]), float(total[i])], "parts": list(CRACK_PARTS),
                        "at": [float(v) for v in f.points[i]], "uncertainty": unsure, "room": f.free}
            out["fronts"].append({
                "at": f.points.tolist(), "closed": f.closed, "K": k.tolist(), "energy": r.energy.tolist(),
                "radii": r.radii.tolist(), "shut": bool(len(shut)),
                "ends": np.flatnonzero(f.ends).tolist()})
        return out

    def _crack_limit(self, q: Mapping[str, Any]) -> dict[str, Any]:
        assert self.solution is not None
        asked = [c for c in q.get("cases") or self._judged() if c in self.solution.names]
        found = {c: self.crack(c, q["crack"]) for c in asked}
        case = max(found, key=lambda c: found[c]["value"][3])
        v, allowed, why = found[case], q["upper"] / q["safety"], ""
        value, unsure = v["value"][3], v["uncertainty"]
        flow = [float(np.min(y)) for y in self.yields if y is not None]
        if any(f["shut"] for f in v["fronts"]):
            why = ("the faces of the crack press on each other somewhere (K_I < 0), and nothing keeps them apart in "
                   "this calculation")
        elif flow and 2.5 * (value / min(flow)) ** 2 > (room := self._crack_room(q["crack"], v)):
            why = (f"the plastic zone is not small: 2.5 (K / yield)^2 = {2.5 * (value / min(flow)) ** 2:.3g} should be "
                   f"less than the crack and the material around it ({room:.3g}); K does not decide there")
        verdict = "UNVERIFIED" if why else "FAIL" if value * (1.0 - unsure) > allowed else "PASS" if value * (
            1.0 + unsure) <= allowed else "UNVERIFIED"
        return {"what": f"stress intensity of crack {q['crack']}", "value": value, "limit": q["upper"],
                "safety": q["safety"], "uncertainty": unsure, "reserve": allowed / value if value > 0.0 else None,
                "verdict": verdict, "case": case, "at": v["at"], "why": why}

    def _crack_room(self, name: str, v: Mapping[str, Any]) -> float:
        """The smaller one of the size of a crack and of the way from its front to the next surface or front."""
        m = self.model.mesh
        P = np.concatenate([np.asarray(f["at"]) for f in v["fronts"]])
        X = m.points[m.node_sets[f"{name}_a"]]
        size = max(float(np.linalg.norm(P - x, axis=1).min()) for x in X)
        return min(size, float(v["room"]))

    def joint(self, case: str, q: Mapping[str, Any]) -> dict[str, Any]:
        """The largest stress between two regions (:mod:`toporlogy.fem.mesh.joints`): value, place, what its change
        within a cell is of it, whether it is at the end of the joint, and the largest one that is not."""
        assert self.solution is not None
        a, b = q["between"]
        key = (case, a, b)
        if key not in self.joints:
            self.joints[key] = joint_stress(self.solution, a, b, case, self.recovered(case), self._mirrors[0])
        j = self.joints[key] if q.get("average") is None else self.joints[key].mean(q["average"])
        v, other = ((k.shear if q["joint"] == "shear" else k.across) for k in (j, replace(j, traction=j.around)))
        i, inside = int(np.argmax(v)), v[~j.rim]
        return {"value": float(v[i]), "at": [float(c) for c in j.points[i]], "end": bool(j.rim[i]),
                "uncertainty": abs(float(other[i]) / float(v[i]) - 1.0) if v[i] else 0.0,
                "inside": float(inside.max()) if len(inside) else None}

    def _joint_limit(self, q: Mapping[str, Any]) -> dict[str, Any]:
        assert self.solution is not None
        asked = [c for c in q.get("cases") or self._judged() if c in self.solution.names]
        found = {c: self.joint(c, q) for c in asked}
        case = max(found, key=lambda c: found[c]["value"])
        v, allowed, why = found[case], q["upper"] / q["safety"], ""
        value, unsure = v["value"], v["uncertainty"]
        if v["end"] and q.get("average") is None:
            why = ("the joint ends at the surface there, where its stress has no finite value in general"
                   + (f"; the largest one inside is {v['inside']:.4g}" if v["inside"] is not None else "")
                   + ". A mean over a distance has one (`average`)")
        verdict = "UNVERIFIED" if why else "FAIL" if value * (1.0 - unsure) > allowed else "PASS" if value * (
            1.0 + unsure) <= allowed else "UNVERIFIED"
        return {"what": _joint_name(q), "value": value, "limit": q["upper"], "safety": q["safety"],
                "uncertainty": unsure, "reserve": allowed / value if value > 0.0 else None, "verdict": verdict,
                "case": case, "at": v["at"], "why": why}

    def _limit(self, q: Mapping[str, Any], out: Mapping[str, Any]) -> dict[str, Any]:
        kind = q["kind"]
        if kind == "frequency":
            f = out["frequencies"][q["frequency"] - 1]
            low = f["frequency"] * (1.0 - 2.0 * f["error"])
            verdict = "PASS" if low >= q["lower"] else "FAIL" if f["frequency"] < q["lower"] else "UNVERIFIED"
            return {"what": f"natural frequency {q['frequency']}", "value": f["frequency"], "limit": q["lower"],
                    "uncertainty": f["error"], "reserve": f["frequency"] / q["lower"] if q["lower"] else None,
                    "verdict": verdict, "case": None, "at": None}
        if kind == "temperature":
            return self._temperature_limit(q, out["heat"])
        if kind == "response":
            return self._response_limit(q, out)
        if kind in ("contact", "bolt"):
            return self._connection_limit(q, out)
        if kind == "motion":
            t = next(t for t in out["motion"] if t["name"] == q["motion"])
            return motion_limit(t, q, self._at_corner(self._node_at(t["stress"]["at"])))
        if kind == "buckling":
            b = next(v for v in out["buckling"] if v["case"] == q["buckling"])
            name = f"buckling factor of {q['buckling']}" + (f" with {b['held']} held" if b["held"] else "")
            if not b["factors"]:                                               # nothing to buckle in this direction
                return {"what": name, "value": None, "limit": q["lower"], "uncertainty": 0.0, "reserve": None,
                        "verdict": "PASS", "case": q["buckling"], "at": None}
            first, error = b["factors"][0], b["errors"][0]
            verdict = "FAIL" if first * (1.0 + error) < q["lower"] else "PASS" if first * (
                1.0 - 2.0 * error) >= q["lower"] and b["counted"] else "UNVERIFIED"
            return {"what": name, "value": first, "limit": q["lower"], "uncertainty": error,
                    "reserve": first / q["lower"], "verdict": verdict, "case": q["buckling"], "at": None}
        if kind == "failure":
            return self._fails(q)
        if kind == "joint":
            return self._joint_limit(q)
        if kind == "crack":
            return self._crack_limit(q)
        if kind == "life":
            return life_limit(self.life(q["life"], q), q, self._grows(q))
        if kind == "breaking":
            return breaking_limit(next(t for t in out["breaking"] if t["case"] == q["breaking"]), q)
        if kind == "growth":
            return growth_limit(self.growth(q["growth"]), q)
        if kind == "modal_test":
            return modal_test_limit(next(t for t in out["modal_test"] if t["name"] == q["modal_test"]), q)
        assert self.solution is not None
        what = q["stress"] if kind == "line" else q[kind]
        allowed, sign = q["upper"] / q["safety"], {"max_principal": 1.0, "min_principal": -1.0}.get(what)
        worst: tuple[float, float, str, Any, Any, float] | None = None
        asked = q.get("cases") or self._judged()
        if not set(asked) & set(self.solution.names):                               # the history ended before them
            return {"what": NAMES.get(what, f"{kind} {what}"), "value": None, "limit": q["upper"],
                    "safety": q["safety"], "uncertainty": 0.0, "reserve": None, "verdict": "UNVERIFIED",
                    "case": ", ".join(asked), "at": None}
        for case in [c for c in asked if c in self.solution.names]:
            index: Any = None
            doubt = np.zeros(0)
            if q.get("average"):
                v, x, doubt = self.averaged(case, q, sign)
            elif kind == "stress":
                v, x, index = self.stress_values(case, q)
            elif kind == "strain":
                v, x, index = self._chosen(self.plastic(case), q)
            elif kind == "line":
                v, *others = (line_measure(r.part(q["take"]), what) for r in self.line(case, q))
                x, index = np.array(q["line"]), np.stack(others, axis=1)                                 # (ends, ways)
            else:
                v, x = self.displacement_values(case, q)
            size = np.abs(v) if sign is None else sign * v
            i = int(np.argmax(size))
            if worst is None or size[i] > worst[0]:
                worst = (float(size[i]), float(v[i]), case, [float(c) for c in x[i]],
                         None if index is None else index[i], float(doubt[i]) if len(doubt) else 0.0)
        assert worst is not None
        judged, value, case, at, index, unsure = worst
        why = ""
        if kind in ("stress", "strain") and index is not None and judged > 0.0:
            why = self._at_corner(int(self.model.mesh.cells[index[0], index[1]]), self._nodes(q))
        if q.get("average"):
            why = "the cells there are larger than the distance" if unsure >= 1.0 else ""
        elif kind == "line":
            off = float(np.abs(index - value).max()) / abs(value) if value else 0.0
            unsure = max(off, float(out["cases"][case]["energy error"]))
            at = None if q["take"] == "membrane" else at
        elif index is None:
            unsure = out["cases"][case]["energy error"]
        elif kind == "strain":
            h = self.history
            assert h is not None
            unsure = spread_of(h, self.plastic(case), lambda g, cells: np.zeros((len(cells), g.N.shape[0])) if (
                p := h.plastic_strain(case, geometry=g, cells=cells)) is None else p, (int(index[0]), int(index[1])))
        else:
            unsure = local_spread(self.solution, self.recovered(case), case, (int(index[0]), int(index[1])))
        lo, hi = judged - abs(judged) * unsure, judged + abs(judged) * unsure
        verdict = "PASS" if hi <= allowed else "FAIL" if lo > allowed else "UNVERIFIED"
        if why or (kind == "stress" and not q.get("average") and self._grows(q)) or (
                verdict == "PASS" and self.history is not None and self.history.stopped):
            verdict = "UNVERIFIED"
        name = NAMES.get(what, f"displacement {what}" if kind == "displacement" else f"stress {what}")
        if kind == "line":
            name = f"{q['take']} {name} through the wall"
        if what in ON_A_PLANE:
            name += f" on the plane with the normal {place_of_normal(q)}"
        if q.get("average"):
            name += f", mean over {q['average']:g}"
        return {"what": name, "value": value, "limit": q["upper"], "safety": q["safety"], "uncertainty": unsure,
                "reserve": allowed / judged if judged > 0.0 else None, "verdict": verdict, "case": case, "at": at,
                "why": why}

    def _response_limit(self, q: Mapping[str, Any], out: Mapping[str, Any]) -> dict[str, Any]:
        """The largest amplitude in the band at a watched place, or the largest stress, against its limit."""
        r, why = next(v for v in out["response"] if v["name"] == q["response"]), ""
        if q["watch"] is None:
            v, what = r["stress"], f"von Mises stress of {r['name']}"
            top, unsure, why = v["value"], max(v["spread"], v["energy error"]), self._at_corner(self._node_at(v["at"]))
        else:
            v = next(w for w in r["watch"] if w["name"] == q["watch"])
            what, top = f"{v['take']} {v['along']} of {v['name']}, {r['name']}", v["bounds"][1]
            unsure = (v["bounds"][1] - v["bounds"][0]) / max(v["bounds"][1], 1e-300) + r["stress"]["energy error"] ** 2
        allowed = q["upper"] / q["safety"]
        lo, hi = top * (1.0 - unsure), top * (1.0 + unsure)
        verdict = "UNVERIFIED" if why else "PASS" if hi <= allowed else "FAIL" if lo > allowed else "UNVERIFIED"
        return {"what": what, "value": v["value"], "limit": q["upper"], "safety": q["safety"], "uncertainty": unsure,
                "reserve": allowed / top if top > 0.0 else None, "verdict": verdict,
                "case": f"{v['frequency']:.5g} Hz", "at": v["at"], "why": why}

    def _fails(self, q: Mapping[str, Any]) -> dict[str, Any]:
        """A limit on the index of failure: every place against the strengths of its own material."""
        s, kind, safety = self.solution, q["failure"], float(q["safety"])
        assert s is not None
        asked = q.get("cases") or self._judged()
        out: dict[str, Any] = {"what": f"index of failure ({FAILS[kind]})", "value": None, "limit": 1.0,
                               "safety": safety, "uncertainty": 0.0, "reserve": None, "verdict": "UNVERIFIED",
                               "case": ", ".join(asked), "at": None, "why": ""}
        worst: tuple[float, str, Any, Any] | None = None
        unknown: set[int] = set()
        for case in [c for c in asked if c in s.names]:
            v, x, index = self._chosen(self.failure(case, kind), q)
            unknown |= set(self.model.material_of[index[np.isnan(v), 0]].tolist())
            if np.isnan(v).all():
                continue
            i = int(np.nanargmax(v))
            if worst is None or v[i] > worst[0]:
                worst = (float(v[i]), case, [float(c) for c in x[i]], index[i])
        names = list(self.analysis.spec["materials"])
        if unknown:
            which = ", ".join(names[i] or "the material" for i in sorted(unknown))
            missing = "strength" if kind in ONE_STRENGTH else "strengths in tension and compression"
            out["why"] = f"the file has no {missing} for {which}"
        if worst is None:
            return out
        value, case, at, (c, a) = worst
        unsure = spread_of(s, np.nan_to_num(self.failure(case, kind)), lambda g, cells: self._index(
            s.full_stress(case, geometry=g, cells=cells), kind, cells), (int(c), int(a)))
        verdict = "PASS" if value * (1.0 + unsure) <= 1.0 / safety else "FAIL" if value * (
            1.0 - unsure) > 1.0 / safety else "UNVERIFIED"
        corner = self._at_corner(int(self.model.mesh.cells[int(c), int(a)]), self._nodes(q))
        if corner or self._grows(q) or (verdict == "PASS" and (unknown or (self.history is not None
                                                                           and self.history.stopped))):
            verdict = "UNVERIFIED"
        out["why"] = "; ".join(v for v in (out["why"], corner) if v)
        return {**out, "value": value, "uncertainty": unsure, "case": case, "at": at, "verdict": verdict,
                "reserve": 1.0 / (value * safety) if value > 0.0 else None}

    def _judged(self) -> list[str]:
        """The states that a limit is about if it names none."""
        h, names = self.history, [] if self.solution is None else self.solution.names
        return [n for n in names if h is None or h.beyond is None or n not in h.beyond.names]

    def _grows(self, q: Mapping[str, Any]) -> bool:
        """The stress of this limit has no finite value: its place was watched and grew, or it is the whole part."""
        if self.adapted is None:
            return False
        if q.get("where") is None and q.get("region") is None:
            return any("still grows" in n for n in self.notes)
        return self.adapted.growing and self.adapted.steps[-1].watched is not None

    # ------------------------------------------------------------------ fields
    def fields(self) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        """Values at the nodes and in the cells for a ``.vtu`` file."""
        point: dict[str, np.ndarray] = {}
        cell: dict[str, np.ndarray] = {}
        n = self.model.mesh.n_nodes

        def three(v: np.ndarray) -> np.ndarray:
            return np.column_stack([v, np.zeros((len(v), 3 - v.shape[1]))])
        if self.solution is not None:
            for case in self.solution.names:
                r = self.recovered(case)
                point[f"{case} displacement"] = three(self.solution.displacement(case))
                nodal = np.nan_to_num(r.nodal())
                point[f"{case} stress"] = nodal
                vm = stress_measure(r.full, "von_mises", r.plane, r.nu[:, None])
                if r.across is not None:
                    each = np.maximum(np.bincount(r.mesh.cells.ravel(), minlength=n), 1)
                    point[f"{case} stress across the plane"] = np.bincount(
                        r.mesh.cells.ravel(), r.across.ravel(), n) / each
                count = np.maximum(np.bincount(r.mesh.cells.ravel(), minlength=n), 1)
                point[f"{case} von Mises"] = np.bincount(r.mesh.cells.ravel(), vm.ravel(), n) / count
                cell[f"{case} energy error"] = self._error(case, r).cells
                touch = self.solution.touch[case] if isinstance(self.solution, ContactSolution) else {}
                for name, t in touch.items():
                    at_nodes = np.zeros(n)
                    at_nodes[t.nodes] = t.pressure
                    point[f"{case} pressure of {name}"] = at_nodes
                own, dV = self.solution.full_stress(case), self.model.problem.geom.dV
                cell[f"{case} stress of the cell"] = np.einsum("eqk,eq->ek", own, dV) / dV.sum(axis=1)[:, None]
                if self.history is not None and self.history.state(case).plastic is not None:
                    point[f"{case} plastic strain"] = np.bincount(
                        r.mesh.cells.ravel(), self.plastic(case).ravel(), n) / count
                for kind in self.criteria():
                    point[f"{case} index of failure {FAILS[kind]}"] = np.bincount(
                        r.mesh.cells.ravel(), np.nan_to_num(self.failure(case, kind)).ravel(), n) / count
        for name, f in self.analysis.spec["fatigue"].items():
            p = programme(f)
            if self.solution is None or any(c not in self.solution.names for c in p.cases):
                continue
            S = self.six_of(p.cases)
            v = largest_amplitude(S.reshape(len(S), -1, 6), p)
            if v is not None:
                nodes = self.model.mesh.cells.ravel()
                point[f"{name} largest amplitude"] = np.bincount(nodes, v, n) / np.maximum(
                    np.bincount(nodes, minlength=n), 1)
        for name, h in self.heat_states().items():
            before = "" if self.heat_history is None else f"{name} "
            point[f"{before}temperature"] = h.T
            q = h.smooth_flux()
            count = np.maximum(np.bincount(self.model.mesh.cells.ravel(), minlength=n), 1)
            point[f"{before}heat flux"] = three(np.stack([np.bincount(
                self.model.mesh.cells.ravel(), q[..., i].ravel(), n) for i in range(q.shape[2])], axis=1)
                / count[:, None])
        for i in range(len(self.frequencies)):
            point[f"mode {i + 1}"] = three(self.shapes[:, :, i])
        for w in self.shaken:
            point[f"{w.told['name']} at its largest stress"] = three(w.state.displacement(w.name))
        for g in self.followed:
            point[f"{g.told['name']} at its largest stress"] = three(g.state.displacement(g.name))
        for b in self.buckled:
            for i in range(len(b.factors)):
                point[f"{b.case} buckling {i + 1}"] = three(b.shapes[:, :, i])
        return point, cell

    def about_fields(self) -> dict[str, Any]:
        """What the names in :meth:`fields` and in ``points.npz`` mean, for whoever reads the file without us."""
        k = 6 if self.model.dim == 3 else 4 if self.model.around else 3
        order = {3: ["xx", "yy", "xy"], 4: ["xx", "yy", "zz", "xy"], 6: ["xx", "yy", "zz", "yz", "xz", "xy"]}
        full = order[4 if self.model.dim == 2 and self.model.plane == "strain" else k]
        axes = "axes of the file" + ("; x is the distance from the axis, zz is around it" if self.model.around else "")
        return {"axes": axes, "stress": {"components": order[k], "what": "at the nodes: smooth stress, recovered from "
                                         "the points of the cells around a node, mean over the materials that meet"},
                "stress of the cell": {"components": full, "what": "mean over the integration points of a cell, as "
                                       "calculated"},
                "von Mises": "at the nodes, from the smooth stress of every cell, mean over the cells",
                **({"largest amplitude": "of a programme of loads: half the largest range that any plane sees, of its "
                                         "normal stress or of twice its shear stress; left out for more than 12 states"}
                   if self.analysis.spec["fatigue"] else {}),
                "energy error": "estimated error of the cell in the energy norm",
                "points.npz": {"components": full, "what": "stress at every integration point as calculated: (cell, "
                               "point, component); x: their places, dV: their volumes (all around for a body of "
                               "revolution, times the thickness of a plane part)"}}

    def at_points(self) -> dict[str, np.ndarray]:
        """The calculated stresses at the integration points of every case, without any smoothing."""
        m = self.model
        g = m.problem.geom
        N = g.N
        out = {"x": np.einsum("qa,eai->eqi", N, m.mesh.points[m.mesh.cells]),
               "dV": g.dV * (m.thickness if m.dim == 2 else 1.0)}
        s, h = self.solution, self.history
        for case in s.names if s is not None else ():
            assert s is not None
            out[f"stress {case}"] = s.full_stress(case)
            p = None if h is None else h.plastic_strain(case)
            if p is not None:
                out[f"plastic strain {case}"] = p
        return out


def _index(N: float, V: float) -> float:
    """Tension and shear of a shank in the shear plane together, over what it bears alone (NASA-STD-5020B, 4.4)."""
    return float(V ** 2.5 + N ** 1.5)


def _reserve(N: float, V: float) -> float:
    """How many times both can grow until the index is 1."""
    if not N > 0.0 and not V > 0.0:
        return float("inf")
    lo, hi = 0.0, 1.0 / max(N, V) * 1.0000001
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if _index(mid * N, mid * V) < 1.0 else (lo, mid)
    return lo


def made_by() -> dict[str, Any]:
    """Which code and which libraries made a result: version of the package, commit ("-dirty" with changes) if there is
    a repository, a digest of all its source files, and the versions of what it calculates with."""
    from importlib.metadata import PackageNotFoundError, version
    e = environment()
    try:
        own: str | None = version("toporlogy")
    except PackageNotFoundError:                                                                   # run from its folder
        own = None
    root = Path(__file__).resolve().parents[1]
    code = digest({f.relative_to(root).as_posix(): f.read_text(encoding="utf-8") for f in sorted(root.rglob("*.py"))})
    return {"toporlogy": own, "code": code, **{k: e[k] for k in ("git", "python", "numpy", "scipy", "platform")}}


def _watched(a: Analysis) -> Callable[[ElasticModel], np.ndarray] | None:
    """Nodes of the places that the stress limits are about; None if one of them is about the whole part, or without
    such limits."""
    limits = [q for q in a.spec["limits"] if q["kind"] in ("stress", "failure") and not q.get("average")]
    if not limits or any(q["where"] is None and q["region"] is None for q in limits):
        return None

    def nodes(m: ElasticModel) -> np.ndarray:
        out = []
        for q in limits:
            n = np.arange(m.mesh.n_nodes) if q["where"] is None else np.asarray(select(m, q["where"], False))
            out.append(n if q["region"] is None else np.intersect1d(n, m.mesh.cells[m.mesh.region(q["region"])]))
        return np.unique(np.concatenate(out))
    return nodes


@contextmanager
def _with_places() -> Iterator[None]:
    """Problems of the model as problems of the file."""
    try:
        yield
    except MechanismError as e:
        raise ConfigError(str(e), "supports") from e
    except ConstraintError as e:
        raise ConfigError(f"two conditions want different displacements of the same nodes: {e}",
                          "supports, loads") from e
    except GoalError as e:
        raise ConfigError(str(e), "solve.goal") from e
    except ModelError as e:
        raise ConfigError(str(e), "loads") from e
    except (SolveResidualError, IterationError) as e:
        raise ConfigError(str(e), "solve") from e


@contextmanager
def _at(place: str) -> Iterator[None]:
    """Problems of one entry of the file."""
    try:
        yield
    except MechanismError:
        raise
    except ModelError as e:
        raise ConfigError(str(e), place) from e


@_with_places()
def run_analysis(a: Analysis, say: Callable[[str], None] = lambda s: None) -> Outcome:
    """Mesh, solve (with refinement if the file asks for it), modes, checks. A problem raises a
    :class:`~toporlogy.configuration.registry.ConfigError`."""
    a.check_size()
    t0 = time.perf_counter()
    s, adapted = a.spec["solve"], None
    crooked: list[dict[str, Any]] = []
    at_rest = ""
    loaded = bool(a.spec["loads"]) or any(c["type"] == "bolt" for c in a.spec["connections"])
    h = a.spec["history"]

    def run(model: ElasticModel) -> HistorySolution:
        """The whole history on a mesh, from the crooked part if there is a deviation."""
        if a.spec["imperfection"]:
            model, crooked[:] = _crooked(a, model)
        part = a.part_history(model)
        return a.heated(part) if a.heats_itself else part.run(a.courses(), h["step"], h["report"], h["smallest"],
                                                              beyond=a.beyond())
    if loaded and s["error"] is not None:
        how = {"rounds": s["rounds"], "max_cells": s["max_cells"]}
        adapted = refine_history(a.mesher, a.setup, run, a.size, s["error"], **how) if h is not None else adapt(
            a.mesher, a.setup, a.size, error=s["error"], peak=s["peak"], watch=_watched(a), solver=s["method"],
            goal=None if s["goal"] is None else a.goal, **how)
        solution: ModelSolution | None = adapted.solution
        model = adapted.solution.model
        say(adapted.table())
    else:
        mesh = a.mesher()
        say(f"{mesh.n_cells} cells {mesh.element}, {mesh.n_nodes} nodes")
        model = a.setup(mesh)
        try:
            solution = None if not loaded else model.solve(s["method"]) if h is None else run(model)
        except (ContactStuck, MechanismError) as e:                             # a part that flies has no state at rest
            if not a.spec["motion"]:
                raise
            solution, at_rest = None, str(e)
        model = model if solution is None else solution.model
    if solution is not None and a.spec["combinations"]:
        solution = solution.combined(a.spec["combinations"])
    n, under = a.spec["modes"], a.spec["modes_under"]
    f, U, masses = np.zeros(0), np.zeros((model.mesh.n_nodes, model.dim, 0)), None
    if n:
        with _at("modes.under"):
            f, U, masses = _natural(model, solution, n, under, s["method"])
    shaken = []
    for i, q in enumerate(a.spec["response"]):
        with _at(f"response.{i}"):
            try:
                shaken.append(shake(model, solution, q))
            except ValueError as e:
                raise ConfigError(str(e), f"response.{i}") from e
    followed = [follow(a, name, model, solution, say) for name in a.spec["motion"]]
    buckled = []
    for i, q in enumerate(a.spec["buckling"]):
        with _at(f"buckling.{i}"):
            assert solution is not None
            buckled.append(buckling(solution, q["case"], q["modes"], q["held"]))
    return Outcome(a, solution, model, adapted, f, U, time.perf_counter() - t0, buckled, crooked, shaken, masses, say,
                   followed, at_rest)


def _natural(model: ElasticModel, solution: ModelSolution | None, n: int, under: str | None, method: str
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """(frequencies, shapes, shares (modes, dim) of the mass that moves along the axes, Γ²/m) of the ``n`` lowest modes,
    counted (:func:`~toporlogy.fem.modal_analysis.modal_analysis`); shares None: too large a model, or a body of
    revolution, whose modes are calculated and not counted."""
    if model.around or method == "iterative" or model.n_total > _COUNTED:
        return *(model.modes(n, method=method) if under is None or solution is None else modes_under(
            solution, under, n)), None
    r = modal_analysis(structural_model(model) if under is None or solution is None else vibrating(solution, under), n)
    if r.negative and under is not None and solution is not None:
        modes_under(solution, under, n)                                                 # says what has happened
    lam = r.eigenvalue[:n]
    f = np.sqrt(np.where(lam < 1e-8 * np.abs(lam).max(initial=0.0), 0.0, lam)) / (2.0 * np.pi)
    shares = r.effective[:n, :model.dim] / np.maximum(r.total[:model.dim], 1e-300)
    return f, r.modes[:model.n, :n].reshape(-1, model.dim, len(f)), shares


def _most_carried(h: HistorySolution) -> list[dict[str, Any]]:
    """Supports that are moved by a given way and whose force along an axis fell again after it had been largest: what
    the part carried at most."""
    out, dim = [], h.model.dim
    moved = dict.fromkeys(r.label for r in h.model.rows if r.support and any(np.any(v) for v in r.d.values()))
    of = [q for q in h.log if q["t"] > h.part.settled_at]
    for name in moved if len(of) > 2 else ():
        f = np.array([q["reactions"][name][:dim] for q in of])
        for k in np.flatnonzero(np.abs(f).max(axis=0) > 1e-3 * np.abs(f).max()).tolist():
            i = int(np.argmax(np.abs(f[:, k])))
            if 0 < i < len(f) - 1 and np.abs(f[i:, k]).min() < _FELL * abs(f[i, k]):
                out.append({"support": name, "along": "xyz"[k], "force": float(f[i, k]), "t": of[i]["t"],
                            "displacement": of[i]["displacement"], "last": float(f[-1, k])})
    return out


def _crooked(a: Analysis, model: ElasticModel) -> tuple[ElasticModel, list[dict[str, Any]]]:
    """The model on the mesh that deviates from the drawing by buckling shapes or as it was measured, and what was
    done."""
    told, moves, by = [], [], np.zeros_like(model.mesh.points)
    straight = None
    for i, q in enumerate(a.spec["imperfection"]):
        if q["file"] is not None:
            with _at(f"imperfection.{i}.where"):
                face = None if q["where"] is None else model.facets(select(model, q["where"], True))
            try:
                way, one = q["measured"].of(model.mesh, face)
            except ValueError as e:
                raise ConfigError(str(e), f"imperfection.{i}.file") from e
            by += way
            told.append(one)
            continue
        with _at(f"imperfection.{i}"):
            straight = model.solve(a.spec["solve"]["method"]) if straight is None else straight
            b = buckling(straight, q["case"], q["shape"], q["held"])
            if len(b.factors) < q["shape"]:
                raise ModelError(f"{q['case']!r} has {len(b.factors)} buckling shape(s)")
        k = q["shape"] - 1
        moves.append((b.shapes[:, :, k], q["size"]))
        told.append({"case": q["case"], "held": q["held"], "shape": q["shape"], "size": q["size"],
                     "factor": float(b.factors[k]), "together": [i + 1 for g in b.groups if k in g for i in g]})
    try:
        return a.setup(deviated(model.mesh, moves, by), model.mesh), told
    except (DegenerateElementError, InvertedElementError, ConfigError) as e:                 # the drawing had none
        raise ConfigError(f"the deviation is so large that it turns cells inside out: {e}", "imperfection") from e


def analyse(file: str | Path, out: str | Path | None = None, say: Callable[[str], None] = print, meshes: int = 0,
            scatter: bool = False) -> tuple[Outcome, Path, int]:
    """Read, run and write (module notes): the outcome, its folder, and 0, or 1 where something needs a look.
    ``meshes``: on so many, for an order of convergence and an error budget (:mod:`~toporlogy.execution.mesh_study`);
    ``scatter``: with the draws of the section ``scatter`` (:mod:`~toporlogy.execution.part_scatter`)."""
    a, more = read_analysis(file), list[str]()
    drawn = None
    if scatter:
        from toporlogy.execution.part_scatter import describe_scatter, study_scatter
        drawn = study_scatter(a, say)
        more += describe_scatter(drawn.told)
    if meshes:
        from toporlogy.execution.mesh_study import describe_study, study_meshes
        study = study_meshes(a, meshes, say=say, drawn=drawn)
        outcome = study.runs[0]
        outcome.summary["mesh study"] = study.told
        for own, q in zip(outcome.summary["limits"], study.limits, strict=True):          # the more careful one counts
            if q["verdict"] != "PASS":
                own["verdict"], outcome.summary["status"] = q["verdict"], "check"
                own["why"] = "; ".join(v for v in (own.get("why"), f"on several meshes: {q['verdict why']}") if v)
        more += describe_study(study.told)
    else:
        outcome = run_analysis(a, say)
    if drawn is not None:
        outcome.summary["scatter"] = drawn.told
        if any(q["verdict"] != "PASS" for q in drawn.told["limits"]):
            outcome.summary["status"] = "check"
    o = a.spec["output"]
    folder = Path(out) if out is not None else new_folder(o["folder"], a.name)
    folder.mkdir(parents=True, exist_ok=True)
    outcome.summary["made by"], outcome.summary["fields"] = made_by(), outcome.about_fields()
    (folder / "results.json").write_text(json.dumps(outcome.summary, indent=1, ensure_ascii=False) + "\n",
                                         encoding="utf-8")
    if outcome.history is not None:
        with (folder / "history.csv").open("w", encoding="utf-8", newline="") as f:
            csv.writer(f).writerows(history_rows(outcome.summary))
    if outcome.heat_history is not None:
        log = outcome.heat_history.log
        with (folder / "heat.csv").open("w", encoding="utf-8", newline="") as f:
            csv.writer(f).writerows([["time", *list(log[0])[1:]], *(list(q.values()) for q in log)])
    if o["vtu"]:
        write_mesh(folder / "fields.vtu", outcome.model.mesh, *outcome.fields(), {
            "name": a.name, "units": outcome.summary["units"], "digests": outcome.summary["digests"],
            "made by": outcome.summary["made by"], "fields": outcome.summary["fields"]})
        for case, r in outcome.broken.items():
            u = r.u[-1][:r.model.n].reshape(-1, r.model.dim)
            write_mesh(folder / f"breaking_{_file_name(case)}.vtu", r.model.mesh, {"damage": r.damage[-1],
                                                                                "displacement": u}, {},
                       {"name": a.name, "case": case, "made by": outcome.summary["made by"]})
    if o["points"]:
        arrays: dict[str, Any] = outcome.at_points()
        np.savez_compressed(folder / "points.npz", **arrays)
    if o["store"]:
        from toporlogy.execution.stored_results import store_outcome
        store_outcome(folder / "results.h5", outcome, replace=True)
    if o["report"]:
        from toporlogy.execution.analysis_report import write_analysis_report
        write_analysis_report(folder / "report.html", outcome)
    for line in describe(outcome.summary):
        say(line)
    for line in more:
        say(line)
    say(f"written to {folder}")
    return outcome, folder, EXIT_OK if outcome.summary["status"] == "ok" else EXIT_CHECK


def _file_name(text: str) -> str:
    """A name that every file system takes."""
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in text)


def history_rows(r: Mapping[str, Any]) -> list[list[Any]]:
    """The steps of a history as a table with a head: ``history.csv``."""
    log = r["history"]["log"]
    plain = ("t", "iterations", "start", "residual", "rejected", "displacement", "von Mises", "plastic strain", "loads",
             "supports", "expansion", "stored", "dissipated")
    head = ["time", *plain[1:5], "largest displacement", "largest von Mises stress", *plain[7:8], "work of the loads",
            "work of the supports", "work of the expansion", "stored energy", "dissipated energy"]
    names = list(log[0]["reactions"])
    n = len(log[0]["reactions"][names[0]]) if names else 0
    parts = ["Fx", "Fy", "Mz"] if n == 3 else ["Fx", "Fy", "Fz", "Mx", "My", "Mz"]
    b = r["history"]["beyond"]
    found: list[list[float]] = [[] for _ in log] if b is None else [[v] for v in b["factors"]]
    return [head + [f"{name} {p}" for name in names for p in parts[:n]] + ([] if b is None else
                                                                           [f"factor of {b['case']}"]),
            *([q[k] for k in plain] + [v for name in names for v in q["reactions"][name]] + f
              for q, f in zip(log, found, strict=True))]


def check(file: str | Path, say: Callable[[str], None] = print) -> int:
    """Read, mesh and check without a solution: names of faces and regions, free motions, shape of the cells."""
    a = read_analysis(file)
    a.check_size()
    mesh = a.mesher()
    say(f"{a.name}: {mesh.n_cells} cells {mesh.element}, {mesh.n_nodes} nodes")
    say("faces and sets: " + (", ".join(sorted({*mesh.facet_sets, *mesh.node_sets})) or "none"))
    say("regions: " + (", ".join(mesh.regions) or "none"))
    for part in a.parts:
        if part.solid is not None:
            say(f"solid {part.name or a.name}, by {part.solid.by}: " + ", ".join(
                f"{k} with the volume {v:.6g}" for k, v in part.solid.bodies.items()))
            names = {n: [k for k, v in part.names_of_faces.items() if n in v] for n in range(len(part.solid.faces) + 1)}
            for face in part.solid.faces:
                own = ", ".join(k for k in names[face.number] if k != face.name)
                say(f"  {face}" + (f" = {own}" if own else ""))
    model = a.setup(mesh, dry=True)
    t = None if a.spec["heat"] is None else a.spec["heat"]["time"]
    if t is not None:
        say(f"heat: {len(t['report'])} time(s) to report, up to t = {max(t['report'].values()):g} in steps of "
            f"{t['step']:g}")
    if not a.is_elastic:
        for f in check_mesh(mesh):
            say(str(f))
        return EXIT_OK
    if a.spec["history"] is not None:
        h = a.spec["history"]
        a.part_history(model)
        say(f"history: {len(h['report'])} time(s) to report, up to t = {max(h['report'].values()):g} in steps of "
            f"{h['step']:g}, {'large' if h['large'] else 'small'} displacements")
    for name, f in a.spec["fatigue"].items():
        p = programme(f)
        say(f"fatigue: {name}, {len(p.blocks)} block(s), {len(p.states)} states of {', '.join(p.cases)}")
    with _with_places():
        model.check_constraints()
    try:
        model.check_motions()
        held = True
        say("supports: every rigid motion is stopped")
    except MechanismError as e:
        held = a.spec["modes"] > 0 and not a.spec["loads"]
        say(f"supports: {e}")
    found = check_model(model)
    for f in found:
        say(str(f))
    return EXIT_OK if held and not any(f.level == "error" for f in found) else EXIT_CHECK


def describe(r: Mapping[str, Any]) -> list[str]:
    """The summary as text for the terminal."""
    m = r["mesh"]
    unit = r["units"]
    length, force = (f" {unit[0]}", f" {unit[1]}") if unit else ("", "")
    out = [f"{r['name']}: {m['cells']} cells {m['element']}, {m['unknowns']} unknowns, {r['seconds']:.1f} s"]
    for q in r.get("imperfection", ()):
        out.append(f"deviation from the drawing: {q['size']:.4g} at most, {q['mean']:.4g} in the mean, measured at "
                   f"{q['points']} points ({q['file']})" if "file" in q else
                   f"deviation from the drawing: {q['size']:g} in the shape {q['shape']} in which {q['case']} buckles "
                   f"the straight part at {q['factor']:.5g} times the load")
    if "residual" in r:
        q = r["residual"]
        out.append(f"stresses before the loads: von Mises {q['given']:.5g} given, {q['left']:.5g} in balance; "
                   f"{100 * q['changed']:.2g} % of the given field was taken away, and the part moved by "
                   f"{q['moved']:.3g}" + (f", plastic strain {q['plastic']:.3g}" if q["plastic"] else ""))
    if "history" in r:
        h, b = r["history"], r["history"]["beyond"]
        end = h["log"][-1]["t"] if b is None else b["start"]
        out.append(f"history: {h['steps']} steps, {h['iterations']} iterations, {h['rejected']} step(s) made shorter"
                   + ("" if h["stopped"] is None else f"; ends at t = {end:.6g}, before its last time"))
        if b is not None:
            out.append(f"beyond t = {b['start']:.6g}: " + (
                f"the limit load is {b['limit']:.6g} times {b['case']}" if b["limit"] is not None else
                f"{b['case']} stands still at {b['last']:.6g} times" if b["still"] else
                f"no limit load up to {b['last']:.6g} times {b['case']}") + f"; the path ends at {b['last']:.6g} times")
        out += [f"largest force of {q['support']} along {q['along']}: {q['force']:.6g}{force} at t = {q['t']:.6g}, "
                f"where the part had moved by {q['displacement']:.4g}; it fell to {q['last']:.6g} at the end"
                for q in h["most"]]
    if "goal" in r.get("refinement", {}):
        q = r["refinement"]["goal"]
        out.append(f"the mesh was made for the {q['name']}" + (f", case {q['case']}" if q["case"] else "")
                   + f": {q['value']:.6g}, estimated error {q['error']:+.2g}")
    if r["cases"]:
        out.append(f"{'state' if 'history' in r else 'load case':<20} {'displacement':>13} {'von Mises':>11} "
                   f"{'spread':>7} {'error':>7}  place of the stress")
    for case, c in r["cases"].items():
        at = ", ".join(f"{v:.4g}" for v in c["stress at"])
        out.append(f"{case[:20]:<20} {c['largest displacement']:>13.5g} {c['largest von Mises stress']:>11.5g} "
                   f"{100 * c['stress spread']:>6.1f}% {100 * c['energy error']:>6.1f}%  {at}")
    if "heat" in r:
        h = r["heat"]
        out.append(f"temperature {h['coldest']:.5g} to {h['hottest']:.5g}"
                   + (f" in {len(h['log'])} steps" if "states" in h else "") + ", estimated error of the heat flux "
                   f"{100 * h['energy error']:.1f}%; heat into the part" + (" at the end" if "states" in h else "")
                   + ": " + ", ".join(f"{k} {v:.5g}" for k, v in h["heat into the part"].items()))
        for name, v in h.get("states", {}).items():
            step = "not known" if v["time error"] is None else f"about {v['time error']:.2g}"
            out.append(f"{name}: t = {v['time']:.6g}, {v['coldest']:.5g} to {v['hottest']:.5g}, error of the time "
                       f"steps {step}")
    for f in r["frequencies"]:
        out.append(f"mode {f['mode']}: {f['frequency']:.6g} Hz"
                   + (f" under {r['frequencies under']}" if "frequencies under" in r else ""))
    for t in r.get("motion", ()):
        out += describe_motion(t)
    for q in r.get("response", ()):
        how = f"loss factor {q['loss']}" if q["damping"] is None else f"damping ratio {q['damping']:g}"
        out.append(f"{q['name']}: {q['load'] or 'moving supports'}, {q['from']:g} to {q['to']:g} Hz, {how}, "
                   f"{q['modes']['in the band']} mode(s) in the band"
                   + (f", under {q['under']}" if q["under"] else ""))
        out += [f"  {w['name']}: {w['take']} {w['along']} up to {w['value']:.5g} at {w['frequency']:.5g} Hz"
                for w in q["watch"]]
        out.append(f"  largest von Mises stress {q['stress']['value']:.5g} at {q['stress']['frequency']:.5g} Hz, "
                   + ", ".join(f"{v:.4g}" for v in q["stress"]["at"]))
    for b in r["buckling"]:
        out.append(f"buckling under {b['case']}" + (f" with {b['held']} held" if b["held"] else "") + ": "
                   + (", ".join(f"{v:.5g}" for v in b["factors"]) + " times the load" if b["factors"] else "none"))
    for t in r.get("fatigue", ()):
        if "at" not in t:
            continue
        top = max(t["cycles"], key=lambda c: c["share"], default=None)
        much = "without end, no cycle does damage" if t["life"] is None else f"{t['life']:.3g} programmes" + (
            "" if t["least"] is None else f", at least {t['least']:.3g}")
        out.append(f"life under {t['name']}: {much} at {', '.join(f'{v:.4g}' for v in t['at'])}, {t['kind']} stress"
                   + ("" if top is None or not top["share"] > 0.0 else f"; {100 * top['share']:.0f} % of the damage by "
                      f"cycles of +-{top['amplitude']:.4g} around {top['mean']:.4g}"))
    for t in r.get("breaking", ()):
        out += describe_breaking(t)
    for t in r.get("growth", ()):
        out += describe_growth(t)
    for t in r.get("modal_test", ()):
        out += describe_modal_test(t)
    for case, pairs in r.get("contacts", {}).items():
        for name, t in pairs.items():
            rub = f", {100 * t['friction used']:.0f} % of the friction used" if t["friction used"] else ""
            out.append(f"{name} [{case}]: presses with {t['normal force']:.5g}{force}, {100 * t['closed']:.0f} % "
                       f"touches, largest pressure {t['largest pressure']:.5g}{rub}")
    for q in r["results"]:
        for case, v in q["cases"].items():
            value = v["value"]
            text = ", ".join(f"{x:.5g}" for x in value) if isinstance(value, list) else f"{value:.5g}"
            if "parts" in v:
                text = ", ".join(f"{k} {x:.5g}" for k, x in zip(v["parts"], value, strict=True))
            out.append(f"{q['name']} [{case}]: {text}")
    for q in r["limits"]:
        case = f" [{q['case']}]" if q["case"] else ""
        reserve = "" if q["reserve"] is None else f", reserve factor {q['reserve']:.3g}"
        endless = q["what"].startswith(("life under", "growth of")) and q["value"] is None and q["at"]
        value = "without end" if endless and q["verdict"] != "UNVERIFIED" else \
            "not reached" if q["value"] is None else f"{q['value']:.5g}"
        out.append(f"{q['verdict']}: {q['what']}{case} {value} against {q['limit']:.5g}"
                   + (f" / {q['safety']:g}" if q.get("safety", 1.0) != 1.0 else "") + reserve
                   + (f" ({q['why']})" if q.get("why") else ""))
    for f in r["findings"]:
        if f["level"] != "note":
            out.append(f"{f['level']}: {f['text']}")
    if r.get("assumptions"):
        out.append(assumed_line(r["assumptions"]))
    known = [e["claim"] for e in r["evidence"] if not e["because"]]
    open_ = [e["claim"] for e in r["evidence"] if e["because"]]
    out.append(f"evidence: {len(known)} of {len(r['evidence'])} claims behind this calculation were confirmed with "
               "this code" + (f"; NOT VERIFIED: {', '.join(open_)}" if open_ else "") + " (toporlogy evidence NAME)")
    if unit:
        out[0] += f" (length{length}, force{force})"
    return out
