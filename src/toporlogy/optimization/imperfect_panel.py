"""What a buckling factor does not say: the limits of a laminate study on an imperfect shell with large deflections.

A panel that is not perfectly flat bends as soon as it is compressed, long before the bifurcation factor of
:class:`~toporlogy.optimization.laminate_responses.BucklingRatio`, and its plies or faces fail in the bending.
:func:`imperfect_panel` moves the nodes of a finished design by a given amplitude along its buckling mode, to the side
to which the loads bend it, and follows the load up in steps with
:class:`~toporlogy.fem.shell_nonlinear.NonlinearShell`. After every step the local limits of the study (plies, faces and
core, shear between the plies, delamination) are taken from the strains of the bent shell. The first one whose index
reaches 1 ends the elastic path; its load factor over the required factor is the capacity.

* The load of the case and its gravity grow, a temperature change is there from the start.
* The strains at the centre of an element are the means of its Gauss points.
* The amplitude has no default. It has to be measured or assumed, and the result depends on it. A mode is a bad shape
  for most structures, but not the worst one for every structure.
* Where the structure would jump, at a limit point or after an unstable bifurcation, the path ends
  (``ended = "equilibrium"``). A solver under load control lands on a stable state far away and does not notice. Between
  the two lies a region where the tangent has a negative eigenvalue. So the tangent is examined at the new state and
  half way to it; where it has one, or where no equilibrium is found, the step is halved, and after :data:`HALVINGS`
  times the last state counts as the end.
* Rotations have to stay moderate (:mod:`toporlogy.fem.shell_nonlinear`); beyond 10 degrees a warning is given.

**Cylinders in compression** lose the most: an imperfection of a tenth of the wall takes 40 % of the bifurcation load.
The design rule for them, the lower bound of NASA SP-8007 to old tests, is not part of this library.
:func:`sp8007_knockdown` asks the package Uncertis for it, and the post step ``imperfect`` writes it beside the computed
value, never into it. The rule is for isotropic cylinders in axial compression.

An analysis of a finished design: it has no derivative and is no constraint. Checks:
``docs/foundations/prereg/SD11_imperfect_panel.md``, ``SD12_cylinder.md``.
"""
from __future__ import annotations

import copy
import importlib
import math
import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import torch

from toporlogy.core.validity import ValidityWarning
from toporlogy.fem.shell_nonlinear import EquilibriumPoint, NonlinearShell, imperfect
from toporlogy.optimization.laminate_design import LaminateModel, LaminatePhysics
from toporlogy.optimization.laminate_responses import BucklingRatio, LayerIndex
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import EvalContext

__all__ = ["ImperfectPanel", "imperfect_panel", "sp8007_knockdown"]

STEEP, HALVINGS = math.radians(10.0), 6


@dataclass
class ImperfectPanel:
    """``bifurcation``: factor of the perfect shell. ``points``: (factor, largest deflection, largest rotation) of every
    step, ``indices``: limit → its largest index at every step (1 = failure), ``required``: limit → required factor.
    ``reached``: limit → factor at which its index is 1, None when the path ended before. ``first``: the limit that is
    reached first, ``factor`` its load factor. ``ended``: ``"limit"``, ``"equilibrium"`` or ``"range"``."""

    case: int
    amplitude: float
    bifurcation: float
    points: list[tuple[float, float, float]] = field(default_factory=list)
    indices: dict[str, list[float]] = field(default_factory=dict)
    required: dict[str, float] = field(default_factory=dict)
    reached: dict[str, float | None] = field(default_factory=dict)
    ended: str = "range"

    @property
    def first(self) -> str | None:
        found = {k: v for k, v in self.reached.items() if v is not None}
        return min(found, key=found.__getitem__) if found else None

    @property
    def factor(self) -> float:
        """Load factor up to which the panel holds: the first limit, or the last equilibrium that was found."""
        k = self.first
        return self.points[-1][0] if k is None else float(self.reached[k] or 0.0)

    @property
    def capacity(self) -> float:
        """``factor`` over the largest required factor (>= 1: met)."""
        return self.factor / max(self.required.values())


def sp8007_knockdown(radius: float, thickness: float) -> float | None:
    """The design factor of NASA/SP-8007-2020/REV 2 for an isotropic cylinder in axial compression, computed by
    ``uncertis.engineering.aerospace.shell_buckling``; None without that package, or outside its range R/t < 1500."""
    try:
        rule = importlib.import_module("uncertis.engineering.aerospace.shell_buckling")
    except ImportError:
        return None
    if radius / thickness >= rule.SP8007_MAX_RADIUS_TO_THICKNESS:
        return None
    return float(rule.sp8007_axial_knockdown(radius, thickness))


def _of_one_case(constraints: list[Any], case: int) -> dict[str, tuple[Any, float]]:
    """Limit → (field for a single load case, required factor) of the local limits that see ``case``."""
    out: dict[str, tuple[Any, float]] = {}
    twins: dict[int, Any] = {}

    def alone(f: Any) -> Any:
        if id(f) not in twins:
            g = twins[id(f)] = copy.copy(f)
            g.cases = None
        return twins[id(f)]
    for c in constraints:
        f = c.response.field if isinstance(c.response, Aggregated) else None
        own = f.field if isinstance(f, LayerIndex) else f
        if own is None or not hasattr(own, "cases") or (own.cases is not None and case not in own.cases):
            continue
        g = alone(own)
        if isinstance(f, LayerIndex):
            layer = copy.copy(f)
            layer.field, g = g, layer
        out[c.key] = (g, 1.0 / float(c.upper))
    return out


def _bent(model: LaminateModel, nl: NonlinearShell) -> LaminateModel:
    """``model`` whose shell answers with the strains of large deflections."""
    sh, out = copy.copy(nl.shell), copy.copy(model)

    def strains(u: Any, at: str = "centre") -> Any:
        e = nl.strains(np.asarray(u, float))[0]
        e = e if at == "gauss" else e.mean(axis=1, keepdims=True)
        return torch.from_numpy(e) if isinstance(u, torch.Tensor) else e
    sh.strains = strains                                                                        # type: ignore[method-assign]
    out.shell = sh
    return out


def _advance(nl: NonlinearShell, last: EquilibriumPoint, f: float, tol: float) -> tuple[EquilibriumPoint, bool]:
    """The equilibrium at the factor ``f`` on the path through ``last``, or the last one before a jump and False."""
    h, halved = f - last.factor, 0
    while last.factor < f * (1.0 - 1e-12):
        step = min(h, f - last.factor)
        try:
            new = nl.load_steps([last.factor + step], tol, 30, last)[0]
            half = EquilibriumPoint(last.factor + 0.5 * step, 0.5 * (last.u + new.u), 0.0)
            smooth = nl.stable(new) and nl.stable(half)
        except RuntimeError:
            smooth = False
        if smooth:
            last = new
        elif halved == HALVINGS:
            return last, False
        else:
            h, halved = 0.5 * step, halved + 1
    return last, True


def imperfect_panel(study: Any, values: Any, case: int, amplitude: float, upto: float | None = None, steps: int = 30,
                    mode: int = 0, stop: str = "first", tol: float = 1e-8, shape: Any = None) -> ImperfectPanel:
    """The path of the module notes for the load case ``case`` of a laminate study with the ``values`` of its variables.

    ``amplitude``: largest deviation of the surface along buckling mode number ``mode``, or along ``shape`` (6 nn,), for
    example a measured one, with the sign that it has. The factors go in ``steps``
    equal steps up to ``upto`` (default 1.5 times the largest required factor). ``stop="all"`` goes on after the first
    limit, as if the plies stayed elastic, until all limits are reached."""
    if not amplitude > 0.0 or steps < 1 or mode < 0 or stop not in ("first", "all"):
        raise ValueError("amplitude > 0, steps >= 1, mode >= 0 and stop first | all are required")
    phys: LaminatePhysics = study.physics
    model, q = phys.model, torch.as_tensor(np.atleast_1d(np.asarray(values, float)))
    F = torch.as_tensor(np.asarray(study.F, float)).reshape(model.shell.ndof, -1)
    limits = _of_one_case(study.constraints, case)
    if not limits:
        raise ValueError("no local limit of this study (plies, faces, core, delamination) sees the load case")
    with torch.no_grad():
        ctx = EvalContext(study.domain, q, q, phys.solve(q, F), physics=phys)
        state = model.state(q)
        N = BucklingRatio(cases=[case]).membrane_forces(ctx, state)[0][1].numpy()
        lam, phi = model.shell.buckling(N=N, k=max(2, mode + 1), C=model.elements(state.C).numpy())
        if lam.size <= mode:
            raise ValueError(f"the load case has no buckling mode {mode}: no shape for the imperfection")
        load = F[:, case].clone()
        if phys.gravity is not None:
            load += model.weight(state, torch.from_numpy(phys.gravity[case:case + 1]))[:, 0]
        if not np.any(load.numpy()[model.shell.free]):
            raise ValueError("the load case has no load that can grow")
        assert ctx.U is not None
        moves = np.arange(model.shell.ndof) % 6 < 3
        side = 1.0 if float(phi[moves, mode] @ ctx.U[:, case].numpy()[moves]) >= 0.0 else -1.0
        away = side * phi[:, mode] if shape is None else np.asarray(shape, float).reshape(model.shell.ndof)
        T = phys.temperatures(F.shape[1])
        t0, t1 = (0.0, 0.0) if T is None else (float(T[0][case]), float(T[1][case]))
        curved = model.moved(imperfect(model.shell.mesh, away, amplitude), q.numpy())
        nl = NonlinearShell(curved.shell, load.numpy(), None, t0, t1)
        one = copy.copy(phys)
        one.model, one.gravity = _bent(curved, nl), None
        one.dT0, one.dT1 = (None, None) if T is None else (np.array([t0]), np.array([t1]))
        out = ImperfectPanel(case, float(amplitude), float(lam[mode]), required={k: v[1] for k, v in limits.items()},
                             indices={k: [] for k in limits}, reached=dict.fromkeys(limits))
        top = 1.5 * max(out.required.values()) if upto is None else float(upto)
        last = EquilibriumPoint(0.0, np.zeros(nl.shell.ndof), 0.0)
        if t0 or t1:
            last = nl.load_steps([0.0], tol, 30)[0]
        for f in np.linspace(0.0, top, steps + 1)[1:]:
            before = last.factor
            last, whole = _advance(nl, last, float(f), tol)
            if last.factor == before:
                out.ended = "equilibrium"
                break
            here = EvalContext(study.domain, q, q, torch.from_numpy(last.u[:, None]), physics=one)
            out.points.append((last.factor, float(np.linalg.norm(last.u.reshape(-1, 6)[:, :3], axis=1).max()),
                               last.rotation))
            for k, (g, _) in limits.items():
                out.indices[k].append(float(g(here).max()))
                if out.reached[k] is None and out.indices[k][-1] >= 1.0:
                    x = np.array([p[0] for p in out.points[-2:]])
                    out.reached[k] = float(np.interp(1.0, out.indices[k][-2:], x)) if x.size > 1 else float(
                        x[0] / out.indices[k][-1])
            done = [v is not None for v in out.reached.values()]
            if (any(done) and stop == "first") or all(done) or not whole:
                out.ended = "limit" if whole else "equilibrium"
                break
    if not out.points:
        raise RuntimeError(f"no equilibrium up to the load factor {top / steps:g}: a smaller upto shows the start")
    if out.points[-1][2] > STEEP:
        warnings.warn(f"the surface turns by {math.degrees(out.points[-1][2]):.0f} degrees: the theory of moderate "
                      "rotations is left", ValidityWarning, stacklevel=2)
    return out
