"""What a material law can do, asked of the law itself (``docs/foundations/prereg/FD_M01_point.md``).

:func:`capabilities` calls the law with a small strain, with and without a time step and a temperature, in space, in
plane strain and in plane stress, and notes what it answers and what it refuses. Nothing is read from a list that
somebody has to keep: a law that learns something new shows it here. Whether the answers are right is another question,
that of :func:`toporlogy.core.conformance.check_law`.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.constitutive import ConstitutiveFailure, Kinematics, MaterialRequest, MaterialResponse, TimeStep
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.update_derivative import derivative_method

__all__ = ["LawCapabilities", "capabilities", "suits"]


@dataclass(frozen=True)
class LawCapabilities:
    """``planes``: 3d, strain, stress as the law answers them; ``wrapped_stress``: plane stress through
    :class:`~toporlogy.core.plane_stress.PlaneStress`; ``needs``: "time", "temperature"; ``physical``: parameters in
    physical units, no scaling with the modulus of an element; ``conservative``; ``memory``: its state fields;
    ``energy`` and ``dissipation`` are given; ``symmetric``: the tangent was symmetric after a step of the given strain
    and after a second one in another direction (one step alone does not show it: a back stress along the flow keeps the
    symmetry); ``derivative`` of an update: equations | tangent | differences
    (:func:`~toporlogy.core.update_derivative.derivative_method`)."""

    name: str
    kinematics: str
    planes: tuple[str, ...]
    wrapped_stress: bool
    needs: tuple[str, ...]
    physical: bool
    conservative: bool
    memory: tuple[str, ...]
    energy: bool
    dissipation: bool
    symmetric: bool
    derivative: str


def _ask(law: Any, strain: np.ndarray, plane: str, step: TimeStep | None, state: Any = None) -> MaterialResponse:
    H = strain[None] if plane == "3d" else strain[None, :2, :2]
    out: MaterialResponse = law.evaluate(Kinematics(H, law.kinematics, plane), None, law.initial_state(1)
                                         if state is None else state, MaterialRequest(energy=True, step=step))
    if not np.isfinite(out.stress).all():
        raise ArithmeticError("the stress is not finite")
    return out


def capabilities(law: Any, strain: float = 1e-3, duration: float = 1.0, temperature: float = 300.0) -> LawCapabilities:
    """Ask ``law``; ``strain``: size of the strain that it is asked with (one at which it flows shows whether its
    tangent stays symmetric); ``duration`` and ``temperature`` of the step, for a law that needs them."""
    e = np.array([[1.0, 0.5, 0.2], [0.5, -0.4, 0.3], [0.2, 0.3, -0.2]])
    e = strain * e / np.linalg.norm(e)
    own = "stress" if getattr(law, "plane_stress", False) else "3d"
    r: MaterialResponse | None = None
    needs: tuple[str, ...] = ()
    step: TimeStep | None = None
    refused: Exception | None = None
    for needs in ((), ("time",), ("time", "temperature")):
        step = TimeStep(0.0, duration, temperature if len(needs) == 2 else None) if needs else None
        try:
            r = _ask(law, e, own, step)
            break
        except (ValueError, ConstitutiveFailure) as x:
            refused = x
    if r is None:
        raise ValueError(f"{law.name} answers neither with nor without time and temperature: {refused}")

    def answers(asked: Any, plane: str) -> bool:
        try:
            _ask(asked, e, plane, step)
        except (ValueError, ArithmeticError):
            return False
        return True
    planes = tuple(p for p in ("3d", "strain", "stress") if answers(law, p))
    other = np.array([[0.2, 0.7, -0.3], [0.7, 0.6, 0.4], [-0.3, 0.4, -0.7]])
    later = None if step is None else TimeStep(step.t_next, step.dt, step.temperature)
    second = _ask(law, e + strain * other / np.linalg.norm(other), own, later, r.trial_state)
    skew = 0.0
    for D in (r.tangent, second.tangent):
        assert D is not None
        skew = max(skew, float(np.abs(D - np.swapaxes(D, 1, 2)).max() / np.abs(D).max()))
    return LawCapabilities(
        str(law.name), str(law.kinematics), planes, "3d" in planes and answers(PlaneStress(law), "stress"), needs,
        bool(getattr(law, "physical", False)), bool(law.conservative), tuple(law.state_fields), r.energy is not None,
        r.dissipation is not None, skew <= 1e-9, derivative_method(law))


def suits(law: Any, plane: str, step: bool = False, temperature: bool = False, physical: bool | None = None,
          asked: Mapping[str, Any] | None = None) -> str:
    """Why ``law`` cannot be used for a calculation in ``plane`` (3d | strain | stress) that has a time ``step`` or a
    ``temperature``; an empty text when it can. ``physical``: whether the calculation takes laws in physical units
    (None: both). ``asked``: arguments of :func:`capabilities`."""
    c = capabilities(law, **(asked or {}))
    if plane not in ("3d", "strain", "stress"):
        raise ValueError(f"plane: 3d | strain | stress, got {plane!r}")
    if plane not in c.planes:
        return f"{c.name} is not written for {'space' if plane == '3d' else 'plane ' + plane}" + (
            "; wrap it: PlaneStress(law)" if plane == "stress" and c.wrapped_stress else "")
    if "time" in c.needs and not step:
        return f"{c.name} needs physical time, and the calculation has none"
    if "temperature" in c.needs and not temperature:
        return f"{c.name} needs a temperature, and the calculation has none"
    if physical is not None and physical != c.physical and c.memory:
        return f"{c.name} has its parameters in {'physical units' if c.physical else 'units of the modulus'}, the " \
               f"calculation wants {'physical units' if physical else 'units of the modulus'}"
    return ""
