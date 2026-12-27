"""The section ``response`` of an analysis file: what a part does when a load, or everything that holds it, swings.

For every watched place the largest amplitude of the band is enclosed (:func:`~toporlogy.fem.resonance.band_peak`), not
picked from a sweep; the curve is there for the eye. The stresses are those at the natural frequencies in the band, at
its ends and where a watched place moves most; at each of them the instant of the cycle with the largest von Mises
stress is found (:mod:`toporlogy.fem.mesh.swing`).

A second way through the equations watches the first: the modal answers are compared with one direct solution at the
worst frequency (``check``). With damping ratios of the modes there is no direct solution; the bound of what the modes
leave out stands for itself.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import axis_of
from toporlogy.core.damping import StructuralLoss
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.recovery import estimate_error, local_spread, recover_stress
from toporlogy.fem.mesh.stability import vibrating
from toporlogy.fem.mesh.swing import loss_parts, worst_instant
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.fem.resonance import ORDERS, band_peak

__all__ = ["Shaken", "shake"]

_RTOL = 1e-3                                                   # width of the enclosure of a peak over its value
_AT_MOST = 40                                                  # frequencies at which stresses are calculated
_TWO_PI = 2.0 * math.pi


@dataclass
class Shaken:
    """``told``: the entry of the results; ``state``: the part at the instant of the largest stress as a load case with
    the ``name``; ``findings``."""

    told: dict[str, Any]
    state: ModelSolution
    name: str
    findings: list[Finding]


def _structure(model: ElasticModel, solution: ModelSolution | None, under: str | None) -> StructuralModel:
    if under is None:
        return structural_model(model)
    assert solution is not None
    return vibrating(solution, under)


def _load(model: ElasticModel, solution: ModelSolution | None, case: str) -> np.ndarray:
    """(n, 1) forces of a load case or a combination."""
    assert solution is not None
    names, F = model.loads()
    made = solution.made_of[case]
    if any(k in model.thermal for k in made):
        raise ModelError(f"the load case {case!r} has a change of temperature; it does not swing with the forces: give "
                         "it as `under`")
    if np.abs(model.reduce(list(made)).u0).max(initial=0.0) > 0.0:
        raise ModelError(f"the load case {case!r} moves a support; a motion of all supports is `base`")
    return np.asarray(sum(f * F[:, names.index(k)] for k, f in made.items())).reshape(-1, 1)


def _pattern(model: ElasticModel, q: Mapping[str, Any]) -> tuple[np.ndarray, list[float]]:
    """(n, 1) weights that take the watched motion from all unknowns, and the place."""
    c, k = np.zeros((model.n_total, 1)), "xyz".index(q["along"])
    if q.get("point") is not None:
        p = model._point(q["point"])
        c[p.first + k] = 1.0
        return c, [float(v) for v in p.at]
    used = model.mesh.used_nodes()
    node = int(used[np.argmin(np.linalg.norm(model.mesh.points[used] - np.asarray(q["at"]), axis=1))])
    c[model.dim * node + k] = 1.0
    return c, [float(v) for v in model.mesh.points[node]]


def _damped(model: ElasticModel, s: StructuralModel, q: Mapping[str, Any]) -> FrequencyResponse:
    if q["damping"] is not None:
        return FrequencyResponse(s, ratios=q["damping"])
    loss = q["loss"]
    if not isinstance(loss, Mapping):
        return FrequencyResponse(s, StructuralLoss(float(loss)))
    of = {name: i for i, name in enumerate(q["materials"])}
    return FrequencyResponse(s, parts=loss_parts(model, s, {of[k]: v for k, v in loss.items()}))


def _ratios(fr: FrequencyResponse, lam: np.ndarray, Phi: np.ndarray) -> np.ndarray:
    """Damping ratio of each mode, for the frequencies of the curve; of coupled modes from their energies."""
    if fr.ratios is not None:
        return np.broadcast_to(fr.ratios, lam.shape)
    w = np.sqrt(np.maximum(lam, 1e-300))
    out = np.zeros(len(lam))
    for K, g in fr.parts:
        if g is not None:
            out += 0.5 * np.einsum("ij,ij->j", Phi, np.asarray(K @ Phi)) / np.maximum(lam, 1e-300) * np.array(
                [complex(g(1j * x)).imag for x in w])
    return out


def _grid(lo: float, hi: float, n: int, w: np.ndarray, z: np.ndarray, more: Sequence[float]) -> np.ndarray:
    """Frequencies of the curve: even steps on a logarithmic scale, denser at the resonances, and the peaks."""
    steps = np.array([-8.0, -4.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 4.0, 8.0])
    near = (w[:, None] * (1.0 + np.maximum(z, 1e-6)[:, None] * steps)).ravel()
    x = np.concatenate([np.geomspace(lo, hi, n), near, more])
    return np.unique(x[(x >= lo) & (x <= hi)])


def shake(model: ElasticModel, solution: ModelSolution | None, q: Mapping[str, Any]) -> Shaken:
    """One entry of the section ``response``, already read (:mod:`toporlogy.configuration.analysis`)."""
    s = _structure(model, solution, q["under"])
    fr = _damped(model, s, q)
    lo, hi = _TWO_PI * q["from"], _TWO_PI * q["to"]
    base = q["base"]
    direction = np.zeros(model.dim) if base is None else axis_of(base["along"])[:model.dim]
    size = 1.0 if base is None else float(base["acceleration"])
    told: dict[str, Any] = {"name": q["name"], "load": q["load"], "under": q["under"], "from": q["from"], "to": q["to"],
                            "base": None if base is None else {"along": [float(v) for v in direction],
                                                               "acceleration": size},
                            "damping": q["damping"], "loss": q["loss"], "watch": []}
    peaks, patterns = [], []
    for v in q["watch"]:
        C, at = _pattern(model, v)
        F = None if base is not None else _load(model, solution, q["load"])
        top = band_peak(fr, F, C, lo, hi, v["take"], rtol=_RTOL, base=None if base is None else direction)
        peaks.append(top)
        patterns.append((C, at))
    k = max(20, 0 if fr._modes is None else fr._modes.lam.size)
    k = min(k, s.free.size - 2)
    m = fr.modes(k)
    w = np.sqrt(np.maximum(m.lam, 0.0))
    inside = (w >= lo) & (w <= hi)
    told["modes"] = {"used": int(m.lam.size), "in the band": int(inside.sum()),
                     "all below": None if not math.isfinite(m.below) else float(math.sqrt(max(m.below, 0.0)) / _TWO_PI),
                     "coupled": fr.coupled}
    grid = _grid(lo, hi, q["points"], w[inside], _ratios(fr, m.lam, m.Phi)[inside], [p.at for p in peaks])
    forces = _load(model, solution, q["load"]) if base is None else fr.moving_base(direction, patterns[0][0])[0]
    all_places = np.hstack([C for C, _ in patterns])
    if fr.coupled:
        small = fr.reduced(forces, all_places, lo, hi)
        H = small.value(grid)[:, 0]
    else:
        H = fr.modal(grid, forces, all_places, k).value[:, 0]
    at_peaks = np.array([p.at for p in peaks])
    U = size * np.hstack([fr.field(x, forces, k) for x in at_peaks])
    for i, (v, top, (C, at)) in enumerate(zip(q["watch"], peaks, patterns, strict=True)):
        n = ORDERS[v["take"]]
        moved = 0.0 if base is None or n < 2 else float((C.T @ s.rigid()[:, :model.dim] @ (
            direction / np.linalg.norm(direction)))[0])
        h = size * (H[i] * (1j * grid) ** n + moved)
        direct = abs(complex((C.T @ U[:, i])[0]) * (1j * top.at) ** n + size * moved)
        told["watch"].append({
            "name": v["name"], "take": v["take"], "along": v["along"], "at": at, "point": v["point"],
            "value": size * top.value, "bounds": [size * top.lower, size * top.upper], "frequency": top.at / _TWO_PI,
            "check": abs(direct - size * top.value) / max(size * top.value, 1e-300),
            "curve": {"frequency": (grid / _TWO_PI).tolist(), "size": np.abs(h).tolist(),
                      "phase": np.degrees(np.angle(h)).tolist()}})
    told["checked"] = "direct solution" if fr.ratios is None else "modes and static answer"
    where = np.concatenate([at_peaks, w[inside][:_AT_MOST], [lo, hi]])
    more = np.hstack([U, *(size * fr.field(x, forces, k) for x in where[len(at_peaks):])])
    names = [f"{q['name']} at {x / _TWO_PI:.5g}" for x in where]
    names = [f"{v} ({i})" if v in names[:i] else v for i, v in enumerate(names)]
    states, worst, top_each = worst_instant(model, more, names)
    r = recover_stress(states, names[worst])
    value, place = r.largest()
    told["stress"] = {"value": value, "at": [float(v) for v in place], "frequency": float(where[worst] / _TWO_PI),
                      "spread": local_spread(states, r, names[worst]) if value > 0.0 else 0.0,
                      "energy error": estimate_error(states, names[worst], r).relative if value > 0.0 else 0.0,
                      "each": [[float(x / _TWO_PI), float(v)] for x, v in sorted(zip(where, top_each, strict=True))]}
    findings = []
    if inside.sum() > _AT_MOST:
        findings.append(Finding("warning", "many_modes", f"response {q['name']!r}: {int(inside.sum())} modes lie in "
                                f"the band; the stresses are those of the first {_AT_MOST} and of the worst places"))
    if fr.coupled and any(p.upper > p.value * 1.01 for p in peaks):
        findings.append(Finding("warning", "peak", f"response {q['name']!r}: a largest amplitude is known within "
                                f"{100 * max(p.upper / p.value - 1.0 for p in peaks):.2g} % only"))
    return Shaken(told, states, names[worst], findings)
