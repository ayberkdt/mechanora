"""An analysed part in motion: what it does after a blow, how hard it presses, which stresses it sees.

The section ``motion`` (:mod:`toporlogy.configuration.motion_section`) is followed with
:class:`toporlogy.fem.mesh.motion.Motion`, twice: with the step of the file and with twice that step. An impact is found
to the first order in the step only, so the difference of the two is about the error of the finer one, and it goes into
the ``uncertainty`` of every largest value. Stresses are calculated at some forty instants of the motion, the largest
strain energy and the largest force of a contact among them, and the worst one is kept as a state of its own; between
those instants a stress can be larger for a moment.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import Analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.motion import Motion, Moved
from toporlogy.fem.mesh.part_history import Course
from toporlogy.fem.mesh.recovery import cell_size, estimate_error, local_spread, recover_stress
from toporlogy.fem.mesh.swing import at_instant

__all__ = ["MotionOutcome", "describe_motion", "follow", "motion_findings", "motion_limit"]

_UNSURE = 0.10


@dataclass
class MotionOutcome:
    """``told``: the entry of the results; ``state``: the part at the instant of the largest stress, as a load case with
    the ``name``."""

    told: dict[str, Any]
    state: ModelSolution
    name: str


def _course(c: Mapping[str, Any]) -> Course:
    if c["ramp"] is not None:
        return Course([0.0, c["ramp"]], [0.0, 1.0])
    return Course([0.0], [1.0]) if c["hold"] is not None else Course(*zip(*c["table"], strict=True))


def _patterns(model: ElasticModel, watch: list[dict[str, Any]]) -> tuple[np.ndarray, list[list[float]]]:
    C, at = np.zeros((model.n_total, len(watch))), []
    used = model.mesh.used_nodes()
    for j, w in enumerate(watch):
        k = "xyz".index(w["along"])
        if w["point"] is not None:
            p = model.points[w["point"]]
            C[p.first + k, j] = 1.0
            at.append([float(v) for v in p.at])
        else:
            node = int(used[np.argmin(np.linalg.norm(model.mesh.points[used] - np.asarray(w["at"]), axis=1))])
            C[model.dim * node + k, j] = 1.0
            at.append([float(v) for v in model.mesh.points[node]])
    return C, at


def _speed_of_waves(model: ElasticModel) -> float:
    """The fastest wave: √((λ + 2μ)/ρ) of the stiffest material."""
    out = []
    for m in model.materials:
        E, nu, rho = float(np.max(m.E)), float(np.max(m.nu)), float(m.rho or 0.0)
        out.append(math.sqrt(E * (1.0 - nu) / ((1.0 + nu) * max(1.0 - 2.0 * nu, 0.02)) / max(rho, 1e-300)))
    return max(out)


def follow(a: Analysis, name: str, model: ElasticModel, solution: ModelSolution | None,
           say: Callable[[str], None] = lambda s: None) -> MotionOutcome:
    """An entry of the section ``motion`` (module notes)."""
    q, path = a.spec["motion"][name], f"motion.{name}"
    try:
        step = q["step"] or float(cell_size(model.mesh).min()) / _speed_of_waves(model)
        steps = q["until"] / step
        if steps > q["steps"]:
            raise ModelError(f"{steps:.3g} steps of {step:.3g}; more than {q['steps']}: give a longer step or a "
                             "shorter motion, or raise steps")
        d = q["damping"]
        m = Motion(model, q["restitution"], None if d is None else (d["ratio"], d["at"]))
        loads = {k: _course(c) for k, c in q["loads"].items()}
        start = None
        if q["start"] is not None:
            if solution is None or q["start"] not in solution.names:
                raise ModelError(f"the load case {q['start']!r} has no state at rest from which the part could be let "
                                 "go")
            start = solution.U[:, solution.names.index(q["start"])]
        C, places = _patterns(model, q["watch"])
        v = m.velocity_of(q["velocity"])
        fine = m.run(q["until"], step, loads, v, start, C, say=lambda s: say(f"{name}: {s}"))
        rough = m.run(q["until"], min(2.0 * step, q["until"]), loads, v, start, C)
    except (ModelError, ValueError) as e:
        raise ConfigError(str(e), path) from e
    told, state, worst = _told(q, fine, rough, places)
    say(f"{name}: {len(fine.t) - 1} steps, largest von Mises stress {told['stress']['value']:.4g}")
    return MotionOutcome(told, state, worst)


def _told(q: Mapping[str, Any], fine: Moved, rough: Moved, places: list[list[float]]
          ) -> tuple[dict[str, Any], ModelSolution, str]:
    name, model = q["name"], fine.model
    names = [f"{name} at {fine.t[k]:.5g}" for k in fine.at]
    names = [f"{v} ({i})" if v in names[:i] else v for i, v in enumerate(names)]
    states = at_instant(model, fine.U, names)
    top = [recover_stress(states, v).largest() for v in names]
    k = int(np.argmax([v for v, _ in top]))
    # the same instants of the rougher run, for the change with the step
    other = at_instant(model, rough.U, [f"{i}" for i in range(rough.U.shape[1])])
    again = max(recover_stress(other, f"{i}").largest()[0] for i in range(rough.U.shape[1]))
    value, at = top[k]
    r = recover_stress(states, names[k])
    thin = slice(None, None, max(1, len(fine.t) // 600))
    total = float((fine.kinetic + fine.strain).max())

    def apart(x: float, y: float) -> float:
        return abs(x - y) / max(abs(x), 1e-300) if x != y else 0.0
    watch = []
    for j, w in enumerate(q["watch"]):
        a, b = (s.watched[j] if w["take"] == "displacement" else s.speed[j] for s in (fine, rough))
        i = int(np.argmax(np.abs(a)))
        watch.append({"name": w["name"], "take": w["take"], "along": w["along"], "at": places[j],
                      "value": float(abs(a[i])), "signed": float(a[i]), "time": float(fine.t[i]),
                      "step": apart(float(np.abs(a).max()), float(np.abs(b).max())), "curve": a[thin].tolist()})
    press = {}
    for c, f in fine.press.items():
        on = np.flatnonzero(f > 0.0)
        h, other_f = float(fine.t[1]), rough.press[c]
        push = float(f.sum()) * h
        window = max(1, int(round(0.01 * len(f))))
        mean = np.convolve(f, np.ones(window) / window, mode="same")
        press[c] = {"impulse": push, "step": apart(push, float(other_f.sum()) * float(rough.t[1])),
                    "largest": float(mean.max()), "over": window * h,
                    "first": float(fine.t[on[0]]) if len(on) else None,
                    "last": float(fine.t[on[-1] + 1]) if len(on) else None,
                    "touching": float(len(on)) * h, "curve": np.concatenate([[0.0], mean])[thin].tolist()}
    told = {"name": name, "until": q["until"], "step": float(fine.t[1]), "steps": len(fine.t) - 1,
            "restitution": q["restitution"], "damping": q["damping"], "start": q["start"], "loads": list(q["loads"]),
            "stress": {"value": value, "at": [float(v) for v in at], "time": float(fine.t[fine.at[k]]),
                       "spread": local_spread(states, r, names[k]) if value > 0.0 else 0.0, "step": apart(value, again),
                       "energy error": estimate_error(states, names[k], r).relative if value > 0.0 else 0.0,
                       "instants": len(names),
                       "each": [[float(fine.t[i]), float(v)] for i, (v, _) in zip(fine.at, top, strict=True)]},
            "watch": watch, "contacts": press, "deepest": fine.deepest,
            "energy": {"kinetic at the start": float(fine.kinetic[0]), "strain at the start": float(fine.strain[0]),
                       "kinetic at the end": float(fine.kinetic[-1]), "strain at the end": float(fine.strain[-1]),
                       "largest strain energy": float(fine.strain.max()), "work of the loads": float(fine.work[-1]),
                       "damped": float(fine.damped[-1]), "lost in impacts": float(fine.lost[-1]),
                       "largest": total, "balance": fine.open},
            "curves": {"time": fine.t[thin].tolist(), "kinetic": fine.kinetic[thin].tolist(),
                       "strain": fine.strain[thin].tolist()}}
    return told, states, names[k]


def motion_limit(t: Mapping[str, Any], q: Mapping[str, Any], corner: str = "") -> dict[str, Any]:
    """The verdict of ``{motion: name, stress: von_mises, upper: …}`` or ``{motion: name, watch: …, upper: …}``.
    ``corner``: why the stress at the worst place has no finite value, if so."""
    if q["watch"] is None:
        v, what = t["stress"], f"von Mises stress during {t['name']}"
        unsure = max(v["spread"], v["energy error"]) + v["step"]
    else:
        v = next(w for w in t["watch"] if w["name"] == q["watch"])
        what, unsure = f"{v['take']} {v['along']} of {v['name']} during {t['name']}", v["step"] + t["stress"][
            "energy error"] ** 2
    allowed, top, why = q["upper"] / q["safety"], v["value"], corner if q["watch"] is None else ""
    verdict = UNVERIFIED if why else PASS if top * (1.0 + unsure) <= allowed else FAIL if top * (
        1.0 - unsure) > allowed else UNVERIFIED
    return {"what": what, "value": top, "limit": q["upper"], "safety": q["safety"], "uncertainty": unsure,
            "reserve": allowed / top if top > 0.0 else None, "verdict": verdict, "case": f"time {v['time']:.5g}",
            "at": v["at"], "why": why}


def motion_findings(t: Mapping[str, Any], size: float) -> list[Finding]:
    """What weakens the answer."""
    out, name = [], f"motion {t['name']}"
    if t["stress"]["step"] > _UNSURE:
        out.append(Finding("warning", "time_step", f"{name}: with twice the step the largest stress is "
                           f"{100 * t['stress']['step']:.0f} % different; a smaller step (now {t['step']:.3g}) tells "
                           "it better"))
    if t["stress"]["energy error"] > 0.2:
        out.append(Finding("warning", "waves_in_the_mesh", f"{name}: at the worst instant the mesh misses "
                           f"{100 * t['stress']['energy error']:.0f} % of the energy norm; an impact sends waves that "
                           "are shorter than the cells, and only smaller cells or damping take them away"))
    if t["deepest"] > 1e-3 * size:
        out.append(Finding("warning", "deep", f"{name}: a face gets {t['deepest']:.3g} into another one, which it "
                           "meets within a step; a smaller step makes this less"))
    k = t["stress"]["time"]
    if t["steps"] > 1 and k >= t["until"] * (1.0 - 1e-9):
        out.append(Finding("warning", "still_growing", f"{name}: the largest stress comes at the end; what follows was "
                           "not calculated"))
    return out


def describe_motion(t: Mapping[str, Any]) -> list[str]:
    """The motion as text for the terminal."""
    s, e = t["stress"], t["energy"]
    out = [f"motion {t['name']}: {t['steps']} steps of {t['step']:.4g}; largest von Mises stress {s['value']:.5g} at "
           f"the time {s['time']:.5g} (+-{100 * s['step']:.2g} % by the step)"]
    out += [f"  {w['take']} {w['along']} of {w['name']}: at most {w['value']:.5g} at {w['time']:.5g} "
            f"(+-{100 * w['step']:.2g} %)" for w in t["watch"]]
    out += [f"  {k}: impulse {c['impulse']:.5g}" + ("" if c["first"] is None else
                                                   f", touches from {c['first']:.4g} to {c['last']:.4g}")
            for k, c in t["contacts"].items()]
    out.append(f"  energy: {e['lost in impacts']:.4g} lost in impacts, {e['damped']:.4g} damped, of at most "
               f"{e['largest']:.4g}")
    return out
