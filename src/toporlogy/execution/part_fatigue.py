"""The life of an analysed part under its programmes of loads: the worst place, how sure the number is, and a verdict.

The life is that of the prolonged curve of the material. Beside it stand two numbers that need no prolongation:
``least`` takes every cycle beyond the data of the curve for as bad as its last point, and the stress larger by as much
as the stresses of single cells differ from the smooth one at that place; ``most`` takes such cycles for harmless and
the stress for smaller. A limit is met if the least life reaches it and missed if the most does not.

**From finished states** (``docs/foundations/prereg/FD_T07_life_from_states.md``). The stresses are those of the
accepted states of the history that the block names; ``states used`` has their digests, which are those of the result.
A life curve knows stresses that come again and again while the material stays elastic. So the verdict stays open if a
block does not come back to the loads it began with, if the course of a load turns on the way at a time that is not
among the states, if the material goes on flowing at the worst place (by more than :data:`FLOWS` of its elastic strain
in one pass), or if a state was not reached.
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

import numpy as np

from toporlogy.configuration.fatigue_section import life_curve, programme
from toporlogy.core.fatigue import LifeCurve
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.life import KINDS, LoadProgramme, PartLife, part_life, plane_damage_of, plane_signal
from toporlogy.fem.mesh.recovery import spread_of, von_mises_of

if TYPE_CHECKING:
    from toporlogy.execution.analyse import Outcome

__all__ = ["FLOWS", "life_findings", "life_limit", "worst_life"]

_ROWS = 40
FLOWS = 1e-3
"""Plastic strain of one pass over the elastic amplitude: more than that is a cycle in which the material flows."""


def _times(damage: float) -> float | None:
    """Programmes to failure; None: without end."""
    return None if damage == 0.0 else 0.0 if math.isinf(damage) else 1.0 / damage


def _number(v: float) -> float | None:
    return v if math.isfinite(v) else None


def worst_life(o: Outcome, name: str, index: np.ndarray) -> dict[str, Any]:
    """The place with the most damage among ``index`` (cell, node of the cell), every one with the curve of its material
    (module notes). ``life``, ``least`` and ``most`` in programmes, None: without end."""
    s, m, spec = o.solution, o.model, o.analysis.spec
    assert s is not None
    p, asked = programme(spec["fatigue"][name]), spec["fatigue"][name]["stress"]
    if any(c not in s.names for c in p.cases):
        return {"name": name, "life": None, "least": None, "most": None, "states": len(p.states), "cycles": [],
                "blocks": [n for n, _ in p.blocks], "cases": list(p.cases), "without a curve": [],
                "open": ["the history did not reach " + ", ".join(repr(c) for c in p.cases if c not in s.names)]}
    S, names = o.six_of(p.cases), list(spec["materials"])
    pairs, one = np.unique(np.column_stack([m.mesh.cells[index[:, 0], index[:, 1]], m.material_of[index[:, 0]]]),
                           axis=0, return_index=True)
    at = index[one]
    curves = {i: life_curve(v["fatigue"]) for i, v in enumerate(spec["materials"].values()) if v.get("fatigue")}
    out: dict[str, Any] = {
        "name": name, "life": None, "least": None, "most": None, "states": len(p.states),
        "blocks": [n for n, _ in p.blocks], "cases": list(p.cases), "cycles": [],
        "without a curve": [names[i] or "the material" for i in np.unique(pairs[:, 1]).tolist() if i not in curves],
        "open": [], "states used": {c: o.digest_of(c) for c in p.cases}}
    worst: tuple[PartLife, tuple[int, int], int] | None = None
    places = searched = 0
    for i, curve in curves.items():
        own = at[pairs[:, 1] == i]
        if not len(own):
            continue
        f = part_life(S[:, own[:, 0], own[:, 1]], p, curve, KINDS if asked == "worst" else (asked,))
        places, searched = places + len(own), searched + f.searched
        if worst is None or f.damage[1] > worst[0].damage[1]:
            worst = f, (int(own[f.place, 0]), int(own[f.place, 1])), i
    if worst is not None:
        out.update(_at_worst(o, S, p, curves[worst[2]], *worst, np.unique(pairs[:, 0])))
        out.update(places=places, searched=searched)
        if o.history is not None:
            out["open"] = _not_a_cycle(o, p, worst[1], max((r["amplitude"] for r in out["cycles"]), default=0.0))
    return out


def _not_a_cycle(o: Outcome, p: LoadProgramme, at: tuple[int, int], amplitude: float) -> list[str]:
    """Why the states of a history are not the turning points of a cycle that comes again (module notes)."""
    h = o.history
    assert h is not None
    out, ways = [], dict(zip(h.part.cases, h.part.courses, strict=True))
    E = float(o.model.materials[int(o.model.material_of[at[0]])].E)
    for i, (_, f) in enumerate(p.blocks):
        names = [p.cases[int(np.argmax(row))] for row in f]
        if len(set(names)) < 2:
            continue
        t = [h.state(c).t for c in names]
        where = f"block {i + 1}" if len(p.blocks) > 1 else "the block"
        ends = [np.array([w(q) for w in ways.values()]) for q in (t[0], t[-1])]
        if t != sorted(t):
            out.append(f"{where} does not follow the time")
            continue
        if np.abs(ends[0] - ends[1]).max() > 1e-9 * max(np.abs(ends).max(), 1e-300):
            out.append(f"{where} ends with other loads than it began with ({names[0]}, {names[-1]}); what the part "
                       "does on the way back was not calculated")
        missed = sorted({float(q) for w in ways.values() for q in w.turns(t[0], t[-1])
                         if min(abs(q - v) for v in t) > 1e-9 * max(t[-1], 1e-300)})
        if missed:
            out.append(f"loads turn at {', '.join(f'{q:g}' for q in missed[:3])} on the way through {where}, and no "
                       "state of it is there")
        flow = float(o.plastic(names[-1])[at] - o.plastic(names[0])[at])
        if flow > FLOWS * amplitude / E:
            out.append(f"the material flows by {flow:.2g} in every pass of {where} at this place; the life of a stress "
                       "does not count that (strain life: toporlogy.core.fatigue.strain_life)")
    return out


def _at_worst(o: Outcome, S: np.ndarray, p: LoadProgramme, curve: LifeCurve, f: PartLife, at: tuple[int, int], i: int,
              among: np.ndarray) -> dict[str, Any]:
    m, (c, a) = o.model, at
    node = int(m.mesh.cells[c, a])
    assert o.solution is not None

    def seen(six: np.ndarray) -> np.ndarray:
        x = plane_signal(six, p, f.kind, f.normal, f.direction)
        return np.asarray(0.5 * (x.max(axis=0) - x.min(axis=0)))
    unsure = spread_of(o.solution, seen(S), lambda g, cells: seen(o.six_of_cells(p.cases, g, cells)), at)
    here = S[:, c, a]
    more = plane_damage_of(here, p, curve, f, 1.0 + unsure)
    less = plane_damage_of(here, p, curve, f, max(0.0, 1.0 - unsure))
    few, many = curve.life[0] * (1.0 - 1e-9), curve.life[-1] * (1.0 + 1e-9)
    states = [{k: float(v) for k, v in zip(p.cases, row, strict=True)} for row in p.states]
    rows = [{"count": r.count, "amplitude": r.amplitude, "mean": r.mean, "equivalent": _number(r.equivalent),
             "life": _number(r.life), "share": r.share, "from": states[r.states[0]], "to": states[r.states[1]]}
            for r in f.cycles]
    return {
        "life": _times(float(f.damage[1])), "least": _times(float(more[2])), "most": _times(float(less[0])),
        "mesh": unsure, "shorter by": 0.0 if not more[1] > 0.0 else 1.0 if math.isinf(more[1]) else float(
            1.0 - f.damage[1] / more[1]),
        "kind": f.kind, "normal": [float(v) for v in f.normal], "direction": [float(v) for v in f.direction],
        "at": [float(v) for v in m.mesh.points[node]], "material": list(o.analysis.spec["materials"])[i],
        "corner": o._at_corner(node, among), "cycles": rows[:_ROWS], "kinds of cycles": len(rows),
        "von Mises": float(von_mises_of(np.einsum("tc,cv->tv", p.states, here), "solid").max()),
        "count": float(sum(r.count for r in f.cycles)),
        "beyond the data": float(sum(r.share for r in f.cycles if not few <= r.life <= many)),
        "curve": {"cycles": list(curve.life), "amplitude": list(curve.amplitude), "mean": curve.mean,
                  "ultimate": curve.ultimate, "endurance": curve.endurance, "source": curve.source or None},
        "others may be worse": bool(f.bound > f.damage[1])}


def life_limit(t: Mapping[str, Any], q: Mapping[str, Any], grows: bool) -> dict[str, Any]:
    """The verdict on a limit ``q`` from the worst place ``t`` of its programme. ``grows``: the stress of this limit
    went on growing when the mesh was refined."""
    out = {"what": f"life under {q['life']}, in programmes", "value": t["life"], "limit": q["lower"], "safety":
           q["safety"], "uncertainty": t.get("shorter by", 0.0), "reserve": None, "case": q["life"], "at": t.get("at"),
           "verdict": "UNVERIFIED", "why": ""}
    why = [f"the file has no life curve for {', '.join(t['without a curve'])}"] if t["without a curve"] else []
    why += t.get("open", [])
    if "at" not in t:
        return {**out, "why": "; ".join(why)}
    need, least, most, ends = q["lower"] * q["safety"], t["least"], t["most"], t["curve"]["cycles"]
    verdict = "PASS" if least is None or least >= need else "FAIL" if most is not None and most < need else "UNVERIFIED"
    if t["life"] is None:
        why.append("no cycle does damage")
    if verdict == "UNVERIFIED" and t["beyond the data"] > 0.01:
        why.append(f"{100 * t['beyond the data']:.0f} % of the damage comes from cycles whose life lies outside the "
                   f"data of the curve, {ends[0]:g} to {ends[-1]:g} cycles")
    if t["corner"]:
        why.append(t["corner"])
    if t["others may be worse"]:
        why.append(f"only {t['searched']} of {t['places']} places were looked at on all planes")
    if t["corner"] or grows or t.get("open") or (
            verdict == "PASS" and (t["without a curve"] or t["others may be worse"])):
        verdict = "UNVERIFIED"
    return {**out, "verdict": verdict, "reserve": None if t["life"] is None else t["life"] / need,
            "why": "; ".join(why)}


def life_findings(t: Mapping[str, Any], yields: Mapping[str, float | None], flows: bool = False) -> list[Finding]:
    """What to know about the life of a programme before it is used. ``flows``: the stresses are those of a history in
    which the material may yield."""
    out, name = [], f"life under {t['name']!r}"
    if "at" not in t:
        return [Finding("warning", "life", f"{name}: " + ("; ".join(t.get("open", ())) or
                                                          "no material of the part has a life curve"))]
    out += [Finding("warning", "no_cycle", f"{name}: {v}", tuple(t["at"])) for v in t.get("open", ())]
    y = yields.get(t["material"])
    if y is not None and t["von Mises"] > y and not flows:
        out.append(Finding("warning", "life_yields", f"{name}: the von Mises stress at the worst place reaches "
                           f"{t['von Mises']:.5g} and the yield stress is {y:.5g}; these are elastic stresses, and a "
                           "part that yields there has another life", tuple(t["at"])))
    e = t["curve"]["endurance"]
    if e is not None and t["life"] is not None and any(r["equivalent"] is not None and r["equivalent"] <= e
                                                       for r in t["cycles"]):
        out.append(Finding("note", "endurance", f"{name}: larger cycles are there, so those below the endurance limit "
                           "count too, by the prolonged line"))
    return out
