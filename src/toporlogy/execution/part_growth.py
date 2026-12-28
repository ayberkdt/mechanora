"""How a crack of an analysed part grows under a programme of loads, and how many programmes it takes.

The crack is a line of the drawing. It is lengthened step by step: a file of its own for every step, with one more point
at the tip, a new mesh, the load cases, and K from rings of cells around the tip
(:mod:`toporlogy.fem.mesh.crack_front`). Stresses of load cases add, so K of every state of the programme follows from
those of the cases, and the path does not depend on how fast it is gone.

**Direction.** At right angles to the largest stress around the tip, for the state of the programme that pulls the crack
open the most. If other states that open it at least half as much ask for a direction more than :data:`APART` degrees
away, nobody knows where it goes, and the calculation stops with that reason. **Two tips** (a crack that does not begin
at a surface) go forward in proportion to their growth in one programme; the one with the longer way counts the
programmes.

**Between the steps** K² over the length of the crack is interpolated along the path. In a large plate that is one
number, and near an edge it changes slowly. Then the law of the material is summed over the programme
(:func:`toporlogy.core.crack_growth.grow`).

**Three lives.** ``life`` is that of the law as it stands, with overloads if the file asks for them. ``least`` rests on
less: no effect of overloads, growth at the smallest measured range for smaller cycles above the threshold, K larger by
what its integrals leave open, and the end where the largest cycle leaves the data or the plastic zone the elastic part
around it (4/π (K_max/σ_y)² > the way to the next surface, the usual condition for specimens). ``most``: cycles below
the data do nothing, K is smaller. A limit is met if ``least`` reaches it and missed if ``most`` does not. The scatter
of the law itself, which is often a factor of two, is in none of them: that is what the ``safety`` of a limit is for.

**What is not here.** Cracks in solids, whose front changes its shape; contact of the faces; a crack that begins. A
calculation can be taken up again from a file whose line is the path so far; the effect of earlier overloads is lost.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
from scipy.interpolate import PchipInterpolator

from toporlogy.configuration import units
from toporlogy.configuration.analysis import Analysis, MeshProblem, read_analysis
from toporlogy.configuration.drawings import lengths
from toporlogy.configuration.fatigue_section import programme
from toporlogy.configuration.growth_section import growth_law, retardation
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.crack_growth import CycleGroup, GrowthCurve, GrowthLaw, grow, kinked, turn_of_the_crack
from toporlogy.core.fatigue import closed_cycles
from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.crack_front import CrackFront, FrontResponse, crack_fronts, stress_intensities
from toporlogy.fem.mesh.life import LoadProgramme
from toporlogy.fem.mesh.model import ModelError, ModelSolution

__all__ = ["APART", "crack_growth", "cycles_in_order", "describe_growth", "growth_findings", "growth_limit"]

APART = 5.0
_MOST = 200                                                                                          # steps
_KEPT = ("name", "schema_version", "units", "part", "parts", "plane", "thickness", "mesh", "material", "materials",
         "cracks", "points", "supports", "connections", "heat", "loads", "combinations", "residual")
_SAID = {"length": "the length that was asked for", "toughness": "the toughness", "data": "the end of the data",
         "arrest": "a length at which no cycle grows it", "surface": "the next surface", "steps": "the last step",
         "apart": "a place where the loads pull it in different directions"}


def cycles_in_order(p: LoadProgramme) -> Callable[[np.ndarray], list[CycleGroup]]:
    """A function of the signal (states,) of a programme: its closed cycles, in groups that are passed one after the
    other. The cycles between the blocks stand in the block that has their maximum."""
    ends = np.cumsum([0, *(len(f) for _, f in p.blocks)])

    def cycles(x: np.ndarray, idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(n, 2) smallest and largest value, and the state of the largest, in its order."""
        i, j = (v[0] for v in closed_cycles(x[idx][None, :]))
        i, j = idx[i[i >= 0]], idx[j[j >= 0]]
        top, low = np.where(x[i] >= x[j], i, j), np.where(x[i] >= x[j], j, i)
        order = np.argsort(top, kind="stable")
        return np.column_stack([x[low], x[top]])[order], top[order]

    def groups(x: np.ndarray) -> list[CycleGroup]:
        *own, (n, all_) = p.passes
        C, top = cycles(x, all_)
        if len(p.blocks) == 1:
            return [(n, C)]
        alone = iter(own)
        out: list[CycleGroup] = []
        for b, (times, _) in enumerate(p.blocks):
            if times > 1.0:
                w, idx = next(alone)
                out.append((w, cycles(x, idx)[0]))
            out.append((1.0, C[(top >= ends[b]) & (top < ends[b + 1])]))
        return out
    return groups


@dataclass
class _Tip:
    """One end of the line: the way that it has gone, and at each step K of the cases for the direction it takes, the
    error of K, the way to the next surface, the turn [deg] and the place."""

    end: int
    owed: float = 0.0
    way: list[float] = field(default_factory=lambda: [0.0])
    K: list[np.ndarray] = field(default_factory=list)
    error: list[float] = field(default_factory=list)
    free: list[float] = field(default_factory=list)
    turn: list[float] = field(default_factory=list)
    at: list[list[float]] = field(default_factory=list)


def _line(a: Analysis, raw: Mapping[str, Any], crack: str) -> list[list[float]]:
    """The list of points of a crack in the content of a file, to be written to; its lengths as plain numbers."""
    face = a.spec["cracks"][crack]["face"]
    part = raw.get("part")
    if part is None:
        own, _, face = face.partition(".")
        part = raw["parts"].get(own)
    lines = (part or {}).get("lines") or {}
    line = lines.get(face)
    if isinstance(line, Mapping) and line.get("type") == "polyline" and set(line) <= {"type", "points"}:
        line = line["points"]
    if not isinstance(line, list):
        raise ConfigError("grows only if it is a list of points under lines of the drawing", f"cracks.{crack}.face")
    errors: list[tuple[str, str]] = []
    with units.use(a.units):
        points = lengths(line, f"cracks.{crack}", errors)
    if errors:
        raise ConfigError(errors)
    line[:] = [[float(v) for v in q] for q in points]
    lines[face] = line
    return line


def _length(line: list[list[float]]) -> float:
    return float(np.linalg.norm(np.diff(np.array(line), axis=0), axis=1).sum())


def _solve(b: Analysis, cases: Sequence[str]) -> ModelSolution:
    s = b.setup(b.mesher()).solve(b.spec["solve"]["method"])
    return s.combined(b.spec["combinations"]) if any(c not in s.names for c in cases) else s


def _around(s: ModelSolution, front: CrackFront, name: str, cases: Sequence[str], given: Any
            ) -> tuple[np.ndarray, float]:
    """(cases, 2) K_I and K_II at a tip, and their error relative to the largest."""
    K, off = np.empty((len(cases), 2)), np.empty(len(cases))
    for i, c in enumerate(cases):
        r: FrontResponse = next(q for q in stress_intensities(s, name, c, given)
                                if np.allclose(q.front.points[0], front.points[0]))
        K[i] = r.mean[0, :2]
        size = math.sqrt(max(float(r.energy[0]) * r.E, 1e-300))
        off[i] = max(float(r.spread[0]), abs(float(np.hypot(*K[i])) - size) / size) * size
    return K, float(off.max() / max(float(np.hypot(K[:, 0], K[:, 1]).max()), 1e-300))


class _Apart(ValueError):
    """The loads ask for different directions."""


def _turned(K: np.ndarray, F: np.ndarray) -> tuple[float, np.ndarray]:
    """The turn [rad] of the crack for K (cases, 2) and the states F (states, cases), and K of the cases there."""
    k = F @ K
    turns = np.array([turn_of_the_crack(float(a), float(b)) for a, b in k])
    size = np.array([float(kinked(a, b, t)) for (a, b), t in zip(k, turns, strict=True)])
    i = int(np.argmax(size))
    strong = size > 0.5 * max(float(size[i]), 0.0)
    if size[i] > 0.0 and np.degrees(np.abs(turns[strong] - turns[i]).max(initial=0.0)) > APART:
        raise _Apart(f"the states of the programme pull the crack in directions that are "
                     f"{np.degrees(np.ptp(turns[strong])):.0f} degrees apart; how it grows then is not known")
    return float(turns[i]), kinked(K[:, 0], K[:, 1], float(turns[i]))


@dataclass
class _Path:
    """The steps of a crack: its tips, the points of its line, how the steps ended."""

    tips: list[_Tip]
    lines: list[list[list[float]]]
    ended: str
    why: str = ""


def _walk(a: Analysis, q: Mapping[str, Any], p: LoadProgramme, law_of: Callable[[int], GrowthLaw],
          say: Callable[[str], None]) -> tuple[_Path, int]:
    """All steps, and the number of the material around the tip."""
    raw = {k: copy.deepcopy(v) for k, v in a.raw.items() if k in _KEPT}
    raw["solve"] = {"method": a.spec["solve"]["method"], "max_cells": a.spec["solve"]["max_cells"]}
    line, name, F, order = _line(a, raw, q["crack"]), q["crack"], p.states, cycles_in_order(p)
    path, material = _Path([], [], "steps"), 0
    given = a.spec["cracks"][name]["radii"]
    for n in range(_MOST):
        path.lines.append(copy.deepcopy(line))
        try:
            s = _solve(replace(read_analysis(raw, a.folder), halvings=a.halvings), p.cases)
            fronts = crack_fronts(s.model, name)
            P = np.array(line)
            if not path.tips:
                near = [int(np.argmin([np.linalg.norm(f.points[0] - P[k]) for k in (0, -1)])) for f in fronts]
                path.tips = [_Tip(k) for k in near]
            cell = max(f.cell for f in fronts)
            step = q["step"] or min(6.0 * cell, max(cell, 0.25 * _length(line)))
            found = []
            for tip in path.tips:
                f = fronts[int(np.argmin([np.linalg.norm(q.points[0] - P[-tip.end]) for q in fronts]))]
                K, off = _around(s, f, name, p.cases, given if n == 0 else None)
                material = _material(s, f)
                found.append((K, off, f))
            ways = [_turned(K, F) for K, _, _ in found]
        except (MeshProblem, ModelError, _Apart) as e:
            if n == 0:
                raise ConfigError(str(e), f"growth.{q['name']}") from e
            path.lines.pop()
            path.ended, path.why = "apart" if isinstance(e, _Apart) else "surface", str(e)
            for tip in path.tips:                                                     # the step that could not be made
                tip.way = tip.way[:len(tip.K)]
            return path, material
        law, rates = law_of(material), []
        for tip, (_, off, f), (turn, k) in zip(path.tips, found, ways, strict=True):
            tip.K.append(k)
            tip.error.append(off)
            tip.free.append(float(f.free))
            tip.turn.append(math.degrees(turn))
            tip.at.append([float(v) for v in f.points[0]])
            rates.append((float(sum(w * law(c[:, 0], c[:, 1]).sum() for w, c in order(F @ k))), turn, f))
        lead = max(path.tips, key=lambda t: t.way[-1])
        say(f"{name}: step {n}, grown {lead.way[-1]:.4g}, K_max {float((F @ lead.K[-1]).max()):.4g}")
        top = max(r for r, _, _ in rates)
        if top <= 0.0 or math.isinf(top) or (q["until"] is not None and lead.way[-1] >= q["until"] - 0.02 * step):
            path.ended = "arrest" if top <= 0.0 else "toughness" if math.isinf(top) else "length"
            return path, material
        rest = math.inf if q["until"] is None else (q["until"] - lead.way[-1]) / max(
            rates[path.tips.index(lead)][0] / top, 1e-3)
        ahead = rest if rest < 1.25 * step else step                                             # no crumb at the end
        for tip, (r, turn, f) in zip(path.tips, rates, strict=True):
            tip.owed += ahead * r / top
            go = tip.owed if tip.owed >= 0.5 * ahead else 0.0
            if go:
                x = f.points[0] + go * (math.cos(turn) * f.ahead[0] + math.sin(turn) * f.normal)
                line.insert(len(line) if tip.end else 0, [float(v) for v in x])
                tip.owed = 0.0
            tip.way.append(tip.way[-1] + go)
    path.why = f"{_MOST} steps were not enough; a larger step or a smaller until is needed"
    for tip in path.tips:
        tip.way = tip.way[:len(tip.K)]
    return path, material


def _material(s: ModelSolution, f: CrackFront) -> int:
    """The number of the material around a tip."""
    m = s.model
    far = np.linalg.norm(m.mesh.points[m.mesh.cells] - f.points[0], axis=2).min(axis=1)
    return int(m.material_of[int(np.argmin(far))])


def crack_growth(a: Analysis, name: str, say: Callable[[str], None] = lambda s: None) -> dict[str, Any]:
    """The entry ``name`` of the section ``growth`` (module notes): the steps, the three lives, what happens on the
    way."""
    q = {**a.spec["growth"][name], "name": name}
    p = programme(a.spec["fatigue"][q["programme"]])
    materials = list(a.spec["materials"].items())

    def law_of(i: int) -> GrowthLaw:
        region, m = materials[i]
        if m.get("growth") is None:
            raise ConfigError("has no law of crack growth (growth), and the crack grows in it",
                              f"materials.{region}" if region else "material")
        return growth_law(m["growth"])
    path, i = _walk(a, q, p, law_of, say)
    law, m = law_of(i), materials[i][1]
    flow = float(m["yield"]) if isinstance(m.get("yield"), int | float) else None
    after = retardation(q["retardation"], flow, a.spec["plane"])
    tip = max(path.tips, key=lambda t: t.way[-1])
    first = _length(path.lines[0])
    x, order, F = np.array(tip.way[:len(tip.K)]), cycles_in_order(p), p.states
    out: dict[str, Any] = {"name": name, "crack": q["crack"], "programme": q["programme"], "first": first,
                           "tips": len(path.tips), "ended": path.ended, "why": path.why, "events": [],
                           "line": path.lines[-1], "states": len(F), "blocks": [n for n, _ in p.blocks],
                           "kinds of cycles": len({tuple(np.round(c, 9)) for _, g in order(F @ tip.K[0]) for c in g})}
    if len(x) < 2 or x[-1] <= 0.0:                                                 # broken, or standing, from the start
        none = path.ended == "arrest"
        life = math.inf if none else 0.0 if path.ended == "toughness" else math.nan
        lives = {"life": life, "least": life, "most": life}
        curve = None
    else:
        keep = np.flatnonzero(np.r_[True, np.diff(x) > 0.0])
        signed = np.array(tip.K)[keep]
        square = PchipInterpolator(first + x[keep], signed * np.abs(signed) / (first + x[keep])[:, None], axis=0)
        wide = PchipInterpolator(x[keep], np.array(tip.free)[keep])

        def K(at: float) -> np.ndarray:
            """Of the cases, for a length of the crack."""
            c = min(max(at, first), first + float(x[-1]))
            v = c * square(c)
            return np.asarray(np.sign(v) * np.sqrt(np.abs(v)))

        def run(law: GrowthLaw, times: float, last: float, after: Any = None) -> GrowthCurve:
            return grow(_scaled(p, K, order, times), law, first, last, after)
        off, end = float(np.max(tip.error)), first + float(x[-1])
        small = end
        if flow is not None:
            for at in np.linspace(first, end, 201):
                if 4.0 / math.pi * (float((F @ K(at)).max()) / flow) ** 2 > float(wide(at - first)):
                    small = float(at)
                    break
        curve = run(law, 1.0, end, after)
        cautious = run(replace(law, inside=True), 1.0 + off, small) if small > first else None
        bold = run(replace(law, threshold=max(law.threshold, law.of[0])), 1.0 - off, end, after)
        lives = {"life": curve.life, "least": 0.0 if cautious is None else cautious.life, "most": bold.life}
        if path.ended in ("surface", "steps", "length", "apart") and curve.ended == "length":
            curve.ended = path.ended
        out["ended"] = curve.ended
        out["curve"] = {"rounds": curve.rounds.tolist(), "length": curve.length.tolist(), "high": curve.high.tolist(),
                        "range": law.range_at_zero(curve.low, curve.high).tolist()}
        out["uncertainty of K"] = off
        out["events"] = _events(curve, law, path, tip, first, small if flow is not None else None, end)
    out["steps"] = [{"grown": float(v), "at": tip.at[k], "turn": tip.turn[k], "K": float((F @ tip.K[k]).max()),
                     "uncertainty": tip.error[k], "free": tip.free[k],
                     "rounds": None if curve is None or first + v > curve.length[-1] * (1.0 + 1e-9) else float(
                         np.interp(first + v, curve.length, curve.rounds))} for k, v in enumerate(x)]
    out |= {k: None if math.isinf(v) or math.isnan(v) else v for k, v in lives.items()}
    out["without end"] = [k for k, v in lives.items() if math.isinf(v)]
    out["without a yield stress"] = flow is None
    return out


def _scaled(p: LoadProgramme, K: Callable[[float], np.ndarray], order: Callable[[np.ndarray], list[CycleGroup]],
            times: float) -> Callable[[float], list[CycleGroup]]:
    """The cycles at a length, with K ``times`` as large. If every state is a multiple of one mixture of the cases, they
    are counted once."""
    one = p.one_state
    if one is None:
        return lambda at: order(p.states @ (times * K(at)))
    g, mix = one
    up, down = order(g), order(-g)

    def cycles(at: float) -> list[CycleGroup]:
        k = times * float(mix @ K(at))
        return [(n, abs(k) * c) for n, c in (up if k >= 0.0 else down)]
    return cycles


def _events(curve: GrowthCurve, law: GrowthLaw, path: _Path, tip: _Tip, first: float, small: float | None, end: float
            ) -> list[dict[str, Any]]:
    """What happens on the way, in its order."""
    def at(length: float, what: str) -> dict[str, Any]:
        return {"length": float(length), "rounds": float(np.interp(length, curve.length, curve.rounds)), "what": what}
    out = [at(first, "begins")]
    d = law.range_at_zero(curve.low, curve.high)
    for k, t in enumerate(tip.turn):
        if abs(t) > APART and k < len(tip.way) - 1 and first + tip.way[k] <= curve.length[-1]:
            out.append(at(first + tip.way[k], f"turns by {t:.0f} degrees"))
    beyond = np.flatnonzero(d > law.of[1])
    if len(beyond):
        out.append(at(curve.length[beyond[0]], "the largest cycle leaves the measured range of the law"))
    if small is not None and small < end and small <= curve.length[-1]:
        out.append(at(small, "the plastic zone is no longer small beside the material around it"))
    out.append(at(curve.length[-1], f"reaches {_SAID[curve.ended]}"))
    return sorted(out, key=lambda e: e["length"])


def growth_limit(t: Mapping[str, Any], q: Mapping[str, Any]) -> dict[str, Any]:
    """The verdict of a limit ``{growth: name, lower: programmes, safety: …}``."""
    need = q["lower"] * q["safety"]
    endless = t["without end"]
    least, life, most = (math.inf if k in endless else t[k] for k in ("least", "life", "most"))
    why = ""
    if life is None:
        verdict, why = UNVERIFIED, f"the crack could not be followed: {t['why']}"
    elif least >= need:
        verdict = PASS
    elif most < need and t["ended"] in ("toughness", "data"):
        verdict = FAIL
    else:
        verdict = UNVERIFIED
        why = (f"the crack was followed to {_SAID[t['ended']]} only" if most < need else
               f"between {least:.3g} programmes without the effect of overloads and inside the data of the law, and "
               + ("no end" if math.isinf(most) else f"{most:.3g}") + " at most")
    known = life is not None and math.isfinite(life)
    return {"what": f"growth of crack {t['crack']}, in programmes", "value": life if known else None,
            "limit": q["lower"], "safety": q["safety"], "uncertainty": t.get("uncertainty of K", 0.0),
            "reserve": life / need if known else None, "verdict": verdict, "case": t["programme"],
            "at": t["steps"][0]["at"] if t["steps"] else None, "why": why}


def growth_findings(t: Mapping[str, Any]) -> list[Finding]:
    """What weakens the number of programmes."""
    out = []
    if t["ended"] in ("surface", "steps", "apart"):
        out.append(Finding("warning", "growth_stopped", f"crack {t['crack']} was followed to {_SAID[t['ended']]} only: "
                           f"{t['why']}"))
    begins = next((e for e in t["events"] if "measured range" in e["what"]), None)
    if begins is not None and begins["rounds"] <= 0.0:
        out.append(Finding("warning", "beyond_the_law", f"the cycles of {t['programme']} are above the measured range "
                           "of the law of crack growth from the beginning"))
    if t["without a yield stress"]:
        out.append(Finding("note", "no_yield_stress", f"crack {t['crack']}: without the yield stress of the material "
                           "nobody checks that the plastic zone at its tip stays small"))
    return out


def describe_growth(t: Mapping[str, Any]) -> list[str]:
    """The growth as text for the terminal."""
    def said(k: str) -> str:
        return "without end" if k in t["without end"] else "unknown" if t[k] is None else f"{t[k]:.4g}"
    much = "no end, it reaches" if "life" in t["without end"] else f"{said('life')} programmes to"
    out = [f"crack {t['crack']} under {t['programme']}: {much} {_SAID[t['ended']]} "
           f"(at least {said('least')}, at most {said('most')})"]
    out += [f"  {e['rounds']:>10.4g} programmes, length {e['length']:.4g}: {e['what']}" for e in t["events"]]
    return out
