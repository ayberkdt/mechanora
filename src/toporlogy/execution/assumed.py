"""What one analysis takes for granted, and which of it the program looked at.

Every analysis rests on assumptions about the part, its loads and its material. :func:`assumed` lists those that this
one makes (:data:`~toporlogy.configuration.assumptions.ASSUMPTIONS`) with one of four states:

* ``holds``: calculated, and small enough or on the right side of a limit; the number is told;
* ``does not hold``: calculated, and not so;
* ``accepted``: the file gives a reason (section ``assumptions``), and that reason is printed. A number that speaks
  against the assumption is printed beside it;
* ``open``: the program cannot know it. Whoever uses the result has to.

No state is a statement about the library; :func:`~toporlogy.execution.analyse.rests_on` lists those.
"""
from __future__ import annotations

import math
from collections.abc import Iterator, Mapping
from typing import TYPE_CHECKING, Any

import numpy as np

from toporlogy.configuration.analysis import place_text, support_name, touching
from toporlogy.configuration.assumptions import ASSUMPTIONS
from toporlogy.fem.mesh.findings import SMALL
from toporlogy.fem.mesh.recovery import von_mises_of

if TYPE_CHECKING:
    from toporlogy.execution.analyse import Outcome

__all__ = ["ACCEPTED", "BROKEN", "HOLDS", "OPEN", "assumed", "assumed_line"]

HOLDS, BROKEN, ACCEPTED, OPEN = "holds", "does not hold", "accepted", "open"
_Row = tuple[str, str, str]


def _percent(x: float) -> str:
    v = 100.0 * x
    return "0 %" if not v else f"{v:.0f} %" if abs(v) >= 10.0 else f"{v:.2g} %" if abs(v) >= 0.01 else \
        f"{v:.0e} %".replace("e-0", "e-")


def _codes(r: Mapping[str, Any]) -> set[str]:
    return {f["code"] for f in r["findings"]}


def _displacements(o: Outcome, r: Mapping[str, Any]) -> _Row:
    """How large the next terms of large displacements are."""
    name = "small_displacements"
    told = {k: c["second order"] for k, c in r["cases"].items() if c.get("second order")}
    if not told:
        size = float(np.ptp(o.model.mesh.points[o.model.mesh.used_nodes()], axis=0).max())
        u = max((c["largest displacement"] for c in r["cases"].values()), default=0.0)
        return name, BROKEN if "large_displacement" in _codes(r) else OPEN, (
            f"the largest displacement is {_percent(u / size)} of the size of the part. That is a rule of thumb: the "
            "influence on stiffness and stress was not calculated"
            + ("" if o.history is not None else " (not done with contact)" if "contacts" in r else
               " (it needs solve.method: direct)"))
    case = max(told, key=lambda k: float(told[k]["size"]))
    q = told[case]
    return name, HOLDS if q["size"] <= SMALL else BROKEN, (
        f"calculated for {case!r}, the case where it matters most: with the next terms of large displacements the "
        f"loads move their points by {_percent(q['softer'])} further and the largest stress changes by "
        f"{_percent(q['stress'])}")


def _elastic(o: Outcome, r: Mapping[str, Any]) -> _Row:
    """The largest stress against the yield stresses."""
    given = [np.min(y) for y in o.yields if y is not None]
    top = max([*(c["largest von Mises stress"] for c in r["cases"].values()),
               *(q["stress"]["value"] for q in r.get("response", ()))], default=0.0)
    if len(given) < len(o.yields) or not given:
        return "linear_elastic", OPEN, (f"the largest von Mises stress is {top:.4g}, and the file gives no yield stress"
                                        + (" for every material" if given else ""))
    assert o.solution is not None
    if top <= min(given):
        return "linear_elastic", HOLDS, f"the largest von Mises stress is {top:.4g}, the yield stress {min(given):.4g}"
    if not any(c["largest von Mises stress"] == top for c in r["cases"].values()):
        return "linear_elastic", BROKEN, (f"the largest von Mises stress {top:.4g} of a response is above the yield "
                                          f"stress {min(given):.4g}")
    m = o.model
    limit = np.array([np.inf if y is None else float(np.min(y)) for y in o.yields])[m.material_of][:, None]
    dV = m.problem.geom.dV
    share = 0.0
    for case in r["cases"]:
        s = o.solution.full_stress(case)
        share = max(share, float(dV[von_mises_of(s) > limit].sum() / dV.sum()))
    return "linear_elastic", BROKEN, (f"the largest von Mises stress {top:.4g} is above the yield stress "
                                      f"{min(given):.4g}, in {_percent(share)} of the volume")


def _loads(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    turned = [(k, c["second order"]["pressure"]) for k, c in r["cases"].items()
              if (c.get("second order") or {}).get("pressure") is not None]
    if turned:
        case, share = max(turned, key=lambda q: abs(q[1]))
        yield "dead_loads", HOLDS if abs(share) <= SMALL else BROKEN, (
            f"pressures that turn with their faces would move the part by {_percent(share)} further in {case!r}")
    f = [q["frequency"] for q in r["frequencies"] if q["frequency"] > 0.0]
    yield "quasi_static", OPEN, (
        "natural frequencies are not calculated (modes: 1 does it)" if not f else
        f"the lowest natural frequency is {f[0]:.4g} Hz: a load that takes at least "
        f"{1.0 / (math.pi * SMALL * f[0]):.2g} s to come exceeds this answer by {100 * SMALL:g} % at most")


def _vibration(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    of = r.get("response", ())
    if not of:
        return
    size = float(np.ptp(o.model.mesh.points[o.model.mesh.used_nodes()], axis=0).max())
    top = max(float(np.linalg.norm(q.state.displacement(q.name), axis=1).max()) for q in o.shaken)
    yield "linear_vibration", OPEN, f"the part moves by {_percent(top / size)} of its size at its largest stress"
    one = [q["name"] for q in of if q["damping"] is not None or not isinstance(q["loss"], Mapping)]
    if one:
        yield "one_damping_for_all_modes", OPEN, ", ".join(one) + ": a peak is as high as its damping is small"
    if any(q["base"] is not None for q in of):
        yield "supports_move_alike", OPEN, ", ".join(q["name"] for q in of if q["base"] is not None)


def _motion(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    of = r.get("motion", ())
    if not of:
        return
    turned = 0.0
    for q in o.followed:                                            # the largest turn of a cell at the worst instant
        g = o.model.problem.geom
        u = q.state.displacement(q.name)[o.model.mesh.cells]
        H = np.einsum("eni,eqnj->eqij", u, g.dNdx).mean(axis=1)
        W = 0.5 * (H - np.swapaxes(H, 1, 2))
        turned = max(turned, float(np.sqrt((W ** 2).sum(axis=(1, 2)) / 2.0).max()))
    yield "small_displacements_in_motion", HOLDS if turned < 0.05 else BROKEN, (
        f"at its largest stress no cell has turned by more than {turned:.2g} rad")
    if touching(o.analysis.spec):
        yield "impact_law_of_the_nodes", OPEN, ", ".join(
            f"{q['name']}: restitution {q['restitution']:g}, "
            f"{_percent(q['energy']['lost in impacts'] / max(q['energy']['largest'], 1e-300))} of the energy lost in "
            "impacts" for q in of)


def _part(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    spec, m = o.analysis.spec, o.model
    held = [support_name(q, i) for i, q in enumerate(spec["supports"]) if q["type"] == "fixed"]
    if held:
        yield "rigid_supports", OPEN, "fixed: " + ", ".join(held)
    if not spec["residual"]:
        yield "stress_free_start", OPEN, ("the file gives none (residual)" if o.history is not None else
                                          "a history can start with them (residual)")
    pairs = touching(spec)
    if len(o.analysis.parts) > 1 or pairs:
        yield "no_new_contact", OPEN, (
            f"contact is calculated for {', '.join(pairs)}; other faces do not feel each other" if pairs else
            f"{len(o.analysis.parts)} parts, and no contact between them")
    if any(q["type"] in ("contact", "floor") and q["friction"] for q in (*spec["connections"], *spec["supports"])):
        yield "coulomb_friction", OPEN, ", ".join(
            f"{q['name']}: {q['friction']:g}" for q in (*spec["connections"], *spec["supports"])
            if q["type"] in ("contact", "floor") and q["friction"])
    screws = [q["name"] for q in spec["connections"] if q["type"] == "bolt" and q["torque"] is not None]
    if screws:
        yield "torque_makes_the_force", OPEN, ", ".join(screws) + ": force = torque / (nut factor x diameter)"
    if m.dim == 2 and m.plane != "axisymmetric":
        size = float(np.ptp(m.mesh.points[m.mesh.used_nodes()], axis=0).min())
        yield "plane_state", OPEN, (f"plane {m.plane}" + (f", {_percent(m.thickness / size)} as thick as its smaller "
                                                          "side is long" if "thickness" in o.analysis.raw else ""))
    if r["buckling"] and not spec["imperfection"]:
        first = [b["factors"][0] for b in r["buckling"] if b["factors"]]
        yield "perfect_shape", OPEN, (f"the first buckling factor is {min(first):.4g}" if first else
                                      "no buckling was found") + "; an imperfection and a history show what a real " \
            "part is worth"
    elif o.history is not None and o.history.large and not spec["imperfection"]:
        yield "perfect_shape", OPEN, "no imperfection is given"
    if r["buckling"]:
        broken = "yields_first" in _codes(r)
        yield "straight_before_it_buckles", BROKEN if broken else OPEN, (
            "the part yields before it buckles" if broken else
            "a history with large displacements shows whether the part softens on the way")


def _material(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    spec = o.analysis.spec
    if any(not m["orthotropic"] for m in spec["materials"].values()):
        yield "isotropic_stiffness", OPEN, "E and nu are the same in every direction"
    warm = o.solution.thermal if o.solution is not None else {}
    if warm and any(not isinstance(m[k], Mapping) for m in spec["materials"].values() for k in ("E", "alpha")
                    if m.get(k) is not None):
        change = max((float(np.abs(v).max()) for v in warm.values()), default=0.0)
        yield "constant_properties", OPEN, (f"the temperature changes by up to {change:.4g}, and E or alpha is one "
                                            "number")
    asked = dict.fromkeys(q["crack"] for q in [*spec["results"], *spec["limits"]] if q["kind"] == "crack")
    for name in asked if o.solution is not None else ():
        found = {c: o.crack(c, name) for c in r["cases"]}
        case = max(found, key=lambda c: found[c]["value"][3])
        shut = [c for c, v in found.items() if any(f["shut"] for f in v["fronts"])]
        yield "closed_faces_are_free", BROKEN if shut else HOLDS, (
            f"crack {name}: K_I < 0 in {', '.join(shut)}" if shut else f"crack {name}: K_I > 0 wherever it counts")
        flow = [float(np.min(y)) for y in o.yields if y is not None]
        if not flow:
            yield "small_scale_yielding", OPEN, f"crack {name}: the file gives no yield stress"
            continue
        need, room = 2.5 * (found[case]["value"][3] / min(flow)) ** 2, o._crack_room(name, found[case])
        yield "small_scale_yielding", HOLDS if need <= room else BROKEN, (
            f"crack {name}: 2.5 (K / yield)^2 = {need:.3g} in {case!r}, the crack and the material around it "
            f"{room:.3g}")
    if any(q.get("average") for q in [*spec["results"], *spec["limits"]]):
        yield "free_faces_at_the_corner", OPEN, "stresses are averaged over a distance"
        if len(spec["materials"]) > 1:
            yield "one_material_within_the_distance", OPEN, "stresses are averaged over a distance"
    h = o.history
    if h is None:
        return
    laws = {m["law"]["type"] for m in spec["materials"].values() if m["law"] is not None}
    turns = any(b < a for c in o.analysis.courses().values() for a, b in zip(c.factors, c.factors[1:], strict=False))
    if laws & {"j2", "hill"} and turns:
        yield "isotropic_hardening", OPEN, "a load goes back; law chaboche knows the Bauschinger effect"
    if laws and not h.large:
        top = max((c.get("largest plastic strain", 0.0) for c in r["cases"].values()), default=0.0)
        yield "small_strains", HOLDS if top <= SMALL else BROKEN, f"the largest plastic strain is {_percent(top)}"
    if laws and not o.analysis.heats_itself:
        yield _unwarmed(o, r)


def _unwarmed(o: Outcome, r: Mapping[str, Any]) -> _Row:
    """What the plastic work would do to the temperature if it stayed where it is made."""
    name, spec = "work_warms_nothing", o.analysis.spec
    seen = (r["heat"]["coldest"], r["heat"]["hottest"]) if r.get("heat") else None
    holds = [q for q in (o.analysis.heat_per_volume(m, seen) for m in spec["materials"]) if q is not None]
    rows = [(c.get("largest plastic strain", 0.0) * c["largest von Mises stress"] / q, k)
            for k, c in r["cases"].items() for q in holds]
    if not rows:
        return name, OPEN, "history.heating needs the density and the specific heat `c` of the material"
    most, case = max(rows)
    return name, HOLDS if most < 5.0 else BROKEN, (
        f"if no heat went away, the place of the largest strain would get warmer by at most about {most:.2g} degrees "
        f"in {case!r}")


def _heat(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    h, spec = r.get("heat"), o.analysis.spec
    if h is None:
        return
    if "states" not in h:
        yield "steady_heat", OPEN, "heat is calculated for the end of all changes; heat.time follows them"
    else:
        yield "boundaries_from_the_start", OPEN, "every boundary acts from the first moment on"
        yield "no_latent_heat", OPEN, f"temperatures from {h['coldest']:.4g} to {h['hottest']:.4g}"
    q = (spec["history"] or {}).get("heating")
    if q is not None and q["share"] is not None:
        share = q["share"] if isinstance(q["share"], Mapping) else {"the part": q["share"]}
        yield "fixed_share_of_the_work", OPEN, ", ".join(f"{v:g} in {k}" for k, v in share.items() if v is not None)
    if any(m.get("k") is not None and not isinstance(m["k"], Mapping) for m in spec["materials"].values()):
        yield "constant_heat_properties", OPEN, (f"temperatures from {h['coldest']:.4g} to {h['hottest']:.4g}, and k "
                                                 "is one number")
    shine = [q for b in spec["heat"]["boundaries"] for q in ([b] if b["type"] == "radiation" else b.get("faces") or ())]
    if shine:
        yield "grey_diffuse_faces", OPEN, "emissivity " + ", ".join(
            f"{q['emissivity']:g} of {place_text(q['where'])}" for q in shine)
    if "rooms" in h:
        yield "clear_between_faces", OPEN, ", ".join(h["rooms"])
    if spec["heat"]["joints"]:
        yield "joint_conducts_evenly", OPEN, "; ".join(
            f"{name}: the temperature steps by {v['drop']:.3g} in the mean"
            for name, v in (h["states"][max(h["states"], key=lambda k: h["states"][k]["time"])] if "states" in h else h
                            )["joints"].items())


def _fatigue(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    told = [t for t in r.get("fatigue", ()) if "at" in t]
    if not told:
        return
    known = all(y is not None for y in o.yields)
    broken = "life_yields" in _codes(r)
    top = max(t["von Mises"] for t in told)
    yield "elastic_cycles", BROKEN if broken else HOLDS if known else OPEN, (
        f"the largest von Mises stress at the worst place is {top:.4g}" + ("" if known else
                                                                          ", and no yield stress is given"))
    if any(len({round(c["amplitude"], 9) for c in t["cycles"]}) > 1 for t in told):
        yield "miner", OPEN, "cycles of more than one size"
    yield "plane_of_the_material", OPEN, ", ".join(sorted({f"{t['kind']} stress" for t in told}))
    yield "programme_repeats", OPEN, f"{len(told)} programme(s)"


def _growth(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    told, asked = r.get("growth", ()), o.analysis.spec["growth"]
    if not told:
        return
    yield "crack_is_long", OPEN, ", ".join(f"crack {t['crack']} begins with {t['first']:.4g}" for t in told)
    yield "law_of_this_sheet", OPEN, "; ".join(
        f"crack {t['crack']}: K = {t['steps'][0]['K']:.4g} at the beginning, {t['steps'][-1]['K']:.4g} at the last step"
        for t in told)
    many = [t["name"] for t in told if t["kinds of cycles"] > 1 and asked[t["name"]]["retardation"] is None]
    if many:
        yield "cycles_grow_alone", OPEN, f"cycles of more than one size in {', '.join(many)}"
    slowed = [t["name"] for t in told if asked[t["name"]]["retardation"] is not None]
    if slowed:
        yield "overload_slows_in_its_zone", OPEN, ", ".join(slowed) + ": no limit is passed because of it"
    for t in told:
        if t["without a yield stress"] or not t["events"]:
            continue
        end = next((e for e in t["events"] if "plastic zone" in e["what"]), None)
        yield "small_scale_yielding", HOLDS if end is None else BROKEN, (
            f"crack {t['crack']}: up to its last length" if end is None else
            f"crack {t['crack']}: not from a length of {end['length']:.4g} on, after {end['rounds']:.4g} of "
            f"{t['events'][-1]['rounds']:.4g} programmes")
    if all(q["name"] != "programme_repeats" for q in r.get("assumptions", ())) and "fatigue" not in r:
        yield "programme_repeats", OPEN, f"{len(told)} programme(s)"


def _modal_test(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    for t in r.get("modal_test", ()):
        worst = min(range(len(t["modes"])), key=lambda i: t["modes"][i]["in phase"])
        share = t["modes"][worst]["in phase"]
        yield "uncoupled_damping", HOLDS if share > 0.95 else BROKEN, (
            f"{t['name']}: of the measured modes number {worst + 1} is least in phase, {100 * share:.4g} %")


def _breaking(o: Outcome, r: Mapping[str, Any]) -> Iterator[_Row]:
    told = r.get("breaking", ())
    if not told:
        return
    law = next(iter(o.analysis.spec["materials"].values()))["fracture"]
    yield "straight_softening", OPEN, "; ".join(
        f"{t['case']}: {100 * (1.0 - t['left at the peak']):.0f} % of the stiffness is gone at the largest load"
        for t in told)
    yield "one_strength", OPEN, f"strength {law['strength']:.4g}" + (f", {law['source']}" if law["source"] else "")
    yield "cracked_stays_soft", OPEN, "; ".join(
        f"{t['case']}: at the largest load the part has lost {t['energy']['over the crack at the peak']:.3g} times the "
        "energy of its crack" for t in told)


def assumed(o: Outcome, r: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The assumptions of an analysis (module notes): name, sentence, state, what was looked at, what happens
    otherwise. ``r``: its summary up to the findings."""
    rows: list[_Row] = []
    if o.solution is not None:
        spec = o.analysis.spec
        if not o.solution.large:
            rows.append(_displacements(o, r))
        if all(m["law"] is None for m in spec["materials"].values()):
            rows.append(_elastic(o, r))
        rows += [*_loads(o, r), *_part(o, r), *_material(o, r)]
    elif o.analysis.is_elastic:
        rows += [q for q in _part(o, r) if q[0] != "stress_free_start"]
        rows.append(next(iter(_material(o, r))))
    rows += [*_vibration(o, r), *_heat(o, r), *_fatigue(o, r), *_growth(o, r), *_breaking(o, r),
             *_modal_test(o, r), *_motion(o, r)]
    reasons = o.analysis.spec["assumptions"]
    return [{"name": name, "says": ASSUMPTIONS[name].says, "state": ACCEPTED if name in reasons and state != HOLDS
             else state, "looked at": told, "reason": reasons.get(name, ""), "otherwise": ASSUMPTIONS[name].otherwise}
            for name, state, told in rows]


def assumed_line(rows: list[dict[str, Any]]) -> str:
    """One line for the terminal."""
    def names(state: str) -> str:
        return ", ".join(q["name"] for q in rows if q["state"] == state)
    out = [f"{words}: {names(state)}" for state, words in (
        (BROKEN, "DOES NOT HOLD"), (HOLDS, "calculated, holds"), (ACCEPTED, "accepted in the file"),
        (OPEN, "for you to judge")) if names(state)]
    return "taken for granted: " + "; ".join(out)
