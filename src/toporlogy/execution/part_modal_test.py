"""A vibration test beside the calculation: which mode is which, how far apart they are, and which numbers of the file
would have to be others.

The section ``modal_test`` (:mod:`toporlogy.configuration.modal_test_section`) brings records or responses. Its modes
come from :func:`toporlogy.solvers.modal_test.fit_modes`, by nothing but the test. Then:

**Partners.** Every measured mode gets the calculated one whose shape at the sensors is most like its own
(:func:`~toporlogy.solvers.modal_test.paired`). A shape is known at the sensors only: with few of them, or with sensors
near nodes of the shapes, different modes look alike there. ``apart`` is the largest MAC of two calculated modes at the
sensors; near 1 the test cannot tell them from each other, whatever the MAC of a pair says.

**Update.** The numbers named in ``update`` move until the logarithms of the frequencies agree, each frequency with its
scatter in the test and the ``trust`` in the calculation, each number held to the value of the file by the share by
which it is not known (:func:`toporlogy.optimization.identification.identify`). If the frequencies stay farther apart
than their errors, the error bars grow by that factor. ``seen`` compares the error bar afterwards with that share: near
1 the test said nothing about the number, and it stands where it stood. Frequencies of a free part of one material know
E/ρ and not E and ρ: then both bars stay wide, and the frequencies agree all the same. The analysis itself is not
changed; what is told is what the numbers would have to be.

**What was held back.** The responses of the sensors in ``hold_out`` take no part in the modes, the partners and the
update. They are compared with the sum of the calculated shapes, turned at the measured frequencies and dampings: shapes
and masses of the calculation at a place that nobody has looked at yet. ``far`` is the share of the measured response
that this does not explain, ``frac`` how much the two look alike whatever their size.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Mapping
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import Analysis, read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.scatter_section import _at, _number, put
from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.locate import interpolate, locate
from toporlogy.fem.mesh.model import ElasticModel
from toporlogy.fem.mesh.mortar import nearest_on_facets
from toporlogy.optimization.identification import GaussianPrior, Observations, identify
from toporlogy.solvers.eigen import mac
from toporlogy.solvers.modal_test import (
    ModalTest,
    Responses,
    find_taps,
    fit_modes,
    frequency_responses,
    paired,
    through_the_window,
)

__all__ = ["compare_with_test", "describe_modal_test", "modal_test_findings", "modal_test_limit"]

_ALIKE, _LOW, _DIED = 0.8, 0.7, 1e-2


def _responses(q: Mapping[str, Any], path: str) -> tuple[Responses, int, float]:
    """Responses of the test, the number of blows and the share of the motion that is left at the end of a segment."""
    if q["frequency"] is not None:
        d = q["responses"]
        nothing = np.full(d["H"].shape, np.nan)
        return Responses(d["f"], d["H"], nothing, np.full(d["H"].shape[:2], np.nan)), 0, 0.0
    d, how = q["samples"], q["taps"] or q["noise"]
    n = int(round(how["length"] * d["rate"]))
    if not 16 <= n <= len(d["forces"]):
        raise ConfigError(f"{n} samples in a segment; the records have {len(d['forces'])}, and 16 are needed", path)
    if q["taps"] is None:
        r = frequency_responses(d["rate"], d["forces"], d["sensors"], n, how["window"], how["overlap"],
                                estimator=how["estimator"])
        return r, 0, 0.0
    starts = find_taps(d["forces"], n, how["level"])
    if len(starts) < d["forces"].shape[1]:
        raise ConfigError(f"{len(starts)} blow(s) with a whole segment behind them", path)
    r = frequency_responses(d["rate"], d["forces"], d["sensors"], n, starts=starts, decay=how["decay"])
    left = 0.0
    for s in starts:                                                    # the motion of the last twentieth over the most
        y = np.abs(d["sensors"][s:s + n])
        fall = 1.0 if how["decay"] is None else math.exp(-0.95 * n / (d["rate"] * how["decay"]))
        left = max(left, float((y[-max(n // 20, 1):].max(axis=0) / np.maximum(y.max(axis=0), 1e-300)).max()) * fall)
    return r, len(starts), left


def _seen(model: ElasticModel, shapes: np.ndarray, points: Mapping[str, Any]) -> tuple[np.ndarray, list[float]]:
    """(points, modes) motions of the shapes (nodes, dim, modes) along the directions of the points, and how far the
    points lie from the part; beside it, the nearest place of its surface counts."""
    mesh = model.mesh
    at, ways = (np.array([p[k] for p in points.values()], float) for k in ("at", "along"))
    u = interpolate(mesh, shapes, locate(mesh, at, 1e-6))
    away = np.zeros(len(at))
    out = np.flatnonzero(np.isnan(u).any(axis=(1, 2))) if shapes.shape[2] else np.zeros(0, int)
    if len(out):
        faces = mesh.facet_nodes(mesh.boundary_facets())
        which, N, away[out], _ = nearest_on_facets(str(mesh.ref.facet_element), mesh.points[faces], at[out])
        u[out] = np.einsum("pn,pnkm->pkm", N, shapes[faces[which]])
    return np.asarray(np.einsum("pk,pkm->pm", ways, u)), away.tolist()


def compare_with_test(a: Analysis, name: str, model: ElasticModel, frequencies: np.ndarray, shapes: np.ndarray,
                      say: Callable[[str], None] = lambda s: None) -> dict[str, Any]:
    """An entry of the section ``modal_test`` (module notes), told."""
    q = a.spec["modal_test"][name]
    path = f"modal_test.{name}"
    r, blows, left = _responses(q, path)
    held = [s in q["hold_out"] for s in q["sensors"]]
    use = np.flatnonzero(~np.array(held))
    part = Responses(r.f, r.H[:, use], r.variance[:, use], r.coherence[:, use], r.n, r.together, r.added, r.window,
                     r.time)
    lo, hi = q["band"]
    try:
        t = fit_modes(part, (lo, hi), q["order"], q["most"])
    except ValueError as e:
        raise ConfigError(str(e), path) from e
    say(f"{name}: {len(t)} modes between {lo:.4g} and {hi:.4g}")
    moving = frequencies > 1e-3 * max(float(frequencies.max(initial=0.0)), 1e-300)
    f, U = frequencies[moving], shapes[:, :, moving]
    number = np.flatnonzero(moving) + 1
    (every, gap), (at_forces, gap2) = (_seen(model, U, q[k]) for k in ("sensors", "forces"))
    at_sensors = every[use]
    # a hammer that goes round and one sensor that stays tell the shape at the places of the hammer
    turned = len(q["forces"]) > len(use)
    seen = at_forces if turned else at_sensors
    own = _turned(t).shapes if turned else t.shapes
    pairs = paired(f, seen, t.frequency, own.real) if len(f) else []
    alike = mac(seen, seen) - np.eye(len(f)) if len(f) and np.all(np.abs(seen).max(axis=0) > 0.0) else np.zeros((1, 1))
    strong = np.abs(at_sensors).max(axis=0) * np.abs(at_forces).max(axis=0)
    rows = []
    near = {i: (j, c) for i, j, c in pairs}
    for i in range(len(t)):
        j, c = near.get(i, (-1, math.nan))
        rows.append({"measured": float(t.frequency[i]), "error": float(t.frequency_error[i]),
                     "damping": float(t.damping[i]), "damping error": float(t.damping_error[i]),
                     "lines": float(t.lines[i]), "in phase": float(t.collinear[i]), "single": float(t.single[i]),
                     "mode": int(number[j]) if j >= 0 else None, "calculated": float(f[j]) if j >= 0 else None,
                     "mac": float(c)})
    told: dict[str, Any] = {
        "name": name, "kind": q["kind"], "source": q["source"], "data": q["data"], "band": [lo, hi], "modes": rows,
        "segments": float(r.n), "blows": blows, "spacing": r.spacing, "left at the end": left, "misfit": t.misfit,
        "coherence": float(np.nanmedian(part.coherence[(r.f >= lo) & (r.f <= hi)])) if np.isfinite(
            part.coherence).any() else None,
        "highest calculated": float(f.max(initial=0.0)), "apart": float(alike.max(initial=0.0)),
        "away": {k: float(v) for k, v in [*zip(q["sensors"], gap, strict=True), *zip(q["forces"], gap2, strict=True)]},
        "hold_out": _held_back(q, r, t, held, every, at_forces, pairs), "update": None, "not measured": [
            {"mode": int(number[j]), "calculated": float(f[j]), "strength": float(strong[j] / strong.max())}
            for j in range(len(f)) if lo <= f[j] <= hi and j not in {b for _, b, _ in pairs}],
        "curves": _curves(q, r, t, use, lo, hi)}
    if q["update"]:
        told["update"] = _updated(a, name, q, t, own.real, rows, turned, say)
    return told


def _turned(t: ModalTest) -> ModalTest:
    """The same modes with forces and motions changed, which is the same structure (reciprocity)."""
    from dataclasses import replace
    return replace(t, residues=np.swapaxes(t.residues, 1, 2))


def _curves(q: Mapping[str, Any], r: Responses, t: ModalTest, use: np.ndarray, lo: float, hi: float) -> dict[str, Any]:
    """Size of the responses, the root of the mean square over all of them: measured, and of the modes."""
    here = np.flatnonzero((r.f >= lo) & (r.f <= hi))
    here = here[::max(1, len(here) // 600)]
    H = r.H[here][:, use]
    return {"f": r.f[here].tolist(), "measured": np.sqrt((np.abs(H) ** 2).mean(axis=(1, 2))).tolist(),
            "modes": np.sqrt((np.abs(t.seen(r.f[here], r.added, r.window, r.time)) ** 2).mean(axis=(1, 2))).tolist()}


def _held_back(q: Mapping[str, Any], r: Responses, t: ModalTest, held: list[bool], every: np.ndarray,
               at_forces: np.ndarray, pairs: list[tuple[int, int, float]]) -> list[dict[str, Any]]:
    """What the calculated shapes with the measured poles say about the sensors that were held back. The rest from
    modes outside of the band is fitted, two real numbers for each response."""
    out = []
    here = (r.f >= t.band[0]) & (r.f <= t.band[1])
    s, p = 2j * math.pi * r.f[here] + r.added, t.poles[[i for i, _, _ in pairs]]
    for k in np.flatnonzero(held):
        H = r.H[here][:, k]
        A = np.array([every[k, j] * at_forces[:, j] / (2j * t.poles[i].imag) for i, j, _ in pairs])[:, None]
        sum_ = through_the_window(s, p, A, t.order, r.window, r.time)[:, 0]
        for m in range(H.shape[1]):
            B = np.stack([s ** (t.order - 2), s ** t.order], axis=1)
            size = np.abs(B).max(axis=0)
            rest = H[:, m] - sum_[:, m]
            c = np.linalg.lstsq(np.concatenate([(B / size).real, (B / size).imag]), np.concatenate([
                rest.real, rest.imag]), rcond=None)[0]
            sum_[:, m] += (B / size) @ c
        far = float(np.linalg.norm(H - sum_) / np.linalg.norm(H))
        frac = float(abs(np.vdot(sum_, H)) ** 2 / max(np.vdot(sum_, sum_).real * np.vdot(H, H).real, 1e-300))
        out.append({"sensor": list(q["sensors"])[k], "far": far, "frac": frac})
    return out


def _updated(a: Analysis, name: str, q: Mapping[str, Any], t: ModalTest, own: np.ndarray, rows: list[dict[str, Any]],
             turned: bool, say: Callable[[str], None]) -> dict[str, Any]:
    """What the numbers named in ``update`` would have to be."""
    places = list(q["update"])
    path = f"modal_test.{name}.update"
    good = [i for i, v in enumerate(rows) if v["mode"] is not None and v["mac"] >= _LOW]
    if not good:
        raise ConfigError(f"no measured mode has a calculated one with a MAC of {_LOW:g} or more", path)
    start = np.array([_number(_at(a.raw, p))[0] for p in places])
    runs = 0

    def calculated(theta: np.ndarray) -> tuple[np.ndarray, list[float]]:
        nonlocal runs
        raw = {k: copy.deepcopy(v) for k, v in a.raw.items() if k not in ("modal_test", "limits", "results",
                                                                          "response", "scatter", "output")}
        for place, x, v in zip(places, start, theta, strict=True):
            put(raw, place, float(x * v))
        b = read_analysis(raw, a.folder)
        model = b.setup(b.mesher())
        f, U = model.modes(a.spec["modes"], method=a.spec["solve"]["method"])
        keep = f > 1e-3 * max(float(f.max(initial=0.0)), 1e-300)
        points = q["forces"] if turned else {k: v for k, v in q["sensors"].items() if k not in q["hold_out"]}
        got = {i: (j, c) for i, j, c in paired(f[keep], _seen(model, U[:, :, keep], points)[0], t.frequency, own)}
        runs += 1
        return np.log([f[keep][got[i][0]] for i in good]), [got[i][1] for i in good]

    def model(theta: np.ndarray) -> np.ndarray:
        try:
            return calculated(theta)[0]
        except (ConfigError, ValueError, KeyError) as e:
            with_ = ", ".join(f"{p} = {x * v:.4g}" for p, x, v in zip(places, start, theta, strict=True))
            raise ConfigError(f"with {with_} the modes were not found: {e}", path) from e

    def slopes(theta: np.ndarray) -> np.ndarray:
        h = 1e-3
        return np.column_stack([(model(theta * (1.0 + h * e)) - model(theta * (1.0 - h * e))) / (2.0 * h * float(
            theta @ e)) for e in np.eye(len(theta))])

    share = np.array([q["update"][p] for p in places])
    scatter = np.hypot([rows[i]["error"] / rows[i]["measured"] for i in good], q["trust"])
    r = identify(model, Observations(np.log([rows[i]["measured"] for i in good]), scatter, q["kind"]),
                 np.ones(len(places)), (np.full(len(places), 0.02), np.full(len(places), 50.0)), places, slopes,
                 prior=GaussianPrior(np.ones(len(places)), share), tolerance=1e-8, most=40)
    ln, macs = calculated(r.theta)
    std = np.full(len(places), np.nan) if r.std is None else r.std * max(1.0, float(r.weighted_rms))
    say(f"{name}: the numbers of the file were sought with {runs} calculations")
    return {"numbers": [{"place": p, "of the file": float(x), "sought": float(x * v), "error": float(x * e),
                         "seen": float(e / s)}
                        for p, x, v, e, s in zip(places, start, r.theta, std, share, strict=True)],
            "modes": [{"measured": rows[i]["measured"], "before": rows[i]["calculated"], "after": float(math.exp(v)),
                       "mac": float(c)} for i, v, c in zip(good, ln, macs, strict=True)],
            "misfit": float(r.weighted_rms), "calculations": runs}


def modal_test_limit(t: Mapping[str, Any], q: Mapping[str, Any]) -> dict[str, Any]:
    """The verdict of ``{modal_test: name, within: share, mac: 0.9, first: n}``: every measured mode (the first n) has a
    calculated one whose frequency lies within that share, error bar included, and whose shape is alike."""
    rows = t["modes"] if q["first"] is None else t["modes"][:q["first"]]
    off = [math.inf if v["calculated"] is None else abs(v["calculated"] / v["measured"] - 1.0) for v in rows]
    bar = [2.0 * v["error"] / v["measured"] for v in rows]
    macs = [0.0 if v["mode"] is None else v["mac"] for v in rows]
    bad = [i for i in range(len(rows)) if off[i] - bar[i] > q["within"] or macs[i] < q["mac"]]
    open_ = [i for i in range(len(rows)) if i not in bad and off[i] + bar[i] > q["within"]]
    k = max(range(len(rows)), key=lambda i: (i in bad, i in open_, off[i]))
    verdict, why = (FAIL, "") if bad else (UNVERIFIED, "the error bar of a measured frequency reaches over the limit") \
        if open_ else (PASS, "")
    if bad and rows[k]["measured"] > 0.9 * t["highest calculated"]:
        verdict, why = UNVERIFIED, "too few modes were calculated for this band; raise modes"
    elif bad and macs[k] < q["mac"]:
        why = f"mode {k + 1} of the test has a MAC of {macs[k]:.2f}, {q['mac']:g} is asked"
    value = off[k] if math.isfinite(off[k]) else None
    return {"what": f"frequencies against the test {t['name']}", "value": value, "limit": q["within"], "safety": 1.0,
            "uncertainty": bar[k], "reserve": q["within"] / max(off[k], 1e-12) if value is not None else None,
            "verdict": verdict, "case": t["name"], "at": None, "why": why}


def modal_test_findings(t: Mapping[str, Any]) -> list[Finding]:
    """What weakens a comparison with a test."""
    out, name = [], f"modal test {t['name']}"

    def warn(code: str, text: str) -> None:
        out.append(Finding("warning", code, f"{name}: {text}"))
    far = {k: v for k, v in t["away"].items() if v > 0.02 * max(t["size"], 1e-300)}
    if far:
        k = max(far, key=lambda x: far[x])
        warn("sensor_away", f"{len(far)} sensor(s) or force(s) lie away from the part, {k} by {far[k]:.3g}; the "
             "nearest place of its surface counts")
    if t["left at the end"] > _DIED:
        warn("still_moving", f"{100 * t['left at the end']:.2g} % of the motion is left at the end of a segment; a "
             "longer one or taps.decay takes this error away")
    thin = [i + 1 for i, v in enumerate(t["modes"]) if v["lines"] < 1.0]
    if thin:
        warn("lines_too_far_apart", f"mode(s) {', '.join(map(str, thin))} of the test are narrower than the distance "
             f"of the lines, {t['spacing']:.3g}; longer segments tell their damping")
    if math.isfinite(t["misfit"]) and t["misfit"] > 3.0:
        warn("misfit", f"the responses lie {math.sqrt(t['misfit']):.2g} times farther from a sum of modes than their "
             "scatter; a part that is not linear, or motion from elsewhere")
    if t["coherence"] is not None and t["coherence"] < 0.8:
        warn("coherence", f"half of the coherence in the band is below {t['coherence']:.2f}")
    if t["apart"] > _ALIKE:
        warn("modes_look_alike", f"two calculated modes look alike at the sensors (MAC {t['apart']:.2f}); more "
             "sensors, or others, tell them apart")
    lone = [i + 1 for i, v in enumerate(t["modes"]) if v["mode"] is None or v["mac"] < _LOW]
    if lone:
        warn("no_partner", f"mode(s) {', '.join(map(str, lone))} of the test have no calculated mode of their shape")
    strong = [v["mode"] for v in t["not measured"] if v["strength"] > 0.05]
    if strong:
        warn("not_measured", f"calculated mode(s) {', '.join(map(str, strong))} in the band were not found in the "
             "test, although the force and the sensors would see them")
    if t["update"]:
        blind = [v["place"] for v in t["update"]["numbers"] if not v["seen"] < 0.7]
        if blind:
            warn("not_seen", f"the test says little about {', '.join(blind)}: the error bar stays that of the file")
        if t["update"]["misfit"] > 2.0:
            warn("update_misfit", f"with the best numbers the frequencies are still {t['update']['misfit']:.2g} times "
                 "farther apart than their errors; something else is different")
    if t["kind"] == "synthetic":
        out.append(Finding("note", "synthetic", f"{name}: the data were made by a program and say nothing about a "
                           "part"))
    return out


def describe_modal_test(t: Mapping[str, Any]) -> list[str]:
    """The comparison as text for the terminal."""
    out = [f"modal test {t['name']}: {len(t['modes'])} modes between {t['band'][0]:.4g} and {t['band'][1]:.4g}",
           f"  {'measured':>22}  {'damping':>18}  {'calculated':>11}  {'off':>7}  {'MAC':>5}"]
    for v in t["modes"]:
        mine = "" if v["calculated"] is None else f"{v['calculated']:>11.5g}  " + \
            f"{100 * (v['calculated'] / v['measured'] - 1):>+6.2f}%  {v['mac']:>5.2f}"
        out.append(f"  {v['measured']:>11.6g} +-{v['error']:>8.2g}  {100 * v['damping']:>8.3f} "
                   f"+-{100 * v['damping error']:<5.2g}%  {mine}")
    weak = [f"{v['mode']} ({v['calculated']:.5g})" for v in t["not measured"]]
    if weak:
        out.append(f"  not in the test: calculated mode(s) {', '.join(weak)}")
    for v in t["hold_out"]:
        out.append(f"  sensor {v['sensor']}, held back: {100 * v['far']:.2g} % of its response is not explained")
    if t["update"]:
        out += [f"  {v['place']}: {v['sought']:.5g} +- {v['error']:.2g} instead of {v['of the file']:.5g}"
                for v in t["update"]["numbers"]]
        off = max(abs(v["after"] / v["measured"] - 1.0) for v in t["update"]["modes"])
        out.append(f"  with these numbers the frequencies are at most {100 * off:.2g} % apart")
    return out
