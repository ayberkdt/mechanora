"""``python -m toporlogy calibrate FILE``: from tests to a material card, with a record of how.

A run writes ``calibration.json`` (digests of the file and of every table, the law, numbers with their error bars, what
the tests cannot say, the misfit of every test, fits without one test, tests that were held out with the verdict on
them), ``card.yaml`` (:mod:`toporlogy.optimization.material_cards`; ``material: {card: card.yaml}`` in an analysis) and
``report.html``. The same file with the same tables gives the same bytes: there is no time and no path of this computer
in them. A card is only written if the tests determine every number that was fitted.

Exit code 0: everything is determined and no held-out test is farther away than ``accept`` allows; 1: something of this
fails; 2: the file has mistakes."""
from __future__ import annotations

import html
import json
import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from toporlogy.configuration.calibration_file import CalibrationFile, read_calibration_file
from toporlogy.configuration.claims import CLAIMS, claim_state, confirmed_run, label
from toporlogy.core.validity import limits_of
from toporlogy.execution.analysis_report import _CSS, _STYLE, _card, _table
from toporlogy.optimization.calibration import Calibration, answer, calibrate, parameter_names
from toporlogy.optimization.material_cards import load_material_card

__all__ = ["CalibrationRun", "card_of", "run_calibration", "write_calibration"]

_PATHS = {"j2": ("physical_j2", {"E": "elasticity.E", "nu": "elasticity.nu", "yield": "yield_stress",
                                 "saturation": "saturation_stress", "rate": "saturation_rate"}),
          "chaboche": ("chaboche", {"E": "elasticity.E", "nu": "elasticity.nu", "yield": "yield_stress"})}
_SEEN, _LOOSE, _BENT = 0.5, 0.3, 0.5
"""A correlation of neighbouring differences from here on is called a pattern; a number whose error bar is a larger part
of it than this is called loose; from this ``bend`` on the covariance is not enough to draw numbers from."""


@dataclass(frozen=True)
class CalibrationRun:
    """What came out: the ``file``, the fit ``result``, the ``summary`` as in calibration.json, the ``card`` or None."""

    file: CalibrationFile
    result: Calibration
    summary: dict[str, Any]
    card: dict[str, Any] | None


def _principal(kind: str, x: np.ndarray) -> np.ndarray:
    """All principal stretches of a test, thickness included, for a material that keeps its volume."""
    other = {"uniaxial": x ** -0.5, "planar": 1.0 / x, "equibiaxial": x ** -2.0}[kind]
    return np.concatenate([x, other])


def _reach(f: CalibrationFile) -> tuple[str, tuple[float, float]]:
    """What the tests of the fit cover: principal stretches of a rubber, strains of a bar."""
    used = [t for t in f.tests if not t.held_out]
    if used[0].kind == "bar":
        x = np.concatenate([t.x for t in used])
        return "strain", (float(min(x.min(), 0.0)), float(max(x.max(), 0.0)))
    x = np.concatenate([_principal(t.kind, t.x) for t in used])
    return "stretch", (float(min(x.min(), 1.0)), float(max(x.max(), 1.0)))


def _summary(f: CalibrationFile, c: Calibration) -> dict[str, Any]:
    q, kinds = f.spec, parameter_names(c.law, f.spec["terms"])
    what, reach = _reach(f)
    unit = {k: f.unit if v == "stress" else "1" for k, v in kinds.items()}
    limit = None if q["accept"] is None else q["accept"]["misfit"]
    held = {}
    for name in c.held_out:
        ok = None if limit is None else bool(c.misfit[name] <= limit)
        held[name] = {"misfit": c.misfit[name], "limit": limit, "verdict": "not judged" if ok is None else
                      "confirmed" if ok else "refuted"}
    notes = [f"{x.what}: {x.detail}" for x in limits_of(c.model) if x.kind != "bounded"]
    said, told = [], []
    weak = [k for k, v in sorted(c.report.weakest_combination().items(), key=lambda i: -abs(i[1])) if abs(v) > 0.1
            and (c.std is None or c.std[k] > abs(c.values[k]))]
    if len(weak) > 1 and not c.determined:
        told = weak
        said.append(f"the tests do not tell {', '.join(weak[:-1])} and {weak[-1]} apart: a combination of them changes "
                    + ("nothing" if c.std is None else "too little")
                    + " in the tests; fix one of them or add another kind of test")
    said += [f"the tests do not see {k}: " + ("it changes nothing in them" if c.std is None else "its error bar is "
             "larger than its value") + "; give it under fixed" for k in c.unseen if k not in told]
    said += [f"{k} ends at the border of what is allowed for it; the error bars are those without that border"
             for k in c.at_border if k not in c.unseen]
    if c.std is not None:
        loose = {k: v / abs(c.values[k]) for k, v in c.std.items()
                 if k not in (*c.unseen, *c.at_border, *told) and v > _LOOSE * abs(c.values[k])}
        said += [f"{k} is known only to {100 * v:.0f} %: other values of it fit the tests nearly as well" for k, v in
                 loose.items()]
    if c.bend is not None and c.bend > _BENT:
        said.append("numbers that fit nearly as well do not lie in an ellipse around these: the correlation holds for "
                    "small changes only, do not draw samples from it")
    if c.spread > 1.5:
        said.append(f"the points lie {c.spread:.1f} times farther from the law than their scatter says: another law, "
                    "or a larger scatter than stated")
    for t in f.tests:
        v = c.pattern[t.name]
        other = v is not None and v > _SEEN and c.weighted[t.name] > 1.5
        fewer = c.counts.get(t.name, len(t.x)) < 0.99 * len(t.x)
        if other or fewer:
            said.append(f"{t.name}: neighbouring differences follow each other (correlation {v:.2f})" + (
                f"; its {len(t.x)} points count as {c.counts[t.name]:.0f} for the error bars" if fewer else "") + (
                "; the law has another shape than this test" if other else ""))
    shapes = {t.kind for t in f.tests if not t.held_out}
    if len(shapes) == 1 and shapes != {"bar"}:
        said.append(f"only tests of the kind {next(iter(shapes))}: what the law says about a rubber that is stretched "
                    "in another way rests on the law and not on a test")
    if c.agree < max(2, c.starts // 2) and c.starts > 1:
        said.append(f"only {c.agree} of {c.starts} starts ended at the best place; there may be a better one")
    return {
        "schema": 1, "name": q["name"], "digest of the file": f.digest, "data": q["data"], "date": q["date"],
        "law": c.law, "terms": q["terms"], "unit of stress": f.unit,
        "tests": {t.name: {**f.files[t.name], "kind": t.kind, "used": "held out" if t.held_out else "fit",
                           "scatter": float(np.max(t.scatter)), "misfit": c.misfit[t.name],
                           "misfit over scatter": c.weighted[t.name], "pattern": c.pattern[t.name],
                           "counts as": None if t.held_out else c.counts[t.name]} for t in f.tests},
        "parameters": {k: {"value": v, "unit": unit[k], "from": "given" if k in c.fixed else "fit",
                           "std": None if c.std is None or k in c.fixed else c.std[k]} for k, v in c.values.items()},
        "correlation": None if c.correlation is None else {"parameters": list(c.names),
                                                           "matrix": c.correlation.tolist()},
        "determined": c.determined, "condition": c.report.condition if math.isfinite(c.report.condition) else None,
        "rank": c.report.rank, "weakest combination": c.report.weakest_combination(), "not seen": list(c.unseen),
        "at border": list(c.at_border), "spread": c.spread, "bend": None if c.bend is None else min(c.bend, 1e6),
        "starts": c.starts, "agree": c.agree, "seed": q["seed"],
        "left out": c.left_out, "held out": held, "covers": {what: list(reach)}, "notes": notes, "remarks": said}


def card_of(f: CalibrationFile, c: Calibration, summary: Mapping[str, Any]) -> dict[str, Any]:
    """The material card of a fit: every number with its class, the correlation, the range of the tests and the tests
    that were held out."""
    model, paths = _PATHS.get(c.law, (c.law, {}))
    params: dict[str, Any] = {}
    data: dict[str, Any] = {}
    invented = f.spec["data"] == "synthetic"
    place = {}
    for k, v in c.values.items():
        plain, _, at = k.partition("[")
        path = paths.get(k, k)
        place[k] = path
        if at:
            params.setdefault(plain, []).append(v)
            path = plain                                                        # a card has one entry for all terms
        elif "." in path:
            params.setdefault(path.split(".")[0], {})[path.split(".")[1]] = v
        else:
            params[path] = v
        bar = {} if at or k in c.fixed or c.std is None else {"std": c.std[k]}
        if invented:
            data[path] = {"class": "synthetic", "reason": "fitted to invented data" if k not in c.fixed else
                          f.given[k]["reason"], **bar}
        elif k in c.fixed:
            data[path] = {"class": "assumed", **f.given[k]}
        else:
            data[path] = {"class": "fitted", "calibration": "tests", **bar}
    used = [t.name for t in f.tests if not t.held_out]
    points = sum(len(t.x) for t in f.tests if not t.held_out)
    date = f.spec["date"] or "NOT RECORDED"
    what, reach = _reach(f)
    covers = {what: [round(reach[0], 6), round(reach[1], 6)]}
    if what == "stretch":                            # specimens with free sides; their volume changes by less than this
        covers["volume"] = [0.98, 1.02]
    else:                                                                  # a card has the sizes of strain and stress
        covers = {what: [0.0, round(max(-reach[0], reach[1]), 6)],
                  "stress": [0.0, float(f"{max(np.abs(t.y).max() for t in f.tests if not t.held_out):.6g}")]}
    out: dict[str, Any] = {
        "schema": 2, "name": f.spec["name"], "date": date, "model": model, "units": {"stress": f.unit},
        "parameters": params, "data": data, "validity": covers,
        "calibration": {"tests": {"data": used, "method": f"weighted least squares over {points} points, {c.starts} "
                                                          "starts (toporlogy calibrate)",
                                  "date": date, "residual": f"{c.spread:.3g} times the stated scatter"}},
        "record": {"loading": ", ".join(sorted({t.kind for t in f.tests if not t.held_out})), "samples": str(len(used)),
                   "uncertainty": "one standard deviation, from the scatter of the points", "extrapolation": "warn"}}
    if f.spec["source"] is not None:
        out["sources"] = {"tests": dict(f.spec["source"])}
    one = [i for i, k in enumerate(c.names) if "[" not in k]
    if c.correlation is not None and len(one) > 1:
        M = 0.5 * (c.correlation + c.correlation.T)[np.ix_(one, one)]
        np.fill_diagonal(M, 1.0)
        out["correlation"] = {"parameters": [place[c.names[i]] for i in one], "matrix": M.tolist()}
    if c.held_out and not invented and f.spec["accept"] is not None:
        out["validation"] = [{"data": [k], "quantity": "misfit of the whole curve, 0 is agreement", "unit": "1",
                              "predicted": c.misfit[k], "measured": 0.0, "band": f.spec["accept"]["misfit"],
                              "date": date, "preregistered": f"the calibration file, sha256 {f.digest[:16]}"}
                             for k in c.held_out]
    load_material_card(out)                                                    # refuses what is no card
    return out


def run_calibration(file: CalibrationFile) -> CalibrationRun:
    """Fit, compare with what was held out, and write down what came out."""
    q = file.spec
    c = calibrate(q["law"], file.tests, file.fixed, q["terms"], file.bounds, q["starts"], q["seed"], q["data"])
    s = _summary(file, c)
    dated = q["date"] is not None
    if c.determined and not dated:
        s["remarks"].append("no card without a date: a card says when its numbers were found")
    return CalibrationRun(file, c, s, card_of(file, c, s) if c.determined and dated else None)


def _chart(f: CalibrationFile, c: Calibration, name: str) -> str:
    """Points of a test and the answer of the law."""
    t = next(t for t in f.tests if t.name == name)
    w, h, x0, x1, y0, y1 = 520, 250, 62, 504, 14, 206
    order = np.argsort(t.x, kind="stable") if t.kind != "bar" else np.arange(len(t.x))
    line_x = t.x if t.kind == "bar" else np.linspace(t.x.min(), t.x.max(), 120)
    line_y = answer(c.model, t.kind, line_x)
    rest = 0.0 if t.kind == "bar" else 1.0
    lo = [min(float(t.x.min()), rest), min(0.0, float(t.y.min()), float(line_y.min()))]
    hi = [float(t.x.max()), max(float(t.y.max()), float(line_y.max()))]
    hi = [b if b > a else a + 1.0 for a, b in zip(lo, hi, strict=True)]

    def X(v: float) -> float:
        return x0 + (x1 - x0) * (v - lo[0]) / (hi[0] - lo[0])

    def Y(v: float) -> float:
        return y1 - (y1 - y0) * (v - lo[1]) / (hi[1] - lo[1])
    out = []
    for v in _ticks(lo[1], hi[1]):
        out.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="var(--line)"/>'
                   f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end">{v:.4g}</text>')
    out += [f'<text x="{X(v):.1f}" y="{y1 + 18}" text-anchor="middle">{v:.4g}</text>' for v in _ticks(lo[0], hi[0])]
    out += [f'<circle cx="{X(t.x[i]):.1f}" cy="{Y(t.y[i]):.1f}" r="3.5" fill="var(--s2)" stroke="var(--card)">'
            f'<title>{t.x[i]:.5g}: {t.y[i]:.5g}</title></circle>' for i in order]
    d = "L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in zip(line_x, line_y, strict=True))
    out.append(f'<path d="M{d}" fill="none" stroke="var(--s1)" stroke-width="2" stroke-linejoin="round"/>')
    of = "strain" if t.kind == "bar" else "length over first length"
    said = "held out" if t.held_out else "used for the fit"
    return (f"<figure class=curve><figcaption>{html.escape(name)}: {t.kind}, {said}; stress in {f.unit}</figcaption>"
            f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="points of the test and the curve of the law">'
            f'{"".join(out)}<text x="{(x0 + x1) / 2}" y="{h - 4}" text-anchor="middle">{of}</text></svg></figure>')


def _ticks(a: float, b: float) -> list[float]:
    step = 10.0 ** math.floor(math.log10((b - a) / 4.0))
    step *= next(m for m in (1.0, 2.0, 2.5, 5.0, 10.0) if (b - a) / (m * step) <= 5.0)
    return [round(k * step, 12) for k in range(math.ceil(a / step - 1e-9), math.floor(b / step + 1e-9) + 1)]


def _page(r: CalibrationRun) -> str:
    s, c, e = r.summary, r.result, html.escape
    bad = not s["determined"] or any(v["verdict"] == "refuted" for v in s["held out"].values())
    tag = f"<span class='tag {'warn' if bad or s['remarks'] else 'good'}'>" + (
        "! needs a look" if bad else "! see the remarks" if s["remarks"] else "✓ determined by the tests") + "</span>"
    rows = [[e(k), f"{p['value']:.6g}", "–" if p["std"] is None else f"{p['std']:.2g}",
             "" if p["unit"] == "1" else e(p["unit"]), p["from"]] for k, p in s["parameters"].items()]
    body = [f"<h1>{e(s['name'])}</h1><p>{tag} <span class=dim>calibration with toporlogy</span></p>"]
    if s["data"] == "synthetic":
        body.append(_card("Invented data", "<p>The numbers of these tests were made up. Nothing here is a property of "
                                           "a material.</p>"))
    if s["remarks"]:
        body.append(_card("Remarks", "<ul>" + "".join(f"<li>{e(t)}</li>" for t in s["remarks"]) + "</ul>"))
    body.append(_card(f"The law: {e(c.law)}",
                      _table(["", "value", "± one standard deviation", "unit", "from"], rows, (1, 2))
                      + "<p class=dim>Error bars rest on the scatter that the file states; points that follow each "
                        "other count as fewer. They say nothing about another batch of the material.</p>"))
    if s["held out"]:
        rows = [[e(k), f"{100 * v['misfit']:.1f} %", "none in the file" if v["limit"] is None else
                 f"{100 * v['limit']:.3g} %", v["verdict"]] for k, v in s["held out"].items()]
        body.append(_card("Tests that were held out", _table(["test", "misfit", "limit written down before", ""],
                                                             rows, (1, 2))))
    key = ('<p class=dim><svg width=12 height=12 aria-hidden=true><circle cx=6 cy=6 r=3.5 fill="var(--s2)"/></svg> '
           'points &ensp; <svg width=26 height=10 aria-hidden=true><path d="M1 5H25" stroke="var(--s1)" stroke-width=2 '
           "/></svg> law</p>")
    body.append(_card("Tests and law", key + '<div style="display:grid;gap:16px;grid-template-columns:repeat(auto-fit,'
                      'minmax(min(380px,100%),1fr))">' + "".join(_chart(r.file, c, t.name) for t in r.file.tests)
                      + "</div>"))
    rows = [[e(k), e(t["kind"]), t["used"], str(t["points"]), f"{100 * t['misfit']:.2f} %",
             f"{t['misfit over scatter']:.2f}", "–" if t["pattern"] is None else f"{t['pattern']:.2f}",
             e(t["sha256"][:12])] for k, t in s["tests"].items()]
    body.append(_card("Every test", _table(["test", "kind", "", "points", "misfit", "misfit over scatter", "pattern",
                                            "sha256"], rows, (3, 4, 5, 6))
                      + "<p class=dim>Misfit: root mean square of the differences over that of the data. Over scatter: "
                        "1 is what the stated scatter gives. Pattern: correlation of neighbouring differences, near 0 "
                        "for scatter, near 1 when the law has another shape.</p>"))
    if s["left out"]:
        rows = [[e(k), ", ".join(f"{e(n)} {x:.4g}" for n, x in v["values"].items()), f"{100 * v['misfit']:.1f} %"]
                for k, v in s["left out"].items()]
        body.append(_card("Without one test", _table(["left out", "numbers without it", "misfit of that test"], rows,
                                                     (2,))))
    if s["notes"]:
        body.append(_card("What is known of this law",
                          "<ul>" + "".join(f"<li>{e(t)}</li>" for t in s["notes"]) + "</ul>"))
    return ("<!doctype html><html lang=en><meta charset=utf-8><meta name=viewport content='width=device-width,"
            f"initial-scale=1'><title>{e(s['name'])} – calibration</title><style>{_CSS}{_STYLE}</style><main>"
            + "".join(body) + "</main></html>\n")


def write_calibration(source: str | Path, out: str | Path | None = None, say: Callable[[str], None] = print
                      ) -> tuple[CalibrationRun, Path, int]:
    """Read the file, fit, write the folder; (run, folder, exit code)."""
    f = read_calibration_file(source)
    r = run_calibration(f)
    folder = Path(out) if out is not None else Path("runs") / (Path(source).stem + "_calibration")
    folder.mkdir(parents=True, exist_ok=True)
    s = r.summary
    (folder / "calibration.json").write_text(json.dumps(s, indent=1, ensure_ascii=False, allow_nan=False) + "\n",
                                             encoding="utf-8")
    (folder / "report.html").write_text(_page(r), encoding="utf-8")
    if r.card is not None:
        (folder / "card.yaml").write_text(yaml.safe_dump(r.card, sort_keys=False, allow_unicode=True), encoding="utf-8")
    else:
        (folder / "card.yaml").unlink(missing_ok=True)                         # of an earlier run: not of these tests
    used = sum(t["used"] == "fit" for t in s["tests"].values())
    say(f"{s['name']}: {s['law']} from {used} test{'s' if used != 1 else ''}, {len(s['held out'])} held out"
        + (" (invented data)" if s["data"] == "synthetic" else ""))
    for k, p in s["parameters"].items():
        say(f"  {k:<14}{p['value']:>12.5g} " + (f"± {p['std']:.2g} " if p["std"] is not None else "") + (
            p["unit"] if p["unit"] != "1" else "") + ("  (given)" if p["from"] == "given" else ""))
    for k, t in s["tests"].items():
        v = s["held out"].get(k)
        say(f"  {k}: misfit {100 * t['misfit']:.2f} %" + ("" if v is None else f", held out: {v['verdict']}" + (
            "" if v["limit"] is None else f" (limit {100 * v['limit']:.3g} %)")))
    for t in s["remarks"]:
        say(f"  remark: {t}")
    state = claim_state(next(c for c in CLAIMS if c.id == "material_calibration"), confirmed_run())
    say(f"evidence: the claim material_calibration is {label(state)} (toporlogy evidence material_calibration)")
    say(f"written to {folder}" + ("" if r.card is not None else "; no card.yaml: see the remarks"))
    ok = s["determined"] and all(v["verdict"] != "refuted" for v in s["held out"].values())
    return r, folder, 0 if ok else 1
