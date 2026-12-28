"""How much an analysed part of a brittle material carries until it breaks, and what is left of it on the way.

``material: {E: 30 GPa, nu: 0.2, fracture: {strength: 3 MPa, energy: 0.1 N/mm}}`` and ``breaking: [{case: pull}]``: the
loads of the case grow until the part is broken (:mod:`toporlogy.fem.mesh.breaking`). It is broken several times, with
a crack that is half as wide in the mesh each time and cells that are small where it went before; the last two answers
are compared. The ``uncertainty`` that a limit has to stand is their difference and a share of h/(π ℓ): a crack in
cells of the size h takes about h/(π ℓ) more energy than it should, and no load grows faster than the root of that
energy. The share is 0.5 with linear displacements, 0.3 with quadratic ones; a long crack in a plate gave 0.5 and 0.29
(``docs/foundations/prereg/FD_F07_breaking.md``).
``carries``: the largest factor of the loads; for supports that are moved by a given way the largest force, over the one
that would move the whole part so far.

The cracks of the file are cracks from the beginning (:mod:`toporlogy.fem.mesh.breaking`). Quadratic cells (T6, T10)
need the smallest number of unknowns.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import Analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED
from toporlogy.fem.mesh.breaking import Breaking, BrokenPart, until_it_breaks
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.model import ModelError

__all__ = ["break_part", "breaking_findings", "breaking_limit", "describe_breaking"]

_WIDTH, _FINE, _ENERGY = 0.10, 0.6, 0.2    # a warning beyond: uncertainty, cells over the width, energy lost elsewhere
_SAID = {"broken": "until it was broken", "steps": "for the steps that were allowed", "stuck": "as far as it went"}


def break_part(a: Analysis, q: Mapping[str, Any], say: Callable[[str], None] = lambda s: None
               ) -> tuple[dict[str, Any], BrokenPart]:
    """An entry of the section ``breaking`` (module notes), told, and the path itself."""
    m = next(iter(a.spec["materials"].values()))
    law, case = m["fracture"], q["case"]
    mesh, cracks = a.mesher(), list(a.spec["cracks"])
    X = mesh.points[mesh.used_nodes()]
    long, size = m["E"] * law["energy"] / law["strength"] ** 2, float(np.ptp(X, axis=0).max())
    width = float(q["width"] or min(long / 20.0, size / 50.0))
    how = {"until": q["until"], "case": case}
    try:
        if a.can_refine:
            r = until_it_breaks(a.mesher, a.setup, law["strength"], law["energy"], width,
                                first=min(q["first"] or 4.0 * width, max(long / 5.0, width)),
                                max_cells=a.spec["solve"]["max_cells"], say=say, cracks=cracks, **how)
        else:
            r = Breaking(a.setup(mesh), law["strength"], law["energy"], width, cracks).run(**how)
            r.rounds = [(mesh.n_cells, width, float(r.load.max()))]
    except ModelError as e:
        raise ConfigError(str(e), "breaking") from e
    k = r.peak
    carries = float(r.load[k])
    more = (0.3 if r.model.mesh.ref.degree > 1 else 0.5) * r.cells_over_width / math.pi
    apart = abs(r.rounds[-2][2] / carries - 1.0) + more if len(r.rounds) > 1 else None
    told = {"case": case, "carries": carries, "uncertainty": apart, "width": r.width, "length of the material": long,
            "first crack": None if cracks else float(r.load[0]), "began": None if r.began is None else r.began.tolist(),
            "left at the peak": float(r.left[k]), "ended": r.ended, "why": r.why,
            "notes": list(r.notes), "cells": r.model.mesh.n_cells, "cells over the width": r.cells_over_width,
            "rounds": [{"cells": c, "width": w, "carries": v} for c, w, v in r.rounds], "loaded": r.loaded,
            "energy": {"crack": float(r.crack[-1]), "dissipated": float(r.dissipated[-1]),
                       "over the crack at the peak": float(r.dissipated[k] / r.crack[k]) if k else 1.0,
                       "work to the peak": float(r.dissipated[k] + r.stored[k])},
            "path": {n: getattr(r, n).tolist() for n in ("load", "moved", "left", "crack", "stored", "dissipated")}}
    return told, r


def breaking_limit(t: Mapping[str, Any], q: Mapping[str, Any]) -> dict[str, Any]:
    """The verdict of a limit ``{breaking: case, lower: factor, safety: …}``."""
    need, e, v, why = q["lower"] * q["safety"], t["uncertainty"], t["carries"], ""
    if e is None:
        verdict, why = UNVERIFIED, "broken once only, on a mesh that cannot be refined: nobody knows how good it is"
    else:
        verdict = PASS if v * (1.0 - e) >= need else FAIL if v * (1.0 + e) < need else UNVERIFIED
        why = "" if verdict != UNVERIFIED else f"the width of the crack and its cells leave {100 * e:.1f} % open"
    if t["ended"] != "broken" and verdict == FAIL:
        verdict, why = UNVERIFIED, "the part was not followed until it broke"
    return {"what": f"what the part carries under {t['case']}", "value": v, "limit": q["lower"], "safety": q["safety"],
            "uncertainty": e or 0.0, "reserve": v / need, "verdict": verdict, "case": t["case"], "at": None,
            "why": why}


def breaking_findings(t: Mapping[str, Any]) -> list[Finding]:
    """What weakens the answer."""
    out, name = [], f"breaking under {t['case']}"
    if t["ended"] != "broken":
        out.append(Finding("warning", "not_broken", f"{name} was followed {_SAID[t['ended']]} only: {t['why']}"))
    if t["uncertainty"] is not None and t["uncertainty"] > _WIDTH:
        out.append(Finding("warning", "width_of_the_crack", f"{name}: the width of the crack in the mesh leaves "
                           f"{100 * t['uncertainty']:.0f} % of the largest load open; a smaller width gives a better "
                           "answer"))
    if t["cells over the width"] > _FINE:
        out.append(Finding("warning", "cells_in_the_crack", f"{name}: cells in the crack are "
                           f"{t['cells over the width']:.2g} times as large as it is wide; a third is needed"))
    odd = max((t["energy"]["over the crack at the peak"], t["energy"]["dissipated"] / t["energy"]["crack"]
               if t["energy"]["crack"] > 0.0 else 1.0), key=lambda v: abs(math.log(max(v, 1e-9))))
    if abs(odd - 1.0) > _ENERGY:
        at = ", ".join(f"{v:.4g}" for v in t["began"] or [])
        out.append(Finding("warning", "energy_of_the_crack", f"{name}: the part lost {odd:.3g} times the energy that "
                           f"its crack takes. The crack began at ({at}); under pressure or shear, as at a support in "
                           "one point or at its edge, material gets soft without a crack, and the answer means little"))
    out += [Finding("warning", "not_broken", f"{name}: {n}") for n in t["notes"]]
    return out


def describe_breaking(t: Mapping[str, Any]) -> list[str]:
    """The answer as text for the terminal."""
    what = "times its load" if t["loaded"] else "times the force that would move the whole part so far"
    e = t["uncertainty"]
    sure = "" if e is None or not math.isfinite(e) else f" (+-{100 * e:.1f} %)"
    first = "" if t["first crack"] is None else f"the first crack comes at {t['first crack']:.4g}, "
    return [f"breaking under {t['case']}: the part carries {t['carries']:.4g}{sure} {what}; {first}"
            f"{100 * t['left at the peak']:.0f} % of the stiffness is left at the largest load"]
