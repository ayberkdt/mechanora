"""The measurement of GP_G12c MK4 and MK5 (about 25 minutes): ``python tests/toporlogy/_robust_part.py`` writes
``docs/olcumler/GP_G12c_saglam.json``."""
from __future__ import annotations

import json
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np

from _part_problems import PROBLEMS
from toporlogy.cad.makeable import Milling, shop_findings, to_standard_sizes
from toporlogy.core.limits_and_fits import DRILLS, SHEETS
from toporlogy.workflow.part_study import PartStudy
from toporlogy.workflow.tolerances import Tolerance, first_order, through_tolerances

STORE = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G12c_saglam.json"
ZONES = [Tolerance("thickness", -0.3, 0.3), Tolerance("hole", 0.0, 0.3), Tolerance("at", -0.8, 0.8), Tolerance("width", -0.4, 0.4)]
BETA, DRAWS = 3.0, 48
WIDTHS = tuple(float(v) for v in range(20, 81, 2))


def study(margins: dict[str, float] | None = None) -> PartStudy:
    q = PROBLEMS["A"]
    return PartStudy(q.design, q.duty, q.size, q.limits, margins=margins, way="gcmma")          # as the numbers of the record were made


def main() -> dict[str, Any]:
    t = time.time()
    out: dict[str, Any] = {}
    plain = study()
    a = plain.run(rounds=10, inner=8)
    print("nominal", a.values, a.checked.mass, a.checked.used, round(time.time() - t), "s", flush=True)
    seen = plain.judge(a.part)
    made = plain.design.make(a.values)
    _, slopes = plain.slopes(made, seen)
    f = first_order(seen.used["stress"], slopes["stress"], ZONES)
    margin = BETA * f.spread + max(f.mean - seen.used["stress"], 0.0)
    print("slopes", slopes, "spread", f, "margin", margin, flush=True)
    robust = study({"stress": margin})
    b = robust.run(a.values, rounds=10, inner=8)
    print("with a margin", b.values, b.checked.mass, b.checked.used, round(time.time() - t), "s", flush=True)
    judge = study()
    for name, r in (("nominal", a), ("robust", b)):
        s = through_tolerances(plain.design, r.values, ZONES, lambda m: judge.judge(m.part()).used["stress"], DRAWS, "mc", 2026)
        out[name] = {"values": r.values, "mass": r.checked.mass, "used": judge.judge(r.part).used["stress"], "responses": s.responses.tolist(),
                     "refused": {str(k): v for k, v in s.refused.items()}, "draws": s.values.tolist()}
        print(name, "broken", float((s.responses > 1.0).mean()), "largest", s.responses.max(), round(time.time() - t), "s", flush=True)
    out["margin"], out["first order"] = margin, {"spread": f.spread, "shares": f.shares, "mean": f.mean}
    tried = []
    for d in to_standard_sizes(plain.design, a.values, {"thickness": SHEETS, "hole": DRILLS, "width": WIDTHS}):
        m = plain.design.make(d)
        if not m.ok:
            tried.append({"values": d, "why": list(m.why)})
            continue
        v = judge.judge(m.part())
        tried.append({"values": d, "mass": v.mass, "used": v.used["stress"], "findings": [
            f"{w.level} {w.code}" for w in shop_findings(m.part(), Milling(least_radius=5.0, least_wall=2.0))]})
        print("standard", d, v.mass, v.used, tried[-1]["findings"], flush=True)
    out["standard"], out["seconds"] = tried, round(time.time() - t)
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    np.random.seed(0)
    STORE.write_text(json.dumps(main(), indent=1, sort_keys=True) + "\n")
