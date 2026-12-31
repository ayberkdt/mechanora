"""R3: may a detail go? Answered by its size, and by the estimate of ``workflow.details``, against resolved models.

    python examples/geometry_program/research/details_by_size.py docs/geometry_program/research_r3.json

Eleven details of six parts, four goals each (deflection, two frequencies, a buckling factor): the parts and the resolved
models are those of record GP_G5b. The rule of size leaves out a detail whose largest dimension is below a share of the
diagonal of the part; every share is tried. The estimate leaves it out if the change that it finds is below the limit.
Hypothesis H1: no share makes the rule of size as good as the estimate. Falsified if one does, for half of the limits or
more."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests" / "toporlogy")]
LIMITS = (0.002, 0.005, 0.01, 0.02, 0.05)


def rows() -> list[dict]:
    from _detail_cases import GOALS, answers, details_of, left_out, model_of

    from toporlogy.cad.simplify import simplify
    from toporlogy.workflow.details import worth
    from toporlogy.workflow.meshing import mesh_part
    known, out = json.loads((ROOT / "docs" / "olcumler" / "GP_G5b_resolved.json").read_text(encoding="utf-8")), []
    for name in known:
        case = details_of(name)
        found, ids = left_out(case)
        t = time.time()
        bare = simplify(found, ids)
        s, goals, _ = answers(model_of(mesh_part(bare.part, 1.6 * case.size).mesh, case.along), case.along)
        for w in worth(found, bare, s, goals, case="load"):
            faces = [found.part.faces[f] for f in found.items[w.feature].faces]
            V = np.array([p.point for f in faces for e in f.wires for q, _ in found.part.wires[e].edges for p in
                          (found.part.vertices[v] for v in (found.part.edges[q].start, found.part.edges[q].end) if v is not None)])
            r = max((f.form.radius or 0.0 for f in faces if f.kind == "cylinder"), default=0.0)
            size = max(float(np.linalg.norm(np.ptp(V, axis=0))), 2 * r)
            m = known[name]["models"]
            for g in GOALS:
                value = m["bare"][1][g]
                out.append({"part": name, "detail": found.items[w.feature].kind, "goal": g, "size": size / float(np.linalg.norm(case.part.box[1] - case.part.box[0])),
                            "truth": (m[str(w.feature)][1][g] - value) / value, "estimate": w.changes[g] / value})
        print(name, len(out), "rows", round(time.time() - t), "s", flush=True)
    return out


def judge(r: list[dict]) -> dict:
    size, truth, own = (np.array([abs(v[k]) for v in r]) for k in ("size", "truth", "estimate"))
    table = []
    for limit in LIMITS:
        may = truth <= limit
        by_size = [(int(((size < s) != may).sum()), float(s)) for s in [0.0, *np.unique(size) * (1 + 1e-9)]]
        best = min(by_size)
        table.append({"limit": limit, "may go": int(may.sum()), "of": len(may), "wrong by the best share": best[0], "that share": best[1],
                      "wrong by 5 percent of the diagonal": int(((size < 0.05) != may).sum()), "wrong by the estimate": int(((own <= limit) != may).sum())})

    def rank(v: np.ndarray) -> np.ndarray:
        return np.argsort(np.argsort(v)).astype(float)
    return {"decisions": table, "rank correlation with the truth": {"size": float(np.corrcoef(rank(size), rank(truth))[0, 1]),
                                                                    "estimate": float(np.corrcoef(rank(own), rank(truth))[0, 1])}}


if __name__ == "__main__":
    got = rows()
    result = {"what": __doc__.splitlines()[0], **judge(got), "rows": got}
    Path(sys.argv[1]).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "rows"}, indent=1))
