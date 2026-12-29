"""R5: what closing a hole does, by the derivative with respect to its radius and by an estimate of the finite change.

    python examples/geometry_program/research/hole_that_closes.py docs/geometry_program/research_r5.json

A plate of 60 x 30 x 6 mm held at one end, with a bore of the radius r, under a pull and under a force across. A drawing
whose bore has no radius left is another topology: no derivative goes there. An optimizer could extrapolate, J(r) - r J'(r).
The change of the compliance grows with the area of a small hole, so the extrapolation should give twice the change.
Hypothesis H1: for r of 2 to 6 mm the extrapolated change is off by more than 25 percent, and the estimate of
``workflow.details``, made on the plate without the hole, by less than 10 percent. Falsified if either is not so for more
than one of the ten pairs."""
from __future__ import annotations

import json
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests" / "toporlogy")]
RADII = (2.0, 3.0, 4.0, 5.0, 6.0)
CASES = {"pull": (1000.0, 0.0, 0.0), "across": (0.0, 0.0, -100.0)}


def main() -> dict:
    from _cad_templates import P, box, cut, flat, named, rod, round_

    from toporlogy.cad.features import find_features
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.parameters import TemplateDesign
    from toporlogy.cad.simplify import simplify
    from toporlogy.fem.mesh.goals import mean_displacement
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    from toporlogy.optimization.responses import Compliance
    from toporlogy.optimization.shape import ShapeModel, shape_study
    from toporlogy.optimizers.gcmma import GCMMA
    from toporlogy.workflow.cad_motion import motions
    from toporlogy.workflow.details import worth
    from toporlogy.workflow.meshing import mesh_part
    steel = Elastic(E=210e3, nu=0.3, rho=7.85e-9)

    def plate(radius: float) -> object:
        K = occ()
        s = box(K, (0, 0, 0), (60.0, 30.0, 6.0))
        if radius > 0:
            s = cut(K, s, rod(K, (25.0, 15.0, -1), (0, 0, 1), radius, 8.0))
        return named(cad_part(s, "plate"), {"root": flat(0, 0.0), "end": flat(0, 60.0), **({"bore": round_(2, (25.0, 15.0), radius)} if radius > 0 else {})})
    design = TemplateDesign(plate, [P("radius", 4.0, "mm", 0.5, 12.0)])

    def model(part: object, size: float, arc: float) -> tuple:
        pm = mesh_part(part, size, arc=arc)                                                                   # type: ignore[arg-type]
        m = ElasticModel(pm.mesh, steel)
        m.fix("root")
        for c, F in CASES.items():
            m.force("end", F, case=c)
        return pm, m, m.solve()

    def values(s: object) -> dict[str, float]:
        return {c: float(s.F[:, i] @ s.U[:, i]) for i, c in enumerate(CASES)}                                 # type: ignore[attr-defined]
    t = time.time()
    none = values(model(plate(0.0), 2.0, 10.0)[2])
    out = []
    for r in RADII:
        made = design.make({"radius": r})
        pm, m, s = model(made.part(), 2.0, 10.0)
        truth = {c: v - none[c] for c, v in values(s).items()}
        ways = motions(design, made, pm, ["radius"])
        fixed = (3 * m.nodes(pm.mesh.facet_sets["root"])[:, None] + np.arange(3)).ravel()
        F = m.loads()[1]
        slope = {}
        for i, c in enumerate(CASES):
            study = shape_study(ShapeModel(pm.mesh, steel.matrix(3, "stress"), fixed, ways.fields, -0.1, 0.1, least_quality=0.01), F[:, i:i + 1], Compliance(), [], GCMMA())
            slope[c] = float(study.evaluate(np.array([0.5])).df0[0]) / 0.2
        found = find_features(made.part())
        hole = next(i for i, f in enumerate(found.items) if f.kind == "through hole")
        bare = simplify(found, [hole])
        _, bm, bs = model(bare.part, 3.0, 30.0)
        goals = [replace(mean_displacement(bm, "end", way), name=c, case=c) for c, way in (("pull", "x"), ("across", "z"))]
        w = worth(found, bare, bs, goals, case="across")[0]
        for c, F0 in (("pull", CASES["pull"][0]), ("across", CASES["across"][2])):                   # work: force times mean displacement
            row = {"radius": r, "case": c, "change": truth[c] / none[c], "extrapolated": r * slope[c] / none[c], "estimated": F0 * w.changes[c] / none[c]}
            out.append({**row, "extrapolated over true": row["extrapolated"] / row["change"], "estimated over true": row["estimated"] / row["change"]})
            print(out[-1], round(time.time() - t), "s", flush=True)
    return {"what": __doc__.splitlines()[0], "rows": out}


if __name__ == "__main__":
    result = main()
    Path(sys.argv[1]).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
