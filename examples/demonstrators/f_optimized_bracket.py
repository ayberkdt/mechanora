"""Demonstrator F: the lightest bracket that bears two loads, drawn from its densities, meshed and calculated again with
finer and finer cells, corrected until every limit holds on the drawing, and set beside the stiffest one.

    python examples/demonstrators/f_optimized_bracket.py --reduced

Numbers and targets: ``f_optimized_bracket.yaml``. How the stages work: ``common.py``.
"""
from __future__ import annotations

import copy
from typing import Any

import numpy as np
from common import OTHER, Demonstrator, NotInstalled, main

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.mesh_post import limits_of_the_part, part_study
from toporlogy.core.digest import file_digest
from toporlogy.execution.calculix import NotAvailable, run_calculix
from toporlogy.execution.runner import run_setup
from toporlogy.fem.mesh.files import read_mesh
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.optimization.returned_part import measured_sizes, returned_part


def as_model(study: Any, part: Mesh) -> ElasticModel:
    """The part with the supports and loads that its study has, as a model for stresses."""
    e = ElasticModel(part, Elastic(70000.0, 0.33), plane="stress")
    held = np.setdiff1d(np.arange(2 * part.n_nodes), study.physics.free)
    for k in range(2):
        e.fix(held[held % 2 == k] // 2, "xy"[k])
    for i, name in enumerate(("down", "pull")):
        on = np.flatnonzero(study.F[:, i])
        e._extra_load(name, on, study.F[on, i])
    return e


def run(d: Demonstrator) -> None:
    P, S = d.part, d.size
    file = copy.deepcopy(P["study"])
    file["domain"]["h"], file["run"]["max_iter"] = S["h"], S["iterations"]
    with d.stage("lightest design and its part"):
        setup = build_setup(file)
        d.put("cells", setup.study.domain.mesh.n_cells)
        s = run_setup(setup, d.folder / "design")
        p, limits = s["post"]["returned_part"], {c.key: c.upper for c in setup.study.constraints}
        for i, r in enumerate(s["rounds"]):
            d.put(f"round {i + 1}: worst on the part", max(r["part"][k] / limits[k] for k in limits))
            d.put(f"round {i + 1}: area", r["share"])
        d.put("area", p["share"])
        d.put("worst on the part", max((v["part"] + abs(v["changed by the last halving"])) / v["limit"]
                                       for v in p["limits"].values()))
        for k, v in p["limits"].items():
            d.put(f"{k} on the part", v["part"], error=v["changed by the last halving"])
            d.put(f"{k} of the densities", v["densities"])
        d.put("optimality", s["kkt_residual"])
        d.put("violation", s["max_violation"])
        d.put("grey inside", p["grey inside"])
        d.put("loose pieces", p["pieces left out"])
    with d.stage("the part by itself"):
        drawn = d.folder / "design" / p["mesh"]
        part = read_mesh(drawn)
        d.put("cells of the part", part.n_cells)
        print(f"    {drawn.name} {file_digest(drawn)[:16]}, design {s['model']}")
        q = part_study(setup.config, part)
        with_buckling = copy.deepcopy(file)
        with_buckling["constraints"].append({"response": P["buckling"]})
        b = part_study(build_setup(with_buckling).config, part)
        got = b.evaluate(np.ones(b.n_var), gradients=False).values
        d.put("buckling on the part", next(got[c.key] / c.upper for c in b.constraints if c.key.startswith("buckling")))
        e = as_model(q, part)
        sol = e.solve()
        d.put("reaction error", max(sol.balance(c)["force error"] for c in ("down", "pull")))
        sizes = measured_sizes(part, S["pitch"], margin=1.0)
        d.put("thinnest wall", sizes.solid_min, "mm")
        d.put("narrowest gap", sizes.void_min, "mm")
    with d.stage("outline a little outside and inside"):
        x = np.load(d.folder / "design" / "result.npz")["x"]
        for level in P["other levels"]:
            other = returned_part(setup.study, x, level)                        # the largest piece if it fell apart
            whole = all(len(other.mesh.facet_sets.get(k, ())) for k in ("bolt", "pin"))
            d.put(f"area at {level:g}", other.share)
            d.put(f"both holes in one piece at {level:g}", whole)
            if whole:
                v = limits_of_the_part(setup.config, other.mesh, 0.03)
                d.put(f"worst at {level:g}", max(v.value(k) / limits[k] for k in v.meshes[-1]))
    with d.stage("stiffest bracket of the same area"):
        rival = copy.deepcopy(file)
        rival["objective"] = "compliance"
        rival["constraints"] = [{"response": "volume", "upper": p["share"]}]
        rival["post"] = []
        r = build_setup(rival)
        first = r.study.run(max_iter=S["iterations"], tol=0.002)
        other = returned_part(r.study, first.x, "volume")
        v = limits_of_the_part(setup.config, other.mesh, 0.03)
        d.put("area of the stiffest", other.share)
        for k in v.meshes[-1]:
            d.put(f"{k} of the stiffest", v.meshes[-1][k], error=v.change(k))
        d.put("worst of the stiffest", max(v.meshes[-1][k] / limits[k] for k in v.meshes[-1]))
    with d.stage("another program"):
        off = 0.0
        for c in ("down", "pull"):
            try:
                u = np.asarray(run_calculix(e, d.folder / f"calculix_{c}", c).displacement)
            except NotAvailable as q2:
                raise NotInstalled(str(q2)) from q2
            own = sol.displacement(c)
            off = max(off, float(np.abs(u - own).max() / np.abs(own).max()))
        d.put("calculix difference", off, by=OTHER)


if __name__ == "__main__":
    main("f_optimized_bracket", run)
