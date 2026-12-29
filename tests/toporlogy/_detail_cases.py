"""Four parts with details, and what full solutions say about them (GP_G5b).

``python tests/toporlogy/_detail_cases.py OUT.json`` solves every part without its details, with each of them and with
all of them, each on two meshes; the tests compare the estimates with these numbers."""
from __future__ import annotations

import json
import sys
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

RESOLVED = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G5b_resolved.json"
GOALS = ("tip", "f1", "f2", "buckling")


@dataclass
class Case:
    """``details``: kinds of the features that are left out, in the order of the drawing; ``along``: the direction of
    the load at the tip."""

    name: str
    part: Any
    details: tuple[str, ...]
    along: str
    size: float


def details_of(name: str) -> Case:
    from _cad_samples import box, cut, fuse, prism, rod
    from _planted_features import _upright

    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    if name == "angle":
        a = prism(K, [(0, 0), (50, 0), (50, 5), (5, 5), (5, 50), (0, 50)], 40.0)
        m = K.BRepFilletAPI_MakeFillet(a)
        m.Add(3.0, _upright(K, a, 5.0, 5.0)[0])
        shape = cut(K, m.Shape(), rod(K, 3.5, 20.0, (30.0, -5.0, 20.0), (0.0, 1.0, 0.0)))
        case = Case(name, cad_part(shape, name), ("fillet", "through hole"), "y", 1.9)
        root, tip = (1, 50.0), (0, 50.0)
    elif name == "channel":
        u = cut(K, box(K, 140, 40, 25), box(K, 150, 34, 30, (-5, 3, 3)))
        slot = fuse(K, box(K, 10, 6, 10, (65, 17, -3)), rod(K, 3.0, 10.0, (65, 20, -3)), rod(K, 3.0, 10.0, (75, 20, -3)))
        shape = fuse(K, cut(K, u, slot), rod(K, 5.0, 8.0, (35, 20, 1)))
        case = Case(name, cad_part(shape, name), ("slot", "boss"), "z", 2.6)
        root, tip = (0, 0.0), (0, 140.0)
    elif name == "plate":
        p = cut(K, box(K, 100, 45, 8), box(K, 24, 16, 10, (22, 12, 4)))
        shape = cut(K, p, rod(K, 3.0, 20.0, (70, 25, -5)), rod(K, 5.5, 20.0, (70, 25, 5)))
        case = Case(name, cad_part(shape, name), ("pocket", "counterbored hole"), "z", 2.4)
        root, tip = (0, 0.0), (0, 100.0)
    elif name == "tube":
        d = (1.0, 0.0, 0.0)
        ring = cut(K, rod(K, 15.0, 150.0, (0, 0, 0), d), rod(K, 12.0, 160.0, (-5, 0, 0), d))
        shape = cut(K, ring, rod(K, 4.0, 20.0, (45, 0, 0)))
        case = Case(name, cad_part(shape, name), ("through hole",), "z", 2.6)
        root, tip = (0, 0.0), (0, 150.0)
    elif name == "strut":
        side = box(K, 22, 10, 7, (60, -5, 4))
        shape = cut(K, box(K, 110, 24, 14), rod(K, 4.5, 20.0, (35, 12, 6)), side)
        case = Case(name, cad_part(shape, name), ("blind hole", "slot"), "z", 2.4)
        root, tip = (0, 0.0), (0, 110.0)
    elif name == "hoop":
        d = (0.0, 1.0, 0.0)
        ring = cut(K, rod(K, 40.0, 20.0, (0, 0, 0), d), rod(K, 32.0, 30.0, (0, -5, 0), d), box(K, 100, 40, 50, (-50, -10, -50)))
        shape = fuse(K, cut(K, ring, rod(K, 3.0, 60.0, (0, 10, 0), (0.6, 0.0, 0.8))), rod(K, 4.0, 14.0, (-20, 10, 28), (-0.5812381937, 0.0, 0.8137334712)))
        case = Case(name, cad_part(shape, name), ("through hole", "boss"), "z", 1.9)
        root, tip = (0, -36.0), (0, 36.0)
    else:
        raise ValueError(name)
    ends = {}
    for f in case.part.faces:
        for word, (k, x) in (("root", root), ("tip", tip)):
            if f.kind == "plane" and abs(f.centre[k] - x) < 1e-9 and f.area > 100.0:
                ends[f.id] = word
    assert sorted(ends.values()) == ["root", "tip"], ends
    case.part = case.part.named(ends)
    return case


def left_out(case: Case) -> tuple[Any, list[int]]:
    from toporlogy.cad.features import find_features
    found = find_features(case.part)
    ids = [next(i for i, f in enumerate(found.items) if f.kind == kind) for kind in case.details]
    return found, ids


def model_of(mesh: Any, along: str) -> Any:
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    m = ElasticModel(mesh, Elastic(E=210e3, nu=0.3, rho=7.85e-9))
    m.fix("root")
    F = -100.0 * np.eye(3)["xyz".index(along)]
    m.force("tip", F)
    m.force("tip", (-1000.0, 0.0, 0.0), case="press")
    return m


def answers(m: Any, along: str, modes: bool = True) -> tuple[Any, list[Any], dict[str, float]]:
    """The solution, the goals, and their values."""
    from toporlogy.fem.mesh.goals import mean_displacement
    from toporlogy.fem.mesh.stability import buckling
    from toporlogy.workflow.details import BucklingOf, ModeOf
    s = m.solve()
    g = replace(mean_displacement(m, "tip", along), name="tip", case="load")
    fr, sh = m.modes(3)
    b = buckling(s, "press", n=1)
    goals = [g, ModeOf("f1", float(fr[0]), sh[:, :, 0]), ModeOf("f2", float(fr[1]), sh[:, :, 1]),
             BucklingOf("buckling", float(b.factors[0]), b.shapes[:, :, 0], "press")]
    return s, goals, {"tip": g.value(s, "load"), "f1": float(fr[0]), "f2": float(fr[1]), "buckling": float(b.factors[0])}


def resolve(name: str, shares: tuple[float, ...] = (1.45, 1.0)) -> dict[str, Any]:
    from toporlogy.cad.simplify import simplify
    from toporlogy.fem.mesh.recovery import recover_stress, von_mises_of
    from toporlogy.workflow.meshing import mesh_part, size_plan
    case = details_of(name)
    found, ids = left_out(case)
    out: dict[str, Any] = {"features": ids, "kinds": case.details, "models": {}}
    bare = simplify(found, ids)
    models = {"bare": (bare.part, [])} | {str(i): (simplify(found, [k for k in ids if k != i]).part if len(ids) > 1 else
                                                   case.part, [i]) for i in ids}
    if len(ids) > 1:
        models["all"] = (case.part, ids)
    corner = np.array([[5.0, 5.0, z] for z in np.linspace(0.0, 40.0, 41)])
    for key, (part, there) in models.items():
        rows = []
        for share in shares:
            t = time.perf_counter()
            from toporlogy.cad.features import find_features
            own = find_features(part)
            h = case.size * share
            sharp = [(corner, 0.8 * share)] if name == "angle" and ids[0] not in there else []
            pm = mesh_part(part, h, plan=size_plan(own, h, cells=4), growth=0.4, around=sharp)
            m = model_of(pm.mesh, case.along)
            s, _, v = answers(m, case.along)
            row: dict[str, Any] = {"cells": pm.mesh.n_cells, **v}
            nodal = recover_stress(s, "load").nodal()
            for i in there:
                at = [found.part.faces[f].centre for f in found.items[i].faces]
                faces = [f.id for f in part.faces if min(np.linalg.norm(np.subtract(f.centre, c)) for c in at) < 1e-6]
                on = np.unique(np.concatenate([pm.mesh.facet_nodes(pm.facets(f)).ravel() for f in faces]))
                row[f"stress {i}"] = float(von_mises_of(nodal[on]).max())
            rows.append({**row, "seconds": round(time.perf_counter() - t, 1)})
            print(name, key, rows[-1], flush=True)
        out["models"][key] = rows
    return out


def refine(name: str, shares: tuple[float, ...] = (4.0, 5.6)) -> dict[str, Any]:
    """The largest stress at each detail in the whole part with small cells at it: number of cells for the smallest size
    of its faces, cells of the mesh, stress."""
    from toporlogy.cad.simplify import simplify
    from toporlogy.fem.mesh.recovery import recover_stress, von_mises_of
    from toporlogy.workflow.details import _smallest
    from toporlogy.workflow.meshing import SizeRule, mesh_part
    case = details_of(name)
    found, ids = left_out(case)
    out: dict[str, Any] = {}
    for i in ids:
        part = simplify(found, [k for k in ids if k != i]).part if len(ids) > 1 else case.part
        at = [found.part.faces[f].centre for f in found.items[i].faces]
        own = [f.id for f in part.faces if min(np.linalg.norm(np.subtract(f.centre, c)) for c in at) < 1e-6]
        least = min(_smallest(part, f) for f in own)
        for share in shares:
            pm = mesh_part(part, 2.0 * case.size, plan=[SizeRule(tuple(own), least / share, "the detail")], growth=0.5)
            nodal = recover_stress(model_of(pm.mesh, case.along).solve(), "load").nodal()
            on = np.unique(np.concatenate([pm.mesh.facet_nodes(pm.facets(f)).ravel() for f in own]))
            out.setdefault(str(i), []).append([share, pm.mesh.n_cells, float(von_mises_of(nodal[on]).max())])
            print(name, i, found.items[i].kind, out[str(i)][-1], flush=True)
    return out


if __name__ == "__main__":
    sys.path[:0] = [str(Path(__file__).resolve().parents[2] / "src"), str(Path(__file__).resolve().parent)]
    target = Path(sys.argv[1])
    done = json.loads(target.read_text(encoding="utf-8")) if target.is_file() else {}
    finer = "--stress" in sys.argv
    for which in [a for a in sys.argv[2:] if a != "--stress"] or ("angle", "channel", "plate", "tube", "strut", "hoop"):
        done[which] = {**done[which], "refined": refine(which)} if finer else resolve(which)
        target.write_text(json.dumps(done, indent=1) + "\n", encoding="utf-8")
