"""Where the time goes on the way of a CAD file to stresses: ``python -m toporlogy times PART.step``
(``docs/foundations/prereg/GP_G15a_times.md``).

    t = part_times("bracket.step", cells=20_000)
    t["stages"]["features"]                      # {"seconds": …, "memory": largest so far in bytes, "what": …}

Every stage is what a user would call, on the largest sound solid of the file: read, examine, triangles, repair (faces
of one surface joined), features, walls and narrow places, simplify (small rounds and holes out), mesh, report on its
cells, regions, solve (held at one end under its weight), stresses, a field carried to a second mesh, results stored,
and for a file with several parts their contact candidates. A stage that fails says why and those that need it are left
out. Times are of one run in one process; the caller repeats it, starts it alone on the machine and sets the threads.
"""
from __future__ import annotations

import math
import tempfile
import time
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.execution.record import environment, peak_memory

__all__ = ["STAGES", "growth", "part_times"]

STAGES = ("read", "examine", "contacts", "triangles", "repair", "features", "walls", "narrow places", "simplify",
          "mesh",
          "mesh report", "assemble", "solve", "stresses", "second mesh", "carry a field", "store")


def part_times(path: str | Path, cells: float = 20_000, stages: tuple[str, ...] = STAGES,
               tell: Callable[[str, Mapping[str, Any]], None] = lambda k, v: None) -> dict[str, Any]:
    """``cells``: about how many tetrahedra the mesh is asked for. ``tell`` hears of every stage when it is done."""
    from toporlogy.cad.contacts import contact_candidates
    from toporlogy.cad.features import find_features
    from toporlogy.cad.files import read_cad
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.healing import repair
    from toporlogy.cad.nearness import near_faces
    from toporlogy.cad.simplify import pick_features, simplify
    from toporlogy.cad.tessellation import triangles_of
    from toporlogy.cad.walls import walls
    from toporlogy.fem.mesh.carrying import carry_field
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    from toporlogy.fem.mesh.recovery import recover_stress
    from toporlogy.workflow.meshing import mesh_part, report_of
    out: dict[str, Any] = {"file": Path(path).name, "stages": {}, "machine": environment(), "asked cells": cells}
    have: dict[str, Any] = {}

    def stage(name: str, needs: tuple[str, ...], work: Callable[[], Any], what: Callable[[Any], str]) -> None:
        if name not in stages:
            return
        if any(n not in have for n in needs):
            out["stages"][name] = {"left out": next(n for n in needs if n not in have)}
            return
        t = time.perf_counter()
        try:
            v = work()
        except Exception as e:                                         # noqa: BLE001 - why it failed is the result
            r: dict[str, Any] = {"failed": f"{type(e).__name__}: {e}"[:200]}
        else:
            have[name] = v
            r = {"what": what(v)}
        out["stages"][name] = {**r, "seconds": time.perf_counter() - t, "memory": peak_memory()}
        tell(name, out["stages"][name])
    stage("read", (), lambda: read_cad(path), lambda a: f"{len(a.parts)} parts")
    if "read" not in have:
        return out
    a = have["read"]
    parts = [p for p in a.parts.values() if p.solids]
    if not parts:
        out["stages"]["examine"] = {"failed": "no solid in the file"}
        return out
    part = max(parts, key=lambda p: (len(p.solids) == 1, p.volume))
    d = float(np.linalg.norm(part.box[1] - part.box[0]))
    out |= {"faces": len(part.faces), "edges": len(part.edges), "faces of the file": sum(len(p.faces)
                                                                                         for p in a.parts.values()),
            "volume": part.volume, "diagonal": d}
    # tetrahedra of about 0.12 h³; many small faces take more of them
    size = min(max((part.volume / (0.12 * cells)) ** (1.0 / 3.0), d / 200.0), d / 8.0)
    out["size"] = size

    def looked() -> Any:
        f = examine(part, deep=len(part.faces) <= 60)
        if not sound(f):
            raise ValueError(next(x.text for x in f if x.level == "error"))
        return f
    stage("examine", (), looked, lambda f: f"{len(f)} findings")
    if len(a.instances) > 1:
        stage("contacts", (), lambda: contact_candidates(a, d / 1000.0),
              lambda c: f"{len(c)} of {len(a.instances)} instances")
    stage("triangles", (), lambda: triangles_of(part, d / 1000.0), lambda q: f"{len(q.cells)} triangles")
    stage("repair", ("examine",), lambda: repair(part, d * 1e-4, unify=True), lambda r: f"{len(r.part.faces)} faces")
    stage("features", ("repair",), lambda: find_features(have["repair"].part), lambda f: f"{len(f)} features")
    stage("walls", ("repair",), lambda: walls(have["repair"].part), lambda w: f"{len(w)} walls")
    stage("narrow places", ("repair",), lambda: near_faces(have["repair"].part, d / 100.0), lambda w: f"{len(w)} pairs")

    def smaller() -> Any:
        f = have["features"]
        return simplify(f, pick_features(f, "round", "through hole", "blind hole", "chamfer", below=d / 100.0))
    stage("simplify", ("features",), smaller, lambda s: f"{len(s.removed)} features out")
    stage("mesh", ("examine",), lambda: mesh_part(part, size), lambda m: f"{m.mesh.n_cells} T10")
    stage("mesh report", ("mesh",), lambda: report_of(have["mesh"]), lambda r: "all measures")

    def assembled() -> Any:
        m = have["mesh"].mesh
        axis = int(np.argmax(part.box[1] - part.box[0]))
        X = m.points[:, axis]
        e = ElasticModel(m, Elastic(E=210e3, nu=0.3, rho=7.85e-9))
        e.fix(np.flatnonzero(X.min() + 0.02 * np.ptp(X) > X)).gravity(tuple(9810.0 * np.eye(3)[(axis + 1) % 3]))
        return e
    stage("assemble", ("mesh",), assembled, lambda e: f"{e.n_total} unknowns")
    stage("solve", ("assemble",), lambda: have["assemble"].solve(), lambda s: str(s.info.get("method")))
    stage("stresses", ("solve",), lambda: recover_stress(have["solve"]), lambda s: f"{s.largest()[0]:.4g} MPa")
    stage("second mesh", ("mesh",), lambda: mesh_part(part, 1.5 * size), lambda m: f"{m.mesh.n_cells} T10")
    stage("carry a field", ("solve", "second mesh"),
          lambda: carry_field(have["mesh"].mesh, have["solve"].displacement(), have["second mesh"].mesh),
          lambda c: f"{have['second mesh'].mesh.n_nodes} nodes")

    def stored() -> int:
        from toporlogy.exchange.result_store import Origin, ResultWriter
        m, s = have["mesh"].mesh, have["solve"]
        with tempfile.TemporaryDirectory() as t:
            f = Path(t) / "r.h5"
            with ResultWriter(f, Origin(model=s.model.fingerprint(), units={"length": "mm", "force": "N"})) as w:
                w.mesh("part", m.points, {m.element: m.cells}, geometry=part.fingerprint, faces=m.facet_sets)
                w.field("displacement", "node", (3,), "mm", mesh="part").append(0.0, s.displacement())
                S = s.full_stress()
                w.field("stress", "point", (6,), "MPa", mesh="part", points=S.shape[1]).append(0.0, S)
            return f.stat().st_size
    stage("store", ("solve",), stored, lambda n: f"{n} bytes")
    return out


def growth(size: np.ndarray, seconds: np.ndarray, floor: float = 0.0) -> tuple[float, float, float]:
    """(exponent, factor, scatter) of seconds = factor · size^exponent by least squares of the logarithms; ``scatter``:
    standard deviation of the logarithms to the base of ten. Times below ``floor`` say nothing and are left out."""
    x, y = np.asarray(size, float), np.asarray(seconds, float)
    ok = (x > 0) & (y > max(floor, 0.0))
    if ok.sum() < 3 or np.ptp(np.log(x[ok])) == 0.0:
        return math.nan, math.nan, math.nan
    A = np.column_stack([np.log(x[ok]), np.ones(ok.sum())])
    c, *_ = np.linalg.lstsq(A, np.log(y[ok]), rcond=None)
    r = np.log(y[ok]) - A @ c
    return float(c[0]), float(math.exp(c[1])), float(r.std(ddof=min(2, int(ok.sum()) - 1)) / math.log(10.0))
