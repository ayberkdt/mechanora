"""All results of an analysis in one file with their origin: ``output: {store: true}`` writes ``results.h5``
(``docs/foundations/prereg/GP_G13a_result_store.md``).

    with ResultFile(folder / "results.h5") as r:
        r.field("displacement").names, r.field("stress at the points").read(0, slice(0, 10))

Displacements at the nodes, calculated stresses at the points of integration, mean values of the cells, plastic strains
of a history, natural modes and buckling shapes, temperatures; steps with the names of the load cases, the times of a
history, frequencies or factors. The file says which file, part and loads it belongs to
(:meth:`~toporlogy.execution.analyse.Outcome.digest_of`), which code made it, the settings of the solver, the findings
as warnings, and the verdict.
"""
from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from toporlogy.exchange.result_store import Origin, ResultWriter

if TYPE_CHECKING:
    from toporlogy.execution.analyse import Outcome

__all__ = ["store_outcome"]


def _three(v: np.ndarray) -> np.ndarray:
    return np.column_stack([v, np.zeros((len(v), 3 - v.shape[1]))])


def store_outcome(path: str | Path, o: Outcome, geometry: str = "", replace: bool = False) -> Path:
    """Everything of ``o`` that has a place. ``geometry``: digest of the CAD part that the mesh was made from."""
    from toporlogy.execution.analyse import made_by
    a, m, s, told = o.analysis, o.model, o.solution, o.summary
    mesh = m.mesh
    u = dict(zip(("length", "force", "temperature"), a.units.names if a.units else ("not said",) * 3, strict=True))
    u["time"] = "s"
    by = made_by()
    solver = {k: v for k, v in told.get("solver", {}).items() if isinstance(v, (str, int, float, bool)) or v is None}
    origin = Origin(model=str(told["digests"]["file"]), units=u, material=str(sorted(a.spec["materials"])),
                    solver=solver, warnings=tuple(f"{f['level']} {f['code']}: {f['text']}" if isinstance(f, dict)
                                                  else str(f) for f in told.get("findings", ())),
                    status=f"analysis: {told.get('status', 'not judged')}",
                    programs={k: str(v) for k, v in by.items() if v is not None})
    length = u["length"] if a.units else ""
    stress = f"{u['force']}/{length}^2" if a.units else ""
    with ResultWriter(path, origin, replace=replace) as w:
        w.mesh("part", _three(mesh.points) if mesh.points.shape[1] < 3 else mesh.points, {mesh.element: mesh.cells},
               geometry=geometry, faces=mesh.facet_sets)

        def field(name: str, place: str, steps: str, unit: str, first: np.ndarray, **more: Any) -> Any:
            q = first.shape[1] if place == "point" else None
            return w.field(name, place, first.shape[2 if place == "point" else 1:], unit, mesh="part", steps=steps,
                           points=q, dtype=first.dtype, **more)
        about = o.about_fields()
        if s is not None and s.names:
            h = o.history
            w.steps("cases", "case" if h is None else "time", "" if h is None else "s")
            parts = about["points.npz"]["components"]
            ones: dict[str, Any] = {}
            for i, case in enumerate(s.names):
                full = s.full_stress(case)
                dV = m.problem.geom.dV
                values = [("displacement", "node", length, _three(s.displacement(case)), ("x", "y", "z")),
                          ("stress at the points", "point", stress, full, parts),
                          ("stress of the cells", "cell", stress,
                           np.einsum("eqk,eq->ek", full, dV) / dV.sum(axis=1)[:, None], parts)]
                p = None if h is None else h.plastic_strain(case)
                if h is not None:
                    values.append(("plastic strain at the points", "point", "1",
                                   np.zeros(full.shape[:2]) if p is None else p, ()))
                at = float(i) if h is None else float(h.state(case).t)
                for name, place, unit, v, labels in values:
                    if name not in ones:
                        ones[name] = field(name, place, "cases", unit, v, labels=labels, about=about["axes"])
                    ones[name].append(at, v, case)
        if len(o.frequencies):
            w.steps("modes", "mode", "Hz")
            one = field("mode shape", "node", "modes", "1", _three(o.shapes[:, :, 0]), labels=("x", "y", "z"))
            for i, f in enumerate(np.asarray(o.frequencies, float).tolist()):
                one.append(f, _three(o.shapes[:, :, i]), f"mode {i + 1}")
        for b in o.buckled:
            w.steps(f"factors of {b.case}", "load factor", "1")
            one = field(f"buckling of {b.case}", "node", f"factors of {b.case}", "1", _three(b.shapes[:, :, 0]))
            for i, f in enumerate(np.asarray(b.factors, float).tolist()):
                one.append(f, _three(b.shapes[:, :, i]), f"shape {i + 1}")
        states = o.heat_states()
        if states:
            w.steps("heat", "case")
            one = field("temperature", "node", "heat", u["temperature"] if a.units else "",
                        next(iter(states.values())).T)
            for i, (name, q) in enumerate(states.items()):
                one.append(float(i), q.T, name)
    return Path(path)
