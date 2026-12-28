"""Post steps of the mesh path (``domain: {type: mesh}``): the part that a design stands for, calculated again.

``returned_part`` draws the outline of the design (:mod:`toporlogy.optimization.returned_part`), writes the mesh of the
part, and puts the supports, loads, objective and limits of the file on it: they are found by their names again. Every
cell of that mesh is full, so nothing in these numbers comes from a made-up stiffness. The step fails when a limit of
the file is missed by more than ``within``, or when the part is in several pieces.

**How good the numbers are.** The largest stress is at the outline, and a mesh that just draws the outline does not see
it. Stresses are taken at the nodes of the cells, and the limits are calculated on meshes whose cells are halved again
and again (:func:`~toporlogy.fem.mesh.nested.halved`) until none of them changes by more than ``within`` any more, or
until the next mesh has more than ``most`` nodes. What the last halving changed is added to a value before it is held
against its limit.

With ``rounds`` above 1 the run does not end with the first design:
:func:`~toporlogy.optimization.returned_part.hold_on_the_part` asks for tighter limits until the part holds those of
the file.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.registry import ConfigError

__all__ = ["PartLimits", "limits_of_the_part", "local_corrections", "part_study", "returned_part_step"]

_SAME = {"robust_compliance": "compliance"}


def part_study(resolved: Mapping[str, Any], mesh: Any) -> Any:
    """The file's supports, loads, objective and limits (all but volumes) on ``mesh``, whose cells are all full:
    ``evaluate`` at ones gives the numbers of the part. Stresses are taken at the nodes, some of which are on the
    outline."""
    from toporlogy.configuration.mesh_build import build_mesh

    def plain(spec: Any) -> Any:
        if not isinstance(spec, dict):
            return spec
        keep = {k: plain(v) for k, v in spec.items()}
        if spec.get("type") in _SAME:
            keep = {"type": _SAME[spec["type"]], "weights": spec.get("weights")}
        return keep
    r = {k: v for k, v in resolved.items() if k not in ("robust", "schedule", "post")}
    r.update(domain={"type": "mesh", "generator": "given", "mesh": mesh, "keep": [], "void": [],
                     "stress_points": "nodes"}, post=[],
             schedule=None, chain=[{"type": "embed"}, {"type": "passive"}], objective=plain(r["objective"]),
             constraints=[{**c, "response": plain(c["response"])} for c in r["constraints"]
                          if c["response"]["type"] not in ("volume", "dilated_volume")], optimizer={
                 "type": "gcmma"})
    if r["objective"]["type"] == "volume" and "compliance" not in [c["response"]["type"] for c in r["constraints"]]:
        r["objective"] = {"type": "compliance", "weights": None}
    if not r["constraints"]:
        r["constraints"] = [{"response": {"type": "volume"}, "upper": 1.0}]
    from toporlogy.configuration.registry import REGISTRY
    errors: list[tuple[str, str]] = []
    r["optimizer"] = REGISTRY.resolve("optimizer", r["optimizer"], "optimizer", errors)
    if errors:
        raise ConfigError(errors)
    return build_mesh(r).study


@dataclass(frozen=True)
class PartLimits:
    """The limits of a file on a part: ``meshes`` holds their values by name for every mesh, with ``cells`` cells each,
    and ``objective`` that of the objective; ``studies``: the study of the last mesh."""

    meshes: list[dict[str, float]]
    cells: list[int]
    objective: list[float]
    studies: list[Any]

    def change(self, name: str) -> float:
        """What the last halving of the cells changed."""
        return self.meshes[-1][name] - self.meshes[-2][name] if len(self.meshes) > 1 else 0.0

    def value(self, name: str) -> float:
        """The value on the finest mesh and the size of its last change: what is held against the limit."""
        return self.meshes[-1][name] + abs(self.change(name))

    def settled(self, within: float) -> bool:
        return len(self.meshes) > 1 and all(abs(self.change(n)) <= within * abs(v) for n, v in self.meshes[-1].items())


def limits_of_the_part(resolved: Mapping[str, Any], mesh: Any, within: float = 0.02, most: int | None = None
                       ) -> PartLimits:
    """The constraints of the file, all but volumes, on a part (module notes). ``most``: nodes of the finest mesh
    (default 150 000 in the plane, 40 000 in space)."""
    from toporlogy.fem.mesh.nested import halved
    out = PartLimits([], [], [], [])
    most = most if most is not None else 150_000 if mesh.dim == 2 else 40_000
    while True:
        s = part_study(resolved, mesh)
        out.studies[:] = [s]
        e = s.evaluate(np.ones(s.n_var), gradients=False)
        out.meshes.append({c.key: e.values[c.key] for c in s.constraints if c.response.name != "volume"})
        out.cells.append(mesh.n_cells)
        out.objective.append(e.f0)
        if not out.meshes[0] or out.settled(within) or 2 ** mesh.dim * mesh.n_nodes > most:
            return out
        mesh = halved(mesh)


def local_corrections(study: Any, x: np.ndarray, part: PartLimits) -> dict[str, np.ndarray]:
    """For every limit of ``study`` on an aggregated local field its factors at the design ``x`` from the same field on
    the ``part`` (:func:`~toporlogy.optimization.returned_part.local_factors`)."""
    import torch

    from toporlogy.optimization.mesh_responses import MeshFailureIndex
    from toporlogy.optimization.returned_part import local_factors
    there, out = {c.key: c.response for c in part.studies[-1].constraints}, {}
    with torch.no_grad():
        at = study.context(torch.as_tensor(np.asarray(x, float)), True)
        full = part.studies[-1].context(torch.ones(part.studies[-1].n_var, dtype=torch.float64), True)
        for c in study.constraints:
            f, g = getattr(c.response, "field", None), getattr(there.get(c.key), "field", None)
            if not (isinstance(f, MeshFailureIndex) and isinstance(g, MeshFailureIndex)):
                continue
            had, f.factor = f.factor, None
            own = f(at).numpy().max(axis=1)
            f.factor = had
            m = g.domain.mesh
            out[c.key] = local_factors(f, own, at.xphys.numpy(), m.points[m.cells[g.cells]].reshape(-1, m.dim),
                                       g(full).numpy().max(axis=1))
    return out


def _strayed(resolved: Mapping[str, Any], mesh: Any, size: float) -> list[str]:
    """Points of loads that are not on the part."""
    X, out = mesh.points[mesh.used_nodes()], []
    for case in resolved["load_cases"]:
        for ld in case["loads"]:
            if "point" in ld:
                d = float(np.linalg.norm(X - np.asarray(ld["point"], float), axis=1).min())
                if d > 0.01 * size:
                    out.append(f"{case['name']}: the nearest place of the part is {d:.3g} away from {ld['point']}")
    return out


def returned_part_step(spec: Mapping[str, Any], resolved: Mapping[str, Any]) -> Any:
    """The step (module notes); ``spec``: name, level, degree, pieces, within, pitch."""

    def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
        import torch

        from toporlogy.fem.mesh.files import write_mesh
        from toporlogy.fem.mesh.model import Elastic, ElasticModel
        from toporlogy.fem.mesh.recovery import estimate_error, recover_stress
        from toporlogy.optimization.returned_part import measured_sizes, returned_part
        p = returned_part(study, res.x, spec["level"], spec["degree"], pieces=spec["pieces"])
        m, name = p.mesh, spec["name"]
        X = study.domain.mesh.points
        size = float(np.ptp(X, axis=0).max())
        away = _strayed(resolved, m, size)
        out: dict[str, Any] = {"mesh": f"{name}.msh", "cells": m.n_cells, "nodes": m.n_nodes, "element": m.element,
                               "level": p.level, "share": p.share, "share of the densities": p.design_share,
                               "grey": p.grey, "grey inside": p.grey_inside, "pieces left out": p.cut.pieces_dropped,
                               "size left out": p.cut.dropped, "limits": {}}
        write_mesh(Path(folder) / f"{name}.msh", m)
        words = [f"{p.share:.1%} of the space ({p.design_share:.1%} for the densities)"]
        if away:
            return {**out, "passed": False, "summary": "a load is not on the part: " + "; ".join(away)}
        part, now = part_study(resolved, m), limits_of_the_part(resolved, m, spec["within"])
        out["cells of the finest mesh"] = now.cells[-1]
        own = {c.key: c.response for c in study.constraints}        # a local field belongs to the cells of its mesh
        with torch.no_grad():
            state = study.context(torch.as_tensor(np.asarray(res.x, float)), True)
            before = {c.key: float(own.get(c.key, c.response)(state)) for c in part.constraints
                      if c.response.name != "volume"}
            goal = part.objective.name
            old = p.design_share if goal == "volume" else float(part.objective(state))
        worth = p.share if goal == "volume" else now.objective[-1]
        out["objective"] = {"name": goal, "part": worth, "densities": old}
        ok = True
        for c in resolved["constraints"]:
            if c["response"]["type"] in ("volume", "dilated_volume"):
                got, limit = p.share, float(c["upper"])
                fine = got <= limit * (1.0 + spec["within"])
                out["limits"][c["response"]["type"]] = {"part": got, "limit": limit, "holds": fine}
                ok = ok and fine
        for c in part.constraints:
            if c.key not in before:
                continue
            fine = bool((now.value(c.key) - c.upper) <= spec["within"] * max(abs(c.upper), 1e-300))
            out["limits"][c.key] = {"part": now.meshes[-1][c.key], "changed by the last halving": now.change(c.key),
                                    "limit": c.upper, "densities": before[c.key], "holds": fine}
            ok = ok and fine
        if now.meshes[0] and not now.settled(spec["within"]):
            far = max(now.meshes[-1], key=lambda n: abs(now.change(n)) / max(abs(now.meshes[-1][n]), 1e-300))
            words.append(f"{far} still changes by {now.change(far) / now.meshes[-1][far]:+.1%} with half the cells")
        # the part once more as a model of its own: what its mesh misses, and its largest stress
        mat = resolved["material"]
        if len(resolved["load_cases"]) == 1 or all(q.get("supports") is None for q in resolved["load_cases"]):
            e = ElasticModel(m, Elastic(mat["E0"], mat["nu"]), plane=mat.get("plane", "stress"))
            dim = m.dim
            held = np.setdiff1d(np.arange(m.n_nodes * dim), part.physics.free)
            for d in range(dim):
                nodes = held[held % dim == d] // dim
                if len(nodes):
                    e.fix(nodes, "xyz"[d])
            cases = [c["name"] for c in resolved["load_cases"]]
            for i, c in enumerate(cases):
                f = np.asarray(part.F, float)[:, i]
                dofs = np.flatnonzero(f)
                e._extra_load(c, dofs, f[dofs])
            s = e.solve()
            out["energy error"] = {c: estimate_error(s, c).relative for c in cases}
            stress = {}
            for c in cases:
                v, at = recover_stress(s, c).largest()
                stress[c] = {"largest von Mises stress": v, "at": [float(q) for q in at]}
            out["stress"] = stress
            words.append(f"energy error {max(out['energy error'].values()):.1%}")
        rb = resolved.get("robust") or {}
        if rb.get("min_solid") is not None or spec["pitch"] is not None:
            bs, bv = rb.get("min_solid"), rb.get("min_void") or rb.get("min_solid")
            asked = [float(v) for v in (bs, bv) if v is not None]
            pitch = float(spec["pitch"]) if spec["pitch"] is not None else min(asked) / (12.0 if m.dim == 2 else 6.0)
            q = measured_sizes(m, pitch, margin=max(asked, default=0.0))
            out["sizes"] = {"pitch": pitch, "thinnest wall": q.solid_min, "narrowest gap": q.void_min, "asked wall": bs,
                            "asked gap": bv, "walls": {f"{k:g} %": v for k, v in q.solid_percentiles.items()},
                            "gaps": {f"{k:g} %": v for k, v in q.void_percentiles.items()}}
            words.append(f"thinnest wall {q.solid_min:.3g}, narrowest gap {q.void_min:.3g}")
        if p.cut.pieces_dropped:
            words.append(f"{p.cut.pieces_dropped} loose pieces left out")
        out["passed"] = bool(ok)
        if goal != "volume":
            words.insert(1, f"{goal} {worth:.4g}" + (f" ({worth / old - 1.0:+.1%} against the densities)" if old
                                                     else ""))
        out["summary"] = "; ".join(words) + ("" if ok else "; a limit is missed")
        return out
    return step
