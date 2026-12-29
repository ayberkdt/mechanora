"""An analysis for a program that only draws: ``python -m toporlogy.execution.surface_results FILE FOLDER``.

Runs an analysis file (:mod:`toporlogy.execution.analyse`) and writes ``surface.json`` beside the other results: the
outer triangles of the mesh, the number of the CAD face that each of them lies on, and for every state the displacement
and the von Mises stress at their corners, with units and digests. The workbench for FreeCAD (``freecad/Mechanora``)
starts this as a process of its own, shows the lines while they come, and may end it at any time.

Lines that start with ``@@`` are for the program that listens: ``@@ {"done": …}`` at the end, ``@@ {"failed": …}`` with
the place in the file and the reason when the file is wrong."""
from __future__ import annotations

import json
import re
import sys
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import Outcome, analyse
from toporlogy.fem.mesh.mesh import Mesh

__all__ = ["outer_triangles", "run_for_drawing", "surface_results"]


def outer_triangles(mesh: Mesh) -> tuple[np.ndarray, np.ndarray]:
    """(n, 3) nodes of the triangles on the boundary of a mesh of tetrahedra, seen from outside, and the number of the
    CAD face of each (0: none). A face with six nodes gives four triangles."""
    if mesh.element not in ("T4", "T10"):
        raise ValueError(f"tetrahedra are needed, not {mesh.element}")
    facets = mesh.boundary_facets()
    nodes = mesh.facet_nodes(facets)
    X = mesh.points[nodes[:, :3]]
    out = np.einsum("ei,ei->e", np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]),
                    X.mean(axis=1) - mesh.cell_points(facets[:, 0]).mean(axis=1)) > 0
    nodes = np.where(out[:, None], nodes, nodes[:, [0, 2, 1] if nodes.shape[1] == 3 else [0, 2, 1, 5, 4, 3]])
    face = np.zeros(len(facets), int)
    key = facets[:, 0] * 4 + facets[:, 1]
    order = np.argsort(key)
    for name, f in mesh.facet_sets.items():
        if re.fullmatch(r"face\d+", name) and len(f):
            k = f[:, 0] * 4 + f[:, 1]
            at = np.minimum(np.searchsorted(key[order], k), len(key) - 1)
            hit = key[order][at] == k
            face[order[at[hit]]] = int(name[4:])
    if nodes.shape[1] == 3:
        return nodes, face
    parts = [nodes[:, [0, 3, 5]], nodes[:, [3, 1, 4]], nodes[:, [5, 4, 2]], nodes[:, [3, 4, 5]]]
    return np.concatenate(parts), np.tile(face, 4)


def surface_results(o: Outcome) -> dict[str, Any]:
    """What a program needs to draw the results (notes of the module)."""
    mesh = o.model.mesh
    tri, face = outer_triangles(mesh)
    used, tri = np.unique(tri, return_inverse=True)
    point, _ = o.fields()
    states = []
    for name, v in point.items():
        if name.endswith(" displacement"):
            case = name[:-len(" displacement")]
            vm = point.get(f"{case} von Mises")
            states.append({"name": case, "kind": "state", "displacement": v[used],
                           **({} if vm is None else {"von_mises": vm[used], "largest": float(vm.max())})})
        elif re.fullmatch(r"mode \d+", name):
            i = int(name[5:]) - 1
            states.append({"name": name, "kind": "mode", "displacement": v[used], "frequency": float(o.frequencies[i])})
    for b in o.buckled:
        for i, factor in enumerate(b.factors):
            states.append({"name": f"buckling of {b.case}, {i + 1}", "kind": "buckling", "factor": float(factor),
                           "displacement": np.asarray(b.shapes[:, :, i])[used]})
    s = o.summary
    units = dict(zip(("length", "force", "temperature"), s["units"] or (), strict=False))
    return {"format": "toporlogy surface results 1", "units": units, "points": mesh.points[used],
            "triangles": tri.reshape(-1, 3), "faces": face, "states": states, "status": s["status"],
            "digests": s["digests"], "made by": s["made by"], "nodes": mesh.n_nodes, "cells": mesh.n_cells}


def _plain(v: Any) -> Any:
    return v.tolist() if isinstance(v, np.ndarray) else v.item() if isinstance(v, np.generic) else str(v)


def run_for_drawing(argv: Sequence[str] | None = None, say: Callable[[str], None] | None = None) -> int:
    def line(text: str) -> None:
        print(text, flush=True)
    say, args = say or line, list(sys.argv[1:] if argv is None else argv)
    if len(args) != 2:
        say("usage: python -m toporlogy.execution.surface_results FILE FOLDER")
        return 2
    try:
        outcome, folder, code = analyse(args[0], args[1], say)
    except ConfigError as e:
        rows = e.errors if isinstance(getattr(e, "errors", None), list) else [("", str(e))]
        say("@@ " + json.dumps({"failed": [[str(a), str(b)] for a, b in rows]}))
        return 2
    except Exception as e:  # noqa: BLE001 - whoever started this gets one line for every failure
        say("@@ " + json.dumps({"failed": [["", f"{type(e).__name__}: {e}"]]}))
        return 3
    got = surface_results(outcome)
    (Path(folder) / "surface.json").write_text(json.dumps(got, default=_plain), encoding="utf-8")
    say("@@ " + json.dumps({"done": str(folder), "status": got["status"], "cells": got["cells"]}))
    return code


if __name__ == "__main__":
    sys.exit(run_for_drawing())
