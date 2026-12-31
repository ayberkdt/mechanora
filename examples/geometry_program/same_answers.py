"""The modules that GP_G15b made faster, beside their state of before, on parts that others have drawn.

    git worktree add --detach BEFORE 0fa92c7
    python examples/geometry_program/same_answers.py LIBRARY BEFORE/src OUT.json

LIBRARY as in ``foreign_parts.py``. Spline faces are asked for their form; points of a second mesh are looked for in the
cells of a first; a mesh with a set of facets for every face of its part is read from its file and looked over. Times are
of the functions alone, one after the other in one process."""
from __future__ import annotations

import importlib.util
import json
import math
import sys
import tempfile
import time
import warnings
from pathlib import Path
from types import ModuleType

import numpy as np


MOST = 20_000
"""Cells of a mesh; for larger ones the state of before needs more than 8 GB to look for the points."""


def old(source: Path, module: str) -> ModuleType:
    """A module of another state of the library under a name of its own; what it imports comes from this one."""
    spec = importlib.util.spec_from_file_location(f"before_{module.replace('/', '_')}", source / "toporlogy" / f"{module}.py")
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = m
    spec.loader.exec_module(m)
    return m


def read_and_seen(files: ModuleType, cad: ModuleType, path: Path) -> tuple[float, str]:
    """Seconds for reading a mesh and for what :func:`cad_mesh` looks at in it, and a digest of all that came out."""
    from toporlogy.core.digest import digest
    t = time.perf_counter()
    m = files.read_mesh(path)
    m = cad.straightened(m) if hasattr(cad, "straightened") else cad._sound(m)
    area = {k: float(cad._areas(m, v).sum()) for k, v in m.facet_sets.items()}
    t = time.perf_counter() - t
    return t, digest([m.points, m.cells, {k: m.facet_sets[k] for k in sorted(m.facet_sets)}, {k: m.node_sets[k] for k in sorted(m.node_sets)}, area])


def main() -> None:
    warnings.filterwarnings("ignore")
    library, source, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from times_of_parts import picked

    from toporlogy.cad import fitting
    from toporlogy.cad.adjacency import _by_kernel, _places
    from toporlogy.cad.files import read_cad
    from toporlogy.cad.model import ANALYTIC
    from toporlogy.fem.mesh import cad, files, locate
    from toporlogy.workflow.meshing import mesh_part
    fit0, loc0, files0, cad0 = (old(source, k) for k in ("cad/fitting", "fem/mesh/locate", "fem/mesh/files", "fem/mesh/cad"))
    faces: dict = {"faces": 0, "before": 0.0, "after": 0.0, "kinds": {}, "different kinds": 0, "largest difference": 0.0}
    cells: list = []
    meshes: list = []
    rng = np.random.default_rng(15)
    for n, name in picked(60):
        a = read_cad(library / name)
        for p in a.parts.values():
            free = [f for f in p.faces if f.kind not in ANALYTIC]
            for f in (free if len(free) <= 6 else [free[i] for i in rng.choice(len(free), 6, replace=False)]):
                P = _places(p, f.id, 200)
                if len(P) < 12 or faces["faces"] >= 100:
                    continue
                N, tol = _by_kernel(p, f.id, P).normal, 1e-6 * math.sqrt(f.area)
                t = time.perf_counter()
                q = fit0.recognised(P, N, tol)
                faces["before"] += time.perf_counter() - t
                t = time.perf_counter()
                r = fitting.recognised(P, N, tol)
                faces["after"] += time.perf_counter() - t
                k = "none" if r is None else r.form.kind
                faces["faces"] += 1
                faces["kinds"][k] = faces["kinds"].get(k, 0) + 1
                if (q is None) != (r is None) or (q is not None and r is not None and q.form.kind != r.form.kind):
                    faces["different kinds"] += 1
                elif q is not None and r is not None:
                    size = float(np.abs(P - P.mean(0)).max())
                    d = [(getattr(q.form, w) or 0.0) - (getattr(r.form, w) or 0.0) for w in ("radius", "minor", "angle")]
                    faces["largest difference"] = max(faces["largest difference"], *(abs(v) / size for v in d))
        part = max((p for p in a.parts.values() if p.solids), key=lambda p: p.volume, default=None)
        if part is not None and len(cells) < 10 and n >= 10:
            h = (part.volume / (0.12 * 3000)) ** (1 / 3)
            try:
                m, two = (mesh_part(part, s * h).mesh for s in (1.0, 1.5))
            except Exception as e:                                                     # noqa: BLE001 - another part will do
                print(name, type(e).__name__, flush=True)
                continue
            if m.n_cells > MOST:
                print(name, m.n_cells, "cells: left out", flush=True)
                continue
            X = np.concatenate([two.points, two.points[two.cells].mean(axis=1), m.points[m.cells].mean(axis=1)])
            t = time.perf_counter()
            q = loc0.locate(m, X)
            before = time.perf_counter() - t
            t = time.perf_counter()
            r = locate.locate(m, X)
            both = (q.cell == r.cell) & (r.cell >= 0)
            cells.append({"part": name, "cells": m.n_cells, "points": len(X), "before": before, "after": time.perf_counter() - t,
                          "other cells": int((q.cell != r.cell).sum()), "other states": int((q.status != r.status).sum()),
                          "other hits": int((q.n_hits != r.n_hits).sum()), "largest difference": float(np.abs(q.xi[both] - r.xi[both]).max())})
            print(cells[-1], flush=True)
            with tempfile.TemporaryDirectory() as d:
                files.write_mesh(Path(d) / "part.msh", m)
                (before, one), (after, other) = (read_and_seen(a, b, Path(d) / "part.msh") for a, b in ((files0, cad0), (files, cad)))
            meshes.append({"part": name, "faces": len(part.faces), "cells": m.n_cells, "before": before, "after": after, "same": one == other})
            print(meshes[-1], flush=True)
    print(faces, flush=True)
    out.write_text(json.dumps({"forms": faces, "points": cells, "meshes": meshes}, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
