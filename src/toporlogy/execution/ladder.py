"""What a solution costs from a thousand to a million unknowns: ``python -m toporlogy bench --ladder 1e3 1e4 1e5 1e6``.

**The problem** is the same on every step: a block 2 × 1 × 1, held at one end and pulled aside at the other, with
sixteen cubes in it that are ``contrast`` (1000) times as stiff. The faces of the cubes lie on faces of cells on every
mesh, so finer meshes are nearer to one answer. The number that is asked for is the work of the load. H8 with cells of
1/(2k) and T10 with cells of 1/k have the same unknowns.

**The measure is equal accuracy.** A solver may stop when the number is right to ``tolerance`` (1e-8, relative) for its
mesh; what is left is checked against a solution of the same process that is 1e3 times as exact, and a step that misses
is marked. Times are for one process: making the model, setting up (matrix and factors, or the levels of the multigrid
cycle), the first load, a second load that differs by 1 % (cold), and the same from the first solution (warm). A direct
solver has no warm start. Peak memory is that of a process that did nothing else.

**What does not finish is written down.** A step that needs more memory than ``memory`` or more time than ``timeout``
has a status that says so. Nothing is extrapolated to sizes that did not run.
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import time
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.execution.record import environment, peak_memory
from toporlogy.fem.mesh.constraints import Reduction
from toporlogy.fem.mesh.iterative import MeshMultigrid
from toporlogy.fem.mesh.matrix_free import CellStiffness
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.solvers.amg import IterationError

__all__ = ["COLUMNS", "ladder_table", "run_ladder", "run_step", "steps_for", "write_ladder"]

COLUMNS = ("element", "method", "unknowns", "cells", "status", "model_s", "setup_s", "first_s", "iterations",
           "second_s", "second_iterations", "warm_s", "warm_iterations", "peak_gb", "work", "error_of_work", "residual",
           "modes_s", "frequency", "modes_status")
_CUBES = 4                                                                          # cubes and gaps along a side of 1


def unknowns_of(k: int, element: str) -> int:
    """Without the held end."""
    n = k if element == "H8" else 2 * k
    return 3 * (2 * n) * (n + 1) ** 2


def steps_for(wanted: Sequence[float], element: str) -> list[int]:
    """Cells along the side of 1 for about so many unknowns; multiples of four."""
    ks = _CUBES * np.arange(1, 80)
    n = np.array([unknowns_of(int(k), element) for k in ks])
    return list(dict.fromkeys(int(ks[np.argmin(np.abs(np.log(n / float(w))))]) for w in wanted))


def model_of(k: int, element: str, contrast: float) -> ElasticModel:
    """Module notes: the block with its cubes, two load cases."""
    from dataclasses import replace
    mesh = box(2 * k, k, k, 2.0, 1.0, 1.0, element)
    cube = np.floor(mesh.cell_centroids() * _CUBES).astype(int)
    stiff = (cube % 2 == 1).all(axis=1)                                                # 4 x 2 x 2 cubes of side 1/4
    mesh = replace(mesh, cell_tags=stiff.astype(np.int64), regions={"soft": 0, "stiff": 1})
    m = ElasticModel(mesh, {"soft": Elastic(1.0, 0.3, rho=1.0), "stiff": Elastic(contrast, 0.3, rho=1.0)}).fix("left")
    m.traction("right", [0.0, 0.0, -1.0], case="first")
    return m.traction("right", lambda x: np.column_stack([0 * x[:, 0], 0 * x[:, 0], -1.0 - 0.01 * x[:, 1]]),
                      case="second")


def _step(job: Mapping[str, Any]) -> dict[str, Any]:
    """One step in this process."""
    if job["memory"]:
        import resource
        most = int(job["memory"] * 1e9)
        resource.setrlimit(resource.RLIMIT_DATA, (most, most))
    t = [time.perf_counter()]

    def lap() -> float:
        t.append(time.perf_counter())
        return t[-1] - t[-2]
    m = model_of(job["k"], job["element"], job["contrast"])
    names, F = m.loads()
    red = m.reduce(names)
    f = red.reduce_load(m.springs_together() if m.springs_K else _nothing(m.n_total), F)
    out: dict[str, Any] = {**job, "unknowns": len(red.masters), "cells": m.mesh.n_cells, "status": "ok",
                           "model_s": lap()}
    a, b = f[:, :1], f[:, 1:]
    if job["method"] == "iterative":
        # half of the digits: the error of the work is the square of that of the energy norm
        rtol = float(np.sqrt(job["tolerance"])) * 0.3
        s = MeshMultigrid(m.mesh, CellStiffness(m), red.masters, m._following(red), m._rigid(), red.T) if \
            m.mesh.ref.degree > 1 else MeshMultigrid(m.mesh, _alone(m, red), red.masters, m._following(red), m._rigid())
        out["setup_s"] = lap()
        z, r = s.solve(a, rtol)
        out.update(first_s=lap(), iterations=r.iterations, residual=r.residual)
        _, r = s.solve(b, rtol)
        out.update(second_s=lap(), second_iterations=r.iterations)
        _, r = s.solve(b, rtol, start=z)
        out.update(warm_s=lap(), warm_iterations=r.iterations)
        out["peak_gb"] = (peak_memory() or 0) / 1e9
        exact, _ = s.solve(a, rtol * 1e-3, start=z)
    else:
        K = red.reduce_matrix(m.stiffness())
        fact, _ = m.factors(K, red)
        out["setup_s"] = lap()
        z = fact.solve(a).reshape(a.shape)
        out.update(first_s=lap(), residual=float(np.linalg.norm(K @ z - a) / np.linalg.norm(a)))
        fact.solve(b)
        out["second_s"] = lap()
        out["peak_gb"] = (peak_memory() or 0) / 1e9
        exact = z + fact.solve(a - K @ z).reshape(a.shape)
    out["work"] = float((a * z).sum())
    out["error_of_work"] = float(abs((a * (exact - z)).sum()) / abs((a * exact).sum()))
    if out["error_of_work"] > job["tolerance"]:
        out["status"] = "less exact than asked"
    if job["modes"]:
        lap()
        try:
            out["frequency"], out["modes_status"] = float(m.modes(job["modes"], method=job["method"])[0][0]), "ok"
        except IterationError as e:
            out["modes_status"] = str(e)
        out["modes_s"] = lap()
        out["peak_gb"] = (peak_memory() or 0) / 1e9
    return out


def _alone(m: ElasticModel, red: Reduction) -> Any:
    """The matrix of the unknowns, and no other copy of it in the memory."""
    K = red.reduce_matrix(m.stiffness())
    m.forget()
    return K


def _nothing(n: int) -> Any:
    import scipy.sparse as sp
    return sp.csr_matrix((n, n))


def run_step(k: int, element: str = "H8", method: str = "iterative", contrast: float = 1000.0, tolerance: float = 1e-8,
             modes: int = 0, memory: float | None = None, timeout: float | None = None) -> dict[str, Any]:
    """One step in a process of its own (module notes). ``memory`` in GB, ``timeout`` in seconds."""
    if element not in ("H8", "T10") or method not in ("iterative", "direct") or k < _CUBES or k % _CUBES:
        raise ValueError(f"a step has H8 or T10, iterative or direct, and a multiple of {_CUBES} cells; got {k}, "
                         f"{element!r}, {method!r}")
    if not (contrast > 0.0 and 0.0 < tolerance < 1.0):
        raise ValueError("a contrast > 0 and a tolerance between 0 and 1")
    job = {"k": int(k), "element": element, "method": method, "contrast": float(contrast),
           "tolerance": float(tolerance), "modes": int(modes), "memory": memory}
    more = {"unknowns": unknowns_of(k, element), "cells": 2 * k ** 3 * (1 if element == "H8" else 6)}
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(q for q in (str(Path(__file__).parents[2]), env.get("PYTHONPATH", "")) if q)
    try:
        r = subprocess.run([sys.executable, "-m", "toporlogy.execution.ladder", json.dumps(job)],      # noqa: S603
                           capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return {**job, **more, "status": f"no result within {timeout:g} s"}
    if r.returncode == 0 and r.stdout.strip():
        out: dict[str, Any] = json.loads(r.stdout.strip().splitlines()[-1])
        return out
    said = r.stderr.strip().splitlines()[-1:] or [f"exit code {r.returncode}"]
    lack = memory is not None and any(w in r.stderr for w in ("MemoryError", "Unable to allocate", "memory", "malloc",
                                                              "alloc")) or r.returncode in (-9, -6, 137)
    return {**job, **more, "status": (f"blocked: more than {memory:g} GB of memory" if memory else
                                      "blocked: not enough memory") if lack else f"failed: {said[0]}"}


def run_ladder(sizes: Sequence[float] = (1e3, 1e4, 1e5, 1e6), elements: Sequence[str] = ("H8", "T10"),
               methods: Sequence[str] = ("iterative", "direct"), modes: int = 0, modes_up_to: float = 2e4,
               say: Any = lambda s: None, **how: Any) -> dict[str, Any]:
    """All steps, the smallest first, and the machine. After a step that did not end with an answer the larger ones of
    the same element and method run all the same: what blocks them is told by themselves. ``modes``: so many natural
    frequencies on the steps with at most ``modes_up_to`` unknowns."""
    rows = []
    for element in elements:
        for method in methods:
            for k in steps_for(sizes, element):
                n = modes if unknowns_of(k, element) <= modes_up_to else 0
                rows.append(run_step(k, element, method, modes=n, **how))
                say(rows[-1])
    return {"schema": 1, "problem": "block 2 x 1 x 1 with 16 stiff cubes; work of the load", "dtype": "float64",
            "device": "cpu", "environment": environment(), "steps": rows}


def ladder_table(record: Mapping[str, Any]) -> tuple[list[str], list[list[str]]]:
    """Head and rows for the terminal."""
    def number(v: Any, digits: int = 3) -> str:
        return "-" if v is None else f"{v:.{digits}g}"
    head = ["cell", "method", "unknowns", "model s", "setup s", "solve s", "it.", "2nd s", "it.", "warm s", "it.",
            "peak GB", "work", "error", "modes s", "status"]
    keys = ("model_s", "setup_s", "first_s", "iterations", "second_s", "second_iterations", "warm_s", "warm_iterations",
            "peak_gb")
    return head, [[r["element"], r["method"], str(r["unknowns"]), *(number(r.get(k)) for k in keys),
                   number(r.get("work"), 9), number(r.get("error_of_work"), 2), number(r.get("modes_s")), r["status"]]
                  for r in record["steps"]]


def write_ladder(record: Mapping[str, Any], path: str | Path) -> None:
    """``.csv``: one line for each step; anything else: the whole record as JSON."""
    p = Path(path)
    if p.suffix == ".csv":
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(COLUMNS)
            w.writerows([["" if r.get(k) is None else r[k] for k in COLUMNS] for r in record["steps"]])
    else:
        p.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    print(json.dumps(_step(json.loads(sys.argv[1]))))
