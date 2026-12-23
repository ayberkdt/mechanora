"""P11: a performance baseline with the bottlenecks measured separately (one thread, this container, no GPU).

Isolated prototype (public API plus one private assembly helper). Every case runs in its own process; peak memory is the
maximum resident set of that process.

    elastic    H8 cantilever on the grid, random-free design (rho = 0.3 ... 1): direct solver and multigrid (CPU)
    material   constitutive throughput of the contract models, stress and tangent
    newton     history problem, J2 bar, two steps with the predictor of p04 (the library loop rejects the second step on
               these meshes): share of material, linear solution and the rest (kinematics, assembly) in the wall time
    mesh       general mesh, H8 and T10, linear solve
    product    element tangent K_e = sum_q B^T C B w: the four-operand einsum of HistoryProblem._internal against two
               batched matrix products (same numbers)

Usage: python p11_scaling_baseline.py [--json results/p11.json] [--big]
"""

from __future__ import annotations

import argparse
import json
import platform
import resource
import subprocess
import sys
import time
from typing import Any

import numpy as np


def peak_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def elastic(shape: tuple[int, int, int], solver: str) -> dict[str, Any]:
    import torch

    from toporlogy.core.domain import Domain
    from toporlogy.fem.elastic import Elasticity
    from toporlogy.fem.elastic_gmg import ElasticityGMG

    torch.set_num_threads(1)
    d = Domain(shape, 1.0)
    X = np.asarray(d.node_coords())
    fixed = np.concatenate([3 * np.flatnonzero(X[:, 0] < 1e-9) + k for k in range(3)])
    load = np.flatnonzero((X[:, 0] > shape[0] - 1e-9) & (X[:, 2] < 1e-9))
    F = np.zeros((d.ndof, 1))
    F[3 * load + 2, 0] = -1.0 / len(load)
    base = peak_mb()
    t0 = time.perf_counter()
    ph = Elasticity(d, fixed) if solver == "direct" else ElasticityGMG(d, fixed, direct_below=0, device="cpu", tol=1e-8)
    t1 = time.perf_counter()
    c = (np.indices(shape).sum(0) % 7 / 10 + 0.3).reshape(-1)  # moduli 0.3 ... 0.9
    E = torch.tensor(c**3, dtype=torch.float64, requires_grad=True)
    u = ph.solve(E, F)
    t2 = time.perf_counter()
    J = (u * torch.as_tensor(F)).sum()
    J.backward()
    t3 = time.perf_counter()
    r: dict[str, Any] = {
        "dof": int(d.ndof),
        "cells": int(d.n_active),
        "setup_s": t1 - t0,
        "solve_s": t2 - t1,
        "gradient_s": t3 - t2,
        "compliance": float(J.detach()),
        "peak_MB": peak_mb(),
        "import_MB": base,
    }
    if solver == "gmg":
        r |= {"cg_iterations": int(ph.last_iters), "fallbacks": int(ph.n_fallbacks)}
    return r


def material(n: int = 20000) -> dict[str, Any]:
    from p01_constitutive_conformance import grad_of, models

    from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep

    out: dict[str, Any] = {"points": n}
    rng = np.random.default_rng(0)
    for name, (m, amp, T, _) in models().items():
        e = rng.normal(size=(200, 3, 3))
        e = 0.5 * (e + np.swapaxes(e, 1, 2))
        e *= (0.5 * amp / np.linalg.norm(e, axis=(1, 2)))[:, None, None]
        g = np.tile(np.array([grad_of(m, x) for x in e]), (n // 200, 1, 1))
        best = np.inf
        for _ in range(3):
            t0 = time.perf_counter()
            try:
                m.evaluate(
                    Kinematics(g, m.kinematics),
                    None,
                    m.initial_state(n) if hasattr(m, "initial_state") else {},
                    MaterialRequest(tangent=True, step=TimeStep(0.0, T or 1.0)),
                )
            except Exception as err:  # noqa: BLE001 - a refused state is a result here
                out[name] = f"refused ({type(err).__name__})"
                break
            best = min(best, time.perf_counter() - t0)
        else:
            out[name] = 1e6 * best / n
    return out


def newton(n: int) -> dict[str, Any]:
    from p01_constitutive_conformance import G, K, SY

    from toporlogy.core.constitutive import TimeStep
    from toporlogy.core.viscoplastic import PhysicalJ2
    from toporlogy.fem.mesh.mesh import box
    from p04_newton_robustness import Guarded

    mesh = box(4 * n, n, n, 4.0, 1.0, 1.0)
    pb = Guarded(mesh, PhysicalJ2(K, G, SY, hardening=2e9))
    X = mesh.points
    a, b = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 4 - 1e-9)
    dofs = np.concatenate([3 * a, 3 * a + 1, 3 * a + 2, 3 * b])
    clock = {"material": 0.0, "linear_solution": 0.0}
    ev = pb.model.evaluate

    def timed(*x: Any, **k: Any) -> Any:
        t0 = time.perf_counter()
        r = ev(*x, **k)
        clock["material"] += time.perf_counter() - t0
        return r

    pb.model.evaluate = timed  # type: ignore[method-assign]
    import p04_newton_robustness as Q

    F0 = Q.Factorization

    class TimedFactorization(F0):  # type: ignore[misc, valid-type]
        def __init__(self, *x: Any, **k: Any) -> None:
            t0 = time.perf_counter()
            super().__init__(*x, **k)
            clock["linear_solution"] += time.perf_counter() - t0

        def solve(self, *x: Any, **k: Any) -> Any:
            t0 = time.perf_counter()
            r = super().solve(*x, **k)
            clock["linear_solution"] += time.perf_counter() - t0
            return r

    Q.Factorization = TimedFactorization  # type: ignore[misc]
    t0 = time.perf_counter()
    its = 0
    for k, s in enumerate((0.002, 0.004)):
        its += pb.solve_step(
            TimeStep(k * 1.0, 1.0), dofs, np.concatenate([np.zeros(3 * len(a)), np.full(len(b), 4 * s)])
        )
    wall = time.perf_counter() - t0
    return {
        "dof": int(3 * len(X)),
        "points": int(len(mesh.cells) * 8),
        "newton_iterations": its,
        "wall_s": wall,
        "share": {k: v / wall for k, v in clock.items()} | {"rest": 1 - sum(clock.values()) / wall},
        "peak_MB": peak_mb(),
    }


def mesh_solve(element: str, n: int) -> dict[str, Any]:
    from toporlogy.fem.elements import D_iso
    from toporlogy.fem.mesh.mesh import box
    from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem

    t0 = time.perf_counter()
    m = box(3 * n, n, n, 3.0, 1.0, 1.0, element)
    t1 = time.perf_counter()
    pb = ElasticProblem(m, D_iso(0.3))
    _ = pb.K
    t2 = time.perf_counter()
    X = m.points
    a, b = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 3 - 1e-9)
    f = np.zeros(3 * len(X))
    f[3 * b + 2] = -1.0 / len(b)
    s = pb.solve(f, Dirichlet([(3 * a + k, 0.0) for k in range(3)]))
    t3 = time.perf_counter()
    return {
        "dof": int(3 * len(X)),
        "mesh_s": t1 - t0,
        "assembly_s": t2 - t1,
        "solve_s": t3 - t2,
        "work": float(f @ np.asarray(s.u).ravel()),
        "peak_MB": peak_mb(),
    }


def product() -> dict[str, Any]:
    rng = np.random.default_rng(0)
    out = {}
    for name, (ne, nq, k, nl) in {
        "H8": (2000, 8, 6, 24),
        "T10": (2000, 4, 6, 30),
        "Q9 plane": (4000, 9, 3, 18),
    }.items():
        B, C, w = rng.normal(size=(ne, nq, k, nl)), rng.normal(size=(ne, nq, k, k)), rng.uniform(1, 2, (ne, nq))
        t = []
        for fn in (
            lambda B=B, C=C, w=w: np.einsum("eqki,eqkl,eqlj,eq->eij", B, C, B, w),
            lambda B=B, C=C, w=w, s=(ne, nq * k, nl): (
                np.swapaxes(B.reshape(s), 1, 2) @ ((C * w[..., None, None]) @ B).reshape(s)
            ),
        ):
            b = []
            for _ in range(3):
                t0 = time.perf_counter()
                r = fn()
                b.append(time.perf_counter() - t0)
            t.append((min(b), r))
        out[name] = {
            "einsum_us_per_cell": 1e6 * t[0][0] / ne,
            "products_us_per_cell": 1e6 * t[1][0] / ne,
            "speed_up": t[0][0] / t[1][0],
            "max_rel_difference": float(np.abs(t[0][1] - t[1][1]).max() / np.abs(t[0][1]).max()),
        }
    return out


CASES = {
    "grid direct 1e4": "elastic((30, 10, 10), 'direct')",
    "grid direct 1e5": "elastic((64, 22, 22), 'direct')",
    "grid multigrid 1e4": "elastic((32, 8, 8), 'gmg')",
    "grid multigrid 1e5": "elastic((64, 16, 16), 'gmg')",
    "materials": "material()",
    "newton J2 1e4": "newton(8)",
    "newton J2 5e4": "newton(14)",
    "mesh H8 1e4": "mesh_solve('H8', 10)",
    "mesh H8 5e4": "mesh_solve('H8', 17)",
    "mesh T10 2e4": "mesh_solve('T10', 6)",
    "product": "product()",
}
BIG = {"grid multigrid 1e6": "elastic((160, 48, 48), 'gmg')"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    ap.add_argument("--big", action="store_true")
    ap.add_argument("--case", default="")
    ap.add_argument("--limit", type=float, default=900.0)
    a = ap.parse_args()
    if a.case:
        print(json.dumps(eval(({**CASES, **BIG})[a.case])))  # noqa: S307 - own literals
        return 0
    out: dict[str, Any] = {
        "machine": {
            "processor": platform.processor() or platform.machine(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "threads": 1,
        },
        "cases": {},
    }
    for name in {**CASES, **(BIG if a.big else {})}:
        t0 = time.perf_counter()
        try:
            p = subprocess.run(  # noqa: S603
                [sys.executable, __file__, "--case", name], capture_output=True, text=True, timeout=a.limit
            )
            r = (
                json.loads(p.stdout.strip().splitlines()[-1])
                if p.returncode == 0 and p.stdout.strip()
                else {"failed": p.stderr.strip()[-300:]}
            )
        except subprocess.TimeoutExpired:
            r = {"failed": f"no result after {a.limit:.0f} s"}
        r["process_s"] = time.perf_counter() - t0
        out["cases"][name] = r
        print(name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
