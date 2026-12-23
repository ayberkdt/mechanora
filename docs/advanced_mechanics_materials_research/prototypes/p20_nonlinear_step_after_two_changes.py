"""P20: the nonlinear step of the general mesh with the two changes proposed in WP11-T1 and WP17-T5, end to end.

Isolated prototype; the library is not changed. Problem of P11 ("newton J2"): clamped J2 bar, two steps to 0.2 % and
0.4 %. change 1  element products in two steps instead of one four-operand einsum change 2  nested dissection from the
node coordinates + the repository's SupernodalCholesky for the symmetric tangent (falls back to LU in the same order
when a pivot is not positive) Everything else (material, residual, tolerances, predictor of P04) is the same. The
small problem runs both ways and the displacements are compared; the reference time of the larger one is the P11 run
of the same evening on the same machine.

Usage: OMP_NUM_THREADS=1 python p20_nonlinear_step_after_two_changes.py [--big] [--json results/p20.json]
"""

from __future__ import annotations

import argparse
import json
import resource
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import box
from toporlogy.solvers.supernodal import CholeskyPivotError, SupernodalCholesky

import p04_newton_robustness as q
from p01_constitutive_conformance import SY, G, K
from p19_remaining_bottlenecks import geometric_dissection, product2


class Fast(q.Guarded):
    """Small strain only (the finite-strain branch keeps the library's code)."""

    def _internal(self, r: Any, u: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        assert self.measure == "small"
        sig = r.stress.reshape(self.ne, self.nq, self.k)
        fe = np.matmul(self.B.transpose(0, 1, 3, 2), (sig * self.dV[..., None])[..., None])[..., 0].sum(1)
        f = np.bincount(self.cell_dofs.ravel(), fe.ravel(), self.ndof)
        return f, product2(self.B, r.tangent.reshape(self.ne, self.nq, self.k, self.k), self.dV)


class Dissected:
    """Drop-in for Factorization: the elimination order is computed once per set of free unknowns."""

    kept: dict[int, SupernodalCholesky] = {}
    order: dict[int, np.ndarray] = {}
    mesh: Any = None
    pd: np.ndarray
    n_lu = 0

    def __init__(self, A: sp.csr_matrix, structure: str = "general") -> None:
        n = A.shape[0]
        if n not in self.kept:
            m = self.mesh
            free = np.setdiff1d(np.arange(3 * m.n_nodes), self.pd)
            used = np.unique(free // 3)
            e = m.cells
            i, j = np.repeat(e, e.shape[1], 1).ravel(), np.tile(e, (1, e.shape[1])).ravel()
            g = sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(m.n_nodes, m.n_nodes))[used][:, used]
            pos = np.full(3 * m.n_nodes, -1)
            pos[free] = np.arange(n)
            groups = [
                pos[(3 * used[p][:, None] + np.arange(3)).ravel()] for p in geometric_dissection(m.points[used], g)
            ]
            groups = [v[v >= 0] for v in groups]
            self.order[n] = np.concatenate(groups)
            self.kept[n] = SupernodalCholesky(self.order[n], np.array([len(v) for v in groups]))
        self.solver, self.lu = self.kept[n], None
        try:
            self.solver.factor(sp.triu(A, format="csr"))
        except CholeskyPivotError:
            o = self.order[n]
            self.lu = spla.splu(A[o][:, o].tocsc(), permc_spec="NATURAL")
            Dissected.n_lu += 1

    def solve(self, b: np.ndarray) -> np.ndarray:
        if self.lu is None:
            return np.asarray(self.solver.solve(b))
        x, o = np.empty_like(b), self.order[len(b)]
        x[o] = self.lu.solve(b[o])
        return x


def run(n: int, fast: bool) -> dict[str, Any]:
    mesh = box(4 * n, n, n, 4.0, 1.0, 1.0)
    X = mesh.points
    a, b = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 4 - 1e-9)
    pd = np.concatenate([3 * a, 3 * a + 1, 3 * a + 2, 3 * b])
    Dissected.mesh, Dissected.pd, Dissected.kept, Dissected.order, Dissected.n_lu = mesh, pd, {}, {}, 0
    q.Factorization = Dissected if fast else Factorization  # type: ignore[misc]
    pb = (Fast if fast else q.Guarded)(mesh, PhysicalJ2(K, G, SY, hardening=2e9))
    t0, its = time.perf_counter(), []
    for k, s in enumerate((0.002, 0.004)):
        its.append(
            pb.solve_step(TimeStep(k * 1.0, 1.0), pd, np.concatenate([np.zeros(3 * len(a)), np.full(len(b), 4 * s)]))
        )
    wall = time.perf_counter() - t0
    r = pb._evaluate(pb.u, TimeStep(2.0, 1.0))
    force = float(pb._internal(r, pb.u)[0][3 * b].sum())
    return {
        "dof": int(pb.ndof),
        "iterations": its,
        "wall_s": wall,
        "end_force_N": force,
        "lu_fallbacks": Dissected.n_lu,
        "u": pb.u,
        "peak_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--big", action="store_true")
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    f8 = run(8, True)
    s8 = run(8, False)
    du = float(np.abs(f8["u"] - s8["u"]).max() / np.abs(s8["u"]).max())
    print(
        f"{s8['dof']} dof: today {s8['wall_s']:.1f} s, with both changes {f8['wall_s']:.2f} s "
        f"({s8['wall_s'] / f8['wall_s']:.0f} times); "
        f"iterations {s8['iterations']} | {f8['iterations']}, displacement difference {du:.1e}, end force difference "
        f"{abs(f8['end_force_N'] / s8['end_force_N'] - 1):.1e}"
    )
    out = {
        "small": {
            "today": {k: v for k, v in s8.items() if k != "u"},
            "changed": {k: v for k, v in f8.items() if k != "u"},
            "displacement_difference": du,
        }
    }
    ref = json.loads((Path(__file__).parent / "results" / "p11_scaling_baseline.json").read_text(encoding="utf-8"))[
        "cases"
    ]["newton J2 5e4"]
    m = run(14, True)
    print(
        f"{m['dof']} dof: P11 {ref['wall_s']:.1f} s ({ref['newton_iterations']} its), with both changes "
        f"{m['wall_s']:.1f} s ({ref['wall_s'] / m['wall_s']:.0f} times, "
        f"{sum(m['iterations'])} its), LU fallbacks {m['lu_fallbacks']}, peak {m['peak_MB']:.0f} MB"
    )
    out["medium"] = {"p11_wall_s": ref["wall_s"], "changed": {k: v for k, v in m.items() if k != "u"}}
    if a.big:
        g = run(20, True)
        print(
            f"{g['dof']} dof: {g['wall_s']:.1f} s, iterations {g['iterations']}, LU fallbacks "
            f"{g['lu_fallbacks']}, peak {g['peak_MB']:.0f} MB"
        )
        out["large"] = {"changed": {k: v for k, v in g.items() if k != "u"}}
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
