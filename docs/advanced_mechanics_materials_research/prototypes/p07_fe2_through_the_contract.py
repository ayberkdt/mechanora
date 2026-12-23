"""P07: does computational homogenisation (FE2) fit behind the constitutive contract, and what does it cost?

Isolated prototype. ``RVEModel`` is a small-strain model of the contract whose stress update solves a periodic
micro problem (2-D plane strain, a cell with a hole in a J2 matrix) with toporlogy's own HistoryProblem kernels; its
state holds the micro displacement and the micro internal variables. The macro solver is HistoryProblem, unchanged.

    u = E x + v, v periodic:   T^T f_int(u) = 0,   S = 1/|Y| int s dV,
    CC = 1/|Y| [ X^T K X - X^T K T (T^T K T)^-1 T^T K X ]        X: nodal field of a unit macro strain

Checks: elastic limit against homogenize_mesh_elasticity, Hill-Mandel power equality, CC against finite differences,
a cell without a hole against the material point, macro Newton iterations; then the wall time per macro point.

Usage: python p07_fe2_through_the_contract.py [--json results/p07.json]
"""

from __future__ import annotations

import argparse
import json
import time
from collections.abc import Mapping
from typing import Any

import numpy as np
import scipy.sparse as sp
from p01_constitutive_conformance import G, K, SY
from p04_newton_robustness import Guarded

from toporlogy.core.constitutive import Kinematics, MaterialRequest, MaterialResponse, ReturnMappingFailure, TimeStep
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.elements import D_plane_strain
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.homogenization import homogenize_mesh_elasticity
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import Mesh, rectangle


def cell_mesh(n: int, radius: float) -> Mesh:
    m = rectangle(n, n)
    c = m.points[m.cells].mean(1) - 0.5
    keep = np.hypot(c[:, 0], c[:, 1]) > radius
    used, inv = np.unique(m.cells[keep], return_inverse=True)
    return Mesh(m.points[used], inv.reshape(-1, 4), "Q4")


class RVEModel:
    """Small-strain contract model backed by a periodic micro problem (one factorised cell per call and point)."""

    name, kinematics, conservative, physical = "rve", "small", False, True

    def __init__(self, mesh: Mesh, matrix: Any, tol: float = 1e-9) -> None:
        self.matrix, self.tol, self.mesh = matrix, tol, mesh
        self.micro = HistoryProblem(mesh, matrix)
        self.np_ = self.micro.ne * self.micro.nq
        P = mesh.points
        n = int(round(1.0 / np.diff(np.unique(np.round(P[:, 0], 9))).min()))
        ij = np.round(P * n).astype(int) % n
        key = ij[:, 0] * n + ij[:, 1]
        _, master = np.unique(key, return_inverse=True)
        nm = int(master.max()) + 1
        rows, cols = np.arange(2 * len(P)), (2 * master[:, None] + np.arange(2)).ravel()
        TT = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(2 * len(P), 2 * nm))
        self.T = TT[:, 2:]  # one node held: no translation
        X = np.zeros((2 * len(P), 3))
        X[0::2, 0], X[1::2, 1] = P[:, 0], P[:, 1]
        X[0::2, 2], X[1::2, 2] = 0.5 * P[:, 1], 0.5 * P[:, 0]
        self.X = X
        self.fields = tuple(matrix.state_fields)
        self.state_fields = ("micro_v", "macro_e", *(f"micro_{f}" for f in self.fields))
        self.iterations = 0
        self.solves = 0

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        s = {"micro_v": np.zeros((n, self.T.shape[1])), "macro_e": np.zeros((n, 3))}
        for f, v in self.matrix.initial_state(self.np_).items():
            s[f"micro_{f}"] = np.broadcast_to(v, (n, *v.shape)).copy()
        return s

    def _point(self, e: np.ndarray, st: dict[str, np.ndarray], step: TimeStep | None) -> tuple[Any, ...]:
        p = self.micro
        p.store.restore({f: st[f"micro_{f}"] for f in self.fields})

        def state(v: np.ndarray, e: np.ndarray) -> tuple[Any, np.ndarray, Any, np.ndarray]:
            u = self.X @ e + self.T @ v
            r = p._evaluate(u, step)
            fint, Ke = p._internal(r, u)
            return r, fint, p.pattern.assemble(Ke).tocsc(), self.T.T @ fint

        # tangent predictor from the committed macro strain, then Newton with backtracking on the residual norm (P04)
        r, fint, K, res = state(st["micro_v"], st["macro_e"])
        lu = Factorization((self.T.T @ K @ self.T).tocsc(), "general")
        v = st["micro_v"] - lu.solve(res + self.T.T @ (K @ (self.X @ (e - st["macro_e"]))))
        r, fint, K, res = state(v, e)
        for _ in range(40):
            lu = Factorization((self.T.T @ K @ self.T).tocsc(), "general")
            self.iterations += 1
            if np.abs(res).max() <= self.tol * max(np.abs(fint).max(), 1e-300):
                break
            d, a, n0 = lu.solve(res), 1.0, np.linalg.norm(res)
            while True:
                q = state(v - a * d, e)
                if np.linalg.norm(q[3]) <= (1 - 1e-4 * a) * n0 or a < 1e-3:
                    break
                a *= 0.5
            v, (r, fint, K, res) = v - a * d, q
        else:
            raise ReturnMappingFailure("micro problem did not converge")
        KX = K @ self.X
        S = np.einsum("eqk,eq->k", r.stress.reshape(p.ne, p.nq, 3), p.dV)  # |Y| = 1
        R = self.T.T @ KX
        CC = self.X.T @ KX - R.T @ np.column_stack([lu.solve(R[:, j]) for j in range(3)])
        return S, CC, v, r

    def evaluate(
        self,
        kin: Kinematics,
        params: Mapping[str, Any] | None,
        committed: Mapping[str, np.ndarray],
        request: MaterialRequest,
    ) -> MaterialResponse:
        S, C = np.zeros((kin.n, 3)), np.zeros((kin.n, 3, 3))
        new = {k: np.array(v, copy=True) for k, v in committed.items()}
        for i in range(kin.n):
            H = kin.grad[i]
            e = np.array([H[0, 0], H[1, 1], H[0, 1] + H[1, 0]])
            S[i], C[i], new["micro_v"][i], r = self._point(
                e, {k: np.asarray(v[i]) for k, v in committed.items()}, request.step
            )
            new["macro_e"][i] = e
            for f in self.fields:
                new[f"micro_{f}"][i] = r.trial_state[f]
            self.solves += 1
        return MaterialResponse(S, C, None, new, None)


def H_of(e: np.ndarray) -> np.ndarray:
    return np.array([[[e[0], 0.5 * e[2]], [0.5 * e[2], e[1]]]])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    out: dict[str, Any] = {}
    J2 = PhysicalJ2(K, G, SY, hardening=2e9)
    req = MaterialRequest()
    small = lambda e: Kinematics(H_of(e), "small", "strain")  # noqa: E731
    # 1. elastic limit
    mesh = cell_mesh(20, 0.3)
    m = RVEModel(mesh, J2)
    r = m.evaluate(small(np.zeros(3)), None, m.initial_state(1), req)
    E, nu = 9 * K * G / (3 * K + G), (3 * K - 2 * G) / (2 * (3 * K + G))
    whole = rectangle(20, 20)  # the routine wants a full cell: hole at 1e-12 E
    cc = whole.points[whole.cells].mean(1) - 0.5
    ref = homogenize_mesh_elasticity(
        whole, D_plane_strain(nu), np.eye(2), E=np.where(np.hypot(cc[:, 0], cc[:, 1]) > 0.3, E, 1e-12 * E)
    )
    Cref = np.asarray(getattr(ref, "C", getattr(ref, "stiffness", None)), float)
    out["elastic_limit_rel"] = float(np.abs(r.tangent[0] - Cref).max() / np.abs(Cref).max())
    # 2. a cell without a hole is the material point
    full = RVEModel(cell_mesh(4, 0.0), J2)
    e = np.array([0.006, -0.002, 0.004])
    q, p = (
        full.evaluate(small(e), None, full.initial_state(1), req),
        J2.evaluate(small(e), None, J2.initial_state(1), req),
    )
    out["solid_cell_rel"] = float(np.abs(q.stress - p.stress).max() / np.abs(p.stress).max())
    # 3. Hill-Mandel and the consistent tangent on a plastic, non-proportional path
    st, hm = m.initial_state(1), 0.0
    e0, s0 = np.zeros(3), None
    way = [np.array([0.004, 0, 0]), np.array([0.004, 0, 0.004]), np.array([0.004, 0.003, 0.004])]
    for e in way:
        r = m.evaluate(small(e), None, st, req)
        u = m.X @ e + m.T @ r.trial_state["micro_v"][0]
        eps = np.einsum("eqkj,ej->eqk", m.micro.B, u[m.micro.cell_dofs])
        rr = m._point(e, {k: v[0] for k, v in st.items()}, None)[3]
        sig = rr.stress.reshape(m.micro.ne, m.micro.nq, 3)
        if s0 is None:
            eps_prev = np.zeros_like(eps)
            s0 = np.zeros_like(sig)
        micro = float(np.einsum("eqk,eqk,eq->", sig, eps - eps_prev, m.micro.dV))
        hm = max(hm, abs(float(r.stress[0] @ (e - e0)) - micro) / abs(micro))
        e0, eps_prev, st = e, eps, r.trial_state
    out["hill_mandel_rel"] = hm
    e = way[-1] + np.array([0.0005, 0.0005, -0.0005])
    r = m.evaluate(small(e), None, st, req)
    num = np.zeros((3, 3))
    for j in range(3):
        d = np.zeros(3)
        d[j] = 1e-7
        num[:, j] = (
            m.evaluate(small(e + d), None, st, req).stress[0] - m.evaluate(small(e - d), None, st, req).stress[0]
        ) / 2e-7
    out["tangent_rel"] = float(np.linalg.norm(r.tangent[0] - num) / np.linalg.norm(num))
    # 4. a macro problem: 4 x 2 cells, 32 macro points, tip displacement in 6 steps. HistoryProblem with the predictor
    #    of P04; the loop as it is rejects the first step (checked below)
    macro_mesh = rectangle(4, 2, 4.0, 2.0)
    macro = Guarded(macro_mesh, m)
    macro.search = True
    X = macro_mesh.points
    left, right = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 4 - 1e-9)
    pd = np.concatenate([2 * left, 2 * left + 1, 2 * right + 1])
    m.iterations = m.solves = 0
    its = []
    t0 = time.perf_counter()
    for k in range(1, 7):
        pv = np.concatenate([np.zeros(2 * len(left)), np.full(len(right), 0.004 * k)])
        its.append(macro.solve_step(TimeStep(k - 1.0, 1.0), pd, pv, tol=1e-7))
    wall = time.perf_counter() - t0
    solves, micro_its = m.solves, m.iterations
    try:
        n_plain: Any = int(
            HistoryProblem(macro_mesh, m)
            .step(
                TimeStep(0.0, 1.0),
                prescribed=(pd, np.concatenate([np.zeros(2 * len(left)), np.full(len(right), 0.004)])),
                tol=1e-7,
                max_iter=12,
            )
            .iterations
        )
    except ArithmeticError as e:
        n_plain = f"rejected: {str(e)[:80]}"
    peeq = np.asarray(macro.store.committed["micro_alpha"])
    out["macro"] = {
        "macro_points": 32,
        "macro_iterations": its,
        "micro_solves": solves,
        "micro_newton_iterations": micro_its,
        "library_loop_first_step": n_plain,
        "wall_s": wall,
        "share_of_macro_points_with_plastic_matrix": float((peeq.max(1) > 0).mean()),
    }
    # 5. cost of one micro solve (one Newton iteration with factorisation and tangent) against the cell size
    out["cost"] = []
    for n in (10, 20, 40, 80):
        mm = RVEModel(cell_mesh(n, 0.3), J2)
        s0 = mm.initial_state(1)
        mm.evaluate(small(way[0]), None, s0, req)
        mm.iterations = 0
        t0 = time.perf_counter()
        for _ in range(3):
            mm.evaluate(small(way[0]), None, s0, req)
        dt = time.perf_counter() - t0
        t0 = time.perf_counter()
        for _ in range(200):
            J2.evaluate(
                Kinematics(np.repeat(H_of(way[0]), 1000, 0), "small", "strain"), None, J2.initial_state(1000), req
            )
        tp = (time.perf_counter() - t0) / 2e5
        out["cost"].append(
            {
                "n": n,
                "micro_dofs": int(mm.T.shape[1]),
                "newton_iterations": mm.iterations / 3,
                "ms_per_macro_point": 1e3 * dt / 3,
                "ms_per_micro_iteration": 1e3 * dt / mm.iterations,
                "ratio_to_material_point": dt / 3 / tp,
            }
        )
    for k, v in out.items():
        print(k, v if k != "cost" else "")
    for c in out["cost"]:
        print("   ", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in c.items()})
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
