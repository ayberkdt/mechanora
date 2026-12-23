"""P19: the parts that P11 did not separate: factorisation variants, tangent assembly, history storage, refinement,
output.

Isolated prototype. The matrix is an elastic-plastic J2 tangent of the bar of P04 / P11 on H8 meshes
(half of the bar yields; the displacement is prescribed, no equilibrium solve is needed).
  A  linear solution of one Newton step: (i) what HistoryProblem does today (SuperLU, COLAMD, "general"),
     (ii) the "spd" path of the general mesh without PARDISO (SuperLU, MMD on A + A^T),
     (iii) the repository's own SupernodalCholesky with a nested dissection computed here from the node coordinates
     and the sparsity pattern (the grid physics has such an order, the general mesh does not),
     (iv) the same order inside SuperLU with threshold pivoting, for tangents that are not symmetric
  B  the element products and the sparse assembly, separately
  C  bytes per material point of the committed state, for every model of the conformance suite
  D  refine_uniform (newest vertex bisection, T3), write_cells_vtu, zz_indicators
  E  the grid physics with its default direct solver and with the opt-in "cholesky" (103 155 unknowns, --big)

Usage: OMP_NUM_THREADS=1 python p19_remaining_bottlenecks.py [--big] [--json results/p19.json]
"""

from __future__ import annotations

import argparse
import json
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.domain import Domain
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.core.vtu import VTK_HEXAHEDRON, write_cells_vtu
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.mesh.adaptivity import refine_uniform, zz_indicators
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.solvers.direct import DirectSolver
from toporlogy.solvers.supernodal import SupernodalCholesky

from p01_constitutive_conformance import models


def timed(f: Any, *a: Any, **k: Any) -> tuple[Any, float]:
    t = time.perf_counter()
    r = f(*a, **k)
    return r, time.perf_counter() - t


def geometric_dissection(X: np.ndarray, G: sp.csr_matrix, leaf: int = 64) -> list[np.ndarray]:
    """Parts (leaf sets, separators) in elimination order: cut at the median coordinate of the longest axis; the
    separator is the set of nodes of the lower half with a neighbour in the upper half."""
    parts: list[np.ndarray] = []
    side = np.zeros(len(X), np.int8)
    stack: list[tuple[np.ndarray, bool]] = [(np.arange(len(X)), False)]
    while stack:
        s, emit = stack.pop()
        if emit or len(s) <= leaf:
            if len(s):
                parts.append(s)
            continue
        axis = int(np.argmax(np.ptp(X[s], axis=0)))
        c = X[s, axis]
        cut = np.median(c)
        up = c > cut
        if not up.any() or up.all():
            parts.append(s)
            continue
        side[s[up]] = 1
        low = s[~up]
        touch = np.asarray(G[low] @ side).ravel() > 0
        side[s[up]] = 0
        stack += [(low[touch], True), (s[up], False), (low[~touch], False)]
    return parts


def tangent(n: tuple[int, int, int]) -> tuple[Any, sp.csr_matrix, np.ndarray, np.ndarray, np.ndarray]:
    m = box(*n, lx=4.0)
    pb = HistoryProblem(m, PhysicalJ2(160e9, 80e9, 400e6, 2e9))
    pd = np.concatenate(
        [m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9)), m.dofs(m.nodes_where(lambda X: X[:, 0] > 4 - 1e-9))]
    )
    # an elastic-plastic state without a solve: 0.4 % stretch in half of the bar, 0.1 % in the other half
    ux = np.where(m.points[:, 0] < 2, 4e-3 * m.points[:, 0], 8e-3 + 1e-3 * (m.points[:, 0] - 2))
    u = np.zeros(pb.ndof)
    u[0::3], u[1::3], u[2::3] = ux, -0.4e-3 * m.points[:, 1], -0.4e-3 * m.points[:, 2]
    r = pb._evaluate(u, TimeStep(0.0, 1.0))
    free = np.setdiff1d(np.arange(pb.ndof), pd)
    K = pb.pattern.assemble(product2(pb.B, r.tangent.reshape(pb.ne, pb.nq, 6, 6), pb.dV)).tocsr()
    return pb, K[free][:, free].tocsr(), free, r.tangent.reshape(pb.ne, pb.nq, 6, 6), pb.dV


def product2(B: np.ndarray, C: np.ndarray, dV: np.ndarray) -> np.ndarray:
    ne, nq, k, n = B.shape
    CB = np.matmul(C, B) * dV[..., None, None]
    return np.matmul(B.reshape(ne, nq * k, n).transpose(0, 2, 1), CB.reshape(ne, nq * k, n))


def linear(n: tuple[int, int, int]) -> dict[str, Any]:
    pb, K, free, C, dV = tangent(n)
    rng = np.random.default_rng(0)
    b = K @ rng.standard_normal(len(free))
    sym = float(abs(K - K.T).max() / abs(K).max())
    out: dict[str, Any] = {"dof": len(free), "nnz": int(K.nnz), "asymmetry": sym}
    lu, t = timed(Factorization, K, "general")
    x, ts = timed(lu.solve, b)
    out["lu_colamd"] = {
        "factor_s": t,
        "solve_s": ts,
        "fill_nnz": lu.fill_nnz,
        "residual": float(np.abs(K @ x - b).max() / np.abs(b).max()),
    }
    del lu
    ch, t = timed(Factorization, K, "spd")
    x, ts = timed(ch.solve, b)
    out["superlu_symmetric"] = {
        "factor_s": t,
        "solve_s": ts,
        "fill_nnz": ch.fill_nnz,
        "residual": float(np.abs(K @ x - b).max() / np.abs(b).max()),
    }
    del ch
    X = pb.mesh.points
    used = np.unique(free // 3)
    e = pb.mesh.cells
    i = np.repeat(e, e.shape[1], 1).ravel()
    j = np.tile(e, (1, e.shape[1])).ravel()
    G = sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(len(X), len(X)))[used][:, used]
    parts, t_order = timed(geometric_dissection, X[used], G)
    pos = np.full(pb.ndof, -1)
    pos[free] = np.arange(len(free))
    groups = [pos[(3 * used[p][:, None] + np.arange(3)).ravel()] for p in parts]
    groups = [g[g >= 0] for g in groups]
    order, sizes = np.concatenate(groups), np.array([len(g) for g in groups])
    U = sp.triu(K, format="csr")
    s = SupernodalCholesky(order, sizes)
    _, t1 = timed(s.factor, U)
    _, t2 = timed(s.factor, U)
    x, ts = timed(s.solve, b)
    out["supernodal_geometric_nd"] = {
        "order_s": t_order,
        "analyse_and_factor_s": t1,
        "factor_again_s": t2,
        "solve_s": ts,
        "residual": float(np.abs(K @ x - b).max() / np.abs(b).max()),
    }
    del s
    P = K[order][:, order].tocsc()
    lu, t = timed(spla.splu, P, permc_spec="NATURAL", diag_pivot_thresh=0.1, options={"SymmetricMode": True})
    y, ts = timed(lu.solve, b[order])
    x = np.empty_like(b)
    x[order] = y
    out["lu_geometric_nd"] = {
        "factor_s": t,
        "solve_s": ts,
        "fill_nnz": int(lu.L.nnz + lu.U.nnz),
        "residual": float(np.abs(K @ x - b).max() / np.abs(b).max()),
    }
    del lu
    old = "eqki,eqkl,eqlj,eq->eij"
    m = min(pb.ne, 2000)
    _, t = timed(np.einsum, old, pb.B[:m], C[:m], pb.B[:m], dV[:m])
    Ke, tn = timed(product2, pb.B, C, dV)
    _, ta = timed(lambda: pb.pattern.assemble(Ke).tocsr())
    Kf = pb.pattern.assemble(Ke).tocsr()
    _, tr = timed(lambda: Kf[free][:, free])
    out["tangent_assembly"] = {
        "cells": pb.ne,
        "product_today_s": t * pb.ne / m,
        "product_two_steps_s": tn,
        "sparse_assembly_s": ta,
        "restriction_to_free_s": tr,
    }
    return out


def grid(method: str, shape: tuple[int, int, int] = (64, 22, 22)) -> dict[str, float]:
    """The problem "grid direct 1e5" of P11 with a chosen direct solver; the second solve reuses the analysis."""
    d = Domain(shape, 1.0)
    X = np.asarray(d.node_coords())
    fixed = np.concatenate([3 * np.flatnonzero(X[:, 0] < 1e-9) + k for k in range(3)])
    load = np.flatnonzero((X[:, 0] > shape[0] - 1e-9) & (X[:, 2] < 1e-9))
    F = np.zeros((d.ndof, 1))
    F[3 * load + 2, 0] = -1.0 / len(load)
    ph = Elasticity(d, fixed, solver=DirectSolver(method))
    E = (np.indices(shape).sum(0) % 7 / 10 + 0.3).reshape(-1) ** 3
    u, t1 = timed(ph.solve_numpy, E, F)
    _, t2 = timed(ph.solve_numpy, 0.9 * E, F)
    return {
        "dof": int(d.ndof),
        "first_s": t1,
        "second_s": t2,
        "work": float((F * np.asarray(u).reshape(F.shape)).sum()),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--big", action="store_true")
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    out: dict[str, Any] = {"linear": []}
    for n in [(32, 8, 8)] + ([(56, 14, 14)] if a.big else []):
        r = linear(n)
        out["linear"].append(r)
        print(json.dumps(r, indent=1))
    if a.big:
        out["grid"] = {k: grid(k) for k in ("auto", "cholesky")}
        print(json.dumps(out["grid"], indent=1))
    out["state_bytes_per_point"] = {}
    for name, m in models().items():
        st = m[0].initial_state(10) if hasattr(m[0], "initial_state") else {}
        out["state_bytes_per_point"][name] = int(sum(np.asarray(v).nbytes for v in st.values()) / 10)
    print(out["state_bytes_per_point"])
    out["refine_t3"] = []
    for nx in (16, 32, 64):
        g = rectangle(nx, nx, element="T3")
        r, t = timed(refine_uniform, g, 2)
        u = np.sin(3 * r.mesh.points[:, 0]) * r.mesh.points[:, 1]
        _, tz = timed(zz_indicators, r.mesh, u)
        out["refine_t3"].append({"cells_before": g.n_cells, "cells_after": r.mesh.n_cells, "refine_s": t, "zz_s": tz})
    print(out["refine_t3"])
    m = box(56, 14, 14)
    with tempfile.TemporaryDirectory() as d:
        _, t = timed(
            write_cells_vtu,
            Path(d) / "a.vtu",
            m.points,
            m.cells,
            VTK_HEXAHEDRON,
            {"u": np.zeros((m.n_nodes, 3))},
            {"s": np.zeros((m.n_cells, 6))},
        )
        size = (Path(d) / "a.vtu").stat().st_size
    out["vtu"] = {"cells": m.n_cells, "write_s": t, "bytes": size}
    print(out["vtu"])
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
