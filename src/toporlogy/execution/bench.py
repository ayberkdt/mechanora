"""Performance record of the library: ``python -m toporlogy bench`` (``docs/foundations/prereg/SE4_bench.md``).

Seconds belong to one machine and one moment. What can be followed over time is the ratio to a reference calculation
made in the same process a moment earlier, and counts. Two parts:

* :data:`PARTS`: ten parts of a non-linear analysis, each against a reference that does the same work the plain way
  (``better="higher"``: reference over library) or that is a natural unit for it (``better="lower"``: library over
  reference);
* :func:`run_bar`: a whole problem, an elastic-plastic bar in two load steps, in a process of its own, so that its peak
  memory is its own. It records where the time goes and whether the answer holds: residual, virtual work, energy
  balance. ``method="old"`` runs the same problem with the element products and the factorisation the library had
  until December 2026 (four-operand sum, SuperLU with its own column order).

:func:`compare_records` sets two records side by side and names the ratios that got worse.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.core.constitutive import Kinematics, LinearElastic, MaterialRequest, TimeStep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.core.viscoplastic import DruckerPrager, PhysicalJ2
from toporlogy.execution.record import environment, peak_memory
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle

__all__ = ["ELEMENTS", "LAWS", "METHODS", "PARTS", "Part", "bar_table", "bars_against_old", "compare_records",
           "part_table", "record", "run_bar", "run_parts"]

SCHEMA = 1
K, G, SY, H = 160e9, 80e9, 400e6, 2e9                       # synthetic metal [Pa]
STRAINS = (0.002, 0.004)                                     # nominal end strain of the two steps of the bar
LAWS: dict[str, Callable[[], Any]] = {
    "j2": lambda: PhysicalJ2(K, G, SY, hardening=H),
    "drucker-prager": lambda: DruckerPrager(K, G, 0.3, SY, hardening=H, a_flow=0.05),
    "finite-j2": lambda: FiniteJ2Hencky(K, G, SY, hardening=H)}
ELEMENTS = ("H8", "T10")
METHODS = ("new", "old")


@dataclass
class Part:
    """One part: ``value`` (best of the repeats, or a count) and ``reference`` in ``unit``; ``ratio`` as in the module
    notes; ``first``: the first call when it does more than the later ones."""

    name: str
    size: str
    value: float
    reference: float
    unit: str
    against: str
    better: str = "higher"
    first: float | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def ratio(self) -> float:
        return self.reference / self.value if self.better == "higher" else self.value / self.reference


def _best(f: Callable[[], Any], repeat: int = 3) -> tuple[float, float]:
    """(best of ``repeat`` calls after the first, first call) in seconds."""
    t = []
    for _ in range(repeat + 1):
        t0 = time.perf_counter()
        f()
        t.append(time.perf_counter() - t0)
    return min(t[1:]), t[0]


def _bar(n: int, element: str = "H8") -> tuple[Mesh, np.ndarray, Callable[[float], np.ndarray], np.ndarray]:
    """Bar 4 × 1 × 1 with n cells across, clamped at one end, end displacement along the axis at the other: mesh,
    prescribed DOFs, their values at a nominal strain, positions of the end DOFs among them."""
    m = box(4 * n, n, n, 4.0, 1.0, 1.0, element=element)
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 4.0 - 1e-9)
    pd = np.concatenate([m.dofs(a), 3 * np.asarray(b)])
    n0 = 3 * len(a)
    return m, pd, lambda e: np.concatenate([np.zeros(n0), np.full(len(b), 4.0 * e)]), np.arange(n0, len(pd))


def _four_operands(B: np.ndarray, C: np.ndarray, w: np.ndarray, left: np.ndarray | None = None) -> np.ndarray:
    return np.asarray(np.einsum("eqki,eqkl,eqlj,eq->eij", B if left is None else left, C, B, w))


# ---------------------------------------------------------------------------------------------- the ten parts
def _elastic_plastic(n: int) -> tuple[HistoryProblem, np.ndarray, np.ndarray, np.ndarray]:
    """The bar in a state with yielding in one half: problem, element tangents, free DOFs, point tangents."""
    m, pd, _, _ = _bar(n)
    p = HistoryProblem(m, LAWS["j2"]())
    x = m.points[:, 0]
    u = np.zeros(p.ndof)
    u[0::3] = np.where(x < 2.0, 4e-3 * x, 8e-3 + 1e-3 * (x - 2.0))
    u[1::3], u[2::3] = -0.4e-3 * m.points[:, 1], -0.4e-3 * m.points[:, 2]
    r = p._evaluate(u, TimeStep(0.0, 1.0))
    C = r.tangent.reshape(p.ne, p.nq, 6, 6)
    return p, kn.btcb(p.B, C, p.dV), np.setdiff1d(np.arange(p.ndof), pd), C


def _assembly(quick: bool) -> Part:
    import scipy.sparse as sp
    p, Ke, _, _ = _elastic_plastic(3 if quick else 8)
    nl = p.cell_dofs.shape[1]
    r, c = np.repeat(p.cell_dofs, nl, axis=1).ravel(), np.tile(p.cell_dofs, (1, nl)).ravel()
    t, first = _best(lambda: p.pattern.assemble(Ke))
    ref, _ = _best(lambda: sp.coo_matrix((Ke.ravel(), (r, c)), shape=(p.ndof, p.ndof)).tocsr())
    return Part("assembly", f"{p.ne} H8 cells", t, ref, "s", "coordinate format, sorted and summed", first=first,
                extra={"nnz": p.pattern.nnz})


def _factorization(quick: bool) -> Part:
    p, Ke, free, _ = _elastic_plastic(4 if quick else 10)
    A = p.pattern.assemble(Ke).tocsr()[free][:, free]
    b = np.ones(len(free))
    last: list[Factorization] = []

    def new() -> None:
        last[:] = [Factorization(A, "general", order=p.order, unknowns=free, min_size=1)]
        last[0].solve(b)
    t, first = _best(new)
    ref, _ = _best(lambda: Factorization(A, "general").solve(b), 1)
    r = last[0].report
    return Part("factorization", f"{len(free)} unknowns", t, ref, "s", "SuperLU with its own order", first=first,
                extra={"method": r.method, "factor_nnz": r.factor_nnz, "fill": r.fill})


def _iteration(quick: bool) -> Part:
    return _iterations(3 if quick else 6)


def _iterations(n: int) -> Part:
    """On coarse meshes both starts need about the same number; the difference grows with the mesh (BN4)."""
    m, pd, pv, _ = _bar(n)
    count = []
    reference: dict[str, Any] = {"start": "boundary", "line_search": False}
    for options in ({}, reference):
        p = HistoryProblem(m, LAWS["j2"]())
        with np.errstate(all="ignore"):
            path = p.advance(1.0, 0.5, lambda t: (None, (pd, pv(STRAINS[-1] * t))), **options)
        count.append(path.cost.factorizations if path.ok else math.inf)
        rejected = path.rejected
    return Part("iteration", f"{3 * m.n_nodes} unknowns, two steps to {100 * STRAINS[-1]:g} %", count[0], count[1],
                "factorisations", "start from the boundary values, step halved when rejected",
                extra={"rejected_by_reference": rejected})


def _material(quick: bool) -> Part:
    n = 2000 if quick else 20000
    g = np.random.default_rng(0).normal(size=(n, 3, 3))
    g = 0.5 * (g + np.swapaxes(g, 1, 2))
    g *= (4e-3 / np.linalg.norm(g, axis=(1, 2)))[:, None, None]
    law, elastic = LAWS["j2"](), LinearElastic(isotropic_stiffness(200e9, 0.3))
    req = MaterialRequest(tangent=True, step=TimeStep(0.0, 1.0))
    kin = Kinematics(g, "small")
    s0, s1 = law.initial_state(n), elastic.initial_state(n)
    t, first = _best(lambda: law.evaluate(kin, None, s0, req))
    ref, _ = _best(lambda: elastic.evaluate(kin, None, s1, req))
    return Part("material", f"{n} points, J2, stress and tangent", t, ref, "s", "linear elastic law", "lower",
                first=first, extra={"us_per_point": 1e6 * t / n})


def _tangent(quick: bool) -> Part:
    p, _, _, C = _elastic_plastic(3 if quick else 8)
    m = min(p.ne, 108 if quick else 1000)
    B, C, w = p.B[:m], C[:m], p.dV[:m]
    t, first = _best(lambda: kn.btcb(B, C, w))
    ref, _ = _best(lambda: _four_operands(B, C, w), 1)
    return Part("tangent", f"{m} H8 cells", t, ref, "s", "sum over four operands", first=first)


def _history(quick: bool) -> Part:
    m, pd, pv, _ = _bar(2)
    p = HistoryProblem(m, LAWS["j2"]())
    r = p.step(TimeStep(0.0, 1.0), prescribed=(pd, pv(STRAINS[0])))
    n = p.ne * p.nq
    state = sum(v.nbytes for v in p.store.committed.values()) / n
    kept = (r.stress.nbytes + sum(v.nbytes for v in r.diagnostics.values())) / n
    return Part("history", "J2, one accepted step", state + kept, state, "bytes per point", "the material state alone",
                "lower", extra={"state": state, "result": kept})


def _gradient(quick: bool) -> Part:
    import torch

    from toporlogy.core.domain import Domain
    from toporlogy.fem.elastic import Elasticity
    d = Domain((12, 4, 4) if quick else (30, 10, 10), 1.0)
    X = np.asarray(d.node_coords())
    held = np.concatenate([3 * np.flatnonzero(X[:, 0] < 1e-9) + k for k in range(3)])
    tip = np.flatnonzero((X[:, 0] > X[:, 0].max() - 1e-9) & (X[:, 2] < 1e-9))
    F = np.zeros((d.ndof, 1))
    F[3 * tip + 2, 0] = -1.0 / len(tip)
    ph, clock = Elasticity(d, held), []
    for _ in range(3):
        E = torch.full((d.n_active,), 0.5, dtype=torch.float64, requires_grad=True)
        t0 = time.perf_counter()
        J = (ph.solve(E, F) * torch.as_tensor(F)).sum()
        t1 = time.perf_counter()
        J.backward()
        clock.append((t1 - t0, time.perf_counter() - t1))
    return Part("gradient", f"{d.ndof} unknowns on the grid", min(c[1] for c in clock), min(c[0] for c in clock), "s",
                "the solution itself", "lower")


def _refinement(quick: bool) -> Part:
    from toporlogy.fem.mesh.adaptivity import refine_uniform
    n = 8 if quick else 32
    m = rectangle(n, n, element="T3")
    out: list[Any] = []
    t, first = _best(lambda: out.append(refine_uniform(m, 2)), 1)
    ref, _ = _best(lambda: rectangle(2 * n, 2 * n, element="T3"), 3)
    return Part("refinement", f"{m.n_cells} to {out[0].mesh.n_cells} T3 cells", t, ref, "s",
                "a new mesh of the same size", "lower", first=first)


def _cell_problem(quick: bool) -> Part:
    from toporlogy.fem.mesh.homogenization import homogenize_mesh_elasticity
    from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem
    n = 4 if quick else 8
    m = box(n, n, n)
    D = isotropic_stiffness(1.0, 0.3)
    E = np.where(np.linalg.norm(m.points[m.cells].mean(1) - 0.5, axis=1) < 0.35, 0.1, 1.0)
    t, first = _best(lambda: homogenize_mesh_elasticity(m, D, np.eye(3), E), 1)
    held = m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9))
    F = np.zeros(3 * m.n_nodes)
    F[3 * m.nodes_where(lambda X: X[:, 0] > 1.0 - 1e-9)] = 1.0
    ref, _ = _best(lambda: ElasticProblem(m, D).solve(F, Dirichlet.fixed(held)), 1)
    return Part("cell problem", f"{3 * m.n_nodes} unknowns, six strains", t, ref, "s",
                "one elastic solution on the same mesh", "lower", first=first)


def _output(quick: bool) -> Part:
    from toporlogy.core.vtu import VTK_HEXAHEDRON, write_cells_vtu
    m = _bar(3 if quick else 10)[0]
    u, s = np.ones((m.n_nodes, 3)), np.ones((m.n_cells, 6))
    with tempfile.TemporaryDirectory() as tmp:
        a, b = str(Path(tmp) / "a.vtu"), str(Path(tmp) / "b.npz")
        t, first = _best(lambda: write_cells_vtu(a, m.points, m.cells, VTK_HEXAHEDRON, {"u": u}, {"stress": s}))
        ref, _ = _best(lambda: np.savez(b, points=m.points, cells=m.cells, u=u, stress=s))
        size = Path(a).stat().st_size
    return Part("output", f"{m.n_cells} H8 cells, VTU", t, ref, "s", "the same arrays with numpy.savez", "lower",
                first=first, extra={"bytes": size})


#: the ten parts of ``docs/advanced_mechanics_materials_research/13_HPC_AND_PERFORMANCE_PLAN.md`` §3
PARTS: dict[str, Callable[[bool], Part]] = {
    "assembly": _assembly, "factorization": _factorization, "iteration": _iteration, "material": _material,
    "tangent": _tangent, "history": _history, "gradient": _gradient, "refinement": _refinement,
    "cell problem": _cell_problem, "output": _output}


def run_parts(names: Sequence[str] | None = None, quick: bool = False) -> list[Part]:
    """Measure the named parts (default: all ten); ``quick``: small sizes, seconds in all."""
    unknown = sorted(set(names or ()) - set(PARTS))
    if unknown:
        raise ValueError(f"unknown part {', '.join(unknown)}; parts: {', '.join(PARTS)}")
    return [PARTS[n](quick) for n in (names or PARTS)]


# ---------------------------------------------------------------------------------------------- the whole problem
def _bar_here(n: int, law: str, element: str, method: str, save: str | None) -> dict[str, Any]:
    """The bar in this process (:func:`run_bar` starts one for it)."""
    if method == "old":                                                       # the library of commit c592772
        kn.btcb = _four_operands
        kn.bts = lambda B, s, w: np.einsum("eqki,eqk,eq->ei", B, s, w)
    start = time.perf_counter()
    m, pd, pv, end = _bar(n, element)
    p = HistoryProblem(m, LAWS[law](), solver="auto" if method == "new" else "own")
    sign = -1.0 if law == "drucker-prager" else 1.0                           # that law is meant for compression
    reports: list[Any] = []
    real = p.factorize

    def seen(K: Any, free: np.ndarray) -> Factorization:
        f = real(K, free)
        reports[:] = [f.report]
        return f
    p.factorize = seen                                                        # type: ignore[method-assign]
    t0 = time.perf_counter()
    out, work, virtual, spent, stored = [], 0.0, 0.0, 0.0, 0.0
    R, u = np.zeros(len(pd)), np.zeros(p.ndof)
    for k, e in enumerate(STRAINS):
        r = p.step(TimeStep(float(k), 1.0), prescribed=(pd, pv(sign * e)), energy=True)
        dup, eps = (r.u - u)[pd], _strain_work(p, r.stress, r.u, u)
        work += 0.5 * float((R + r.reactions) @ dup)
        end_work = float(r.reactions @ dup)
        virtual = max(virtual, abs(end_work - eps) / abs(end_work))
        if "energy" in r.diagnostics and "dissipation" in r.diagnostics:
            stored = p.integrate(r.diagnostics["energy"])
            spent += p.integrate(r.diagnostics["dissipation"])
        else:
            stored = math.nan
        R, u = r.reactions, r.u
        out.append(r)
    total = time.perf_counter() - t0
    c, last = p.cost, out[-1]
    assert last.record is not None
    if save:
        np.savez(save, u=last.u, reactions=last.reactions, pd=pd)
    known = c.material_s + c.element_s + c.assembly_s + c.analysis_s + c.factor_s + c.solve_s
    rep = reports[0]
    return {"n": n, "law": law, "element": element, "method": method, "dof": p.ndof, "unknowns": rep.n, "cells": p.ne,
            "points": p.ne * p.nq, "iterations": [r.iterations for r in out], "starts": [r.start for r in out],
            "factorizations": c.factorizations, "evaluations": c.evaluations, "factor_methods": c.methods,
            "reasons": c.reasons, "factor_nnz": rep.factor_nnz, "fill": rep.fill,
            "total_s": total, "setup_s": t0 - start, "assembly_s": c.element_s + c.assembly_s, "element_s": c.element_s,
            "sparse_s": c.assembly_s, "factor_s": c.factor_s, "analysis_s": c.analysis_s, "solve_s": c.solve_s,
            "material_s": c.material_s, "other_s": total - known, "peak_mb": (peak_memory() or math.nan) / 2 ** 20,
            "residual": last.record.residuals[-1], "virtual_work": virtual,
            "energy_mismatch": abs(work - stored - spent) / abs(work), "end_force": float(last.reactions[end].sum())}


def _strain_work(p: HistoryProblem, stress: np.ndarray, u: np.ndarray, u0: np.ndarray) -> float:
    """∫ σ:Δε dV (finite strain: ∫ P:ΔF dV₀) of the step from the stress at its end, by quadrature."""
    if p.measure == "small":
        d = np.einsum("eqkj,ej->eqk", p.B, (u - u0)[p.cell_dofs])
        return float(np.einsum("eqk,eqk,eq->", stress, d, p.dV))
    from toporlogy.core import tensor as T
    S = np.zeros((p.ne, p.nq, 3, 3))
    for v, (i, j) in enumerate(T.voigt_pairs(3)):
        S[..., i, j] = S[..., j, i] = stress[..., v]
    P = (np.eye(3) + p._full_grad(u)) @ S
    return float(np.einsum("eqij,eqij,eq->", P, p._full_grad(u - u0), p.dV))


def run_bar(n: int, law: str = "j2", element: str = "H8", method: str = "new", save: str | None = None,
            timeout: float | None = None) -> dict[str, Any]:
    """The elastic-plastic bar 4n × n × n in a process of its own (module notes). ``save``: file for the last
    displacement and reactions. A run that fails, or takes longer than ``timeout`` seconds, returns the reason in
    ``failed``."""
    if law not in LAWS or element not in ELEMENTS or method not in METHODS or int(n) < 1:
        raise ValueError(f"law: {' | '.join(LAWS)}; element: {' | '.join(ELEMENTS)}; method: {' | '.join(METHODS)}; "
                         f"n >= 1; got {law!r}, {element!r}, {method!r}, {n!r}")
    job = {"n": int(n), "law": law, "element": element, "method": method, "save": save}
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(q for q in (str(Path(__file__).parents[2]), env.get("PYTHONPATH", "")) if q)
    try:
        r = subprocess.run([sys.executable, "-m", "toporlogy.execution.bench", json.dumps(job)],  # noqa: S603
                           capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return {**job, "failed": f"no result after {timeout:g} s"}
    if r.returncode != 0 or not r.stdout.strip():
        lines = r.stderr.strip().splitlines()
        return {**job, "failed": lines[-1] if lines else f"exit code {r.returncode}"}
    out: dict[str, Any] = json.loads(r.stdout.strip().splitlines()[-1])
    return out


def bars_against_old(n: int, law: str = "j2", element: str = "H8", timeout: float | None = None
                     ) -> tuple[dict[str, Any], dict[str, Any]]:
    """The bar with both methods, one after the other; the new record gets ``speedup`` and the differences of
    displacement and reactions (largest entry, relative) to the old one."""
    with tempfile.TemporaryDirectory() as tmp:
        files = [str(Path(tmp) / f"{m}.npz") for m in METHODS]
        new, old = (run_bar(n, law, element, m, f, timeout) for m, f in zip(METHODS, files, strict=True))
        if "failed" not in new and "failed" not in old:
            a, b = np.load(files[0]), np.load(files[1])
            new["speedup"] = old["total_s"] / new["total_s"]
            for key, name in (("u", "displacement_difference"), ("reactions", "reaction_difference")):
                new[name] = float(np.abs(a[key] - b[key]).max() / np.abs(b[key]).max())
    return new, old


# ---------------------------------------------------------------------------------------------- records
def record(parts: Sequence[Part] = (), bars: Sequence[dict[str, Any]] = ()) -> dict[str, Any]:
    """The JSON record: environment, parts with their ratio, bars."""
    return {"schema": SCHEMA, "created": time.strftime("%Y-%m-%dT%H:%M:%S"), "environment": environment(),
            "parts": [{**asdict(p), "ratio": p.ratio} for p in parts], "bars": list(bars)}


def compare_records(new: dict[str, Any], old: dict[str, Any], worse: float = 1.5) -> list[str]:
    """What got worse by more than the factor ``worse``: ratios of the parts of equal size, speed-ups and numbers of
    factorisations of equal bars. Seconds are not compared: they belong to the machine."""
    if not worse > 1.0:
        raise ValueError("worse > 1")
    for d in (new, old):
        if d.get("schema") != SCHEMA:
            raise ValueError(f"record of schema {d.get('schema')!r}, this version writes {SCHEMA}")
    found = []
    before = {(p["name"], p["size"]): p for p in old["parts"]}
    for p in new["parts"]:
        q = before.get((p["name"], p["size"]))
        if q is not None:
            loss = q["ratio"] / p["ratio"] if p["better"] == "higher" else p["ratio"] / q["ratio"]
            if loss > worse:
                found.append(f"{p['name']} ({p['size']}): ratio {q['ratio']:.3g} -> {p['ratio']:.3g}")
    key = ("n", "law", "element", "method")
    runs = {tuple(b[k] for k in key): b for b in old["bars"]}
    for b in new["bars"]:
        c = runs.get(tuple(b[k] for k in key))
        if c is None or "failed" in c:
            continue
        name = f"bar n = {b['n']}, {b['law']}, {b['element']}, {b['method']}"
        if "failed" in b:
            found.append(f"{name}: {b['failed']}")
            continue
        if b["factorizations"] > worse * c["factorizations"]:
            found.append(f"{name}: factorisations {c['factorizations']} -> {b['factorizations']}")
        if "speedup" in b and "speedup" in c and c["speedup"] > worse * b["speedup"]:
            found.append(f"{name}: speed-up {c['speedup']:.3g} -> {b['speedup']:.3g}")
    return found


def _fmt(v: Any, digits: int = 3) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "-"
    return f"{v:.{digits}g}" if isinstance(v, float) else str(v)


def part_table(parts: Sequence[Part]) -> tuple[list[str], list[list[str]]]:
    """Header and rows of the ten parts for printing."""
    return (["part", "size", "value", "reference", "unit", "ratio", "against"],
            [[p.name, p.size, _fmt(float(p.value)), _fmt(float(p.reference)), p.unit,
              _fmt(p.ratio) + (" x" if p.better == "higher" else " (less is better)"), p.against] for p in parts])


def bar_table(bars: Sequence[dict[str, Any]]) -> tuple[list[str], list[list[str]]]:
    """Header and rows of the bars: the ten quantities of the acceptance table."""
    head = ["bar", "DOF", "assembly s", "factor s", "material s", "iterations", "total s", "peak MB", "du", "dR",
            "residual", "virtual work", "energy", "speed-up"]
    rows = []
    for b in bars:
        name = f"{b['law']} {b['element']} n={b['n']} {b['method']}"
        if "failed" in b:
            rows.append([name, "-", *["-"] * (len(head) - 3), b["failed"][:60]])
            continue
        rows.append([name, str(b["dof"]), *(_fmt(b[k]) for k in ("assembly_s", "factor_s", "material_s")),
                     "+".join(map(str, b["iterations"])), _fmt(b["total_s"]), f"{b['peak_mb']:.0f}",
                     *(_fmt(b.get(k), 2) for k in ("displacement_difference", "reaction_difference", "residual",
                                                   "virtual_work", "energy_mismatch", "speedup"))])
    return head, rows


if __name__ == "__main__":                                   # child process of run_bar
    try:
        _r = _bar_here(**json.loads(sys.argv[1]))
    except (StepRejected, MemoryError, RuntimeError) as _e:
        raise SystemExit(f"{type(_e).__name__}: {_e}") from _e
    print(json.dumps(_r))
