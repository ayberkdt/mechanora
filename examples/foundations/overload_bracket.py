"""A bracket for an overload: the same volume, laid out for the elastic stiffness and for the elastic-plastic response.

    python examples/foundations/overload_bracket.py                 # about 3 min
    python examples/foundations/overload_bracket.py --cells 20      # half a minute
    python examples/foundations/overload_bracket.py --figure overload_bracket.png

An L-shaped bracket of 100 mm (plane strain, quadratic triangles, no regular grid) is held at its top and pulled down
at the end of its arm, once beyond yielding, and released. Material: ``materials2/al_6061_t6_handbook.yaml`` (minimum
values of a handbook; the hardening is an assumption, so the comparison is repeated with half and with 2.5 times its
value). Two designs with 35 % of the volume:

* **elastic**: least compliance, the usual topology optimisation;
* **overload**: starting from it, least displacement at the full load with plastic flow, by the exact gradient of the
  load history (:mod:`toporlogy.optimization.history_adjoint`).

Both are then cut out at density 0.5 and computed again on a mesh with half the cell size and twice the load steps.

Checks and limits: ``docs/foundations/prereg/SC6_overload_bracket.md``. This is a demonstration in two dimensions with
one load. It is not a design for use: no fatigue, no joints, no inertia, and nothing says that either layout is the
best one.
"""
from __future__ import annotations

import argparse
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import torch
import yaml

from toporlogy.core.constitutive import TimeStep
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.design.chain import Chain, Embed, HeavisideProjection, Passive
from toporlogy.design.interp import SIMP
from toporlogy.fem.elements import D_plane_strain
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.optimization.buckling import inverse_load_factors
from toporlogy.optimization.history_adjoint import HistoryStep, SolvedHistory
from toporlogy.optimization.material_cards import load_material_card
from toporlogy.optimization.mesh_responses import HistoryResponse, MeshHistory
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity, MeshFilterLink, MeshVolume
from toporlogy.optimization.responses import Compliance, EvalContext
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.mma import MMA
from toporlogy.optimizers.schedule import BetaContinuation

SIZE, ARM = 0.1, 0.04                                 # m
LOAD, VOLUME, RADIUS = 5e5, 0.35, 0.006               # N per metre of thickness, share of the part, m
LEVELS = (0.5, 0.7, 0.85, 1.0, 0.0)                   # of the load; the last one is the release
FINE = (0.25, 0.5, 0.6, 0.7, 0.775, 0.85, 0.925, 1.0, 0.5, 0.0)
CARD = Path(__file__).resolve().parent / "materials2" / "al_6061_t6_handbook.yaml"


class Bracket:
    """Mesh, supports, unit load and material; ``n`` cells along the 100 mm. ``keep`` (centroids → bool): part of it."""

    def __init__(self, n: int, hardening: float = 1.0, keep: Any = None) -> None:
        m = rectangle(n, n, SIZE, SIZE, element="T6")
        c = m.points[m.cells[:, :3]].mean(axis=1)
        inside = ~((c[:, 0] > ARM) & (c[:, 1] > ARM))
        self.mesh = Mesh(m.points, m.cells[inside if keep is None else inside & keep(c)], "T6")
        top = np.intersect1d(np.unique(self.mesh.cells), np.flatnonzero(self.mesh.points[:, 1] > SIZE - 1e-9))
        self.fixed = np.concatenate([2 * top, 2 * top + 1])
        law = load_material_card(yaml.safe_load(CARD.read_text(encoding="utf-8"))).model
        self.law = PhysicalJ2(law.K, law.G, law.sy, hardening * law.H)
        self.E, self.nu = 9 * law.K * law.G / (3 * law.K + law.G), (3 * law.K - 2 * law.G) / (6 * law.K + 2 * law.G)
        self.domain = MeshDomain(self.mesh)
        end = self.mesh.facets_where(lambda X: (X[:, 0] > SIZE - 1e-9) & (X[:, 1] > 0.75 * ARM - 1e-9))
        pull = self.elastic().problem.traction(end, [0.0, -1.0])                     # over the last 10 mm of the arm
        self.force = pull / -pull.sum()
        self.tip = np.flatnonzero(self.force)

    def path(self, levels: Sequence[float] = LEVELS, load: float = LOAD) -> list[HistoryStep]:
        hold = (self.fixed, np.zeros(len(self.fixed)))
        return [HistoryStep(TimeStep(float(i), 1.0), a * load * self.force, hold) for i, a in enumerate(levels)]

    def peak(self, h: Any) -> torch.Tensor:
        """Mean displacement of the loaded edge at the full load, mm."""
        full = int(h.loads.detach().abs().sum(dim=1).argmax())
        return -1e3 * h.u[full][torch.as_tensor(self.tip)].mean()

    def sag(self, h: Any) -> torch.Tensor:
        """What is left of it after the release, mm."""
        return -1e3 * h.u[-1][torch.as_tensor(self.tip)].mean()

    def elastic(self) -> MeshElasticity:
        return MeshElasticity(self.domain, D_plane_strain(self.nu), self.fixed)

    def study(self, physics: Any, F: np.ndarray, objective: Any, beta: float, move: float) -> Study:
        domain: Any = self.domain
        chain = Chain([Embed(domain), MeshFilterLink(domain, RADIUS), HeavisideProjection(beta), Passive(domain)])
        return Study(domain, physics, F, chain, SIMP(domain, penal=3.0, emin_ratio=1e-6), objective,
                     [Constraint(MeshVolume(self.domain), upper=VOLUME)], MMA(move=move),
                     schedule=BetaContinuation(chain, beta0=beta, beta_max=8.0, every=25))


def designs(b: Bracket, iterations: int = 60) -> tuple[Any, Any, Study]:
    """The results of the elastic and of the overload study, and the latter study."""
    one = LOAD / b.E * b.force[:, None]
    first = b.study(b.elastic(), one, Compliance([1e3 * b.E / LOAD]), 1.0, 0.1)
    elastic = first.run(np.full(b.domain.n_design, VOLUME), max_iter=130, tol=1e-3)
    physics = MeshHistory(b.domain, HistoryProblem(b.mesh, b.law, on_outside="ignore"), b.path(), {"peak": b.peak},
                          max_iter=60)
    second = b.study(physics, np.zeros((b.domain.ndof, 1)), HistoryResponse("peak"), 8.0, 0.05)
    return elastic, second.run(elastic.x, max_iter=iterations, tol=1e-3), second


def judge(b: Bracket, scale: np.ndarray | None = None, levels: Sequence[float] = LEVELS, load: float = LOAD
          ) -> dict[str, float]:
    """Response of a design (cell factors ``scale``; None: solid) to the overload, and its linear buckling factor."""
    problem = HistoryProblem(b.mesh, b.law, on_outside="ignore")
    run = SolvedHistory(problem, b.path(levels, load), scale, max_iter=100)
    w = np.ones(b.mesh.n_cells) if scale is None else np.asarray(scale)
    solid = w > 0.125                                                                              # density 0.5, cubed
    plastic = problem.store.committed["alpha"].reshape(b.mesh.n_cells, -1)[solid]
    x = torch.tensor(np.cbrt(w))
    elastic, F = b.elastic(), load / b.E * b.force[:, None]
    ctx = EvalContext(b.domain, x, torch.tensor(w), elastic.solve(torch.tensor(w), F), F, physics=elastic)  # type: ignore[arg-type]
    mu = float(inverse_load_factors(ctx, 1, E0=1.0).detach()[0])
    return {"volume": float(np.cbrt(w) @ b.domain.cell_volume / (SIZE ** 2 - (SIZE - ARM) ** 2)),
            "peak_mm": run.value(b.peak), "sag_mm": run.value(b.sag), "plastic_strain": float(plastic.max()),
            "yielded_share": float(np.mean(plastic.max(axis=1) > 0)), "buckling_factor": 1.0 / mu if mu > 0 else np.inf}


def cut_out(b: Bracket, density: np.ndarray, n: int, hardening: float = 1.0) -> Bracket:
    """The cells above density 0.5 as a solid body on a mesh with ``n`` cells along the side."""
    from scipy.spatial import cKDTree
    where = cKDTree(b.domain.centroids)
    c0 = b.mesh.points[b.mesh.cells[:, :3]]

    def keep(c: np.ndarray) -> np.ndarray:
        _, near = where.query(c, k=8)                                      # the coarse triangle that holds the point
        a, e1, e2 = c0[near, 0], c0[near, 1] - c0[near, 0], c0[near, 2] - c0[near, 0]
        d = c[:, None] - a
        det = e1[..., 0] * e2[..., 1] - e1[..., 1] * e2[..., 0]
        s = (d[..., 0] * e2[..., 1] - d[..., 1] * e2[..., 0]) / det
        t = (e1[..., 0] * d[..., 1] - e1[..., 1] * d[..., 0]) / det
        inside = np.minimum(np.minimum(s, t), 1.0 - s - t)
        return np.asarray(density[near[np.arange(len(c)), inside.argmax(axis=1)]] > 0.5)
    part = Bracket(n, hardening, keep)
    count, label = part.mesh.components()
    if count > 1:                                                          # loose specks carry nothing
        largest = np.argmax(np.bincount(label))
        c = part.mesh.points[part.mesh.cells[:, :3]].mean(axis=1)[label == largest]
        tree = cKDTree(c)
        part = Bracket(n, hardening, lambda q: tree.query(q)[0] < 1e-12)
    return part


def compare(cells: int = 30, iterations: int = 60) -> dict[str, Any]:
    b = Bracket(cells)
    elastic, overload, _ = designs(b, iterations)
    simp = SIMP(b.domain, penal=3.0, emin_ratio=1e-6)                                                     # type: ignore[arg-type]
    out: dict[str, Any] = {"cells": b.mesh.n_cells, "load_N_per_m": LOAD, "design": {}, "cut_out": {},
                           "below_yield": {}, "hardening": {}}
    for name, r in (("elastic", elastic), ("overload", overload)):
        w = simp(torch.tensor(r.xphys)).numpy()
        share = float(r.xphys @ b.domain.cell_volume / b.domain.cell_volume.sum())
        out["design"][name] = {**judge(b, w), "volume": share}
        out["below_yield"][name] = judge(b, w, (1.0, 0.0), 0.2 * LOAD)["peak_mm"]
        out["cut_out"][name] = judge(cut_out(b, r.xphys, 2 * cells), None, FINE)
        out["hardening"][name] = {str(k): judge(Bracket(cells, k), w)["peak_mm"] for k in (0.5, 2.5)}
        out["design"][name]["density"] = r.xphys.tolist()
    return out


def figure(b: Bracket, result: dict[str, Any], path: str) -> None:
    """Both layouts with the plastic strain that is left in them."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import ListedColormap
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 5.2), layout="constrained")
    simp = SIMP(b.domain, penal=3.0, emin_ratio=1e-6)                                                     # type: ignore[arg-type]
    shades = ListedColormap(plt.get_cmap("Blues")(np.linspace(0.22, 1.0, 256)))
    tri = 1e3 * b.mesh.points[b.mesh.cells[:, :3]]
    shown: Any = None
    for ax, name in zip(axes, ("elastic", "overload"), strict=True):
        d = result["design"][name]
        x = np.array(d["density"])
        problem = HistoryProblem(b.mesh, b.law, on_outside="ignore")
        SolvedHistory(problem, b.path(), simp(torch.tensor(x)).numpy(), max_iter=100)
        p = problem.store.committed["alpha"].reshape(b.mesh.n_cells, -1).max(axis=1)
        solid = x > 0.5
        ax.add_collection(PolyCollection(tri, facecolors="#efeeea", edgecolors="face", linewidths=0.3))
        shown = PolyCollection(tri[solid], array=100 * p[solid], cmap=shades, edgecolors="face", linewidths=0.3)
        shown.set_clim(0.0, 2.0)
        ax.add_collection(shown)
        ax.set(xlim=(-2, 102), ylim=(-2, 102), aspect="equal", xticks=[], yticks=[])
        head = "Laid out for stiffness" if name == "elastic" else "Laid out for the overload"
        ax.set_title(f"{head}\n{d['peak_mm']:.2f} mm at full load, {d['sag_mm']:.2f} mm left", fontsize=11, loc="left")
        for side in ax.spines.values():
            side.set_visible(False)
    fig.colorbar(shown, ax=axes, shrink=0.75, label="largest plastic strain in the triangle, %", extend="max")
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=30)
    ap.add_argument("--iterations", type=int, default=60)
    ap.add_argument("--json", default="")
    ap.add_argument("--figure", default="")
    a = ap.parse_args()
    res = compare(a.cells, a.iterations)
    for where in ("design", "cut_out"):
        print(f"{where}:")
        for k, v in res[where].items():
            print(f"  {k:9s}" + ", ".join(f"{q} {v[q]:.4g}" for q in v if q != "density"))
    print("displacement at a fifth of the load, mm:", {k: round(v, 4) for k, v in res["below_yield"].items()})
    print("with 0.5 and 2.5 times the hardening, mm:", res["hardening"])
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    if a.figure:
        figure(Bracket(a.cells), res, a.figure)
