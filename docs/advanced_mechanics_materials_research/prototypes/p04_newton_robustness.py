"""P04: the Newton loop of HistoryProblem writes the new prescribed displacements into the first iterate and leaves
the
interior where it was, so the whole increment first acts on the boundary row of elements. How large a step does the
solver take with (a) the loop as it is, (b) a tangent predictor for the prescribed increment, (c) predictor and
backtracking line search?

Isolated prototype: a subclass outside the library, public data only. Clamped bar 6 x 2 x 2 H8 (the bar of the
recorded finding DX02), end displacement in ONE step from the virgin state, material parameters synthetic. A second
part keeps the steps and refines the mesh.

Usage: python p04_newton_robustness.py [--json results/p04.json] [--only-refinement]
"""

from __future__ import annotations

import argparse
import json
import signal
from typing import Any

import numpy as np
from p01_constitutive_conformance import G, K, SY
from p03_log_strain_adapter import LogStrain

from toporlogy.core.constitutive import ConstitutiveFailure, TimeStep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.finite_plasticity import FiniteGTNHencky, FiniteJ2Hencky
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import box


class Guarded(HistoryProblem):
    """HistoryProblem.step with a tangent predictor and an optional backtracking line search on the residual norm."""

    search = False

    def solve_step(self, step: TimeStep, pd: np.ndarray, pv: np.ndarray, tol: float = 1e-10, max_iter: int = 25) -> int:
        free = np.setdiff1d(np.unique(self.cell_dofs), pd)
        u = self.u.copy()
        r = self._evaluate(u, step, energy=self.measure == "finite")
        fint, Ke = self._internal(r, u)
        Kt = self.pattern.assemble(Ke).tocsr()
        dp = pv - u[pd]
        du = np.zeros_like(u)
        du[pd] = dp
        du[free] = Factorization(Kt[free][:, free], "general").solve(-fint[free] - Kt[free][:, pd] @ dp)
        u, scale = u + du, 1e-300
        r = self._evaluate(u, step, energy=self.measure == "finite")
        fint, Ke = self._internal(r, u)
        for it in range(1, max_iter + 1):
            scale = max(scale, float(np.abs(fint).max()))
            if float(np.abs(fint[free]).max()) <= tol * scale:
                self.store.set_trial(r.trial_state)
                self.store.commit()
                self.u = u
                return it
            Kt = self.pattern.assemble(Ke).tocsr()
            d = np.zeros_like(u)
            d[free] = Factorization(Kt[free][:, free], "general").solve(-fint[free])
            n0, a = np.linalg.norm(fint[free]), 1.0
            while True:
                try:
                    r1 = self._evaluate(u + a * d, step, energy=self.measure == "finite")
                    f1, K1 = self._internal(r1, u + a * d)
                    ok = np.linalg.norm(f1[free]) <= (1 - 1e-4 * a) * n0 or not self.search
                except ConstitutiveFailure:
                    if not self.search:
                        raise
                    ok = False
                if ok:
                    break
                a *= 0.5
                if a < 1e-4:
                    raise StepRejected("line search")
            u, r, fint, Ke = u + a * d, r1, f1, K1
        raise StepRejected("no convergence")


def problem(cls: type, model: Any) -> tuple[Any, np.ndarray, np.ndarray]:
    mesh = box(6, 2, 2, 6.0, 2.0, 2.0)
    X = mesh.points
    l, r = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 6 - 1e-9)
    pd = np.concatenate([np.concatenate([3 * n + i for i in range(3)]) for n in (l, r)])
    ux = np.concatenate([np.zeros(3 * len(l)), np.ones(len(r)), np.zeros(2 * len(r))])
    return cls(mesh, model), pd, ux


class TimeUp(Exception):
    """An attempt took longer than LIMIT seconds (the porous model searches for a root at every failed point)."""


LIMIT = 40


def _alarm(*_: Any) -> None:
    raise TimeUp


def attempt(kind: str, model: Any, strain: float) -> int | str | None:
    """Iterations of the step, None if it is rejected, "t" if it is stopped after LIMIT seconds."""
    cls = HistoryProblem if kind == "library" else Guarded
    p, pd, ux = problem(cls, model)
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(LIMIT)
    try:
        with np.errstate(all="ignore"):
            if kind == "library":
                return int(p.step(TimeStep(0.0, 1.0), prescribed=(pd, 6.0 * strain * ux)).iterations)
            p.search = kind == "predictor+search"
            return p.solve_step(TimeStep(0.0, 1.0), pd, 6.0 * strain * ux)
    except TimeUp:
        return "t"
    except (StepRejected, ConstitutiveFailure, ArithmeticError, ValueError, RuntimeError):
        return None
    finally:
        signal.alarm(0)


def refinement() -> dict[str, Any]:
    """PhysicalJ2, clamped at x = 0, end displacement prescribed: two steps (nominal strain 0.2 % and 0.4 %) on finer
    and finer meshes. Iterations of the two steps for the loop of the library and for the predictor."""
    out: dict[str, Any] = {}
    print("PhysicalJ2, two steps (0.2 %, 0.4 %), mesh refinement: iterations")
    for n in (2, 4, 6, 8):
        row: dict[str, Any] = {}
        for kind in ("library", "predictor"):
            mesh = box(4 * n, n, n, 4.0, 1.0, 1.0)
            X = mesh.points
            l, r = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 4 - 1e-9)
            pd = np.concatenate([3 * l, 3 * l + 1, 3 * l + 2, 3 * r])
            p = (HistoryProblem if kind == "library" else Guarded)(mesh, PhysicalJ2(K, G, SY, hardening=2e9))
            its: list[int | None] = []
            for k, e in enumerate((0.002, 0.004)):
                pv = np.concatenate([np.zeros(3 * len(l)), np.full(len(r), 4 * e)])
                try:
                    st = TimeStep(float(k), 1.0)
                    its.append(
                        int(p.step(st, prescribed=(pd, pv)).iterations)
                        if kind == "library"
                        else p.solve_step(st, pd, pv)
                    )
                except StepRejected:
                    its.append(None)
                    break
            row[kind] = its
        out[f"{4 * n}x{n}x{n}"] = row
        print(
            f"  {4 * n}x{n}x{n} H8: "
            + "; ".join(f"{k} " + " ".join("." if i is None else str(i) for i in v) for k, v in row.items()),
            flush=True,
        )
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    ap.add_argument("--only-refinement", action="store_true", help="run only the mesh refinement and add it to --json")
    a = ap.parse_args()
    if a.only_refinement:
        r = refinement()
        if a.json:
            with open(a.json, encoding="utf-8") as fh:
                old = json.load(fh)
            with open(a.json, "w", encoding="utf-8") as fh:
                json.dump(old | {"mesh refinement (PhysicalJ2)": r}, fh, indent=1)
        return 0
    ch = Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0)
    laws = {
        "PhysicalJ2 (small)": PhysicalJ2(K, G, SY, hardening=2e9),
        "Chaboche (small)": ch,
        "GTN (small)": GTN(K, G, SY, 1.5, 1.0, 2.25, 0.01, hardening=5e8),
        "GTN nucl.+coal. (small)": GTN(
            K, G, SY, 1.5, 1.0, 2.25, 0.01, hardening=5e8, nucleation=(0.04, 0.05, 0.02), coalescence=(0.10, 0.25)
        ),
        "FiniteJ2Hencky": FiniteJ2Hencky(K, G, SY, hardening=2e9),
        "LogStrain(Chaboche)": LogStrain(ch),
        "FiniteGTNHencky": FiniteGTNHencky(K, G, SY, 1.5, 1.0, 2.25, 0.01, hardening=5e8),
    }
    steps = [2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2]
    res: dict[str, Any] = {}
    print(f"Newton iterations of ONE step of the given nominal strain ('.' = rejected, 't' = stopped after {LIMIT} s)")
    print(f"{'law':26s}{'solver':>18s}" + "".join(f"{s:>9g}" for s in steps))
    for n, m in laws.items():
        res[n] = {}
        for kind in ("library", "predictor", "predictor+search"):
            it = [attempt(kind, m, s) for s in steps]
            res[n][kind] = dict(zip(map(str, steps), it, strict=True))
            print(f"{n:26s}{kind:>18s}" + "".join(f"{'.' if i is None else i:>9}" for i in it), flush=True)
    res["mesh refinement (PhysicalJ2)"] = refinement()
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1, ensure_ascii=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
