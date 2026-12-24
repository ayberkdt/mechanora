"""The first iterate of a step that releases the load (docs/foundations/prereg/SE10_release.md, UL1-UL4)."""
from __future__ import annotations

import json
import runpy
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from toporlogy.core.constitutive import ConstitutiveFailure, LinearElastic, TimeStep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoplastic import DruckerPrager, PhysicalJ2
from toporlogy.fem.elements import D_plane_strain
from toporlogy.fem.mesh import history
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle

HERE = Path(__file__).resolve().parent
K, G, SY = 160e9, 80e9, 400e6
LAWS: dict[str, Callable[[], Any]] = {
    "J2": lambda: PhysicalJ2(K, G, SY, 1e9),
    "Voce": lambda: PhysicalJ2(K, G, SY, 5e8, saturation_stress=6e8, saturation_rate=20.0),
    "Drucker-Prager": lambda: DruckerPrager(K, G, 0.3, SY, hardening=4e9, a_flow=0.1),
    "finite J2": lambda: FiniteJ2Hencky(K, G, SY, hardening=2e9)}


def old_start(self: HistoryProblem, kind: str, prob: Any, pd: np.ndarray) -> np.ndarray | None:
    """``HistoryProblem._start`` before this slice, for the start "tangent"; the others are those of the class."""
    if kind != "tangent" or not len(prob.free):
        return NEW(self, kind, prob, pd)
    u0, free = self.u, prob.free
    dp = prob.u[pd] - u0[pd]
    try:
        lin = prob.at(u0)
    except ConstitutiveFailure:
        return None
    prob.scale = max(prob.scale, float(np.abs(lin.aux[2]).max()))
    tangent = [prob.assemble(lin)]
    rhs = lin.residual + tangent[0][free][:, pd] @ dp
    return np.asarray(u0[free] - prob.solve_with(tangent.pop(), rhs))


NEW = HistoryProblem._start


def beam(m: Mesh, law: Any, factors: np.ndarray | None = None) -> tuple[HistoryProblem, np.ndarray, tuple[np.ndarray, np.ndarray]]:
    x = m.points[:, 0]
    left, end = np.flatnonzero(x < 1e-9), np.flatnonzero(x > x.max() - 1e-9)
    held = np.concatenate([m.dim * left + k for k in range(m.dim)])
    f = np.zeros(m.n_nodes * m.dim)
    f[m.dim * end + 1] = -1.0 / len(end)
    return HistoryProblem(m, law, on_outside="ignore", scale=factors), f, (held, np.zeros(len(held)))


# ---------------------------------------------------------------------------------------------- UL1
def test_ul1_the_release_that_did_not_converge(monkeypatch: pytest.MonkeyPatch) -> None:
    ex = runpy.run_path(str(HERE.parents[1] / "examples" / "foundations" / "overload_bracket.py"))
    b = ex["Bracket"](20)
    factors = np.array(json.loads((HERE / "data" / "bracket_release_factors.json").read_text(encoding="utf-8")))
    end: list[Any] = []
    for start in (old_start, NEW):
        monkeypatch.setattr(HistoryProblem, "_start", start)
        p = HistoryProblem(b.mesh, b.law, on_outside="ignore", scale=factors)
        for s in b.path():
            r = p.step(s.step, s.f_ext, s.prescribed, max_iter=300)
        end.append(r)
    old, new = end
    print(f"UL1: {old.iterations} iterations before, {new.iterations} now; {old.cost.factorizations} and {new.cost.factorizations} "
          f"factorisations; displacement {np.abs(old.u - new.u).max() / np.abs(old.u).max():.1e}")
    assert new.iterations <= 10 and np.abs(old.u - new.u).max() <= 1e-7 * np.abs(old.u).max()


# ---------------------------------------------------------------------------------------------- UL2
def test_ul2_reversals_of_a_beam(monkeypatch: pytest.MonkeyPatch) -> None:
    plane = perturb(rectangle(16, 5, 3.0, 1.0, element="T6"), 0.02, seed=1)
    solid = perturb(box(8, 3, 3, 3.0, 1.0, 1.0, element="H8"), 0.02, seed=1)
    total = np.zeros(2, int)
    for name, law in LAWS.items():
        for m in (plane, solid):
            for grey in (False, True):
                w = np.random.default_rng(4).choice([1e-6, 1e-3, 0.1, 1.0], m.n_cells, p=[0.1, 0.1, 0.1, 0.7]) if grey else None
                if w is not None:                                     # the load does not hang on nearly empty cells
                    w[(m.points[m.cells][:, :, 0] > 3.0 - 1e-9).any(1)] = 1.0
                count, u = [], []
                for start in (old_start, NEW):
                    monkeypatch.setattr(HistoryProblem, "_start", start)
                    p, f, hold = beam(m, law(), w)
                    size = 2.5e7 if grey else 7e7
                    r = [p.step(TimeStep(float(n), 1.0), a * size * f, hold, max_iter=300)
                         for n, a in enumerate((0.5, 0.8, 1.0, 0.0, -0.8, 0.2))]
                    turns = [r[3], r[5]]                              # the step between them goes on in one direction
                    assert [x.start for x in turns] == ["tangent"] * 2
                    count.append(sum(x.iterations for x in turns))
                    u.append(p.u.copy())
                print(f"UL2 {name}, {m.ref.name}, {'grey' if grey else 'uniform'}: {count[0]} and {count[1]} iterations")
                assert np.abs(u[0] - u[1]).max() <= 1e-6 * np.abs(u[0]).max()
                total += count
    print(f"UL2: {total[0]} iterations before, {total[1]} now")
    assert total[1] <= 0.5 * total[0]


# ---------------------------------------------------------------------------------------------- UL3
def test_ul3_nothing_changes_without_a_release(monkeypatch: pytest.MonkeyPatch) -> None:
    m = perturb(rectangle(8, 3, 3.0, 1.0, element="T6"), 0.02, seed=1)
    maxwell = GeneralizedMaxwell(PronySeries(1e6, [2e6, 3e6], [1.0, 100.0]), PronySeries(5e6, [4e6], [10.0]))
    cases: list[tuple[Any, tuple[float, ...], str]] = [
        (PhysicalJ2(K, G, SY, 1e9), (3e7, 5e7, 7e7), "auto"),                             # first step, then on
        (PhysicalJ2(K, G, SY, 1e9), (3e7, 5e7, 7e7), "tangent"),                          # goes on flowing, always this start
        (LinearElastic(2e11 * D_plane_strain(0.3)), (3e7, -5e7, 0.0), "tangent"), (maxwell, (1e3, 1e3, -1e3, 0.0), "tangent")]
    for law, loads, start in cases:
        out = []
        for f_start in (old_start, NEW):
            monkeypatch.setattr(HistoryProblem, "_start", f_start)
            p, f, hold = beam(m, law)
            r = [p.step(TimeStep(float(n), 1.0), a * f, hold, start=start, max_iter=60) for n, a in enumerate(loads)]
            out.append((p.u.copy(), [x.cost.factorizations for x in r], [x.cost.evaluations for x in r]))
        print(f"UL3 {type(law).__name__} {start}: factorisations {out[0][1]} and {out[1][1]}, evaluations {out[0][2]} and {out[1][2]}")
        if type(law) is PhysicalJ2 and start == "tangent":                                 # a few points may start to flow
            assert np.abs(out[0][0] - out[1][0]).max() <= 1e-7 * np.abs(out[0][0]).max()
        else:
            assert np.array_equal(out[0][0], out[1][0]) and out[0][1] == out[1][1]


# ---------------------------------------------------------------------------------------------- UL4
def test_ul4_a_law_that_fails_at_the_probe(monkeypatch: pytest.MonkeyPatch) -> None:
    m = rectangle(6, 2, 3.0, 1.0, element="T6")
    p, f, hold = beam(m, PhysicalJ2(K, G, SY, 1e9))
    p.step(TimeStep(0.0, 1.0), 7e7 * f, hold)
    at, seen = history._StepProblem.at, [0]

    def fails_second(self: Any, u: np.ndarray) -> Any:
        seen[0] += 1
        if seen[0] == 2:
            raise ConstitutiveFailure("planted")
        return at(self, u)
    monkeypatch.setattr(history._StepProblem, "at", fails_second)
    r = p.step(TimeStep(1.0, 1.0), 0.0 * f, hold, start="tangent", max_iter=100)
    assert seen[0] > 2 and r.start == "tangent" and len(p.times) == 2
