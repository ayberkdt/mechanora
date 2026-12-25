"""Local iterations of the laws at strains where rounding decides (docs/foundations/prereg/SE11_local_rounding.md,
LI1-LI4 and, added after the first run, LI4b)."""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
from mpmath import lu_solve, matrix, mp, mpf

from toporlogy.core import constitutive
from toporlogy.core.constitutive import J2Plasticity, Kinematics, MaterialRequest, ReturnMappingFailure, TimeStep
from toporlogy.core.creep import NortonBaileyCreep, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle

EPS = float(np.finfo(float).eps)
K, G, SY = 160e9, 80e9, 400e6
DT = 1.0
SIZES = (1.0, 1e1, 1e2, 1e3, 1e4)                                     # Frobenius norm of the strain
HILL = (0.7, 0.4, 0.5, 1.6, 1.3, 1.8)
LAWS: dict[str, Any] = {
    "J2Plasticity": J2Plasticity(0.3, 2e-3, 2.5e-3, saturation_stress=3e-3, saturation_rate=20.0),
    "PhysicalJ2": PhysicalJ2(K, G, SY, 5e8, saturation_stress=6e8, saturation_rate=20.0),
    "Chaboche": Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0),
    "Hill48": Hill48(K, G, SY, HILL, hardening=5e8, saturation_stress=6e8, saturation_rate=20.0),
    "NortonCreep": NortonCreep(K, G, 1e-6, 1e8, 5.0),
    "NortonBaileyCreep": NortonBaileyCreep(K, G, 1e-5, 1e8, 4.0, 0.4, 10.0, hardening="strain"),
    "CreepPlasticJ2": CreepPlasticJ2(K, G, 1e-6, 1e8, 5.0, yield_stress=SY, hardening=1e9)}
PLASTIC = ("J2Plasticity", "PhysicalJ2", "Chaboche", "Hill48")


def strains(size: float, n: int, seed: int) -> np.ndarray:
    a = np.random.default_rng(seed).normal(size=(n, 3, 3))
    a = 0.5 * (a + a.transpose(0, 2, 1))
    return np.asarray(a * size / np.linalg.norm(a, axis=(1, 2))[:, None, None])


def evaluate(law: Any, eps: np.ndarray, state: Any = None) -> Any:
    return law.evaluate(Kinematics(eps, "small"), None, law.initial_state(len(eps)) if state is None else state,
                        MaterialRequest(tangent=True, step=TimeStep(0.0, DT)))


# --------------------------------------------------------------------------- the same updates with forty digits
def _root(f: Callable[[Any], Any], hi: Any) -> Any:
    """The root of a decreasing function on [0, hi], by bisection."""
    lo = mpf(0)
    for _ in range(160):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return (lo + hi) / 2


def _voce(law: Any) -> Callable[[Any], Any]:
    sy, h, s_inf, delta = (mpf(float(v)) for v in (law.sy, law.H, law.s_inf, law.delta))
    return lambda p: sy + h * p + (s_inf - sy) * (1 - mp.exp(-delta * p))


def exact(name: str, law: Any, eps: np.ndarray) -> tuple[np.ndarray, float]:
    """Stress (xx, yy, zz, yz, xz, xy) and equivalent inelastic strain of one step from the virgin state."""
    e = [[mpf(float(v)) for v in row] for row in eps]
    k, g = mpf(float(law.K)), mpf(float(law.mu if name == "J2Plasticity" else law.G))
    tr = e[0][0] + e[1][1] + e[2][2]
    s = [2 * g * (e[i][i] - tr / 3) for i in range(3)] + [2 * g * e[i][j] for i, j in ((1, 2), (0, 2), (0, 1))]
    if name == "Hill48":
        f_, g_, h_, l_, m_, n_ = (mpf(float(v)) for v in HILL)
        normal = matrix([[g_ + h_, -h_, -g_], [-h_, f_ + h_, -f_], [-g_, -f_, f_ + g_]])
        shear, kappa = (l_, m_, n_), _voce(law)

        def at(lam: Any) -> tuple[list[Any], Any]:
            a = lu_solve(mp.eye(3) + lam * normal, matrix(s[:3]))
            t = [a[i] for i in range(3)] + [s[3 + i] / (1 + lam * shear[i]) for i in range(3)]
            na = normal * matrix(t[:3])
            return t, mp.sqrt(sum(t[i] * na[i] for i in range(3)) + 2 * sum(shear[i] * t[3 + i] ** 2 for i in range(3)))

        def excess(lam: Any) -> Any:
            q = at(lam)[1]
            return q - kappa(lam * q / (2 * g))
        hi = mpf(1)
        while excess(hi) > 0:
            hi *= 4
        lam = _root(excess, hi)
        t, q = at(lam)
        total = lam * q / (2 * g)
    else:
        qt = mp.sqrt(mpf(3) / 2 * (sum(v * v for v in s[:3]) + 2 * sum(v * v for v in s[3:])))
        if name in ("J2Plasticity", "PhysicalJ2"):
            kappa = _voce(law)
            total = _root(lambda p: qt - 3 * g * p - kappa(p), qt / (3 * g))
        elif name == "Chaboche":
            c, gam = [mpf(float(v)) for v in law.C], [mpf(float(v)) for v in law.gamma]
            sy, qq, b = mpf(float(law.sy)), mpf(float(law.Q)), mpf(float(law.b))
            total = _root(lambda p: qt - (3 * g + sum(ci / (1 + gi * p) for ci, gi in zip(c, gam, strict=True))) * p
                          - sy - qq * (1 - mp.exp(-b * p)), qt / (3 * g))
        else:
            ref = mpf(1e8)
            if name == "NortonBaileyCreep":                           # from rest both hardening rules agree
                rate = lambda q: mpf(1e-5) * (q / ref) ** 4 * (mpf(DT) / 10) ** mpf(0.4)          # noqa: E731
            else:
                rate = lambda q: mpf(1e-6) * mpf(DT) * (q / ref) ** 5                             # noqa: E731
            sy, h = mpf(SY), mpf(1e9)
            flow = lambda q: rate(q) + ((q - sy) / h if name == "CreepPlasticJ2" and q > sy else 0)      # noqa: E731
            total = flow(_root(lambda q: qt - 3 * g * flow(q) - q, qt))
        t = [(1 - 3 * g * total / qt) * v for v in s]
    return np.array([float(v + (k * tr if i < 3 else 0)) for i, v in enumerate(t)]), float(total)


def amount(name: str, state: Any) -> np.ndarray:
    if name in PLASTIC:
        return np.asarray(state["alpha"])
    return np.asarray(state["p_cr"]) + (np.asarray(state["alpha"]) if name == "CreepPlasticJ2" else 0.0)


def errors(name: str, size: float, n: int) -> tuple[float, float]:
    """Largest error of the stress over the trial stress, and of the inelastic strain over the total strain."""
    law, eps = LAWS[name], strains(size, 200, 3)
    r = evaluate(law, eps)
    assert np.isfinite(r.stress).all() and np.isfinite(r.tangent).all()
    p, worst = amount(name, r.trial_state), [0.0, 0.0]
    for i in range(n):
        ref, total = exact(name, law, eps[i])
        g = float(law.mu if name == "J2Plasticity" else law.G)
        trial = max(2 * g, 3 * float(law.K)) * np.abs(eps[i]).max()
        worst = [max(worst[0], float(np.abs(r.stress[i] - ref).max()) / trial), max(worst[1], abs(p[i] - total) / size)]
    return worst[0], worst[1]


# ---------------------------------------------------------------------------------------------- LI1
@pytest.mark.parametrize("name", list(LAWS))
def test_li1_every_law_answers_and_answers_right(name: str) -> None:
    with mp.workdps(40):
        found = [errors(name, size, 8) for size in SIZES]
    print(f"LI1 {name}: " + ", ".join(f"{s:.0e}: {a / EPS:.1f} and {b / EPS:.1f} eps" for s, (a, b) in
                                      zip(SIZES, found, strict=True)))
    assert max(max(v) for v in found) <= 16 * EPS


# ---------------------------------------------------------------------------------------------- LI2
@pytest.mark.parametrize("name", list(LAWS))
def test_li2_negative_controls(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(constitutive, "LOCAL_ROUNDING", 0.0)                                # the former criterion
    refused = []
    for size in SIZES:
        try:
            evaluate(LAWS[name], strains(size, 200, 3))
        except ReturnMappingFailure:
            refused.append(size)
    monkeypatch.setattr(constitutive, "LOCAL_ROUNDING", 1e-3)                               # one that ends too early
    with mp.workdps(40):
        early = max(max(errors(name, size, 8)) for size in SIZES)
    print(f"LI2 {name}: refused at {refused} before; an early end errs by {early / EPS:.0e} eps")
    assert refused and early > 16 * EPS


# ---------------------------------------------------------------------------------------------- LI3
@pytest.mark.parametrize("name", PLASTIC)
def test_li3_same_bits_at_ordinary_strains(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    law = LAWS[name]
    for size in (1e-3, 1e-2, 0.1):
        out = []
        for value in (0.0, 4.0 * EPS):
            monkeypatch.setattr(constitutive, "LOCAL_ROUNDING", value)
            first = evaluate(law, strains(size, 500, 5))
            second = evaluate(law, strains(size, 500, 6), first.trial_state)
            out.append([a for r in (first, second) for a in (r.stress, r.tangent, *r.trial_state.values())])
        assert all(np.array_equal(a, b) for a, b in zip(*out, strict=True))


# ---------------------------------------------------------------------------------------------- LI4
COLLAPSED = pytest.mark.xfail(strict=True, raises=StepRejected, reason="load of seven to ten times the collapse load")


def _beam(m: Mesh, law: Any, factors: np.ndarray, load: float
          ) -> tuple[HistoryProblem, np.ndarray, tuple[np.ndarray, np.ndarray]]:
    x = m.points[:, 0]
    left, end = np.flatnonzero(x < 1e-9), np.flatnonzero(x > 3.0 - 1e-9)
    held = np.concatenate([m.dim * left + k for k in range(m.dim)])
    f = np.zeros(m.n_nodes * m.dim)
    f[m.dim * end + 1] = -load / len(end)
    return HistoryProblem(m, law, on_outside="ignore", scale=factors), f, (held, np.zeros(len(held)))


def _registered(kind: str) -> tuple[Mesh, np.ndarray]:
    if kind == "T6":
        m = perturb(rectangle(16, 5, 3.0, 1.0, element="T6"), 0.02, seed=1)
        return m, np.random.default_rng(2).choice([1e-6, 1e-3, 0.1, 1.0], m.n_cells, p=[0.15, 0.1, 0.15, 0.6])
    m = perturb(box(8, 3, 3, 3.0, 1.0, 1.0, element="H8"), 0.02, seed=1)
    return m, np.random.default_rng(4).choice([1e-6, 1e-3, 0.1, 1.0], m.n_cells, p=[0.1, 0.1, 0.1, 0.7])


@pytest.mark.parametrize(("kind", "name"), [pytest.param("T6", "PhysicalJ2", marks=COLLAPSED),
                                            pytest.param("T6", "Chaboche", marks=COLLAPSED), ("H8", "PhysicalJ2")])
def test_li4_beams_with_nearly_empty_cells(kind: str, name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    m, w = _registered(kind)
    p, f, hold = _beam(m, LAWS[name], w, 2.5e7)
    with monkeypatch.context() as before:
        before.setattr(constitutive, "LOCAL_ROUNDING", 0.0)
        with pytest.raises(StepRejected, match="return"):
            p.step(TimeStep(0.0, DT), 0.5 * f, hold, max_iter=100)
    ends = []
    for start in ("auto", "boundary"):
        p, f, hold = _beam(m, LAWS[name], w, 2.5e7)
        r = [p.step(TimeStep(float(n), DT), a * f, hold, start=start, max_iter=100) for n, a in enumerate((0.5, 0.8, 1.0))]
        ends.append(p.u.copy())
    print(f"LI4 {name}, {kind}: {[x.iterations for x in r]} iterations, largest displacement {np.abs(p.u).max():.2g}, "
          f"the two starts {np.abs(ends[0] - ends[1]).max() / np.abs(ends[0]).max():.1e} apart")
    assert np.abs(ends[0] - ends[1]).max() <= 1e-6 * np.abs(ends[0]).max()


# --------------------------------------------------------------------------------- LI4b (after the first run)
@pytest.mark.parametrize("name", ["PhysicalJ2", "Chaboche"])
def test_li4b_random_designs_at_a_load_they_carry(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    m = perturb(rectangle(16, 5, 3.0, 1.0, element="T6"), 0.02, seed=1)
    x = m.points[m.cells][:, :, 0]
    ends = ((x > 3.0 - 1e-9) | (x < 1e-9)).any(1)
    refused, apart, tip = [0, 0], [], []
    for seed in range(12):
        w = np.random.default_rng(seed).choice([1e-6, 1e-3, 0.1, 1.0], m.n_cells, p=[0.15, 0.1, 0.15, 0.6])
        w[ends] = 1.0                                                 # what is held and loaded is solid
        u = []
        for value, start in ((0.0, "auto"), (4.0 * EPS, "auto"), (4.0 * EPS, "tangent")):
            monkeypatch.setattr(constitutive, "LOCAL_ROUNDING", value)
            p, f, hold = _beam(m, LAWS[name], w, 4e6)
            try:
                for n, a in enumerate((0.5, 1.0, 0.0, -0.5)):
                    p.step(TimeStep(float(n), DT), a * f, hold, start=start, max_iter=100)
                    if n == 1:
                        tip.append(np.abs(p.u[f != 0]).max())
                u.append(p.u.copy())
            except StepRejected:
                refused[value > 0] += 1
        apart.append(np.abs(u[-1] - u[-2]).max() / np.abs(u[-1]).max())
    print(f"LI4b {name}: refused {refused[0]} of 12 designs before, {refused[1]} now; deflection {np.median(tip):.2g} of a "
          f"length of 3; the two starts {max(apart):.1e} apart")
    assert refused[0] > 0 and refused[1] == 0 and max(apart) <= 1e-6
