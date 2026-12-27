"""Limits of the material laws and the guard of the history solver (docs/foundations/prereg/SB2_validity.md, VD1-VD18)."""
from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from typing import Any

import mpmath as mp
import numpy as np
import pytest
from scipy.optimize import brentq

from toporlogy.core import tensor as T
from toporlogy.core import validity as V
from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.constitutive import (Kinematics, MaterialRequest, NeoHooke, SaintVenantKirchhoff, TimeStep)
from toporlogy.core.creep import NortonBaileyCreep, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.finite_plasticity import FiniteJ2Hencky, FinitePerzynaHencky
from toporlogy.core.hyperelastic import ArrudaBoyce, FiberTension, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle

K, G, SY = 160e9, 80e9, 400e6                               # synthetic metal [Pa]
KR, GR = 1e9, 1e6                                           # synthetic rubber [Pa]


def svk(nu: float = 0.3) -> SaintVenantKirchhoff:
    return SaintVenantKirchhoff(isotropic_stiffness(E=1.0, nu=nu))


def rubbers() -> dict[str, Any]:
    return {"MooneyRivlin": MooneyRivlin(0.5 * GR, 0.0, KR), "MooneyRivlin C01": MooneyRivlin(0.35 * GR, 0.15 * GR, KR),
            "Gent": Gent(GR, 20.0, KR), "Yeoh": Yeoh(0.5 * GR, 0.01 * GR, 0.002 * GR, KR), "ArrudaBoyce": ArrudaBoyce(GR, 8.0, KR), "Ogden": Ogden([0.7 * GR], [2.0], KR)}


# ------------------------------------------------------------------------------------------------ ellipticity
@pytest.mark.parametrize("name", [*rubbers(), "FiniteJ2Hencky"])
def test_vd1_uniform_expansion_exact(name: str) -> None:
    model = FiniteJ2Hencky(K, G, 1e30) if name == "FiniteJ2Hencky" else rubbers()[name]
    g, k = (G, K) if name == "FiniteJ2Hencky" else (model.mu0, model.kappa)
    exact = math.exp(1.0 / 3.0 + 4.0 * g / (9.0 * k))
    lost = V.ellipticity_range(model, ("uniform expansion",))["uniform expansion"].lost_at
    assert lost is not None
    print(f"VD1 {name}: lost at {lost:.7f}, exact {exact:.7f}, error {abs(lost / exact - 1):.1e}")
    assert abs(lost / exact - 1.0) <= 2e-6


def _svk_smallest(t: float, lam: float = 1.5, mu: float = 1.0) -> float:
    """Smallest eigenvalue of the acoustic tensor of the SVK law at F = diag(t, 1, 1), written out by hand: with
    N = (c, s, 0), Q = (N·SN) I + (λ + μ) FN ⊗ FN + μ F Fᵀ."""
    c = np.linspace(0.0, 1.0, 200001)
    s2 = 1.0 - c * c
    e = 0.5 * (t * t - 1.0)
    q0 = (lam + 2.0 * mu) * e * c * c + lam * e * s2
    a11 = q0 + (lam + mu) * t * t * c * c + mu * t * t
    a22 = q0 + (lam + mu) * s2 + mu
    a12sq = ((lam + mu) * t) ** 2 * c * c * s2
    low = 0.5 * (a11 + a22) - np.sqrt(0.25 * (a11 - a22) ** 2 + a12sq)
    return float(min(low.min(), (q0 + mu).min()))


def test_vd2_saint_venant_kirchhoff_exact() -> None:
    lam, mu = 1.5, 1.0                                                                       # ν = 0.3
    exact = {"uniform compression": math.sqrt((3 * lam + 2 * mu) / (3 * lam + 4 * mu)),
             "uniaxial strain, compression": brentq(_svk_smallest, 0.5, 0.99, xtol=1e-12)}
    got = V.ellipticity_range(svk(), tuple(exact))
    for name, x in exact.items():
        lost = got[name].lost_at
        assert lost is not None
        print(f"VD2 {name}: lost at {lost:.7f}, by hand {x:.7f}, error {abs(lost / x - 1):.1e}")
        assert abs(lost / x - 1.0) <= 2e-6


ENERGY = {**{k: (lambda k=k: rubbers()[k]) for k in rubbers()}, "NeoHooke": lambda: NeoHooke(0.3), "SVK": svk,
          "FiberTension": lambda: FiberTension(MooneyRivlin(0.5 * GR, 0.0, KR), 2.0 * GR, 1.0, (0.6, 0.8, 0.0))}


def _second_difference(model: Any, F: np.ndarray, a: np.ndarray, N: np.ndarray, h: float = 2e-3) -> float:
    """d²ψ/ds² of the energy along F + s a ⊗ N, fourth-order differences."""
    s = np.array([-2.0, -1.0, 0.0, 1.0, 2.0]) * h
    H = F - np.eye(3) + s[:, None, None] * np.outer(a, N)
    psi = model.evaluate(Kinematics(H, "finite"), None, model.initial_state(5), MaterialRequest(energy=True)).energy
    return float(np.array([-1.0, 16.0, -30.0, 16.0, -1.0]) @ psi / (12.0 * h * h))


@pytest.mark.parametrize("name", ENERGY)
def test_vd3_acoustic_tensor_is_the_second_derivative_of_the_energy(name: str) -> None:
    rng, model, worst = np.random.default_rng(3), ENERGY[name](), 0.0
    for _ in range(20):
        F = np.eye(3) + 0.25 * rng.uniform(-1.0, 1.0, (3, 3))
        a, N = rng.normal(size=3), rng.normal(size=3)
        a, N = a / np.linalg.norm(a), N / np.linalg.norm(N)
        Q = V.finite_acoustic_tensor(model, F, N)[0, 0]
        size = float(np.linalg.eigvalsh(0.5 * (Q + Q.T))[-1])
        worst = max(worst, abs(float(a @ Q @ a) - _second_difference(model, F, a, N)) / size)
    print(f"VD3 {name}: {worst:.1e}")
    assert worst <= 1e-6


POLYCONVEX, NOT_POLYCONVEX = (1.5, 2.0, 4.0, -3.0, -5.0), (0.5, 1.0, 1.4, -1.0, -2.0, -2.9)


@pytest.mark.filterwarnings("ignore::toporlogy.core.validity.ValidityWarning")
@pytest.mark.parametrize("alpha", POLYCONVEX)
def test_vd4_polyconvex_exponents_never_lose_ellipticity(alpha: float) -> None:
    rng = np.random.default_rng(4)
    x = rng.uniform(-1.5, 1.5, (4000, 3))
    x = x[x.sum(axis=1) <= 1.0][:2000]                                                      # J ≤ e
    F = np.exp(x)[:, None, :] * np.linalg.qr(rng.normal(size=(len(x), 3, 3)))[0]
    m = V.ellipticity_margin(Ogden([1.0], [alpha], 1e-6), F, directions=200)
    print(f"VD4 alpha {alpha:g}: smallest margin {m.min():.2e} in {len(x)} states")
    assert V.ogden_term_polyconvex(alpha) and m.min() > 0.0


def _first_loss(alpha: float) -> float:
    """Isochoric tension at which d²W/dt² of the term vanishes when only the stretched direction moves."""
    b = abs(alpha)
    return ((b / 3 + 1) / (1 - 2 * b / 3)) ** (2 / (3 * b)) if alpha > 0 else ((2 * b / 3 + 1) / (1 - b / 3)) ** (2 / (3 * b))


@pytest.mark.filterwarnings("ignore::toporlogy.core.validity.ValidityWarning")
@pytest.mark.parametrize("alpha", NOT_POLYCONVEX)
def test_vd4_other_exponents_lose_ellipticity(alpha: float) -> None:
    got = V.ellipticity_range(Ogden([1.0], [alpha], 1e-6), ("isochoric tension",))["isochoric tension"].lost_at
    print(f"VD4 alpha {alpha:g}: lost at {got}, at the latest expected at {_first_loss(alpha):.4f}")
    assert not V.ogden_term_polyconvex(alpha)
    assert got is not None and got <= _first_loss(alpha) * (1.0 + 1e-5)


@pytest.mark.parametrize("name", ["MooneyRivlin", "Gent", "Yeoh", "ArrudaBoyce", "Ogden", "NeoHooke"])
def test_vd5_polyconvex_laws_have_no_limit(name: str) -> None:
    model = NeoHooke(0.3) if name == "NeoHooke" else rubbers()[name]
    names = tuple(n for n in V.DEFORMATIONS if n != "uniform expansion" or name == "NeoHooke")
    for n, r in V.ellipticity_range(model, names).items():
        print(f"VD5 {name}, {n}: lost {r.lost_at}, refused {r.refused_at}, checked to {r.checked_to:.4g}")
        assert r.lost_at is None and (r.refused_at is None or name == "Gent")


def test_vd5b_rounding_is_not_a_loss_of_ellipticity() -> None:
    """Added after run 1: the exponential of the fibre energy (convex, so never a loss) grows until the shear stiffness
    drowns in its rounding, then leaves float64."""
    names = tuple(n for n in V.DEFORMATIONS if n != "uniform expansion")
    found = V.ellipticity_range(ENERGY["FiberTension"](), names)
    for n, r in found.items():
        print(f"VD5b FiberTension, {n}: lost {r.lost_at}, refused {r.refused_at}, checked to {r.checked_to:.4g}")
    assert all(r.lost_at is None for r in found.values())
    assert found["isochoric tension"].refused_at is not None


def test_vd6_planted_faults_are_seen(monkeypatch: pytest.MonkeyPatch) -> None:
    # an acoustic tensor without the initial stress calls the SVK law elliptic in every compression
    whole = V._moduli

    def no_stress(model: Any, F: np.ndarray) -> np.ndarray:
        A = whole(model, F)
        S = T.voigt_to_stress(model.evaluate(Kinematics(F - np.eye(3), "finite"), None, {}).stress)
        for i in range(3):
            A[:, i, :, i, :] -= S
        return A
    monkeypatch.setattr(V, "_moduli", no_stress)
    assert V.ellipticity_range(svk(), ("uniform compression",))["uniform compression"].lost_at is None
    # the condition for incompressible bodies, |α| ≥ 1, would call exponents polyconvex that lose ellipticity (VD4)
    wrong = [a for a in NOT_POLYCONVEX if abs(a) >= 1.0]
    assert wrong == [1.0, 1.4, -1.0, -2.0, -2.9] and not any(map(V.ogden_term_polyconvex, wrong))


# ------------------------------------------------------------------------------------------------ chain length
def test_vd7_inverse_langevin() -> None:
    mp.mp.dps = 40
    worst = 0.0
    for x in (1e-6, 1e-3, 0.0299, 0.0301, 0.1, 0.5, 0.9, 0.99, 0.999999):
        b = mp.findroot(lambda y, x=x: mp.coth(y) - 1 / y - mp.mpf(x), mp.mpf(x) * (3 - x * x) / (1 - x * x))
        worst = max(worst, float(abs(mp.mpf(float(V.inverse_langevin(x))) / b - 1)) * (1.0 - x))
    print(f"VD7: {worst:.1e}")
    assert worst <= 1e-13 and float(V.inverse_langevin(0.0)) == 0.0
    with pytest.raises(ValueError):
        V.inverse_langevin(1.0)


@pytest.mark.parametrize("N", [3.0, 8.0, 26.0])
def test_vd8_series_limit_is_the_error_of_the_law(N: float) -> None:
    lam_c = V.series_limit(N)
    t = brentq(lambda x: (x * x + 2.0 / x) / 3.0 - lam_c ** 2, 1.0, 20.0)                     # isochoric tension
    H = np.diag([t - 1.0, t ** -0.5 - 1.0, t ** -0.5 - 1.0])[None]

    def s11(model: Any) -> float:                                      # J = 1: no volumetric stress; S ∝ ∂ψ/∂Ī₁
        return float(model.evaluate(Kinematics(H, "finite")).stress[0, 0])
    series = s11(ArrudaBoyce(GR, N, KR)) / s11(MooneyRivlin(0.5 * GR, 0.0, KR))
    x = lam_c / math.sqrt(N)
    chain = float(V.inverse_langevin(x)) / (3.0 * x)
    print(f"VD8 N = {N:g}: limit {lam_c:.4f} of {math.sqrt(N):.4f}, tension {t:.3f}, error {1 - series / chain:.7f}")
    assert abs((1.0 - series / chain) - 0.01) <= 1e-8


# ------------------------------------------------------------------------------------------------ parameters
UNUSUAL: dict[str, Callable[[], Any]] = {
    "Ogden 0.5": lambda: Ogden([GR], [0.5], KR), "Ogden -0.5": lambda: Ogden([GR, GR], [2.0, -0.5], KR),
    "ArrudaBoyce 1.5": lambda: ArrudaBoyce(GR, 1.5, KR), "Norton": lambda: NortonCreep(K, G, 1e-3, SY, 0.2),
    "NortonBailey": lambda: NortonBaileyCreep(K, G, 1e-3, SY, 0.2, 0.5, 1.0),
    "CreepPlasticJ2": lambda: CreepPlasticJ2(K, G, 1e-3, SY, 0.2, SY), "Perzyna": lambda: Perzyna(K, G, SY, 0.0, 1.0, SY, 0.2),
    "FinitePerzyna": lambda: FinitePerzynaHencky(K, G, SY, 0.0, 1.0, SY, 0.2),
    "Cohesive": lambda: CohesiveLaw(1e15, 30e6, 60e6, 800.0, 300.0, 1.5)}
USUAL: dict[str, Callable[[], Any]] = {
    "Ogden": lambda: Ogden([GR, GR, GR, GR], [1.0, 1.3, 5.0, -2.0], KR), "ArrudaBoyce": lambda: ArrudaBoyce(GR, 8.0, KR),
    "MooneyRivlin": lambda: MooneyRivlin(0.35 * GR, 0.15 * GR, KR), "Norton": lambda: NortonCreep(K, G, 1e-3, SY, 1.0),
    "NortonBailey": lambda: NortonBaileyCreep(K, G, 1e-3, SY, 5.0, 0.4, 1.0),
    "Perzyna": lambda: Perzyna(K, G, SY, 0.0, 1.0, SY, 1.0), "Cohesive": lambda: CohesiveLaw(1e15, 30e6, 60e6, 800.0, 800.0, 1.5)}


@pytest.mark.parametrize("name", UNUSUAL)
def test_vd9_unusual_parameters_warn_once_and_are_accepted(name: str) -> None:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        model = UNUSUAL[name]()
    said = [str(x.message) for x in w if issubclass(x.category, V.ValidityWarning)]
    print(f"VD9 {name}: {said}")
    assert len(said) == 1 and any(x.warn for x in V.limits_of(model))


@pytest.mark.parametrize("name", USUAL)
def test_vd9_usual_parameters_are_silent(name: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert not any(x.warn for x in V.limits_of(USUAL[name]()))


def test_vd9_chains_that_are_straight_at_rest_are_refused() -> None:
    for N in (1.0, 0.5):
        with pytest.raises(ValueError, match="N > 1"):
            ArrudaBoyce(GR, N, KR)
    # the law cannot be written for them: the inverse Langevin function ends where the unloaded chain would be
    with pytest.raises(ValueError):
        V.inverse_langevin(1.0 / math.sqrt(1.0))


def test_vd10_every_condition_has_a_source() -> None:
    from _laws import cases
    models = [c.model for c in cases().values()] + [f() for f in USUAL.values()]
    kinds = set()
    for m in models:
        for x in V.limits_of(m):
            kinds.add(x.kind)
            assert x.source and x.detail and all(math.isfinite(v) for v in x.bounds.values())
    assert kinds == {"bounded", "not proven"}
    small = [m for m in models if getattr(m, "kinematics", None) == "small"]
    assert len(small) >= 15 and all({"rotation", "strain"} <= {x.what for x in V.limits_of(m)} for m in small)
    lost = {x.detail.split(":")[0] for x in V.limits_of(svk(), numeric=True) if x.source == "computed here"}
    assert {"uniform compression", "uniaxial strain, compression"} <= lost


# ------------------------------------------------------------------------------------------------ rotation
def turn(angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


STRONG: dict[str, tuple[Callable[[], Any], float]] = {
    "PhysicalJ2": (lambda: PhysicalJ2(K, G, SY, hardening=2e9), SY), "Perzyna": (lambda: Perzyna(K, G, SY, 2e9, 1.0, SY, 5.0), SY),
    "Chaboche": (lambda: Chaboche(K, G, SY, C=(60e9,), gamma=(600.0,)), SY),
    "Hill48": (lambda: Hill48(K, G, SY, (0.40, 0.55, 0.60, 1.6, 1.5, 1.4)), SY),
    "DruckerPrager": (lambda: DruckerPrager(K, G, 0.2, SY, 2e9), SY),
    "GTN": (lambda: GTN(K, G, SY, 1.5, 1.0, 2.25, 0.02), SY),
    "IsotropicDamage": (lambda: IsotropicDamage(20e9, 12e9, 3e6, 100.0, 0.01), 3e6)}


@pytest.mark.parametrize("name", STRONG)
def test_vd11_the_law_answers_a_rotation_as_predicted(name: str) -> None:
    make, strength = STRONG[name]
    model = make()
    a = V.rotation_limit(model)
    r = model.evaluate(Kinematics((turn(a) - np.eye(3))[None], "small"), None, model.initial_state(1),
                       MaterialRequest(step=TimeStep(0.0, 1.0)))
    s = T.deviator(T.voigt_to_stress(r.stress))[0]
    share = math.sqrt(1.5 * float((s * s).sum())) / strength
    print(f"VD11 {name}: {math.degrees(a):.4f} degrees, von Mises stress {100 * share:.5f} % of the strength")
    assert abs(share / 0.01 - 1.0) <= 1e-4


def test_vd11_laws_without_strength_or_with_large_strains() -> None:
    assert V.rotation_limit(NortonCreep(K, G, 1e-3, SY, 5.0)) == V.DEFAULT_ROTATION
    assert V.rotation_limit(FiniteJ2Hencky(K, G, SY)) == math.inf


# ------------------------------------------------------------------------------------------------ guard
def block(dim: int = 3) -> tuple[Mesh, np.ndarray]:
    m = box(2, 2, 2, 1.0, 1.0, 1.0) if dim == 3 else rectangle(3, 2, 1.0, 1.0)
    return m, np.arange(m.n_nodes * dim)


def moved(m: Mesh, F: np.ndarray) -> np.ndarray:
    return np.asarray((m.points @ (F[:m.dim, :m.dim] - np.eye(m.dim)).T).reshape(-1))


def quiet_or_warned(f: Callable[[], Any]) -> tuple[Any, list[Any]]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = f()
    return out, [x for x in w if issubclass(x.category, V.ValidityWarning)]


@pytest.mark.parametrize("dim", [2, 3])
def test_vd12_rotation_warns_above_the_limit_and_changes_nothing(dim: int) -> None:
    m, pd = block(dim)

    def run(degrees: float, **kw: Any) -> tuple[HistoryProblem, Any]:
        p = HistoryProblem(m, PhysicalJ2(K, G, SY, hardening=2e9), **kw)
        for k in (1, 2, 3):
            r = p.step(TimeStep(float(k - 1), 1.0), None, (pd, moved(m, turn(math.radians(degrees * k / 3)))))
        return p, r
    (_, r), said = quiet_or_warned(lambda: run(0.40))
    assert not said and r.outside == ()
    (p, r), said = quiet_or_warned(lambda: run(1.35))
    assert len(said) == 1 and said[0].category is V.SmallStrainWarning
    print(f"VD12 {dim}-D: {said[0].message}")
    (e,) = r.outside
    assert e.quantity == "rotation" and abs(e.value - math.sin(math.radians(1.35))) <= 1e-12 and e.share == 1.0
    (q, r0), said = quiet_or_warned(lambda: run(1.35, on_outside="ignore"))
    assert not said and r0.outside == ()
    assert np.array_equal(r.stress, r0.stress) and np.array_equal(r.reactions, r0.reactions) and np.array_equal(p.u, q.u)


def test_vd13_stop_commits_nothing_and_advance_ends_at_the_limit() -> None:
    m, pd = block()
    p = HistoryProblem(m, PhysicalJ2(K, G, SY, hardening=2e9), on_outside="stop")
    with pytest.raises(StepRejected, match="outside the range of validity: rotation"):
        p.step(TimeStep(0.0, 1.0), None, (pd, moved(m, turn(math.radians(0.5)))))
    assert not p.u.any() and p.times == [] and p.n_rejected == 1
    assert all(np.array_equal(v, p.model.initial_state(p.ne * p.nq)[k]) for k, v in p.store.committed.items())
    path = p.advance(1.0, 0.25, lambda t: (None, (pd, moved(m, turn(math.radians(t))))), dt_min=1e-3)
    end = math.degrees(V.rotation_limit(p.model))
    print(f"VD13: stopped at {path.t:.4f} degrees of {end:.4f}: {path.reason}")
    assert not path.ok and end - 2e-3 <= path.t <= end * (1 + 1e-4) and "rotation" in path.reason


def test_vd14_a_range_from_outside_replaces_the_default() -> None:
    m, pd = block()
    half = (pd, moved(m, turn(math.radians(0.5))))

    class Box:                                                                                   # as a material card has
        ranges = {"rotation": (0.0, math.radians(1.0))}
    for validity, n in ((None, 1), ({"rotation": (0.0, math.radians(1.0))}, 0), (Box(), 0),
                        ({"rotation": (0.0, math.radians(0.1))}, 1), ({"rotation": (0.0, math.inf)}, 0)):
        _, said = quiet_or_warned(lambda v=validity: HistoryProblem(m, PhysicalJ2(K, G, SY), validity=v).step(
            TimeStep(0.0, 1.0), None, half))
        assert len(said) == n, validity
    for bad in ({"angle": (0.0, 1.0)}, {"strain": (1.0, 0.0)}):
        with pytest.raises(ValueError, match="validity"):
            HistoryProblem(m, PhysicalJ2(K, G, SY), validity=bad)
    with pytest.raises(ValueError, match="on_outside"):
        HistoryProblem(m, PhysicalJ2(K, G, SY), on_outside="raise")


def test_vd15_strain() -> None:
    m, pd = block()
    for e, n in ((0.0499, 0), (0.0501, 1)):
        F = np.diag([1.0 + e, 1.0 - 0.3 * e, 1.0 - 0.3 * e])
        r, said = quiet_or_warned(lambda F=F: HistoryProblem(m, PhysicalJ2(K, G, SY)).step(TimeStep(0.0, 1.0), None,
                                                                                         (pd, moved(m, F))))
        assert len(said) == n and [x.quantity for x in r.outside] == ["strain"] * n
        assert all(abs(x.value - e) <= 1e-12 for x in r.outside)


def test_vd16_other_ranges() -> None:
    m, pd = block()
    F = np.diag([1.0 + 4e-3, 1.0 - 2e-3, 1.0 - 2e-3])                                           # volume kept to 1e-5
    model = PhysicalJ2(K, G, 1e12)
    e = np.diag([4e-3, -2e-3, -2e-3])
    mises = 2.0 * G * math.sqrt(1.5 * float((e * e).sum()))
    t0, dt, hot = 2.0, 0.5, 300.0

    def run(**ranges: tuple[float, float]) -> list[V.Excess]:
        p = HistoryProblem(m, model, validity=ranges)
        r, said = quiet_or_warned(lambda: p.step(TimeStep(t0, dt, hot, hot), None, (pd, moved(m, F))))
        assert len(said) == len(r.outside)
        return list(r.outside)
    cases: list[tuple[str, float, tuple[float, float], tuple[float, float]]] = [
        ("stress", mises, (-1.01 * mises, 0.1 * mises), (-0.99 * mises, 0.99 * mises)), ("rate", 4e-3 / dt, (0.0, 8.1e-3), (0.0, 7.9e-3)),
        ("time", 2.5, (1.0, 2.5), (0.0, 2.4)), ("temperature", hot, (290.0, 300.0), (301.0, 400.0)),
        ("temperature", hot, (300.0, 310.0), (200.0, 299.0))]
    for name, value, inside, outside in cases:
        assert run(**{name: inside}) == []
        (x,) = run(**{name: outside})
        print(f"VD16: {x}")
        assert x.quantity == name and abs(x.value / value - 1.0) <= 1e-9 and x.share == 1.0


def test_vd17_finite_strain_laws_turn_freely_and_have_a_stretch_range() -> None:
    m, pd = block()
    model = FiniteJ2Hencky(K, G, SY, hardening=2e9)
    p = HistoryProblem(m, model)
    r, said = quiet_or_warned(lambda: p.step(TimeStep(0.0, 1.0), None, (pd, moved(m, turn(math.radians(30.0))))))
    assert not said and r.outside == () and np.abs(r.stress).max() <= 1e-9 * SY
    big = Ogden([GR], [2.0], KR)
    F = turn(0.3) @ np.diag([1.5, 1.0 / math.sqrt(1.5), 1.0 / math.sqrt(1.5)])
    for ranges, want in (({"stretch": (0.8, 1.6)}, []), ({"stretch": (0.8, 1.4)}, [1.5]), ({"stretch": (0.9, 1.6)}, [1.5 ** -0.5]),
                         ({"strain": (0.0, 0.41)}, []), ({"strain": (0.0, 0.40)}, [math.log(1.5)])):
        r, _ = quiet_or_warned(lambda v=ranges: HistoryProblem(m, big, validity=v).step(TimeStep(0.0, 1.0), None,
                                                                                       (pd, moved(m, F))))
        assert [round(x.value, 9) for x in r.outside] == [round(x, 9) for x in want]


def test_vd18_only_part_of_the_body() -> None:
    m = rectangle(4, 1, 4.0, 1.0)
    p = HistoryProblem(m, PhysicalJ2(K, G, SY))
    v = np.zeros((p.ne, p.nq))
    v[2] = 2.0
    v[3, 0] = -3.0
    e = V.excess("strain", v, -1.0, 1.0, p.dV)
    assert e is not None and (e.value, e.cell) == (-3.0, 3) and abs(e.share - (0.25 + p.dV[3, 0] / p.dV.sum())) <= 1e-15
    assert V.excess("strain", v, -3.0, 2.0, p.dV) is None
    v[0, 0] = math.nan
    e = V.excess("strain", v, -3.0, 2.0, p.dV)
    assert e is not None and e.cell == 0
