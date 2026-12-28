"""Inelastic laws against an independent code: NEML 1.5 (Argonne National Laboratory, MIT licence)
(docs/foundations/prereg/SB4_neml.md, NL1-NL8). Without NEML nothing here is verified, and the report of the run says
so.

Both codes integrate the same differential equations with backward Euler, so equal steps have to give equal stresses,
not only similar curves. What has to be converted between the two is in :data:`CONVERSIONS`."""
from __future__ import annotations

import importlib.util
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep
from toporlogy.core.creep import R_GAS, ArrheniusFactor, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.viscoplastic import Perzyna, PhysicalJ2

HAVE = importlib.util.find_spec("neml") is not None
pytestmark = [pytest.mark.neml, pytest.mark.skipif(not HAVE, reason="NEML is not installed (Python 3.8 to 3.11)")]

CONVERSIONS = {
    "units": "MPa, s, K in both codes",
    "vectors": "NEML takes Mandel vectors [11, 22, 33, 23, 13, 12] with the factor sqrt(2) on the shear components of "
               "stress and strain; toporlogy takes tensors and returns Voigt stresses without a factor",
    "tangent": "NEML returns it in the Mandel basis: C_voigt becomes diag(m) C diag(m) with m = (1, 1, 1, sqrt 2, …)",
    "Voce hardening": "NEML: s0 + R (1 - exp(-d alpha)); toporlogy: saturation_stress = s0 + R",
    "backstress": "NEML stores the opposite sign and one tensor per term; toporlogy the sum",
    "state of creep and plasticity": "NEML 1.5.4 stores the strain without creep and then the history of the plastic "
                                     "model, but names them the other way round (NL9)",
    "Perzyna": "NEML writes the flow with the Frobenius norm of the stress: its eta is s (2/3)^((n + 1)/(2 n)) of the "
               "law dp/dt = ((q - kappa)/s)^n",
    "Norton creep": "NEML: A q^n; toporlogy: A (q/sigma_ref)^n"}

K, G, SY = 160e3, 80e3, 400.0                                                                    # synthetic metal, MPa
E, NU = 9 * K * G / (3 * K + G), (3 * K - 2 * G) / (2 * (3 * K + G))
A_CR, N_CR = 1e-3, 5.0                                                                 # creep: 1e-3 /s at the stress SY
Q_CR, T_CR = 3.0e5, 550.0                                                                          # J/mol, K
TIGHT = {"rtol": 1e-12, "atol": 1e-10}


def pairs() -> dict[str, tuple[Any, Any]]:
    """name → (law of toporlogy, model of NEML) with converted parameters."""
    from neml import creep, elasticity, general_flow, hardening, interpolate, models, ri_flow, surfaces, visco_flow
    el = elasticity.IsotropicLinearElasticModel(E, "youngs", NU, "poissons")
    iso = surfaces.IsoJ2()

    def j2(h: Any) -> Any:
        return models.SmallStrainRateIndependentPlasticity(el, ri_flow.RateIndependentAssociativeFlow(iso, h), **TIGHT)

    def backstress(h: Any, C: list[float], g: list[float]) -> Any:
        law = hardening.Chaboche(h, C, [hardening.ConstantGamma(x) for x in g], [0.0] * len(C), [1.0] * len(C))
        return models.SmallStrainRateIndependentPlasticity(
            el, ri_flow.RateIndependentNonAssociativeHardening(surfaces.IsoKinJ2(), law), **TIGHT)

    def viscous(n: float, eta: float) -> Any:
        flow = visco_flow.PerzynaFlowRule(iso, hardening.LinearIsotropicHardeningRule(SY, 2000.0),
                                          visco_flow.GPowerLaw(n, eta))
        return models.GeneralIntegrator(el, general_flow.TVPFlowRule(el, flow), **TIGHT)

    def creeping(base: Any, A: Any) -> Any:
        law = creep.J2CreepModel(creep.PowerLawCreep(A, N_CR), rtol=1e-13, atol=1e-16)
        return models.SmallStrainCreepPlasticity(el, base, law, **TIGHT)
    elastic = models.SmallStrainElasticity(el)
    arrhenius = ArrheniusFactor(Q_CR, T_CR)
    hot = [500.0, 550.0, 600.0]
    eta = {n: SY * (2.0 / 3.0) ** ((n + 1.0) / (2.0 * n)) for n in (1.0, 5.0)}
    return {
        "J2 linear": (PhysicalJ2(K, G, SY, hardening=2000.0), j2(hardening.LinearIsotropicHardeningRule(SY, 2000.0))),
        "J2 Voce": (PhysicalJ2(K, G, SY, saturation_stress=SY + 200.0, saturation_rate=50.0),
                    j2(hardening.VoceIsotropicHardeningRule(SY, 200.0, 50.0))),
        "Armstrong-Frederick": (Chaboche(K, G, SY, C=(60e3,), gamma=(600.0,)),
                                backstress(hardening.LinearIsotropicHardeningRule(SY, 0.0), [60e3], [600.0])),
        "Chaboche": (Chaboche(K, G, SY, C=(60e3, 10e3), gamma=(600.0, 60.0), Q=60.0, b=8.0),
                     backstress(hardening.VoceIsotropicHardeningRule(SY, 60.0, 8.0), [60e3, 10e3], [600.0, 60.0])),
        "Perzyna 5": (Perzyna(K, G, SY, 2000.0, 1.0, SY, 5.0), viscous(5.0, eta[5.0])),
        "Perzyna 1": (Perzyna(K, G, SY, 2000.0, 1.0, SY, 1.0), viscous(1.0, eta[1.0])),
        "Norton creep": (NortonCreep(K, G, A_CR, SY, N_CR), creeping(elastic, A_CR / SY ** N_CR)),
        "Norton creep, Arrhenius": (
            NortonCreep(K, G, A_CR, SY, N_CR, arrhenius=arrhenius),
            creeping(elastic, interpolate.PiecewiseLinearInterpolate(hot, [
                A_CR / SY ** N_CR * float(np.exp(-Q_CR / R_GAS * (1.0 / t - 1.0 / T_CR))) for t in hot]))),
        "creep and J2": (CreepPlasticJ2(K, G, A_CR, SY, N_CR, SY, hardening=2000.0),
                         creeping(j2(hardening.LinearIsotropicHardeningRule(SY, 2000.0)), A_CR / SY ** N_CR))}


NAMES = ("J2 linear", "J2 Voce", "Armstrong-Frederick", "Chaboche", "Perzyna 5", "Perzyna 1", "Norton creep",
         "Norton creep, Arrhenius", "creep and J2")
RATE = NAMES[4:]
_P = np.array([[0.7, 0.35, -0.2], [0.35, -0.4, 0.25], [-0.2, 0.25, 0.1]])
_Q = np.array([[-0.2, 0.5, 0.3], [0.5, 0.6, -0.1], [0.3, -0.1, -0.3]])
_P, _Q = _P / np.linalg.norm(_P), _Q / np.linalg.norm(_Q)
Path = tuple[np.ndarray, np.ndarray, np.ndarray]                                       # strains, times, temperatures


def ramp(corners: list[tuple[float, np.ndarray]], steps: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Straight lines between (time, strain) corners, starting at zero."""
    eps, t, at, now = [], [], np.zeros((3, 3)), 0.0
    for (end, to), n in zip(corners, steps, strict=True):
        s = np.arange(1, n + 1) / n
        eps.extend(at + x * (to - at) for x in s)
        t.extend(now + x * (end - now) for x in s)
        at, now = to, end
    return np.array(eps), np.array(t)


def paths(n: int = 240) -> dict[str, Path]:
    """The load histories of section 2.1 of the implementation program, strain driven."""
    s = np.arange(1, n + 1) / n
    e = 0.012
    uni = np.diag([1.0, -0.4, -0.4])
    shear = np.array([[0.0, 0.6, 0.0], [0.6, 0.0, 0.0], [0.0, 0.0, 0.0]])
    out: dict[str, tuple[np.ndarray, np.ndarray]] = {
        "monotonic": (e * s[:, None, None] * uni, s),
        "cyclic": (e * np.sin(6.0 * np.pi * s)[:, None, None] * _P, s),
        "non-proportional": ramp([(0.25, e * _P), (0.5, e * (0.6 * _P + 0.8 * _Q)), (0.75, e * (-0.5 * _P + 0.5 * _Q)),
                                  (1.0, np.zeros((3, 3)))], [n // 4] * 4),
        "tension and torsion out of phase": (
            e * (np.sin(4.0 * np.pi * s)[:, None, None] * uni + (1.0 - np.cos(4.0 * np.pi * s))[:, None, None] * shear),
            s)}
    hold = np.geomspace(1e-3, 1e3, n // 2)
    up, tu = ramp([(0.1, e * _P)], [n // 2])
    out["relaxation"] = (np.concatenate([up, np.repeat(up[-1:], len(hold), axis=0)]), np.concatenate([tu, 0.1 + hold]))
    parts = [(1e-4, 0.25), (1e-1, 0.5), (1e2, 0.75), (1e-4, 1.0)]                       # strain rate, end of the part
    corners, now, before = [], 0.0, 0.0
    for rate, end in parts:
        now += (end - before) * e / rate
        corners.append((now, end * e * _P))
        before = end
    out["jumps of the strain rate"] = ramp(corners, [n // 4] * 4)
    full = {k: (eps, t, np.full(len(t), T_CR)) for k, (eps, t) in out.items()}
    eps, t, _ = full["relaxation"]
    full["jumps of the temperature"] = (eps, t, np.array([(500.0, 550.0, 600.0, 550.0)[(4 * i) // len(t)]
                                                          for i in range(len(t))]))
    return full


def ours(law: Any, path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mandel stresses (n, 6), Mandel tangents (n, 6, 6) and plastic strains alpha (n,)."""
    eps, t, temp = path
    st = law.initial_state(1)
    sig, tan, al = [], [], []
    before = 0.0
    for k in range(len(t)):
        step = TimeStep(before, float(t[k]) - before, float(temp[k]), float(temp[k]))     # constant inside a step
        r = law.evaluate(Kinematics(eps[k][None], "small"), None, st, MaterialRequest(step=step))
        st = {q: np.array(v, copy=True) for q, v in r.trial_state.items()}
        sig.append(T.tensor_to_mandel(T.voigt_to_stress(r.stress[0])))
        tan.append(T.stiffness_to_mandel(r.tangent[0]))
        al.append(float(st["alpha"][0]) if "alpha" in st else np.nan)
        before = float(t[k])
    return np.array(sig), np.array(tan), np.array(al)


def place_of_alpha(model: Any) -> int | None:
    """Entry of NEML's store with the equivalent plastic strain (:data:`CONVERSIONS`, last item)."""
    names = model.report_internal_variable_names()
    if "alpha" not in names:
        return None
    return len(names) - 1 if "plastic_strain_5" in names else names.index("alpha")


def theirs(model: Any, path: Path, strain: Callable[[np.ndarray], np.ndarray] = T.tensor_to_mandel
           ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    eps, t, temp = path
    place = place_of_alpha(model)
    h, s, e0, u, p = model.init_store(), np.zeros(6), np.zeros(6), 0.0, 0.0
    sig, tan, al = [], [], []
    before = 0.0
    for k in range(len(t)):
        e = np.asarray(strain(eps[k]))
        s, h, A, u, p = model.update_sd(e, e0, float(temp[k]), float(temp[k]), float(t[k]), before, s, h, u, p)
        sig.append(np.array(s))
        tan.append(np.array(A))
        al.append(np.nan if place is None else float(h[place]))
        e0, before = e, float(t[k])
    return np.array(sig), np.array(tan), np.array(al)


def gap(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).max() / np.abs(b).max())


EVERY = ("monotonic", "cyclic", "non-proportional", "tension and torsion out of phase")
CASES = [(law, path) for law in NAMES for path in EVERY]
CASES += [(law, path) for law in RATE for path in ("relaxation", "jumps of the strain rate")]
CASES.append(("Norton creep, Arrhenius", "jumps of the temperature"))


AT_THE_KINK = ("Perzyna 1", "relaxation")
KINK = [pytest.mark.rounding_level,
        pytest.mark.xfail(strict=True, raises=(AssertionError, RuntimeError),        # NEML sometimes gives up there
                          reason="pre-registered NL2 failed on the first run (24 Dec 2026): after a long hold "
                          "the stress rests on the yield surface to the last bit, where the tangent jumps; one code is a "
                          "rounding above it, the other below")]


@pytest.mark.parametrize(("law", "path"), [pytest.param(*c, marks=KINK if c == AT_THE_KINK else ()) for c in CASES],
                         ids=[f"{a}: {b}" for a, b in CASES])
def test_nl1_to_nl3_same_steps_same_stress(law: str, path: str) -> None:
    mine, other = pairs()[law]
    way = paths()[path]
    (s, C, a), (s_, C_, a_) = ours(mine, way), theirs(other, way)
    ds, dc = gap(s, s_), gap(C, C_)
    eps = way[0]
    tr = np.einsum("nii->n", eps)[:, None, None]
    elastic = T.tensor_to_mandel(2.0 * G * eps + (K - 2.0 * G / 3.0) * tr * np.eye(3))
    da = float("nan") if np.isnan(a).any() or np.isnan(a_).any() else gap(a, a_)
    print(f"NL1 {law}, {path}: stress {ds:.1e}, tangent {dc:.1e}, plastic strain {da:.1e}; largest stress "
          f"{np.abs(s_).max():.0f} MPa, elastic {np.abs(elastic).max():.0f} MPa")
    assert gap(elastic, s_) > 0.05                                                     # the inelastic part is at work
    assert ds <= 1e-9 and dc <= 1e-7 and not da > 1e-9


def test_nl2b_post_hoc_tangent_where_it_has_one_value() -> None:
    """After run 1: the pair of :data:`AT_THE_KINK`, the tangent only in the steps with an overstress that both codes
    see. In the others NEML answers with the elastic tangent."""
    mine, other = pairs()[AT_THE_KINK[0]]
    way = paths()[AT_THE_KINK[1]]
    (s, C, a), (s_, C_, a_) = ours(mine, way), theirs(other, way)

    def overstress(sig: np.ndarray, alpha: np.ndarray) -> np.ndarray:
        d = T.deviator(T.mandel_to_tensor(sig))
        return np.asarray(np.sqrt(1.5 * np.einsum("nij,nij->n", d, d)) - (SY + 2000.0 * alpha))
    over = np.minimum(overstress(s, a), overstress(s_, a_))
    kink = np.abs(over) <= 1e-9 * SY
    diff = np.abs(C - C_).max(axis=(1, 2)) / np.abs(C_).max()
    elastic = T.stiffness_to_mandel(mine.Ce6)
    print(f"NL2b: {kink.sum()} of {len(kink)} steps on the yield surface; elsewhere {diff[~kink].max():.1e}; stress "
          f"{gap(s, s_):.1e}, plastic strain {gap(a, a_):.1e}")
    assert gap(s, s_) <= 1e-9 and gap(a, a_) <= 1e-9
    assert diff[~kink].max() <= 1e-7 and (~kink).sum() >= 100
    assert max(gap(C_[k], elastic) for k in np.flatnonzero(kink & (diff > 1e-7))) <= 1e-12


def test_nl9_post_hoc_where_neml_keeps_the_plastic_strain() -> None:
    """After run 1: the strain without creep in the store of NEML's combined model, given to its plastic model alone,
    returns the same stress and, as plastic strain, the last entry of the store. toporlogy takes no part in this."""
    both, alone = pairs()["creep and J2"][1], pairs()["J2 linear"][1]
    eps, t, temp = paths()["cyclic"]
    h, s, e0, u, p = both.init_store(), np.zeros(6), np.zeros(6), 0.0, 0.0
    h1, s1, f0, u1, p1 = alone.init_store(), np.zeros(6), np.zeros(6), 0.0, 0.0
    before, worst = 0.0, 0.0
    for k in range(len(t)):
        e = np.asarray(T.tensor_to_mandel(eps[k]))
        args = (float(temp[k]), float(temp[k]), float(t[k]), before)
        s, h, _, u, p = both.update_sd(e, e0, *args, s, h, u, p)
        f = np.array(h[6:12])
        s1, h1, _, u1, p1 = alone.update_sd(f, f0, *args, s1, h1, u1, p1)
        worst = max(worst, float(np.abs(s1 - s).max()) / SY, abs(float(h1[-1]) - float(h[-1])))
        e0, f0, before = e, f, float(t[k])
    print(f"NL9: {worst:.1e}; plastic strain at the end {float(h[-1]):.4f}")
    assert worst <= 1e-9 and float(h[-1]) > 0.05


def test_nl4_a_missing_shear_factor_is_seen() -> None:
    mine, other = pairs()["J2 linear"]
    way = paths()["non-proportional"]
    s, _, _ = ours(mine, way)
    wrong, _, _ = theirs(other, way, lambda e: T.tensor_to_mandel(e) / np.array([1.0, 1.0, 1.0, *[np.sqrt(2.0)] * 3]))
    print(f"NL4: {gap(s, wrong):.1e}")
    assert gap(s, wrong) > 1e-2


def test_nl5_an_unconverted_viscosity_is_seen() -> None:
    _, other = pairs()["Perzyna 5"]
    way = paths()["cyclic"]
    s_, _, _ = theirs(other, way)
    wrong, _, _ = ours(Perzyna(K, G, SY, 2000.0, 1.0, SY * (2.0 / 3.0) ** 0.6, 5.0), way)
    print(f"NL5: {gap(wrong, s_):.1e}")
    assert gap(wrong, s_) > 1e-3


def test_nl6_a_wrong_parameter_is_seen() -> None:
    _, other = pairs()["Chaboche"]
    way = paths()["cyclic"]
    s_, _, _ = theirs(other, way)
    wrong, _, _ = ours(Chaboche(K, G, SY, C=(60e3, 10e3), gamma=(606.0, 60.0), Q=60.0, b=8.0), way)
    print(f"NL6: {gap(wrong, s_):.1e}")
    assert gap(wrong, s_) > 1e-4


def test_nl7_the_agreement_is_one_of_the_steps() -> None:
    """With twice the steps the other code gives another stress: the agreement of NL1 is not that of two fine
    solutions."""
    mine, other = pairs()["Chaboche"]
    s, _, _ = ours(mine, paths(240)["cyclic"])
    s_, _, _ = theirs(other, paths(480)["cyclic"])
    print(f"NL7: {gap(s, s_[1::2]):.1e}")
    assert gap(s, s_[1::2]) > 1e-5


def test_nl8_every_conversion_is_written_down() -> None:
    assert set(CONVERSIONS) == {"units", "vectors", "tangent", "Voce hardening", "backstress", "Perzyna",
                                "Norton creep", "state of creep and plasticity"}
    assert set(pairs()) == set(NAMES)
