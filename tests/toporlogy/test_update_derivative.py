"""The derivative of a material update against the law itself: equations, tangent, differences, products in both
directions, refusals (docs/foundations/prereg/SC1_update_derivative.md, DC1-DC10)."""
from __future__ import annotations

import math
from collections.abc import Callable
from functools import cache
from typing import Any

import numpy as np
import pytest

import _laws
from toporlogy.core import tensor as T
from toporlogy.core import update_derivative as U
from toporlogy.core.constitutive import J2Plasticity, Kinematics, MaterialRequest, StateStore, TimeStep
from toporlogy.core.creep import ArrheniusFactor, NortonBaileyCreep, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoelastic_aniso import AnisotropicMaxwell
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2

K, G, SY = _laws.K, _laws.G, _laws.SY
POINTS, STEPS = 60, 6

# law → (constructor from the parameters, their values, size of the strain, length of a step in seconds)
Make = Callable[[dict[str, float]], Any]


def _prony(v: dict[str, float], what: str, k: int) -> PronySeries:
    return PronySeries(v[f"{what}_inf"], np.array([v[f"{what}_{i + 1}"] for i in range(k)]),
                       np.array([v[f"{what}_tau_{i + 1}"] for i in range(k)]))


def _chaboche(v: dict[str, float]) -> Chaboche:
    return Chaboche(v["K"], v["G"], v["yield_stress"], (v["C_1"], v["C_2"]), (v["gamma_1"], v["gamma_2"]), v["Q"], v["b"])


ISO = {"K": K, "G": G}
VOCE = {**ISO, "yield_stress": SY, "hardening": 5e8, "saturation_stress": 1.5 * SY, "saturation_rate": 50.0}
LAWS: dict[str, tuple[Make, dict[str, float], float, float]] = {
    "PhysicalJ2": (lambda v: PhysicalJ2(**v), {**ISO, "yield_stress": SY, "hardening": 2e9}, _laws.METAL, 0.0),
    "PhysicalJ2, Voce": (lambda v: PhysicalJ2(**v), VOCE, _laws.METAL, 0.0),
    "Perzyna": (lambda v: Perzyna(**v), {**ISO, "yield_stress": SY, "hardening": 2e9, "tau0": 1.0, "sigma_ref": SY,
                                         "m": 5.0}, _laws.METAL, 0.2),
    "Perzyna, slow": (lambda v: Perzyna(**v), {**ISO, "yield_stress": SY, "hardening": 2e9, "tau0": 1.0, "sigma_ref": SY,
                                               "m": 5.0}, _laws.METAL, 1e6),
    "DruckerPrager": (lambda v: DruckerPrager(**v), {**ISO, "a": 0.8, "b0": SY, "hardening": 2e9, "a_flow": 0.3},
                      _laws.METAL, 0.0),
    "Chaboche": (_chaboche, {**ISO, "yield_stress": SY, "C_1": 60e9, "C_2": 10e9, "gamma_1": 600.0, "gamma_2": 60.0,
                             "Q": 60e6, "b": 8.0}, _laws.METAL, 0.0),
    "Hill48": (lambda v: Hill48(v["K"], v["G"], v["yield_stress"], (0.40, 0.55, 0.60, 1.6, 1.5, 1.4), v["hardening"],
                                rotation=_laws.about(2, 0.5) @ _laws.about(0, 0.3)),
               {**ISO, "yield_stress": SY, "hardening": 2e9}, _laws.METAL, 0.0),
    "NortonCreep": (lambda v: NortonCreep(**v), {**ISO, "A": 1e-3, "sigma_ref": SY, "n": 5.0}, _laws.METAL, 2.0),
    "NortonCreep, Arrhenius": (lambda v: NortonCreep(**v, arrhenius=ArrheniusFactor(3e5, 800.0)),
                               {**ISO, "A": 1e-3, "sigma_ref": SY, "n": 5.0}, _laws.METAL, 2.0),
    "NortonBaileyCreep, strain": (lambda v: NortonBaileyCreep(**v, m=0.5, t_ref=1.0, hardening="strain"),
                                  {**ISO, "B": 1e-3, "sigma_ref": SY, "n": 5.0}, _laws.METAL, 2.0),
    "NortonBaileyCreep, time": (lambda v: NortonBaileyCreep(**v, m=0.5, t_ref=1.0),
                                {**ISO, "B": 1e-3, "sigma_ref": SY, "n": 5.0}, _laws.METAL, 2.0),
    "CreepPlasticJ2": (lambda v: CreepPlasticJ2(**v), {**ISO, "A": 1e-3, "sigma_ref": SY, "n": 5.0, "yield_stress": SY,
                                                       "hardening": 2e9}, _laws.METAL, 1.0),
    "GeneralizedMaxwell": (lambda v: GeneralizedMaxwell(_prony(v, "shear", 2), _prony(v, "bulk", 1)),
                           {"shear_inf": 0.4 * G, "bulk_inf": 0.7 * K, "shear_1": 0.3 * G, "shear_2": 0.3 * G,
                            "shear_tau_1": 0.2, "shear_tau_2": 2.0, "bulk_1": 0.3 * K, "bulk_tau_1": 1.0}, 0.005, 0.4),
    "AnisotropicMaxwell": (lambda v: AnisotropicMaxwell(_laws.orthotropic(), [(0.3 * _laws.orthotropic(), 0.5)]), {},
                           0.005, 0.4),
    "IsotropicDamage": (lambda v: IsotropicDamage(**v, band_width=0.01), {"K": 20e9, "G": 12e9, "tensile_strength": 3e6,
                                                                          "fracture_energy": 100.0}, 5e-4, 0.0),
    "J2Plasticity": (lambda v: J2Plasticity(0.3, v["yield_stress"], v["hardening"]),
                     {"yield_stress": 0.002, "hardening": 0.01}, 0.008, 0.0)}


Visit = tuple[Any, Kinematics, dict[str, np.ndarray], MaterialRequest, Any]


@cache
def visited(name: str) -> Visit:
    """The last step of :func:`path`."""
    return path(name)[-1]


def path(name: str, model: Any = None) -> list[Visit]:
    """Six steps of 60 points along random paths that turn and unload: law, strain, old state, request and response."""
    make, values, size, dt = LAWS[name]
    model, rng = make(values) if model is None else model, np.random.default_rng(sum(map(ord, name)))
    store = StateStore(model, POINTS)
    eps, way = np.zeros((POINTS, 3, 3)), rng.normal(size=(POINTS, 3, 3))
    way[: POINTS // 5] += 6.0 * np.eye(3)                                         # some in tension from all sides: apex
    way = 0.5 * (way + np.swapaxes(way, 1, 2))
    way /= np.linalg.norm(way, axis=(1, 2))[:, None, None]
    out: list[Visit] = []
    for k in range(STEPS):
        turn = rng.normal(size=(POINTS, 3, 3))
        sign = np.where(rng.random(POINTS) < 0.25, -0.6, 1.0)[:, None, None]                          # some unload
        eps = eps + size / STEPS * (sign * way + 0.4 * 0.5 * (turn + np.swapaxes(turn, 1, 2)) / 3.0)
        kin = Kinematics(eps.copy(), "small")
        hot = (790.0 + k, 789.0 + k) if "Arrhenius" in name else ()
        request = MaterialRequest(step=TimeStep(k * dt, dt, *hot), energy=False)
        old = {f: np.array(v) for f, v in store.committed.items()}
        r = model.evaluate(kin, None, old, request)
        out.append((model, kin, old, request, r))
        store.set_trial(r.trial_state)
        store.commit()
    return out


def derivative(name: str) -> U.UpdateDerivative:
    model, kin, old, request, r = visited(name)
    return U.update_derivative(model, kin, old, request, r)


def equations(name: str) -> tuple[Any, ...]:
    model, kin, old, request, r = visited(name)
    q = U.EQUATIONS[type(model)](model)
    e, z0, z1 = T.tensor_to_mandel(kin.grad), q.z.pack(old, POINTS), q.z.pack(r.trial_state, POINTS)
    return q, e, z0, z1, q.branch(r.trial_state, old, r.diagnostics), request.step, r


# ---------------------------------------------------------------------------------------------- DC1, DC2
@pytest.mark.parametrize("name", list(LAWS))
def test_dc1_the_equations_hold_where_the_law_ends(name: str) -> None:
    q, e, z0, z1, on, step, r = equations(name)
    size = float(np.abs(e).max())
    res = float(np.abs(q.residual(e, z0, z1, q.theta, on, step)).max()) / size
    sig = q.stress(e, z0, z1, q.theta) / U._VOIGT[3][1]
    ds = float(np.abs(sig - r.stress).max() / np.abs(r.stress).max())
    print(f"DC1 {name}: equations {res:.1e} of the strain, stress {ds:.1e}; branches {np.bincount(on)}")
    assert res <= 1e-11 and ds <= 1e-12
    if name not in ("GeneralizedMaxwell", "AnisotropicMaxwell") and "Creep" not in name:
        assert len(np.bincount(on)) >= 2 and np.bincount(on)[0] >= 3                     # elastic points are among them


@pytest.mark.parametrize("name", list(LAWS))
def test_dc2_the_tangent_comes_out_again(name: str) -> None:
    D, w = derivative(name).matrix(), U._VOIGT[3][1]
    C = D[:, :6, :6] / w[:, None] / w[None, :]
    ref = visited(name)[4].tangent
    d = float(np.abs(C - ref).max() / np.abs(ref).max())
    print(f"DC2 {name}: {d:.1e}")
    assert d <= 1e-9


# ---------------------------------------------------------------------------------------------- DC3: differences
WITH_VOLUME = ("DruckerPrager", "GeneralizedMaxwell", "AnisotropicMaxwell")   # the others keep their tensors deviatoric


def _single(name: str, on: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """Points at which the old state or a parameter can change alone. The two state fields of the damage law follow from
    each other: where the damage does not grow, a change of one of them alone, or of the strength alone, lies on a switch
    (the larger of the old damage and the damage of the old strain). DC11 goes along the whole path instead."""
    return keep & (on == 2) if name == "IsotropicDamage" else keep


def _direction(name: str, z: U.StateVector, field: str, z0: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """A change of one state field that a state of the law can have: no volume where the law has none, scalars in proportion
    to their value (a damage or a length below zero does not exist)."""
    s, w = z[field], np.zeros_like(z0)
    tensor = next(t for f, _, _, t in z.fields if f == field)
    if not tensor and s.stop - s.start == 1:
        w[:, s] = z0[:, s] * rng.uniform(-1.0, 1.0, size=w[:, s].shape)
        return w
    v = np.abs(z0[:, s]).max() * rng.normal(size=w[:, s].shape)
    if tensor and name.split(",")[0] not in WITH_VOLUME:
        m = v.reshape(-1, 6)
        m[:, :3] -= m[:, :3].mean(axis=1, keepdims=True)
    w[:, s] = v
    return w


def _difference(f: Callable[[float], np.ndarray], h: float) -> np.ndarray:
    return np.asarray((8.0 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12.0 * h))


def _outputs(model: Any, eps: np.ndarray, state: np.ndarray, z: U.StateVector, request: MaterialRequest) -> np.ndarray:
    u = model.evaluate(Kinematics(eps, "small"), None, z.unpack(state), request)
    return np.concatenate([u.stress, z.pack(u.trial_state, len(eps))], axis=1)


def _worst(exact: np.ndarray, approximate: list[np.ndarray], keep: np.ndarray, z: U.StateVector, size: np.ndarray) -> float:
    """Largest difference of a column block of the outputs over its size, at the best step."""
    blocks = [slice(0, 6), *(slice(6 + s.start, 6 + s.stop) for _, s, _, _ in z.fields)]
    errors = []
    for a in approximate:
        errors.append(max(float(np.abs(exact[keep][:, b] - a[keep][:, b]).max(initial=0.0)) / float(size[b].max())
                          for b in blocks))
    return min(errors)


@pytest.mark.parametrize("name", list(LAWS))
def test_dc3_against_differences_of_the_law(name: str) -> None:
    """Strain, old state (field by field) and parameters, each in a random direction, at points that are not next to a
    switch."""
    model, kin, old, request, r = visited(name)
    d, z, rng = derivative(name), U.StateVector(model), np.random.default_rng(5)
    z0, make, values = z.pack(old, POINTS), *LAWS[name][:2]
    keep = np.ones(POINTS, bool) if d.margin is None else np.abs(d.margin) > 2e-2
    assert keep.sum() >= 0.6 * POINTS
    alone = _single(name, equations(name)[4], keep)
    e = float(np.abs(kin.grad).max())
    out = {}
    v = rng.normal(size=(POINTS, 3, 3))
    v = e * 0.5 * (v + np.swapaxes(v, 1, 2))
    ds, dz = d.jvp(strain=T.strain_to_voigt(v))
    exact = np.concatenate([ds, dz], axis=1)
    size = np.maximum(np.abs(exact).max(axis=0), 1e-300)                     # an error counts against the change of the same
    floor = 1e-4 * size                                                      # output, or 1e-4 of its change with the strain
    approx = [_difference(lambda t: _outputs(model, kin.grad + t * v, z0, z, request), h) for h in (1e-3, 3e-4, 1e-4)]
    out["strain"] = _worst(exact, approx, keep, z, size)
    for field, s, _, _ in z.fields:
        if not np.abs(z0[:, s]).max(initial=0.0) > 0.0 or field == "t_load":     # a clock: its derivative is not offered
            continue
        w = _direction(name, z, field, z0, rng)
        ds, dz = d.jvp(state=z.unpack(w))
        exact = np.concatenate([ds, dz], axis=1)
        approx = [_difference(lambda t, w=w: _outputs(model, kin.grad, z0 + t * w, z, request), h)
                  for h in (1e-3, 3e-4, 1e-4)]
        out[field] = _worst(exact, approx, alone, z, np.maximum(np.abs(exact).max(axis=0), floor))
    for i, p in enumerate(d.names):
        if p not in values:                                                  # K and G of the unit law follow from ν
            continue
        th = np.zeros(len(d.names))
        th[i] = values[p]
        exact = np.concatenate(d.jvp(parameters=th), axis=1)
        approx = [_difference(lambda t, p=p: _outputs(make({**values, p: values[p] * (1.0 + t)}), kin.grad, z0, z, request),
                              h) for h in (1e-3, 3e-4, 1e-4)]
        out[p] = _worst(exact, approx, alone, z, np.maximum(np.abs(exact).max(axis=0), floor))
    print(f"DC3 {name} ({keep.sum()} points): " + ", ".join(f"{k} {x:.1e}" for k, x in out.items()))
    assert set(d.names) <= {*out, "K", "G", "saturation_stress", "saturation_rate"} and max(out.values()) <= 1e-6


# ---------------------------------------------------------------------------------------------- DC4: both directions
@pytest.mark.parametrize("name", list(LAWS))
def test_dc4_products_in_both_directions(name: str) -> None:
    d, rng = derivative(name), np.random.default_rng(6)
    D = d.matrix()
    row, col = np.abs(D).max(axis=(0, 2)), np.abs(D).max(axis=(0, 1))
    nz = d.state.size
    x = rng.normal(size=(POINTS, 6 + nz + len(d.names))) / np.where(col > 0, col, 1.0)
    y = rng.normal(size=(POINTS, 6 + nz)) / np.where(row > 0, row, 1.0)
    x[:, 6 + nz:] = x[0, 6 + nz:]                                                       # parameters: one for all points
    w = U._VOIGT[3][1]
    ds, dz = d.jvp(x[:, :6] * w, d.state.unpack(x[:, 6:6 + nz]), x[0, 6 + nz:])
    eb, zb, pb = d.vjp(y[:, :6] * w, y[:, 6:])
    a = float(np.sum(ds * y[:, :6] * w) + np.sum(dz * y[:, 6:]))
    b = float(np.sum(eb * x[:, :6] * w) + np.sum(zb * x[:, 6:6 + nz]) + pb @ x[0, 6 + nz:])
    size = float(np.sum(np.abs(ds * y[:, :6] * w)) + np.sum(np.abs(dz * y[:, 6:])))
    assert abs(a - b) <= 1e-12 * size
    state = d.state.unpack(y[:, 6:])                                                    # a mapping is the same as a vector
    again = d.vjp(y[:, :6] * w, state)
    assert all(np.allclose(p, q, rtol=1e-13, atol=0.0) for p, q in zip((eb, zb, pb), again, strict=True))


# ---------------------------------------------------------------------------------------------- DC5: what is offered
METHODS = {
    "equations": {"PhysicalJ2", "J2Plasticity", "Perzyna", "DruckerPrager", "Chaboche", "Hill48", "NortonCreep",
                  "NortonBaileyCreep", "CreepPlasticJ2", "GeneralizedMaxwell", "AnisotropicMaxwell", "IsotropicDamage"},
    "tangent": {"SaintVenantKirchhoff", "NeoHooke", "MooneyRivlin", "Yeoh", "Gent", "ArrudaBoyce", "Ogden", "FiberTension",
                "LinearElastic", "ThermoElasticPoint"},
    "differences": {"PlaneStress", "GTN", "AdiabaticPerzyna", "CuringThermoElasticPoint", "CrystallisingThermoElasticPoint",
                    "FiniteJ2Hencky", "FinitePerzynaHencky", "FiniteGTNHencky", "FiniteMaxwellHencky",
                    "LaminateDamage"}}


def test_dc5_every_law_says_what_it_offers() -> None:
    found: dict[str, set[str]] = {k: set() for k in METHODS}
    for case in _laws.cases().values():
        found[U.derivative_method(case.model)].add(type(case.model).__name__)
    assert found == METHODS and set().union(*found.values()) >= _laws.contract_classes()
    assert {type(m).__name__ for m, *_ in (visited(n) for n in LAWS)} == METHODS["equations"]


@pytest.mark.parametrize("name", sorted(METHODS["differences"]))
def test_dc5_nothing_is_approximated_without_being_asked(name: str) -> None:
    model = next(c.model for c in _laws.cases().values() if type(c.model).__name__ == name)
    plane = getattr(model, "plane_stress", False)
    kin = Kinematics(np.zeros((2, 2, 2)), model.kinematics, "stress") if plane else \
        Kinematics(np.zeros((2, 3, 3)), model.kinematics)
    with pytest.raises(U.DerivativeUnavailable, match=model.name):
        U.update_derivative(model, kin, model.initial_state(2), MaterialRequest(step=TimeStep(0.0, 1.0, 300.0)))
    assert U.derivative_parameters(model) == {}


class OwnJ2(PhysicalJ2):
    """A law of a user, derived from one of the library: it could do anything, so the equations are not taken over."""


def test_dc6_differences_on_request() -> None:
    """The approximate way on a law whose derivative is known: the size of its error, and its failure at a switch."""
    model, kin, old, request, r = visited("PhysicalJ2, Voce")
    own = OwnJ2(**VOCE)
    with pytest.raises(U.DerivativeUnavailable):
        U.update_derivative(own, kin, old, request)
    exact = derivative("PhysicalJ2, Voce")
    D, A = exact.matrix()[:, :, :13], U.update_derivative(own, kin, old, request, differences=True).matrix()
    assert exact.margin is not None
    far = np.abs(exact.margin) > 5e-2
    scale = np.abs(D).max(axis=0)
    error = np.where(scale > 0, np.abs(A - D) / np.where(scale > 0, scale, 1.0), 0.0)
    print(f"DC6: differences {error[far].max():.1e} at {far.sum()} points away from the surface")
    assert error[far].max() <= 1e-7


# ---------------------------------------------------------------------------------------------- DC7: planted faults
class _WrongFactor(U._PhysicalJ2):
    def residual(self, e: Any, z0: Any, z1: Any, th: Any, on: Any, step: Any) -> np.ndarray:
        r = super().residual(e, z0, z1, th, on, step)
        r[:, :6] += 0.01 * (z1[:, :6] - z0[:, :6])                                                # flow 1 % too small
        return r


class _NoSaturation(U._PhysicalJ2):
    @staticmethod
    def kappa(p: Any, th: Any) -> np.ndarray:
        return np.asarray(th["yield_stress"] + th["hardening"] * p)


class _NoRecovery(U._Chaboche):
    def residual(self, e: Any, z0: Any, z1: Any, th: Any, on: Any, step: Any) -> np.ndarray:
        t = np.array(th)
        t[5 + self.m:] = 0.0
        return super().residual(e, z0, z1, t, on, step)


class _OldBackstress(U._Chaboche):
    """The flow direction from the old backstress: a consistent-looking law with another update."""

    def residual(self, e: Any, z0: Any, z1: Any, th: Any, on: Any, step: Any) -> np.ndarray:
        r = super().residual(e, z0, z1, th, on, step)
        a = np.flatnonzero(on)
        xi, q = self._over(e[a], z0[a], z1[a], th, z0[a, 7:])
        r[a, :6] = z1[a, :6] - z0[a, :6] - (1.5 * (z1[a, 6] - z0[a, 6]) / q)[:, None] * xi
        return r


class _Associated(U._DruckerPrager):
    def residual(self, e: Any, z0: Any, z1: Any, th: Any, on: Any, step: Any) -> np.ndarray:
        t = np.array(th)
        t[5] = t[2]
        return super().residual(e, z0, z1, t, on, step)


@pytest.mark.parametrize(("law", "fault"), [
    ("PhysicalJ2, Voce", _WrongFactor), ("PhysicalJ2, Voce", _NoSaturation), ("Chaboche", _NoRecovery),
    ("Chaboche", _OldBackstress), ("DruckerPrager", _Associated)])
def test_dc7_wrong_equations_are_seen(law: str, fault: type) -> None:
    q, e, z0, z1, on, step, _r = equations(law)
    bad = fault(q.model)
    res = float(np.abs(bad.residual(e, z0, z1, bad.theta, on, step)).max() / np.abs(e).max())
    print(f"DC7 {fault.__name__}: {res:.1e}")
    assert res >= 1e-5                                                             # a million times the limit of DC1


def test_dc7_a_forgotten_dependence_is_seen(monkeypatch: pytest.MonkeyPatch) -> None:
    """The equations hold but the old backstress is treated as a constant: only DC3 can see it."""
    class Constant(U._Chaboche):
        def residual(self, e: Any, z0: Any, z1: Any, th: Any, on: Any, step: Any) -> np.ndarray:
            y = np.array(z0)
            y[:, 7:] = y[:, 7:].real
            return super().residual(e, y, z1, th, on, step)
    monkeypatch.setitem(U.EQUATIONS, Chaboche, Constant)
    test_dc1_the_equations_hold_where_the_law_ends("Chaboche")
    test_dc2_the_tangent_comes_out_again("Chaboche")
    with pytest.raises(AssertionError):
        test_dc3_against_differences_of_the_law("Chaboche")


# ---------------------------------------------------------------------------------------------- DC8: the old closed form
def test_dc8_the_closed_form_of_the_unit_law() -> None:
    model, kin, old, request, r = visited("J2Plasticity")
    d, rng = derivative("J2Plasticity"), np.random.default_rng(8)
    sb = rng.normal(size=(POINTS, 6))
    zb = {"plastic_strain": rng.normal(size=(POINTS, 3, 3)), "alpha": rng.normal(size=POINTS)}
    H, back = model.evaluate_vjp(kin, None, old, sb, zb)
    e, z, _ = d.vjp(sb, zb)
    w = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])
    assert np.abs(e * w - T.strain_to_voigt(H)).max() <= 1e-10 * np.abs(H).max()
    want = d.state.pack(back, POINTS)
    for a in (z, want):                                         # the plastic strain of this law has no volume; the two forms
        a[:, :3] -= a[:, :3].mean(axis=1, keepdims=True)        # differ in what they say about a change that has one
    assert np.abs(z - want).max() <= 1e-10 * np.abs(want).max()


# ---------------------------------------------------------------------------------------------- DC9, DC10
def test_dc9_plane_strain_is_the_plane_part() -> None:
    model = PhysicalJ2(**VOCE)
    rng = np.random.default_rng(9)
    H = np.zeros((30, 3, 3))
    H[:, :2, :2] = _laws.METAL * rng.normal(size=(30, 2, 2))
    old, req = model.initial_state(30), MaterialRequest()
    D3 = U.update_derivative(model, Kinematics(H, "small"), old, req)
    D2 = U.update_derivative(model, Kinematics(H[:, :2, :2], "small", "strain"), old, req)
    assert np.array_equal(D3.matrix(), D2.matrix())
    sb, zb = rng.normal(size=(30, 3)), rng.normal(size=(30, D2.state.size))
    s6 = np.zeros((30, 6))
    s6[:, [0, 1, 5]] = sb
    a, b = D2.vjp(sb, zb), D3.vjp(s6, zb)
    assert np.allclose(a[0], b[0][:, [0, 1, 5]], rtol=1e-14, atol=0.0) and np.array_equal(a[1], b[1])


@pytest.mark.parametrize("over", [1e-6, -1e-6])
def test_dc10_at_the_yield_surface(over: float) -> None:
    """A millionth of the yield stress above and below the surface: the margin says so with its sign, and the derivative is
    that of the side on which the point lies."""
    model = PhysicalJ2(K, G, SY, hardening=2e9)
    g = SY / math.sqrt(3.0) / G * (1.0 + over)                                                    # engineering shear
    H = np.zeros((1, 3, 3))
    H[0, 0, 1] = H[0, 1, 0] = 0.5 * g
    kin, old, req = Kinematics(H, "small"), model.initial_state(1), MaterialRequest()
    d = U.update_derivative(model, kin, old, req)
    assert d.margin is not None
    assert d.margin[0] == pytest.approx(over * (3 * G / (3 * G + 2e9) if over > 0 else 1.0), rel=1e-6)
    ds, _ = d.jvp(np.array([[0, 0, 0, 0, 0, 1.0]]))
    assert ds[0, 5] == pytest.approx(G * (2e9 / (3 * G + 2e9) if over > 0 else 1.0), rel=1e-6)


# ---------------------------------------------------------------------------------------------- DC11: a path (post hoc)
@pytest.mark.parametrize("name", [n for n, (_, v, _, _) in LAWS.items() if v])
def test_dc11_post_hoc_parameters_along_the_whole_path(name: str) -> None:
    """Added after run 1: the products of all six steps in reverse, against differences of the whole path with a changed
    parameter. Points that passed a switch closely in any step are left out."""
    make, values = LAWS[name][:2]
    steps = path(name)
    ds = [U.update_derivative(m, kin, old, req, r) for m, kin, old, req, r in steps]
    keep = np.ones(POINTS, bool)
    for d in ds:
        keep &= np.ones(POINTS, bool) if d.margin is None else np.abs(d.margin) > 2e-2
    assert keep.sum() >= 0.4 * POINTS
    rng = np.random.default_rng(11)
    last, state = steps[-1][4], ds[-1].state
    sb = rng.normal(size=(POINTS, 6)) / np.abs(last.stress).max() * keep[:, None]
    z1 = state.pack(last.trial_state, POINTS)
    zb = rng.normal(size=z1.shape) / np.maximum(np.abs(z1).max(axis=0), 1e-30) * keep[:, None]
    if "t_load" in last.trial_state:
        zb[:, state["t_load"]] = 0.0

    def value(model: Any) -> float:
        r = path(name, model)[-1][4]
        return float(np.sum(sb * r.stress) + np.sum(zb * state.pack(r.trial_state, POINTS)))
    total, s, z = np.zeros(len(ds[0].names)), sb, zb
    for d in reversed(ds):
        _, z, p = d.vjp(s, z)
        total, s = total + p, None
    worst = 0.0
    for i, q in enumerate(ds[0].names):
        if q not in values:
            continue
        f = [float(_difference(lambda t, q=q: np.array(value(make({**values, q: values[q] * (1.0 + t)}))), h))
             for h in (1e-3, 3e-4, 1e-4)]
        worst = max(worst, min(abs(total[i] * values[q] - x) for x in f) / max(abs(total[i] * values[q]), 1.0))
    print(f"DC11 {name} ({keep.sum()} points): {worst:.1e}")
    assert worst <= 1e-6
