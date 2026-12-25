"""Conformance of every material law of the library (docs/foundations/prereg/SB1_conformance.md, CF1-CF5)."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
from typing import Any

import numpy as np
import pytest
from _laws import FIBRE, METAL, SY, YIELD, G, K, cases, contract_classes

from toporlogy.core import tensor as T
from toporlogy.core.conformance import CHECKS, LawCase, check_law, failed_checks, strain_path
from toporlogy.core.constitutive import Kinematics, MaterialResponse
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.viscoplastic import DruckerPrager, PhysicalJ2


@pytest.mark.parametrize("name", cases())
def test_cf1_law_conforms(name: str) -> None:
    found = check_law(cases()[name])
    for check, f in found.items():
        value = "-" if f.value is None else f"{f.value:.1e}"
        print(f"CF1 {name}: {check}: {value} {'n/a' if f.ok is None else 'ok' if f.ok else 'FAILED'} {f.note}")
    assert failed_checks(found) == []


def test_cf2_no_law_is_missing() -> None:
    covered = {type(c.model).__name__ for c in cases().values()}
    assert contract_classes() - covered == set()
    print(f"CF2: {len(cases())} cases of {len(covered)} classes")


# ------------------------------------------------------------------------------------------------ planted faults
class Wrong:
    """A law of the library with one planted fault."""

    def __init__(self, base: Any, fault: Callable[..., MaterialResponse]) -> None:
        self.base, self.fault = base, fault
        self.kinematics, self.state_fields = base.kinematics, base.state_fields
        self.conservative, self.name = base.conservative, "wrong"
        self.plane_stress = getattr(base, "plane_stress", False)

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        return dict(self.base.initial_state(n))

    def evaluate(self, kin: Kinematics, params: Any, committed: Any, request: Any) -> MaterialResponse:
        return self.fault(self.base.evaluate(kin, params, committed, request), kin, committed, request)


RNG = np.random.default_rng(0)


def residual_stress(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.stress = r.stress + 1e-9 * SY
    return r


def ageing(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.trial_state["alpha"] = r.trial_state["alpha"] + 1e-9
    return r


def soft_first_direction(r: Any, kin: Any, st: Any, req: Any) -> Any:
    D = np.ones(6)
    D[0] = 1.0 - 1e-6
    r.stress = r.stress * D
    r.tangent = None if r.tangent is None else r.tangent * D[None, :, None]
    return r


def stiff_tangent(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.tangent = None if r.tangent is None else 1.0001 * r.tangent
    return r


def symmetrised_tangent(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.tangent = None if r.tangent is None else 0.5 * (r.tangent + np.swapaxes(r.tangent, 1, 2))
    return r


def energy_too_small(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.energy = 0.9 * r.energy
    return r


def dissipation_with_wrong_sign(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.dissipation = -r.dissipation
    return r


def step_count(r: Any, kin: Any, st: Any, req: Any) -> Any:
    """An error of the state per step that does not get smaller with the step."""
    moved = np.asarray(r.trial_state["alpha"]) > np.asarray(st["alpha"])
    r.trial_state["alpha"] = r.trial_state["alpha"] + 2e-3 * moved
    return r


def early_flow(r: Any, kin: Any, st: Any, req: Any) -> Any:
    e = np.sqrt(np.sum((0.5 * (kin.grad + np.swapaxes(kin.grad, 1, 2))) ** 2, axis=(1, 2)))
    r.trial_state["alpha"] = r.trial_state["alpha"] + 1e-6 * (e > 0.5 * YIELD)
    return r


def leaking(r: Any, kin: Any, st: Any, req: Any) -> Any:
    """Plastic strain that heals a little in an elastic step."""
    rest = np.asarray(r.trial_state["alpha"]) == np.asarray(st["alpha"])
    r.trial_state["plastic_strain"] = r.trial_state["plastic_strain"] * (1.0 - 1e-6 * rest)[:, None, None]
    return r


def closing_cracks(r: Any, kin: Any, st: Any, req: Any) -> Any:
    """Plies whose damage goes back a little when it does not grow."""
    old, new = np.asarray(st["r"]), np.asarray(r.trial_state["r"])
    r.trial_state["r"] = np.where(new == old, 1.0 + (new - 1.0) * (1.0 - 1e-6), new)
    return r


def writes_into_the_state(r: Any, kin: Any, st: Any, req: Any) -> Any:
    st["alpha"] += 1e-12
    return r


def noise(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.stress = r.stress * (1.0 + 1e-14 * RNG.normal(size=r.stress.shape))
    return r


def mixes_the_points(r: Any, kin: Any, st: Any, req: Any) -> Any:
    r.stress = r.stress + 1e-9 * (r.stress.mean(axis=0) - r.stress)
    return r


def kirchhoff_stress(r: Any, kin: Any, st: Any, req: Any) -> Any:
    """τ = F S Fᵀ returned as S."""
    F = np.eye(3) + kin.grad
    r.stress = T.stress_to_voigt(F @ T.voigt_to_stress(r.stress) @ np.swapaxes(F, 1, 2))
    return r


J2, FJ2 = PhysicalJ2(K, G, SY, hardening=2e9), FiniteJ2Hencky(K, G, SY, hardening=2e9)
SMALL = LawCase(J2, METAL, elastic=YIELD, reloads=True)
FINITE = LawCase(FJ2, 0.05, elastic=YIELD, reloads=True)
SKEW = replace(SMALL, model=DruckerPrager(K, G, 0.2, SY, hardening=2e9, a_flow=0.05), symmetric_tangent=False)
CLAIMS = cases()
# case, fault (None: the claim itself is wrong), the check that has to find it
FAULTS: dict[str, tuple[LawCase, Callable[..., Any] | None, str]] = {
    "residual stress": (SMALL, residual_stress, "zero"),
    "ageing without strain": (SMALL, ageing, "zero"),
    "small-strain law with a rotation": (replace(FINITE, model=None), None, "objectivity"),
    "Kirchhoff stress for S": (FINITE, kirchhoff_stress, "objectivity"),
    "one softer direction": (SMALL, soft_first_direction, "symmetry"),
    "Hill48 claimed isotropic": (replace(CLAIMS["Hill48"], symmetry=None), None, "symmetry"),
    "AnisotropicMaxwell claimed isotropic": (replace(CLAIMS["AnisotropicMaxwell"], symmetry=None), None, "symmetry"),
    "FiberTension claimed isotropic": (replace(CLAIMS["FiberTension"], symmetry=None), None, "symmetry"),
    "J2 claimed to have a fibre": (replace(SMALL, symmetry=FIBRE), None, "direction"),
    "stress not from the energy": (replace(CLAIMS["Gent"]), energy_too_small, "stress from energy"),
    "tangent 0.01 % too stiff": (SMALL, stiff_tangent, "tangent"),
    "symmetrised tangent": (SKEW, symmetrised_tangent, "tangent"),
    "skew tangent claimed symmetric": (replace(SKEW, symmetric_tangent=True), None, "tangent symmetric"),
    "energy 10 % too small": (SMALL, energy_too_small, "energy balance"),
    "dissipation with the wrong sign": (SMALL, dissipation_with_wrong_sign, "dissipation"),
    "error per step": (SMALL, step_count, "convergence"),
    "flow inside the yield surface": (SMALL, early_flow, "elastic domain"),
    "healing in elastic steps": (SMALL, leaking, "unload and reload"),
    "elastic domain claimed too large": (replace(SMALL, elastic=0.5 * METAL, reloads=False), None, "elastic domain"),
    "writes into the committed state": (SMALL, writes_into_the_state, "rollback"),
    "noise": (SMALL, noise, "repeatable"),
    "points that see each other": (SMALL, mixes_the_points, "points"),
    "accepts a negative yield stress": (replace(SMALL, invalid=(lambda: PhysicalJ2(K, G, SY),)), None, "parameters"),
    # in plane stress (added with LaminateDamage, 24 Dec 2026)
    "plies claimed isotropic": (replace(CLAIMS["LaminateDamage"], symmetry=None), None, "symmetry"),
    "cracks of the plies that close": (CLAIMS["LaminateDamage"], closing_cracks, "unload and reload"),
    "symmetrised tangent of the plies": (CLAIMS["LaminateDamage"], symmetrised_tangent, "tangent")}


class SmallStrainAsFinite:
    """A small-strain law used with a displacement gradient: a rotation strains it."""

    kinematics, conservative, state_fields, name = "finite", False, J2.state_fields, "small as finite"

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        return dict(J2.initial_state(n))

    def evaluate(self, kin: Kinematics, params: Any, committed: Any, request: Any) -> MaterialResponse:
        H = 0.5 * (kin.grad + np.swapaxes(kin.grad, 1, 2))
        return J2.evaluate(Kinematics(H, "small"), None, committed, request)


@pytest.mark.parametrize("name", FAULTS)
def test_cf3_planted_fault_is_found(name: str) -> None:
    case, fault, check = FAULTS[name]
    if case.model is None:
        case = replace(case, model=SmallStrainAsFinite())
    elif fault is not None:
        case = replace(case, model=Wrong(case.model, fault))
    found = check_law(case)
    print(f"CF3 {name}: found by {', '.join(failed_checks(found))}; {check}: {found[check].value} {found[check].note}")
    assert check in failed_checks(found)


def test_cf4_every_check_has_a_planted_fault() -> None:
    assert set(CHECKS) - {c for _, _, c in FAULTS.values()} == {"initial tangent"}
    softer = LawCase(PhysicalJ2(K, G, SY, hardening=2e9), METAL)

    def indefinite(r: Any, kin: Any, st: Any, req: Any) -> Any:
        r.tangent = None if r.tangent is None else r.tangent - 1.2 * K * np.eye(6)
        return r
    assert failed_checks(check_law(replace(softer, model=Wrong(J2, indefinite)), only=["initial tangent"])) == ["initial tangent"]


def test_cf5_interface() -> None:
    assert np.allclose(strain_path(0.0), 0.0) and np.allclose(strain_path(1.0), 0.0)
    assert np.linalg.norm(strain_path(0.25)) == pytest.approx(1.0)
    f = check_law(replace(SMALL, skip={"tangent": "not asked"}), only=["tangent", "objectivity", "zero"])
    assert list(f) == ["tangent", "objectivity", "zero"]
    assert f["tangent"].ok is None and f["tangent"].note == "not asked" and f["objectivity"].ok is None and f["zero"].ok
    with pytest.raises(ValueError, match="checks"):
        check_law(SMALL, only=["colour"])
    with pytest.raises(ValueError, match="steps"):
        check_law(SMALL, steps=10)
    for bad in ({"amplitude": 0.0}, {"elastic": 1.0}, {"elastic": None}, {"skip": {"colour": "red"}}):
        with pytest.raises(ValueError, match="LawCase"):
            replace(SMALL, **bad)

    class Broken(Wrong):
        def evaluate(self, *a: Any, **k: Any) -> MaterialResponse:
            raise KeyError("alpha")
    g = check_law(replace(SMALL, model=Broken(J2, noise)), only=["zero", "tangent"])
    assert failed_checks(g) == ["zero", "tangent"] and "KeyError" in g["zero"].note
