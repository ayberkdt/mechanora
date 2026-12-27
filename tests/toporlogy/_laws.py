"""Every material law of the library that implements the constitutive contract, with what is claimed of it
(docs/foundations/prereg/SB1_conformance.md). All parameters are synthetic: orders of magnitude of a metal, a rubber or a
resin. A new law belongs into :func:`cases`; test_conformance.py finds the classes by itself and fails for a missing one."""
from __future__ import annotations

import importlib
import inspect
import pkgutil
from functools import lru_cache
from typing import Any

import numpy as np

import toporlogy.core as core
from toporlogy.core import properties as P
from toporlogy.core import tensor as T
from toporlogy.core.conformance import LawCase
from toporlogy.core.constitutive import J2Plasticity, LinearElastic, NeoHooke, SaintVenantKirchhoff
from toporlogy.core.creep import NortonBaileyCreep, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cure import Arrhenius, ChemicalShrinkage, CuringThermoElasticPoint, Nakamura, NthOrder
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.finite_plasticity import FiniteGTNHencky, FiniteJ2Hencky, FinitePerzynaHencky
from toporlogy.core.finite_viscoelastic import FiniteMaxwellHencky
from toporlogy.core.hyperelastic import ArrudaBoyce, FiberTension, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.ply_damage import LaminateDamage, PlyElasticity, PlyToughness
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.thermomechanics import AdiabaticPerzyna
from toporlogy.core.thermoplastic import CrystallineMixture, CrystallisingThermoElasticPoint
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoelastic_aniso import AnisotropicMaxwell
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2

K, G, SY = 160e9, 80e9, 400e6                               # synthetic metal [Pa]
KR, GR = 1e9, 1e6                                           # synthetic rubber
METAL, YIELD = 4.0 * SY / (2.0 * G), 1e-3                   # path: about five times the yield strain; elastic domain


def orthotropic() -> np.ndarray:
    S = np.zeros((6, 6))
    E, nu = (140e9, 10e9, 10e9), 0.3
    S[0, 0], S[1, 1], S[2, 2] = 1 / E[0], 1 / E[1], 1 / E[2]
    S[0, 1] = S[1, 0] = S[0, 2] = S[2, 0] = -nu / E[0]
    S[1, 2] = S[2, 1] = -0.4 / E[1]
    S[3, 3], S[4, 4], S[5, 5] = 1 / 3.5e9, 1 / 5e9, 1 / 5e9
    return np.asarray(np.linalg.inv(S))


def about(axis: int, angle: float) -> np.ndarray:
    c, s = np.cos(angle), np.sin(angle)
    i, j = [k for k in range(3) if k != axis]
    R = np.eye(3)
    R[i, i], R[j, j], R[i, j], R[j, i] = c, c, -s, s
    return R


def leaning(C: np.ndarray, angle: float = 0.4) -> np.ndarray:
    """The stiffness of a ply whose fibres leave the plane by ``angle``: it shears across the plane when it is pulled."""
    Q = about(1, angle)
    C4 = np.asarray(T.stiffness_to_tensor(np.asarray(C)[None]))[0]
    return np.asarray(T.tensor_to_stiffness(np.einsum("iI,jJ,kK,lL,IJKL->ijkl", Q, Q, Q, Q, C4)[None]))[0]


ORTHOTROPIC = tuple(np.diag(d).astype(float) for d in ((1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
FIBRE = (about(0, 0.4), about(0, 1.9), np.diag([-1.0, -1.0, 1.0]))      # about the fibre, and turned end for end


def _constant(v: float, unit: str) -> P.Constant:
    return P.Constant(v, unit, "synthetic", (200.0, 600.0), positive=True)


def _moduli(E: float, nu: float) -> P.IsotropicModuliOfT:
    return P.IsotropicModuliOfT(E=_constant(E, "Pa"), nu=P.Constant(nu, "1", "synthetic", (200.0, 600.0)))


def laminate(angles: tuple[float, ...] = (0.0, 45.0, -45.0, 90.0), band: float = 0.5, **options: Any) -> LaminateDamage:
    """Plies of a carbon laminate [N, mm]."""
    return LaminateDamage(PlyElasticity(170e3, 9e3, 5e3, 0.3), OrthotropicStrength(2300, 1200, 60, 200, 90, S23=80),
                          PlyToughness(80.0, 100.0, 0.3, 1.3, 0.8), [(a, 1.0) for a in angles], band, **options)


@lru_cache(maxsize=1)
def cases() -> dict[str, LawCase]:
    mooney = MooneyRivlin(0.35 * GR, 0.15 * GR, KR)
    neo = MooneyRivlin(0.5 * GR, 0.0, KR)
    prony = PronySeries(0.4 * G, np.array([0.3 * G, 0.3 * G]), np.array([0.2, 2.0]))
    bulk = PronySeries(K, np.array([]), np.array([]))
    ortho = orthotropic()
    expansion = P.ThermalExpansion(P.Constant(5e-5, "1/K", "synthetic", (200.0, 600.0)), 300.0)
    sy = P.Polynomial([SY, -2e5], 293.0, (250.0, 800.0), "Pa", "synthetic", positive=True)
    heat = P.Constant(500.0, "J/(kg K)", "synthetic", (250.0, 800.0), positive=True)
    hot: dict[str, Any] = {"K": K, "G": G, "yield_stress": sy, "hardening": 2e9, "tau0": 1.0, "sigma_ref": SY, "m": 5.0,
                           "density": 7800.0, "specific_heat": heat, "taylor_quinney": 0.9, "temperature0": 293.0}
    flow: dict[str, Any] = {"elastic": YIELD, "reloads": True}
    skew: dict[str, Any] = {"symmetric_tangent": False}
    return {
        # ------------------------------------------------------------------------------ finite strain, no memory
        "SaintVenantKirchhoff": LawCase(SaintVenantKirchhoff(isotropic_stiffness(1.0, 0.3)), 0.10),
        "NeoHooke": LawCase(NeoHooke(0.3), 0.15, invalid=(lambda: NeoHooke(0.5), lambda: NeoHooke(-1.0))),
        "MooneyRivlin": LawCase(mooney, 0.20, invalid=(lambda: MooneyRivlin(-0.1 * GR, 0.6 * GR, KR),
                                                    lambda: MooneyRivlin(0.6 * GR, -0.1 * GR, KR),
                                                    lambda: MooneyRivlin(GR, 0.0, 0.0))),
        "Yeoh": LawCase(Yeoh(0.5 * GR, -0.02 * GR, 0.002 * GR, KR), 0.20,
                        invalid=(lambda: Yeoh(-GR, 0.0, 0.0, KR), lambda: Yeoh(0.5 * GR, -0.1 * GR, 0.002 * GR, KR))),
        "Gent": LawCase(Gent(GR, 20.0, KR), 0.20, invalid=(lambda: Gent(GR, -1.0, KR), lambda: Gent(-GR, 20.0, KR))),
        "ArrudaBoyce": LawCase(ArrudaBoyce(GR, 8.0, KR), 0.20, invalid=(lambda: ArrudaBoyce(-GR, 8.0, KR),)),
        "Ogden": LawCase(Ogden([0.6 * GR, 0.1 * GR], [2.5, -2.0], KR), 0.20,
                      invalid=(lambda: Ogden([-GR], [2.0], KR), lambda: Ogden([GR], [0.0], KR))),
        "FiberTension": LawCase(FiberTension(neo, 2 * GR, 1.0, (1.0, 0.0, 0.0)), 0.15, symmetry=FIBRE,
                             invalid=(lambda: FiberTension(neo, -GR, 1.0, (1.0, 0.0, 0.0)),)),
        # ------------------------------------------------------------------------------ finite strain with memory
        "FiniteMaxwellHencky": LawCase(FiniteMaxwellHencky(neo, [GR, 0.5 * GR], [0.2 * GR, 1.0 * GR]), 0.15, 1.0,
                                    invalid=(lambda: FiniteMaxwellHencky(neo, [-GR], [GR]),)),
        "FiniteJ2Hencky": LawCase(FiniteJ2Hencky(K, G, SY, hardening=2e9), 0.05, **flow,
                               invalid=(lambda: FiniteJ2Hencky(K, G, 0.0),)),
        "FinitePerzynaHencky": LawCase(FinitePerzynaHencky(K, G, SY, 2e9, 1.0, SY, 5.0), 0.05, 1.0, elastic=YIELD,
                                    invalid=(lambda: FinitePerzynaHencky(K, G, SY, 2e9, 0.0, SY, 5.0),)),
        "FiniteGTNHencky": LawCase(FiniteGTNHencky(K, G, SY, 1.5, 1.0, 2.25, 0.02), 0.02, **flow, **skew,
                                invalid=(lambda: FiniteGTNHencky(K, G, SY, 1.5, 1.0, 2.25, 0.9),)),
        # ------------------------------------------------------------------------------ small strain
        "LinearElastic": LawCase(LinearElastic(isotropic_stiffness(1.0, 0.3)), 0.01, elastic=0.01),
        "J2Plasticity": LawCase(J2Plasticity(0.3, 0.002, hardening=0.01), 0.008, **flow,
                             invalid=(lambda: J2Plasticity(0.5, 0.002),)),
        "PhysicalJ2": LawCase(PhysicalJ2(K, G, SY, hardening=2e9), METAL, **flow,
                           invalid=(lambda: PhysicalJ2(-K, G, SY), lambda: PhysicalJ2(K, G, 0.0),
                                    lambda: PhysicalJ2(K, G, SY, hardening=-1e9),
                                    lambda: PhysicalJ2(K, G, SY, saturation_stress=0.5 * SY, saturation_rate=20.0))),
        "PhysicalJ2, Voce": LawCase(PhysicalJ2(K, G, SY, hardening=5e8, saturation_stress=1.5 * SY, saturation_rate=50.0),
                                 METAL, **flow),
        "Perzyna": LawCase(Perzyna(K, G, SY, 2e9, 1.0, SY, 5.0), METAL, 1.0, elastic=YIELD,
                        invalid=(lambda: Perzyna(K, G, SY, 1e9, 1.0, SY, -1.0),)),
        "DruckerPrager": LawCase(DruckerPrager(K, G, 0.2, SY, hardening=2e9), METAL, **flow,
                              invalid=(lambda: DruckerPrager(K, G, 0.1, SY, a_flow=0.3),
                                       lambda: DruckerPrager(K, G, -0.2, SY))),
        "DruckerPrager, not associated": LawCase(DruckerPrager(K, G, 0.2, SY, hardening=2e9, a_flow=0.05), METAL, **flow,
                                              **skew),
        "Chaboche": LawCase(Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0), METAL, **flow, **skew,
                         invalid=(lambda: Chaboche(K, G, SY, C=(-1e9,), gamma=(10.0,)),
                                  lambda: Chaboche(K, G, SY, Q=1e7, b=-1.0))),
        "Hill48": LawCase(Hill48(K, G, SY, (0.40, 0.55, 0.60, 1.6, 1.5, 1.4), hardening=2e9), METAL, symmetry=ORTHOTROPIC,
                       **flow, invalid=(lambda: Hill48(K, G, SY, (-0.9, 0.5, 0.5, 1.5, 1.5, 1.5)),)),
        "IsotropicDamage": LawCase(IsotropicDamage(20e9, 12e9, 3e6, 100.0, 0.01), 6 * 3e6 / 30e9, elastic=0.6 * 3e6 / 30e9,
                                reloads=True, counters=("kappa",), **skew,
                                invalid=(lambda: IsotropicDamage(20e9, 12e9, 3e6, 100.0, 10.0),)),
        "GTN": LawCase(GTN(K, G, SY, 1.5, 1.0, 2.25, 0.02), METAL, **flow, **skew,
                    invalid=(lambda: GTN(K, G, SY, 1.5, 1.0, -1.0, 0.01), lambda: GTN(K, G, SY, 1.5, 1.0, 2.25, 0.9))),
        "GTN, nucleation and coalescence": LawCase(GTN(K, G, SY, 1.5, 1.0, 2.25, 0.01, nucleation=(0.04, 0.02, 0.01),
                                                    coalescence=(0.05, 0.25)), METAL, **flow, **skew),
        # one step of 45 degrees and a mirror leave the set of plies as it is; "force" waits for the next step of the
        # trapezoidal rule and has no effect on the stress
        "LaminateDamage": LawCase(laminate(), 0.012, elastic=0.004, reloads=True, counters=("force",), **skew, symmetry=(
            np.array([[1.0, -1.0], [1.0, 1.0]]) / np.sqrt(2.0), np.diag([1.0, -1.0])),
            invalid=(lambda: laminate(band=50.0), lambda: laminate(()), lambda: laminate(spacing=-1.0))),
        # ------------------------------------------------------------------------------ time and temperature
        "NortonCreep": LawCase(NortonCreep(K, G, 1e-3, SY, 5.0), METAL, 10.0,
                            invalid=(lambda: NortonCreep(K, G, -1e-3, SY, 5.0),)),
        "NortonBaileyCreep": LawCase(NortonBaileyCreep(K, G, 1e-3, SY, 5.0, 0.5, 1.0, hardening="strain"), METAL, 10.0,
                                  counters=("t_load",)),
        "CreepPlasticJ2": LawCase(CreepPlasticJ2(K, G, 1e-3, SY, 5.0, SY, hardening=2e9), METAL, 10.0),
        "GeneralizedMaxwell": LawCase(GeneralizedMaxwell(prony, bulk), 0.005, 2.0,
                                   invalid=(lambda: PronySeries(1.0, np.array([-0.1]), np.array([1.0])),)),
        "AnisotropicMaxwell": LawCase(AnisotropicMaxwell(ortho, [(0.3 * ortho, 0.5)]), 0.005, 2.0, symmetry=ORTHOTROPIC),
        "AdiabaticPerzyna": LawCase(AdiabaticPerzyna(**hot), METAL, 1.0, elastic=YIELD, **skew,
                                 invalid=(lambda: AdiabaticPerzyna(**{**hot, "taylor_quinney": 1.5}),
                                          lambda: AdiabaticPerzyna(**{**hot, "density": 0.0}))),
        "ThermoElasticPoint": LawCase(P.ThermoElasticPoint(_moduli(200e9, 0.3), expansion), 0.005, 1.0, 300.0, elastic=0.005,
                                   invalid=(lambda: P.ThermoElasticPoint(_moduli(200e9, 0.3),
                                                                         P.Constant(1e-5, "1/K", "synthetic")),)),
        "CuringThermoElasticPoint": LawCase(
            CuringThermoElasticPoint(NthOrder(Arrhenius.from_reference(0.4, 300.0, 6e4), 1.5), _moduli(1e6, 0.45),
                                     _moduli(3e9, 0.35), expansion, ChemicalShrinkage(0.0, 0.0)), 0.005, 2.0, 300.0,
            counters=("alpha",)),
        "CrystallisingThermoElasticPoint": LawCase(
            CrystallisingThermoElasticPoint(Nakamura(2.0, _constant(0.5, "1/s")),
                                            CrystallineMixture(_moduli(1e9, 0.4), _moduli(5e9, 0.3), "hs_lower"), expansion,
                                            -0.02, 1.3e5), 0.005, 2.0, 300.0, counters=("X",),
            skip={"zero": "crystallisation shrinks the material: stress without strain is right"}),
        **{f"PlaneStress({n})": c for n, c in _in_the_plane(mooney, neo, prony, bulk, ortho, flow, skew).items()},
    }


def _in_the_plane(mooney: Any, neo: Any, prony: Any, bulk: Any, ortho: np.ndarray, flow: dict[str, Any], skew: dict[str, Any]
                  ) -> dict[str, LawCase]:
    """Laws of three dimensions under plane stress (docs/foundations/prereg/FD_M01_point.md). The strain across the plane is a
    state that only says how thick the plate is."""
    mirrors = tuple(np.diag(d).astype(float) for d in ((1, -1), (-1, 1), (-1, -1)))
    w: dict[str, Any] = {"counters": ("through",)}

    def case(law: Any, amplitude: float, *a: Any, counters: tuple[str, ...] = (), **more: Any) -> LawCase:
        return LawCase(PlaneStress(law), amplitude, *a, counters=(*counters, "through"), **more)
    return {
        "LinearElastic, a ply that leans": case(LinearElastic(leaning(ortho)), 0.01, elastic=0.01, symmetry=(np.diag([1.0, -1.0]), -np.eye(2))),
        "PhysicalJ2": LawCase(PlaneStress(PhysicalJ2(K, G, SY, hardening=2e9)), METAL, **flow, **w,
                              invalid=(lambda: PlaneStress(laminate()), lambda: PlaneStress(PlaneStress(PhysicalJ2(K, G, SY))),
                                       lambda: PlaneStress(object()), lambda: PlaneStress(PhysicalJ2(K, G, SY), tol=0.0))),
        "PhysicalJ2, no hardening": case(PhysicalJ2(K, G, SY), METAL, **flow),
        "J2Plasticity": case(J2Plasticity(0.3, 0.002, hardening=0.01), 0.008, **flow),
        "Chaboche": case(Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0), METAL, **flow, **skew),
        "Hill48": case(Hill48(K, G, SY, (0.40, 0.55, 0.60, 1.6, 1.5, 1.4), hardening=2e9), METAL, symmetry=mirrors, **flow),
        "DruckerPrager, not associated": case(DruckerPrager(K, G, 0.2, SY, hardening=2e9, a_flow=0.05), METAL, **flow, **skew),
        "Perzyna": case(Perzyna(K, G, SY, 2e9, 1.0, SY, 5.0), METAL, 1.0, elastic=YIELD),
        "NortonCreep": case(NortonCreep(K, G, 1e-3, SY, 5.0), METAL, 10.0),
        "GTN": case(GTN(K, G, SY, 1.5, 1.0, 2.25, 0.02), METAL, **flow, **skew),
        "IsotropicDamage": case(IsotropicDamage(20e9, 12e9, 3e6, 100.0, 0.01), 6 * 3e6 / 30e9, elastic=0.6 * 3e6 / 30e9, reloads=True,
                                counters=("kappa",), **skew),
        "GeneralizedMaxwell": case(GeneralizedMaxwell(prony, bulk), 0.005, 2.0),
        "AnisotropicMaxwell": case(AnisotropicMaxwell(ortho, [(0.3 * ortho, 0.5)]), 0.005, 2.0, symmetry=mirrors),
        "NeoHooke": case(NeoHooke(0.3), 0.15),
        "MooneyRivlin": case(mooney, 0.20),
        "Ogden": case(Ogden([0.6 * GR, 0.1 * GR], [2.5, -2.0], KR), 0.20),
        "FiniteMaxwellHencky": case(FiniteMaxwellHencky(neo, [GR, 0.5 * GR], [0.2 * GR, 1.0 * GR]), 0.15, 1.0),
        "FiniteJ2Hencky": case(FiniteJ2Hencky(K, G, SY, hardening=2e9), 0.05, **flow),
        "FinitePerzynaHencky": case(FinitePerzynaHencky(K, G, SY, 2e9, 1.0, SY, 5.0), 0.05, 1.0, elastic=YIELD),
    }


def contract_classes() -> set[str]:
    """Names of the public classes in ``toporlogy.core`` that have ``evaluate`` and ``state_fields``."""
    found = set()
    for info in pkgutil.iter_modules(core.__path__):
        mod = importlib.import_module(f"toporlogy.core.{info.name}")
        for name, c in vars(mod).items():
            if (inspect.isclass(c) and c.__module__ == mod.__name__ and not name.startswith("_")
                    and callable(getattr(c, "evaluate", None)) and hasattr(c, "state_fields")
                    and not getattr(c, "_is_protocol", False)):
                found.add(name)
    return found
