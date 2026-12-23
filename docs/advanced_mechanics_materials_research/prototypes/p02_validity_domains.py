"""P02: where the existing material models stop being valid, and which invalid parameters they accept.

Isolated prototype (public API only).

A. Strong ellipticity of the finite-strain elastic laws. Along isochoric uniaxial stretch, uniaxial strain and simple
   shear the smallest eigenvalue of the acoustic tensor Q_ik(N) = A_iJkL N_J N_L, A = dP/dF = delta_ik S_JL +
   F_iI C_IJKL F_kK, is searched over directions N; the first load at which it is not positive is reported.
B. Small-strain models under a finite rigid rotation: eps = sym(R - I) is not zero. The rotation at which the spurious
   von Mises stress reaches 1 % and 100 % of the yield stress.
C. Parameter sets that violate a physical condition, offered to every constructor: refused or accepted.

Usage: python p02_validity_domains.py [--json results/p02.json]
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from typing import Any

import numpy as np

from toporlogy.core import tensor as T
from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.constitutive import (
    ConstitutiveFailure,
    J2Plasticity,
    Kinematics,
    MaterialRequest,
    NeoHooke,
    SaintVenantKirchhoff,
)
from toporlogy.core.creep import NortonCreep
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import ArrudaBoyce, FiberTension, Gent, MooneyRivlin, Ogden
from toporlogy.core.linear_elastic import fibonacci_sphere
from toporlogy.core.material import Orthotropic
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.viscoelastic import PronySeries
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2
from toporlogy.fem.elements import D_iso

KR, GR = 1e9, 1e6
K, G, SY = 160e9, 80e9, 400e6


def min_acoustic(model: Any, F: np.ndarray, N: np.ndarray, scale: float) -> float:
    """Smallest eigenvalue of the acoustic tensor over the directions N, over the shear modulus ``scale``."""
    r = model.evaluate(Kinematics((F - np.eye(3))[None], "finite"), None, model.initial_state(1), MaterialRequest())
    S = T.voigt_to_stress(r.stress[0])
    C = T.stiffness_to_tensor(r.tangent[0])
    A = np.einsum("ik,jl->ijkl", np.eye(3), S) + np.einsum("iI,IjKl,kK->ijkl", F, C, F)
    Q = np.einsum("ijkl,nj,nl->nik", A, N, N)
    return float(np.linalg.eigvalsh(0.5 * (Q + np.swapaxes(Q, 1, 2))).min() / scale)


def paths() -> dict[str, tuple[Callable[[float], np.ndarray], np.ndarray]]:
    return {
        "isochoric_tension": (lambda x: np.diag([x, x**-0.5, x**-0.5]), np.linspace(1.0, 4.0, 301)),
        "isochoric_compression": (lambda x: np.diag([x, x**-0.5, x**-0.5]), np.linspace(1.0, 0.2, 161)),
        "uniaxial_strain_compression": (lambda x: np.diag([x, 1.0, 1.0]), np.linspace(1.0, 0.2, 161)),
        "simple_shear": (lambda x: np.array([[1.0, x, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]), np.linspace(0, 4, 201)),
    }


def ellipticity() -> dict[str, dict[str, Any]]:
    laws = {
        "SaintVenantKirchhoff": (SaintVenantKirchhoff(D_iso(0.3)), 1 / 2.6),
        "NeoHooke": (NeoHooke(0.3), 1 / 2.6),
        "MooneyRivlin": (MooneyRivlin(0.35 * GR, 0.15 * GR, KR), GR),
        "Gent": (Gent(GR, 20.0, KR), GR),
        "ArrudaBoyce": (ArrudaBoyce(GR, 8.0, KR), GR),
        "Ogden": (Ogden([0.6 * GR, 0.1 * GR], [2.5, -2.0], KR), GR),
        "FiberTension": (FiberTension(MooneyRivlin(0.5 * GR, 0.0, KR), 2 * GR, 1.0, (1.0, 0.0, 0.0)), GR),
        "FiniteJ2Hencky (elastic)": (FiniteJ2Hencky(K, G, 1e15), G),
    }
    N = fibonacci_sphere(800)
    out: dict[str, dict[str, Any]] = {}
    for name, (m, scale) in laws.items():
        out[name] = {}
        for pn, (F, xs) in paths().items():
            lost, stop = None, None
            for x in xs:
                try:
                    if min_acoustic(m, F(float(x)), N, scale) <= 0:
                        lost = float(x)
                        break
                except (ConstitutiveFailure, ValueError, ArithmeticError) as e:
                    stop = f"{float(x):.3f} ({type(e).__name__})"
                    break
            out[name][pn] = {"lost_at": lost, "refused_at": stop, "checked_to": float(xs[-1])}
    return out


def rotation() -> dict[str, float]:
    m = PhysicalJ2(K, G, 1e30)  # elastic: the spurious stress itself
    out = {}
    for frac in (0.01, 1.0):
        lo, hi = 0.0, 30.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            a = np.deg2rad(mid)
            R = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1.0]])
            r = m.evaluate(Kinematics((R - np.eye(3))[None], "small"), None, m.initial_state(1), MaterialRequest())
            s = T.deviator(T.voigt_to_stress(r.stress[0]))
            vm = float(np.sqrt(1.5 * np.sum(s * s)))
            lo, hi = (mid, hi) if vm < frac * SY else (lo, mid)
        out[f"angle_deg_at_{frac:g}_yield"] = 0.5 * (lo + hi)
    return out


def invalid() -> list[tuple[str, str, Callable[[], Any]]]:
    """(model, violated condition, constructor call)."""
    return [
        ("PhysicalJ2", "K < 0", lambda: PhysicalJ2(-K, G, SY)),
        ("PhysicalJ2", "yield stress = 0", lambda: PhysicalJ2(K, G, 0.0)),
        ("PhysicalJ2", "softening H < 0 without regularisation", lambda: PhysicalJ2(K, G, SY, hardening=-1e9)),
        (
            "PhysicalJ2",
            "saturation stress below yield (softening)",
            lambda: PhysicalJ2(K, G, SY, saturation_stress=0.5 * SY, saturation_rate=20.0),
        ),
        ("J2Plasticity", "nu = 0.5", lambda: J2Plasticity(0.5, 0.002)),
        ("Perzyna", "rate exponent m <= 0", lambda: Perzyna(K, G, SY, 1e9, 1.0, SY, -1.0)),
        (
            "DruckerPrager",
            "a_flow > a (negative dissipation possible)",
            lambda: DruckerPrager(K, G, 0.1, SY, a_flow=0.3),
        ),
        ("DruckerPrager", "a < 0", lambda: DruckerPrager(K, G, -0.2, SY)),
        ("Chaboche", "C_i < 0", lambda: Chaboche(K, G, SY, C=(-1e9,), gamma=(10.0,))),
        ("Chaboche", "b < 0", lambda: Chaboche(K, G, SY, Q=1e7, b=-1.0)),
        ("Hill48", "indefinite quadratic form", lambda: Hill48(K, G, SY, (-0.9, 0.5, 0.5, 1.5, 1.5, 1.5))),
        ("GTN", "q3 < 0", lambda: GTN(K, G, SY, 1.5, 1.0, -1.0, 0.01)),
        ("GTN", "porosity above the limit", lambda: GTN(K, G, SY, 1.5, 1.0, 2.25, 0.9)),
        ("IsotropicDamage", "snap-back element (band too wide)", lambda: IsotropicDamage(20e9, 12e9, 3e6, 100.0, 10.0)),
        (
            "CohesiveLaw",
            "fracture energy below the elastic limit energy",
            lambda: CohesiveLaw(1e12, 60e6, 60e6, 1.0, 1.0, 1.5),
        ),
        ("CohesiveLaw", "G_IIc < G_Ic with a B-K exponent", lambda: CohesiveLaw(1e15, 30e6, 60e6, 500.0, 200.0, 1.5)),
        ("NortonCreep", "n < 1", lambda: NortonCreep(K, G, 1e-3, SY, 0.5)),
        ("MooneyRivlin", "C10 < 0 (Baker-Ericksen, C10 + C01 > 0)", lambda: MooneyRivlin(-0.1 * GR, 0.6 * GR, KR)),
        ("MooneyRivlin", "C01 < 0 (not polyconvex)", lambda: MooneyRivlin(0.6 * GR, -0.1 * GR, KR)),
        ("Gent", "J_m <= 0", lambda: Gent(GR, -1.0, KR)),
        ("ArrudaBoyce", "N < 1", lambda: ArrudaBoyce(GR, 0.5, KR)),
        ("Ogden", "mu < 0", lambda: Ogden([-GR], [2.0], KR)),
        ("Ogden", "-1 < alpha < 1 (not polyconvex)", lambda: Ogden([GR], [0.5], KR)),
        ("FiberTension", "k1 < 0", lambda: FiberTension(MooneyRivlin(0.5 * GR, 0.0, KR), -GR, 1.0, (1.0, 0, 0))),
        ("PronySeries", "negative amplitude", lambda: PronySeries(1.0, np.array([-0.1]), np.array([1.0]))),
        ("Orthotropic", "not positive definite", lambda: _ortho()),
    ]


def _ortho() -> Any:
    o = Orthotropic(E1=10.0, E2=1.0, E3=1.0, nu12=0.9, nu13=0.9, nu23=0.9, G12=1.0, G13=1.0, G23=1.0)
    M = T.stiffness_to_mandel(np.asarray(o.stiffness() if hasattr(o, "stiffness") else o.D, float))
    if np.linalg.eigvalsh(M).min() <= 0:
        raise RuntimeError("accepted: indefinite stiffness returned")
    return o


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    np.seterr(all="ignore")
    ell = ellipticity()
    print("A. first load without strong ellipticity ('-': kept up to the end of the range; 'x': refused by the model)")
    print(f"{'law':26s}" + "".join(f"{p[:27]:>29s}" for p in paths()))
    for n, r in ell.items():
        cells = []
        for v in r.values():
            if v["lost_at"] is not None:
                cells.append(format(v["lost_at"], ".3f"))
            else:
                cells.append("x " + v["refused_at"] if v["refused_at"] else f"- ({v['checked_to']:g})")
        print(f"{n:26s}" + "".join(f"{c:>29s}" for c in cells))
    ro = rotation()
    print("B.", ro)
    inv = []
    print("C. invalid parameters")
    for m, why, f in invalid():
        try:
            f()
            res = "ACCEPTED"
        except (ValueError, ConstitutiveFailure, ArithmeticError) as e:
            res = f"refused ({type(e).__name__}: {str(e)[:70]})"
        except RuntimeError as e:
            res = str(e)
        except Exception as e:  # noqa: BLE001  (a crash is a finding, not a refusal)
            res = f"CRASH {type(e).__name__}: {str(e)[:70]}"
        inv.append({"model": m, "condition": why, "result": res})
        print(f"  {m:16s} {why:52s} {res}")
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump({"ellipticity": ell, "rotation": ro, "invalid": inv}, fh, indent=1, ensure_ascii=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
