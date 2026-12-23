"""P10: an independent code as oracle for the inelastic material points (NEML 1.5.4, Argonne, MIT licence).

Isolated prototype. Both codes integrate the same laws with backward Euler, so equal steps must give equal stresses up
to the tolerance of the local solvers. NEML is not a dependency of toporlogy: its wheel exists for Python 3.11 only.

    PYTHONPATH=<toporlogy>/src:<unpacked neml wheel> python3.11 p10_independent_oracle_neml.py [--json results/p10.json]
"""

from __future__ import annotations

import argparse
import json
from typing import Any

import numpy as np
from neml import elasticity, general_flow, hardening, models, ri_flow, surfaces, visco_flow

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.viscoplastic import Perzyna, PhysicalJ2

K, G, SY = 160e3, 80e3, 400.0  # MPa, synthetic
E, NU = 9 * K * G / (3 * K + G), (3 * K - 2 * G) / (2 * (3 * K + G))


def neml_models() -> dict[str, Any]:
    el = elasticity.IsotropicLinearElasticModel(E, "youngs", NU, "poissons")
    iso, kin = surfaces.IsoJ2(), surfaces.IsoKinJ2()
    ri = lambda h: models.SmallStrainRateIndependentPlasticity(
        el, ri_flow.RateIndependentAssociativeFlow(iso, h), rtol=1e-12, atol=1e-10
    )  # noqa: E731
    voce = hardening.VoceIsotropicHardeningRule(SY, 60.0, 8.0)
    ch = hardening.Chaboche(
        voce, [60e3, 10e3], [hardening.ConstantGamma(600.0), hardening.ConstantGamma(60.0)], [0.0, 0.0], [1.0, 1.0]
    )
    out = {
        "J2 linear hardening": ri(hardening.LinearIsotropicHardeningRule(SY, 2000.0)),
        "J2 Voce hardening": ri(hardening.VoceIsotropicHardeningRule(SY, 200.0, 50.0)),
        "Chaboche, 2 backstresses": models.SmallStrainRateIndependentPlasticity(
            el, ri_flow.RateIndependentNonAssociativeHardening(kin, ch), rtol=1e-12, atol=1e-10
        ),
    }
    # NEML writes the flow with the Frobenius norm: f = sqrt(2/3) (q - kappa) and dp/dt = sqrt(2/3) (f / eta)^n, so the
    # same law as dp/dt = ((q - kappa) / s)^n needs eta = s (2/3)^((n + 1) / (2 n)).
    vf = visco_flow.PerzynaFlowRule(
        iso, hardening.LinearIsotropicHardeningRule(SY, 2000.0), visco_flow.GPowerLaw(5.0, SY * (2 / 3) ** (6 / 10))
    )
    out["Perzyna, m = 5"] = models.GeneralIntegrator(el, general_flow.TVPFlowRule(el, vf), rtol=1e-12, atol=1e-10)
    return out


def topo_models() -> dict[str, Any]:
    return {
        "J2 linear hardening": PhysicalJ2(K, G, SY, hardening=2000.0),
        "J2 Voce hardening": PhysicalJ2(K, G, SY, saturation_stress=SY + 200.0, saturation_rate=50.0),
        "Chaboche, 2 backstresses": Chaboche(K, G, SY, C=(60e3, 10e3), gamma=(600.0, 60.0), Q=60.0, b=8.0),
        "Perzyna, m = 5": Perzyna(K, G, SY, 2000.0, 1.0, SY, 5.0),
    }


def strain_paths(n: int) -> dict[str, np.ndarray]:
    """(n, 3, 3) strain tensors: a non-proportional closed path and three uniaxial-strain-driven shear cycles."""
    A = np.array([[0.7, 0.35, -0.2], [0.35, -0.4, 0.25], [-0.2, 0.25, 0.1]])
    B = np.array([[-0.2, 0.5, 0.3], [0.5, 0.6, -0.1], [0.3, -0.1, -0.3]])
    A, B = A / np.linalg.norm(A), B / np.linalg.norm(B)
    pts = np.array([np.zeros((3, 3)), A, 0.6 * A + 0.8 * B, -0.5 * A + 0.5 * B, np.zeros((3, 3))])
    s = np.linspace(0, 4, n + 1)[1:]
    i = np.minimum(s.astype(int), 3)
    p1 = pts[i] + (s - i)[:, None, None] * (pts[i + 1] - pts[i])
    c = np.sin(2 * np.pi * 3 * np.arange(1, n + 1) / n)
    return {"non-proportional": 0.012 * p1, "three cycles": 0.012 * c[:, None, None] * A}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    nm, tm, out = neml_models(), topo_models(), {}
    n, dt = 240, 1.0 / 240
    for law in nm:
        for pn, eps in strain_paths(n).items():
            m, t = nm[law], tm[law]
            h, s, e0, u, p = m.init_store(), np.zeros(6), np.zeros(6), 0.0, 0.0
            st = t.initial_state(1)
            err = smax = 0.0
            for k in range(n):
                e = T.tensor_to_mandel(eps[k])
                s, h, _, u, p = m.update_sd(e, e0, 300.0, 300.0, (k + 1) * dt, k * dt, s, h, u, p)
                e0 = e
                r = t.evaluate(
                    Kinematics(eps[k][None], "small"),
                    None,
                    st,
                    MaterialRequest(tangent=False, step=TimeStep(k * dt, dt)),
                )
                st = {q: np.array(v, copy=True) for q, v in r.trial_state.items()}
                q = T.tensor_to_mandel(T.voigt_to_stress(r.stress[0]))
                err, smax = max(err, float(np.abs(q - s).max())), max(smax, float(np.abs(s).max()))
            out[f"{law} / {pn}"] = {"max_rel_difference": err / smax, "max_stress_MPa": smax, "steps": n}
            print(
                f"{law:28s}{pn:20s} max |difference| / max stress = {err / smax:.2e}   (max stress {smax:.0f} MPa)",
                flush=True,
            )
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
