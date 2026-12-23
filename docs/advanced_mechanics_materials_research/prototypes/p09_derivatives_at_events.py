"""P09: which design derivatives survive an event (contact closure, yield onset, damage onset, eigenvalue crossing,
limit point)?

Isolated prototype. One-parameter problems whose event is known in closed form at p*. The left and right derivatives of
a response J(p) are measured by one-sided second-order differences on toporlogy's own models:

    C1     both derivatives agree                    (a gradient method sees nothing)
    kink   J is continuous, the derivatives differ   (an adjoint returns one of the two; semismooth methods are needed)
    jump   J itself is discontinuous                 (no derivative exists; the formulation has to change)

Usage: python p09_derivatives_at_events.py [--json results/p09.json]
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from typing import Any

import numpy as np
from p01_constitutive_conformance import G, K, SY

from toporlogy.core.constitutive import drive_material_point
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.elements import D_plane_strain
from toporlogy.fem.mesh.contact import node_pairs, solve_contact
from toporlogy.fem.mesh.interface import split_mesh
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem

E = 9 * K * G / (3 * K + G)
UNI = np.array([True, False, False, False, False, False])  # uniaxial strain control, free lateral stress


def one_sided(J: Callable[[float], float], p0: float) -> dict[str, Any]:
    h, eps = 1e-3 * abs(p0), 1e-7 * abs(p0)
    L = [J(p0 - eps - k * h) for k in range(3)]
    R = [J(p0 + eps + k * h) for k in range(3)]
    dl, dr = (3 * L[0] - 4 * L[1] + L[2]) / (2 * h), -(3 * R[0] - 4 * R[1] + R[2]) / (2 * h)
    size = max(abs(R[0]), abs(L[0]), abs(J(1.05 * p0)), abs(J(0.95 * p0)), 1e-300)
    jump = abs(R[0] - L[0]) / size
    sc = max(abs(dl), abs(dr), size / abs(p0))  # a slope of J / p counts as one
    return {
        "p_star": p0,
        "left": dl,
        "right": dr,
        "jump_rel": jump,
        "kind": "jump" if jump > 1e-3 else ("kink" if abs(dl - dr) > 2e-2 * sc else "C1"),
    }


def contact() -> tuple[Callable[[float], float], float]:
    """Two aligned blocks of modulus p; a traction q on the left one closes the gap g0. Compliance."""
    L, q, g0 = 2.0, 1.0, 1e-3
    sm = split_mesh(rectangle(8, 2, L, 0.5), 0, L / 2)
    pr, P = node_pairs(sm), sm.mesh.points
    f = np.zeros(2 * sm.mesh.n_nodes)
    f[2 * pr.minus] = q * pr.weight
    ends = [
        (2 * np.flatnonzero(P[:, 0] < 1e-12), 0.0),
        (2 * np.flatnonzero(P[:, 0] > L - 1e-12), 0.0),
        (2 * np.arange(sm.mesh.n_nodes) + 1, 0.0),
    ]

    def J(p: float) -> float:
        r = solve_contact(
            ElasticProblem(sm.mesh, p * D_plane_strain(0.0)), f, Dirichlet(ends), pr, np.full(len(pr.minus), g0)
        )
        return float(f @ np.asarray(r.u).ravel())

    return J, q * (L / 2) / g0


def yield_strain(A: float, what: str) -> float:
    """Bar of area A under the dead load F = SY * 1 m2 (yield at A = 1): end strain or dissipated energy per length."""
    m = PhysicalJ2(K, G, SY, hardening=0.1 * E)
    s = np.linspace(0, SY / A, 21)[1:]
    h = drive_material_point(
        m, np.zeros((20, 6)), np.stack([s] + [np.zeros(20)] * 5, 1), np.zeros(6, bool), tol=1e-6 * SY
    )
    return float(h.strain[-1, 0]) if what == "strain" else float(A * h.dissipation.sum())


def damage(ft: float, what: str) -> float:
    """Bar at the prescribed strain ft0 / E with the tensile strength ft as parameter: stress or dissipation."""
    m = IsotropicDamage(20e9, 12e9, ft, 100.0, 0.01)
    e1 = 3e6 / (9 * 20e9 * 12e9 / (3 * 20e9 + 12e9))
    e = np.linspace(0, e1, 41)[1:]
    h = drive_material_point(m, np.stack([e] + [np.zeros(40)] * 5, 1), np.zeros((40, 6)), UNI, tol=1.0)
    return float(h.stress[-1, 0]) if what == "stress" else float(h.dissipation.sum())


def crossing(p: float, what: str) -> float:
    lam = np.array([p, 2.0 - p])
    if what == "min":
        return float(lam.min())
    if what == "ks":
        return float(-np.log(np.exp(-30 * lam).sum()) / 30)
    return float((lam**-12.0).sum() ** (-1 / 12))


def truss(p: float) -> float:
    """Displacement (over the rise) of a shallow two-bar truss of stiffness p under a fixed dead load: the first
    equilibrium met from zero load. Limit load of p (w^3 - 3 w^2 + 2 w) / 2 at w = 1 - 1 / sqrt(3)."""
    r = np.roots([0.5 * p, -1.5 * p, p, -1.0])
    return float(np.sort(r[np.abs(r.imag) < 1e-7].real)[0])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    w = 1 - 1 / np.sqrt(3)
    cj, cp = contact()
    cases = {
        "contact closure / compliance": (cj, cp),
        "yield onset / end strain": (lambda A: yield_strain(A, "strain"), 1.0),
        "yield onset / dissipated energy": (lambda A: yield_strain(A, "energy"), 1.0),
        "damage onset / stress": (lambda f: damage(f, "stress"), 3e6),
        "damage onset / dissipation": (lambda f: damage(f, "dissipation"), 3e6),
        "eigenvalue crossing / min": (lambda p: crossing(p, "min"), 1.0),
        "eigenvalue crossing / KS": (lambda p: crossing(p, "ks"), 1.0),
        "eigenvalue crossing / p-norm": (lambda p: crossing(p, "pnorm"), 1.0),
        "limit point / displacement at fixed load": (truss, 2.0 / (w**3 - 3 * w**2 + 2 * w)),
    }
    out = {}
    print(f"{'event / response':44s}{'left':>13s}{'right':>13s}{'jump':>10s}  kind")
    for n, (J, p0) in cases.items():
        r = out[n] = one_sided(J, float(p0))
        print(f"{n:44s}{r['left']:13.4e}{r['right']:13.4e}{r['jump_rel']:10.1e}  {r['kind']}", flush=True)
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
