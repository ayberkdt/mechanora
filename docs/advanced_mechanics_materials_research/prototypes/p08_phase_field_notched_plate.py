"""P08: the first structural benchmark of the existing phase-field solver, and what the length scale costs.

Isolated prototype (public API only).

A. A square plate (1 x 1, plane strain) with a horizontal notch of length 1/2, pulled at its top edge. The Griffith
   displacement delta_G = delta sqrt(Gc / J(delta)) comes from toporlogy's own domain integral on the same mesh with a
   sharp slit. The phase-field run starts with d = 1 on the notch line; the displacement at the largest reaction is
   compared with delta_G for two lengths ell and h = ell / 4, with and without the known discrete factor
   Gc_eff = Gc (1 + h / (2 ell)) (AT2) or Gc (1 + 3 h / (8 ell)) (AT1).
B. The length ell for which the homogeneous phase-field strength equals a given tensile strength,
   AT1: sigma_c^2 = 3 E Gc / (8 ell),   AT2: sigma_c^2 = 27 E Gc / (256 ell),   as a function of the Irwin length
   l_I = E Gc / sigma_ts^2 (plane stress), and the number of cells of size ell / 4 in a 100 mm part.
C. Where the time goes: the library evaluates the split as fourth-order tensors, T_ijkl = sum_ab theta_ab Q_ia Q_jb
   Q_ka Q_lb, by one five-operand einsum. In plane strain the principal axes give the same matrices in closed form
   (class PlaneStrainPhaseField). Part A runs with the closed form after both were compared.

Usage: python p08_phase_field_notched_plate.py [--json results/p08.json] [--budget seconds per run]
"""

from __future__ import annotations

import argparse
import json
import time
from typing import Any

import numpy as np

from toporlogy.core.phase_field import SplitEnergy, degradation
from toporlogy.fem.elements import D_plane_strain
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.history import StepRejected
from toporlogy.fem.mesh.jintegral import crack_mesh, domain_integrals
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.phase_field import PhaseFieldProblem
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem

E, NU, GC = 1.0, 0.2, 1.0  # dimensionless
_ONE = np.array([1.0, 1.0, 0.0])


class PlaneStrainPhaseField(PhaseFieldProblem):
    """The library problem with the spectral split in the principal axes of the plane (closed form, Voigt matrices).

    With n1 = (c, s), n2 = (-s, c), a1 = [c^2, s^2, cs], a2 = [s^2, c^2, -cs], g = [-2cs, 2cs, c^2 - s^2]:
    D+ = lam H(tr) 1x1 + 2 mu (th11 a1xa1 + th22 a2xa2 + th12/2 gxg), D- with 1 - H and 1 - th. Only the point
    evaluation and the element products differ from the parent class; assembly, solvers and iterations are its own."""

    def _fields(self, u: np.ndarray, d: np.ndarray, tangent: bool) -> dict[str, Any]:
        ev = np.einsum("eqkj,ej->eqk", self.B, np.asarray(u, float)[self.udofs]).reshape(-1, 3)
        m, a, b = 0.5 * (ev[:, 0] + ev[:, 1]), 0.5 * (ev[:, 0] - ev[:, 1]), 0.5 * ev[:, 2]
        R = np.hypot(a, b)
        c2, s2 = np.where(R > 0, a / np.where(R > 0, R, 1.0), 1.0), np.where(R > 0, b / np.where(R > 0, R, 1.0), 0.0)
        e = np.stack([m + R, m - R], 1)  # principal strains, e3 = 0
        A1 = np.stack([0.5 * (1 + c2), 0.5 * (1 - c2), 0.5 * s2], 1)
        A2 = np.stack([0.5 * (1 - c2), 0.5 * (1 + c2), -0.5 * s2], 1)
        tr, ep = 2 * m, np.maximum(e, 0.0)
        em, trp, trm = e - ep, np.maximum(tr, 0.0), np.minimum(tr, 0.0)
        pp = 0.5 * self.lam * trp**2 + self.mu * (ep**2).sum(1)
        pm = 0.5 * self.lam * trm**2 + self.mu * (em**2).sum(1)
        sp_ = self.lam * trp[:, None] * _ONE + 2 * self.mu * (ep[:, :1] * A1 + ep[:, 1:] * A2)
        sm = self.lam * trm[:, None] * _ONE + 2 * self.mu * (em[:, :1] * A1 + em[:, 1:] * A2)
        de = np.asarray(d, float)[self.ddofs]
        dq = (de @ self.N.T).reshape(-1)
        gd = np.einsum("eqnj,en->eqj", self.G, de).reshape(-1, 2)
        g, g1, g2 = degradation(dq, self.k)
        w, w1, w2 = self.cd.w(dq)
        f = {
            "sp": SplitEnergy(pp, pm, sp_, sm, None, None),
            "dq": dq,
            "gd": gd,
            "g": g,
            "g1": g1,
            "g2": g2,
            "w": w,
            "w1": w1,
            "w2": w2,
        }
        if tangent:
            t = (e > 0).astype(float)
            mix = (e[:, 0] > 0) & (e[:, 1] <= 0)
            t12 = np.where(mix, ep[:, 0] / np.where(mix, 2 * R, 1.0), t[:, 0])
            H = (tr > 0).astype(float)
            q = lambda th: 1.0 - (1.0 - g) * th  # g th + (1 - th)  # noqa: E731
            V = np.stack([np.broadcast_to(_ONE, A1.shape), A1, A2, np.stack([-s2, s2, c2], 1)], 1)  # (n, 4, 3)
            co = np.stack([self.lam * q(H), 2 * self.mu * q(t[:, 0]), 2 * self.mu * q(t[:, 1]), self.mu * q(t12)], 1)
            f["Dv"] = np.swapaxes(V, 1, 2) @ (co[:, :, None] * V)
        return f

    def _ru(self, f: dict[str, Any], f_ext: np.ndarray | None) -> np.ndarray:
        sv = (f["g"][:, None] * f["sp"].sig_plus + f["sp"].sig_minus).reshape(self.ne, self.nq, 3)
        r = assemble_vector(self.nu_dof, self.udofs, np.einsum("eqkj,eqk->ej", self.B, sv * self.dV[:, :, None]))
        return r if f_ext is None else r - f_ext

    def _kuu(self, f: dict[str, Any]) -> Any:
        DB = (f["Dv"].reshape(self.ne, self.nq, 3, 3) * self.dV[:, :, None, None]) @ self.B
        n = self.B.shape[-1]
        return self.pat_uu.assemble(np.swapaxes(self.B.reshape(self.ne, -1, n), 1, 2) @ DB.reshape(self.ne, -1, n))


def split_cost(mesh: Mesh) -> dict[str, float]:
    """The same state evaluated by the library class and by the closed form: time per point and largest difference."""
    rng = np.random.default_rng(0)
    A, B = (c(mesh, E, NU, GC, 0.04) for c in (PhaseFieldProblem, PlaneStrainPhaseField))
    u, d = 0.02 * rng.normal(size=A.nu_dof), rng.uniform(0, 1, A.nd)
    out: dict[str, float] = {"points": A.ne * A.nq}
    for k, fn in {
        "energy": lambda P: P.energy(u, d),
        "residual": lambda P: P._ru(P._fields(u, d, False), None),
        "tangent": lambda P: P._kuu(P._fields(u, d, True)),
    }.items():
        w = []
        for P in (A, B):
            t = []
            for _ in range(5):
                t0 = time.perf_counter()
                r = fn(P)
                t.append(time.perf_counter() - t0)
            w.append((min(t), r))
        x, y = (np.array(list(v[1].values())) if k == "energy" else (v[1].data if k == "tangent" else v[1]) for v in w)
        out |= {
            f"{k}_library_us": 1e6 * w[0][0] / out["points"],
            f"{k}_closed_us": 1e6 * w[1][0] / out["points"],
            f"{k}_rel_difference": float(np.abs(x - y).max() / np.abs(x).max()),
        }
    return out


def grid(ell: float) -> Mesh:
    """Rectilinear mesh, cells of ell/4 in the band |y - 1/2| < 5 ell to the right of x = 0.4, graded elsewhere."""
    h = ell / 4

    def graded(a: float, b: float, h0: float, grow: float = 1.35, hmax: float = 0.06) -> np.ndarray:
        x, s = [a], h0
        while x[-1] < b:
            s = min(s * grow, hmax)
            x.append(x[-1] + s)
        y = np.array(x)
        return a + (y - a) * (b - a) / (y[-1] - a)

    n = int(round(0.6 / h))
    x = np.concatenate([0.4 - (graded(0.0, 0.4, h)[::-1])[:-1], np.linspace(0.4, 1.0, n + 1)])
    m = int(round(5 * ell / h))
    up = np.concatenate([np.arange(m + 1) * h, graded(m * h, 0.5, h)[1:]])
    y = np.concatenate([0.5 - up[::-1], 0.5 + up[1:]])
    x[np.argmin(np.abs(x - 0.5))] = 0.5
    base = rectangle(len(x) - 1, len(y) - 1)
    ij = np.round(base.points * [len(x) - 1, len(y) - 1]).astype(int)
    return Mesh(np.stack([x[ij[:, 0]], y[ij[:, 1]]], 1), base.cells, "Q4")


def griffith(mesh: Mesh) -> float:
    """delta_G of the sharp slit under unit top displacement."""
    cm = crack_mesh(mesh, (0.5, 0.5))
    P = cm.points
    prob = ElasticProblem(cm, E * D_plane_strain(NU))
    bot, top = np.flatnonzero(P[:, 1] < 1e-12), np.flatnonzero(P[:, 1] > 1 - 1e-12)
    u = prob.solve(
        np.zeros(2 * len(P)), Dirichlet([(2 * bot, 0.0), (2 * bot + 1, 0.0), (2 * top, 0.0), (2 * top + 1, 1.0)])
    ).u[:, 0]
    J = [
        domain_integrals(prob, u, (0.5, 0.5), (1.0, 0.0), r, 2 * r, E=E, nu=NU, plane="strain").J
        for r in (0.08, 0.15, 0.2)
    ]
    return float(np.sqrt(GC / np.mean(J)) if np.ptp(J) < 0.02 * np.mean(J) else np.nan)


def fracture(mesh: Mesh, ell: float, model: str, dG: float, budget: float) -> dict[str, Any]:
    P = mesh.points
    p = PlaneStrainPhaseField(mesh, E, NU, GC, ell, model=model)
    bot, top = np.flatnonzero(P[:, 1] < 1e-12), np.flatnonzero(P[:, 1] > 1 - 1e-12)
    notch = np.flatnonzero((np.abs(P[:, 1] - 0.5) < 1e-12) & (P[:, 0] <= 0.5 + 1e-12))
    dofs = np.concatenate([2 * bot, 2 * bot + 1, 2 * top, 2 * top + 1])
    t0, hist = time.perf_counter(), []
    status = "peak passed"
    for f in np.concatenate([[0.6, 0.85, 0.94], np.arange(0.98, 1.40, 0.02)]):
        v = np.concatenate([np.zeros(2 * len(bot)), np.zeros(len(top)), np.full(len(top), f * dG)])
        try:
            r = p.step((dofs, v), (notch, np.ones(len(notch))), tol=1e-5, max_stagger=300)
        except StepRejected:
            status = "staggered iterations not converged (crack running)"
            break
        R = float(r.reactions[2 * top + 1].sum())
        tip = float(P[(np.abs(P[:, 1] - 0.5) < 1e-12) & (r.d > 0.95), 0].max())
        hist.append({"delta": float(f), "reaction": R, "crack_tip": tip, "stagger": r.n_stagger})
        if len(hist) > 2 and 0.9 * max(h["reaction"] for h in hist) > R:
            break
        if time.perf_counter() - t0 > budget:
            status = "time budget"
            break
    k = int(np.argmax([h["reaction"] for h in hist]))
    return {
        "delta_peak_over_griffith": hist[k]["delta"],
        "status": status,
        "wall_s": time.perf_counter() - t0,
        "stagger_max": max(h["stagger"] for h in hist),
        "steps": hist,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    ap.add_argument("--budget", type=float, default=150.0)
    a = ap.parse_args()
    out: dict[str, Any] = {"plate": [], "length": [], "split": split_cost(grid(0.04))}
    c = out["split"]
    for k in ("energy", "residual", "tangent"):
        print(
            f"{k}: library {c[k + '_library_us']:.2f}, closed form {c[k + '_closed_us']:.2f} microseconds per point "
            f"(x {c[k + '_library_us'] / c[k + '_closed_us']:.1f}), largest relative difference "
            f"{c[k + '_rel_difference']:.1e}",
            flush=True,
        )
    for ell in (0.04, 0.02):
        mesh = grid(ell)
        dG = griffith(mesh)
        for model in ("AT2", "AT1"):
            r = fracture(mesh, ell, model, dG, a.budget)
            amp = 1 + (0.5 if model == "AT2" else 0.375) * 0.25
            r |= {
                "ell": ell,
                "model": model,
                "cells": len(mesh.cells),
                "delta_griffith": dG,
                "with_discrete_Gc": r["delta_peak_over_griffith"] / np.sqrt(amp),
            }
            out["plate"].append(r)
            print(
                f"ell = {ell:g} {model}: {len(mesh.cells)} cells, peak at {r['delta_peak_over_griffith']:.2f} delta_G, "
                f"{r['with_discrete_Gc']:.3f} with Gc_eff; max staggered iterations {r['stagger_max']}, "
                f"{r['wall_s']:.0f} s, {r['status']}",
                flush=True,
            )
    print("length for a given strength (l_I = E Gc / sigma_ts^2)")
    for lI in (0.1, 1.0, 5.0, 20.0):
        row = {"irwin_mm": lI, "ell_AT1_mm": 3 / 8 * lI, "ell_AT2_mm": 27 / 256 * lI}
        row |= {
            "cells_2d_100mm_AT1": (100 / (row["ell_AT1_mm"] / 4)) ** 2,
            "cells_3d_100mm_AT1": (100 / (row["ell_AT1_mm"] / 4)) ** 3,
        }
        out["length"].append(row)
        print("  " + ", ".join(f"{k} = {v:.3g}" for k, v in row.items()))
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
