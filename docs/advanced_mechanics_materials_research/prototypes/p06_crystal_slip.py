"""P06: from the Schmid/Taylor algebra of toporlogy to crystals that slip and rotate.

Isolated prototype: a rigid-viscoplastic Taylor polycrystal (every grain takes the velocity gradient of the sample),
rate-sensitive slip gamma_s = |tau_s|^n sign(tau_s) with unit critical shear stress, solved for the five deviatoric
stress components of each grain by Newton with continuation in n. The rate-independent limit is a linear programme that
toporlogy.core.crystal.taylor_factor already solves: an independent oracle for every grain.

Usage: python p06_crystal_slip.py [--json results/p06.json]
"""

from __future__ import annotations

import argparse
import json
from typing import Any

import numpy as np

from toporlogy.core.crystal import random_orientations, slip_systems, taylor_factor

_B = np.zeros((5, 3, 3))  # orthonormal basis of symmetric deviators
_B[0] = np.diag([1, -1, 0]) / np.sqrt(2)
_B[1] = np.diag([-1, -1, 2]) / np.sqrt(6)
for _k, (_i, _j) in enumerate(((1, 2), (0, 2), (0, 1))):
    _B[2 + _k, _i, _j] = _B[2 + _k, _j, _i] = 1 / np.sqrt(2)


def systems(family: str) -> tuple[np.ndarray, np.ndarray]:
    """Schmid vectors (ns, 5) in the deviator basis and slip dyads b x n (ns, 3, 3)."""
    n, b = slip_systems(family)
    dyad = np.einsum("si,sj->sij", b, n)
    P = 0.5 * (dyad + np.swapaxes(dyad, 1, 2))
    return np.einsum("sij,kij->sk", P, _B), dyad


def slip_rates(P: np.ndarray, D: np.ndarray, n: float) -> tuple[np.ndarray, np.ndarray, int]:
    """Deviatoric stress (g, 5) and slip rates (g, ns) of grains with crystal-frame strain rates D (g, 5)."""
    s = np.linalg.solve(np.broadcast_to(P.T @ P, (len(D), 5, 5)), D[..., None])[..., 0]
    total = 0
    m = 1.0
    while True:
        for _ in range(200):
            tau = s @ P.T
            a = np.abs(tau) ** (m - 1)
            r = (a * tau) @ P - D
            err = np.abs(r).max(1)
            if err.max() <= 1e-11:
                break
            J = np.einsum("gs,sk,sl->gkl", m * a, P, P)
            ds = -np.linalg.solve(J + 1e-14 * np.trace(J, axis1=1, axis2=2)[:, None, None] * np.eye(5), r[..., None])[
                ..., 0
            ]
            step = np.ones(len(D))
            for _ in range(40):  # backtracking per grain on the residual
                t2 = (s + step[:, None] * ds) @ P.T
                e2 = np.abs((np.abs(t2) ** (m - 1) * t2) @ P - D).max(1)
                bad = ~(e2 <= (1 - 1e-3 * step) * err) & (err > 1e-11)
                if not bad.any():
                    break
                step[bad] *= 0.5
            s = s + step[:, None] * ds
            total += 1
        else:
            raise ArithmeticError(f"no convergence at n = {m}")
        if m >= n:
            return s, np.abs(tau) ** (m - 1) * tau, total
        new = min(n, 1.6 * m + 0.4)
        s = s * (np.abs(s @ P.T).max(1)[:, None]) ** (m / new - 1)  # keeps the largest slip rate
        m = new


def expm_skew(W: np.ndarray) -> np.ndarray:
    w = np.stack([W[:, 2, 1], W[:, 0, 2], W[:, 1, 0]], 1)
    t = np.linalg.norm(w, axis=1)[:, None, None]
    t = np.where(t < 1e-14, 1e-14, t)
    return np.eye(3) + np.sin(t) / t * W + (1 - np.cos(t)) / t**2 * (W @ W)


def near(g: np.ndarray, axes: list[tuple[int, int, int]], deg: float) -> float:
    """Share of grains whose sample z axis lies within ``deg`` of a crystal direction of the given families."""
    v = np.abs(g[:, :, 2])
    v = np.sort(v, 1)[:, ::-1]
    c = np.max([v @ (np.sort(np.abs(a))[::-1] / np.linalg.norm(a)) for a in axes], axis=0)
    return float((c >= np.cos(np.deg2rad(deg))).mean())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    out: dict[str, Any] = {}
    g = random_orientations(400, seed=3)
    Dten = np.diag([-0.5, -0.5, 1.0])
    for fam in ("fcc", "bcc"):
        try:
            P, _ = systems(fam)
        except (KeyError, ValueError):
            continue
        M = taylor_factor(fam, g, Dten)
        Dc = np.einsum("gij,jk,glk,mil->gm", g, Dten, g, _B)
        rows = []
        for n in (5.0, 10.0, 20.0, 50.0, 100.0, 200.0):
            s, gam, its = slip_rates(P, Dc, n)
            Mw = np.einsum("gk,gk->g", s, Dc)
            rows.append(
                {
                    "n": n,
                    "mean_work": float(Mw.mean()),
                    "max_rel_dev": float(np.abs(Mw / M - 1).max()),
                    "active_systems": float((np.abs(gam) > 0.05 * np.abs(gam).max(1, keepdims=True)).sum(1).mean()),
                }
            )
            print(
                f"{fam}: n = {n:5.0f}  <M> = {rows[-1]['mean_work']:.4f}  max |M_n/M - 1| = "
                f"{rows[-1]['max_rel_dev']:.4f}"
                f"  active systems {rows[-1]['active_systems']:.1f}  Newton steps {its}",
                flush=True,
            )
        print(f"{fam}: linear programme <M> = {M.mean():.4f}")
        out[fam] = {"lp_mean": float(M.mean()), "power_law": rows}
    P, dy = systems("fcc")
    for name, D, axes in (("tension", Dten, [(1, 1, 1), (1, 0, 0)]), ("compression", -Dten, [(1, 1, 0)])):
        q, de = g.copy(), 0.02
        before, m0 = near(q, axes, 15), float(taylor_factor("fcc", q, D).mean())
        for _ in range(50):
            Dc = np.einsum("gij,jk,glk,mil->gm", q, D, q, _B)
            _, gam, _ = slip_rates(P, Dc, 30.0)
            Lp = np.einsum("gs,sij->gij", gam, dy)
            sk = 0.5 * (Lp - np.swapaxes(Lp, 1, 2))
            om = -np.einsum("gji,gjk,gkl->gil", q, sk, q)
            q = q @ np.swapaxes(expm_skew(om * de), 1, 2)
        after = near(q, axes, 15)
        orth = float(np.abs(q @ np.swapaxes(q, 1, 2) - np.eye(3)).max())
        m1 = float(taylor_factor("fcc", q, D).mean())
        out[name] = {
            "axes": axes,
            "share_before": before,
            "share_after": after,
            "M_before": m0,
            "M_after": m1,
            "orthogonality": orth,
        }
        print(
            f"{name}: strain 1.0, share of grains within 15 deg of {axes}: {before:.2f} -> {after:.2f}; "
            f"<M> {m0:.3f} -> {m1:.3f}; |g g^T - I| {orth:.1e}"
        )
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
