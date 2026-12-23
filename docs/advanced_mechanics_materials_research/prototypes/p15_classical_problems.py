"""P15: four classical problems of the requested catalogue that the repository does not run yet, on its existing
elements.

Isolated prototype (public API only).

    Cook        tapered plane-stress panel (E = 1, nu = 1/3, shear 1): deflection of the middle of the loaded edge
    Kirsch      circular hole under tension, quarter ring with the exact displacement on the outer arc: hoop stress 3
    roof        Scordelis-Lo roof on FlatShell: vertical deflection of the free edge
    cylinder    pinched cylinder with end diaphragms on FlatShell: deflection under the load

The Kirsch value is exact. For the other three the script gives its own convergence and extrapolation; the numbers
usually quoted (23.96, 0.3024, 1.8248e-5) are written from general knowledge, their sources were NOT opened here, so
they are printed for orientation and are not acceptance values.

Usage: python p15_classical_problems.py [--json results/p15.json]
"""

from __future__ import annotations

import argparse
import json
from typing import Any

import numpy as np

from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem
from toporlogy.fem.shell import FlatShell, cylinder_surface


def richardson(v: list[float]) -> tuple[float, float]:
    """(observed order, limit) from the last three values, mesh ratio 2."""
    a, b, c = v[-3:]
    p = float(np.log2(abs((a - b) / (b - c))))
    return p, float(c + (c - b) / (2**p - 1))


def cook(element: str, n: int) -> float:
    m = rectangle(n, n, 1.0, 1.0, element)
    s, t = m.points[:, 0], m.points[:, 1]
    P = np.stack([48 * s, 44 * s + t * (44 * (1 - s) + 16 * s)], 1)
    m = Mesh(P, m.cells, element)
    pr = ElasticProblem(m, D_plane_stress(1 / 3))
    left, right = np.flatnonzero(P[:, 0] < 1e-9), np.flatnonzero(P[:, 0] > 48 - 1e-9)
    right = right[np.argsort(P[right, 1])]
    f, h = np.zeros(2 * len(P)), 1.0 / n
    if element == "Q4":
        w = np.r_[0.5, np.ones(n - 1), 0.5] * h
    else:
        w = np.zeros(2 * n + 1)
        for k in range(n):
            w[2 * k : 2 * k + 3] += h * np.array([1, 4, 1]) / 6
    f[2 * right + 1] = w
    u = np.asarray(pr.solve(f, Dirichlet([(2 * left, 0.0), (2 * left + 1, 0.0)])).u).ravel()
    return float(u[2 * right[len(right) // 2] + 1])


def kirsch(element: str, n: int) -> float:
    """Hoop stress at the top of the hole (exact 3) for unit tension along x, E = 1, nu = 0.3, plane stress."""
    nu, R = 0.3, 4.0
    m = rectangle(n, n, 1.0, 1.0, element)
    r, th = R ** m.points[:, 0], np.pi / 2 * m.points[:, 1]
    P = np.stack([r * np.cos(th), r * np.sin(th)], 1)
    P[np.abs(P) < 1e-14] = 0.0
    m = Mesh(P, m.cells, element)
    G, k = 1 / (2 * (1 + nu)), (3 - nu) / (1 + nu)
    ux = (r * (k + 1) * np.cos(th) + 2 / r * ((1 + k) * np.cos(th) + np.cos(3 * th)) - 2 / r**3 * np.cos(3 * th)) / (
        8 * G
    )
    uy = (r * (k - 3) * np.sin(th) + 2 / r * ((1 - k) * np.sin(th) + np.sin(3 * th)) - 2 / r**3 * np.sin(3 * th)) / (
        8 * G
    )
    o = np.flatnonzero(r > R - 1e-9)
    bc = Dirichlet(
        [
            (2 * o, ux[o]),
            (2 * o + 1, uy[o]),
            (2 * np.flatnonzero((P[:, 0] == 0) & (r < R - 1e-9)), 0.0),
            (2 * np.flatnonzero((P[:, 1] == 0) & (r < R - 1e-9)) + 1, 0.0),
        ]
    )
    pr = ElasticProblem(m, D_plane_stress(nu))
    u = np.asarray(pr.solve(np.zeros(2 * len(P)), bc).u).ravel()
    top = np.flatnonzero(P[:, 0] == 0)
    top = top[np.argsort(P[top, 1])][:1]
    ring = np.flatnonzero(np.abs(r - 1) < 1e-12)  # hoop strain on the free edge
    ring = ring[np.argsort(th[ring])][-3:]
    ut = -np.sin(th[ring]) * u[2 * ring] + np.cos(th[ring]) * u[2 * ring + 1]
    d = np.polyfit(th[ring] - np.pi / 2, ut, 2)
    return float(d[1] + u[2 * top[0] + 1])  # sigma = E (du_t/dtheta + u_r) / r


def roof(n: int) -> float:
    R, L, t, E, q, ang = 25.0, 50.0, 0.25, 4.32e8, 90.0, np.deg2rad(40)
    m = cylinder_surface(R, L / 2, n, n, ang)
    z0, z1, crown = m.node_sets["bottom"], m.node_sets["top"], m.node_sets["start"]
    fx = np.concatenate(
        [
            6 * z0,
            6 * z0 + 1,
            6 * z0 + 5,
            6 * z1 + 2,
            6 * z1 + 3,
            6 * z1 + 4,
            6 * crown + 1,
            6 * crown + 3,
            6 * crown + 5,
        ]
    )
    s = FlatShell(m, t, 0.0, fx)
    F = np.zeros(s.ndof)
    for c in range(4):
        np.add.at(F, 6 * m.facets[:, c], -q * s.sizes[:, 0] * s.sizes[:, 1] / 4)
    u = np.asarray(
        s.solve(np.full(m.ne, E), F).detach()
        if hasattr(s.solve(np.full(m.ne, E), F), "detach")
        else s.solve(np.full(m.ne, E), F)
    )
    tip = np.intersect1d(m.node_sets["end"], z1)[0]
    return float(-u[6 * tip])


def cylinder(n: int) -> float:
    R, L, t, E = 300.0, 600.0, 3.0, 3e6
    m = cylinder_surface(R, L / 2, n, n, np.pi / 2)
    z0, z1, a, b = m.node_sets["bottom"], m.node_sets["top"], m.node_sets["start"], m.node_sets["end"]
    fx = np.concatenate(
        [
            6 * z0,
            6 * z0 + 1,
            6 * z0 + 5,
            6 * z1 + 2,
            6 * z1 + 3,
            6 * z1 + 4,
            6 * a + 1,
            6 * a + 3,
            6 * a + 5,
            6 * b,
            6 * b + 4,
            6 * b + 5,
        ]
    )
    s = FlatShell(m, t, 0.3, fx)
    F = np.zeros(s.ndof)
    p = np.intersect1d(a, z1)[0]
    F[6 * p] = -0.25
    r = s.solve(np.full(m.ne, E), F)
    return float(-np.asarray(r.detach() if hasattr(r, "detach") else r)[6 * p])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    out: dict[str, Any] = {}
    for name, fn, meshes, quoted in (
        ("Cook Q4", lambda n: cook("Q4", n), (4, 8, 16, 32, 64), 23.96),
        ("Cook Q9", lambda n: cook("Q9", n), (4, 8, 16, 32), 23.96),
        ("Kirsch Q4", lambda n: kirsch("Q4", n), (8, 16, 32, 64), 3.0),
        ("Kirsch Q9", lambda n: kirsch("Q9", n), (4, 8, 16, 32), 3.0),
        ("Scordelis-Lo roof, FlatShell", roof, (4, 8, 16, 32), 0.3024),
        ("pinched cylinder, FlatShell", cylinder, (8, 16, 32, 64), 1.8248e-5),
    ):
        v = [fn(n) for n in meshes]
        p, lim = richardson(v)
        out[name] = {
            "meshes": list(meshes),
            "values": v,
            "observed_order": p,
            "extrapolated": lim,
            "quoted_value": quoted,
        }
        print(
            f"{name:30s} " + " ".join(f"{x:.6g}" for x in v) + f"   order {p:.2f}, limit {lim:.6g}, quoted {quoted:g} "
            f"(last mesh {100 * (v[-1] / quoted - 1):+.2f} %)",
            flush=True,
        )
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
