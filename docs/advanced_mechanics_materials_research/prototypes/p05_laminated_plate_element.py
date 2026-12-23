"""P05: a laminated shear-deformable plate/shell facet from the laminate algebra that toporlogy already has.

Isolated prototype. Four-node element, five DOFs per node (u, v, w, bx, by) with the slopes bx, by of the normal as in
toporlogy.fem.plate (gamma = grad w - b, in-plane displacement u(z) = u - z b). Membrane-bending coupling through the
ABD matrix of toporlogy.core.laminate, transverse shear with the tying of MITC4 (mid-side sampling), or fully integrated
as the negative control for shear locking.

Reference: Navier solution of the first-order theory for a simply supported cross-ply plate under
q0 sin(pi x/a) sin(pi y/b); derived here from the energy (5 x 5 system).

Usage: python p05_laminated_plate_element.py [--json results/p05.json]
"""

from __future__ import annotations

import argparse
import json
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.laminate import abd_matrix, transformed_reduced_stiffness

E1, E2, G12, G13, G23, NU12, KS = 25.0, 1.0, 0.5, 0.5, 0.2, 0.25, 5.0 / 6.0  # the usual normalised graphite-epoxy ply


def section(angles: list[float], h: float) -> tuple[np.ndarray, np.ndarray]:
    """ABD (6, 6) and the transverse shear stiffness (2, 2) of equal plies."""
    n21 = NU12 * E2 / E1
    d = 1 - NU12 * n21
    Q = np.array([[E1 / d, NU12 * E2 / d, 0], [NU12 * E2 / d, E2 / d, 0], [0, 0, G12]])
    t = np.full(len(angles), h / len(angles))
    ABD = np.asarray(abd_matrix(transformed_reduced_stiffness(Q, np.array(angles, float)), t))
    As = np.zeros((2, 2))
    for a, ti in zip(np.deg2rad(angles), t, strict=True):
        c, s = np.cos(a), np.sin(a)
        R = np.array([[c, s], [-s, c]])
        As += KS * ti * R.T @ np.diag([G13, G23]) @ R
    return ABD, As


def navier(ABD: np.ndarray, As: np.ndarray, a: float, b: float, q0: float) -> np.ndarray:
    """Amplitudes (U, V, W, X, Y) for u = U cos ax sin by, v = V sin cos, w = W sin sin, bx = X cos sin, by = Y "
    "sin cos."""
    al, be = np.pi / a, np.pi / b
    A, B, D = ABD[:3, :3], ABD[:3, 3:], ABD[3:, 3:]
    m = np.array(
        [[-al, 0, 0, 0, 0], [0, -be, 0, 0, 0], [be, al, 0, 0, 0.0]]
    )  # eps_x, eps_y (sin sin), gamma_xy (cos cos)
    k = -np.array([[0, 0, 0, -al, 0], [0, 0, 0, 0, -be], [0, 0, 0, be, al]])  # kappa = -grad b
    g = np.array([[0, 0, al, -1, 0], [0, 0, be, 0, -1.0]])
    K = m.T @ A @ m + m.T @ B @ k + k.T @ B @ m + k.T @ D @ k + g.T @ As @ g
    return np.linalg.solve(K, np.array([0, 0, q0, 0, 0.0]))


_GP = 1 / np.sqrt(3.0)
_C = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1.0]])


def shape(xi: float, et: float) -> tuple[np.ndarray, np.ndarray]:
    N = 0.25 * (1 + _C[:, 0] * xi) * (1 + _C[:, 1] * et)
    dN = 0.25 * np.stack([_C[:, 0] * (1 + _C[:, 1] * et), _C[:, 1] * (1 + _C[:, 0] * xi)])
    return N, dN


def element(X: np.ndarray, ABD: np.ndarray, As: np.ndarray, mitc: bool) -> np.ndarray:
    """Stiffness (20, 20) of a quadrilateral with corners X (4, 2)."""

    def nat_shear(xi: float, et: float) -> np.ndarray:
        """Covariant shear strains [g_xi, g_eta] = J [w,x - bx; w,y - by] as (2, 20)."""
        N, dN = shape(xi, et)
        J = dN @ X
        B = np.zeros((2, 20))
        B[:, 2::5] = dN
        B[:, 3::5] = -np.outer(J[:, 0], N)
        B[:, 4::5] = -np.outer(J[:, 1], N)
        return B

    gA, gC, gD, gB = nat_shear(0, -1)[0], nat_shear(0, 1)[0], nat_shear(-1, 0)[1], nat_shear(1, 0)[1]
    K = np.zeros((20, 20))
    for xi in (-_GP, _GP):
        for et in (-_GP, _GP):
            N, dN = shape(xi, et)
            J = dN @ X
            det = np.linalg.det(J)
            dX = np.linalg.solve(J, dN)
            Bm = np.zeros((6, 20))
            Bm[0, 0::5], Bm[1, 1::5], Bm[2, 0::5], Bm[2, 1::5] = dX[0], dX[1], dX[1], dX[0]
            Bm[3, 3::5], Bm[4, 4::5], Bm[5, 3::5], Bm[5, 4::5] = -dX[0], -dX[1], -dX[1], -dX[0]
            if mitc:
                Bn = np.stack([0.5 * (1 - et) * gA + 0.5 * (1 + et) * gC, 0.5 * (1 - xi) * gD + 0.5 * (1 + xi) * gB])
            else:
                Bn = nat_shear(xi, et)
            Bs = np.linalg.solve(J, Bn)
            K += det * (Bm.T @ ABD @ Bm + Bs.T @ As @ Bs)
    return K


def solve(
    n: int, a: float, b: float, ABD: np.ndarray, As: np.ndarray, q0: float, mitc: bool, distort: float = 0.0
) -> tuple[np.ndarray, np.ndarray]:
    x, y = np.meshgrid(np.linspace(0, a, n + 1), np.linspace(0, b, n + 1), indexing="ij")
    P = np.stack([x.ravel(), y.ravel()], 1)
    if distort:
        rng = np.random.default_rng(1)
        inner = (P[:, 0] > 0) & (P[:, 0] < a) & (P[:, 1] > 0) & (P[:, 1] < b)
        P[inner] += distort / n * np.array([a, b]) * rng.uniform(-1, 1, (int(inner.sum()), 2))
    idx = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    cells = np.stack([idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]], -1).reshape(-1, 4)
    ndof = 5 * len(P)
    I, J_, V = [], [], []
    f = np.zeros(ndof)
    for c in cells:
        dof = (5 * c[:, None] + np.arange(5)).ravel()
        K = element(P[c], ABD, As, mitc)
        I.append(np.repeat(dof, 20))
        J_.append(np.tile(dof, 20))
        V.append(K.ravel())
        for xi in (-_GP, _GP):
            for et in (-_GP, _GP):
                N, dN = shape(xi, et)
                X = N @ P[c]
                f[5 * c + 2] += N * np.linalg.det(dN @ P[c]) * q0 * np.sin(np.pi * X[0] / a) * np.sin(np.pi * X[1] / b)
    K = sp.csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J_))), shape=(ndof, ndof))
    ex, ey = (P[:, 0] < 1e-12) | (P[:, 0] > a - 1e-12), (P[:, 1] < 1e-12) | (P[:, 1] > b - 1e-12)
    fix = np.zeros((len(P), 5), bool)
    fix[ex] |= np.array([0, 1, 1, 0, 1], bool)
    fix[ey] |= np.array([1, 0, 1, 1, 0], bool)
    free = np.flatnonzero(~fix.ravel())
    u = np.zeros(ndof)
    u[free] = spla.splu(K[free][:, free]).solve(f[free])
    return u.reshape(-1, 5), P


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    args = ap.parse_args()
    out: dict[str, Any] = {}
    a = b = 1.0
    print("exact first-order theory, w* = 100 w E2 h^3 / (q0 a^4)")
    for lay in ([0, 90, 90, 0], [0, 90], [0, 90, 0]):
        for r in (4, 10, 100):
            ABD, As = section(lay, a / r)
            print(f"  {str(lay):16s} a/h = {r:3d}  w* = {100 * navier(ABD, As, a, b, 1.0)[2] * E2 * (a / r) ** 3:.4f}")
    print("centre deflection over the exact first-order solution")
    for lay in ([0, 90, 90, 0], [0, 90]):
        for r in (10, 100, 1000):
            ABD, As = section(lay, a / r)
            W = navier(ABD, As, a, b, 1.0)[2]
            row = {}
            for kind, mitc, dist in (("MITC4", True, 0.0), ("MITC4 distorted", True, 0.25), ("full shear", False, 0.0)):
                row[kind] = []
                for n in (4, 8, 16, 32):
                    u, P = solve(n, a, b, ABD, As, 1.0, mitc, dist)
                    i = int(np.argmin(np.linalg.norm(P - 0.5, axis=1)))
                    ref = W * np.sin(np.pi * P[i, 0]) * np.sin(np.pi * P[i, 1])
                    row[kind].append(float(u[i, 2] / ref))
                e = np.abs(np.array(row[kind]) - 1)
                print(
                    f"  {str(lay):16s} a/h = {r:4d} {kind:16s} "
                    + " ".join(f"{v:9.5f}" for v in row[kind])
                    + f"   order {np.log2(e[-2] / e[-1]):.2f}"
                )
            out[f"{lay} a/h={r}"] = row
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
