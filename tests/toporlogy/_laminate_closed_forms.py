"""Closed forms of the first-order shear theory for tests of laminated plates and shells, written without the element.

Everything here is a small linear system for the amplitudes q = [U, V, W, Φ₁, Φ₂] of one harmonic. The sections come in
as the matrix C (8, 8) of [ε_x, ε_y, γ_xy, κ_x, κ_y, κ_xy, γ_xz, γ_yz], so that a wrong section and a wrong element can
be told apart.

* :func:`cross_ply` - rectangular plate or cylindrical panel (radius R, x along the axis, s along the arc), simply
  supported with v = w = φ_s = 0 on x = 0, a and u = w = φ_x = 0 on s = 0, b; cross-ply sections.
      u = U cos αx sin βs , v = V sin αx cos βs , w = W sin αx sin βs , φ_x = Φ₁ cos αx sin βs , φ_s = Φ₂ sin αx cos βs
  The strains are those of a shell whose displacement is u + zφ, constant and linear parts in z:
      ε_s = v,s + w/R ,  κ_s = φ_s,s + ε_s/R ,  κ_xs = φ_x,s + φ_s,x + v,x/R ,  γ_sz = φ_s + w,s − v/R .
* :func:`angle_ply` - flat plate, u = w = φ_y = 0 on x = 0, a and v = w = φ_x = 0 on y = 0, b; sections with
  A₁₆ = A₂₆ = D₁₆ = D₂₆ = 0 and B₁₆, B₂₆ ≠ 0 (antisymmetric angle-ply).
      u = U sin αx cos βy , v = V cos αx sin βy , w and φ as above.
"""
from __future__ import annotations

import math

import numpy as np

__all__ = ["cross_ply", "angle_ply", "Harmonic"]


class Harmonic:
    """The system of one harmonic: ``K`` (5, 5) stiffness per ∫sin² = a b / 4, ``H`` (8, 5) strain amplitudes. Without a
    wave along y (n = 0) only v and φ₂ are left, without one along x (m = 0) only u and φ₁."""

    def __init__(self, C: np.ndarray, H: np.ndarray, al: float, be: float) -> None:
        self.C, self.H, self.al, self.be = np.asarray(C, float), H, al, be
        self.K = H.T @ self.C @ H
        self.on = [1, 4] if be == 0.0 else [0, 3] if al == 0.0 else [0, 1, 2, 3, 4]

    def load(self, q: float = 1.0) -> np.ndarray:
        """Amplitudes for the pressure q sin αx sin βs along +z."""
        return np.linalg.solve(self.K, [0.0, 0.0, q, 0.0, 0.0])

    def frequencies(self, I: np.ndarray) -> np.ndarray:
        """All ω of this harmonic for the inertias [∫ρ, ∫ρz, ∫ρz²]."""
        M = np.diag([I[0]] * 3 + [I[2]] * 2).astype(float)
        M[0, 3] = M[3, 0] = M[1, 4] = M[4, 1] = I[1]
        at = np.ix_(self.on, self.on)
        L = np.linalg.inv(np.linalg.cholesky(M[at]))
        return np.sqrt(np.linalg.eigvalsh(L @ self.K[at] @ L.T))

    def buckling(self, Nx: float, Ny: float, inplane: bool = True) -> float:
        """Smallest positive factor of the compression −Nx, −Ny (stress stiffness ∫N_ab u,a·u,b of all three
        displacements, or of the deflection alone)."""
        g = np.zeros(5)
        g[: 3] = Nx * self.al ** 2 + Ny * self.be ** 2
        if not inplane:
            g[:2] = 0.0
        L = np.linalg.inv(np.linalg.cholesky(self.K))
        mu = np.linalg.eigvalsh(L @ np.diag(g) @ L.T)
        return 1.0 / float(mu.max())


def cross_ply(C: np.ndarray, a: float, b: float, m: int = 1, n: int = 1, R: float = math.inf) -> Harmonic:
    al, be, c = m * math.pi / a, n * math.pi / b, 1.0 / R
    H = np.zeros((8, 5))
    H[0, 0] = -al                                                         # ε_x: sin sin
    H[1, 1], H[1, 2] = -be, c                                             # ε_s
    H[2, 0], H[2, 1] = be, al                                             # γ_xs: cos cos
    H[3, 3] = -al
    H[4, 4] = -be
    H[4] += c * H[1]
    H[5, 3], H[5, 4], H[5, 1] = be, al, c * al
    H[6, 2], H[6, 3] = al, 1.0                                            # γ_xz: cos sin
    H[7, 2], H[7, 4], H[7, 1] = be, 1.0, -c                               # γ_sz: sin cos
    C = np.asarray(C, float)
    even, odd = [0, 1, 3, 4], [2, 5]
    assert np.abs(C[np.ix_(even, odd)]).max() <= 1e-12 * np.abs(C).max() and abs(C[6, 7]) <= 1e-12 * C[6, 6]
    return Harmonic(C, H, al, be)


def angle_ply(C: np.ndarray, a: float, b: float, m: int = 1, n: int = 1) -> Harmonic:
    al, be = m * math.pi / a, n * math.pi / b
    H = np.zeros((8, 5))
    H[0, 0] = al                                                          # ε_x: cos cos
    H[1, 1] = be
    H[2, 0], H[2, 1] = -be, -al                                           # γ_xy: sin sin
    H[3, 3], H[4, 4] = -al, -be                                           # κ_x, κ_y: sin sin
    H[5, 3], H[5, 4] = be, al                                             # κ_xy: cos cos
    H[6, 2], H[6, 3], H[7, 2], H[7, 4] = al, 1.0, be, 1.0
    C = np.asarray(C, float)
    A, B, D = C[:3, :3], C[:3, 3:6], C[3:6, 3:6]
    s = 1e-12 * np.abs(C).max()
    assert max(abs(A[0, 2]), abs(A[1, 2]), abs(D[0, 2]), abs(D[1, 2]), abs(B[0, 0]), abs(B[1, 1]), abs(B[0, 1]),
               abs(B[2, 2])) <= s, "not an antisymmetric angle-ply section"
    return Harmonic(C, H, al, be)
