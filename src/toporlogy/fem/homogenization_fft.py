"""Periodic homogenisation of large voxel cells by conjugate gradients with an FFT preconditioner.

Same discretisation as :func:`toporlogy.fem.homogenization.homogenize_elasticity` (Q4 / H8 elements on the periodic
grid), so both give the same numbers; the direct solver there needs memory for the factor of a three-dimensional
periodic matrix, this one only a few vectors. The preconditioner is the exact inverse of the same finite-element
operator for a *uniform* material: on a periodic grid it is a convolution, i.e. one 2 × 2 or 3 × 3 matrix per wave
number (Ladecký et al. 2023: "optimal" because the number of iterations does not grow when the grid is refined; from
memory, derived here). It does grow with the contrast of the material.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.domain import Domain
from toporlogy.fem.elements import D_iso, D_plane_stress, element_matrix_from_D
from toporlogy.references import cite

__all__ = ["FFTHomogenized", "homogenize_fft"]


@dataclass(frozen=True)
class FFTHomogenized:
    """Effective stiffness ``C`` (Voigt), iterations and final relative residual of every unit strain; ``fields``
    (n_elements, nloc, cases): displacements of the corners of every element of size 1, if they were asked for."""

    C: np.ndarray
    iterations: tuple[int, ...]
    residual: tuple[float, ...]
    fields: np.ndarray | None = None


class _PeriodicGrid:
    """Matrix-free Σ_e E_e k_p(e) on a periodic grid; vectors have the shape (dim, n₁, …). ``KE`` (p, nloc, nloc) with
    the number ``phase`` (n_elements,) of each element, or one for all."""

    def __init__(self, shape: tuple[int, ...], KE: np.ndarray, phase: np.ndarray | None = None) -> None:
        self.shape, self.dim, self.KE = shape, len(shape), KE if KE.ndim == 3 else KE[None]
        self.of: list[Any] = [slice(None)]
        if phase is not None:
            self.of = [np.flatnonzero(phase == p) for p in range(len(self.KE))]
        self.corners = np.asarray(Domain((1,) * self.dim).corners)
        self.axes = tuple(range(1, self.dim + 1))

    def gather(self, u: np.ndarray) -> np.ndarray:
        """(n_elements, nloc) corner values, node-major as the element matrices."""
        return np.stack([np.roll(u, tuple(-c), axis=self.axes).reshape(self.dim, -1) for c in self.corners],
                        axis=0).transpose(2, 0, 1).reshape(-1, self.dim * len(self.corners))

    def scatter(self, f: np.ndarray) -> np.ndarray:
        g = f.reshape(-1, len(self.corners), self.dim).transpose(1, 2, 0)
        out = np.zeros((self.dim, *self.shape))
        for a, c in enumerate(self.corners):
            out += np.roll(g[a].reshape(self.dim, *self.shape), tuple(c), axis=self.axes)
        return out

    def forces(self, E: np.ndarray, ue: np.ndarray) -> np.ndarray:
        """(n_elements, nloc) nodal forces of the elements for their corner values."""
        f = np.empty((len(E), self.KE.shape[1]))
        for of, K in zip(self.of, self.KE, strict=True):
            f[of] = E[of, None] * (ue[of] @ K if len(ue) > 1 else ue @ K)
        return f

    def apply(self, E: np.ndarray, u: np.ndarray) -> np.ndarray:
        return self.scatter(self.forces(E, self.gather(u)))

    def inverse_symbol(self) -> np.ndarray:
        """Pseudo-inverse of the uniform operator for every wave number, (…, dim, dim); zero for the mean."""
        one = np.ones(int(np.prod(self.shape)))
        S = np.empty((*self.shape[:-1], self.shape[-1] // 2 + 1, self.dim, self.dim), complex)
        for k in range(self.dim):
            u = np.zeros((self.dim, *self.shape))
            u[(k, *(0,) * self.dim)] = 1.0
            S[..., :, k] = np.moveaxis(np.fft.rfftn(self.apply(one, u), axes=self.axes), 0, -1)
        S[(0,) * self.dim] = np.eye(self.dim)
        out = np.linalg.inv(S)
        out[(0,) * self.dim] = 0.0
        return out


@cite("ladecky_2023", note="periodic finite elements preconditioned by the uniform material in Fourier space; from "
                           "memory, derived in the module")
def homogenize_fft(E: Any, nu: float = 0.3, D: np.ndarray | None = None, cases: Any = None, rtol: float = 1e-8,
                   max_iter: int = 5000, phase: Any = None, keep: bool = False) -> FFTHomogenized:
    """Effective stiffness of the periodic cell with element moduli ``E`` (array of the shape of the grid, > 0) and one
    Poisson's ratio (or one unit-modulus elasticity ``D``; or several, (p, k, k), and the number ``phase`` of each
    element, in the shape of the grid). ``cases``: unit strains to solve (None = all); rows and columns of the others
    stay NaN. ``keep``: also the displacements.
    Stops at ‖r‖ <= ``rtol`` ‖b‖; RuntimeError after ``max_iter``."""
    e = np.asarray(E, float)
    dim = e.ndim
    if dim not in (2, 3) or min(e.shape) < 2 or not np.all(np.isfinite(e)) or np.any(e <= 0):
        raise ValueError("E: a 2-D or 3-D grid of positive moduli, at least 2 elements per axis")
    D = (D_iso(nu) if dim == 3 else D_plane_stress(nu)) if D is None else np.asarray(D, float)
    cell, El = "Q4" if dim == 2 else "H8", e.ravel()
    if D.ndim == 3:
        of = np.asarray(phase)
        if phase is None or of.shape != e.shape or of.dtype.kind not in "iu" or of.min() < 0 or of.max() >= len(D):
            raise ValueError(f"phase: for every element the number of one of the {len(D)} elasticities")
        KE = np.array([element_matrix_from_D(dim, cell, d) for d in D])
        grid = _PeriodicGrid(e.shape, KE, of.ravel())
        share = np.bincount(of.ravel(), weights=El, minlength=len(D)) / El.sum()
        inv = _PeriodicGrid(e.shape, np.einsum("p,pij->ij", share, KE)).inverse_symbol()          # beside the mean
    else:
        KE = element_matrix_from_D(dim, cell, D)
        grid = _PeriodicGrid(e.shape, KE)
        inv = grid.inverse_symbol()
    nv = 3 if dim == 2 else 6
    todo = tuple(range(nv)) if cases is None else tuple(int(c) for c in cases)
    pairs = [(0, 0), (1, 1), (0, 1)] if dim == 2 else [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]

    def precondition(r: np.ndarray) -> np.ndarray:
        h = np.fft.rfftn(r, axes=grid.axes)
        return np.fft.irfftn(np.einsum("...ij,j...->i...", inv, h), s=grid.shape, axes=grid.axes)
    fields, its, res = {}, [], []
    for c in todo:
        i, j = pairs[c]
        eps = np.zeros((dim, dim))
        eps[i, j] = eps[j, i] = 1.0 if i == j else 0.5                        # engineering shear strain 1
        affine = (grid.corners @ eps).reshape(-1)                         # displacement of the corners of any element
        b = -grid.scatter(grid.forces(El, affine[None, :]))
        x, r = np.zeros_like(b), b.copy()
        nb, n = float(np.linalg.norm(b)), 0
        floor = 1e-14 * float(np.linalg.norm(El)) * float(np.abs(KE).max())           # a uniform cell: b is rounding
        rr, stop = nb, max(rtol * nb, floor)
        if rr > stop:
            z = precondition(r)
            p, rz = z.copy(), float((r * z).sum())
            while rr > stop:
                if n == max_iter:
                    raise RuntimeError(f"unit strain {c}: residual {rr / nb:.1e} after {max_iter} iterations")
                q = grid.apply(El, p)
                a = rz / float((p * q).sum())
                x += a * p
                r -= a * q
                rr = float(np.linalg.norm(r))
                z = precondition(r)
                new = float((r * z).sum())
                p = z + new / rz * p
                rz, n = new, n + 1
        fields[c] = grid.gather(x) + affine
        its.append(n)
        res.append(0.0 if nb <= floor else rr / nb)
    C = np.full((nv, nv), np.nan)
    for a_, ua in fields.items():
        f = grid.forces(El, ua)
        for b_, ub in fields.items():
            C[a_, b_] = float((f * ub).sum()) / El.size
    return FFTHomogenized(C, tuple(its), tuple(res), np.stack([fields[c] for c in todo], axis=2) if keep else None)
