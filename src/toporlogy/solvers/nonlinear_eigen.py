"""Poles and zeros of a damped structure: T(s)x = 0 for T(s) = s²M + sC + Σ g_m(s) K_m with modulus functions g_m.

**Poles.** The undamped modes span a small space. In it T is a small matrix function, and the i-th pole belongs to the
i-th eigenvalue σ of the problem with the moduli taken at the pole itself, s² = −σ(s); this map contracts when the
damping is light or moderate, and Newton's method finishes it. Equal and close modes are no difficulty, because all of
them stand in the small problem and each has its place. The space then gets T(s)⁻¹T′(s)x of every pole whose residual in
the full problem is not at rounding (inverse iteration), and the poles are solved again. Two rounds are usual.

The vectors are scaled to xᵀT′(s)x = 1. Then the response near the pole is x xᵀ/(iω − s): (cᵀx)(xᵀb) is the residue.

**Zeros.** cᵀT(s)⁻¹b = 0 when the bordered matrix [[T(s), b], [cᵀ, 0]] is singular, so that zeros are found like poles.
For one place that is pushed and watched, they are the natural frequencies of the structure with this place held. For
two places there may be zeros far from the axis, in pairs ±, which turn the phase without a dip.

A group of equal poles gets vectors with xᵢᵀT′(s)xⱼ = 0, so that the residues add up there too.

**What is not claimed:** that all poles in a region were found. The small problem holds one for each undamped mode that
was given (the count of those has a proof); a material whose own relaxation is as fast as the vibration adds real poles,
which :func:`~toporlogy.core.damping.internal_variables` together with
:func:`~toporlogy.solvers.polynomial_eigen.quadratic_modes` finds for small systems. Strong damping, where two poles
meet on the real axis, and gyroscopic systems are refused or do not converge; the quadratic solver is for them.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.references import cite
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness

__all__ = ["DampedPoles", "bordered", "damped_poles", "zeros_near"]


@dataclass(frozen=True)
class DampedPoles:
    """Poles ``s`` (k,) with the vectors ``X`` (n, k), xᵀT′(s)x = 1, their ``backward`` errors and the number of
    factorisations that were needed."""

    s: np.ndarray
    X: np.ndarray
    backward: np.ndarray
    n_factor: int

    @property
    def natural(self) -> np.ndarray:
        """|s|."""
        return np.asarray(np.abs(self.s))

    @property
    def damped(self) -> np.ndarray:
        """Circular frequency of the free, decaying vibration, Im s."""
        return np.asarray(self.s.imag)

    @property
    def ratio(self) -> np.ndarray:
        """Damping ratio −Re s/|s|, negative for a vibration that grows."""
        return np.asarray(-self.s.real / np.maximum(np.abs(self.s), 1e-300))

    def residues(self, forces: np.ndarray, places: np.ndarray) -> np.ndarray:
        """(places, forces, k): the share of each pole in Cᵀ T(s)⁻¹ B is residue/(s − pole)."""
        return np.einsum("ik,jk->ijk", np.asarray(places).T @ self.X, np.asarray(forces).T @ self.X)


class _Small:
    """T in the real basis V."""

    def __init__(self, T: DynamicStiffness, V: np.ndarray) -> None:
        self.T, self.V = T, V
        self.M = V.T @ (T.M @ V)
        self.C = None if T.C is None else V.T @ (T.C @ V)
        self.K = [V.T @ (K @ V) for K, _ in T.parts]

    def stiffness(self, s: complex) -> np.ndarray:
        """T(s) − s²M."""
        A = np.zeros(self.M.shape, complex) if self.C is None else s * self.C.astype(complex)
        for g, K in zip(self.T.moduli(s), self.K, strict=True):
            A = A + g * K
        return np.asarray(A)

    def rate(self, s: complex) -> np.ndarray:
        out = 2.0 * s * self.M.astype(complex) + (0.0 if self.C is None else self.C)
        for (_, g), K in zip(self.T.parts, self.K, strict=True):
            out = out + (0.0 if g is None else complex(g.rate(s))) * K
        return np.asarray(out)

    def roots(self, s: complex) -> tuple[np.ndarray, np.ndarray]:
        """(s_j, vectors): all finite solutions with the moduli taken at ``s``, by growing −Re s_j²; Im s_j ≥ 0."""
        w, Y = sla.eig(self.stiffness(s), -self.M)
        ok = np.isfinite(w) & (np.abs(w) < 1e12 * max(abs(s) ** 2, 1e-300))
        w, Y = w[ok], Y[:, ok]
        up = np.argsort(-w.real, kind="stable")
        r = np.sqrt(w[up].astype(complex))
        return np.where(r.imag < 0.0, -r, r), Y[:, up]

    def settle(self, s: complex, place: int | None) -> tuple[complex, np.ndarray]:
        """Pole number ``place``, or the one next to ``s`` (None), to seven digits, with its vector."""
        for _ in range(80):
            r, Y = self.roots(s)
            j = place if place is not None else int(np.argmin(np.abs(r - s))) if r.size else 0
            if j >= int(r.size):
                raise RuntimeError(f"the reduced problem has {r.size} poles only")
            change, s = abs(r[j] - s), complex(r[j])
            if change <= 1e-7 * abs(s):
                return s, Y[:, j]
        raise RuntimeError(f"the pole near s = {s:.6g} does not settle: the damping is too strong for this method, use "
                           "quadratic_modes")

    def solve(self, starts: Sequence[tuple[complex, int | None]]) -> list[tuple[complex, np.ndarray]]:
        """The poles of all ``starts``. Those that lie together are taken from one solution and finished together, so
        that a double pole gets two vectors."""
        rough = [self.settle(s, place) for s, place in starts]
        out: list[tuple[complex, np.ndarray]] = list(rough)
        left = set(range(len(starts)))
        while left:
            i = min(left)
            near = 1e-5 * abs(rough[i][0])
            g = [i] if starts[i][1] is None else sorted(
                j for j in left if starts[j][1] is not None and abs(rough[j][0] - rough[i][0]) <= near)
            left -= set(g)
            if len(g) == 1:
                out[i] = self._finish(*rough[i])
                continue
            s = complex(np.mean([rough[j][0] for j in g]))
            Y = self.roots(s)[1][:, [int(starts[j][1] or 0) for j in g]]
            theta = np.zeros(len(g), complex)
            for _ in range(6):                                                            # inverse iteration in a block
                A, D = self.stiffness(s) + s * s * self.M, self.rate(s)
                Y = np.linalg.qr(np.linalg.lstsq(A, D @ Y, rcond=1e-300)[0])[0]
                L = Y
                if not self.T.symmetric:
                    L = np.linalg.qr(np.linalg.lstsq(A.T, D.T @ Y.conj(), rcond=1e-300)[0])[0]
                theta, Z = sla.eig(L.T @ A @ Y, L.T @ D @ Y)
                Y = Y @ Z
                step = complex(theta.mean())
                if abs(step) <= 1e-15 * abs(s):
                    break
                s, theta = s - step, theta - step
            for j, t, y in zip(g, theta, Y.T, strict=True):
                out[j] = (s - complex(t), y / np.linalg.norm(y))
        for (z, _), (_, place) in zip(out, starts, strict=True):
            if place is not None and abs(z.imag) <= 1e-9 * abs(z):
                raise RuntimeError(f"a mode does not oscillate any more (pole {z.real:.6g}): it has two real poles, "
                                   "use quadratic_modes")
        return out

    def _finish(self, s: complex, y: np.ndarray) -> tuple[complex, np.ndarray]:
        """Newton's method with right and left vector."""
        z = y
        for _ in range(8):
            A, D = self.stiffness(s) + s * s * self.M, self.rate(s)
            if not self.T.symmetric:
                z = _inverse(A.T, D.T @ z)
            step = (z @ (A @ y)) / (z @ (D @ y))
            s = complex(s - step)
            A, D = self.stiffness(s) + s * s * self.M, self.rate(s)
            y = _inverse(A, D @ y)
            z = y if self.T.symmetric else z
            if abs(step) <= 1e-15 * abs(s):
                break
        return s, y


def _inverse(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """A⁻¹b of length one, for a matrix that is singular up to rounding."""
    try:
        x = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        x = np.linalg.svd(A)[2][-1].conj()
    size = np.linalg.norm(x)
    return np.asarray(x / size) if np.isfinite(size) and size > 0.0 else np.linalg.svd(A)[2][-1].conj()


def _span(A: np.ndarray) -> np.ndarray:
    """Orthonormal basis of real columns; columns that add nothing are left out."""
    A = A / np.maximum(np.linalg.norm(A, axis=0), 1e-300)
    Q, R, _ = sla.qr(A, mode="economic", pivoting=True)
    d = np.abs(np.diag(R))
    return np.asarray(Q[:, d > 1e-10 * d[0]])


def _widened(V: np.ndarray, A: np.ndarray) -> np.ndarray:
    """The orthonormal ``V`` and the parts of the columns ``A`` that lie outside of it, however small: a vector that is
    right to 1e-12 still names the direction of its error to 1e-3."""
    out = [V]
    for a in A.T:
        size = np.linalg.norm(a)
        r = a
        for _ in range(3):
            for W in out:
                r = r - W @ (W.T @ r)
        d = np.linalg.norm(r)
        if d > 1e-15 * size:
            r = r / d
            for W in out:
                r = r - W @ (W.T @ r)
            out.append((r / np.linalg.norm(r))[:, None])
    return np.hstack(out)


def _backward(T: DynamicStiffness, s: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(residuals T(s_j)x_j, their backward errors)."""
    def size(A: Any) -> float:
        return float(abs(A).sum(axis=0).max()) if A is not None and A.nnz else 0.0
    m, c, k = size(T.M), size(T.C), [size(K) for K, _ in T.parts]
    R, eta = np.zeros_like(X), np.zeros(s.size)
    for j, z in enumerate(s):
        g = T.moduli(z)
        x = X[:, j]
        R[:, j] = z * z * (T.M @ x) + (0.0 if T.C is None else z * (T.C @ x)) + sum(
            a * (K @ x) for a, (K, _) in zip(g, T.parts, strict=True))
        total = abs(z) ** 2 * m + abs(z) * c + sum(abs(a) * b for a, b in zip(g, k, strict=True))
        eta[j] = np.linalg.norm(R[:, j]) / (total * np.linalg.norm(x))
    return R, eta


def _refine(T: DynamicStiffness, V: np.ndarray, starts: list[tuple[complex, int | None]], tol: float, rounds: int,
            widen: Any = None) -> DampedPoles:
    """Rounds of the small problem and inverse iterations in the full one (module notes)."""
    before, small = T.n_factor, _Small(T, V)
    pairs = small.solve(starts)
    last = np.full(len(starts), np.inf)
    for turn in range(rounds + 1):
        s = np.array([p[0] for p in pairs])
        X = small.V @ np.stack([p[1] for p in pairs], axis=1)
        _, eta = _backward(T, s, X)
        bad = np.flatnonzero((eta > tol) & ((eta > 1e-11) | (eta < 0.3 * last)))       # the rest is at rounding
        last = eta
        if not bad.size or turn == rounds:
            bad = np.flatnonzero(eta > 1e-11)
            break
        more = []
        for j in bad:
            y = T.factor(s[j]).solve(T.rate(s[j]) @ X[:, j])
            y = y / np.linalg.norm(y)
            more += [y.real, y.imag]
        small = _Small(T, (_widened if widen is None else widen)(small.V, np.stack(more, axis=1)))
        pairs = small.solve([(complex(s[i]), starts[i][1]) for i in range(s.size)])
    if bad.size:
        raise RuntimeError(f"the poles near {s[bad]} have a backward error of {eta[bad].max():.1e} after {rounds} "
                           "rounds")
    for i in range(s.size):
        for h in range(i):
            if abs(s[i] - s[h]) <= 1e-9 * abs(s[i]):
                a, b = X[:, i], X[:, h]
                if abs(np.vdot(a, b)) > (1.0 - 1e-9) * np.linalg.norm(a) * np.linalg.norm(b):
                    raise RuntimeError(f"two modes lead to the pole {s[i]:.6g}: use quadratic_modes")
    if T.symmetric:                                      # xᵢᵀT′xⱼ = δ inside a group of equal poles
        left = np.ones(s.size, bool)
        for i in range(s.size):
            if left[i]:
                g = np.flatnonzero(left & (np.abs(s - s[i]) <= 1e-9 * abs(s[i])))
                left[g] = False
                G = X[:, g].T @ (T.rate(s[i]) @ X[:, g])
                root = np.asarray(sla.sqrtm(0.5 * (G + G.T)), complex)           # SciPy 1.12 returns extended precision
                X[:, g] = X[:, g] @ np.linalg.inv(root)
    return DampedPoles(s, X, eta, T.n_factor - before)


@cite("ruhe_1973", note="successive linear problems for a matrix function; the use with a growing small space is ours")
def damped_poles(T: DynamicStiffness, lam: np.ndarray, Phi: np.ndarray, tol: float = 1e-14, rounds: int = 6
                 ) -> DampedPoles:
    """The pole of every undamped mode ``Phi`` (n, k) with λ > 0, in the order of ``lam`` (module notes). ``Phi`` must
    hold all modes up to the last one, rigid motions included."""
    if not T.symmetric:
        raise ValueError("poles from undamped modes need symmetric matrices; for gyroscopic terms use "
                         "quadratic_modes_near")
    lam = np.asarray(lam, float)
    if (np.diff(lam) < -1e-9 * np.abs(lam).max()).any():
        raise ValueError("the eigenvalues must be sorted")
    V = _span(np.asarray(Phi, float))
    use = np.flatnonzero(lam > 1e-9 * np.abs(lam).max())
    starts: list[tuple[complex, int | None]] = [(1j * float(np.sqrt(lam[i])), int(i)) for i in use]
    return _refine(T, V, starts, tol, rounds)


def bordered(T: DynamicStiffness, b: np.ndarray, c: np.ndarray) -> DynamicStiffness:
    """[[T(s), b], [cᵀ, 0]], singular where cᵀT(s)⁻¹b = 0."""
    n = T.n

    def pad(A: Any) -> sp.csr_matrix:
        return sp.csr_matrix(sp.block_diag([A, sp.csr_matrix((1, 1))]))
    size = float(abs(T.parts[0][0]).max())
    u, v = (np.asarray(x, float).reshape(n, 1) for x in (b, c))
    edge = sp.bmat([[None, sp.csr_matrix(u * (size / np.linalg.norm(u)))],
                    [sp.csr_matrix(v.T * (size / np.linalg.norm(v))), None]])
    return DynamicStiffness(pad(T.M), [*((pad(K), g) for K, g in T.parts), (edge, None)],
                            None if T.C is None else pad(T.C), np.append(T._order, n))


def zeros_near(T: DynamicStiffness, b: np.ndarray, c: np.ndarray, V: np.ndarray, lo: float, hi: float,
               tol: float = 1e-14, rounds: int = 8) -> np.ndarray:
    """Zeros of cᵀT(s)⁻¹b with ``lo`` ≤ Im s ≤ ``hi`` and |Re s| < Im s, by growing Im s, from the space ``V`` (n, r):
    the modes up to well above ``hi`` and the static answers to b and c. They lie on the left of the axis, or on both
    sides when force and place are not the same."""
    Z = bordered(T, b, c)

    def widen(old: np.ndarray, new: np.ndarray) -> np.ndarray:                       # the last unknown stands alone
        return np.asarray(sla.block_diag(_widened(old[:-1, :-1], new[:-1]), np.eye(1)))
    W = np.asarray(sla.block_diag(_span(np.asarray(V, float)), np.eye(1)))
    r, _ = _Small(Z, W).roots(0.5j * (lo + hi))
    near = r[(r.imag > 0.8 * lo) & (r.imag < 1.2 * hi) & (np.abs(r.real) < r.imag)]
    if not near.size:
        return np.zeros(0, complex)
    found = _refine(Z, W, [(complex(x), None) for x in near], tol, rounds, widen).s
    found = found[(found.imag >= lo) & (found.imag <= hi) & (np.abs(found.real) < found.imag)]
    return np.asarray(found[np.argsort(found.imag, kind="stable")])
