"""A rational function through samples of a response, and its poles: for measured data, where no matrices exist.

r(z) = Σ_j w_j f_j/(z − z_j) / Σ_j w_j/(z − z_j) takes the values f_j at the support points z_j whatever the weights
are. The next support point is the sample with the largest error, and the weights make the linearised error at all other
samples smallest (the last right singular vector of the Loewner matrix); this is the AAA algorithm of Nakatsukasa, Sète
and Trefethen. Several functions of one structure share their poles: they get common support points and weights
(columns of ``F``), each scaled by its largest value.

The poles are the eigenvalues of an arrowhead pencil. With samples f(ω) at z = iω those of a vibration have small
negative real parts; the damping ratio is −Re/|·|. Samples with noise are fitted to the noise when the tolerance is
below it, and spurious pairs of a pole and a zero appear; give a tolerance above the noise. Nothing is known about the
function between the samples: a resonance that no sample has touched is not in the result.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla

from toporlogy.references import cite

__all__ = ["RationalFit", "rational_fit"]


@dataclass(frozen=True)
class RationalFit:
    """``support`` points z_j, ``values`` (j, functions), ``weights``; ``error``: largest error at the samples over the
    largest value of each function, or over each value for a relative fit."""

    support: np.ndarray
    values: np.ndarray
    weights: np.ndarray
    error: float

    def __call__(self, z: Any) -> np.ndarray:
        """(points, functions)."""
        x = np.atleast_1d(np.asarray(z, complex))
        d = x[:, None] - self.support[None, :]
        hit = d == 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            c = np.where(hit.any(axis=1)[:, None], hit, self.weights / np.where(hit, 1.0, d))
        return np.asarray((c @ self.values) / c.sum(axis=1)[:, None])

    @property
    def poles(self) -> np.ndarray:
        """Finite poles by growing |Im|."""
        m = self.support.size
        A = np.zeros((m + 1, m + 1), complex)
        A[0, 1:], A[1:, 0] = self.weights, 1.0
        A[range(1, m + 1), range(1, m + 1)] = self.support
        w = sla.eigvals(A, np.diag(np.append(0.0, np.ones(m))))
        w = w[np.isfinite(w) & (np.abs(w) < 1e8 * np.abs(self.support).max())]
        return np.asarray(w[np.argsort(np.abs(w.imag), kind="stable")])

    def residues(self, poles: np.ndarray) -> np.ndarray:
        """(poles, functions): N(p)/D′(p)."""
        d = np.asarray(poles, complex)[:, None] - self.support[None, :]
        return np.asarray(((self.weights / d) @ self.values) / (-(self.weights / d ** 2).sum(axis=1))[:, None])


@cite("nakatsukasa_2018")
def rational_fit(z: Any, F: Any, rtol: float = 1e-10, most: int = 100, relative: bool = False) -> RationalFit:
    """The fit of the samples ``F`` (points,) or (points, functions) at ``z`` to ``rtol`` of the largest value of each
    function, or of every single value with ``relative``, with at most ``most`` support points."""
    x = np.asarray(z, complex).reshape(-1)
    f = np.asarray(F, complex)
    f = f[:, None] if f.ndim == 1 else f
    if f.shape[0] != x.size or x.size < 2 or not (np.isfinite(x).all() and np.isfinite(f).all()):
        raise ValueError("one finite value for each of at least two points")
    if np.unique(x).size != x.size:
        raise ValueError("the points must be different")
    size = np.maximum(np.abs(f).max(axis=0), 1e-300)
    g = f / size
    weigh = 1.0 / np.maximum(np.abs(g), 1e-12) if relative else np.ones(g.shape)
    used = np.zeros(x.size, bool)
    r = np.broadcast_to(g.mean(axis=0), g.shape)
    support: list[int] = []
    best: RationalFit | None = None
    for _ in range(min(most, x.size // 2)):
        j = int(np.argmax((np.abs(g - r) * weigh).max(axis=1) * ~used))
        support.append(j)
        used[j] = True
        s, rest = np.array(support), ~used
        C = 1.0 / (x[rest][:, None] - x[s][None, :])
        A = np.vstack([(g[rest, k][:, None] - g[s, k][None, :]) * C * weigh[rest, k][:, None]
                       for k in range(g.shape[1])])                                                # Loewner matrix
        w = np.linalg.svd(A, full_matrices=False)[2][-1].conj() if A.shape[0] >= len(s) else sla.null_space(A)[:, 0]
        r = g.copy()
        r[rest] = (C @ (w[:, None] * g[s])) / (C @ w)[:, None]
        err = float((np.abs(g - r) * weigh).max())
        fit = RationalFit(x[s], f[s], w, err)
        best = fit if best is None or err < best.error else best
        if err <= rtol:
            return fit
    assert best is not None
    return best
