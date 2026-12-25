"""Which mode is it? Comparing modes, telling a crossing from a veering, and following a mode along a parameter.

The number of a mode is its place in a sorted list and changes when two frequencies cross. What a mode *is* shows in its
vector.

**Comparisons.** :func:`~toporlogy.solvers.eigen.mac` compares two vectors, real or complex, and with K in place of M
the strain energy they share. :func:`subspace_mac` is the share of one span that lies in another; it does not change
when a basis is turned, as single MACs of a repeated eigenvalue do. :func:`coordinate_mac` goes over the modes
instead, one number for each degree of freedom: it is low *where* two sets of modes disagree.

**Two modes that come close** (:func:`interaction`; du Bois, Adhikari & Lieven). With κ_ik = φ_kᵀ(K′ − λ_iM′)φ_i the
vector φ_i turns towards φ_k at the rate κ_ik/(λ_i − λ_k):

* MDF_ik, the share of φ_k in all the turning of φ_i;
* CSQ = κ²/(κ² + (Δσ/2)²) with Δσ = κ_ii − κ_kk, the difference of the slopes: 0 for lines that cross, 1 at the point
  where two curves turn away from each other;
* VI = MDF_ik · CSQ · MDF_ki, near 1 only where two modes exchange their shapes with each other and with nobody else.

Modes that a symmetry keeps apart have κ_ik = 0 and cross; without the symmetry they veer, however close they come.

**Following** (:func:`follow_modes`). Between two values of the parameter the modes are paired by the largest total MAC,
groups of equal eigenvalues as spans. Where the pairing is not clear the step is halved. A pair that stays unclear
down to the smallest step is reported and not guessed.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from toporlogy.references import cite
from toporlogy.solvers.eigen import mac

__all__ = ["Followed", "Interaction", "coordinate_mac", "follow_modes", "interaction", "subspace_mac"]


def _orthonormal(A: np.ndarray, M: Any) -> tuple[np.ndarray, np.ndarray]:
    """(Q, MQ) with QᴴMQ = 1."""
    A = np.asarray(A)
    A = A[:, None] if A.ndim == 1 else A
    MA = A if M is None else np.asarray(M @ A)
    G = A.conj().T @ MA
    w, V = np.linalg.eigh(0.5 * (G + G.conj().T))
    if w[0] <= 1e-14 * w[-1]:
        raise ValueError("the vectors are linearly dependent")
    T = V / np.sqrt(w)
    return A @ T, MA @ T


def subspace_mac(A: np.ndarray, B: np.ndarray, M: Any = None) -> float:
    """Share of span(A) that lies in span(B), the mean of the squared cosines of the principal angles: 1 when A is
    contained in B, for any bases. The spans may have different dimensions."""
    Qa, _ = _orthonormal(A, M)
    _, MQb = _orthonormal(B, M)
    return float((np.abs(Qa.conj().T @ MQb) ** 2).sum() / Qa.shape[1])


def coordinate_mac(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """(n,) agreement of the paired modes ``A`` and ``B`` (n, k) at each degree of freedom, (Σ_r |a_ir b_ir|)² / (Σ a²
    Σ b²), nan where one set does not move. The columns must be paired, scaled alike and of one sign."""
    A, B = np.asarray(A), np.asarray(B)
    if A.shape != B.shape:
        raise ValueError(f"paired modes are needed, got {A.shape} and {B.shape}")
    a, b = (np.abs(A) ** 2).sum(axis=1), (np.abs(B) ** 2).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(np.abs((A.conj() * B).sum(axis=1)) ** 2 / (a * b))


@dataclass(frozen=True)
class Interaction:
    """``rates`` λ′ (k,), ``kappa`` (k, k) κ_ik in row i, ``dependence`` MDF, ``quotient`` CSQ and ``veering`` VI
    (module notes), all (k, k) with a zero diagonal."""

    rates: np.ndarray
    kappa: np.ndarray
    dependence: np.ndarray
    quotient: np.ndarray
    veering: np.ndarray


@cite("du_bois_2011", note="definitions of MDF, CSQ and VI; read in the authors' conference paper of 2009")
def interaction(lam: np.ndarray, Phi: np.ndarray, dK: Any, dM: Any) -> Interaction:
    """How the modes ``lam`` (k,), ``Phi`` (n, k), M-orthonormal, turn into each other when the matrices change by dK
    and dM. The dependence is a share of the turning among the given modes: give all that take part."""
    lam = np.asarray(lam, float)
    k = lam.size
    KP, MP = np.asarray(dK @ Phi), np.asarray(dM @ Phi)
    kappa = (Phi.T @ KP - (Phi.T @ MP) * lam[None, :]).T                                    # row i: φ_kᵀ(K′ − λ_iM′)φ_i
    rates = np.diag(kappa).copy()
    gap = lam[:, None] - lam[None, :]
    off = ~np.eye(k, dtype=bool)
    with np.errstate(divide="ignore", invalid="ignore"):
        turn = np.where(off, (kappa / np.where(gap == 0.0, np.nan, gap)) ** 2, 0.0)
        mdf = turn / turn.sum(axis=1, keepdims=True)
        slope = 0.5 * (rates[:, None] - rates[None, :])
        csq = np.where(off, kappa ** 2 / (kappa ** 2 + slope ** 2), 0.0)
    mdf, csq = np.where(turn == 0.0, 0.0, mdf), np.where(kappa == 0.0, 0.0, csq)
    return Interaction(rates, kappa, mdf, csq, mdf * csq * mdf.T)


@dataclass
class Followed:
    """``p`` (s,) values of the parameter, the given ones and those that were added; ``lam`` (s, k) with one column for
    each mode of the first value; ``order`` (s, k) their places in the sorted list; ``mac`` (s − 1, k) agreement with
    the value before; ``unclear`` (p, mode): not settled at the smallest step."""

    p: np.ndarray
    lam: np.ndarray
    order: np.ndarray
    mac: np.ndarray
    unclear: list[tuple[float, int]] = field(default_factory=list)

    @property
    def crossings(self) -> list[tuple[float, int, int]]:
        """(p between two values, mode, mode) where two modes change their places. Two that cross twice within one step
        are back in their places and are not seen: give enough values."""
        out = []
        for s in range(1, len(self.p)):
            a, b = self.order[s - 1], self.order[s]
            i, j = np.nonzero(np.triu((a[:, None] < a[None, :]) != (b[:, None] < b[None, :]), 1))
            out += [(0.5 * float(self.p[s - 1] + self.p[s]), int(x), int(y)) for x, y in zip(i, j, strict=True)]
        return out


def follow_modes(modes: Callable[[float], tuple[np.ndarray, np.ndarray, Any]], values: Sequence[float], k: int,
                 clear: float = 0.9, smallest: float = 1e-4, group_rtol: float = 1e-8) -> Followed:
    """Follow the first ``k`` modes of ``modes(p)`` → (λ, Φ, M), more than k and sorted, along ``values``. A step is
    halved until every followed mode finds its successor with a MAC of at least ``clear``, down to ``smallest`` times
    the range (module notes)."""
    p = [float(v) for v in values]
    if len(p) < 2 or not np.all(np.diff(p) > 0):
        raise ValueError("at least two ascending values are required")
    least = smallest * (p[-1] - p[0])
    here = modes(p[0])
    if len(here[0]) <= k:
        raise ValueError("modes(p) must return more modes than are followed: one can leave the list")
    at = np.arange(k)
    ps, lams, orders, macs = [p[0]], [np.asarray(here[0])[at]], [at.copy()], []
    unclear: list[tuple[float, int]] = []
    todo = p[1:][::-1]
    ahead: dict[float, tuple[np.ndarray, np.ndarray, Any]] = {}
    while todo:
        q = todo[-1]
        there = ahead.pop(q) if q in ahead else modes(q)
        M = 0.5 * (here[2] + there[2])
        A = mac(here[1], there[1], M)
        lam = np.asarray(there[0])
        same = np.concatenate([[0], np.cumsum(np.diff(lam) > group_rtol * np.maximum(np.abs(lam[1:]), 1e-300))])
        shares = np.stack([A[:, same == g].sum(axis=1) for g in range(same[-1] + 1)], axis=1)[:, same]    # by groups
        rows, cols = linear_sum_assignment(-(shares + 1e-6 * A)[at])
        new = cols[np.argsort(rows)]
        got = shares[at, new]
        if got.min() < clear and q - ps[-1] > 2.0 * least:
            ahead[q] = there
            todo.append(0.5 * (ps[-1] + q))
            continue
        unclear += [(q, int(i)) for i in np.flatnonzero(got < clear)]
        todo.pop()
        at, here = new, there
        ps.append(q)
        lams.append(lam[at])
        orders.append(at.copy())
        macs.append(got)
    return Followed(np.array(ps), np.array(lams), np.array(orders), np.array(macs), unclear)
