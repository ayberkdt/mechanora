"""Linear vibration in time of grids, general meshes and laminated shells.

    M ü + C u̇ + Σ_m K_m ∫₀ᵗ g_m(t − s) u̇(s) ds = B p(t)

g_m: relaxation of the material m (:class:`~toporlogy.core.damping.Relaxation`), a viscous part
(:class:`~toporlogy.core.damping.KelvinVoigt`), or 1. The same numbers give the frequency response
(:mod:`toporlogy.fem.frequency_response`); after the start has died out both answers are one. A loss factor that does
not depend on the frequency has no meaning in time and is refused.

* :meth:`TransientResponse.run`: step by step with a scheme of the generalised-α family, relaxing branches included.
  The accelerations of these schemes belong to a time (α_f − α_m)Δt before the end of the step and are moved to it.
  With ``tol`` the step follows the solution: the difference between the scheme and the Taylor series,
  |β − 1/6| Δt² |a₁ − a₀| (Zienkiewicz and Xie), is held below ``tol`` times the largest displacement so far. Steps are
  the first one times powers of two, so that a factorisation serves again.
* :meth:`TransientResponse.modal`: every mode exactly, for a load that is a straight line between its samples. The modes
  that are left out answer without delay; what that misses is bounded:

      |cᵀe(t)| ≤ √(Σ_{i>k} c_i²/λ_i) √(Σ_{i>k} b_i²/λ_i) · (|p(0)| + total variation of p).

  For a unit step an oscillator with any viscous damping stays within its static answer of that answer, and every load
  is a sum of steps. A sudden load needs many modes, a slow one few; the bound says which it is.
* :meth:`TransientResponse.explicit`: central differences with a diagonal mass for waves and impacts, with a step that
  is safe by a bound of the largest frequency.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.core.damping import KelvinVoigt, Relaxation, Together
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal_analysis import StructuralModel
from toporlogy.references import cite
from toporlogy.solvers.eigen_count import SpectrumCounter
from toporlogy.solvers.supernodal import PivotError, SupernodalCholesky
from toporlogy.solvers.time_schemes import Branches, Scheme, TimeStepper, largest_eigenvalue

__all__ = ["History", "TransientResponse"]


@dataclass(frozen=True)
class History:
    """Displacement ``u``, velocity ``v`` and acceleration ``a`` (places, times) at the times ``t``; ``bound`` (places,)
    of the error of ``u`` where one is known. ``energy``: kinetic, stored, given by the forces (``work``), lost in the
    materials and in the scheme together (``lost`` = work − kinetic − stored + start). ``steps``: number of steps,
    ``rejected`` ones, ``factorisations``."""

    t: np.ndarray
    u: np.ndarray
    v: np.ndarray
    a: np.ndarray
    bound: np.ndarray | None = None
    energy: dict[str, np.ndarray] = field(default_factory=dict)
    steps: int = 0
    rejected: int = 0
    factorisations: int = 0

    def largest(self) -> np.ndarray:
        """Largest |u| of each place."""
        return np.asarray(np.abs(self.u).max(axis=1))


def _split(g: Any) -> tuple[float, tuple[float, np.ndarray, np.ndarray]]:
    """(viscous time τ, (g∞, g_i, τ_i)) of a modulus function that has a meaning in time."""
    none = (1.0, np.zeros(0), np.zeros(0))
    if g is None:
        return 0.0, none
    if isinstance(g, KelvinVoigt):
        return g.tau, none
    if isinstance(g, Relaxation):
        a, b, t = g.terms
        return 0.0, (a, b[b > 0.0], t[b > 0.0])
    if isinstance(g, Together):
        parts = [_split(m) for m in g.models]
        return sum(p[0] for p in parts), (1.0 + sum(p[1][0] - 1.0 for p in parts),
                                          np.concatenate([p[1][1] for p in parts]),
                                          np.concatenate([p[1][2] for p in parts]))
    raise ValueError(f"{type(g).__name__} has no finite memory: in time use KelvinVoigt or Relaxation "
                     "(core.damping.relaxation_fit makes a series of any modulus)")


class TransientResponse:
    """Vibration in time of ``structure`` (module notes). ``damping``, ``parts``, ``alpha``, ``viscous`` as
    :class:`~toporlogy.fem.frequency_response.FrequencyResponse`; ``scheme``: default ρ = 0.8."""

    def __init__(self, structure: StructuralModel, damping: Any = None, parts: Sequence[tuple[Any, Any]] | None = None,
                 alpha: float = 0.0, viscous: Any = None, scheme: Scheme | None = None) -> None:
        self.frequency = FrequencyResponse(structure, damping, parts, alpha, viscous)
        self.structure, self.alpha = structure, float(alpha)
        self.scheme = Scheme.generalized_alpha(0.8) if scheme is None else scheme
        self.memory = [_split(g) for _, g in self.frequency.parts]
        C = self.frequency.operator.C
        for (K, _), (tau, _) in zip(self.frequency.parts, self.memory, strict=True):
            if tau:
                C = sp.csr_matrix(tau * sp.csr_matrix(K) if C is None else C + tau * sp.csr_matrix(K))
        self.C = C
        s = structure
        if s.order is None or s.blocks is None:
            c = SpectrumCounter(s.K, s.M)
            self.order, self.blocks = c.order, c.blocks
        else:
            self.order, self.blocks = s.order, s.blocks

    # ------------------------------------------------------------------------------------------------ step by step
    @cite("zienkiewicz_xie_1991", note="error of a step from the change of the acceleration; from memory")
    def run(self, forces: Any, history: Callable[[float], Any], dt: float, end: float, places: Any,
            u0: np.ndarray | None = None, v0: np.ndarray | None = None, tol: float | None = None,
            most: int = 1_000_000) -> History:
        """From t = 0 to ``end``: ``forces`` as columns or degrees of freedom, times ``history(t)`` (one number, or one
        for each column). ``u0``, ``v0``: start on all degrees of freedom; a relaxing material has been held in ``u0``
        for long. ``dt``: the step, or with ``tol`` the first step."""
        s, st = self.structure, self.scheme
        if not (dt > 0.0 and end > 0.0):
            raise ValueError("dt > 0 and end > 0 are required")
        B, Q = self.frequency.pattern(forces), self.frequency.pattern(places)

        def f(t: float) -> np.ndarray:
            return np.asarray(B @ np.broadcast_to(np.asarray(history(t), float).reshape(-1), (B.shape[1],)))
        br = Branches([(K, m) for (K, _), (_, m) in zip(self.frequency.parts, self.memory, strict=True)])
        ts = TimeStepper(st, s.M, self.C, br, self.order, self.blocks)
        u, v = (np.zeros(s.free.size) if x is None else np.asarray(x, float).reshape(-1)[s.free].copy()
                for x in (u0, v0))
        a = ts.begin(u, v, f(0.0), dt)
        t, n, rejected = 0.0, 0, 0
        out: list[tuple[np.ndarray, ...]] = [(Q.T @ u, Q.T @ v, Q.T @ a)]
        times, work, old = [0.0], 0.0, f(0.0)
        kin, sto, wrk = [0.5 * float(v @ (s.M @ v))], [br.energy(u)], [0.0]
        top = float(np.sqrt(np.abs(u @ (s.M @ u))))
        if tol is not None:                                              # the static answer to the largest load
            most_of = np.abs([np.broadcast_to(np.asarray(history(x), float).reshape(-1), (B.shape[1],))
                              for x in np.linspace(0.0, end, 1001)]).max(axis=0)
            top = max(top, self._static_size(B * most_of))
        h, c = float(dt), abs(st.beta - 1.0 / 6.0) + 1e-3
        count = round(end / dt) if tol is None else 0
        while (n < count) if tol is None else (t < end * (1.0 - 1e-12)):
            if n + rejected >= most:
                raise RuntimeError(f"{most} steps and only at t = {t:.6g}")
            h1 = h if tol is None or t + h <= end * (1.0 + 1e-12) else end - t
            t1 = (n + 1) * dt if tol is None else t + h1
            u1, v1, a1 = ts.step(u, v, a, f(t1 - st.alpha_f * h1), h1)
            if tol is not None:
                d = a1 - a
                e = c * h1 * h1 * math.sqrt(max(float(d @ (s.M @ d)), 0.0))
                size = max(top, math.sqrt(max(float(u1 @ (s.M @ u1)), 0.0)), 1e-300)
                if e > tol * size and h1 > 1e-9 * end:
                    rejected, h = rejected + 1, 0.5 * h
                    continue
                if e < 0.1 * tol * size:
                    h = 2.0 * h
                top = size
            now = f(t1)
            work += 0.5 * float((old + now) @ (u1 - u))
            ts.accept(u, u1, h1)
            u, v, a, t, old, n = u1, v1, a1, t1, now, n + 1
            times.append(t)
            out.append((Q.T @ u, Q.T @ v, Q.T @ a))
            kin.append(0.5 * float(v @ (s.M @ v)))
            sto.append(br.energy(u))
            wrk.append(work)
        U, V, A = (np.stack([o[i] for o in out], axis=1) for i in range(3))
        A = _on_time(np.array(times), A, st.alpha_f - st.alpha_m)
        E = {"kinetic": np.array(kin), "stored": np.array(sto), "work": np.array(wrk)}
        E["lost"] = E["work"] - (E["kinetic"] + E["stored"] - E["kinetic"][0] - E["stored"][0])
        self.last = (u, v, a)
        return History(np.array(times), U, V, A, None, E, n, rejected, ts.n_factor)

    def _static_size(self, B: np.ndarray) -> float:
        """√(uᵀMu) of the static answer to all loads, or 0 for a structure that is not held."""
        s = self.structure
        f = SupernodalCholesky(self.order, self.blocks)
        K = sp.csr_matrix(s.K)
        K.sort_indices()
        try:
            f.factor(sp.triu(K, format="csr"))
        except PivotError:
            return 0.0
        u = np.abs(np.asarray(f.solve(B)).reshape(B.shape)).sum(axis=1)
        return float(np.sqrt(np.abs(u @ (s.M @ u))))

    def base(self, direction: Any, acceleration: Callable[[float], float], dt: float, end: float, places: Any,
             tol: float | None = None) -> History:
        """The supports move together with ``acceleration(t)`` along ``direction``: displacement and velocity are
        relative to them, the acceleration is absolute."""
        load, rigid = self.frequency.moving_base(direction, places)
        h = self.run(load, acceleration, dt, end, places, tol=tol)
        lead = np.array([float(acceleration(float(t))) for t in h.t])
        return History(h.t, h.u, h.v, h.a + rigid * lead, None, h.energy, h.steps, h.rejected, h.factorisations)

    # ------------------------------------------------------------------------------------------------- from modes
    def modal(self, forces: Any, samples: np.ndarray, dt: float, places: Any, k: int = 20, ratios: Any = None
              ) -> History:
        """Exact answers of the ``k`` lowest modes to loads that are straight lines between their ``samples`` (columns,
        times) with the spacing ``dt``, from rest; the other modes without delay, with the bound (module notes; for a
        relaxing material they creep without delay, and there is no bound). ``ratios``: damping ratios of the modes
        instead of the damping of the structure."""
        B, Q = self.frequency.pattern(forces), self.frequency.pattern(places)
        p = np.atleast_2d(np.asarray(samples, float))
        if p.shape[0] != B.shape[1] or p.shape[1] < 2 or not dt > 0.0:
            raise ValueError(f"samples ({B.shape[1]}, at least 2) and dt > 0 are required")
        e = self.frequency.expansion(forces, places, k, 1)
        if e.shift:
            raise ValueError("the modal answer needs a structure that is held")
        m = self.frequency.modes(k)
        tau, (g0, g, t) = _split(self.frequency.modulus)
        lam, root = m.lam, np.sqrt(np.maximum(m.lam, 0.0))
        visc = self.alpha + tau * lam
        if ratios is not None:
            visc = 2.0 * np.broadcast_to(np.asarray(ratios, float), lam.shape) * root
        if ratios is not None:
            g0, g, t = 1.0, np.zeros(0), np.zeros(0)
        n, nb = lam.size, g.size
        A = np.zeros((n, nb + 2, nb + 2))
        A[:, 0, 1], A[:, 1, 1] = 1.0, -visc
        A[:, 1, 0] = -lam * (g0 + g.sum())
        A[:, 1, 2:] = lam[:, None] * g
        A[:, 2:, 0], A[:, range(2, nb + 2), range(2, nb + 2)] = 1.0 / t, -1.0 / t
        F, G0, G1 = _hold(A, 1, dt)
        load = (m.Phi.T @ B) @ p                                                               # (modes, times)
        x = np.zeros((n, nb + 2))
        X = np.zeros((n, nb + 2, p.shape[1]))
        for j in range(1, p.shape[1]):
            x = np.einsum("kij,kj->ki", F, x) + G0 * load[:, j - 1:j] + G1 * load[:, j:j + 1]
            X[:, :, j] = x
        acc = load + np.einsum("kj,kjt->kt", A[:, 1, :], X)
        S = Q.T @ m.Phi
        rest, creep = e.terms[0], p
        if nb:                                                              # (g∞ + Σg)y − Σg z = p, ż = (y − z)/τ
            G = float(g0 + g.sum())
            Fz, H0, H1 = _hold((np.outer(1.0 / t, g / G) - np.diag(1.0 / t))[None], None, dt, (1.0 / (t * G))[None])
            z = np.zeros((p.shape[0], nb))
            creep = np.zeros_like(p)
            creep[:, 0] = p[:, 0] / G
            for j in range(1, p.shape[1]):
                z = z @ Fz[0].T + np.outer(p[:, j - 1], H0[0]) + np.outer(p[:, j], H1[0])
                creep[:, j] = (p[:, j] + z @ g) / G
        bound = None if nb else e.static @ (np.abs(p[:, 0]) + np.abs(np.diff(p, axis=1)).sum(axis=1))
        return History(dt * np.arange(p.shape[1]), S @ X[:, 0] + rest @ creep, S @ X[:, 1], S @ acc, bound,
                       steps=p.shape[1] - 1)

    # ---------------------------------------------------------------------------------------------------- explicit
    def explicit(self, mass: Any, forces: Any, history: Callable[[float], Any], end: float, places: Any,
                 dt: float | None = None, elements: tuple[np.ndarray, np.ndarray] | None = None,
                 v0: np.ndarray | None = None) -> History:
        """Central differences with the diagonal ``mass`` (matrix or vector on the free unknowns;
        :func:`~toporlogy.fem.modal_analysis.lumped_mass`), for elastic materials and mass-proportional damping.
        ``dt`` None: 0.98 of the step that is safe; a longer one than the largest frequency found allows is refused."""
        if any(t or m[1].size for t, m in self.memory) or self.frequency.viscous is not None:
            raise ValueError("the explicit scheme is written for elastic materials and mass-proportional damping")
        s = self.structure
        d = np.asarray(mass.diagonal() if hasattr(mass, "diagonal") and np.ndim(mass) != 1 else mass, float)
        K = sp.csr_matrix(sum((float(m[0]) * sp.csr_matrix(K) for (K, _), (_, m) in zip(
            self.frequency.parts, self.memory, strict=True)), sp.csr_matrix(s.K.shape)))
        reached, bound = largest_eigenvalue(K, d, elements)
        safe = 2.0 / math.sqrt(bound)
        h = 0.98 * safe if dt is None else float(dt)
        if not 0.0 < h < 2.0 / math.sqrt(reached):
            raise ValueError(f"dt = {h:.6g} is not stable: the largest frequency allows {2.0 / math.sqrt(reached):.6g} "
                             f"at most, {safe:.6g} is safe")
        n = math.ceil(end / h * (1.0 - 1e-12))
        h = end / n if dt is None else h
        B, Q = self.frequency.pattern(forces), self.frequency.pattern(places)

        def acc(t: float, u: np.ndarray) -> np.ndarray:
            p = np.broadcast_to(np.asarray(history(t), float).reshape(-1), (B.shape[1],))
            return np.asarray((B @ p - K @ u) / d)
        u = np.zeros(s.free.size)
        v = np.zeros(s.free.size) if v0 is None else np.asarray(v0, float).reshape(-1)[s.free].copy()
        a = acc(0.0, u) - self.alpha * v
        half, mid = v + 0.5 * h * a, v
        out = [(Q.T @ u, Q.T @ v, Q.T @ a)]
        lose = 0.5 * h * self.alpha
        for j in range(1, n + 1):
            u = u + h * half
            b = acc(j * h, u)
            new = ((1.0 - lose) * half + h * b) / (1.0 + lose)
            mid = 0.5 * (half + new)
            a = (new - half) / h
            out.append((Q.T @ u, Q.T @ mid, Q.T @ a))
            half = new
        U, V, A = (np.stack([o[i] for o in out], axis=1) for i in range(3))
        self.last = (u, mid, a)
        return History(h * np.arange(n + 1), U, V, A, steps=n)


def _on_time(t: np.ndarray, A: np.ndarray, late: float) -> np.ndarray:
    """The accelerations at the times ``t``. The equation of motion between the ends of a step makes a_n that of the
    time t_n − (α_f − α_m)Δt; taken as it is, it is of first order only. Straight lines between these times."""
    if late == 0.0 or t.size < 3:
        return A
    s = t.copy()
    s[1:] -= late * np.diff(t)
    j = np.clip(np.searchsorted(s, t, side="right") - 1, 0, t.size - 2)
    x = (t - s[j]) / (s[j + 1] - s[j])
    return np.asarray((1.0 - x) * A[:, j] + x * A[:, j + 1])


def _hold(A: np.ndarray, row: int | None, dt: float, b: np.ndarray | None = None
          ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """x₁ = Fx₀ + G₀p₀ + G₁p₁ for ẋ = Ax + bp with p a straight line over the step; ``row``: b is the unit vector of
    this row. For a stack of A (k, m, m)."""
    k, m = A.shape[:2]
    e = np.zeros((k, m)) if b is None else np.asarray(b, float)
    if row is not None:
        e[:, row] = 1.0
    big = np.zeros((k, m + 2, m + 2))                                      # states x, p, dt·ṗ
    big[:, :m, :m], big[:, :m, m], big[:, m, m + 1] = A * dt, e * dt, 1.0
    E = np.stack([sla.expm(q) for q in big])
    g0, g1 = E[:, :m, m], E[:, :m, m + 1]
    return E[:, :m, :m], g0 - g1, g1
