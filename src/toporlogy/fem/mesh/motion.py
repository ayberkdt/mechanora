"""Parts in motion that fall, bounce, hit each other and swing, step by step in time.

>>> m.floor("sole", name="ground")                                              # or m.contact(...): what may be hit
>>> r = Motion(m, restitution=0.0).run(until=2e-3, step=1e-6, velocity=[0.0, -3000.0])
>>> r.t, r.press["ground"], r.kinetic, r.strain, r.lost

**Equation.** M u̇ = momentum, small displacements, an elastic material ::

    M dv + (C v + K u) dt = f(t) dt + Nᵀ dP,      g = g⁰ + N u ≥ 0,   dP ≥ 0,   dP = 0 where g > 0,

g the gaps of :mod:`toporlogy.fem.mesh.touching` and dP the impulses that the faces give each other. When a gap closes
the velocities jump, and mechanics alone does not say by how much. That is the **impact law**, a choice of the user:
Newton's, ġ⁺ = −e ġ⁻ at every node of a face that meets another one, with the ``restitution`` e between 0 and 1.

**What e means in a mesh.** e belongs to the nodes of the face and not to the part. A bar that hits a wall comes back
with the speed that it had, with e = 0 as well as with e = 1, because it is thrown back by the wave that runs through
it. What e = 0 takes away is the kinetic energy of the nodes that touch, and that goes to zero with the size of the
cells; e = 1 makes these nodes chatter instead. For a body that is drawn as such e = 0 is the right choice; for one that
stands for something rigid (one cell, a point mass) e is what a test has measured.

**Step** (Moreau and Jean, with the mean of both ends). For the time step h, v̄ = (v + v⁺)/2 ::

    M (v⁺ − v) + h [C v̄ + K (u + h v̄/2)] = h f(t + h/2) + Nᵀ P,      u⁺ = u + h v̄,
    0 ≤ N v⁺ + e N v  ⊥  P ≥ 0        for the gaps that are closed at the middle of the step (by the velocity v).

The matrix M + h C/2 + h² K/4 stays the same and is factorised once; the impulses follow from a small dense problem over
the gaps that are closed (a linear complementarity problem, solved exactly).

**Energy.** Multiplied by v̄ the step gives, to the last digit and for every h ::

    ½ v⁺ᵀM v⁺ + ½ u⁺ᵀK u⁺ = ½ vᵀM v + ½ uᵀK u + h f·v̄ − h v̄ᵀC v̄ + P·N v̄ .

Where P > 0 the last term is ½ (1 − e) P·N v, which is negative or zero for a gap that was closing. A gap that was
opening and is closed again within the step would gain energy; there e = 1 is used, and the term is zero. So impacts
take energy or leave it (``lost`` never falls), whatever the step. That is a statement about energy and not about
accuracy.

**Accuracy.** Second order while nothing happens. An impact is found within a step, so its time, and all that follows,
is known to the first order in h, and a face can be as deep in the other one as it moves in one step (``deepest``).
Waves that are shorter than a few cells are wrong in any mesh; an impact makes them, and only the damping of the file
takes them away. :func:`~toporlogy.execution.part_motion.follow` runs the same motion with twice the step and tells the
difference.

Not here: friction during the motion, large turns, yielding, faces that meet somewhere else than at the start.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.optimize import nnls

from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import ElasticModel, ModelError
from toporlogy.references import cite

__all__ = ["Motion", "Moved", "impulses"]

_MOST = 4000                                                                      # gaps that fit into one dense problem


@dataclass
class Moved:
    """A motion: times ``t``, the energies at them (``kinetic``, ``strain``, and since the start ``work`` of the loads,
    ``damped`` and ``lost`` in impacts), ``press``: contact → normal force in each step (its mean over the step),
    ``deepest``: how far a face got into another one, ``watched`` displacements and ``speed`` (places, times), ``at``
    and ``U`` (n_total, instants): numbers and displacements of the instants that were kept. ``open``: largest error of
    the balance of energy, over the largest energy."""

    model: ElasticModel
    t: np.ndarray
    kinetic: np.ndarray
    strain: np.ndarray
    work: np.ndarray
    damped: np.ndarray
    lost: np.ndarray
    press: dict[str, np.ndarray]
    deepest: float
    watched: np.ndarray
    speed: np.ndarray
    at: list[int]
    U: np.ndarray
    v: np.ndarray
    open: float


def impulses(W: np.ndarray, b: np.ndarray, guess: np.ndarray | None = None) -> np.ndarray:
    """P ≥ 0 with W P + b ≥ 0 and P·(W P + b) = 0 for a symmetric positive W: the choice of the gaps that press is
    improved until it repeats itself. If it goes round, or if W is singular because the gaps belong to something rigid
    (the P are then not unique, the velocities W P are), by least squares (Lawson and Hanson), which always ends."""
    n = len(b)
    size = float(np.abs(b).max(initial=0.0))
    if n == 0 or b.min() >= 0.0:
        return np.zeros(n)
    on = b < 0.0 if guess is None else guess | (b < 0.0)
    seen: set[bytes] = set()
    for _ in range(100):
        P = np.zeros(n)
        if on.any():
            try:
                P[on] = sla.cho_solve(sla.cho_factor(W[np.ix_(on, on)], lower=True), -b[on])
            except np.linalg.LinAlgError:
                break
        w = W @ P + b
        if np.abs(w[on]).max(initial=0.0) > 1e-9 * size:                                            # nearly singular
            break
        new = np.where(on, P > 0.0, w < -1e-13 * size)
        if np.array_equal(new, on):
            return P
        if new.tobytes() in seen:
            break
        seen.add(new.tobytes())
        on = new
    s, V = np.linalg.eigh(W)
    V, s = V[:, s > 1e-12 * s[-1]], np.sqrt(s[s > 1e-12 * s[-1]])
    return np.asarray(nnls((V * s).T, -(V.T @ b) / s, maxiter=100 * n)[0])


@cite("moreau_1988", note="impulses and velocities as the unknowns of a step")
@cite("jean_1999", note="the scheme; the balance of energy and the rule for gaps that open are derived in the notes")
class Motion:
    """The motion of ``model`` with its supports, ties and contacts (module notes). ``damping``: (ratio, frequency),
    a stiffness-proportional damping that has this ratio at this frequency and grows in proportion to the frequency; it
    does not slow a part that flies."""

    def __init__(self, model: ElasticModel, restitution: float = 0.0, damping: tuple[float, float] | None = None
                 ) -> None:
        if not 0.0 <= restitution <= 1.0:
            raise ModelError("the restitution lies between 0 and 1")
        if any(p.mu > 0.0 for p in model.contacts):
            raise ModelError("friction does not act in a motion yet; give contacts without friction")
        if any(p.at is not None for p in model.contacts):
            raise ModelError("in a motion the faces keep the partners that they have at the start; leave out the far "
                             "sliding")
        if model.bolts or model.thermal:
            raise ModelError("bolts that are tightened and temperatures have no place in a motion")
        self.model, self.e = model, float(restitution)
        self.names, F = model.loads()
        self.red = red = model.reduce(self.names or ["load"], locked=True)
        if np.abs(np.asarray(red.u0)).max(initial=0.0) > 0.0:
            raise ModelError("a support that is moved by a given way has no place in a motion")
        self.T = sp.csr_matrix(red.T)
        self.K, self.M = red.reduce_matrix(model.stiffness()), red.reduce_matrix(model.mass())
        if not self.M.nnz or float(self.M.diagonal().min()) <= 0.0:
            raise ModelError("a motion needs mass everywhere: a region has no density (rho)")
        ratio, at = (0.0, 1.0) if damping is None else (float(damping[0]), float(damping[1]))
        if ratio < 0.0 or at <= 0.0:
            raise ModelError("damping: a ratio of 0 or more at a positive frequency")
        self.beta = ratio / (math.pi * at)                                                             # C = beta K
        self.F = np.asarray(self.T.T @ F)
        rows, self.gap0, self.of = [], np.zeros(0), {}
        for p in model.contacts:
            n, w = len(p.nodes), p.relative.tocoo()
            R = sp.csr_matrix((n, model.n_total))
            for i in range(model.dim):
                R = R - sp.csr_matrix((w.data * p.normals[w.row, i], (w.row, model.dim * w.col + i)), shape=R.shape)
            self.of[p.name] = slice(len(self.gap0), len(self.gap0) + n)
            self.gap0 = np.concatenate([self.gap0, p.gap])
            rows.append(sp.csr_matrix(R @ self.T))
        self.N = sp.vstack(rows, format="csr") if rows else sp.csr_matrix((0, self.T.shape[1]))
        if self.N.shape[0] > _MOST:
            raise ModelError(f"{self.N.shape[0]} places of contact; more than {_MOST} do not fit into one dense "
                             "problem")
        self.size = float(np.ptp(model.mesh.points[model.mesh.used_nodes()], axis=0).max())

    def velocity_of(self, velocity: Any) -> np.ndarray:
        """(unknowns,) from a vector for the whole part, or a mapping region → vector (nothing: at rest)."""
        m, v = self.model, np.zeros((self.model.mesh.n_nodes, self.model.dim))
        if velocity is None:
            return np.zeros(self.T.shape[1])
        if isinstance(velocity, Mapping):
            for name, w in velocity.items():
                v[np.unique(m.mesh.cells[m.mesh.region(name)])] = np.asarray(w, float)
        else:
            v[:] = np.asarray(velocity, float)
        whole = np.zeros(m.n_total)
        whole[:m.n] = v.ravel()
        z = whole[self.red.masters]
        far = np.flatnonzero(self.red.masters >= m.n)                 # reference points: as their faces move
        if len(far):
            T = self.T[:m.n]
            z[far] = np.linalg.lstsq(T[:, far].toarray(), whole[:m.n] - T @ z, rcond=None)[0]
        return z

    def run(self, until: float, step: float, loads: Mapping[str, Callable[[float], float]] | None = None,
            velocity: Any = None, start: np.ndarray | None = None, watch: np.ndarray | None = None, keep: int = 40,
            say: Callable[[str], None] = lambda s: None) -> Moved:
        """The motion from the displacements ``start`` (n_total,; default none) with a ``velocity``
        (:meth:`velocity_of`) until the time ``until`` in steps of ``step``. ``loads``: load case → its factor over the
        time. ``watch`` (n_total, places): weights of the displacements that are followed."""
        if not (until > 0.0 and 0.0 < step <= until):
            raise ModelError("a motion ends after its start, and a step is not longer than the motion")
        steps = max(1, int(math.ceil(until / step - 1e-9)))
        h, loads = until / steps, dict(loads or {})
        lost_names = [k for k in loads if k not in self.names]
        if lost_names:
            raise ModelError(f"no load case {lost_names[0]!r}")
        A = Factorization(sp.csr_matrix(self.M + (0.5 * h * self.beta + 0.25 * h * h) * self.K), "spd")
        nc = self.N.shape[0]
        W = np.zeros((nc, nc))
        for a in range(0, nc, 128):
            W[:, a:a + 128] = self.N @ np.asarray(A.solve(np.asarray(self.N[a:a + 128].T.todense()))).reshape(
                self.N.shape[1], -1)
        W = 0.5 * (W + W.T)
        z = np.zeros(self.N.shape[1]) if start is None else np.asarray(start, float)[self.red.masters]
        v = velocity if isinstance(velocity, np.ndarray) and velocity.shape == z.shape else self.velocity_of(velocity)
        G = np.asarray(self.T.T @ watch) if watch is not None else np.zeros((len(z), 0))
        Kz = self.K @ z
        t = h * np.arange(steps + 1)
        E = np.zeros((5, steps + 1))
        E[0, 0], E[1, 0] = 0.5 * float(v @ (self.M @ v)), 0.5 * float(z @ Kz)
        force = {k: np.zeros(steps) for k in self.of}
        seen, speed = np.zeros((G.shape[1], steps + 1)), np.zeros((G.shape[1], steps + 1))
        seen[:, 0], speed[:, 0] = G.T @ z, G.T @ v
        kept, at, every, deepest, near = [z.copy()], [0], 1, 0.0, 1e-10 * self.size
        best: dict[str, tuple[float, int, np.ndarray]] = {"strain": (E[1, 0], 0, z.copy()), "force": (0.0, 0, z.copy())}
        on = np.zeros(nc, bool)
        gap = self.gap0 + self.N @ z if nc else np.zeros(0)
        if nc and gap.min() < -1e-6 * self.size:
            raise ModelError(f"faces are {-gap.min():.3g} in each other at the start; start from a load case in which "
                             "they press on each other")
        worst = 0.0
        for k in range(steps):
            f = self.F @ np.array([float(loads[c](t[k] + 0.5 * h)) if c in loads else 0.0 for c in self.names]) \
                if self.names else np.zeros(len(z))
            Kv = self.K @ v
            free = np.asarray(A.solve(self.M @ v - (0.5 * h * self.beta + 0.25 * h * h) * Kv + h * (f - Kz))).ravel()
            P = np.zeros(nc)
            if nc:
                closing = self.N @ v
                touch = np.flatnonzero(gap + 0.5 * h * closing <= near)
                if len(touch):
                    e = np.where(closing[touch] < 0.0, self.e, 1.0)
                    b = self.N[touch] @ free + e * closing[touch]
                    P[touch] = impulses(W[np.ix_(touch, touch)], b, on[touch])
                    if P.any():
                        free = free + np.asarray(A.solve(self.N.T @ P)).ravel()
                on = P > 0.0
            mean = 0.5 * (v + free)
            z, v = z + h * mean, free
            Kz = self.K @ z
            E[0, k + 1], E[1, k + 1] = 0.5 * float(v @ (self.M @ v)), 0.5 * float(z @ Kz)
            E[2, k + 1] = E[2, k] + h * float(f @ mean)
            E[3, k + 1] = E[3, k] + h * self.beta * float(mean @ (self.K @ mean))
            if nc:
                E[4, k + 1] = E[4, k] - float(P @ (self.N @ mean))
                gap = self.gap0 + self.N @ z
                deepest = max(deepest, -float(gap.min()))
                for name, s in self.of.items():
                    force[name][k] = float(P[s].sum()) / h
            seen[:, k + 1], speed[:, k + 1] = G.T @ z, G.T @ v
            worst = max(worst, abs(float(E[0, k + 1] + E[1, k + 1] - E[0, 0] - E[1, 0] - E[2, k + 1] + E[3, k + 1]
                                         + E[4, k + 1])))
            if E[1, k + 1] > best["strain"][0]:
                best["strain"] = (float(E[1, k + 1]), k + 1, z.copy())
            if nc and float(P.sum()) > best["force"][0]:
                best["force"] = (float(P.sum()), k + 1, z.copy())
            if (k + 1) % every == 0 or k + 1 == steps:
                kept.append(z.copy())
                at.append(k + 1)
                if len(kept) > 2 * keep:
                    kept, at, every = kept[::2], at[::2], 2 * every
            if (k + 1) % max(1, steps // 10) == 0:
                say(f"time {t[k + 1]:.4g}: kinetic energy {E[0, k + 1]:.4g}, strain energy {E[1, k + 1]:.4g}")
        for _, i, u in best.values():
            if i not in at:
                at.append(i)
                kept.append(u)
        order = np.argsort(at)
        top = max(float((E[0] + E[1]).max()), float(np.abs(E[2]).max()), 1e-300)
        U = np.asarray(self.T @ np.column_stack([kept[i] for i in order]))
        return Moved(self.model, t, E[0], E[1], E[2], E[3], E[4], force, deepest, seen, speed,
                     [at[i] for i in order], U, np.asarray(self.T @ v), worst / top)

