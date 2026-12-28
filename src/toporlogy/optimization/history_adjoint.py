"""Exact gradients of a history on a general mesh, for small-strain laws with a derivative of their update (WP15-T1).

:class:`SolvedHistory` runs a :class:`~toporlogy.fem.mesh.history.HistoryProblem` along a path of loads and prescribed
displacements and differentiates any scalar J of what came out: displacements of all steps, reactions, state and
stress of any step. It returns dJ with respect to

* ``scale``, the factor of every cell (the coupling to a design density);
* the ``parameters`` of the law (for a fit to a test);
* the ``loads`` and the ``prescribed`` displacements of every step, and the initial state.

The step n solves f_int(u_n, z_(n-1)) = f_n on the free unknowns, with z_n = Z(eps(u_n), z_(n-1)). With the adjoint
state zb_N = dJ/dz_N the reverse pass goes n = N … 1 (S, Z: stress and new state of the law; w: factor times volume):

    K_n^T lam_n = -(dJ/du_n + B^T [S_eps^T sb_n + Z_eps^T zb_n])       on the free unknowns,
    lam_n       = dJ/dR_n        where the displacement is prescribed (R: reaction),
    zb_(n-1)    = dJ/dz_(n-1) + Z_z^T zb_n + S_z^T (sb_n + w B lam_n) ,    sb_n = dJ/dsigma_n ,
    dJ/dscale  += lam_n . f_int(sigma_n)   per cell ,      dJ/dtheta += Z_theta^T zb_n + S_theta^T (sb_n + w B lam_n) .

One factorisation per step, solved with the transposed matrix, whatever the number of responses. It is the derivative
of the discrete equations, step sizes included, and not an approximation of one; its error is that of the equilibrium
iterations (``tol``).

**Memory.** Displacements of all steps are kept. States are kept at every ``every``-th step only; in between they are
found again by running the law along the known displacements, without any equilibrium iteration, and are equal to the
last bit. ``every=None`` keeps all states up to :data:`KEEP` bytes and every √N-th above it. The digest of the state
after every step is kept as well (``marks``), and a state that is found again must have it: :class:`StateMismatch` says
that a law remembers something outside its state.

**Parts** (``docs/foundations/prereg/FD_S07_adjoint_of_parts.md``). A step can hold the body by ``conditions`` (T,
masters, u0) with u = T z + u0, as :meth:`~toporlogy.fem.mesh.history.HistoryProblem.step` does, and give the material
``free_strain``. With the reactions on all unknowns the adjoint is lam = r̄ + T x, (TᵀKT)ᵀ x = −Tᵀ(dJ/du + … + Kᵀ r̄).
:meth:`SolvedHistory.of_part` takes the accepted steps of a :class:`~toporlogy.fem.mesh.part_history.PartHistory`,
rejected ones left out, and :meth:`SolvedHistory.by_case` gives the derivative by the factor of every load case.

**Where the derivative has two sides.** A quadrature point on the yield surface has two one-sided derivatives; the side
the calculation took is used. ``near_switch`` counts the points that were within 1e-6 of the yield stress of the other
side in some step, and ``label`` is then "directional" (:mod:`toporlogy.optimization.events`).

**Where the path jumps** (a peak load passed under load control, a sudden loss of load in a softening body) the
derivative of the computed numbers is not the change of the response, and :class:`DerivativeRefused` is raised. Usually
the forward run stops at such a point by itself, because no equilibrium is found; a long step can step over it.

A jump needs a material that softens. If (sigma(eps) - sigma(eps')) . (eps - eps') > 0 for any two strains of a step at
every point, the internal force grows with the displacement, and there is one equilibrium for each load, which changes
gradually with it. Laws with hardening and associated flow are of this kind. So the work is computed for every step,
between its old and its new strain, at the price of one call of the law. A step in which it is negative at some points
is repeated in parts, short enough that the strain of these points changes by at most a quarter of its change in the
whole step (:meth:`SolvedHistory.trace`, five solutions or more). At a jump no part is short enough, or no equilibrium
is found. A path steeper than 250 times the mean of its step counts as a jump too, and a jump that carries less than a
quarter of the strain of its step is not seen. ``check=False`` leaves all of this out.

Small-strain laws only. A law that offers no derivative is refused before anything is solved.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp
import torch

from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep
from toporlogy.core.digest import digest
from toporlogy.core.update_derivative import (DerivativeUnavailable, StateVector, derivative_method,
                                              derivative_parameters, update_derivative)
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected, same_both_ways
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.part_history import PartHistory
from toporlogy.optimization.events import DerivativeRefused

__all__ = ["KEEP", "HistoryGradient", "HistoryResponses", "HistoryStep", "HistoryView", "SolvedHistory",
           "StateMismatch", "StepTrace", "end_compliance", "external_work", "point_pnorm"]

KEEP = 512 * 1024 ** 2                       # bytes of states kept without checkpoints
_NEAR = 1e-6                                 # of the yield stress
_SHARE = 0.25                                # of the strain of a step that one part of it may carry
_SHORTEST = 2.0 ** -10                       # part of a step


class StateMismatch(RuntimeError):
    """A state that was found again is not the one of the calculation."""


@dataclass(frozen=True)
class HistoryStep:
    """One step of a path: its time step, the nodal forces at its end, the prescribed displacements (dofs, values), or
    ``conditions`` (T, masters, u0) in their place, and the ``free_strain`` of the points."""

    step: TimeStep
    f_ext: np.ndarray | None = None
    prescribed: tuple[Any, Any] | None = None
    conditions: tuple[Any, np.ndarray, np.ndarray] | None = None
    free_strain: np.ndarray | None = None


class HistoryView:
    """What a response may depend on, as tensors that remember what was used. Steps count from 0; -1 is the last."""

    def __init__(self, run: SolvedHistory) -> None:
        self._run = run
        self.u = torch.tensor(np.array(run.u), requires_grad=True)                                 # (N, ndof)
        self.scale = torch.tensor(run.scale, requires_grad=True)                                   # (ne,)
        self.loads = torch.tensor(np.array(run.f), requires_grad=True)                             # (N, ndof)
        self.volume = torch.tensor(run.problem.dV)                                                 # (ne, nq)
        self.times = np.array([s.step.t_next for s in run.path])
        self._reactions: dict[int, torch.Tensor] = {}
        self._stress: dict[int, torch.Tensor] = {}
        self._state: dict[tuple[str, int], torch.Tensor] = {}

    def _step(self, n: int) -> int:
        N = len(self._run.path)
        if not -N <= n < N:
            raise IndexError(f"step {n} of a path with {N} steps")
        return n % N

    def reactions(self, n: int = -1) -> torch.Tensor:
        """Forces of the supports at the prescribed displacements of step n, in their order; with ``conditions`` what
        they and all other equations put on every unknown."""
        n = self._step(n)
        if n not in self._reactions:
            self._reactions[n] = torch.tensor(self._run.reactions[n], requires_grad=True)
        return self._reactions[n]

    def stress(self, n: int = -1) -> torch.Tensor:
        """Stress of the law at the end of step n (ne, nq, k), without the factor of the cell."""
        n = self._step(n)
        if n not in self._stress:
            s = self._run._ours(self._run._respond(n).stress)
            self._stress[n] = torch.tensor(s.reshape(self._run._shape), requires_grad=True)
        return self._stress[n]

    def state(self, name: str, n: int = -1) -> torch.Tensor:
        """State field at the end of step n (ne, nq, …)."""
        n = self._step(n)
        if (name, n) not in self._state:
            v = self._run._after(n)[name]
            self._state[name, n] = torch.tensor(v.reshape(*self._run._shape[:2], *v.shape[1:]), requires_grad=True)
        return self._state[name, n]


@dataclass
class HistoryGradient:
    """Derivatives of one response (module notes): ``loads[n]`` by the nodal forces of step n, ``prescribed[n]`` by the
    values of its prescribed displacements; with ``conditions`` by u0."""

    scale: np.ndarray
    parameters: dict[str, float]
    loads: list[np.ndarray] = field(default_factory=list)
    prescribed: list[np.ndarray] = field(default_factory=list)
    initial_state: dict[str, np.ndarray] = field(default_factory=dict)
    near_switch: int = 0

    @property
    def label(self) -> str:
        """Class of the response at this design (:data:`toporlogy.optimization.events.CLASSES`), as far as the switches
        of the law tell: "directional" if a point stood on one."""
        return "directional" if self.near_switch else "smooth"


@dataclass(frozen=True)
class StepTrace:
    """A step repeated in parts. ``share`` of its strain falls between the fractions ``start`` and ``end``: the part
    that carries most of it on a continuous path, the shortest one tried at a jump."""

    step: int
    continuous: bool
    start: float
    end: float
    share: float
    reason: str = ""

    def __str__(self) -> str:
        where = f"step {self.step + 1}, between {self.start:.4g} and {self.end:.4g} of it"
        return where + (f": {self.reason}" if self.reason else f": {100 * self.share:.0f} % of its strain")


class SolvedHistory:
    """``problem``, restarted with ``scale`` and solved along ``path``; ``options`` go to
    :meth:`~toporlogy.fem.mesh.history.HistoryProblem.step`. ``initial``: state fields at the start that are not zero,
    for example a plastic strain from forming. ``differences=True`` allows laws whose derivative can only be had by
    differences (:mod:`toporlogy.core.update_derivative`). ``check``: look for jumps (module notes). A rejected step
    raises ``StepRejected``."""

    def __init__(self, problem: HistoryProblem, path: Sequence[HistoryStep], scale: Any = None,
                 every: int | None = None, initial: Mapping[str, np.ndarray] | None = None, differences: bool = False,
                 check: bool = True, **options: Any) -> None:
        model = problem.model
        if problem.measure != "small":
            raise DerivativeUnavailable(f"{model.name}: gradients of a history are written for small-strain laws")
        if problem.thin is not None:
            raise DerivativeUnavailable("gradients of a history are not written for thin cells")
        if problem.between is not None:
            raise DerivativeUnavailable("gradients of a history are not written for layers that slide on each other")
        if derivative_method(model) == "differences" and not differences:
            raise DerivativeUnavailable(f"{model.name} offers no exact derivative of its update; differences=True "
                                        "takes it by differences")
        if not path:
            raise ValueError("the path has no step")
        problem.restart(scale)
        if initial:
            unknown = set(initial) - set(problem.store.committed)
            if unknown:
                raise ValueError(f"initial: {model.name} has no state field {', '.join(sorted(unknown))}")
            problem.store.restore({**problem.store.committed, **initial})
        self.problem, self.path, self.differences, self.check = problem, list(path), differences, check
        self.options, self.softening = options, dict[int, np.ndarray]()        # step -> points that softened in it
        self.scale, self._dVs = problem.scale, problem._dVs      # a restart makes new ones, so this run keeps its own
        self.vector, n_points = StateVector(model), problem.ne * problem.nq
        self._shape = (problem.ne, problem.nq, problem.k)
        N = len(self.path)
        size = 8 * n_points * max(1, sum(int(np.prod(v.shape[1:])) for v in model.initial_state(1).values()))
        self.every = int(every) if every else 1 if N * size <= KEEP else math.ceil(math.sqrt(N))
        self.u: list[np.ndarray] = []
        self.f: list[np.ndarray] = []
        self.reactions: list[np.ndarray] = []
        self._kept = {0: problem.store.checkpoint()}
        self._segment: tuple[int, list[dict[str, np.ndarray]]] = (-1, [])
        self.marks, self.digests = [digest(self._kept[0])], list[str]()                      # of the states; with u
        self.part: Any = None
        self._pick: np.ndarray | None = None                             # components of the law that the mesh has
        for n, s in enumerate(self.path):
            r = problem.step(s.step, s.f_ext, s.prescribed, conditions=s.conditions, free_strain=s.free_strain,
                             **options)
            self.u.append(r.u)
            self.f.append(np.zeros(problem.n_total) if s.f_ext is None else
                          np.asarray(s.f_ext, float).reshape(-1).copy())
            self.reactions.append(r.reactions)
            self.marks.append(digest(dict(problem.store.committed)))
            self.digests.append(digest({"u": r.u, "state": dict(problem.store.committed)}))
            if (n + 1) % self.every == 0 or n + 1 == N:
                self._kept[n + 1] = problem.store.checkpoint()
        self.cost = problem.cost

    @property
    def kept_bytes(self) -> int:
        """Memory of the states and displacements that are kept for the reverse pass."""
        return sum(v.nbytes for one in self._kept.values() for v in one.values()) + sum(u.nbytes for u in self.u)

    @classmethod
    def of_part(cls, part: PartHistory, every: int | None = None, **options: Any) -> SolvedHistory:
        """The accepted steps of ``part`` (:meth:`~toporlogy.fem.mesh.part_history.PartHistory.run` from the unloaded
        state on) once more, now with what a derivative needs. The states are those of the part: their ``digests`` are
        the ones that its report has. The options of its run (``tol``, ``max_iter``) have to be given again."""
        if not part.log or part.settled is not None:
            raise ValueError("the part has no steps yet" if not part.log else "gradients are not written for stresses "
                             "before the loads")
        if part.bolts:
            raise DerivativeUnavailable("a bolt that keeps its length ties a step to the one before it; gradients are "
                                        "not written for that")
        times = [0.0, *(float(q["t"]) for q in part.log)]
        path = []
        for a, b in zip(times, times[1:], strict=False):
            w = part._at(part.courses, b)
            path.append(HistoryStep(TimeStep(a, b - a), w["f_ext"], None, w["conditions"], w.get("free_strain")))
        out = cls(part.hp, path, None, every, energy=True, **options)
        out.part = part
        return out

    def by_case(self, g: HistoryGradient) -> dict[str, np.ndarray]:
        """Load case of the part → derivative of the response by the factor of the case at every step (N,); its sum over
        the steps times the course is the derivative by the size of the case. Cases that heat are left out."""
        part = self.part
        if part is None:
            raise ValueError("this history was not made from a part")
        L, P = np.array(g.loads), np.array(g.prescribed)
        return {c: L @ part.dead[:, i] + P @ part.u0[:, i] for i, c in enumerate(part.cases) if i not in part.warm}

    # ---------------------------------------------------------------- states along the known displacements
    def _call(self, n: int, state: dict[str, np.ndarray], tangent: bool, u: np.ndarray | None = None
              ) -> tuple[Kinematics, MaterialRequest, Any]:
        """What the law sees in step n at the displacements ``u``, and what it says, in its own components."""
        p = self.problem
        kin, self._pick, _, _ = p.seen(p._grad((self.u[n] if u is None else u)[:p.ndof]), self.path[n].free_strain)
        request = MaterialRequest(tangent=tangent, step=self.path[n].step)
        return kin, request, p.model.evaluate(kin, None, state, request)

    def _ours(self, v: np.ndarray) -> np.ndarray:
        """Components of the law (n, m) as those of the mesh (n, k)."""
        return v if self._pick is None else np.asarray(v[:, self._pick])

    def _its(self, v: np.ndarray) -> np.ndarray:
        """Components of the mesh (n, k) as those of the law, zero in the others."""
        if self._pick is None:
            return v
        out = np.zeros((len(v), 6))
        out[:, self._pick] = v
        return out

    def _before(self, n: int) -> dict[str, np.ndarray]:
        """State at the start of step n; the states between two kept ones are found once and held together."""
        if n in self._kept:
            return self._kept[n]
        first = n - n % self.every
        if self._segment[0] != first:
            states = [self._kept[first]]
            for m in range(first, min(first + self.every, len(self.path)) - 1):
                states.append(self._call(m, states[-1], False)[2].trial_state or {})
                if digest(states[-1]) != self.marks[m + 1]:
                    raise StateMismatch(f"the state after step {m + 1} was found again as another one: "
                                        f"{self.problem.model.name} remembers something that is not in its state")
            self._segment = (first, states)
        return self._segment[1][n - first]

    def _after(self, n: int) -> dict[str, np.ndarray]:
        return self._before(n + 1)

    def _respond(self, n: int) -> Any:
        return self._call(n, self._before(n), False)[2]

    # ---------------------------------------------------------------- responses
    def value(self, response: Callable[[HistoryView], torch.Tensor]) -> float:
        return float(response(HistoryView(self)).detach())

    def gradients(self, responses: Sequence[Callable[[HistoryView], torch.Tensor]]
                  ) -> tuple[np.ndarray, list[HistoryGradient]]:
        """Values (m,) of the responses and their derivatives, in one reverse pass. Raises :class:`DerivativeRefused`
        where the path jumps (module notes)."""
        p, N, m = self.problem, len(self.path), len(responses)
        views = [HistoryView(self) for _ in responses]
        with torch.enable_grad():                                       # inside a torch function gradients are off
            values = [r(v) for r, v in zip(responses, views, strict=True)]
            seeds = [_Seeds(v, val, self) for v, val in zip(views, values, strict=True)]
        ones = np.ones((p.ne, p.nq))
        zb = [np.zeros((p.ne * p.nq, self.vector.size)) for _ in range(m)]
        gw = [s.scale for s in seeds]
        names = tuple(derivative_parameters(p.model))
        gt, near = [np.zeros(len(names)) for _ in range(m)], 0
        loads: list[list[np.ndarray]] = [[] for _ in range(m)]
        prescribed: list[list[np.ndarray]] = [[] for _ in range(m)]
        self.softening = {}
        for n in reversed(range(N)):
            old = self._before(n)
            kin, request, r = self._call(n, old, True)
            d = update_derivative(p.model, kin, old, request, r, self.differences)
            if d.margin is not None:
                near += int(np.sum(np.abs(d.margin) <= _NEAR))
            stress = self._ours(r.stress)
            if self.check:
                soft = self._softens(n, old, stress)
                if len(soft):
                    self.softening[n] = soft
            held, on = self.path[n].prescribed, self.path[n].conditions
            pd = np.zeros(0, np.int64) if held is None else np.asarray(held[0], np.int64).reshape(-1)
            sig = stress.reshape(self._shape)
            C = r.tangent if self._pick is None else r.tangent[:, self._pick[:, None], self._pick]
            K = self._tangent(C.reshape(*self._shape, p.k))
            back, lam = [], np.zeros((p.n_total, m))
            for i, s in enumerate(seeds):
                zb[i] = zb[i] + s.state(n)
                e, z0, t = d.vjp(self._its(s.stress[n]) if n in s.stress else None, zb[i])
                back.append((self._ours(e), z0))
                gt[i] += t
                lam[pd if on is None else slice(None), i] = s.reactions.get(n, 0.0)
            rhs = np.stack([s.u[n] + self._collect(e, ones) for s, (e, _) in zip(seeds, back, strict=True)], axis=1)
            rhs += K.T @ lam
            if on is None:
                free = np.setdiff1d(np.unique(p.cell_dofs), pd)
                if len(free):
                    lam[free] = p.factorize(K, free).solve_transpose(-rhs[free])
            else:
                T = sp.csr_matrix(on[0])
                lam += T @ Factorization(same_both_ways(T.T @ (K @ T)), "general").solve_transpose(-(T.T @ rhs))
            del K
            for i in range(m):
                strain = self._strain(lam[:, i])                                               # B lam (ne, nq, k)
                e2, z2, t = d.vjp(self._its((strain * self._dVs[:, :, None]).reshape(-1, p.k)), None)
                zb[i] = back[i][1] + z2
                gt[i] += t
                gw[i] = gw[i] + np.einsum("eqk,eqk,eq->e", strain, sig, p.dV)
                loads[i].append(seeds[i].loads[n] - lam[:, i])
                by_u = seeds[i].u[n] + self._collect(back[i][0] + self._ours(e2), ones)
                if p.added is not None:
                    by_u += p.added.T @ lam[:, i]
                prescribed[i].append(by_u[pd] if on is None else by_u)
        for n in sorted(self.softening):
            found = self.trace(n, self.softening[n])
            if not found.continuous:
                raise DerivativeRefused(f"the path jumps: {found}. The derivative of the computed numbers would not be "
                                        "the change of the response; check=False returns it all the same")
        out = [HistoryGradient(gw[i], dict(zip(names, map(float, gt[i]), strict=True)), loads[i][::-1],
                               prescribed[i][::-1], self.vector.unpack(zb[i]), near) for i in range(m)]
        return np.array([float(v.detach()) for v in values]), out

    # ---------------------------------------------------------------- jumps
    def _softens(self, n: int, old: dict[str, np.ndarray], stress: np.ndarray) -> np.ndarray:
        """Points where the stress falls while the strain grows in step n (module notes)."""
        p = self.problem
        before = self.u[n - 1] if n else np.zeros(p.n_total)
        ds = stress - self._ours(self._call(n, old, False, before)[2].stress)
        de = self._strain(self.u[n] - before).reshape(ds.shape)
        size = np.linalg.norm(ds, axis=1) * np.linalg.norm(de, axis=1)
        floor = 1e-12 * float(np.abs(stress).max(initial=0.0)) * float(np.abs(self._strain(self.u[n])).max(initial=0.0))
        return np.flatnonzero(np.sum(ds * de, axis=1) < -(1e-9 * size + floor))

    def trace(self, n: int, points: np.ndarray | None = None) -> StepTrace:
        """Repeats the step ``n`` in parts short enough for the strain of the ``points`` (default: all; module
        notes)."""
        p = copy.copy(self.problem)                                   # shares the mesh; what a run changes is replaced
        p.on_outside = "ignore"
        s = self.path[n]
        t, u0 = s.step, self.u[n - 1] if n else np.zeros(p.n_total)
        f0 = self.f[n - 1] if n else np.zeros(p.n_total)
        pd = np.zeros(0, np.int64) if s.prescribed is None else np.asarray(s.prescribed[0], np.int64).reshape(-1)
        old = self.path[n - 1] if n else HistoryStep(t)
        moved = None if s.conditions is None else (
            np.zeros(p.n_total) if old.conditions is None else old.conditions[2], s.conditions[2])
        warm = None if s.free_strain is None else (
            0.0 * s.free_strain if old.free_strain is None else old.free_strain, s.free_strain)

        def change(du: np.ndarray) -> float:
            e = np.abs(self._strain(du).reshape(-1, p.k))
            return float((e if points is None else e[points]).max(initial=0.0))
        whole = max(change(self.u[n] - u0), 1e-300)
        hot = None if t.temperature is None or t.temperature_prev is None else \
            (np.asarray(t.temperature_prev), np.asarray(t.temperature) - np.asarray(t.temperature_prev))

        def part(a: float, b: float, u: np.ndarray, z: dict[str, np.ndarray]
                 ) -> tuple[np.ndarray, dict[str, np.ndarray]]:
            p.restart(self.scale)
            p.u = u.copy()
            p.store.restore(z)
            T = (None, None) if hot is None else (hot[0] + b * hot[1], hot[0] + a * hot[1])
            how: dict[str, Any] = {"prescribed": (pd, u0[pd] + b * (self.u[n] - u0)[pd])} if moved is None else {
                "conditions": (*s.conditions[:2], moved[0] + b * (moved[1] - moved[0]))}               # type: ignore
            if warm is not None:
                how["free_strain"] = warm[0] + b * (warm[1] - warm[0])
            r = p.step(TimeStep(t.t + a * t.dt, (b - a) * t.dt, *T), f0 + b * (self.f[n] - f0), **how, **self.options)
            return r.u, p.store.checkpoint()
        a, size, u, z = 0.0, 0.2, u0, self._before(n)
        worst = StepTrace(n, True, 0.0, 0.0, 0.0)
        while a < 1.0:
            b, reason, share = 1.0 if a + size > 1.0 - 1e-9 else a + size, "", math.inf
            try:
                ub, zb = part(a, b, u, z)
                share = change(ub - u) / whole
            except StepRejected as e:
                reason = f"no equilibrium was found there ({e})"
            if share <= _SHARE:
                if share > worst.share:
                    worst = StepTrace(n, True, a, b, share)
                a, u, z, size = b, ub, zb, 2.0 * size
            elif size > _SHORTEST:
                size *= 0.5
            else:
                return StepTrace(n, False, a, b, share, reason)
        return worst

    def _tangent(self, C: np.ndarray) -> Any:
        p, nloc = self.problem, self.problem.cell_dofs.shape[1]
        Ke = np.empty((p.ne, nloc, nloc))
        for s in p._cell_blocks():
            Ke[s] = kn.btcb(p._strain_matrix(s), C[s], self._dVs[s])
        K = p.pattern.assemble(Ke).tocsr()
        if p.extra:
            K.resize((p.n_total, p.n_total))
        return K if p.added is None else sp.csr_matrix(K + p.added)

    def _strain(self, u: np.ndarray) -> np.ndarray:
        p = self.problem
        out = np.empty(self._shape)
        for s in p._cell_blocks():
            out[s] = np.einsum("eqkj,ej->eqk", p._strain_matrix(s), u[p.cell_dofs[s]])
        return out

    def _collect(self, e: np.ndarray, weight: np.ndarray) -> np.ndarray:
        """Σ_q Bᵀ e as a nodal vector."""
        p, v = self.problem, e.reshape(self._shape)
        fe = np.empty(p.cell_dofs.shape)
        for s in p._cell_blocks():
            fe[s] = kn.bts(p._strain_matrix(s), v[s], weight[s])
        return np.concatenate([assemble_vector(p.ndof, p.cell_dofs, fe), np.zeros(p.extra)])


class _Seeds:
    """∂J/∂(everything the response used), sorted by step."""

    def __init__(self, view: HistoryView, value: torch.Tensor, run: SolvedHistory) -> None:
        N, p = len(run.path), run.problem
        leaves: list[tuple[str, Any, torch.Tensor]] = [("u", None, view.u), ("scale", None, view.scale),
                                                       ("loads", None, view.loads)]
        leaves += [("reactions", n, t) for n, t in view._reactions.items()]
        leaves += [("stress", n, t) for n, t in view._stress.items()]
        leaves += [("state", k, t) for k, t in view._state.items()]
        if value.ndim or not value.requires_grad:
            raise ValueError("a response is one number that depends on what the view offers")
        g = torch.autograd.grad(value, [t for _, _, t in leaves], allow_unused=True)
        self.u, self.loads, self.scale = np.zeros((N, p.n_total)), np.zeros((N, p.n_total)), np.zeros(p.ne)
        self.reactions: dict[int, np.ndarray] = {}
        self.stress: dict[int, np.ndarray] = {}
        self._state: dict[int, dict[str, np.ndarray]] = {}
        self._run = run
        for (kind, key, _), x in zip(leaves, g, strict=True):
            if x is None:
                continue
            v = x.detach().numpy()
            if not np.isfinite(v).all():
                raise ValueError(f"the derivative of a response by {kind if key is None else f'{kind} {key}'} is not "
                                 "finite at this design")
            if kind in ("u", "scale", "loads"):
                setattr(self, kind, v.copy())
            elif kind == "reactions":
                self.reactions[key] = v
            elif kind == "stress":
                self.stress[key] = v.reshape(-1, p.k)
            else:
                self._state.setdefault(key[1], {})[key[0]] = v.reshape(p.ne * p.nq, *v.shape[2:])

    def state(self, n: int) -> Any:
        return self._run.vector.pack(self._state[n], self._run.problem.ne * self._run.problem.nq) if n in self._state \
            else 0.0


# ---------------------------------------------------------------------------------------------- in a design loop
class _Value(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, scale: torch.Tensor, owner: HistoryResponses) -> torch.Tensor:
        if not ctx.needs_input_grad[0]:
            return torch.tensor(owner.values(scale.detach().numpy()))
        v, G = owner.evaluate(scale.detach().numpy())
        ctx.G = torch.tensor(G)
        return torch.tensor(v)

    @staticmethod
    def backward(ctx: Any, bar: torch.Tensor) -> tuple[torch.Tensor, None]:
        return bar @ ctx.G, None


class HistoryResponses:
    """Responses of a history as a differentiable function of the factors of the cells: ``f(scale)`` (ne,) → (m,). The
    problem is restarted for every call; ``last`` is the last :class:`SolvedHistory`."""

    def __init__(self, problem: HistoryProblem, path: Sequence[HistoryStep],
                 responses: Sequence[Callable[[HistoryView], torch.Tensor]], **options: Any) -> None:
        self.problem, self.path, self.responses, self.options = problem, list(path), list(responses), options
        self.last: SolvedHistory | None = None

    def values(self, scale: np.ndarray) -> np.ndarray:
        """Values (m,) only: no reverse pass."""
        self.last = SolvedHistory(self.problem, self.path, scale, **self.options)
        return np.array([self.last.value(r) for r in self.responses])

    def evaluate(self, scale: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Values (m,) and derivatives (m, ne)."""
        self.last = SolvedHistory(self.problem, self.path, scale, **self.options)
        v, g = self.last.gradients(self.responses)
        return v, np.array([x.scale for x in g])

    def __call__(self, scale: torch.Tensor) -> torch.Tensor:
        out: torch.Tensor = _Value.apply(scale, self)
        return out


# ---------------------------------------------------------------------------------------------- frequent responses
def end_compliance(view: HistoryView) -> torch.Tensor:
    """Load times displacement at the end."""
    return view.loads[-1] @ view.u[-1]


def external_work(view: HistoryView) -> torch.Tensor:
    """Work of loads and supports along the path, by the trapezoidal rule. All steps need the same prescribed dofs."""
    zero = torch.zeros(1, view.u.shape[1], dtype=view.u.dtype)
    u, f = torch.cat([zero, view.u]), torch.cat([zero, view.loads])
    work = 0.5 * ((f[1:] + f[:-1]) * (u[1:] - u[:-1])).sum()
    held = [np.zeros(0, np.int64) if s.prescribed is None else np.asarray(s.prescribed[0], np.int64).reshape(-1)
            for s in view._run.path]
    if any(len(h) for h in held):
        if any(not np.array_equal(h, held[0]) for h in held):
            raise ValueError("external_work: the same prescribed dofs in all steps")
        dofs = torch.as_tensor(held[0])
        R = [torch.zeros(len(dofs), dtype=u.dtype), *(view.reactions(n) for n in range(len(held)))]
        for n in range(len(held)):
            work = work + 0.5 * ((R[n + 1] + R[n]) * (u[n + 1][dofs] - u[n][dofs])).sum()
    return work


def point_pnorm(values: torch.Tensor, view: HistoryView, P: float = 8.0) -> torch.Tensor:
    """(Σ v |x|^P / Σ v)^(1/P) of a field over the points (ne, nq), weighted with their volume: a smooth maximum. Zero,
    with the derivative zero, for a field that is zero everywhere (no point has yielded yet)."""
    top = values.detach().abs().max()
    if not float(top) > 0.0:
        return (0.0 * values).sum()
    v = view.volume / view.volume.sum()
    return top * ((v * (values / top).abs() ** P).sum()) ** (1.0 / P)
