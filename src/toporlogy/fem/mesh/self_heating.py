"""A part whose work heats it and whose heat deforms it, both in every time step.

>>> part = PartHistory(model, PhysicalJ2(K, G, 240e6, hardening=1e9))              # what moves and yields
>>> heat = HeatModel(mesh, 45.0, capacity=3.6e6).convection("right", 20.0, 293.0)     # what is warm and conducts
>>> s = SelfHeating(part, heat, reference=293.0, start=293.0, share=0.9)
>>> solid, warm = s.run({"pull": Course([0, 1], [0, 1])}, step=0.01, report={"end": 1.0})

**Equations**, small strains, T absolute, e = ε − α (T − T_ref) the strain that the law sees:

    div σ + b = 0,   σ = law(e),   ρ c Ṫ = div(k ∇T) + r + w − T α : σ̇ .

ρ c is the capacity at constant stress, the one of tables. −T α : σ̇ is Kelvin's effect: what is pulled gets colder, what
is pressed gets warmer, and all of it comes back when the load goes. w is the work that does not come back. ``share``
says how much of it becomes heat:

* None: what the law loses, σ : ė − ψ̇ with its own free energy ψ. So a viscoelastic law heats by its dashpots, and a
  metal by its plastic work without the part that ψ keeps for the hardening;
* a number β (one for the part, or region → number): that part of the plastic work σ : ε̇ᵖ (Taylor and Quinney). 0.9 is
  usual for metals, and it is neither the same for all of them nor for all strains. The rest stays in the material.

The heat of a step uses the means of its two ends, w Δt = σ̄ : Δe − Δψ and T̄ α : Δσ. With them the balance

    work of loads and supports + heat that came in = Δ(ψ + rest that stays + T α : σ + ∫ ρ c dT)

holds to rounding for steps of any size; T α : σ is the energy that belongs to Kelvin's effect. The log has every term
and what is ``missing``. The steps are of first order in time (backward Euler in the conduction).

**Two ways** through a step. ``"in turns"``: the part at a given temperature, the heat of a given work, and so on until
the temperature stands still; the rounds are put together (:func:`~toporlogy.solvers.fixed_point.fixed_point`).
``"plain"`` leaves that out, and grows without a bound where the coupling is strong. ``"together"``: Newton's method on
displacements and temperatures with all four blocks of the tangent. All solve the same equations; each ends with a step
of both solvers on the common state, so that each field has its own residual and its own tolerance.

A law that reads the temperature of the step (creep, the time shift of a polymer) gets the one at its points. Its
stiffness must not depend on it, or ψ would change without work.

Not here: large strains, thin cells, faces between layers, contact, latent heat. Checks:
``docs/foundations/prereg/FD_H04_self_heating.md``.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core import tensor as tn
from toporlogy.core.constitutive import ConstitutiveFailure, Kinematics, MaterialRequest, TimeStep
from toporlogy.fem.elements import D_iso
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.heat_model import HeatHistory, HeatModel, HeatSolution
from toporlogy.fem.mesh.history import StepRejected, StepResult, Trial, _Through
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.nonlinear_heat import HeatStepResult, NonlinearHeat
from toporlogy.fem.mesh.part_history import Course, HistorySolution, PartHistory
from toporlogy.references import cite
from toporlogy.solvers.fixed_point import RoundsDiverged, fixed_point

__all__ = ["SelfHeating"]

WAYS = ("in turns", "plain", "together")
_EPS = float(np.finfo(float).eps)


class _Work:
    """The work of a step as a source of heat for :class:`~toporlogy.fem.mesh.nonlinear_heat.NonlinearHeat`: per volume
    and time q(T) = w − ½ (T_n + T) a at the points of the history. ``slope``: what more q changes with T when the part
    is not held in its state, taken at ``at``."""

    surroundings = None
    openness = 0.0

    def __init__(self, cells: np.ndarray, N: np.ndarray, dV: np.ndarray, n_nodes: int) -> None:
        self.cells, self.N, self.dV, self.n = cells, N, dV, n_nodes
        self.w = self.a = self.before = self.at = self.slope = np.zeros(dV.shape)
        self.pattern = Pattern(cells, (n_nodes, n_nodes))

    def points(self, T: np.ndarray) -> np.ndarray:
        return np.asarray(T[self.cells] @ self.N.T)

    def flow(self, T: np.ndarray) -> np.ndarray:
        there = self.points(T)
        q = self.w - 0.5 * (self.before + there) * self.a + self.slope * (there - self.at)
        return np.bincount(self.cells.ravel(), ((q * self.dV) @ self.N).ravel(), self.n)

    def tangent(self, T: np.ndarray) -> sp.csr_matrix:
        d = (self.slope - 0.5 * self.a) * self.dV
        return sp.csr_matrix(self.pattern.assemble(np.einsum("eq,qa,qb->eab", d, self.N, self.N)))


class _Point:
    """The state of the points at one end of a step: stresses ``s`` and strains ``e`` that the law saw (points, 6 or 3
    in plane stress), its free energy ``psi`` and the elastic energy of the stresses ``own`` per volume; ``C``:
    tangent."""

    def __init__(self, s: np.ndarray, e: np.ndarray, psi: np.ndarray, own: np.ndarray, C: np.ndarray | None) -> None:
        self.s, self.e, self.psi, self.own, self.C = s, e, psi, own, C


class SelfHeating:
    """See the module notes. ``part`` and ``heat`` have the same mesh. ``reference``: the temperature without thermal
    strain; ``start``: the temperature at the beginning (a number, a function of the points or one value per node), both
    on the scale of ``heat``. ``elastic=False`` leaves Kelvin's effect out, and the balance misses it then. ``way``:
    module notes; ``rtol``: the largest change of temperature in the last round over the largest one of the step, and
    the residuals of Newton's method over the largest force and the largest heat flow."""

    @cite("taylor_quinney_1934", note="the share of the plastic work that becomes heat")
    @cite("simo_miehe_1992", note="thermoplasticity coupled both ways; written from memory")
    def __init__(self, part: PartHistory, heat: HeatModel, reference: float, start: Any,
                 share: float | Mapping[str, float | None] | None = None, elastic: bool = True, way: str = "in turns",
                 rtol: float = 1e-10, most: int = 60) -> None:
        m, hp = part.model, part.hp
        if not (np.array_equal(heat.mesh.points, m.mesh.points) and np.array_equal(heat.mesh.cells, m.mesh.cells)):
            raise ModelError("the part and its heat need the same mesh")
        if way not in WAYS:
            raise ModelError(f"way: {', '.join(WAYS)}; got {way!r}")
        if part.large:
            raise ModelError("work that becomes heat is calculated for small strains only")
        if hp.thin is not None or hp.between is not None:
            raise ModelError("work that becomes heat: thin cells and faces between layers are not supported")
        if m.thermal:
            raise ModelError("the temperatures come from the heat model; take them out of the load cases")
        if heat.capacity is None:
            raise ModelError("heat in time needs a heat capacity (density and specific heat) of every material")
        if heat.around != m.around or heat.thickness != m.thickness:
            raise ModelError("the part and its heat differ in thickness or in the axis of revolution")
        self.part, self.heat, self.hp = part, heat, hp
        self.reference, self.elastic, self.way = float(reference), bool(elastic), way
        self.rtol, self.rounds = float(rtol), int(most)
        self.beta = self._shares(share)
        self.used = m.mesh.used_nodes()
        flat = m.dim == 2 and m.plane == "stress"
        pick = np.array([0, 1, 5] if flat else range(6))
        S = np.stack([np.linalg.inv(np.asarray(v.matrix(3, "strain") if v.D is not None and m.dim == 3 else
                                               v.E * D_iso(v.nu)))[np.ix_(pick, pick)] for v in m.materials])
        alpha = np.zeros((len(m.materials), 6))
        alpha[:, :3] = part.alpha
        self.S = np.repeat(S[m.material_of], hp.nq, axis=0)                                  # compliance at the points
        self.alpha = np.repeat(alpha[:, pick][m.material_of], hp.nq, axis=0)                 # expansion, as a strain
        self.rows = np.searchsorted(pick, {3: [0, 1, 5], 4: [0, 1, 2, 5], 6: range(6)}[hp.k])     # of the mesh in it
        self.T0 = np.array(np.broadcast_to(np.asarray(start(m.mesh.points) if callable(start) else start, float),
                                           (m.mesh.n_nodes,)))
        lo, _ = heat._drive(self.T0)
        if not lo + heat.zero > 0.0:
            raise ModelError(f"the coupling needs absolute temperatures: {lo:g} with the zero of the scale at "
                             f"{heat.zero:g} is not above absolute zero")
        self.begin()

    def _shares(self, share: Any) -> np.ndarray:
        """β at every point, NaN where the law says itself what it loses."""
        part, of = self.part, np.full(self.part.hp.ne, math.nan)
        for name, v in (share.items() if isinstance(share, Mapping) else [(None, share)]):
            if v is None:
                continue
            if not 0.0 <= float(v) <= 1.0:
                raise ModelError(f"the share of the plastic work that becomes heat lies in 0 … 1, got {v!r}")
            cells = np.arange(part.hp.ne) if name is None else np.atleast_1d(part.model.mesh.region(str(name)))
            for i in np.unique(part.law_of[cells]).tolist():
                law = part.laws[i]
                if law.state_fields and "plastic_strain" not in law.state_fields:
                    raise ModelError(f"{law.name} has no plastic strain; it says itself what it loses (share: None)")
            of[cells] = float(v)
        return np.repeat(of, part.hp.nq)

    def begin(self) -> None:
        """Back to the start: the part without a load, the heat at its first temperature."""
        hp, heat, part = self.hp, self.heat, self.part
        part.reset()
        part.how, part.warming = self._step, self.T0 - self.reference
        self.core: NonlinearHeat = heat._core(self.T0, float(self.T0.min()))
        self.shift = float((self.core.T - self.T0)[self.used[0]])                                # to absolute degrees
        self.work = _Work(heat.mesh.cells, hp.geom.N, hp.dV, heat.mesh.n_nodes)
        self.core.add_radiation(self.work)
        T = self.work.points(self.core.T).reshape(-1)
        self.last = self._state(np.zeros(hp.n_total), TimeStep(0.0, 0.0, T, T), part._grown(
            part.warming, hp.geom.N, np.arange(hp.ne)))
        self.log: list[dict[str, float]] = []
        self.sums = dict.fromkeys(("work", "heat", "stored", "rest", "kelvin", "warmth"), 0.0)
        self.most = 0.0                                                       # the largest term of the balance so far
        self.peaks = np.stack([self.T0, np.zeros_like(self.T0), self.T0, np.zeros_like(self.T0)])
        self.latest: tuple[HeatStepResult, float] | None = None

    # ------------------------------------------------------------------ points
    def _state(self, u: np.ndarray, step: TimeStep, free: np.ndarray, slope: bool = False) -> _Point:
        hp = self.hp
        H = hp._grad(u[:hp.ndof])
        kin, *_ = hp.seen(H.reshape(-1, *H.shape[-2:]), free)
        r = hp.model.evaluate(kin, None, hp.store.committed, MaterialRequest(energy=True, tangent=slope, step=step))
        if r.energy is None:
            raise ModelError(f"{hp.model.name} does not know its energy, so nobody knows what it loses")
        s = np.array(r.stress)
        e = np.asarray(tn.strain_to_voigt(0.5 * (kin.grad + np.swapaxes(kin.grad, 1, 2))))
        return _Point(s, e, np.array(r.energy), 0.5 * np.einsum("ni,nij,nj->n", s, self.S, s),
                      np.asarray(r.tangent) if slope else None)

    def _spent(self, q: _Point) -> tuple[np.ndarray, np.ndarray]:
        """Per volume in this step: the work that becomes heat, and the rest of it that stays in the material."""
        a = self.last
        done = 0.5 * np.einsum("ni,ni->n", q.s + a.s, q.e - a.e)
        told, plastic = done - (q.psi - a.psi), done - (q.own - a.own)
        own = np.isnan(self.beta)
        b = np.where(own, 1.0, self.beta)
        return np.where(own, told, b * plastic), np.where(own, 0.0, (1.0 - b) * plastic)

    def _kelvin(self, q: _Point) -> np.ndarray:
        """α : Δσ of this step."""
        return np.asarray(((q.s - self.last.s) * self.alpha).sum(axis=1)) * float(self.elastic)

    def _give(self, q: _Point, dt: float) -> np.ndarray:
        """The heat of the state ``q`` into the source; the rest that stays."""
        w, rest = self._spent(q)
        self.work.w, self.work.a = (v.reshape(self.hp.dV.shape) / dt for v in (w, self._kelvin(q)))
        self.work.slope = np.zeros(self.hp.dV.shape)
        return rest

    # ------------------------------------------------------------------ one step
    def _step(self, step: TimeStep, **given: Any) -> StepResult:
        """In place of :meth:`~toporlogy.fem.mesh.history.HistoryProblem.step`: the same step with its heat."""
        core, hp, dt = self.core, self.hp, step.dt
        Tn = core.T
        every = np.arange(hp.ne)
        base = given.pop("free_strain") - self.part._grown(                                         # what else is free
            Tn - self.shift - self.reference, hp.geom.N, every)
        asked = given.pop("stability", False)
        self.work.before = self.work.points(Tn)
        trial: list[Trial] = []
        spent = [0]

        def free_at(T: np.ndarray) -> np.ndarray:
            return np.asarray(base + self.part._grown(T - self.shift - self.reference, hp.geom.N, every))

        def during(T: np.ndarray) -> TimeStep:
            return TimeStep(step.t, dt, self.work.points(T).reshape(-1), self.work.before.reshape(-1))

        def solid(T: np.ndarray, last: bool = False) -> _Point:
            """The part at the temperatures ``T``."""
            if not (T[self.used] > 0.0).all():
                raise StepRejected("a round led below absolute zero")
            t = hp.trial(during(T), free_strain=free_at(T), near=trial[0] if trial else None, stability=asked and last,
                         **given)
            if trial:
                hp.cost.add(trial[0].cost)
            spent[0] += t.record.iterations + t.rounds
            trial[:] = [t]
            return self._state(t.u, during(T), free_at(T))

        def once(T: np.ndarray) -> np.ndarray:
            self._give(solid(T), dt)
            return np.asarray(core.step(dt, keep=False).T)
        least = 4.0 * _EPS * float(np.abs(Tn).max()) / self.rtol                      # no round is closer than rounding
        change = [least]

        def size(d: np.ndarray) -> float:
            return float(np.abs(d[self.used]).max()) / change[0]
        try:
            T = once(Tn)
            change[0] = max(least, float(np.abs(T - Tn)[self.used].max()))
            T, rounds = self._newton(step, T, trial[0], free_at, during) if self.way == "together" else fixed_point(
                once, T, size, self.rtol, self.rounds, 0 if self.way == "plain" else 6)
            q = solid(T, last=True)
            rest = self._give(q, dt)
            r = core.step(dt, keep=False)
        except RoundsDiverged as e:
            raise StepRejected(f"step to t = {step.t_next}: {e}") from e
        except ConstitutiveFailure as e:
            raise StepRejected(f"step to t = {step.t_next}: {e}") from e
        core.accept(r)
        self.part.warming = r.T - self.shift - self.reference
        done = hp.accept(trial[0])
        done.iterations = spent[0] + (len(rounds) if self.way == "together" else 0)
        self._account(r, q, rest, done, len(rounds) + 1, size(r.T - T))
        self.last = q
        return done

    # ------------------------------------------------------------------ Newton on both
    def _newton(self, step: TimeStep, T: np.ndarray, first: Trial, free_at: Callable[[np.ndarray], np.ndarray],
                during: Callable[[np.ndarray], TimeStep]) -> tuple[np.ndarray, list[float]]:
        """Displacements and temperatures at once from the state after one round; the temperatures, and the larger of
        the two relative residuals after each iteration."""
        hp, core, work, dt = self.hp, self.core, self.work, step.dt
        N, dV, shape = hp.geom.N, hp.dV, hp.dV.shape
        on, prob, u = first.on, first.prob, first.u.copy()
        assert isinstance(on, _Through)                                                       # a part has conditions
        held, values = core._dirichlet_values(step.t_next)
        free = np.setdiff1d(core._active, held)
        T = T.copy()
        T[held] = values
        loads: np.ndarray = np.sum(list(core._loads(step.t_next).values()), axis=0)
        across = Pattern(hp.cell_dofs, (hp.n_total, core.n_nodes), work.cells)
        down = Pattern(work.cells, (core.n_nodes, hp.n_total), hp.cell_dofs)
        log: list[float] = []
        for _ in range(self.rounds):
            now, strain = during(T), free_at(T)
            q = self._state(u, now, strain, slope=True)
            assert q.C is not None
            self._give(q, dt)
            mean = 0.5 * (work.before + work.points(T)).reshape(-1)
            by_e = self._slope(q, now) - mean[:, None] * np.einsum(
                "nji,nj->ni", q.C, self.alpha) * float(self.elastic)                                 # ∂(w − T̄ a)/∂e
            s_T, w_T = self._by_temperature(q, now, strain, u, mean)                         # what the law makes of T
            s_T = s_T - np.einsum("nij,nj->ni", q.C, self.alpha)
            work.slope = (w_T - (by_e * self.alpha).sum(axis=1)).reshape(shape) / dt
            work.at = work.points(T)
            prob.step, prob.free_strain = now, strain
            lin = prob.at(u)
            Ru, fint, f = lin.residual, lin.aux[2], lin.aux[5]
            RT, parts = core._terms(T, core.T, dt, loads)
            force = max(float(np.abs(fint).max()), float(np.abs(f).max()), hp.floor, 1e-300)
            flow = max(*(float(np.abs(v[free]).max(initial=0.0)) for v in (
                parts["inertia"], parts["cond"] + parts["robin_out"], parts["loads"], parts["radiation"])), 1e-300)
            noise = 8.0 * _EPS * float((parts["inertia_abs"] + parts["cond_abs"] + parts["mag"]).max())
            rests = (float(np.abs(Ru).max(initial=0.0)) / force,
                     max(float(np.abs(RT[free]).max(initial=0.0)) - noise, 0.0) / flow)
            log.append(max(rests))
            if log[-1] <= self.rtol or (len(log) > 3 and log[-1] <= 1e2 * self.rtol and log[-1] > 0.5 * log[-2]):
                return T, log                                                    # the steps of both solvers do the rest
            if not math.isfinite(log[-1]) or log[-1] > 1e8 * max(log[0], self.rtol):
                break
            B = hp.B
            Kuu = prob.assemble(lin)
            force_T, heat_e = (v[:, self.rows].reshape(*shape, -1) for v in (s_T, by_e))
            KuT = across.assemble(np.einsum("eqki,eqk,eq,qa->eia", B, force_T, dV, N))
            KTu = down.assemble(-np.einsum("qa,eqk,eqki,eq->eai", N, heat_e, B, dV) / dt)
            J = sp.bmat([[on.block(Kuu), on.T.T @ KuT[:, free]],
                         [KTu[free] @ on.T, core._tangent(T, core.T, dt)[free][:, free]]], format="csr")
            d = Factorization(J, "general").solve(-np.concatenate([Ru, RT[free]]))
            u = np.asarray(u + on.T @ d[:on.n])
            T[free] += d[on.n:]
            if not (T > 0.0).all():
                break
        raise RoundsDiverged(f"part and heat together: Newton's method left {log[-1]:.1e} after {len(log)} "
                             f"iterations, asked are {self.rtol:.0e}", log)

    def _slope(self, q: _Point, now: TimeStep) -> np.ndarray:
        """∂w/∂e at the points. Of a share of the plastic work it follows from the tangent of the law; for what a law
        loses its free energy is taken at strains a little beside, because no law tells that derivative. It steers the
        iteration only: what is accepted is decided by the residuals."""
        a, own = self.last, np.isnan(self.beta)
        half, mean = 0.5 * (q.e - a.e), 0.5 * (q.s + a.s)
        assert q.C is not None
        less = np.einsum("nij,nj->ni", self.S, q.s)
        g = mean + np.einsum("nji,nj->ni", q.C, np.where(own[:, None], half, half - less))
        if not own.any():
            return np.asarray(self.beta[:, None] * g)
        hp, k = self.hp, q.e.shape[1]
        h = 1e-6 * max(float(np.abs(q.e).max()), 1e-6)
        force = np.empty_like(q.e)
        for j in range(k):
            two = []
            for sign in (h, -h):
                x = q.e.copy()
                x[:, j] += sign
                kin = Kinematics(np.asarray(tn.voigt_to_strain(x)), "small", "3d" if k == 6 else hp.plane)
                two.append(hp.model.evaluate(kin, None, hp.store.committed, MaterialRequest(
                    energy=True, tangent=False, step=now)).energy)
            force[:, j] = (two[0] - two[1]) / (2.0 * h)
        return np.asarray(np.where(own[:, None], g - force, np.nan_to_num(self.beta)[:, None] * g))

    def _by_temperature(self, q: _Point, now: TimeStep, strain: np.ndarray, u: np.ndarray, mean: np.ndarray
                        ) -> tuple[np.ndarray, np.ndarray]:
        """∂σ/∂T and ∂(w − T̄ a)/∂T at a given strain, by differences: zero for a law that does not read the
        temperature."""
        assert now.temperature is not None
        h = 1e-4 * float(np.max(now.temperature))
        beside = self._state(u, TimeStep(now.t, now.dt, np.asarray(now.temperature) + h, now.temperature_prev), strain)
        s_T = (beside.s - q.s) / h
        if not s_T.any():
            return s_T, np.zeros(len(s_T))
        w_T = (self._spent(beside)[0] - self._spent(q)[0]) / h
        return s_T, np.asarray(w_T - mean * (s_T * self.alpha).sum(axis=1) * float(self.elastic))

    # ------------------------------------------------------------------ the balance
    def _account(self, r: HeatStepResult, q: _Point, rest: np.ndarray, done: StepResult, rounds: int, apart: float
                 ) -> None:
        hp, a, s = self.hp, self.part.sums, self.sums
        assert done.load is not None
        du = done.u - a.u
        s["work"] += 0.5 * float((done.load + a.f + done.reactions + a.rest) @ du)
        own = r.dt * float(self.work.flow(r.T).sum())
        s["heat"] += r.source_heat + r.flux_heat + r.robin_heat + r.dirichlet_heat + r.radiation_heat - own
        s["stored"] += hp.integrate(np.where(np.isnan(self.beta), q.psi - self.last.psi, q.own - self.last.own))
        if hp.added is not None:
            s["stored"] += 0.5 * float((done.u + a.u) @ (hp.added @ du))
        s["rest"] += hp.integrate(rest)
        now, then = self.work.points(r.T).reshape(-1), self.work.before.reshape(-1)
        s["kelvin"] += hp.integrate(((now[:, None] * q.s - then[:, None] * self.last.s) * self.alpha).sum(axis=1))
        s["warmth"] += r.stored
        self.most = max(self.most, *(abs(v) for v in s.values()))
        missing = s["work"] + s["heat"] - s["stored"] - s["rest"] - s["kelvin"] - s["warmth"]
        T = r.T - self.shift
        self.log.append({
            "t": r.t, "iterations": rounds, "hottest": float(T[self.used].max()), "coldest": float(T[self.used].min()),
            "stored": r.stored, "held": r.dirichlet_heat, "convection": r.robin_heat,
            "given": r.source_heat + r.flux_heat, "radiation": r.radiation_heat - own, "from work": own,
            "overshoot": 0.0, "balance": abs(r.energy_residual) / r.energy_scale if r.energy_scale > 0.0 else 0.0,
            "apart": apart, "missing": abs(missing) / self.most if self.most > 0.0 else 0.0,
            **{f"sum of {k}": v for k, v in s.items()}})
        self.latest = r, own
        at = np.full_like(T, r.t)
        self.peaks[:2] = np.where(self.peaks[0] < T, [T, at], self.peaks[:2])
        self.peaks[2:] = np.where(self.peaks[2] > T, [T, at], self.peaks[2:])
        for name, v in self.names.items():
            if abs(r.t - v) <= 1e-12 * max(self.names.values()):
                self.states[name] = self._warm_state()

    def _warm_state(self) -> HeatSolution:
        assert self.latest is not None
        r, own = self.latest
        assert r.supplied is not None
        s = self.heat._state(r.T - self.shift, r.supplied, r.t, r.stored / r.dt)
        s.power[self.heat._label("work")] = own / r.dt
        return s

    # ------------------------------------------------------------------ history
    def run(self, courses: Mapping[str, Course | float], step: float, report: Mapping[str, float],
            smallest: float | None = None, tol: float = 1e-10, check: bool = True,
            say: Callable[[str], None] | None = None) -> tuple[HistorySolution, HeatHistory]:
        """From the start through the times of ``report``, as :meth:`~toporlogy.fem.mesh.part_history.PartHistory.run`:
        the history of the part and the one of its temperatures. The ``log`` of the latter has the sums of every term of
        the balance (module notes), what is ``missing``, and how far the last round moved the temperatures (``apart``).
        ``check``: a second run with steps of twice the size tells how far the steps are off."""
        coarse: tuple[dict[str, HeatSolution], np.ndarray] | None = None
        if check:
            self._go(courses, 2.0 * step, report, smallest, tol, None)
            coarse = self.states, self.peaks
        solid = self._go(courses, step, report, smallest, tol, say)
        error: dict[str, float | None] = dict.fromkeys(self.states)
        if coarse is not None:
            for name in set(self.states) & set(coarse[0]):
                error[name] = float(np.abs(self.states[name].T - coarse[0][name].T)[self.used].max())
        return solid, HeatHistory(self.heat, self.states, self.log, self.peaks, error,
                                  None if coarse is None else (coarse[1], 1.0))

    def _go(self, courses: Mapping[str, Course | float], step: float, report: Mapping[str, float],
            smallest: float | None, tol: float, say: Callable[[str], None] | None) -> HistorySolution:
        self.begin()
        self.names, self.states = dict(report), dict[str, HeatSolution]()
        solid = self.part.run(courses, step, report, smallest, tol, say=say)
        for name, state in solid.states.items():                                      # the last one if it ends early
            if name not in self.states and self.latest is not None and state.t == self.latest[0].t:
                self.states[name] = self._warm_state()
        return solid
