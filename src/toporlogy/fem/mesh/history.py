"""History-dependent small-strain solid on a general mesh (WP17 minimal slice;
``docs/foundations/prereg/H_history.md``).

One material state per quadrature point, physical time steps, Newton with the material's algorithmic tangent and
commit-after-convergence:

* the model is used as given, in physical parameters. ``scale`` (one number per cell, default 1) multiplies the
  stress of the law and its tangent in the forces of the cell: a law whose moduli, strengths and viscosities are all
  multiplied by that number, with the same strains and the same inelastic strains. It is the coupling to a design
  density (:mod:`toporlogy.optimization.history_adjoint`). ``StepResult.stress`` stays the stress of the law;
* every Newton iterate evaluates the model on the committed state; the trial state of the converged iterate is
  committed once; a failed step (no convergence or a ``ConstitutiveFailure``) commits nothing, restores the last
  accepted displacement and raises :class:`StepRejected`, so the caller can retry with a smaller step;
* reactions are taken from the original residual f_int − f_ext at the prescribed DOFs;
* a step can be tried first (:meth:`HistoryProblem.trial`) and taken later (:meth:`HistoryProblem.accept`): something
  else, such as the temperature of the same step, may have to be found together with it;
* the tangent is factorised as it is (a history tangent need not be symmetric): small systems by SuperLU, from
  :data:`~toporlogy.fem.mesh.linear.ORDER_MIN` unknowns on in a nested dissection of the mesh.

The iteration is :func:`toporlogy.solvers.newton.newton` on the free DOFs, stopped when the largest free residual is
below ``tol`` times the largest internal or external nodal force met in the step, its start included (a step that
unloads the body ends without a force to compare with). A residual that is not larger than the rounding of K u (eight
units in the last place of its largest possible term) is accepted as well, and a note in ``StepResult.record`` says so:
behind the complete failure of a part all forces can be a millionth of the terms they are the difference of, and no
iteration makes the residual smaller (``docs/foundations/prereg/SE8_rounding_level.md``). ``step(start=...)`` chooses
the first iterate (``docs/foundations/prereg/SE3_history_newton.md``):

* ``"auto"`` (default): secant, and tangent when there is no secant or when the iteration from there fails. After such
  a failure the steps begin with the tangent, until that fails: the secant of a thin part that turns stretches it, and
  the iteration would be lost in every step;
* ``"secant"``: the last accepted increment, scaled to the new one; refused (→ tangent) without a previous step, when
  the load turns by more than about 18° or changes its size by more than a factor 5;
* ``"tangent"``: K_ff Δu_f = −(R_f + K_fp Δu_p) with the tangent at the last state, one more factorisation. A body on
  its yield surface is soft there for further flow and stiff for a release, and the tangent is that of the flow. So the
  law is evaluated a little way along the predicted direction, and as long as the stiffness of a cell changes, at most
  four times, the direction is computed again with the new one (``docs/foundations/prereg/SE10_release.md``);
* ``"boundary"``: the last displacement with the new prescribed values written in, the only start until 24 Dec 2026
  (then without line search). The whole increment sits in the elements next to the boundary, whose strain is larger by
  the number of elements along the part; on fine meshes and with quadratic tetrahedra the iteration does not come back
  from there (finding P04), even in an elastic step.

``line_search`` (default on) shortens a correction that does not decrease the norm of the residual (Armijo rule of the
shared Newton solver) and one that leaves the domain of the material. ``stability=True`` factorises the tangent at the
converged state once more and counts its negative eigenvalues (``StepResult.negative``): with one or more the
equilibrium is not stable for the given loads and prescribed displacements. Without it the iteration can converge to
such a state without a word. :meth:`HistoryProblem.advance` steps to a given time and halves a rejected step.

A material point that fails (return mapping) shortens the correction or rejects the step. Splitting the strain
increment of such a point is not implemented; the derivative by the old state that its consistent tangent needs is in
:mod:`toporlogy.core.update_derivative`.

2-D meshes are plane strain (the model's embedding), or plane stress for a law that says so with
``plane_stress = True``: one that is written for it (:class:`~toporlogy.core.ply_damage.LaminateDamage`), or any law of
three dimensions wrapped in :class:`~toporlogy.core.plane_stress.PlaneStress`. Dynamics are not here; gradients are in
:mod:`toporlogy.optimization.history_adjoint`.

**Snap-back.** :meth:`HistoryProblem.follow` takes the size of a proportional load as an unknown and prescribes a
displacement that keeps growing instead, for example the opening of a crack band
(:func:`~toporlogy.solvers.continuation.displacement_control`). Behind the largest load of a brittle part both the load
and the displacement of the grips go back, and no prescribed grip displacement can follow. An accepted point is one unit
of time. Where the chosen opening goes back as well, because the damage jumps to the next elements, there is no
equilibrium next to the last one, or Newton's method goes round in circles between points that load and unload. In a
test the grips move on slowly, the damage runs and the load drops. A law with a ``viscosity`` does the same here: the
displacement of the load, qᵀu, grows by 0.2 % and is held there, and the damage goes on in steps whose time grows from a
small part of the viscosity to a full unit, until the law holds again. No history of the law may more than double in
such a step and no face lose more than half of what holds it: with larger ones the implicit step can land in another
equilibrium, with cracks where nothing had reached its strength (``docs/foundations/prereg/FD_L03_layers.md``).
``FollowedPath.jumps`` lists the points where this happened. :meth:`HistoryProblem.beyond` does the same for the
conditions, the pressures and the large displacements of a whole part, by arc length
(``docs/foundations/prereg/FD_S04_beyond.md``).

Finite strain (ASM task FE-A slice; ``docs/foundations/prereg/ASM_FEA_finite_history.md``): a model with
``kinematics == "finite"`` and physical parameters (``physical = True``; the unit-modulus NeoHooke and SVK stay with
:mod:`toporlogy.fem.nonlinear`) is solved in the Total Lagrangian form of the constitutive contract — F = I + ∇_X u, the
model returns S (second Piola–Kirchhoff, Voigt) and ℂ = dS/dE, and

    f_int,e = ∫ Bᵀ S dV₀ ,   K_e = ∫ (Bᵀ ℂ B + Gᵀ S G) dV₀ ,

with B the non-linear strain matrix (δE = B δu, built from F) and the geometric term Gᵀ S G = (∇N S ∇Nᵀ) ⊗ I, written
explicitly (the material and geometric contributions are not taken twice). Dead loads only (no follower pressure);
``StepResult.stress`` is then S at the quadrature points and ``f_ext``/reactions are referential nodal forces. An
inadmissible deformation (det F ≤ 0 at a point) is a ``ConstitutiveFailure`` and rejects the step like any other.

**More than supports at nodes** (``docs/foundations/prereg/FD_T02_nonlinear_parts.md``). ``step(conditions=(T, masters,
u0))`` solves for the unknowns z of u = T z + u0, so that linear equations between displacements (a tie, a rigid face,
an oblique guide) hold in every iterate; T stays the same through a history, u0 may change. ``extra`` further unknowns
belong to no node (the motion of a rigid face) and ``added`` is a constant stiffness on all of them (springs).
``between`` is something else that carries forces between the nodes and has a state of its own, such as the faces
between the layers of a laminate (:class:`~toporlogy.fem.mesh.laminate_layers.SlidingFaces`): ``forces(u, dt)`` returns
the forces, their derivative and the new state, which :meth:`HistoryProblem.step` and :meth:`HistoryProblem.follow`
give back with ``keep(state)`` when a step is accepted.
``followers`` are pressures that stay normal to their faces while these turn and stretch, with their tangent, which is
not symmetric where the edge of the face is free. ``free_strain`` (points, dim or 3; or points, 3, 3) is what the
material does without a stress, such as thermal expansion: it is taken from the strain before a small-strain law sees
it, and with large strains the law sees F̂ = F (I + free strain)⁻¹. ``thin``: cells of walls and shells with strains of
their own (:mod:`toporlogy.fem.mesh.thin_history`). ``plane="axisymmetric"`` is a body of revolution with a small-strain
law.
With ``in_space = True`` plane strain is evaluated with the strains of three dimensions, so that every law tells the
stress across the plane. :class:`~toporlogy.fem.mesh.part_history.PartHistory` puts a whole model into these terms.

**Cells that can flow** (``docs/foundations/prereg/FD_S04_limit_loads.md``). A metal keeps its volume when it flows.
Cells that ask for this at more points than their displacements can serve never reach a limit load: quadrilaterals,
hexahedra, curved tetrahedra and every cell around an axis went past 1.3 times it as if there were none.
``dilatation="projected"`` replaces the change of volume in every cell by the nearest polynomial of one degree less than
the displacements (the mean dilatation or B̄ method); an array gives the degree of each cell, and -1 to those that stay
as they are. Plane stress does not need it, and triangles in plane strain and tetrahedra with straight sides have no
more points than a polynomial of that degree anyway.

The same with large strains (``docs/foundations/prereg/FD_M03_rubber.md``), for metals that flow and for rubber that
hardly changes its volume. The law sees F̄ = α F with α = (Θ/J)^{1/3}; J = det F, and Θ is the polynomial of the cell
that is nearest to J (:func:`~toporlogy.fem.mesh.kernels.mean_volume`). All follows from the energy ∫ W(F̄) dV₀: with
δα = α z·δu, z = (t − a)/3, a·δu = δJ/J and t·δu = δΘ/Θ, the strain is δĒ = α² (B δu + C z·δu), and the tangent has,
besides the terms of the full method, those of the second derivatives of ln α. In plane strain F̄₃₃ = α. There are no
further unknowns and the tangent of an elastic law stays symmetric; it is the mixed method with a pressure of the same
polynomials, solved cell by cell.

Newton's method alone needs many small steps then: a displacement that is right to first order changes the volume in
second order, and the bulk modulus makes a large force of that. So a step begins with rounds in which every cell has Θ
and its mean stress p as unknowns of their own, stationary points of ∫ W((Θ/J)^{1/3} F) + p (J − Θ) dV₀ that are gone
from the equations before these are solved; Θ follows the displacements linearly and is no longer thrown off. Newton's
method without them begins where they end, and only what it accepts counts.

Validity (``docs/foundations/prereg/SB2_validity.md``): after every step the largest rotation and strain of a
small-strain analysis are compared with the limits of :mod:`toporlogy.core.validity` (about 0.4° for a metal, 5 %
strain), and with ``validity`` any further range, for example that of a material card. What is outside is in
``StepResult.outside`` and is said once as a warning; the result is not touched. ``on_outside="stop"`` rejects the step
instead, ``"ignore"`` leaves the comparison out.
"""
from __future__ import annotations

import math
import time
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.constitutive import (ConstitutiveFailure, InadmissibleState, Kinematics, MaterialRequest,
                                         StateStore, TimeStep)
from toporlogy.core import tensor as T
from toporlogy.core.validity import (DEFAULT_STRAIN, Excess, SmallStrainWarning, ValidityWarning,
                                     effective_ranges, excess, point_values, rotation_limit)
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.linear import Factorization, smallest_ordered
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.mesh.reference import get
from toporlogy.solvers.continuation import (DENSE_UP_TO, ArcLengthSettings, ContinuationError, ContinuationPoint,
                                            arc_length, displacement_control, load_control)
from toporlogy.solvers.diagnostics import StepCost, TangentCheck, tangent_check
from toporlogy.solvers.newton import LinearSolveFailure, Linearization, NewtonSettings, StepRecord, newton
from toporlogy.solvers.ordering import MeshOrder

if TYPE_CHECKING:
    from toporlogy.fem.mesh.thin_history import ThinHistory

__all__ = ["STARTS", "FollowedPath", "HistoryPath", "HistoryProblem", "StepResult", "StepRejected", "Trial",
           "follower_loads", "pressure_at"]

STARTS = ("auto", "secant", "tangent", "boundary")
_OWN_VOLUMES, _OWN_ENOUGH, _OWN_WORSE = 12, 1e-7, 3.0       # rounds at most; of the largest force; of the last change
_SECANT_COS, _SECANT_MAX = 0.95, 5.0
_PROBES, _PROBE, _PROBE_CHANGE = 4, 1e-4, 1e-3            # at most; of the predicted step; of the trace of a cell
_ROUNDING = 8.0 * float(np.finfo(float).eps)                       # of |K| |u|: no iteration gets below it
_EVENT = 0.5                           # largest growth of a history in one step of an event, as a part of its new value


class StepRejected(ArithmeticError):
    """A time step that did not converge; nothing was committed. ``record``: the iteration that failed last; ``cost``:
    what the attempts took."""

    record: StepRecord | None = None
    cost: StepCost | None = None


@dataclass
class StepResult:
    u: np.ndarray                    # displacement (ndof,)
    stress: np.ndarray               # Voigt stress (ne, nq, k)
    reactions: np.ndarray            # f_int - f_ext at the prescribed DOFs
    iterations: int
    residual: float
    diagnostics: dict[str, np.ndarray] = field(default_factory=dict)
    start: str = "auto"              # first iterate that led to convergence
    record: StepRecord | None = None  # residual, correction and step length of every iteration
    cost: StepCost = field(default_factory=StepCost)
    negative: int | None = None      # negative eigenvalues of the tangent at the end (``stability=True``)
    outside: tuple[Excess, ...] = ()  # what left its range of validity (module notes)
    load: np.ndarray | None = None   # external nodal forces at the end, those of the followers included


@dataclass
class HistoryPath:
    """Steps of :meth:`HistoryProblem.advance`: ``ok`` when the end time was reached, ``t`` the last accepted time,
    ``results`` of the accepted steps with their end ``times``, a record of every attempt, the number of rejected
    attempts, the reason of the last rejection and the cost of all attempts."""

    ok: bool
    t: float
    times: list[float] = field(default_factory=list)
    results: list[StepResult] = field(default_factory=list)
    records: list[StepRecord] = field(default_factory=list)
    rejected: int = 0
    reason: str = ""
    cost: StepCost = field(default_factory=StepCost)


@dataclass
class FollowedPath:
    """Points of :meth:`HistoryProblem.follow`, the start included: load ``factor`` and ``control`` displacement;
    ``watched``: what ``watch`` returned at the points after the start."""

    ok: bool
    factor: np.ndarray = field(default_factory=lambda: np.zeros(0))
    control: np.ndarray = field(default_factory=lambda: np.zeros(0))
    rejected: int = 0
    reason: str = ""
    jumps: list[int] = field(default_factory=list)
    watched: list[Any] = field(default_factory=list)
    cost: StepCost = field(default_factory=StepCost)


@dataclass
class _Increment:
    """The last accepted step: its end displacement and load, their increments, the time step and the largest internal
    force at its end. ``stuck``: the last iteration from a secant did not converge."""

    u: np.ndarray
    f: np.ndarray
    du: np.ndarray
    df: np.ndarray
    dt: float
    fmax: float
    given: np.ndarray                                                                 # change of what was prescribed
    stuck: bool = False


class _Free:
    """The unknowns of a step are the displacements that are not prescribed; ``u`` has the prescribed values, ``pd``
    their numbers."""

    def __init__(self, free: np.ndarray, u: np.ndarray, pd: np.ndarray) -> None:
        self.free, self.u, self.pd, self.n = free, u, pd, len(free)

    def full(self, x: np.ndarray) -> np.ndarray:
        u = self.u.copy()
        u[self.free] = x
        return u

    def down(self, r: np.ndarray) -> np.ndarray:
        return np.asarray(r[self.free])

    def block(self, K: Any) -> Any:
        return K[self.free][:, self.free]

    def given(self, u0: np.ndarray) -> np.ndarray:
        """The change of what is prescribed against ``u0``."""
        return np.asarray(self.u[self.pd] - u0[self.pd])

    def push(self, K: Any, u0: np.ndarray) -> np.ndarray:
        """The forces on the unknowns of that change."""
        return np.asarray(K[self.free][:, self.pd] @ self.given(u0))

    def near(self, u0: np.ndarray, du: np.ndarray, part: float) -> np.ndarray:
        """``u0`` and a ``part`` of the way to u0 + du and the new prescribed values."""
        u = u0.copy()
        u[self.free] += part * du
        u[self.pd] += part * self.given(u0)
        return u


class _Through:
    """The unknowns of a step are z with u = T z + ``u0`` (module notes)."""

    def __init__(self, T: Any, masters: np.ndarray, u0: np.ndarray) -> None:
        self.T, self.free, self.u0, self.n = T, masters, u0, len(masters)
        self.down_ = T.T.tocsr()
        self.picks = T.nnz == self.n and bool((T.data == 1.0).all())                          # nothing but supports

    def full(self, x: np.ndarray) -> np.ndarray:
        return np.asarray(self.T @ x + self.u0)

    def down(self, r: np.ndarray) -> np.ndarray:
        return np.asarray(self.down_ @ r)

    def block(self, K: Any) -> Any:
        return K[self.free][:, self.free] if self.picks else same_both_ways(self.down_ @ (K @ self.T))

    def given(self, u0: np.ndarray) -> np.ndarray:
        return self.full(u0[self.free]) - u0

    def push(self, K: Any, u0: np.ndarray) -> np.ndarray:
        return self.down(K @ self.given(u0))

    def near(self, u0: np.ndarray, du: np.ndarray, part: float) -> np.ndarray:
        return np.asarray(u0 + part * (self.T @ du + self.given(u0)))


class _StepProblem:
    """Equilibrium of one time step on its unknowns, for :func:`toporlogy.solvers.newton.newton`."""

    def __init__(self, hp: HistoryProblem, step: TimeStep, f: np.ndarray, on: _Free | _Through, energy: bool,
                 cost: StepCost, tol: float = 1e-10, followers: Sequence[Any] = (), free_strain: Any = None) -> None:
        self.hp, self.step, self.f, self.on = hp, step, f, on
        self.energy, self.cost, self.tol, self.followers, self.free_strain = energy, cost, tol, followers, free_strain
        self.conservative = energy and bool(getattr(hp.model, "conservative", False)) and not followers and \
            free_strain is None and hp.added is None and hp.between is None
        self.scale = max(float(np.abs(f).max(initial=0.0)), hp.floor, 1e-300)

    def linearize(self, x: np.ndarray) -> Linearization:
        return self.at(self.on.full(x))

    def at(self, u: np.ndarray) -> Linearization:
        """Linearisation at a full displacement vector; the tangent stays as element matrices until it is solved."""
        t0 = time.perf_counter()
        hp = self.hp
        r = self._respond(u[:hp.ndof])
        t1 = time.perf_counter()
        fint, Ke = self._cells(r, u[:hp.ndof])
        r.tangent = None                                      # it is in the element matrices now
        self.cost.material_s += t1 - t0
        self.cost.element_s += time.perf_counter() - t1
        self.cost.evaluations += 1
        if hp.extra:
            fint = np.concatenate([fint, np.zeros(hp.extra)])
        if hp.added is not None:
            fint = fint + hp.added @ u
        beside = None
        if hp.between is not None:
            beside = hp.between.forces(u[:hp.ndof], self.step.dt)
            fint[:hp.ndof] += beside[0]
        f, turned = self.f, None
        if self.followers:
            push, turned = follower_loads(hp.mesh, u[:hp.ndof], self.followers, hp.thickness)
            f = f + np.concatenate([push, np.zeros(hp.extra)])
        res = fint - f
        pi = None
        if self.conservative and r.energy is not None:
            pi = float(np.sum(self.hp._dVs.reshape(-1) * r.energy)) - float(self.f @ u)
        return Linearization(self.on.down(res), Ke, 0.0, pi, (u, r, fint, res, turned, f, beside))

    def _respond(self, u: np.ndarray) -> Any:
        return self.hp._evaluate(u, self.step, energy=self.energy, free_strain=self.free_strain)

    def _cells(self, r: Any, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return self.hp._internal(r, u)

    def measure(self, lin: Linearization, x: np.ndarray) -> tuple[float, float]:
        # force scale: the largest internal force met in this step, not only the current one (an unloading step can end
        # stress-free, f_int → 0, and a relative test on that alone cannot pass; ASM FE-A run 1, A03)
        self.scale = max(self.scale, float(np.abs(lin.aux[2]).max()))
        worst = float(np.abs(lin.residual).max(initial=0.0))
        if worst <= self.tol * self.scale:
            return worst / self.scale, math.inf
        size = max(float(lin.matrix.max()), -float(lin.matrix.min())) * float(np.abs(lin.aux[0]).max())
        return worst / self.scale, worst / size if size > 0.0 else math.inf

    def assemble(self, lin: Linearization) -> Any:
        """The sparse tangent; the element matrices are given up."""
        t0 = time.perf_counter()
        hp = self.hp
        if hp.thin is not None:
            hp.thin.solved(lin.aux[0])
        K = hp.pattern.assemble(lin.matrix).tocsr()
        lin.matrix = None
        if lin.aux[4] is not None:
            K = K - lin.aux[4]
        if lin.aux[6] is not None:
            K = K + lin.aux[6][1]
        if hp.extra:
            K.resize((hp.n_total, hp.n_total))
        if hp.added is not None:
            K = K + hp.added
        if lin.aux[4] is not None or lin.aux[6] is not None or hp.added is not None:
            K = same_both_ways(K)
        self.cost.assembly_s += time.perf_counter() - t0
        return K

    def solve_with(self, K: Any, rhs: np.ndarray) -> np.ndarray:
        t0 = time.perf_counter()
        last = [K]
        del K                                                 # given up inside ``factorize``, before the factor is made
        try:
            f = self.hp.factorize(last.pop(), self.on.free) if isinstance(self.on, _Free) else \
                self.hp._on(last.pop(), self.on, self.hp.min_ordered)
            t1 = time.perf_counter()
            dx = f.solve(rhs)
        except RuntimeError as e:
            raise LinearSolveFailure(str(e)) from e
        self.cost.factorized(f.report, t1 - t0)
        self.cost.solve_s += time.perf_counter() - t1
        if not np.isfinite(dx).all():
            raise LinearSolveFailure("the solution is not finite")
        return dx

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        return self.solve_with(self.assemble(lin), rhs)


@dataclass
class Trial:
    """A step in equilibrium that is not taken yet: its end displacements ``u`` and what :meth:`HistoryProblem.accept`
    needs (``cost``: of finding it)."""

    step: TimeStep
    u: np.ndarray
    on: _Free | _Through
    prob: _StepProblem
    aux: tuple[Any, ...]
    energy: bool
    kind: str
    record: StepRecord
    cost: StepCost
    negative: int | None
    outside: tuple[Excess, ...]
    rounds: int
    given: np.ndarray | None                                                 # numbers of prescribed displacements
    stuck: bool = False


class _OwnVolumes(_StepProblem):
    """The same step with the change of volume Θ and the mean stress p of every cell as unknowns of their own
    (module notes): stationary points of ∫ W((Θ/J)^{1/3} F) + p (J − Θ) dV₀. They are gone from the equations before
    these are solved, and :meth:`move` gives them their part of the solution."""

    def begin(self, u: np.ndarray, x: np.ndarray) -> np.ndarray:
        """From the equilibrium ``u`` to the unknowns ``x``; the displacements there."""
        hp = self.hp
        soft = hp.softness()
        degree = np.broadcast_to(soft, (hp.ne,)) if np.ndim(soft) == 0 else soft
        self.pick = np.flatnonzero(degree >= 0)
        self.g = replace(kn.part_of(hp.geom, self.pick), dV=hp._dVs[self.pick])        # thickness and factors with it
        self.P = kn.volume_basis(self.g, self.g, degree[self.pick])
        self.PW, A = kn.volume_fit(self.g, degree[self.pick])
        self.inverse = np.linalg.inv(A)
        J = np.linalg.det(np.eye(hp.dim) + hp._full_grad(u[:hp.ndof], self.pick))
        self.theta = np.einsum("eij,ejq,eq->ei", self.inverse, self.PW, J)
        self.p: np.ndarray | None = None                                                         # what fits to theta
        self.energy = False
        self.at(u)
        there = self.on.full(x)
        self.move(there - u)
        return there

    def _volume(self) -> np.ndarray:
        return np.asarray(np.einsum("eqi,ei->eq", self.P, self.theta))

    def _respond(self, u: np.ndarray) -> Any:
        hp = self.hp
        H = hp.gradient(u)
        swell = self._volume()
        if not swell.min(initial=1.0) > 0.0:
            raise InadmissibleState("the change of volume of a cell is not positive")
        n = H.shape[-1]
        F = np.eye(n) + np.pad(hp._full_grad(u, self.pick), ((0, 0), (0, 0), (0, n - hp.dim), (0, n - hp.dim)))
        H[self.pick] = np.cbrt(swell / np.linalg.det(F))[..., None, None] * F - np.eye(n)
        return hp.respond(hp.model, H.reshape(-1, n, n), hp.store.committed, self.step)

    def _cells(self, r: Any, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        hp, pick = self.hp, self.pick
        S, C = r.stress.reshape(hp.ne, hp.nq, hp.k), r.tangent.reshape(hp.ne, hp.nq, hp.k, hp.k)
        nloc = hp.cell_dofs.shape[1]
        fe, Ke = np.zeros((hp.ne, nloc)), np.zeros((hp.ne, nloc, nloc))
        rest = np.setdiff1d(np.arange(hp.ne), pick)
        if len(rest):
            fe[rest], Ke[rest] = hp._projected_cells(rest, u, S[rest], C[rest])
        S, C, w, P, PW, theta = S[pick], C[pick], self.g.dV, self.P, self.PW, self._volume()
        q = hp._deformed(self.g, u[hp.cell_dofs[pick]])
        a2 = np.cbrt(theta / q.J) ** 2
        s0, v = np.einsum("eqk,eqk->eq", S, q.c), w * a2
        pi = a2 * s0 / (3.0 * theta)                                                     # mean stress of the law at Θ
        if self.p is None:
            self.p = np.einsum("eij,ejq,eq->ei", self.inverse, PW, pi)
        p = np.einsum("eqi,ei->eq", P, self.p)
        B = a2[..., None, None] * (q.B - q.c[..., None] * q.a[:, :, None, :] / 3.0)
        SB = np.einsum("eqk,eqkj->eqj", S, B)
        Ja = q.J[..., None] * q.a
        CB = np.einsum("eqkl,eqlj->eqkj", C, B)
        one = P / (3.0 * theta[..., None])
        # rows: displacements u, change of volume t; columns: u, t and the mean stress p; g: what is left over
        Cc = np.einsum("eqkl,eql->eqk", C, q.c)
        Kut = np.einsum("eqj,eqi,eq->eji", np.einsum("eqkj,eqk->eqj", B, Cc) * a2[..., None] + 2.0 * SB, one, w)
        Ktu = np.einsum("eqi,eqj,eq->eij", one, np.einsum("eqk,eqkj->eqj", q.c, CB) * a2[..., None] + 2.0 * SB, w)
        Ktt = np.einsum("eqi,eqj,eq->eij", one, one, w * (a2 ** 2 * np.einsum("eqk,eqk->eq", Cc, q.c) - a2 * s0))
        G = self.inverse @ (PW @ Ja)
        gp = np.einsum("eiq,eq->ei", PW, q.J - theta)
        gt = np.einsum("eiq,eq->ei", PW, pi - p)
        h = np.einsum("eij,ej->ei", self.inverse, gp)
        left = gt + np.einsum("eij,ej->ei", Ktt, h)
        fe[pick] = kn.bts(B, S, w) + np.einsum("eqj,eq->ej", Ja, w * p) + np.einsum("eji,ei->ej", Kut, h) + \
            np.einsum("eij,ei->ej", G, left)
        K = kn.btcb(B, C, w)
        hp._add_stress(K, self.g.dNdx, S, v)
        az = np.swapaxes(q.a * (-2.0 / 3.0 * w)[..., None], 1, 2) @ (SB + a2[..., None] * (s0[..., None] / 3.0) * q.a)
        K += az + np.swapaxes(az, 1, 2) + np.swapaxes(q.a * (2.0 / 9.0 * v * s0 + w * p * q.J)[..., None], 1, 2) @ q.a
        hp._add_turned(K, q.near, v * s0 / 3.0 - w * p * q.J)
        KG = Kut @ G
        Ke[pick] = K + KG + np.swapaxes(G, 1, 2) @ Ktu + np.swapaxes(G, 1, 2) @ Ktt @ G
        self.kept = G, h, Ktu, Ktt, gt
        return assemble_vector(hp.ndof, hp.cell_dofs, fe), Ke

    def move(self, du: np.ndarray) -> None:
        """Θ and p after the displacements have changed by ``du`` in the equations of the last linearisation."""
        G, h, Ktu, Ktt, gt = self.kept
        assert self.p is not None
        ue = du[self.hp.cell_dofs[self.pick]]
        dt = np.einsum("eij,ej->ei", G, ue) + h
        self.theta = self.theta + dt
        self.p = self.p + np.einsum("eij,ej->ei", self.inverse, np.einsum("eij,ej->ei", Ktu, ue) + np.einsum(
            "eij,ej->ei", Ktt, dt) + gt)


class _LoadPath:
    """Equilibrium under λ times one load, with everything else as it is, for
    :func:`toporlogy.solvers.continuation.arc_length`. The factor of the tangent at an accepted point serves the next
    predictor and counts the negative eigenvalues there."""

    def __init__(self, hp: HistoryProblem, on: _Through, f: np.ndarray, q: np.ndarray, followers: Sequence[Any],
                 pushes: Sequence[Any], free_strain: Any, dt: float, tol: float) -> None:
        self.hp, self.on, self.f, self.q, self.dt, self.tol = hp, on, f, q, dt, tol
        self.followers, self.pushes, self.free_strain = list(followers), list(pushes), free_strain
        self.cost, self.since = StepCost(), StepCost()                                     # of the path, of the step
        self.load = self._push(hp.u)
        self.last: Linearization | None = None
        self.watch: Callable[[float, float, StepResult], None] = lambda t, lam, r: None

    def in_units_of(self, size: float) -> None:
        """λ = 1 is ``size`` times the load from now on."""
        self.q, self.load = size * self.q, size * self.load
        self.pushes = [(facets, size * p) for facets, p in self.pushes]

    def _push(self, u: np.ndarray) -> np.ndarray:
        """Forces on the unknowns for λ = 1 on the body displaced by ``u``."""
        q, hp = self.q, self.hp
        if self.pushes:
            q = q + np.concatenate([follower_loads(hp.mesh, u[:hp.ndof], self.pushes, hp.thickness)[0],
                                    np.zeros(hp.extra)])
        return self.on.down(q)

    def _step(self) -> TimeStep:
        return TimeStep(self.hp.times[-1] if self.hp.times else 0.0, self.dt)

    def linearize(self, x: np.ndarray, lam: float) -> Linearization:
        pushes = [*self.followers, *((facets, lam * p) for facets, p in self.pushes)]
        by = _StepProblem(self.hp, self._step(), self.f + lam * self.q, self.on, True, self.since, self.tol, pushes,
                          self.free_strain)
        lin = by.linearize(x)
        size = max(float(lin.matrix.max()), -float(lin.matrix.min()))
        self.last = Linearization(lin.residual, None, size, None, {
            "lin": lin, "by": by, "load": self._push(lin.aux[0]) if self.pushes else self.load})
        return self.last

    def load_at(self, lin: Linearization) -> np.ndarray:
        return np.asarray(lin.aux["load"])

    def _factor(self, lin: Linearization) -> Factorization:
        a = lin.aux
        if "why" in a:
            raise LinearSolveFailure(a["why"])
        if "factor" not in a:
            K = a["by"].assemble(a["lin"])
            if self.on.n < DENSE_UP_TO:                                          # for a predictor where K is singular
                lin.matrix = self.on.block(K)
            t0 = time.perf_counter()
            try:
                a["factor"] = self.hp._on(K, self.on, 1)
            except RuntimeError as e:
                a["why"] = str(e)
                raise LinearSolveFailure(str(e)) from e
            self.since.factorized(a["factor"].report, time.perf_counter() - t0)
        out: Factorization = a["factor"]
        return out

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        f = self._factor(lin)
        t0 = time.perf_counter()
        x = np.asarray(f.solve(np.asarray(rhs, float)))
        self.since.solve_s += time.perf_counter() - t0
        if not np.isfinite(x).all():
            raise LinearSolveFailure("the solution is not finite")
        return x

    def accepted(self, x: np.ndarray, lam: float, rec: StepRecord) -> None:
        hp, lin, step = self.hp, self.last, self._step()
        assert lin is not None
        aux = lin.aux["lin"].aux
        try:
            negative = self._factor(lin).report.negative
        except LinearSolveFailure:
            negative = None
        outside = hp._outside(aux[0], aux[1], step)
        cost, self.since = self.since, StepCost()
        self.cost.add(cost)
        scale = float(np.linalg.norm(self.load))
        self.watch(step.t_next, lam, hp._accept(step, aux, self.on, True, "arc length", rec, scale, cost, negative,
                                                outside))


class _PathProblem:
    """Equilibrium under λ q on the free DOFs for :func:`toporlogy.solvers.continuation.displacement_control`."""

    def __init__(self, hp: HistoryProblem, q: np.ndarray, free: np.ndarray,
                 watch: Callable[[np.ndarray, float, Any], Any] | None) -> None:
        self.hp, self.q, self.free, self.watch, self.load = hp, q, free, watch, q[free]
        self.watched: list[Any] = []
        self.cost, self.n, self.dt = StepCost(), len(hp.times), 1.0
        self.last: Any = None
        self.event, self.grown = False, 0.0                                 # see refuses(); growth in the last step

    def full(self, x: np.ndarray) -> np.ndarray:
        u = self.hp.u.copy()
        u[self.free] = x
        return u

    def linearize(self, x: np.ndarray, lam: float) -> Linearization:
        t0 = time.perf_counter()
        u = self.full(x)
        r = self.hp._evaluate(u, TimeStep(float(self.n), self.dt))
        t1 = time.perf_counter()
        fint, Ke = self.hp._internal(r, u)
        beside = None if self.hp.between is None else self.hp.between.forces(u, self.dt)
        if beside is not None:
            fint = fint + beside[0]
        self.cost.material_s += t1 - t0
        self.cost.element_s += time.perf_counter() - t1
        self.cost.evaluations += 1
        self.last = (x, r, beside)
        return Linearization((fint - lam * self.q)[self.free], Ke, float(np.abs(Ke).max()), None, {"beside": beside})

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        if "factor" not in lin.aux:
            t0 = time.perf_counter()
            K = self.hp.pattern.assemble(lin.matrix).tocsr()
            lin.matrix = None
            if lin.aux["beside"] is not None:
                K = same_both_ways(K + lin.aux["beside"][1])
            t1 = time.perf_counter()
            self.cost.assembly_s += t1 - t0
            try:
                lin.aux["factor"] = self.hp.factorize(K, self.free)
            except RuntimeError as e:
                raise LinearSolveFailure(str(e)) from e
            self.cost.factorized(lin.aux["factor"].report, time.perf_counter() - t1)
        t0 = time.perf_counter()
        x = lin.aux["factor"].solve(np.asarray(rhs, float))
        self.cost.solve_s += time.perf_counter() - t0
        if not np.isfinite(x).all():
            raise LinearSolveFailure("the solution is not finite")
        return np.asarray(x)

    def refuses(self) -> str:
        """Why the last step, which is in equilibrium, is not taken: in an event nothing may change too much at once.
        With r = r₀ + β(φ − r₀) the history r has grown by the part (φ/r − 1) β/(1 − β) of itself, β/(1 − β) = Δt/η."""
        self.grown = 0.0
        if self.event:
            _, r, beside = self.last
            if "overstress" in r.diagnostics:
                self.grown = float(np.max(r.diagnostics["overstress"])) * self.dt / float(self.hp.model.viscosity)
            if beside is not None:
                self.grown = max(self.grown, self.hp.between.grown(beside[2]))
        return "the damage runs too far in one step" if self.grown > _EVENT else ""

    def commit(self, x: np.ndarray, lam: float) -> None:
        _, r, beside = self.last
        self.hp.store.set_trial(r.trial_state)
        self.hp.store.commit()
        if beside is not None:
            self.hp.between.keep(beside[2])
        self.hp.u = self.full(x)
        self.n += 1
        self.hp.times.append(float(self.n))
        if self.watch is not None:
            self.watched.append(self.watch(self.hp.u, lam, r))


def same_both_ways(A: Any) -> sp.csr_matrix:
    """``A`` with a place for a_ji wherever there is one for a_ij. Sums and products of sparse matrices leave out what
    is exactly zero, and then a symmetric matrix may lose one of two places: the factorisation of large systems and the
    count of negative eigenvalues need both."""
    q = sp.coo_matrix(A)
    data = np.concatenate([q.data, np.zeros(q.nnz)])
    out = sp.csr_matrix((data, (np.concatenate([q.row, q.col]), np.concatenate([q.col, q.row]))), shape=q.shape)
    out.sort_indices()
    return out


def follower_loads(mesh: Mesh, u: np.ndarray, followers: Sequence[tuple[np.ndarray, np.ndarray]],
                   thickness: float = 1.0, around: bool = False) -> tuple[np.ndarray, sp.csr_matrix]:
    """(nodal forces (ndof,), their derivative by u) of pressures on the faces as they are now: for every pair of facets
    (nf, 2) and pressures (nf, points) the force − p n da. A face with the coordinates ξ, η has n da = ∂x/∂ξ × ∂x/∂η
    dξ dη, which is a polynomial of the displacements, and so is its derivative. ``around``: the section of a body of
    revolution about y, whose faces are rings that grow with their radius."""
    dim, ndof = mesh.dim, mesh.dim * mesh.n_nodes
    face = get(mesh.ref.facet_element)
    f, rows, cols, vals = np.zeros(ndof), [], [], []
    for facets, p in followers:
        q = follower_rule(mesh)
        N, dN = face.shape(q.points), face.grad(q.points)                                      # (nq, nn[, dim − 1])
        nodes = mesh.facet_nodes(facets)
        x = mesh.points[nodes] + u.reshape(-1, dim)[nodes]
        g = np.einsum("fai,qaj->fqij", x, dN)                                               # tangents of the face now
        inside = mesh.cell_centroids()[np.asarray(facets)[:, 0]]
        X = np.einsum("fai,qaj->fqij", mesh.points[nodes], dN)
        n0 = _area_vector(X)
        side = np.sign(np.einsum("fqi,fqi->f", n0, (mesh.points[nodes].mean(axis=1) - inside)[:, None]))
        w = -(side[:, None] * np.asarray(p, float) * q.weights) * (thickness if dim == 2 else 1.0)
        first = 2.0 * np.pi * w
        if around:
            w = first * np.einsum("qa,fa->fq", N, x[:, :, 0])
        fe = np.einsum("fq,fqi,qa->fai", w, _area_vector(g), N)
        # d(n da) for a change δu_b,j: in space e_j ∂N_b/∂ξ × g_η + g_ξ × e_j ∂N_b/∂η, in the plane the turned tangent
        if dim == 3:
            E = np.eye(3)
            left = np.cross(E[None, None], g[:, :, None, :, 1])                             # (f, q, j, i): e_j × g_η
            right = np.cross(g[:, :, None, :, 0], E[None, None])                                            # g_ξ × e_j
            ke = np.einsum("fq,qa,qb,fqji->faibj", w, N, dN[..., 0], left) + \
                np.einsum("fq,qa,qb,fqji->faibj", w, N, dN[..., 1], right)
        else:
            turn = np.array([[0.0, -1.0], [1.0, 0.0]])                                      # n = (t_y, −t_x), by (j, i)
            ke = np.einsum("fq,qa,qb,ji->faibj", w, N, dN[..., 0], turn)
            if around:
                ke[..., 0] += np.einsum("fq,fqi,qa,qb->faib", first, _area_vector(g), N, N)
        dofs = (dim * nodes[:, :, None] + np.arange(dim)).reshape(len(nodes), -1)
        np.add.at(f, dofs.ravel(), fe.ravel())
        m = dofs.shape[1]
        rows.append(np.repeat(dofs, m, axis=1).ravel())
        cols.append(np.tile(dofs, (1, m)).ravel())
        vals.append(ke.reshape(len(nodes), -1).ravel())
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof))
    return f, K


def follower_rule(mesh: Mesh) -> Any:
    """The rule of the faces for :func:`follower_loads`."""
    face = get(mesh.ref.facet_element)
    return rule(face.cell, 2 * face.degree + 2)


def pressure_at(mesh: Mesh, facets: np.ndarray, value: Any) -> np.ndarray:
    """(nf, points) of a pressure, a number or a function of the points, for :func:`follower_loads`: a pressure keeps
    the value of the place where its face was."""
    N = get(mesh.ref.facet_element).shape(follower_rule(mesh).points)
    x = np.einsum("qa,fai->fqi", N, mesh.points[mesh.facet_nodes(facets)])
    p = np.asarray(value(x.reshape(-1, mesh.dim)) if callable(value) else value, float).reshape(-1)
    return np.broadcast_to(p, (x.shape[0] * x.shape[1],)).reshape(x.shape[:2])


def _as_tensors(free: Any, n: int) -> np.ndarray:
    """Free strains (n, 2 or 3) along the axes or (n, 3, 3) as (n, 3, 3)."""
    v = np.asarray(free, float)
    if v.ndim > 2 and v.shape[-2:] == (3, 3) and v.size == 9 * n:
        return v.reshape(n, 3, 3)
    if v.ndim < 2 or v.shape[-1] not in (2, 3) or v.size != n * v.shape[-1]:
        raise ValueError(f"free strains of {n} points: ({n}, 3) along the axes or ({n}, 3, 3) as tensors, got an array "
                         f"of shape {v.shape}")
    v, out = v.reshape(n, -1), np.zeros((n, 3, 3))
    out[:, range(v.shape[1]), range(v.shape[1])] = v
    return out


def _on_the_whole(r: Any, back: np.ndarray, volume: np.ndarray, across: np.ndarray) -> None:
    """The answer ``r`` of a law to F̂ = F F*⁻¹ as that to F, for the undeformed body: S = J* F*⁻¹ Ŝ F*⁻ᵀ and so on.
    ``back`` (n, d, d): F*⁻¹, ``volume``: J*, ``across``: F*₃₃, for a law of plane stress."""
    pairs = T.voigt_pairs(back.shape[1])
    turn = np.empty((len(back), len(pairs), len(pairs)))
    for a, (i, j) in enumerate(pairs):
        for b, (k, m) in enumerate(pairs):
            turn[:, a, b] = back[:, i, k] * back[:, j, m] + (back[:, i, m] * back[:, j, k] if k != m else 0.0)
    r.stress = volume[:, None] * np.einsum("nab,nb->na", turn, r.stress)
    if r.tangent is not None:
        r.tangent = volume[:, None, None] * (turn @ r.tangent @ np.swapaxes(turn, 1, 2))
    for name in ("energy", "dissipation"):
        if getattr(r, name, None) is not None:
            setattr(r, name, volume * getattr(r, name))
        if name in r.diagnostics:
            r.diagnostics[name] = volume * r.diagnostics[name]
    if "thickness_strain" in r.diagnostics:
        r.diagnostics["thickness_strain"] = across * (1.0 + r.diagnostics["thickness_strain"]) - 1.0


def _area_vector(g: np.ndarray) -> np.ndarray:
    """n da / dξ dη (…, dim) from the tangents (…, dim, dim − 1) of a face."""
    if g.shape[-2] == 3:
        return np.asarray(np.cross(g[..., 0], g[..., 1]))
    return np.stack([g[..., 1, 0], -g[..., 0, 0]], axis=-1)


@dataclass
class _Deformed:
    """Of m deformed cells at their points: J = det F, the gradients of the shape functions in the deformed cell (…, nn,
    d) and as δJ/J (…, nloc), the matrices of δE and the tensor C = Fᵀ F in the components of a strain."""

    J: np.ndarray
    near: np.ndarray
    a: np.ndarray
    B: np.ndarray
    c: np.ndarray


class HistoryProblem:
    """Small-strain solid with a history material on ``mesh`` (module notes). ``degree`` of the quadrature rule, or the
    rule itself. ``solver``: direct solver of the tangent
    systems, one of :data:`toporlogy.fem.mesh.linear.SOLVERS`. ``validity``: ranges in SI units by the names of
    :data:`toporlogy.core.validity.QUANTITIES`, or an object with such ``ranges`` (the validity box of a material card),
    beside the default limits of a small-strain law; ``on_outside`` warn | stop | ignore. ``scale``: module notes."""

    def __init__(self, mesh: Mesh, model: Any, thickness: float = 1.0, plane: str = "strain",
                 degree: int | QuadratureRule | None = None, solver: str = "auto", validity: Any = None,
                 on_outside: str = "warn", scale: Any = None, dilatation: str = "full") -> None:
        kin = getattr(model, "kinematics", None)
        if not (kin == "small" or (kin == "finite" and getattr(model, "physical", False))):
            raise ValueError("HistoryProblem: small-strain models, or finite-strain models in physical units "
                             "(physical = True); the unit-modulus finite laws (NeoHooke, SVK) belong to "
                             "toporlogy.fem.nonlinear")
        if not callable(getattr(model, "evaluate", None)) or not hasattr(model, "state_fields"):
            raise ValueError("HistoryProblem: the model must implement the constitutive contract (evaluate, "
                             "state_fields, initial_state)")
        self.around = plane == "axisymmetric"
        if self.around and (mesh.dim != 2 or kin != "small" or thickness != 1.0 or getattr(model, "plane_stress",
                                                                                           False)):
            raise ValueError("HistoryProblem: a body of revolution is a plane mesh without a thickness and takes a "
                             "small-strain law of three dimensions")
        if mesh.dim == 2 and plane != "strain" and not self.around and \
                not (plane == "stress" and getattr(model, "plane_stress", False)):
            raise ValueError("HistoryProblem: 2-D meshes are plane strain only, except for a law of plane stress; "
                             "toporlogy.core.plane_stress.PlaneStress(law) makes one from a law of three dimensions")
        if mesh.dim == 2 and plane == "strain" and getattr(model, "plane_stress", False):
            raise ValueError(f"HistoryProblem: {model.name} is a law for plane stress only (plane='stress')")
        if mesh.dim == 3 and thickness != 1.0:
            raise ValueError("thickness applies to 2-D meshes only")
        if on_outside not in ("warn", "stop", "ignore"):
            raise ValueError(f"on_outside: warn | stop | ignore, got {on_outside!r}")
        self.mesh, self.model = mesh, model
        self.measure = str(model.kinematics)
        given: Mapping[str, tuple[float, float]] = getattr(validity, "ranges", validity) or {}
        default = {"rotation": (0.0, rotation_limit(model)), "strain": (0.0, DEFAULT_STRAIN)} if kin == "small" else {}
        self.validity, self.on_outside = effective_ranges({**default, **given}), on_outside
        self.within: list[tuple[str, np.ndarray, dict[str, tuple[float, float]], str]] = []           # see limit()
        self._said: set[str] = set()                                       # quantities already warned about
        self.dim = int(mesh.dim)
        low = mesh.ref.degree - 1
        if isinstance(dilatation, str):
            if dilatation not in ("full", "projected"):
                raise ValueError(f"dilatation: full | projected, or a degree per cell, got {dilatation!r}")
            wanted = np.full(mesh.n_cells, low if dilatation == "projected" else -1)
        else:
            wanted = np.array(dilatation, np.int64)
            if wanted.shape != (mesh.n_cells,) or wanted.min() < -1 or wanted.max() > low:
                raise ValueError(f"dilatation: for each of the {mesh.n_cells} cells -1 (as it is) or a degree up to "
                                 f"{low}")
        if (wanted >= 0).any() and self.dim == 2 and plane == "stress":
            raise ValueError("the change of volume is projected in space, in plane strain and around an axis")
        self.plane = "3d" if self.dim == 3 or self.around else plane
        self.thickness = float(thickness)
        if isinstance(degree, QuadratureRule):
            points = degree
        else:
            points = kn.cell_rule(mesh.ref, mesh.cell_points(), self.around) if degree is None else \
                rule(mesh.ref.cell, degree)
        self.geom = kn.geometry(mesh.ref, mesh.cell_points(), points)
        if self.around:
            kn.check_beside_axis(mesh.cell_points())
            self.geom = kn.all_around(self.geom)
        if self.geom.dV.shape[1] == math.comb(low + self.dim, self.dim) and not self.around:
            wanted[wanted == low] = -1                      # any values at so few points are such a polynomial already
        self.soft: int | np.ndarray | None = None if wanted.max() < 0 else wanted if np.ptp(wanted) else int(wanted[0])
        self.k = 6 if self.dim == 3 else 4 if self.around or self.soft is not None else 3
        self.dV = self.geom.dV * (self.thickness if self.dim == 2 else 1.0)
        self.cell_dofs = mesh.cell_dofs(self.dim)
        self.ndof = mesh.n_nodes * self.dim
        self.ne, self.nq = self.dV.shape
        self.extra, self.added, self.in_space = 0, None, False                      # module notes; set by the caller
        self.thin: ThinHistory | None = None                                              # the same: walls and shells
        self.between: Any = None                                                    # the same: faces between layers
        self.floor = 0.0                                 # forces of the cells that cancel where no load is: a scale
        self.pattern = Pattern(self.cell_dofs, (self.ndof, self.ndof))
        self.min_ordered = smallest_ordered(solver)
        self.order = MeshOrder(mesh.points, self.dim)
        self.restart(scale)

    def restart(self, scale: Any = None) -> None:
        """Back to the undeformed body at time zero with the factors ``scale`` per cell (None: 1). Mesh, elimination
        order and sparsity pattern are kept, so a design loop does not pay for them again."""
        w = np.ones(self.ne) if scale is None else np.array(scale, float).reshape(-1)
        if w.shape != (self.ne,) or not (np.isfinite(w).all() and w.min(initial=1.0) > 0.0):
            raise ValueError(f"scale: {self.ne} finite numbers > 0, one per cell")
        self.scale = w
        self._dVs = self.dV if scale is None else self.dV * w[:, None]
        self.store = StateStore(self.model, self.ne * self.nq)
        if self.thin is not None:
            self.thin.reset()
        if self.between is not None:
            self.between.reset()
        self.u = np.zeros(self.n_total)
        self.times: list[float] = []
        self.n_rejected = 0
        self.cost = StepCost()                                             # of all steps, rejected ones included
        self._last: _Increment | None = None

    @property
    def n_total(self) -> int:
        """Displacements of the nodes and the further unknowns."""
        return self.ndof + self.extra

    # ------------------------------------------------------------------ kinematics
    def softness(self, cells: Any = slice(None)) -> Any:
        """The degree of the change of volume of ``cells``: one number, or one per cell (-1: as it is)."""
        return self.soft[cells] if isinstance(self.soft, np.ndarray) else self.soft

    def _strain_matrix(self, cells: slice = slice(None)) -> np.ndarray:
        g = kn.part_of(self.geom, cells)
        if self.soft is None:
            return kn.ring_strain_matrix(g) if self.around else kn.strain_matrix(g.dNdx)
        return self._soft_strain_matrix(g, g, self.softness(cells))

    def _soft_strain_matrix(self, g: kn.Geometry, own: kn.Geometry, soft: Any) -> np.ndarray:
        """Strain matrices at the points of ``g`` with the change of volume of each cell replaced by its projection to
        polynomials of the degree ``soft``, taken at the points of ``own`` (module notes). In plane strain with a third
        row, the strain across the plane."""
        def rows(q: kn.Geometry) -> np.ndarray:
            if self.around:
                return kn.ring_strain_matrix(q)
            B = kn.strain_matrix(q.dNdx)
            return B if self.dim == 3 else np.insert(B, 2, 0.0, axis=2)

        if g is own:
            return kn.soft_strains(rows(own), own, soft, 3)
        return kn.soft_strains(rows(own), own, soft, 3, g, rows(g))

    @property
    def B(self) -> np.ndarray:
        """Strain matrices (ne, nq, k, nloc) of all points. Not stored: the largest array of the problem after the
        factor; the solver builds it cell block by cell block (one per cent of the time of an iteration)."""
        return self._strain_matrix()

    def _cell_blocks(self) -> list[slice]:
        return kn.cell_blocks(self.ne, 8 * self.nq * self.k * self.cell_dofs.shape[1])

    def _grad(self, u: np.ndarray) -> np.ndarray:
        """Symmetric small-strain tensors as displacement gradients (n_points, dim, dim) (sym part only)."""
        e = np.empty((self.ne, self.nq, self.k))
        for s in self._cell_blocks():
            e[s] = np.einsum("eqkj,ej->eqk", self._strain_matrix(s), u[self.cell_dofs[s]])
        return self._as_gradient(e.reshape(-1, self.k))

    def _as_gradient(self, eps: np.ndarray) -> np.ndarray:
        """Voigt strains (n, k) as symmetric displacement gradients (n, dim, dim); four of them (xx, yy, zz, xy) in
        space."""
        if self.k == 4:
            H = np.zeros((len(eps), 3, 3))
            H[:, 0, 0], H[:, 1, 1], H[:, 2, 2] = eps[:, 0], eps[:, 1], eps[:, 2]
            H[:, 0, 1] = H[:, 1, 0] = 0.5 * eps[:, 3]
            return H
        H = np.zeros((len(eps), self.dim, self.dim))
        if self.dim == 2:
            H[:, 0, 0], H[:, 1, 1] = eps[:, 0], eps[:, 1]
            H[:, 0, 1] = H[:, 1, 0] = 0.5 * eps[:, 2]
        else:
            for a in range(3):
                H[:, a, a] = eps[:, a]
            for v, (i, j) in zip((3, 4, 5), ((1, 2), (0, 2), (0, 1)), strict=True):
                H[:, i, j] = H[:, j, i] = 0.5 * eps[:, v]
        return H

    def _full_grad(self, u: np.ndarray, cells: Any = slice(None)) -> np.ndarray:
        """Displacement gradients ∂u/∂X (ne, nq, dim, dim) of the ``cells``; of a body of revolution (ne, nq, 3, 3)
        with the strain u/x around the axis."""
        dofs = self.cell_dofs[cells]
        U = u[dofs].reshape(len(dofs), -1, self.dim)
        H = np.einsum("eni,eqnj->eqij", U, self.geom.dNdx[cells])
        if self.around:
            H = np.pad(H, ((0, 0), (0, 0), (0, 1), (0, 1)))
            H[..., 2, 2] = (U[:, :, 0] @ self.geom.N.T) / self.geom.x[cells][..., 0]
        return H

    def gradient(self, u: np.ndarray, cells: Any = slice(None), g: kn.Geometry | None = None,
                 alpha: np.ndarray | None = None) -> np.ndarray:
        """The displacement gradients (cells, points, n, n) that a law of large strains sees, at its points or those of
        ``g``: F̄ − I if the change of volume is projected (module notes; n = 3 in plane strain, too), else ∂u/∂X. Thin
        cells: :meth:`~toporlogy.fem.mesh.thin_history.ThinHistory.gradient`, with their ``alpha``."""
        H = self._plain_gradient(u, cells, g)
        if self.thin is not None:
            row = np.full(self.ne, -1)
            row[self.thin.cells] = self.thin.every
            row = row[cells]
            pick = np.flatnonzero(row >= 0)
            if len(pick):
                H[pick] = self.thin.gradient(self, u, row[pick], (self.geom if g is None else g).rule.points, alpha)
        return H

    def _plain_gradient(self, u: np.ndarray, cells: Any = slice(None), g: kn.Geometry | None = None) -> np.ndarray:
        """:meth:`gradient` without a look at thin cells."""
        if g is None and self.soft is None:
            return self._full_grad(u, cells)
        own = kn.part_of(self.geom, cells)
        U = u[self.cell_dofs[cells]].reshape(len(own.dV), -1, self.dim)
        g = own if g is None else g
        H = np.einsum("eni,eqnj->eqij", U, g.dNdx)
        if self.soft is None:
            return np.asarray(H)
        F = np.eye(self.dim) + H
        there = F if g is own else np.eye(self.dim) + np.einsum("eni,eqnj->eqij", U, own.dNdx)
        J, at_own = np.linalg.det(F), np.linalg.det(there)
        if not (np.isfinite(at_own).all() and at_own.min() > 0.0 and J.min() > 0.0):
            raise InadmissibleState("a cell is turned inside out (det F <= 0)")
        swell = kn.mean_volume(at_own[..., None], own, self.softness(cells), None if g is own else g,
                               J[..., None])[..., 0]
        if not swell.min() > 0.0:
            raise InadmissibleState("the change of volume of a cell is not positive (det F <= 0)")
        out = np.zeros((*J.shape, 3, 3))
        out[..., :self.dim, :self.dim] = F
        if self.dim == 2:
            out[..., 2, 2] = 1.0
        return np.asarray(np.cbrt(swell / J)[..., None, None] * out - np.eye(3))

    def _evaluate(self, u: np.ndarray, step: TimeStep, energy: bool = False, free_strain: Any = None) -> Any:
        if self.measure == "finite":
            H = self._plain_gradient(u[:self.ndof])
            n = H.shape[-1]
        else:
            H = self._grad(u)
            n = H.shape[-1]
            H = H.reshape(self.ne, self.nq, n, n)
        if self.thin is not None:
            return self.thin.respond(self, u, H, step, energy, free_strain)
        return self.respond(self.model, H.reshape(-1, n, n), self.store.committed, step, energy, free_strain)

    def respond(self, model: Any, H: np.ndarray, committed: Mapping[str, np.ndarray], step: TimeStep,
                energy: bool = False, free_strain: Any = None) -> Any:
        """What a law makes of the displacement gradients ``H`` (n, dim, dim) and the state ``committed`` of n points,
        in the components of this mesh. ``free_strain`` (n, 3) along x, y and z, or (n, 3, 3): what the material does
        without a stress. Large strains: F = F̂ (I + free strain), the law sees F̂."""
        kin, pick, back, free = self.seen(H, free_strain)
        r = model.evaluate(kin, None, committed, MaterialRequest(step=step, energy=energy))
        if back is not None and free is not None:
            d = kin.grad.shape[1]
            _on_the_whole(r, back[:, :d, :d], 1.0 / np.linalg.det(back), 1.0 / back[:, 2, 2])
        if pick is not None:
            if not self.around:
                r.diagnostics["S_zz" if self.measure == "finite" else "sigma_zz"] = np.array(r.stress[:, 2])
            r.stress = np.asarray(r.stress[:, pick])
            r.tangent = None if r.tangent is None else np.asarray(r.tangent[:, pick[:, None], pick])
        return r

    def seen(self, H: np.ndarray, free_strain: Any = None
             ) -> tuple[Kinematics, np.ndarray | None, np.ndarray | None, np.ndarray | None]:
        """What a law gets for the displacement gradients ``H``; which of its six components the mesh has (None: all
        that it returns); of large strains F*⁻¹; the free strains as tensors."""
        plane = self.plane
        if plane == "strain" and H.shape[1] == 3:                                          # all strains are there
            plane = "3d"
        elif plane == "strain" and (self.in_space or free_strain is not None):              # held across the plane
            wide = np.zeros((len(H), 3, 3))
            wide[:, :2, :2] = H
            H, plane = wide, "3d"
        free, back = None if free_strain is None else _as_tensors(free_strain, len(H)), None
        d = H.shape[1]
        if free is not None and self.measure == "small":
            H = H - free[:, :d, :d]
        elif free is not None:
            less = -free @ np.linalg.inv(np.eye(3) + free)                                                # F*⁻¹ − I
            back = np.eye(3) + less
            H = H @ back[:, :d, :d] + less[:, :d, :d]                              # F F*⁻¹ − I without a loss of digits
        pick = None if plane == self.plane and not self.around else np.array([0, 1, 2, 5] if self.k == 4 else [0, 1, 5])
        return Kinematics(H, self.measure, plane), pick, back, free

    def _nonlinear_B(self, F: np.ndarray, dN: np.ndarray) -> np.ndarray:
        """δE = B δu (Voigt, engineering shear) at the deformation gradients F (m, nq, dim, dim) of m cells with shape
        gradients dN (m, nq, nn, dim): (m, nq, k, nloc)."""
        m, nq, nn, dim = dN.shape
        B = np.zeros((m, nq, self.k, nn, dim))
        for v, (j, k) in enumerate(T.voigt_pairs(dim)):
            B[:, :, v] = dN[:, :, :, k, None] * F[:, :, None, :, j]
            if j != k:
                B[:, :, v] += dN[:, :, :, j, None] * F[:, :, None, :, k]
        return B.reshape(m, nq, self.k, nn * dim)

    def _internal(self, r: Any, u: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Internal force (ndof,) and element tangents (ne, nloc, nloc) of the material response ``r`` at ``u``."""
        sig = r.stress.reshape(self.ne, self.nq, self.k)
        C = r.tangent.reshape(self.ne, self.nq, self.k, self.k)
        nloc = self.cell_dofs.shape[1]
        fe, Ke = np.empty((self.ne, nloc)), np.empty((self.ne, nloc, nloc))
        u = self.u if u is None else u
        blocks: Sequence[Any] = self._cell_blocks()
        if self.thin is not None:
            self.thin.forces(self, u, sig, C, fe, Ke)
            rest = np.setdiff1d(np.arange(self.ne), self.thin.cells)
            blocks = np.array_split(rest, max(1, -(-len(rest) // blocks[0].stop))) if len(rest) else []
        for s in blocks:
            fe[s], Ke[s] = self._cells(s, u, sig[s], C[s])
        return assemble_vector(self.ndof, self.cell_dofs, fe), Ke

    def _cells(self, s: Any, u: np.ndarray, sig: np.ndarray, C: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Forces (m, nloc) and tangents (m, nloc, nloc) of the cells ``s`` for the stresses ``sig`` and stiffnesses
        ``C`` at their points."""
        w = self._dVs[s]
        if self.measure == "small":
            B = self._strain_matrix(s)
            return kn.bts(B, sig, w), kn.btcb(B, C, w)
        if self.soft is not None:
            return self._projected_cells(s, u, sig, C)
        dN, d = self.geom.dNdx[s], self.dim                                                    # (m, nq, nn, dim)
        S = np.zeros((*sig.shape[:2], d, d))
        for v, (j, k) in enumerate(T.voigt_pairs(d)):
            S[..., j, k] = S[..., k, j] = sig[..., v]
        B = self._nonlinear_B(np.eye(d) + self._full_grad(u, s), dN)                               # B(F) is not kept
        fe, Ke = kn.bts(B, sig, w), kn.btcb(B, C, w)
        Kg = kn.btcb(np.ascontiguousarray(dN.transpose(0, 1, 3, 2)), S, w)                 # ∇N S ∇Nᵀ (m, nn, nn)
        K4 = Ke.reshape(-1, dN.shape[2], d, dN.shape[2], d)
        for i in range(d):
            K4[:, :, i, :, i] += Kg
        return fe, Ke

    def _deformed(self, g: kn.Geometry, ue: np.ndarray) -> _Deformed:
        """What the cells ``g`` with the displacements ``ue`` (m, nloc) need for their forces and tangents."""
        d, dN = self.dim, g.dNdx
        m, nq, nn, _ = dN.shape
        F = np.eye(d) + np.einsum("eni,eqnj->eqij", ue.reshape(m, nn, d), dN)
        near = np.einsum("eqnj,eqji->eqni", dN, np.linalg.inv(F))                      # gradients in the deformed cell
        full = np.einsum("eqki,eqkj->eqij", F, F)
        B, c = np.zeros((m, nq, self.k, nn * d)), np.zeros((m, nq, self.k))
        for v, (i, j) in zip(self._in_space_of_plane(), T.voigt_pairs(d), strict=True):
            row = dN[..., j, None] * F[:, :, None, :, i]
            if i != j:
                row = row + dN[..., i, None] * F[:, :, None, :, j]
            B[:, :, v] = row.reshape(m, nq, -1)
            c[..., v] = (1.0 if i == j else 2.0) * full[..., i, j]
        if d == 2:
            c[..., 2] = 1.0
        return _Deformed(np.linalg.det(F), near, near.reshape(m, nq, nn * d), B, c)

    def _in_space_of_plane(self) -> Sequence[int]:
        """Where the strains of the mesh are among the ``k`` that a law of large strains is asked with."""
        return range(self.k) if self.dim == 3 else (0, 1, 3)

    def _add_stress(self, K: np.ndarray, dN: np.ndarray, S: np.ndarray, v: np.ndarray) -> None:
        """K += ∫ (∇N S ∇Nᵀ) ⊗ I with the weights ``v``."""
        m, nq, nn, d = dN.shape
        stress = np.zeros((m, nq, d, d))
        for q, (i, j) in zip(self._in_space_of_plane(), T.voigt_pairs(d), strict=True):
            stress[..., i, j] = stress[..., j, i] = S[..., q]
        Kg = kn.btcb(np.ascontiguousarray(dN.transpose(0, 1, 3, 2)), stress, v)
        K4 = K.reshape(m, nn, d, nn, d)
        for i in range(d):
            K4[:, :, i, :, i] += Kg

    @staticmethod
    def _add_turned(K: np.ndarray, near: np.ndarray, v: np.ndarray) -> None:
        """K −= ∫ v ∂²ln J/∂u², which is −Σ g_b[j] g_c[i] for the unknowns (b, i) and (c, j)."""
        m, nq, nn, d = near.shape
        flat = near.reshape(m, nq, nn * d)
        two = np.swapaxes(flat * v[..., None], 1, 2) @ flat
        K.reshape(m, nn, d, nn, d)[...] += np.swapaxes(two.reshape(m, nn, d, nn, d), 2, 4)

    def _projected_cells(self, cells: Any, u: np.ndarray, S: np.ndarray, C: np.ndarray
                         ) -> tuple[np.ndarray, np.ndarray]:
        """Forces (m, nloc) and tangents (m, nloc, nloc) of large strains with a projected change of volume (module
        notes); ``S`` (m, nq, k) and ``C`` (m, nq, k, k) are what the law says at F̄."""
        g, soft = kn.part_of(self.geom, cells), self.softness(cells)
        q = self._deformed(g, u[self.cell_dofs[cells]])
        swell = kn.mean_volume(q.J[..., None], g, soft)[..., 0]
        t = kn.mean_volume(q.J[..., None] * q.a, g, soft) / swell[..., None]                                    # δΘ / Θ
        z = (t - q.a) / 3.0
        a2 = np.cbrt(swell / q.J) ** 2
        w = self._dVs[cells]
        v = w * a2                                                                                    # weights of α² dV
        inside = v * np.einsum("eqk,eqk->eq", S, q.c)                                                      # α² S : C dV
        Bbar = a2[..., None, None] * (q.B + q.c[..., None] * z[:, :, None, :])
        fe, K = kn.bts(Bbar, S, w), kn.btcb(Bbar, C, w)
        self._add_stress(K, g.dNdx, S, v)
        zb = np.swapaxes(z * (2.0 * v)[..., None], 1, 2) @ np.einsum("eqk,eqkj->eqj", S, q.B)
        K += zb + np.swapaxes(zb, 1, 2) + np.swapaxes(z * (2.0 * inside)[..., None], 1, 2) @ z
        K -= np.swapaxes(t * (inside / 3.0)[..., None], 1, 2) @ t
        back = q.J * kn.mean_volume_back((inside / (3.0 * swell))[..., None], g, soft)[..., 0]
        K += np.swapaxes(q.a * back[..., None], 1, 2) @ q.a
        self._add_turned(K, q.near, inside / 3.0 - back)
        return fe, K

    def linearize(self, u: np.ndarray, step: TimeStep) -> tuple[np.ndarray, Any]:
        """Internal force f_int (ndof,) and tangent (sparse CSR) at displacement ``u`` from the committed state; nothing
        is committed (used for tangent and convergence checks)."""
        u = np.asarray(u, float).reshape(self.ndof)
        fint, Ke = self._internal(self._evaluate(u, step), u)
        K = self.pattern.assemble(Ke).tocsr()
        if self.between is not None:
            f, more, _ = self.between.forces(u, step.dt)
            return fint + f, sp.csr_matrix(K + more)
        return fint, K

    def factorize(self, K: Any, free: np.ndarray) -> Factorization:
        """Factorisation of the block of the global tangent ``K`` on the DOFs ``free``."""
        A = K[free][:, free]
        del K
        return Factorization(A, "general", order=self.order, unknowns=free, min_size=self.min_ordered)

    def _on(self, K: Any, on: _Free | _Through, least: int) -> Factorization:
        """The same on the unknowns ``on``; the elimination order of the mesh knows its nodes only."""
        A = on.block(K)
        del K
        if on.free.max(initial=0) >= self.ndof:
            return Factorization(A, "general", min_size=least)
        return Factorization(A, "general", order=self.order, unknowns=on.free, min_size=least)

    def integrate(self, values: np.ndarray) -> float:
        """∫ of a point field (ne · nq values) over the undeformed body (thickness included)."""
        return float(np.sum(self.dV.reshape(-1) * np.asarray(values, float).reshape(-1)))

    def tangent_check(self, u: np.ndarray, step: TimeStep, directions: int = 3) -> TangentCheck:
        """The tangent at ``u`` against central differences of the internal force
        (:func:`toporlogy.solvers.diagnostics.tangent_check`); nothing is committed."""
        f, K = self.linearize(u, step)
        return tangent_check(lambda x: self.linearize(x, step)[0], K, np.asarray(u, float).reshape(self.ndof),
                             directions)

    # ------------------------------------------------------------------ validity
    def _full_stress(self, r: Any) -> np.ndarray:
        """Stress tensors (n, 3, 3) of a response, with the out-of-plane component of plane strain."""
        if self.dim == 3:
            return np.asarray(T.voigt_to_stress(r.stress))
        if "sigma_zz" not in r.diagnostics:
            raise ValueError("validity: a stress range needs the out-of-plane stress, which this law does not report "
                             "in 2-D")
        s = np.zeros((len(r.stress), 3, 3))
        s[:, :2, :2] = T.voigt_to_stress(r.stress)
        s[:, 2, 2] = r.diagnostics["sigma_zz"]
        return s

    def limit(self, name: str, cells: np.ndarray, ranges: Mapping[str, tuple[float, float]], on_outside: str = "warn"
              ) -> None:
        """Ranges of one material (``cells``) beside those of the whole calculation, for example what the tests of its
        card cover. A cell whose change of volume is projected is judged as its law sees it. What is outside is in
        ``StepResult.outside`` under ``name``; ``on_outside`` warn | stop."""
        if on_outside not in ("warn", "stop"):
            raise ValueError(f"on_outside: warn | stop, got {on_outside!r}")
        if not name or any(name == k[0] for k in self.within):
            raise ValueError(f"limit: every material needs a name of its own, got {name!r}")
        self.within.append((name, np.asarray(cells, int), effective_ranges(ranges), on_outside))

    def _outside(self, u: np.ndarray, r: Any, step: TimeStep) -> tuple[Excess, ...]:
        """What leaves the ranges of the calculation and of its materials in the converged state ``u``, ``r``."""
        found = [] if self.on_outside == "ignore" else self._beyond(u, r, step, self.validity, self._cell_blocks())
        for name, cells, ranges, _ in self.within:
            many = max(1, self._cell_blocks()[0].stop)
            parts = [cells[i:i + many] for i in range(0, len(cells), many)]
            found += [replace(x, cell=int(cells[x.cell]), of=name)
                      for x in self._beyond(u, r, step, ranges, parts, cells)]
        return tuple(found)

    def _beyond(self, u: np.ndarray, r: Any, step: TimeStep, ranges: Mapping[str, tuple[float, float]],
                blocks: Sequence[Any], cells: np.ndarray | None = None) -> list[Excess]:
        """What leaves ``ranges`` in ``blocks`` of cells: all, or those of one material (``cells``)."""
        values: dict[str, Any] = {k: [] for k, (lo, hi) in ranges.items() if lo > 0.0 or hi < math.inf}
        fields = [k for k in values if k not in ("temperature", "time")]
        sig = self._full_stress(r).reshape(self.ne, self.nq, 3, 3) if "stress" in fields else None
        gradient = self._full_grad if cells is None else self._plain_gradient
        for s in blocks if fields else ():
            H, H0 = gradient(u, s), gradient(self.u, s) if "rate" in fields else None
            shape, flat = H.shape[:2], (-1, *H.shape[2:])
            for k in fields:
                v = point_values(k, H.reshape(flat), self.measure, step.dt, None if H0 is None else H0.reshape(flat),
                                 None if sig is None else sig[s].reshape(-1, 3, 3), ranges[k][1])
                values[k].append(v.reshape(*shape, -1))
        found, dV = [], self.dV if cells is None else self.dV[cells]
        for k, parts in values.items():
            if k in fields:
                v = np.concatenate(parts)
            else:
                x = step.t_next if k == "time" else step.temperature
                if x is None:
                    continue
                v = np.broadcast_to(np.asarray(x, float).reshape(-1), (self.ne * self.nq,)).reshape(self.ne, self.nq, 1)
                v = v if cells is None else v[cells]
            e = excess(k, v, *ranges[k], dV)
            if e is not None:
                found.append(e)
        return found

    def _say(self, outside: tuple[Excess, ...], t: float) -> None:
        """One warning per quantity and problem."""
        for x in outside:
            if f"{x.of}:{x.quantity}" in self._said:
                continue
            self._said.add(f"{x.of}:{x.quantity}")
            small = self.measure == "small" and x.quantity in ("rotation", "strain") and not x.of
            why = ("a small-strain law leaves out the strain of a rotation and the change of the areas; a law for "
                   "finite strains does not") if small else "the material law has not been established there"
            warnings.warn(f"t = {t:g} s: {x}: {why}", SmallStrainWarning if small else ValidityWarning, stacklevel=3)

    # ------------------------------------------------------------------ step
    def _own_volumes(self, prob: _StepProblem, x0: np.ndarray) -> tuple[np.ndarray | None, int]:
        """A better first iterate than ``x0`` for cells that hardly change their volume (module notes), or None, and
        how many systems were solved for it."""
        by = _OwnVolumes(self, prob.step, prob.f, prob.on, False, prob.cost, prob.tol, prob.followers)
        by.scale, x, last = prob.scale, x0.copy(), math.inf
        try:
            u = by.begin(self.u, x)
            for k in range(_OWN_VOLUMES):
                lin = by.at(u)
                if by.measure(lin, x)[0] <= _OWN_ENOUGH:
                    return x, k
                dx = by.solve(lin, lin.residual)
                size = float(np.linalg.norm(dx))
                if size > _OWN_WORSE * last:
                    break
                x, last = x - dx, size
                new = by.on.full(x)
                by.move(new - u)
                u = new
        except (ConstitutiveFailure, LinearSolveFailure):
            pass
        return None, 0

    def _start(self, kind: str, prob: _StepProblem) -> np.ndarray | None:
        """First iterate of the unknowns (module notes); None when this start does not exist here."""
        u0, on = self.u, prob.on
        free = on.free
        if kind == "boundary" or not on.n:
            return np.array(u0[free])
        if kind == "secant":
            last = self._last
            if last is None or not np.array_equal(last.u, u0):
                return None
            prob.scale = max(prob.scale, last.fmax)
            new, old = on.given(u0), last.given
            if not np.any(old) and not np.any(new):                        # load control
                new, old = prob.f - last.f, last.df
            if np.any(old) or np.any(new):
                size = float(np.linalg.norm(new)) * float(np.linalg.norm(old))
                if size == 0.0 or float(new @ old) < _SECANT_COS * size:
                    return None
                a = float(new @ old) / float(old @ old)
            else:                                                             # constant load: creep, relaxation
                a = prob.step.dt / last.dt if last.dt > 0.0 else 0.0
            return u0[free] + a * last.du[free] if 1.0 / _SECANT_MAX <= a <= _SECANT_MAX else None
        try:
            lin = prob.at(u0)
        except ConstitutiveFailure:
            return None
        prob.scale = max(prob.scale, float(np.abs(lin.aux[2]).max()))
        residual = lin.residual

        def direction(at: Linearization) -> tuple[np.ndarray, np.ndarray]:
            """The solution with the stiffness at ``at``, whose element matrices are given up; their traces."""
            trace = np.einsum("eii->e", at.matrix)
            tangent = [prob.assemble(at)]
            rhs = residual + on.push(tangent[0], u0)
            return -prob.solve_with(tangent.pop(), rhs), trace
        du, trace = direction(lin)
        for _ in range(_PROBES):
            try:
                lin = prob.at(on.near(u0, du, _PROBE))
            except ConstitutiveFailure:
                break
            if not (np.abs(np.einsum("eii->e", lin.matrix) - trace) > _PROBE_CHANGE * np.abs(trace)).any():
                break
            du, trace = direction(lin)
        return np.asarray(u0[free] + du)

    def step(self, step: TimeStep, f_ext: np.ndarray | None = None,
             prescribed: tuple[Sequence[int] | np.ndarray, Sequence[float] | np.ndarray] | None = None,
             tol: float = 1e-10, max_iter: int = 25, start: str = "auto", line_search: bool = True,
             energy: bool | None = None, stability: bool = False,
             conditions: tuple[Any, np.ndarray, np.ndarray] | None = None, followers: Sequence[Any] = (),
             free_strain: Any = None) -> StepResult:
        """One time step to t + dt with external nodal forces ``f_ext`` (ndof,) and prescribed displacements
        ``prescribed = (dofs, values)`` at t + dt. Commits the material state on convergence; raises
        :class:`StepRejected` (nothing committed, displacement restored) otherwise. ``start``, ``line_search`` and
        ``stability``: module notes. ``energy``: stored energy and dissipation increment of every point in
        ``diagnostics`` (default: for finite-strain models only). ``conditions``, ``followers`` (pairs of facets and
        pressures at the points of their rule) and ``free_strain``: module notes; with conditions the ``reactions`` are
        those of all unknowns."""
        return self.accept(self.trial(step, f_ext, prescribed, tol, max_iter, start, line_search, energy, stability,
                                      conditions, followers, free_strain))

    def trial(self, step: TimeStep, f_ext: np.ndarray | None = None,
              prescribed: tuple[Sequence[int] | np.ndarray, Sequence[float] | np.ndarray] | None = None,
              tol: float = 1e-10, max_iter: int = 25, start: str = "auto", line_search: bool = True,
              energy: bool | None = None, stability: bool = False,
              conditions: tuple[Any, np.ndarray, np.ndarray] | None = None, followers: Sequence[Any] = (),
              free_strain: Any = None, near: Trial | None = None) -> Trial:
        """:meth:`step` without taking it: nothing is committed, and :class:`StepRejected` as there. ``near``: another
        trial of this step, whose displacements are tried as the first iterate."""
        if start not in STARTS:
            raise ValueError(f"start: {' | '.join(STARTS)}, got {start!r}")
        if self.measure == "small" and followers:
            raise ValueError("with small strains the faces do not turn: give a pressure as nodal forces")
        f = np.zeros(self.n_total) if f_ext is None else np.asarray(f_ext, float).reshape(self.n_total)
        pd = np.zeros(0, np.int64) if prescribed is None else np.asarray(prescribed[0], np.int64).reshape(-1)
        pv = np.zeros(0) if prescribed is None else np.asarray(prescribed[1], float).reshape(-1)
        if pd.shape != pv.shape or (len(pd) and (pd.min() < 0 or pd.max() >= self.ndof)):
            raise ValueError(f"prescribed dofs must be within 0..{self.ndof - 1} and match the values")
        on: _Free | _Through
        if conditions is None:
            free = np.setdiff1d(np.unique(self.cell_dofs), pd)
            u = self.u.copy()
            u[pd] = pv
            on = _Free(free, u, pd)
        else:
            if prescribed is not None:
                raise ValueError("prescribed displacements belong into the conditions")
            on = _Through(conditions[0], np.asarray(conditions[1], np.int64), np.asarray(conditions[2], float))
        en = self.measure == "finite" if energy is None else bool(energy)
        cost = StepCost()
        settings = NewtonSettings(max_iter=max(1, max_iter), rtol=tol, eta_tol=_ROUNDING, divergence=math.inf,
                                  stagnation_window=max_iter + 1,
                                  line_search="backtracking" if line_search else "none")
        rec: StepRecord | None = None
        reason = "no start"
        own = self.measure == "finite" and self.soft is not None and self.thin is None and free_strain is None
        stuck = self._last is not None and bool(self._last.stuck)
        usual = [("tangent", False), ("secant", False)] if stuck else [("secant", False), ("tangent", False)]
        ways = [("tangent", True)] * own + usual if start == "auto" else [(start, False)]
        ways = [("near", False)] * (near is not None) + ways
        for kind, by_volumes in ways:
            rounds = 0
            prob = _StepProblem(self, step, f, on, en, cost, tol, followers, free_strain)
            try:
                x0 = near.u[on.free].copy() if kind == "near" and near is not None else self._start(kind, prob)
            except LinearSolveFailure as e:
                x0, reason = None, f"tangent solve failed at the last state ({e})"
            if x0 is None and start == "secant":                              # asked for, but there is none
                kind, x0 = "tangent", self._start("tangent", prob)
            if x0 is None:
                continue
            if by_volumes:
                x0, rounds = self._own_volumes(prob, x0)
                if x0 is None:
                    continue
            out = newton(prob, x0, 1.0, settings, step.t_next)
            rec = out.record
            if out.converged and (max_iter > 0 or rec.iterations == 0):
                stuck = stuck and kind != "secant"
                break
            stuck = stuck or kind == "secant"
            rmax = rec.residuals[-1] * prob.scale if rec.residuals else math.nan
            reason = (f"no convergence in {max_iter} Newton iterations (residual {rmax:.3e})"
                      if rec.code in ("max_iterations", "converged") else rec.reason)
        else:
            raise self._rejected(step, reason, rec, cost)
        assert out.lin is not None
        if rec.residuals[-1] > tol:
            rec.notes.append(f"accepted at the rounding level: the residual is {rec.residuals[-1]:.1e} of the largest "
                             f"force and {rec.backward_errors[-1]:.1e} of |K| |u|")
        u, r, _, res, _, _, _ = out.lin.aux
        outside = self._outside(u, r, step)
        policy = {"": self.on_outside, **{name: how for name, _, _, how in self.within}}
        if any(policy[x.of] == "stop" for x in outside):
            raise self._rejected(step, "outside the range of validity: " + "; ".join(
                str(x) for x in outside if policy[x.of] == "stop"), rec, cost)
        negative = self._negative(prob.assemble(out.lin), on, cost) if stability else None
        return Trial(step, u, on, prob, out.lin.aux, en, kind, rec, cost, negative, outside, rounds,
                     None if conditions is not None else pd, stuck)

    def accept(self, t: Trial) -> StepResult:
        """Take a step that was tried from the present state."""
        done = self._accept(t.step, t.aux, t.on, t.energy, t.kind, t.record, t.prob.scale, t.cost, t.negative,
                            t.outside, t.stuck)
        done.iterations += t.rounds
        return done if t.given is None else replace(done, reactions=done.reactions[t.given].copy())

    def _accept(self, step: TimeStep, aux: tuple[Any, ...], on: _Free | _Through, energy: bool, kind: str,
                rec: StepRecord, scale: float, cost: StepCost, negative: int | None, outside: tuple[Excess, ...],
                stuck: bool = False) -> StepResult:
        """Commit a state that is in equilibrium: the material, the displacements, the time, the last increment."""
        u, r, fint, res, _, f, beside = aux
        self.store.set_trial(r.trial_state)
        self.store.commit()
        if beside is not None:
            self.between.keep(beside[2])
        if self.thin is not None:
            self.thin.keep(u)
        old = self._last
        f_old = old.f if old is not None else np.zeros(self.n_total)
        self._last = _Increment(u, f.copy(), u - self.u, f - f_old, step.dt, float(np.abs(fint).max()),
                                on.given(self.u), stuck)
        self.u = u.copy()
        self.times.append(step.t_next)
        self.cost.add(cost)
        diag = {k: np.asarray(v).reshape(self.ne, self.nq) for k, v in r.diagnostics.items()
                if np.asarray(v).size == self.ne * self.nq}
        if energy:                                                           # stored energy and dissipation per point
            for name, val in (("energy", r.energy), ("dissipation", r.dissipation)):
                if val is not None and name not in diag:
                    diag[name] = np.asarray(val).reshape(self.ne, self.nq).copy()
        self._say(outside, step.t_next)
        return StepResult(u.copy(), r.stress.reshape(self.ne, self.nq, self.k).copy(), res.copy(), rec.iterations,
                          rec.residuals[-1] * scale, diag, kind, rec, cost, negative, outside, f.copy())

    def moves(self, grows: np.ndarray, pushes: Sequence[Any], conditions: tuple[Any, np.ndarray, np.ndarray],
              dt: float) -> np.ndarray:
        """The direction (n_total,) in which the unknowns begin to move from the last state when the load of
        :meth:`beyond` begins to grow."""
        on = _Through(conditions[0], np.asarray(conditions[1], np.int64), np.asarray(conditions[2], float))
        prob = _LoadPath(self, on, np.zeros(self.n_total), np.asarray(grows, float), (), pushes, None, dt, 1.0)
        z = prob.solve(prob.linearize(self.u[on.free], 0.0), prob.load)
        self.store.rollback()
        self.cost.add(prob.since)
        return np.asarray(on.T @ z)

    def beyond(self, grows: np.ndarray, factor: float, first: float, stop: Callable[[np.ndarray, float], bool],
               watch: Callable[[float, float, StepResult], None], dt: float,
               conditions: tuple[Any, np.ndarray, np.ndarray], f_ext: np.ndarray | None = None,
               pushes: Sequence[Any] = (), followers: Sequence[Any] = (), free_strain: Any = None,
               tol: float = 1e-9, max_points: int = 400) -> FollowedPath:
        """From the last state on with the factor λ of one load as an unknown, by arc length
        (:func:`toporlogy.solvers.continuation.arc_length`), so that the path goes over the largest load and down
        behind it. λ multiplies the nodal forces ``grows`` and the pressures ``pushes`` that follow their faces;
        ``factor`` is its present value. The rest of the arguments of :meth:`step` stays: ``f_ext``, ``followers``,
        ``conditions``, ``free_strain``. No step moves the unknowns by more than ``first`` (Euclidean norm). Every
        point commits the material and lets ``dt`` go by, which a law without a rate does not notice.
        ``watch(t, λ, result)`` sees every point; ``stop(u, λ)`` ends the path."""
        on = _Through(conditions[0], np.asarray(conditions[1], np.int64), np.asarray(conditions[2], float))
        base = np.zeros(self.n_total) if f_ext is None else np.asarray(f_ext, float)
        prob = _LoadPath(self, on, base, np.asarray(grows, float), followers, pushes, free_strain, dt, tol)
        one = float(np.linalg.norm(prob.load))
        if one == 0.0:
            raise ValueError("beyond: this load does nothing to the unknowns")
        now = 0.0 if self._last is None else float(np.linalg.norm(on.down(self._last.f)))
        size = max(abs(factor), now / one) or 1.0                       # λ counts in forces that are there already
        prob.in_units_of(size)
        prob.watch = lambda t, lam, r: watch(t, size * lam, r)
        path = FollowedPath(False)
        told: list[bool] = []

        def end(x: np.ndarray, lam: float) -> bool:
            told[:] = [bool(stop(self.u, size * lam))]
            return told[0]
        settings = ArcLengthSettings(first, max_steps=max_points, rtol=tol, eta_tol=_ROUNDING)
        try:
            points = arc_length(prob, self.u[on.free], factor / size, settings, end)
        except ContinuationError as e:
            points, path.reason = e.path, str(e)
        path.ok = bool(told and told[0])
        if not path.ok and not path.reason:
            path.reason = f"{max_points} points are not enough"
        path.factor = size * points.lam
        path.control = np.cumsum([0.0, *(p.ds for p in points.points[1:])])
        path.rejected, path.cost = points.rejected, prob.cost
        self.store.rollback()
        return path

    def follow(self, load: Any, control: Any, targets: Sequence[float], held: Any = (), factor: float = 0.0,
               tol: float = 1e-9, max_iter: int = 25, max_bisections: int = 12, max_jumps: int = 100,
               stop: Callable[[np.ndarray, float], bool] | None = None,
               watch: Callable[[np.ndarray, float, Any], Any] | None = None) -> FollowedPath:
        """Equilibria under λ · ``load`` (ndof,) with λ unknown and the displacement ``control``, a DOF or a vector c
        with cᵀu, brought to each of ``targets`` in turn (module notes). ``held``: DOFs that keep their present value;
        ``factor``: λ of the present state. Every accepted point commits the material state. ``stop(u, λ)`` ends the
        path; ``watch(u, λ, response)`` is called at every accepted point and its answers are kept. A path that cannot
        go on ends with ``ok = False`` and its reason. ``max_jumps``: most events at constant grips."""
        q = np.asarray(load, float).reshape(self.ndof)
        free = np.setdiff1d(np.unique(self.cell_dofs), np.asarray(held, np.int64).reshape(-1))
        c = np.zeros(self.ndof)
        if np.ndim(control) == 0:
            c[int(control)] = 1.0
        else:
            c[:] = np.asarray(control, float)
        if not np.any(c[free]) or np.any(np.delete(c, free)):
            raise ValueError("follow: the controlled displacement must belong to free DOFs")
        prob = _PathProblem(self, q, free, watch)
        path = FollowedPath(False)

        done = [False]
        last = max(float(t) for t in targets)

        def end(x: np.ndarray, lam: float) -> bool:
            done[0] = stop is not None and bool(stop(prob.full(x), lam))
            return done[0]
        points: list[ContinuationPoint] = []
        eta = float(getattr(self.model, "viscosity", 0.0))
        options: dict[str, Any] = {"max_iter": max_iter, "rtol": tol, "eta_tol": _ROUNDING, "stop": end, "window": 6}
        lam, c_grip = float(factor), q / np.linalg.norm(q)

        def go(targets_: Sequence[float], cuts: int, by: np.ndarray) -> str:
            nonlocal lam
            reason = ""
            try:
                part = displacement_control(prob, self.u[free], lam, by[free], targets_, max_bisections=cuts, **options)
            except ContinuationError as e:
                part, reason = e.path, str(e)
            points.extend(part.points[1 if points else 0:])
            path.rejected += part.rejected
            lam = points[-1].lam
            return reason
        def settle() -> str:
            """The event at constant grips, a little further on."""
            grip, dt, reason = 1.002 * float(c_grip @ self.u), eta, "no step"
            prob.event = True
            for _ in range(1000):
                prob.dt, prob.grown = dt, 0.0
                reason = go([grip], 0, c_grip)
                if done[0] or (not reason and dt >= 1.0):
                    break
                if reason and prob.grown <= _EVENT:                                          # no equilibrium found
                    dt /= 8.0
                else:
                    dt = min(dt * min(4.0, max(0.1, 0.7 * _EVENT / max(prob.grown, 1e-300))), 1.0)
                if dt < 1e-6 * eta:
                    break
            prob.dt, prob.event = 1.0, False
            return reason
        while True:
            here = float(c @ self.u)
            ahead = [float(t) for t in targets if float(t) > here + 1e-9 * abs(last)] if points else list(targets)
            path.reason = go(ahead, max_bisections if eta == 0.0 else min(max_bisections, 5), c) if ahead else ""
            if not path.reason or eta == 0.0 or len(path.jumps) >= max_jumps or len(points) < 2:
                break
            path.jumps.append(len(points) - 1)
            path.reason = settle()
            if path.reason or done[0]:
                break
        path.ok = not path.reason
        self.store.rollback()
        self._last = None
        path.factor = np.array([p.lam for p in points])
        path.control = np.array([float(c[free] @ p.x) for p in points])
        path.watched, path.cost = prob.watched, prob.cost
        self.cost.add(prob.cost)
        return path

    def _rejected(self, step: TimeStep, reason: str, rec: StepRecord | None, cost: StepCost) -> StepRejected:
        self.cost.add(cost)
        self.n_rejected += 1
        err = StepRejected(f"step to t = {step.t_next}: {reason}")
        err.record, err.cost = rec, cost
        return err

    def _negative(self, K: Any, on: _Free | _Through, cost: StepCost) -> int | None:
        """Negative eigenvalues of the tangent on the unknowns; None for one that is not symmetric or not solvable."""
        if not on.n:
            return 0                                                                 # every displacement is prescribed
        t0 = time.perf_counter()
        try:
            f = self._on(K, on, 1)
        except RuntimeError:
            return None
        cost.factorized(f.report, time.perf_counter() - t0)
        return f.report.negative

    def advance(self, t_end: float, dt: float, loads: Callable[[float], tuple[Any, Any] | Mapping[str, Any]],
                dt_min: float | None = None, temperature: Callable[[float], float] | None = None, keep: str = "all",
                watch: Callable[[float, StepResult], None] | None = None,
                how: Callable[..., StepResult] | None = None, **options: Any) -> HistoryPath:
        """Steps of at most ``dt`` from the last accepted time (0 at the start) to ``t_end``. ``loads(t)`` returns
        (f_ext, prescribed) of :meth:`step` at time t or a mapping of its arguments, ``temperature(t)`` kelvin. A
        rejected step is halved, down to ``dt_min`` (default dt / 1024), and two accepted steps in a row let it grow by
        1.5 again (:func:`toporlogy.solvers.continuation.load_control`). ``keep``: "all" results or only the "last"
        one; ``watch(t, result)`` is called after every accepted step. ``how`` takes the place of :meth:`step`;
        ``options`` go to it. The step sizes are part of the answer of a path- or rate-dependent material: they are in
        ``times``."""
        if keep not in ("all", "last"):
            raise ValueError("keep: all | last")
        t0 = self.times[-1] if self.times else 0.0
        if not (t_end > t0 and dt > 0.0):
            raise ValueError(f"advance: t_end > {t0:g} and dt > 0 are required, got {t_end!r} and {dt!r}")
        path = HistoryPath(False, t0)
        span = t_end - t0

        def attempt(part: float, x: Any) -> tuple[bool, Any, StepRecord, float, float]:
            t, t1 = path.t, t_end if part == 1.0 else t0 + part * span          # the control runs over 0 … 1
            T = (None, None) if temperature is None else (float(temperature(t1)), float(temperature(t)))
            now = loads(t1)
            more = dict(now) if isinstance(now, Mapping) else {"f_ext": now[0], "prescribed": now[1]}
            try:
                r = (how or self.step)(TimeStep(t, t1 - t, *T), **more, **options)
            except StepRejected as e:
                path.rejected, path.reason = path.rejected + 1, str(e)
                if e.cost is not None:
                    path.cost.add(e.cost)
                return False, x, e.record or StepRecord(t1, False, [], str(e)), math.inf, math.inf
            path.t = t1
            path.cost.add(r.cost)
            if keep == "last":
                path.results.clear()
            path.times.append(t1)
            path.results.append(r)
            if watch is not None:
                watch(t1, r)
            assert r.record is not None
            return True, x, r.record, r.record.residuals[-1], math.inf
        smallest = dt / 1024.0 if dt_min is None else float(dt_min)
        res = load_control(attempt, None, 0.0, 1.0, min(1.0, dt / span), smallest / span)
        path.ok, path.records = res.ok, res.records
        return path
