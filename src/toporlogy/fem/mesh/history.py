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
* the tangent is factorised as it is (a history tangent need not be symmetric): small systems by SuperLU, from
  :data:`~toporlogy.fem.mesh.linear.ORDER_MIN` unknowns on in a nested dissection of the mesh.

The iteration is :func:`toporlogy.solvers.newton.newton` on the free DOFs, stopped when the largest free residual is
below ``tol`` times the largest internal or external nodal force met in the step, its start included (a step that
unloads the body ends without a force to compare with). A residual that is not larger than the rounding of K u (eight
units in the last place of its largest possible term) is accepted as well, and a note in ``StepResult.record`` says so:
behind the complete failure of a part all forces can be a millionth of the terms they are the difference of, and no
iteration makes the residual smaller (``docs/foundations/prereg/SE8_rounding_level.md``). ``step(start=...)`` chooses
the first iterate (``docs/foundations/prereg/SE3_history_newton.md``):

* ``"auto"`` (default): secant, and tangent when there is no secant or when the iteration from there fails;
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
displacement of the load, qᵀu, grows by 0.2 % and is held there, and the damage goes on in steps whose time grows from
a small part of the viscosity to a full unit, until the law holds again. ``FollowedPath.jumps`` lists the points where
this happened.

Finite strain (ASM task FE-A slice; ``docs/foundations/prereg/ASM_FEA_finite_history.md``): a model with
``kinematics == "finite"`` and physical parameters (``physical = True``; the unit-modulus NeoHooke and SVK stay with
:mod:`toporlogy.fem.nonlinear`) is solved in the Total Lagrangian form of the constitutive contract — F = I + ∇_X u, the
model returns S (second Piola–Kirchhoff, Voigt) and ℂ = dS/dE, and

    f_int,e = ∫ Bᵀ S dV₀ ,   K_e = ∫ (Bᵀ ℂ B + Gᵀ S G) dV₀ ,

with B the non-linear strain matrix (δE = B δu, built from F) and the geometric term Gᵀ S G = (∇N S ∇Nᵀ) ⊗ I, written
explicitly (the material and geometric contributions are not taken twice). Dead loads only (no follower pressure);
``StepResult.stress`` is then S at the quadrature points and ``f_ext``/reactions are referential nodal forces. An
inadmissible deformation (det F ≤ 0 at a point) is a ``ConstitutiveFailure`` and rejects the step like any other.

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
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.core.constitutive import (ConstitutiveFailure, Kinematics, MaterialRequest, StateStore, TimeStep)
from toporlogy.core import tensor as T
from toporlogy.core.validity import (DEFAULT_STRAIN, Excess, SmallStrainWarning, ValidityWarning,
                                     effective_ranges, excess, point_values, rotation_limit)
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.linear import Factorization, smallest_ordered
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.solvers.continuation import (ContinuationError, ContinuationPoint, displacement_control, load_control)
from toporlogy.solvers.diagnostics import StepCost, TangentCheck, tangent_check
from toporlogy.solvers.newton import LinearSolveFailure, Linearization, NewtonSettings, StepRecord, newton
from toporlogy.solvers.ordering import MeshOrder

__all__ = ["STARTS", "FollowedPath", "HistoryPath", "HistoryProblem", "StepResult", "StepRejected"]

STARTS = ("auto", "secant", "tangent", "boundary")
_SECANT_COS, _SECANT_MAX = 0.95, 5.0
_PROBES, _PROBE, _PROBE_CHANGE = 4, 1e-4, 1e-3            # at most; of the predicted step; of the trace of a cell
_ROUNDING = 8.0 * float(np.finfo(float).eps)                       # of |K| |u|: no iteration gets below it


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
    force at its end."""

    u: np.ndarray
    f: np.ndarray
    du: np.ndarray
    df: np.ndarray
    dt: float
    fmax: float


class _StepProblem:
    """Equilibrium of one time step on the free DOFs, for :func:`toporlogy.solvers.newton.newton`."""

    def __init__(self, hp: HistoryProblem, step: TimeStep, f: np.ndarray, free: np.ndarray, u: np.ndarray,
                 energy: bool, cost: StepCost, tol: float = 1e-10) -> None:
        self.hp, self.step, self.f, self.free, self.u = hp, step, f, free, u     # u: prescribed values written in
        self.energy, self.cost, self.tol = energy, cost, tol
        self.conservative = energy and bool(getattr(hp.model, "conservative", False))
        self.scale = max(float(np.abs(f).max()), 1e-300)

    def linearize(self, x: np.ndarray) -> Linearization:
        u = self.u.copy()
        u[self.free] = x
        return self.at(u)

    def at(self, u: np.ndarray) -> Linearization:
        """Linearisation at a full displacement vector; the tangent stays as element matrices until it is solved."""
        t0 = time.perf_counter()
        r = self.hp._evaluate(u, self.step, energy=self.energy)
        t1 = time.perf_counter()
        fint, Ke = self.hp._internal(r, u)
        r.tangent = None                                      # it is in the element matrices now
        self.cost.material_s += t1 - t0
        self.cost.element_s += time.perf_counter() - t1
        self.cost.evaluations += 1
        res = fint - self.f
        pi = None
        if self.conservative and r.energy is not None:
            pi = float(np.sum(self.hp._dVs.reshape(-1) * r.energy)) - float(self.f @ u)
        return Linearization(res[self.free], Ke, 0.0, pi, (u, r, fint, res))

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
        K = self.hp.pattern.assemble(lin.matrix).tocsr()
        lin.matrix = None
        self.cost.assembly_s += time.perf_counter() - t0
        return K

    def solve_with(self, K: Any, rhs: np.ndarray) -> np.ndarray:
        t0 = time.perf_counter()
        last = [K]
        del K                                                 # given up inside ``factorize``, before the factor is made
        try:
            f = self.hp.factorize(last.pop(), self.free)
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


class _PathProblem:
    """Equilibrium under λ q on the free DOFs for :func:`toporlogy.solvers.continuation.displacement_control`."""

    def __init__(self, hp: HistoryProblem, q: np.ndarray, free: np.ndarray,
                 watch: Callable[[np.ndarray, float, Any], Any] | None) -> None:
        self.hp, self.q, self.free, self.watch, self.load = hp, q, free, watch, q[free]
        self.watched: list[Any] = []
        self.cost, self.n, self.dt = StepCost(), len(hp.times), 1.0
        self.last: Any = None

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
        self.cost.material_s += t1 - t0
        self.cost.element_s += time.perf_counter() - t1
        self.cost.evaluations += 1
        self.last = (x, r)
        return Linearization((fint - lam * self.q)[self.free], Ke, float(np.abs(Ke).max()), None, {})

    def solve(self, lin: Linearization, rhs: np.ndarray) -> np.ndarray:
        if "factor" not in lin.aux:
            t0 = time.perf_counter()
            K = self.hp.pattern.assemble(lin.matrix).tocsr()
            lin.matrix = None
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

    def commit(self, x: np.ndarray, lam: float) -> None:
        r = self.last[1]
        self.hp.store.set_trial(r.trial_state)
        self.hp.store.commit()
        self.hp.u = self.full(x)
        self.n += 1
        self.hp.times.append(float(self.n))
        if self.watch is not None:
            self.watched.append(self.watch(self.hp.u, lam, r))


class HistoryProblem:
    """Small-strain solid with a history material on ``mesh`` (module notes). ``solver``: direct solver of the tangent
    systems, one of :data:`toporlogy.fem.mesh.linear.SOLVERS`. ``validity``: ranges in SI units by the names of
    :data:`toporlogy.core.validity.QUANTITIES`, or an object with such ``ranges`` (the validity box of a material card),
    beside the default limits of a small-strain law; ``on_outside`` warn | stop | ignore. ``scale``: module notes."""

    def __init__(self, mesh: Mesh, model: Any, thickness: float = 1.0, plane: str = "strain",
                 degree: int | None = None, solver: str = "auto", validity: Any = None,
                 on_outside: str = "warn", scale: Any = None) -> None:
        kin = getattr(model, "kinematics", None)
        if not (kin == "small" or (kin == "finite" and getattr(model, "physical", False))):
            raise ValueError("HistoryProblem: small-strain models, or finite-strain models in physical units "
                             "(physical = True); the unit-modulus finite laws (NeoHooke, SVK) belong to "
                             "toporlogy.fem.nonlinear")
        if not callable(getattr(model, "evaluate", None)) or not hasattr(model, "state_fields"):
            raise ValueError("HistoryProblem: the model must implement the constitutive contract (evaluate, "
                             "state_fields, initial_state)")
        if mesh.dim == 2 and plane != "strain" and not (plane == "stress" and getattr(model, "plane_stress", False)):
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
        self._said: set[str] = set()                                       # quantities already warned about
        self.dim = int(mesh.dim)
        self.k = 3 if self.dim == 2 else 6
        self.plane = "3d" if self.dim == 3 else plane
        self.thickness = float(thickness)
        deg = kn.default_degree(mesh.ref, mesh.cell_points()) if degree is None else int(degree)
        self.geom = kn.geometry(mesh.ref, mesh.cell_points(), rule(mesh.ref.cell, deg))
        self.dV = self.geom.dV * (self.thickness if self.dim == 2 else 1.0)
        self.cell_dofs = mesh.cell_dofs(self.dim)
        self.ndof = mesh.n_nodes * self.dim
        self.ne, self.nq = self.dV.shape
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
        self.u = np.zeros(self.ndof)
        self.times: list[float] = []
        self.n_rejected = 0
        self.cost = StepCost()                                             # of all steps, rejected ones included
        self._last: _Increment | None = None

    # ------------------------------------------------------------------ kinematics
    @property
    def B(self) -> np.ndarray:
        """Strain matrices (ne, nq, k, nloc) of all points. Not stored: the largest array of the problem after the
        factor; the solver builds it cell block by cell block (one per cent of the time of an iteration)."""
        return kn.strain_matrix(self.geom.dNdx)

    def _cell_blocks(self) -> list[slice]:
        return kn.cell_blocks(self.ne, 8 * self.nq * self.k * self.cell_dofs.shape[1])

    def _grad(self, u: np.ndarray) -> np.ndarray:
        """Symmetric small-strain tensors as displacement gradients (n_points, dim, dim) (sym part only)."""
        e = np.empty((self.ne, self.nq, self.k))
        for s in self._cell_blocks():
            e[s] = np.einsum("eqkj,ej->eqk", kn.strain_matrix(self.geom.dNdx[s]), u[self.cell_dofs[s]])
        eps = e.reshape(-1, self.k)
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

    def _full_grad(self, u: np.ndarray, cells: slice = slice(None)) -> np.ndarray:
        """Displacement gradients ∂u/∂X (ne, nq, dim, dim) of the ``cells``."""
        dofs = self.cell_dofs[cells]
        return np.einsum("eni,eqnj->eqij", u[dofs].reshape(len(dofs), -1, self.dim), self.geom.dNdx[cells])

    def _evaluate(self, u: np.ndarray, step: TimeStep, energy: bool = False) -> Any:
        H = self._full_grad(u).reshape(-1, self.dim, self.dim) if self.measure == "finite" else self._grad(u)
        return self.model.evaluate(Kinematics(H, self.measure, self.plane), None, self.store.committed,
                                   MaterialRequest(step=step, energy=energy))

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
        dN = self.geom.dNdx                                                               # (ne, nq, nn, dim)
        nn, nloc = dN.shape[2], self.cell_dofs.shape[1]
        fe, Ke = np.empty((self.ne, nloc)), np.empty((self.ne, nloc, nloc))
        if self.measure == "small":
            for s in self._cell_blocks():
                B = kn.strain_matrix(dN[s])
                fe[s], Ke[s] = kn.bts(B, sig[s], self._dVs[s]), kn.btcb(B, C[s], self._dVs[s])
            return assemble_vector(self.ndof, self.cell_dofs, fe), Ke
        F = np.eye(self.dim) + self._full_grad(u if u is not None else self.u)            # (ne, nq, dim, dim)
        S = np.zeros((self.ne, self.nq, self.dim, self.dim))
        for v, (j, k) in enumerate(T.voigt_pairs(self.dim)):
            S[..., j, k] = S[..., k, j] = sig[..., v]
        for s in self._cell_blocks():                                                     # B(F) is not kept
            B = self._nonlinear_B(F[s], dN[s])
            fe[s], Ke[s] = kn.bts(B, sig[s], self._dVs[s]), kn.btcb(B, C[s], self._dVs[s])
            G = np.ascontiguousarray(dN[s].transpose(0, 1, 3, 2))
            Kg = kn.btcb(G, S[s], self._dVs[s])                                            # ∇N S ∇Nᵀ (m, nn, nn)
            K4 = Ke[s].reshape(-1, nn, self.dim, nn, self.dim)
            for i in range(self.dim):
                K4[:, :, i, :, i] += Kg
        return assemble_vector(self.ndof, self.cell_dofs, fe), Ke

    def linearize(self, u: np.ndarray, step: TimeStep) -> tuple[np.ndarray, Any]:
        """Internal force f_int (ndof,) and tangent (sparse CSR) at displacement ``u`` from the committed state; nothing
        is committed (used for tangent and convergence checks)."""
        u = np.asarray(u, float).reshape(self.ndof)
        fint, Ke = self._internal(self._evaluate(u, step), u)
        return fint, self.pattern.assemble(Ke).tocsr()

    def factorize(self, K: Any, free: np.ndarray) -> Factorization:
        """Factorisation of the block of the global tangent ``K`` on the DOFs ``free``."""
        A = K[free][:, free]
        del K
        return Factorization(A, "general", order=self.order, unknowns=free, min_size=self.min_ordered)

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

    def _outside(self, u: np.ndarray, r: Any, step: TimeStep) -> tuple[Excess, ...]:
        """What leaves the ranges ``self.validity`` in the converged state ``u`` with the response ``r``."""
        values: dict[str, Any] = {k: [] for k, (lo, hi) in self.validity.items() if lo > 0.0 or hi < math.inf}
        fields = [k for k in values if k not in ("temperature", "time")]
        sig = self._full_stress(r).reshape(self.ne, self.nq, 3, 3) if "stress" in fields else None
        for s in self._cell_blocks() if fields else ():
            H, H0 = self._full_grad(u, s), self._full_grad(self.u, s) if "rate" in fields else None
            shape, flat = H.shape[:2], (-1, self.dim, self.dim)
            for k in fields:
                v = point_values(k, H.reshape(flat), self.measure, step.dt, None if H0 is None else H0.reshape(flat),
                                 None if sig is None else sig[s].reshape(-1, 3, 3), self.validity[k][1])
                values[k].append(v.reshape(*shape, -1))
        found = []
        for k, parts in values.items():
            if k in fields:
                v = np.concatenate(parts)
            else:
                x = step.t_next if k == "time" else step.temperature
                if x is None:
                    continue
                v = np.broadcast_to(np.asarray(x, float).reshape(-1), (self.ne * self.nq,)).reshape(self.ne, self.nq, 1)
            e = excess(k, v, *self.validity[k], self.dV)
            if e is not None:
                found.append(e)
        return tuple(found)

    def _say(self, outside: tuple[Excess, ...], t: float) -> None:
        """One warning per quantity and problem."""
        for x in outside:
            if x.quantity in self._said:
                continue
            self._said.add(x.quantity)
            small = self.measure == "small" and x.quantity in ("rotation", "strain")
            why = ("a small-strain law leaves out the strain of a rotation and the change of the areas; a law for "
                   "finite strains does not") if small else "the material law has not been established there"
            warnings.warn(f"t = {t:g} s: {x}: {why}", SmallStrainWarning if small else ValidityWarning, stacklevel=3)

    # ------------------------------------------------------------------ step
    def _start(self, kind: str, prob: _StepProblem, pd: np.ndarray) -> np.ndarray | None:
        """First iterate of the free DOFs (module notes); None when this start does not exist here."""
        u0, free = self.u, prob.free
        dp = prob.u[pd] - u0[pd]
        if kind == "boundary" or not len(free):
            return np.array(u0[free])
        if kind == "secant":
            last = self._last
            if last is None or not np.array_equal(last.u, u0):
                return None
            prob.scale = max(prob.scale, last.fmax)
            new, old = dp, last.du[pd]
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
            rhs = residual + tangent[0][free][:, pd] @ dp
            return -prob.solve_with(tangent.pop(), rhs), trace
        du, trace = direction(lin)
        for _ in range(_PROBES):
            near = u0.copy()
            near[free] += _PROBE * du
            near[pd] += _PROBE * dp
            try:
                lin = prob.at(near)
            except ConstitutiveFailure:
                break
            if not (np.abs(np.einsum("eii->e", lin.matrix) - trace) > _PROBE_CHANGE * np.abs(trace)).any():
                break
            du, trace = direction(lin)
        return np.asarray(u0[free] + du)

    def step(self, step: TimeStep, f_ext: np.ndarray | None = None,
             prescribed: tuple[Sequence[int] | np.ndarray, Sequence[float] | np.ndarray] | None = None,
             tol: float = 1e-10, max_iter: int = 25, start: str = "auto", line_search: bool = True,
             energy: bool | None = None, stability: bool = False) -> StepResult:
        """One time step to t + dt with external nodal forces ``f_ext`` (ndof,) and prescribed displacements
        ``prescribed = (dofs, values)`` at t + dt. Commits the material state on convergence; raises
        :class:`StepRejected` (nothing committed, displacement restored) otherwise. ``start``, ``line_search`` and
        ``stability``: module notes. ``energy``: stored energy and dissipation increment of every point in
        ``diagnostics`` (default: for finite-strain models only)."""
        if start not in STARTS:
            raise ValueError(f"start: {' | '.join(STARTS)}, got {start!r}")
        f = np.zeros(self.ndof) if f_ext is None else np.asarray(f_ext, float).reshape(self.ndof)
        pd = np.zeros(0, np.int64) if prescribed is None else np.asarray(prescribed[0], np.int64).reshape(-1)
        pv = np.zeros(0) if prescribed is None else np.asarray(prescribed[1], float).reshape(-1)
        if pd.shape != pv.shape or (len(pd) and (pd.min() < 0 or pd.max() >= self.ndof)):
            raise ValueError(f"prescribed dofs must be within 0..{self.ndof - 1} and match the values")
        free = np.setdiff1d(np.unique(self.cell_dofs), pd)
        u = self.u.copy()
        u[pd] = pv
        en = self.measure == "finite" if energy is None else bool(energy)
        cost = StepCost()
        settings = NewtonSettings(max_iter=max(1, max_iter), rtol=tol, eta_tol=_ROUNDING, divergence=math.inf,
                                  stagnation_window=max_iter + 1,
                                  line_search="backtracking" if line_search else "none")
        rec: StepRecord | None = None
        reason = "no start"
        for kind in (("secant", "tangent") if start == "auto" else (start,)):
            prob = _StepProblem(self, step, f, free, u, en, cost, tol)
            try:
                x0 = self._start(kind, prob, pd)
            except LinearSolveFailure as e:
                x0, reason = None, f"tangent solve failed at the last state ({e})"
            if x0 is None and start == "secant":                              # asked for, but there is none
                kind, x0 = "tangent", self._start("tangent", prob, pd)
            if x0 is None:
                continue
            out = newton(prob, x0, 1.0, settings, step.t_next)
            rec = out.record
            if out.converged and (max_iter > 0 or rec.iterations == 0):
                break
            rmax = rec.residuals[-1] * prob.scale if rec.residuals else math.nan
            reason = (f"no convergence in {max_iter} Newton iterations (residual {rmax:.3e})"
                      if rec.code in ("max_iterations", "converged") else rec.reason)
        else:
            raise self._rejected(step, reason, rec, cost)
        assert out.lin is not None
        if rec.residuals[-1] > tol:
            rec.notes.append(f"accepted at the rounding level: the residual is {rec.residuals[-1]:.1e} of the largest "
                             f"force and {rec.backward_errors[-1]:.1e} of |K| |u|")
        u, r, fint, res = out.lin.aux
        outside = () if self.on_outside == "ignore" else self._outside(u, r, step)
        if outside and self.on_outside == "stop":
            raise self._rejected(step, "outside the range of validity: " + "; ".join(map(str, outside)), rec, cost)
        negative = self._negative(prob.assemble(out.lin), free, cost) if stability else None
        self.store.set_trial(r.trial_state)
        self.store.commit()
        old = self._last
        f_old = old.f if old is not None else np.zeros(self.ndof)
        self._last = _Increment(u, f.copy(), u - self.u, f - f_old, step.dt, float(np.abs(fint).max()))
        self.u = u.copy()
        self.times.append(step.t_next)
        self.cost.add(cost)
        diag = {k: np.asarray(v).reshape(self.ne, self.nq) for k, v in r.diagnostics.items()
                if np.asarray(v).size == self.ne * self.nq}
        if en:                                                               # stored energy and dissipation per point
            for name, val in (("energy", r.energy), ("dissipation", r.dissipation)):
                if val is not None and name not in diag:
                    diag[name] = np.asarray(val).reshape(self.ne, self.nq).copy()
        self._say(outside, step.t_next)
        return StepResult(u.copy(), r.stress.reshape(self.ne, self.nq, self.k).copy(), res[pd].copy(), rec.iterations,
                          rec.residuals[-1] * prob.scale, diag, kind, rec, cost, negative, outside)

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
            for _ in range(200):
                prob.dt = dt
                reason = go([grip], 0, c_grip)
                if done[0] or (not reason and dt >= 1.0):
                    break
                dt = min(4.0 * dt, 1.0) if not reason else dt / 8.0
                if dt < 1e-6 * eta:
                    break
            prob.dt = 1.0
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

    def _negative(self, K: Any, free: np.ndarray, cost: StepCost) -> int | None:
        """Negative eigenvalues of the tangent on the free DOFs; None for one that is not symmetric or not solvable."""
        t0 = time.perf_counter()
        try:
            f = Factorization(K[free][:, free], "general", order=self.order, unknowns=free, min_size=1)
        except RuntimeError:
            return None
        cost.factorized(f.report, time.perf_counter() - t0)
        return f.report.negative

    def advance(self, t_end: float, dt: float, loads: Callable[[float], tuple[Any, Any]], dt_min: float | None = None,
                temperature: Callable[[float], float] | None = None, keep: str = "all",
                **options: Any) -> HistoryPath:
        """Steps of at most ``dt`` from the last accepted time (0 at the start) to ``t_end``. ``loads(t)`` returns
        (f_ext, prescribed) of :meth:`step` at time t, ``temperature(t)`` kelvin. A rejected step is halved, down to
        ``dt_min`` (default dt / 1024), and two accepted steps in a row let it grow by 1.5 again
        (:func:`toporlogy.solvers.continuation.load_control`). ``keep``: "all" results or only the "last" one.
        ``options`` go to :meth:`step`. The step sizes are part of the answer of a path- or rate-dependent material:
        they are in ``times``."""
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
            fe, prescribed = loads(t1)
            try:
                r = self.step(TimeStep(t, t1 - t, *T), fe, prescribed, **options)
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
            assert r.record is not None
            return True, x, r.record, r.record.residuals[-1], math.inf
        smallest = dt / 1024.0 if dt_min is None else float(dt_min)
        res = load_control(attempt, None, 0.0, 1.0, min(1.0, dt / span), smallest / span)
        path.ok, path.records = res.ok, res.records
        return path
