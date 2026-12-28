"""A part whose materials yield or stretch far, along a history of its loads.

>>> m = ElasticModel(mesh, Elastic(E=210e3, nu=0.3))
>>> m.fix("left").traction("right", [300.0, 0.0], case="pull")
>>> p = PartHistory(m, PhysicalJ2(K, G, 240.0, hardening=1000.0))
>>> s = p.run({"pull": Course([0, 1, 2], [0, 1, 0])}, step=0.1, report={"loaded": 1.0, "unloaded": 2.0})
>>> s.stress("unloaded"), s.plastic_strain("unloaded"), s.reaction("left", "loaded")

:class:`~toporlogy.fem.mesh.model.ElasticModel` says what the part is, what holds it and what loads it;
:class:`~toporlogy.fem.mesh.history.HistoryProblem` goes through the steps. This module puts the first into the terms
of the second, so that supports, rollers, springs, ties, reference points and bolts mean in a history what they mean in
a linear calculation. The conditions u = T z + u0 are those of the model.

**Laws.** One for the whole part, or one per region; regions without a law are elastic with the E and ν of the model.
A law must have the stiffness that the model has. In plane stress a law of three dimensions is condensed
(:class:`~toporlogy.core.plane_stress.PlaneStress`).

**History.** Every load case has a :class:`Course`, its factor over time. Time only orders the loads unless a law
depends on it. No step goes over a kink of a course or over a time that is reported. A step that does not converge is
halved, down to ``smallest``; if that does not help the history ends there, and the solution says so in ``stopped`` and
has the states up to that time. Nothing is put in the place of what was not reached.

**Beyond the largest load.** With loads given over time a history ends at the largest load that the part carries.
``run(..., beyond=Beyond("press", displacement=40.0))`` goes on after the last time (or from where the history ended):
the other loads stay, the factor of this one is an unknown, and the path is followed by arc length until a node has
moved that far, over the limit load and down behind it. Two more states come out, the one at the limit load and the last
one, and :attr:`HistorySolution.beyond` says what was found (:class:`Path`). The limit load is where the factor falls
for the first time; a part that has snapped into another shape may carry more than that. Every point lets one ``step``
of time go by; the course of the case has the factors that were found, so that the whole is one history. The path has
no branches: where the tangent has more negative eigenvalues than the turns of the load explain, another path begins,
and a real part would take that one; a deviation from the drawing leads there.

**Large displacements** (``large=True``): laws of finite strain, equilibrium of the deformed part. Regions without a law
have S = D E (Saint Venant–Kirchhoff). A pressure stays normal to its face, with its value at the point of the
undeformed part; every other load keeps its direction and its size. Stresses are true (Cauchy) stresses, moments are
those of the forces at their places now. A change of temperature stretches the material by I + α ΔT before the law sees
it. Refused: conditions that hold for small rotations only (rigid faces and mean motions, bolts, rollers on curved
faces), spinning, bodies of revolution.

**Walls and shells.** Thin cells of the model (``thin`` of :class:`~toporlogy.fem.mesh.model.ElasticModel`) stay thin
cells: they turn as far as they have to and take every law (:mod:`toporlogy.fem.mesh.thin_history`).

**Stresses before the loads**, as they were measured or estimated after welding, rolling or casting. ``residual(x,
cells)`` gives the stresses xx, yy, zz, yz, xz, xy (len(cells), points, 6) at the places ``x`` (len(cells), points, dim)
of some cells; places are those in the drawing. They need not be in balance: the material gets the strains that go with
them, and the part finds its equilibrium before any load comes. If nothing yields that is the balanced field that is
nearest to the given one, measured by its energy. :class:`Settled` says how much of the given field was left and how far
the part moved.

**Cells.** If a law yields, the change of volume of each cell is projected (``dilatation="projected"`` of
:class:`~toporlogy.fem.mesh.history.HistoryProblem`), because most cells know no limit load without it. So it is in the
cells of a law that hardly changes its volume, like rubber: what these can follow is less in T6 and T10
(:func:`~toporlogy.fem.mesh.kernels.volume_degrees`, the rule of the linear model). ``"full"`` leaves both out.

**Stresses.** At the integration points as the laws gave them. Elsewhere: in cells that have not flowed yet the law is
asked at that place; in the others, and in one that is nearly inside out there (:meth:`PartHistory.calm`), a polynomial
goes through the values of the points as well as it can (:meth:`HistorySolution.full_stress`).

**Energy.** After each step the solution knows the work of the loads and the supports (trapezoidal rule), the work done
against thermal expansion, the energy stored in body and springs and the energy dissipated by the laws. For an exact
integration in time work = expansion + stored + dissipated; what is left over is an error of the time steps, and it
gets smaller with them. NaN where a law does not know its energy.
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from itertools import product
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.constitutive import (ConstitutiveFailure, Kinematics, LinearElastic, MaterialRequest,
                                         MaterialResponse, SaintVenantKirchhoff, TimeStep)
from toporlogy.core.digest import digest
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.regions import MaterialRegions
from toporlogy.core.validity import Excess, SmallStrainWarning
from toporlogy.fem.elements import D_iso
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.history import (HistoryPath, HistoryProblem, StepRejected, StepResult, _Increment,
                                        pressure_at)
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.mesh.recovery import von_mises_of
from toporlogy.fem.mesh.reference import ReferenceElement
from toporlogy.fem.mesh.sections import stress_tensor
from toporlogy.fem.mesh.thin_history import ThinHistory
from toporlogy.fem.structure import resultant
from toporlogy.solvers.newton import LinearSolveFailure

__all__ = ["Beyond", "Course", "HistorySolution", "PartHistory", "PartState", "Path", "Settled", "same_laws",
           "to_points"]

_AROUND = np.array([0, 1, 2, 5])
_STILL = 0.01                                          # a factor that grows by less over half of a path stands still
_TURNS = 50                                                        # of a fixed point that comes closer by σ/E each time
_MOST = 0.1                                                    # elastic strain that goes with stresses before the loads
_SOON = 1e-9                                       # when stresses before the loads are in balance, over the first step
_BESIDE = 1e-3                                # a residual counts beside this part of the largest force so far at least
_FLAT = 1e-7                                    # changes of a factor below this part of it: rounding, and no direction


class Course:
    """The factor of a load over time: linear between ``times`` (increasing, the first one ≥ 0) with the ``factors``
    there, constant before and after them."""

    def __init__(self, times: Sequence[float], factors: Sequence[float]) -> None:
        self.times, self.factors = np.asarray(times, float).reshape(-1), np.asarray(factors, float).reshape(-1)
        if not len(self.times) or self.times.shape != self.factors.shape:
            raise ModelError("a course has as many factors as times, and at least one")
        if not (np.isfinite(self.times).all() and np.isfinite(self.factors).all()) or self.times[0] < 0.0 or \
                (np.diff(self.times) <= 0.0).any():
            raise ModelError(f"the times of a course grow from 0 on, got {self.times.tolist()}")

    def __call__(self, t: float) -> float:
        return float(np.interp(t, self.times, self.factors))

    def turns(self, start: float, end: float) -> list[float]:
        """The times between ``start`` and ``end`` at which the course changes its direction."""
        way = np.sign(np.diff(self.factors))
        k = [i for i in range(len(way)) if way[i] != 0.0]
        return [float(self.times[b]) for a, b in zip(k, k[1:], strict=False)
                if way[a] != way[b] and start < self.times[b] < end]


@dataclass(frozen=True)
class Beyond:
    """What comes after the last time of a history (module notes): the load ``case`` whose factor is found, the
    ``displacement`` of a node at which the path ends, and in about how many ``points`` it goes there."""

    case: str
    displacement: float
    points: int = 40


@dataclass(frozen=True)
class Path:
    """What was found beyond the last time ``start`` of the loads: ``limit``, the factor of the ``case`` at which it
    began to fall, with its time ``at``, or None where it did not; the ``lowest`` factor after that; the ``last`` one;
    ``still``: it did not fall, but grew by less than 1 % over the second half of the path, as with a metal that flows
    without hardening; ``why`` the path did not get to its end, or nothing; ``branch``: the factors of the two points
    between which another path begins (module notes) or None, and ``branch_at``, the time of the second one; the
    ``names`` of the new states; ``short``: rejected steps."""

    case: str
    start: float
    limit: float | None
    at: float | None
    lowest: float | None
    last: float
    still: bool
    why: str
    branch: tuple[float, float] | None
    branch_at: float | None
    names: tuple[str, ...]
    short: int


@dataclass(frozen=True)
class Settled:
    """Stresses before the loads, given and in balance (module notes): the largest von Mises stresses, ``given`` and
    ``left``; ``changed``, the size of what was taken away over that of the given field, in the norm of the energy;
    ``moved``, the largest displacement on the way; ``plastic``, the largest equivalent plastic strain or None."""

    given: float
    left: float
    changed: float
    moved: float
    plastic: float | None


def _course(c: Any) -> Course:
    return c if isinstance(c, Course) else Course([0.0], [float(c)])


class _Linear:
    """The elastic material of cells without a law, in physical units; dim 2 is plane stress."""

    physical = conservative = True
    state_fields: tuple[str, ...] = ()
    name = "linear"

    def __init__(self, m: Elastic, dim: int, plane: str, large: bool) -> None:
        self.kinematics, self.plane_stress = "finite" if large else "small", dim == 2 and plane == "stress"
        if self.plane_stress:
            D = m.matrix(2, "stress")
            if large and m.D is not None:
                raise ModelError("large displacements in plane stress: give E and nu, a matrix D does not say how the "
                                 "thickness changes")
        elif m.D is None:
            D = np.asarray(m.E * D_iso(m.nu))
        elif dim == 3:
            D = m.matrix(3, plane)
        elif plane == "axisymmetric":
            d = m.matrix(2, plane)
            D = np.diag(np.full(6, d[3, 3]))
            D[_AROUND[:, None], _AROUND] = d
        else:
            raise ModelError("a history in plane strain takes E and nu; a plane matrix D does not know the stress "
                             "across the plane")
        self.law = SaintVenantKirchhoff(D) if large else LinearElastic(D)
        self.nu, self.G = m.nu, float(m.E / (2.0 * (1.0 + m.nu)))

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        return {}

    def evaluate(self, kin: Kinematics, params: Any, committed: Any, request: MaterialRequest) -> MaterialResponse:
        r = self.law.evaluate(kin, None, None, request)
        r.dissipation = np.zeros(kin.n)
        if self.plane_stress and self.kinematics == "finite":
            H = kin.grad
            E = 0.5 * (np.einsum("nii->n", H) * 2.0 + np.einsum("nij,nij->n", H, H))                       # E_xx + E_yy
            with np.errstate(invalid="ignore"):                                         # an iterate that will not stand
                r.diagnostics["thickness_strain"] = np.sqrt(1.0 - 2.0 * self.nu / (1.0 - self.nu) * E) - 1.0
        return r


def _stiffness_of(law: Any) -> tuple[float, float] | None:
    """(E, ν) of an unloaded isotropic law."""
    G = getattr(law, "G", None) or getattr(law, "mu0", None)
    K = getattr(law, "K", None) or getattr(law, "kappa", None)
    if not isinstance(G, float) or not isinstance(K, float):
        return None
    return 9.0 * K * G / (3.0 * K + G), (3.0 * K - 2.0 * G) / (2.0 * (3.0 * K + G))


_CALM = 0.5
_FLOWS = ({"plastic_strain", "alpha"}, {"creep_strain"}, {"Fp", "p"})
"""State of a law with a strain that keeps the volume and can become much larger than the elastic one."""


def _symmetric(e: np.ndarray) -> np.ndarray:
    """Voigt strains (n, 6) as tensors."""
    out = np.empty((len(e), 3, 3))
    for v, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))):
        out[:, i, j] = out[:, j, i] = e[:, v] if i == j else 0.5 * e[:, v]
    return out


def _freed(s: np.ndarray, C: np.ndarray, plain: bool) -> np.ndarray:
    """F* − I (n, 3, 3) of a material that has the true stresses ``s`` (n, 6) in a body that cannot move: with the
    compliance ``C`` and S = D E (``plain``), or with logarithmic strains, for one that is alike in all directions."""
    given = stress_tensor(s)
    A = np.broadcast_to(np.eye(3), given.shape)
    for _ in range(_TURNS):
        J = np.linalg.det(A)[:, None, None]
        if plain:
            back = np.linalg.inv(A)
            w, q = np.linalg.eigh(np.eye(3) + 2.0 * _symmetric(_voigt_of(J * (back @ given @ back)) @ C))
            new = np.einsum("nik,nk,njk->nij", q, np.sqrt(w), q)
        else:
            w, q = np.linalg.eigh(_symmetric(_voigt_of(J * given) @ C))
            new = np.einsum("nik,nk,njk->nij", q, np.exp(w), q)
        done = float(np.abs(new - A).max(initial=0.0)) < 1e-15
        A = new
        if done:
            break
    return np.asarray(np.linalg.inv(A) - np.eye(3))


def _voigt_of(s: np.ndarray) -> np.ndarray:
    return np.stack([s[:, 0, 0], s[:, 1, 1], s[:, 2, 2], s[:, 1, 2], s[:, 0, 2], s[:, 0, 1]], axis=1)


def to_points(ref: ReferenceElement, own: QuadratureRule, x: np.ndarray) -> np.ndarray:
    """(places ``x``, points of ``own``): values at the points of a rule → those of the polynomial of one degree less
    than the displacements that comes closest to them."""
    p, tensor = ref.degree - 1, ref.cell in ("quad", "hex")
    e = np.array([k for k in product(range(max(p, 1) + 1), repeat=ref.dim)
                  if (sum(k) <= max(p, int(tensor)) if p == 0 or not tensor else max(k) <= p)])
    A, B = (np.prod(q[:, None, :] ** e[None], axis=2) for q in (own.points, x))
    r = np.sqrt(own.weights)[:, None]
    return np.asarray(B @ np.linalg.lstsq(r * A, np.diag(r[:, 0]), rcond=None)[0])


def _relaxed_poisson(law: Any) -> float:
    """Poisson's ratio after a long time, which is larger where the shear stiffness fades; 0 if the law does not say."""
    slow = getattr(law, "equilibrium_moduli", None)
    if callable(slow):
        K, G = slow()
        return (3.0 * K - 2.0 * G) / (2.0 * (3.0 * K + G)) if K > 0.0 else 0.0
    return (_stiffness_of(getattr(law, "eq", law)) or (0.0, 0.0))[1]


def _told(v: Any) -> Any:
    """A law as plain values for a digest."""
    if isinstance(v, Mapping):
        return {str(k): _told(x) for k, x in v.items()}
    if isinstance(v, list | tuple):
        return [_told(x) for x in v]
    return [type(v).__name__, _told(vars(v))] if hasattr(v, "evaluate") else v if isinstance(
        v, bool | int | float | str | np.ndarray | None) else repr(type(v))


def same_laws(a: Any, b: Any) -> bool:
    """Whether two laws are of one kind and have the same numbers."""
    return a is b or digest({"law": _told(a)}) == digest({"law": _told(b)})


@dataclass
class PartState:
    """The part at the end of an accepted step: time, displacements (n_total,), external forces, internal minus external
    forces, true stresses (cells, points, k), equivalent plastic strains (cells, points) or None, change of temperature
    at the nodes or None, the ``work`` of loads, supports and expansion, stored and dissipated energy since the start,
    negative eigenvalues of the tangent (None: not asked for or not symmetric), a digest of displacements and internal
    variables, which cells are ``fresh``: their laws remember nothing; and the ``extra`` strains of thin cells."""

    t: float
    u: np.ndarray
    f: np.ndarray
    rest: np.ndarray
    stress: np.ndarray
    plastic: np.ndarray | None
    thermal: np.ndarray | None
    work: dict[str, float]
    negative: int | None
    digest: str
    fresh: np.ndarray
    extra: np.ndarray | None = None


@dataclass
class _Sums:
    """Work since the start and what the next step needs for the trapezoidal rule."""

    loads: float = 0.0
    supports: float = 0.0
    expansion: float = 0.0
    dissipated: float = 0.0
    forces: float = 0.0
    before: float = 0.0                                                                  # stored before any load came
    f: np.ndarray | float = 0.0
    rest: np.ndarray | float = 0.0
    u: np.ndarray | float = 0.0
    stress: np.ndarray | float = 0.0
    free: np.ndarray | float = 0.0
    factors: np.ndarray | float = 0.0                                             # of the load cases at the last step
    largest: float = 0.0                                                                   # force at an unknown so far


class PartHistory:
    """See the module notes. ``laws``: a law, or region → law. ``dilatation``: auto | full | projected. ``within``:
    region (None: all of the part) → (name, ranges, warn | stop), what the tests behind a law cover, see
    :meth:`~toporlogy.fem.mesh.history.HistoryProblem.limit`. ``residual``: stresses before the loads, module notes.
    :meth:`run` goes on from the state that is there; :meth:`checkpoint` and :meth:`restore` keep it for another
    process."""

    def __init__(self, model: ElasticModel, laws: Any = None, large: bool = False, dilatation: str = "auto",
                 within: Mapping[Any, tuple[str, Mapping[str, tuple[float, float]], str]] | None = None,
                 residual: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None) -> None:
        self.model, self.large = model, bool(large)
        mesh = model.mesh
        if model.factor is not None:
            raise ModelError("a history has one stiffness for all cells of a material")
        if model.contacts:
            raise ModelError("a history has no faces that touch yet; a model with elastic materials has")
        if self.large:
            self._refuse_small_rotations()
        flat = model.dim == 2 and model.plane == "stress"
        table = dict(laws) if isinstance(laws, Mapping) else {} if laws is None else {None: laws}
        of = np.array(model.material_of)
        every: list[Any] = []
        for i, m in enumerate(model.materials):
            left = of == i
            for name in table:
                left &= ~(np.ones(mesh.n_cells, bool) if name is None else
                          np.isin(np.arange(mesh.n_cells), mesh.region(str(name))))
            every.append(_Linear(m, model.dim, model.plane, self.large) if left.any() else None)
        for name, law in table.items():
            cells = np.arange(mesh.n_cells) if name is None else np.atleast_1d(mesh.region(str(name)))
            what = "the part" if name is None else f"region {name!r}"
            if str(getattr(law, "kinematics", None)) != ("finite" if self.large else "small"):
                raise ModelError(f"{what}: {law.name} is a law of {getattr(law, 'kinematics', '?')} strain, the "
                                 f"history has {'large' if self.large else 'small'} displacements")
            own = _stiffness_of(law)
            for m in {id(model.materials[i]): model.materials[i] for i in np.unique(of[cells]).tolist()}.values():
                if own is not None and m.D is None and not np.allclose(own, (m.E, m.nu), rtol=1e-6, atol=1e-9):
                    raise ModelError(f"{what}: the law has E = {own[0]:.6g}, nu = {own[1]:.6g}, the material of the "
                                     f"model {m.E:.6g}, {m.nu:.6g}")
            every.append(PlaneStress(law) if flat and not getattr(law, "plane_stress", False) else law)
            of[cells] = len(every) - 1
        used, index = np.unique(of, return_inverse=True)
        self.laws = [every[i] for i in used]
        points = model.problem.geom.rule
        nq = len(points.weights)
        law = self.laws[0]
        if len(self.laws) > 1:
            law = MaterialRegions.of_cells(self.laws, index.reshape(-1), nq)
        self.law_of = index.reshape(-1)
        self.hp = HistoryProblem(mesh, law, model.thickness, model.plane if model.dim == 2 else "strain", points,
                                 dilatation=self._cells(flat) if dilatation == "auto" else dilatation)
        self.hp.in_space = model.dim == 2 and model.plane == "strain"
        self.hp.extra = model.n_total - model.n
        if model.problem.thin is not None:
            self.hp.thin = ThinHistory(np.flatnonzero(model.problem.thin >= 0), model.problem.thin_cells)
        for name, (who, ranges, how) in (within or {}).items():
            self.hp.limit(who, np.arange(mesh.n_cells) if name is None else np.atleast_1d(mesh.region(str(name))),
                          ranges, how)
        self.hp.added = model.springs_together()
        self.how: Callable[..., StepResult] | None = None                # what takes the place of a step of the solver,
        self.warming: np.ndarray | None = None                  # and the change of temperature with it (self_heating)
        self.cases = list(model.cases) or ["load"]
        self._loads()
        self.residual = residual
        self.before = None if residual is None else self._strains_before(self.hp.geom.N, np.arange(mesh.n_cells))
        self.settled: Settled | None = None
        self.floor = 0.0
        if self.before is not None:
            hp = self.hp
            s = self._stresses_before(hp.geom.N, np.arange(mesh.n_cells)).reshape(hp.ne, hp.nq, 6)
            sig = stress_tensor(s)[..., :model.dim, :model.dim]
            self.floor = float(np.abs(np.einsum("eqij,eqaj,eq->eai", sig, hp.geom.dNdx, hp.dV)).max())
        self.reset()

    def _cells(self, flat: bool) -> Any:
        """What each cell does with its change of volume (module notes)."""
        if flat:
            return "full"
        ref = self.model.mesh.ref
        flows = any(any(f <= set(v.state_fields) for f in _FLOWS) for v in self.laws)
        own = np.array([_relaxed_poisson(v) for v in self.laws])[self.law_of]
        plain = np.array([isinstance(v, _Linear) for v in self.laws])[self.law_of]
        held = kn.volume_degrees(ref, np.where(plain, self.model.poisson(), own))
        out = np.where(held >= 0, held, ref.degree - 1 if flows else -1)
        return out if self.model.problem.thin is None else np.where(self.model.problem.thin >= 0, -1, out)

    # ------------------------------------------------------------------ what the model says
    def _refuse_small_rotations(self) -> None:
        m = self.model
        if m.around:
            raise ModelError("large displacements of a body of revolution are not supported")
        for name in m.points:
            raise ModelError(f"large displacements: the {'bolt' if m._is_bolt(name) else 'reference point'} {name!r} "
                             "holds for small rotations only")
        for a in m.acts:
            if a.kind == "spin":
                raise ModelError("large displacements: the centrifugal force of a point that moves outwards grows; "
                                 "spinning is not supported")
            if a.kind == "roller" and a.facets is not None:
                fg, _ = m.problem.facet_geometry(a.facets)
                nodes, normals = m._nodal_normals(a.facets)
                held: dict[int, list[np.ndarray]] = {}
                for k, n in zip(nodes.tolist(), normals, strict=True):
                    held.setdefault(k, []).append(n)
                for c, n in zip(m.mesh.facet_nodes(a.facets), fg.normal, strict=True):
                    if any(np.abs(n - h).max(axis=1).max() > 1e-6 for k in c.tolist()
                           for h in [max(held[k], key=lambda v: float(v @ n[0]))]):
                        raise ModelError("large displacements: a roller on a curved face holds for small displacements "
                                         "only")

    def _loads(self) -> None:
        """Dead loads (n_total, cases), pressures that follow, temperatures at the points, conditions."""
        m = self.model
        self.dead = np.zeros((m.n_total, len(self.cases)))
        for c, name in enumerate(self.cases):
            for v in m.cases.get(name, []):
                self.dead[:len(v), c] += v
        self.pressures: list[tuple[int, np.ndarray, np.ndarray]] = []
        if self.large:
            for a in m.acts:
                if a.kind == "pressure" and a.facets is not None and a.vector is not None:
                    c = self.cases.index(str(a.case))
                    self.dead[:len(a.vector), c] -= a.vector
                    self.pressures.append((c, a.facets, pressure_at(m.mesh, a.facets, a.value)))
        if m.thermal and m.dim == 2 and m.plane == "strain" and any(np.ndim(v.alpha) for v in m.materials):
            raise ModelError("a history in plane strain takes one number for alpha")
        self.alpha = np.stack([np.append(np.broadcast_to(np.asarray(v.alpha, float), (m.dim,)), 0.0)[:3]
                               if np.ndim(v.alpha) == 1 and m.dim == 2 and not m.around
                               else np.broadcast_to(np.asarray(v.alpha, float), (3,)) for v in m.materials])
        every = np.arange(m.mesh.n_cells)
        self.warm = {self.cases.index(k): self._grown(v, self.hp.geom.N, every) for k, v in m.thermal.items()}
        self.bolts = [(first, np.flatnonzero(self.dead[first])) for first in (m.points[b].first for b in m.bolts)]
        self._lengths: dict[tuple[int, ...], tuple[Reduction, np.ndarray]] = {}
        self.reduction, self.group = self._with_lengths(())
        self.whole, self.groups = self._with_lengths(tuple(range(len(self.bolts))))            # what may hold the part
        self.u0 = np.broadcast_to(self.reduction.u0, (m.n_total, len(self.cases)))

    def _with_lengths(self, bolts: tuple[int, ...]) -> tuple[Reduction, np.ndarray]:
        """The conditions of the load cases with the lengths of these ``bolts``, whose shortenings of 1 have a column of
        u0 each, and the group of every equation (-1: a length)."""
        if bolts not in self._lengths:
            m, n = self.model, len(bolts)
            C, group = m.constraints(self.cases, locked=False)
            if n:
                L = sp.csr_matrix((np.ones(n), (np.arange(n), [self.bolts[i][0] for i in bolts])), (n, m.n_total))
                d = np.block([[C.d, np.zeros((len(C.d), n))], [np.zeros((n, len(self.cases))), np.eye(n)]])
                C = LinearConstraints(sp.vstack([C.C, L], format="csr"), d, [*C.labels, *["length of a bolt"] * n])
                group = np.concatenate([group, np.full(n, -1)])
            red = C.eliminate(np.concatenate([m.problem.active, np.arange(m.n, m.n_total)]), redundant="drop")
            self._lengths[bolts] = red, np.asarray(group[red.rows] if len(red.rows) else np.zeros(0, int))
        return self._lengths[bolts]

    def _held(self, w: np.ndarray) -> tuple[Any, np.ndarray, np.ndarray]:
        """The conditions of a step to the factors ``w``: a bolt follows its force while the factor of that changes, and
        keeps its length while it does not."""
        last, many = np.broadcast_to(self.sums.factors, w.shape), len(self.cases)
        stay = tuple(i for i, (_, of) in enumerate(self.bolts) if last[of].any() and np.array_equal(w[of], last[of]))
        if not stay:
            return self.reduction.T, self.reduction.masters, self.u0 @ w
        red, _ = self._with_lengths(stay)
        return red.T, red.masters, red.u0[:, :many] @ w + red.u0[:, many:] @ self.hp.u[[self.bolts[i][0] for i in stay]]

    def _grown(self, change: np.ndarray, N: np.ndarray, cells: np.ndarray) -> np.ndarray:
        """(points of the cells, 3) free strains of a change of temperature at the nodes; ``N`` (points, nodes)."""
        T = self.model._warmth(change, cells) @ N.T
        return np.asarray(T[..., None] * self.alpha[self.model.material_of[cells]][:, None]).reshape(-1, 3)

    def _at(self, courses: Sequence[Course], t: float) -> dict[str, Any]:
        """The arguments of a step that ends at ``t``."""
        w = np.array([c(t) for c in courses])
        self.hp.floor = max(self.floor, _BESIDE * self.sums.largest)
        out: dict[str, Any] = {
            "f_ext": self.dead @ w, "conditions": self._held(w),
            "followers": [(f, w[c] * p) for c, f, p in self.pressures]}
        if self.warm or self.before is not None or self.warming is not None:
            free = np.zeros((self.hp.ne * self.hp.nq, 3)) + sum(w[c] * v for c, v in self.warm.items())
            if self.warming is not None:
                free = free + self._grown(self.warming, self.hp.geom.N, np.arange(self.hp.ne))
            if self.before is not None:
                free = self.before + np.einsum("ni,ij->nij", free, np.eye(3))
            out["free_strain"] = free
        return out

    def _stresses_before(self, N: np.ndarray, cells: np.ndarray) -> np.ndarray:
        """The given stresses (points of the cells, 6) where the shape functions of the cells are ``N``."""
        m, of = self.model, self.model.places
        assert self.residual is not None
        s = np.asarray(self.residual(np.einsum("qa,eai->eqi", N, of.points[of.cells[cells]]), cells), float)
        if s.shape != (len(cells), len(N), 6) or not np.isfinite(s).all():
            raise ModelError(f"residual stresses: six finite numbers for each of {len(cells)} · {len(N)} points, xx, "
                             f"yy, zz, yz, xz, xy; got an array of shape {s.shape}")
        s = s.reshape(-1, 6)
        if m.dim == 2 and np.abs(s[:, 3:5]).max(initial=0.0) > 0.0:
            raise ModelError("residual stresses: a plane part has no stresses yz and xz")
        if m.dim == 2 and m.plane == "stress" and np.abs(s[:, 2]).max(initial=0.0) > 0.0:
            raise ModelError("residual stresses: in plane stress there is none along z")
        return s

    def _strains_before(self, N: np.ndarray, cells: np.ndarray) -> np.ndarray:
        """The free strains (points of the cells, 3, 3) that leave those stresses where the part cannot move. With large
        displacements the law, S = D E or in logarithmic strains, has them as true stresses then."""
        m, s = self.model, self._stresses_before(N, cells)
        out, of = np.empty((len(s), 3, 3)), np.repeat(m.material_of[cells], len(N))
        plain = np.repeat(np.array([isinstance(v, _Linear) for v in self.laws])[self.law_of[cells]], len(N))
        for i, v in enumerate(m.materials):
            if v.D is not None and m.dim == 2:
                raise ModelError("residual stresses: a plane part needs E and nu")
            C = np.linalg.inv(v.matrix(3, "strain") if v.D is not None else np.asarray(v.E * D_iso(v.nu)))
            far = float(np.abs(s[of == i] @ C).max(initial=0.0))
            if not far < _MOST:
                raise ModelError(f"residual stresses: the material strains by {far:.3g} under them, more than {_MOST:g}"
                                 "; are they in the unit of the stiffness?")
            for one in (False, True):
                at = np.flatnonzero((of == i) & (plain == one))
                if len(at):
                    out[at] = _freed(s[at], C, one) if self.large else -_symmetric(s[at] @ C)
        return out

    def _settle(self, step: float, tol: float, max_iter: int) -> None:
        """Bring the stresses before the loads into balance."""
        c = [Course([0.0], [0.0]) for _ in self.cases]
        one = {**self._at(c, 0.0), "tol": tol, "max_iter": max_iter, "energy": True}
        try:
            r = self.hp.step(TimeStep(0.0, _SOON * step), **one)
        except StepRejected as e:
            raise ModelError(f"the stresses before the loads find no balance: {e}") from e
        s, w = self._stress(r), self.hp.dV
        given = self._stresses_before(self.hp.geom.N, np.arange(self.hp.ne)).reshape(self.hp.ne, self.hp.nq, 6)
        pick = {3: [0, 1, 5], 4: [0, 1, 2, 5], 6: [0, 1, 2, 3, 4, 5]}[s.shape[-1]]
        d = np.zeros_like(given)
        d[..., pick] = s
        E, nu = (np.array([getattr(m, k) for m in self.model.materials])[self.model.material_of][:, None]
                 for k in ("E", "nu"))
        size = [float((((1.0 + nu) * (stress_tensor(v) ** 2).sum(axis=(-1, -2)) - nu * v[..., :3].sum(axis=-1) ** 2)
                       * w / E).sum()) for v in (d - given, given)]
        plastic = self._plastic()
        work = self._account(r, one["free_strain"])
        self.settled = Settled(
            float(von_mises_of(given, "3d").max()), float(von_mises_of(s, self.model.plane).max()),
            math.sqrt(size[0] / size[1]) if size[1] > 0.0 else 0.0,
            float(np.linalg.norm(r.u[:self.model.n].reshape(-1, self.model.dim), axis=1).max()),
            None if plastic is None else float(plastic.max()))
        self.sums.before, self.sums.expansion, self.sums.dissipated = work["stored"], 0.0, 0.0
        self.log.append(self._row(self.t, r, {**work, "expansion": 0.0, "stored": 0.0, "dissipated": 0.0}))

    # ------------------------------------------------------------------ states
    def reset(self) -> PartHistory:
        """Back to the unloaded part at time zero."""
        self.hp.restart()
        self.sums, self.settled = _Sums(), None
        self.log: list[dict[str, Any]] = []
        self.courses: list[Course] = []
        return self

    @property
    def t(self) -> float:
        """The time of the present state."""
        return self.hp.times[-1] if self.hp.times else 0.0

    @property
    def settled_at(self) -> float:
        """The time at which the stresses before the loads were in balance; before zero if there are none."""
        return -1.0 if self.settled is None else float(self.log[0]["t"]) if self.log else 0.0

    def fingerprint(self) -> str:
        """Digest of the part with its conditions and loads, and of the laws; not of courses and steps."""
        stops = {name: [cells, ranges] for name, cells, ranges, how in self.hp.within if how == "stop"}
        return digest({"part": self.model.fingerprint(), "laws": [_told(v) for v in self.laws], "large": self.large,
                       "of": self.law_of, "soft": self.hp.soft, **({"stops": stops} if stops else {}),
                       **({} if self.before is None else {"before": self.before})})

    def checkpoint(self) -> dict[str, np.ndarray]:
        """The present state as plain arrays: ``numpy.savez(file, **p.checkpoint())``."""
        last = self.hp._last
        out: dict[str, Any] = {"part": self.fingerprint(), "t": self.t, "u": self.hp.u}
        out.update({f"state {k}": v for k, v in self.hp.store.checkpoint().items()})
        out.update({f"sum {k}": v for k, v in vars(self.sums).items()})
        if last is not None:
            out.update({f"last {k}": v for k, v in vars(last).items()})
        if self.hp.thin is not None:
            out.update({f"thin {k}": v for k, v in self.hp.thin.checkpoint().items()})
        if self.settled is not None:
            out.update({f"settled {k}": math.nan if v is None else v for k, v in vars(self.settled).items()})
        return {k: np.array(v) for k, v in out.items()}

    def restore(self, cp: Mapping[str, Any]) -> PartHistory:
        """Go on from a :meth:`checkpoint` of the same part with the same laws."""
        if str(cp["part"]) != self.fingerprint():
            raise ModelError("this is the state of another part, or its laws, supports or loads have changed")

        def group(kind: str) -> dict[str, Any]:
            return {k[len(kind) + 1:]: np.array(cp[k]) if np.ndim(cp[k]) else float(cp[k]) for k in cp
                    if k.startswith(kind + " ")}
        self.reset()
        self.hp.u, self.hp.times = np.array(cp["u"], float), [float(cp["t"])] if float(cp["t"]) > 0.0 else []
        self.hp.store.restore(group("state"))
        self.sums = _Sums(**group("sum"))
        last, settled = group("last"), group("settled")
        self.hp._last = _Increment(**last) if last else None
        if self.hp.thin is not None:
            self.hp.thin.restore(group("thin"))
        if settled:
            v = [float(settled[k]) for k in ("given", "left", "changed", "moved", "plastic")]
            self.settled = Settled(v[0], v[1], v[2], v[3], None if math.isnan(v[4]) else v[4])
        return self

    def _stress(self, r: StepResult) -> np.ndarray:
        """True stresses (cells, points, k): k = 6, in plane strain and around an axis 4, in plane stress 3."""
        return self._true(r.stress, r.diagnostics, self.hp.gradient(r.u[:self.model.n]) if self.large else None)

    def _true(self, s: np.ndarray, told: Mapping[str, np.ndarray], H: np.ndarray | None) -> np.ndarray:
        """True stresses (…, k) of the stresses of a law, what else it ``told``, and displacement gradients ``H``."""
        m = self.model
        if m.dim == 2 and m.plane == "strain" and s.shape[-1] == 3:
            s = np.stack([s[..., 0], s[..., 1], told["S_zz" if self.large else "sigma_zz"], s[..., 2]], axis=-1)
        if H is None:
            return s
        d = H.shape[-1]                                     # 3 in plane strain, too, if the change of volume is reduced
        F = np.zeros((*s.shape[:-1], 3, 3))
        F[...] = np.eye(3)
        F[..., :d, :d] += H
        if m.dim == 2 and m.plane == "stress":
            F[..., 2, 2] += told["thickness_strain"]
        C = F @ stress_tensor(s) @ np.swapaxes(F, -1, -2) / np.linalg.det(F)[..., None, None]
        pairs = {3: ((0, 0), (1, 1), (0, 1)), 4: ((0, 0), (1, 1), (2, 2), (0, 1)),
                 6: ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))}[s.shape[-1]]
        return np.stack([C[..., i, j] for i, j in pairs], axis=-1)

    def _fresh(self) -> np.ndarray:
        """(cells,) whose internal variables are those of the unloaded part. The strain across a plane is none."""
        out = np.ones(self.hp.ne, bool)
        start = self.hp.model.initial_state(self.hp.ne * self.hp.nq)
        for k, v in self.hp.store.committed.items():
            if k != "through":
                out &= (v == start[k]).reshape(self.hp.ne, -1).all(axis=1)
        return out

    def calm(self, state: PartState, g: kn.Geometry, cells: np.ndarray) -> np.ndarray:
        """Which of ``cells`` keep at the points of ``g`` at least half of the smallest det F at their own points. The
        others are nearly inside out there, beside a sharp corner for example, and a law has nothing to say of it."""
        m = self.model
        ue = state.u[:m.n].reshape(-1, m.dim)[m.mesh.cells[cells]]
        J = np.linalg.det(np.eye(m.dim) + np.einsum("eni,eqnj->eqij", ue, g.dNdx))
        own = np.linalg.det(np.eye(m.dim) + self.hp._full_grad(state.u[:m.n], cells))
        return np.asarray(J.min(axis=1) >= _CALM * own.min(axis=1))

    def gradients(self, u: np.ndarray, g: kn.Geometry, cells: np.ndarray, extra: np.ndarray | None = None
                  ) -> np.ndarray:
        """The displacement gradients (cells · points, n, n) that the laws see at the points of ``g`` in ``cells``; with
        small strains their symmetric part. ``extra``: of the thin cells in the state ``u``."""
        hp, m = self.hp, self.model
        if self.large or hp.thin is not None:
            H = hp.gradient(u[:m.n], cells, g, extra)
            return H.reshape(-1, *H.shape[2:])
        ue = u[:m.n].reshape(-1, m.dim)[m.mesh.cells[cells]]
        B = hp._soft_strain_matrix(g, kn.part_of(hp.geom, cells), hp.softness(cells)) if hp.soft is not None else \
            kn.ring_strain_matrix(g) if m.around else kn.strain_matrix(g.dNdx)
        return hp._as_gradient(np.einsum("eqkj,ej->eqk", B, ue.reshape(len(cells), -1)).reshape(-1, hp.k))

    def stress_there(self, state: PartState, g: kn.Geometry, cells: np.ndarray) -> np.ndarray:
        """True stresses (cells, points of ``g``, k) that the laws give at other points of cells without a memory."""
        hp, n = self.hp, len(g.N)
        H = self.gradients(state.u, g, cells, state.extra)
        warm = None if state.thermal is None else self._grown(state.thermal, g.N, cells)
        if self.before is not None:
            warm = self._strains_before(g.N, cells) + (
                0.0 if warm is None else np.einsum("ni,ij->nij", warm, np.eye(3)))
        out: np.ndarray | None = None
        for i, law in enumerate(self.laws):
            at = np.repeat(self.law_of[cells] == i, n)
            if not at.any():
                continue
            r = hp.respond(law, H[at], law.initial_state(int(at.sum())), TimeStep(state.t, 0.0), False,
                           None if warm is None else warm[at])
            s = self._true(r.stress, r.diagnostics, H[at] if self.large else None)
            out = np.zeros((len(at), s.shape[-1])) if out is None else out
            out[at] = s
        assert out is not None
        return out.reshape(len(cells), n, -1)

    def _plastic(self) -> np.ndarray | None:
        """Equivalent plastic strain of the committed state (cells, points)."""
        s = self.hp.store.committed
        name = "alpha" if {"plastic_strain", "alpha"} <= set(s) else "p" if {"Fp", "p"} <= set(s) else None
        return None if name is None else np.array(s[name]).reshape(self.hp.ne, self.hp.nq)

    def normal_stresses(self, r: StepResult) -> np.ndarray:
        """σ_xx, σ_yy, σ_zz (points, 3) of a step of the solver."""
        s = r.stress if r.stress.shape[-1] > 3 else np.stack(
            [r.stress[..., 0], r.stress[..., 1], r.diagnostics.get("sigma_zz", 0.0 * r.stress[..., 0])], axis=-1)
        return np.array(s[..., :3].reshape(-1, 3))

    def _account(self, r: StepResult, free: np.ndarray | None) -> dict[str, float]:
        """Work and energy up to the end of the step ``r``."""
        a, hp = self.sums, self.hp
        du = r.u - a.u
        assert r.load is not None
        a.loads += 0.5 * float((r.load + a.f) @ du)
        a.supports += 0.5 * float((r.reactions + a.rest) @ du)
        if free is not None:
            f3 = free if free.ndim == 2 else np.einsum("nii->ni", free)
            s = self.normal_stresses(r)
            if self.large:                                 # what goes with a stretch of the material along the axes
                s = self._pushed(r, free) / (1.0 + f3)
            a.expansion += 0.5 * hp.integrate(((s + a.stress) * (f3 - a.free)).sum(axis=1))
            a.stress, a.free = s, np.array(f3)
        d = r.diagnostics
        known = "energy" in d and ("dissipation" in d or bool(getattr(hp.model, "conservative", False)))
        a.dissipated += hp.integrate(d["dissipation"]) if "dissipation" in d else 0.0 if known else math.nan
        stored = hp.integrate(d["energy"]) if known else math.nan
        if hp.added is not None:
            stored += 0.5 * float(r.u @ (hp.added @ r.u))
        a.f, a.rest, a.u = r.load.copy(), r.reactions.copy(), r.u.copy()
        a.forces = max(a.forces, float(np.abs(r.load).sum()), float(np.abs(r.reactions).sum()))
        return {"loads": a.loads, "supports": a.supports, "expansion": a.expansion, "stored": stored - a.before,
                "dissipated": a.dissipated}

    def _go_on(self, t: float) -> None:
        """What the next step has to know of the one that ended at ``t``: the factors, and the largest force so far. If
        a part has let go of its loads and only moves, no residual is small beside its present forces."""
        a, last = self.sums, self.hp._last
        a.factors = np.array([c(t) for c in self.courses])
        a.largest = max(a.largest, 0.0 if last is None else float(last.fmax))

    def _pushed(self, r: StepResult, free: np.ndarray) -> np.ndarray:
        """(points, 3): Ĉ Ŝ − Ŵ I along the axes for each volume of the undeformed body, the work of the stresses when
        the material stretches there by itself (Ŝ, Ŵ: of the law, which sees F̂ = F F*⁻¹, F* = I + free strain)."""
        H = self.hp.gradient(r.u[:self.model.n])
        n, d = H.shape[0] * H.shape[1], H.shape[-1]
        F = np.zeros((n, 3, 3))
        F[:] = np.eye(3)
        F[:, :d, :d] += H.reshape(n, d, d)
        if "thickness_strain" in r.diagnostics:
            F[:, 2, 2] += r.diagnostics["thickness_strain"].reshape(-1)
        s = r.stress.reshape(n, -1)
        if s.shape[1] == 3 and self.model.plane == "strain":
            s = np.stack([s[:, 0], s[:, 1], r.diagnostics["S_zz"].reshape(-1), s[:, 2]], axis=1)
        S = stress_tensor(s)
        out = np.einsum("nki,nkj,njl->nil", F, F, S)                     # C S, of which the diagonal does this work
        W = r.diagnostics["energy"].reshape(-1) if "energy" in r.diagnostics else np.zeros(n)
        turned = np.eye(3) + (free if free.ndim == 3 else np.einsum("ni,ij->nij", free, np.eye(3)))
        out = np.einsum("nij,njk->nik", np.linalg.inv(turned), np.einsum("nij,njk->nik", out, turned))
        return np.asarray(np.einsum("nii->ni", out) - W[:, None])

    def _state(self, t: float, r: StepResult, work: dict[str, float]) -> PartState:
        assert r.load is not None
        warm = [c(t) * self.model.thermal[k] for k, c in zip(self.cases, self.courses, strict=True)
                if k in self.model.thermal]
        warm += [] if self.warming is None else [self.warming.copy()]
        return PartState(t, r.u, r.load, r.reactions, self._stress(r), self._plastic(), self.model._sum(warm)
                         if warm else None, work, r.negative,
                         digest({"u": r.u, "state": dict(self.hp.store.committed)}), self._fresh(),
                         None if self.hp.thin is None else self.hp.thin.alpha.copy())

    # ------------------------------------------------------------------ history
    def run(self, courses: Mapping[str, Course | float], step: float, report: Mapping[str, float],
            smallest: float | None = None, tol: float = 1e-10, max_iter: int = 25,
            say: Callable[[str], None] | None = None, beyond: Beyond | None = None) -> HistorySolution:
        """From the present state through the times of ``report`` (name → time) with steps of at most ``step``; module
        notes. ``courses``: load case → :class:`Course` or a constant factor, one for every case of the model. ``tol``:
        largest residual over the largest force. ``beyond``: what comes after that."""
        unknown, missing = sorted(set(courses) - set(self.cases)), [c for c in self.cases if c not in courses]
        if unknown or missing:
            what = f"no load case {unknown[0]!r}" if unknown else f"the load case {missing[0]!r} has no course"
            raise ModelError(f"{what}; there are {', '.join(self.cases)}")
        self.courses = [_course(courses[c]) for c in self.cases]
        if self.before is not None and self.settled is None and report:
            self._settle(step, tol, max_iter)
        if self.hp.thin is not None:
            self.hp.thin.forget()
        start = self.t
        if not report or not min(report.values()) > start:
            raise ModelError(f"the times to report come after the present one, {start:g}")
        end = max(report.values())
        if not step > 0.0:
            raise ModelError("a history needs steps > 0")
        if beyond is not None:
            self._can_go_on(beyond, report)
        events = np.unique([*report.values(), *(t for c in self.courses for t in c.times if start < t < end)])
        events = events[np.concatenate([[True], np.diff(events) > 1e-12 * end])]
        states: dict[str, PartState] = {}
        latest: list[Any] = []
        path, stopped = HistoryPath(True, start), ""

        def at(t: float) -> dict[str, Any]:
            asked = any(abs(t - v) <= 1e-12 * end for v in report.values())
            return {**self._at(self.courses, t), "stability": asked}

        def watch(t: float, r: StepResult) -> None:
            free = self._at(self.courses, t).get("free_strain")
            work = self._account(r, free)
            self._go_on(t)
            latest[:] = [t, r, work]
            self.log.append(self._row(t, r, work))
            for name, v in report.items():
                if abs(t - v) <= 1e-12 * end:
                    states[name] = self._state(t, r, work)
                    if self.hp.thin is not None:
                        self.hp.thin.forget()
            tell()

        def tell(more: str = "") -> None:
            if say is not None:
                q = self.log[-1]
                say(f"t = {q['t']:.6g}{more}: {q['iterations']} iterations, displacement {q['displacement']:.5g}, "
                    f"von Mises {q['von Mises']:.5g}")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SmallStrainWarning)                           # the log has what is outside
            for t in events.tolist():
                before = len(self.log)
                path = self.hp.advance(t, min(step, t - self.t), at, dt_min=smallest, keep="last", watch=watch,
                                       how=self.how, tol=tol, max_iter=max_iter, energy=True)
                self._rejections(path, before)
                if not path.ok:
                    stopped = path.reason
                    break
        found: Path | None = None
        if beyond is not None and (latest or not stopped):
            found = self._beyond(beyond, step, states, self._state(*latest), tol, tell)
        elif stopped:
            if not latest:
                raise ModelError(f"the history does not get beyond t = {start:g}: {stopped}")
            if not any(s.t == latest[0] for s in states.values()):
                states[f"last state, t = {latest[0]:.6g}"] = self._state(*latest)
        return HistorySolution(self, states, stopped, found)

    def _can_go_on(self, b: Beyond, names: Mapping[str, float]) -> None:
        """Whether the factor of this case can be an unknown."""
        if b.case not in self.cases:
            raise ModelError(f"beyond: no load case {b.case!r}; there are {', '.join(self.cases)}")
        c = self.cases.index(b.case)
        if np.any(self.u0[:, c]):
            raise ModelError(f"beyond: {b.case!r} moves supports; its own steps go past the largest load")
        if c in self.warm:
            raise ModelError(f"beyond: {b.case!r} heats the part; only the factor of forces can be found")
        if not (self.dead[:, c].any() or any(k == c for k, *_ in self.pressures)):
            raise ModelError(f"beyond: {b.case!r} has no forces")
        if not (b.displacement > 0.0 and b.points > 0):
            raise ModelError("beyond: a displacement > 0 and points > 0")
        if set(names) & set(self._two(b)):
            raise ModelError(f"beyond: the names {', '.join(self._two(b))} are for the states of the path")

    @staticmethod
    def _two(b: Beyond) -> tuple[str, str]:
        return f"limit of {b.case}", f"beyond, {b.case}"

    def _beyond(self, b: Beyond, step: float, states: dict[str, PartState], begin: PartState, tol: float,
                tell: Callable[[str], None]) -> Path:
        """Follow the part with the factor of ``b.case`` as an unknown (module notes)."""
        c, hp, start = self.cases.index(b.case), self.hp, self.t
        n = self.model.mesh.dim * self.model.mesh.n_nodes

        def far(u: np.ndarray) -> float:
            return float(np.linalg.norm(u[:n].reshape(-1, self.model.mesh.dim), axis=1).max())
        now, factor = far(hp.u), self.courses[c](start)
        if not b.displacement > now:                                                # no reason to lose the history
            return Path(b.case, start, None, None, None, factor, False, f"the part had moved by {now:.6g} before, "
                        f"more than {b.displacement:g}", None, None, (), 0)
        here = [k(start) for k in self.courses]
        self.courses = [Course([*k.times[k.times < start], start], [*k.factors[k.times < start], v])
                        for k, v in zip(self.courses, here, strict=True)]
        grows = [(facets, p) for k, facets, p in self.pressures if k == c]
        rest = self._at([Course([0.0], [0.0 if k == c else v]) for k, v in enumerate(here)], start)
        rest["followers"] = [f for f, (k, *_) in zip(rest["followers"], self.pressures, strict=True) if k != c]
        try:
            way = hp.moves(self.dead[:, c], grows, rest["conditions"], step)                      # the first direction
        except LinearSolveFailure:                                                    # it stands at its largest load
            assert hp._last is not None
            way = hp._last.du
        first = float(np.linalg.norm(way[rest["conditions"][1]])) / far(way) * (b.displacement - now) / b.points
        limit, last = self._two(b)
        seen: list[tuple[float, float, int | None]] = [(start, factor, None)]
        kept: list[PartState] = [begin]                                                   # of the point before this one
        top: tuple[float, PartState] = (factor, begin)                                          # the largest factor yet

        def watch(t: float, lam: float, r: StepResult) -> None:
            nonlocal top
            k = self.courses[c]
            self.courses[c] = Course([*k.times, t], [*k.factors, lam])
            work = self._account(r, rest.get("free_strain"))
            self._go_on(t)
            self.log.append(self._row(t, r, work))
            if limit not in states and lam < top[0] - _FLAT * abs(top[0]):
                states[limit] = top[1]
            seen.append((t, lam, r.negative))
            kept[0] = self._state(t, r, work)
            if lam > top[0]:
                top = lam, kept[0]
            tell(f", {b.case} times {lam:.6g}")
        before = len(self.log)
        path = hp.beyond(self.dead[:, c], factor, first, lambda u, lam: far(u) >= b.displacement, watch, step,
                         rest["conditions"], rest["f_ext"], grows, rest["followers"], rest.get("free_strain"),
                         max(tol, 1e-9), 10 * b.points)
        if len(self.log) == before:
            raise ModelError(f"beyond: no step from t = {start:g} on: {path.reason}")
        self.log[before]["rejected"] = path.rejected
        states[last] = kept[0]
        lam, falls = np.array([q[1] for q in seen]), limit in states
        rise = np.concatenate([[np.inf], np.diff(lam)])                                    # it grew up to the start
        flat = np.abs(rise) <= _FLAT * np.abs(lam).max()
        way_of = np.sign(rise)
        for j in np.flatnonzero(flat):                                                # a factor that stands goes no way
            way_of[j] = way_of[j - 1]
        turn = np.append(way_of[1:] != way_of[:-1], False)
        singular = flat | np.append(flat[1:], False)                            # the sign of a pivot there is rounding
        more = [j for j in range(1, len(seen) - 1)
                if not singular[j] and (seen[j][2] or 0) > int(turn[:j + 1].sum())]
        so_far = np.maximum.accumulate(lam)
        below = np.flatnonzero(lam < so_far - _FLAT * np.abs(so_far))
        i = int(np.argmax(lam[:below[0]])) if falls else 0
        half = int(np.searchsorted(path.control, 0.5 * path.control[-1]))
        still = bool(not falls and len(lam) > 8 and abs(lam[-1] - lam[half]) < _STILL * abs(lam[-1]))
        other = None if not more else (float(lam[more[0] - 1]), float(lam[more[0]]))
        return Path(b.case, start, float(lam[i]) if falls else None, seen[i][0] if falls else None,
                    float(lam[i:].min()) if falls else None, float(lam[-1]), still, path.reason,
                    other, seen[more[0]][0] if more else None, (limit, last) if falls else (last,), path.rejected)

    def _row(self, t: float, r: StepResult, work: dict[str, float]) -> dict[str, Any]:
        """One line of the log."""
        m, s = self.model, self._stress(r)
        assert r.record is not None
        plastic = self._plastic()
        assert r.load is not None
        now = PartState(t, r.u, r.load, r.reactions, s, None, None, work, None, "", np.zeros(0, bool))
        one = HistorySolution(self, {"now": now}, "")
        return {"t": t, "iterations": r.iterations, "start": r.start, "residual": r.record.residuals[-1],
                "rejected": 0, "displacement": float(np.linalg.norm(one.displacement(), axis=1).max()),
                "von Mises": float(von_mises_of(s, m.plane).max()),
                "plastic strain": None if plastic is None else float(plastic.max()), **work,
                "reactions": {k: [float(v) for a in one.reaction(k) for v in a] for k in m.supports()},
                "outside": r.outside}

    def _rejections(self, path: HistoryPath, first: int) -> None:
        """Failed attempts, counted with the accepted step that came after them."""
        i, n = first, 0
        for q in path.records:
            if not q.converged:
                n += 1
            elif i < len(self.log):
                self.log[i]["rejected"], n, i = n, 0, i + 1


@dataclass
class HistorySolution(ModelSolution):
    """States of a part at the times that were asked for. A state is a case with its name, so that whatever reads a
    :class:`~toporlogy.fem.mesh.model.ModelSolution` reads this one: stresses, reactions, cuts, smooth stresses,
    reports. ``states``: name → :class:`PartState`; ``log``: one entry for every accepted step; ``stopped``: why the
    history ended before its last time, or nothing; ``beyond``: the :class:`Path` after that, if it was asked for. The
    balance of a state is measured by the largest forces so far."""

    part: PartHistory = field(repr=False, default=None)  # type: ignore[assignment]
    states: dict[str, PartState] = field(default_factory=dict)
    stopped: str = ""
    log: list[dict[str, Any]] = field(default_factory=list)
    beyond: Path | None = None
    settled: Settled | None = None

    def __init__(self, part: PartHistory, states: dict[str, PartState], stopped: str, beyond: Path | None = None
                 ) -> None:
        self.part, self.states, self.stopped, self.log = part, dict(states), stopped, list(part.log)
        self.beyond, self.settled = beyond, part.settled
        self.most = part.sums.forces or 1.0                                # sum of the nodal forces when it was largest
        self.rest = np.stack([s.rest for s in states.values()], axis=1)
        n = part.model.n_total
        super().__init__(part.model, list(states), np.stack([s.u for s in states.values()], axis=1),
                         np.stack([s.f for s in states.values()], axis=1), sp.csr_matrix((n, n)), part.whole,
                         part.groups, {"method": "history", "unknowns": len(part.reduction.masters),
                                      "steps": len(part.log)},
                         {k: s.thermal for k, s in states.items() if s.thermal is not None})

    def __post_init__(self) -> None:
        self.multipliers, self.multiplier_residual = self.reduction.multipliers(self.rest)

    @property
    def large(self) -> bool:
        return self.part.large

    def state(self, case: str | None = None) -> PartState:
        return self.states[self.names[self._c(case)]]

    def _forces(self, c: int) -> float:
        return self.most

    def combined(self, combinations: Mapping[str, Mapping[str, float]]) -> ModelSolution:
        raise ModelError("states of a history do not add up; put the loads together in one history")

    def _resultant(self, f: np.ndarray, about: Any = None, case: int = 0) -> tuple[np.ndarray, np.ndarray]:
        groups = self.model.unknowns()
        if self.large:                                                               # the forces act where the part is
            u = self.U[:self.model.n, case].reshape(-1, self.model.dim)
            groups = (replace(groups[0], places=groups[0].places + u), *groups[1:])
        return resultant(groups, f, about)

    def energy(self, case: str | None = None) -> float:
        """Energy stored in the body and the springs."""
        return self.state(case).work["stored"]

    def digests(self) -> dict[str, str]:
        """State → digest of the part, its laws, the courses, and the times of the steps up to it."""
        one = self.part.fingerprint()
        course = [[c.times, c.factors] for c in self.part.courses]
        return {k: digest({"part": one, "courses": course, "times": [q["t"] for q in self.log if q["t"] <= s.t]})
                for k, s in self.states.items()}

    # ------------------------------------------------------------------ fields
    def _spread(self, v: np.ndarray, degree: int | None, geometry: kn.Geometry | None, cells: np.ndarray | None
                ) -> np.ndarray:
        """Values ``v`` (cells, own points, k) at other points of the cells: those of the polynomial of one degree less
        than the displacements that comes closest to them."""
        hp, ref = self.part.hp, self.model.mesh.ref
        own = hp.geom.rule
        x = own.points if geometry is None and degree is None else rule(ref.cell, int(degree or 0)).points \
            if geometry is None else geometry.rule.points
        w = v if cells is None else v[cells]
        if x.shape == own.points.shape and np.abs(x - own.points).max() < 1e-12:
            return np.array(w)
        return np.asarray(np.einsum("pq,eqk->epk", to_points(ref, own, x), w))

    def stress(self, case: str | None = None, degree: int | None = None, geometry: kn.Geometry | None = None,
               cells: np.ndarray | None = None) -> np.ndarray:
        """True stress (cells, points, k) of the accepted state: at the points of the stiffness rule as the laws gave
        it, elsewhere in the cells from there (:meth:`_spread`). k = 6, in the plane 3, around an axis 4."""
        s = self.full_stress(case, degree, geometry, cells)
        return s[..., [0, 1, 3]] if self.model.dim == 2 and self.model.plane == "strain" else s

    def full_stress(self, case: str | None = None, degree: int | None = None, geometry: kn.Geometry | None = None,
                    cells: np.ndarray | None = None) -> np.ndarray:
        """:meth:`stress` with that across the plane in plane strain (k = 4: xx, yy, zz, xy), as the laws gave it."""
        state = self.state(case)
        out = self._spread(state.stress, degree, geometry, cells)
        pick = np.arange(self.model.mesh.n_cells) if cells is None else np.asarray(cells)
        fresh = np.flatnonzero(state.fresh[pick])
        if (degree is None and geometry is None) or not len(fresh):
            return out
        ref, X = self.model.mesh.ref, self.model.mesh.points[self.model.mesh.cells[pick[fresh]]]
        q = rule(ref.cell, int(degree or 0)) if geometry is None else geometry.rule
        own = self.part.hp.geom.rule.points
        if q.points.shape == own.shape and np.abs(q.points - own).max() < 1e-12:
            return out
        g = kn.geometry(ref, X, q, check=False)
        if self.part.large:
            calm = self.part.calm(state, g, pick[fresh])
            fresh, g = fresh[calm], kn.part_of(g, calm)

        def ask(some: np.ndarray) -> None:
            """The laws in ``some`` cells, and not in those where one of them has no answer (a rubber that locks)."""
            try:
                out[fresh[some]] = self.part.stress_there(state, kn.part_of(g, some), pick[fresh[some]])
            except ConstitutiveFailure:
                if len(some) > 1:
                    ask(some[:len(some) // 2])
                    ask(some[len(some) // 2:])
        if len(fresh):
            ask(np.arange(len(fresh)))
        return out

    def plastic_strain(self, case: str | None = None, degree: int | None = None, geometry: kn.Geometry | None = None,
                       cells: np.ndarray | None = None) -> np.ndarray | None:
        """Equivalent plastic strain (cells, points), as :meth:`stress`; None if no law has one."""
        p = self.state(case).plastic
        return None if p is None else self._spread(p[..., None], degree, geometry, cells)[..., 0]

    def left(self) -> dict[str, tuple[float, Excess]]:
        """What left its range of validity: quantity (with the name of a material before it, if it is its range) →
        (first time, the largest excess)."""
        out: dict[str, tuple[float, Excess]] = {}

        def far(x: Excess) -> float:
            return max(x.low - x.value, x.value - x.high)
        for q in self.log:
            for x in q["outside"]:
                key = f"{x.of}: {x.quantity}" if x.of else x.quantity
                t, most = out.get(key, (q["t"], x))
                out[key] = t, x if (far(x) >= far(most) if x.of else abs(x.value) >= abs(most.value)) else most
        return out

    def imbalance(self, case: str | None = None) -> float:
        """|work − expansion − stored − dissipated| over the largest of the works so far (module notes)."""
        w = self.state(case).work
        size = max(max(abs(q["loads"]), abs(q["supports"]), abs(q["expansion"])) for q in self.log)
        rest = w["loads"] + w["supports"] - w["expansion"] - w["stored"] - w["dissipated"]
        return abs(rest) / size if size > 0.0 else 0.0
