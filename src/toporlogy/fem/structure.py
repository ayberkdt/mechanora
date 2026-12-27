"""One description of a linear structure, K u = f under conditions C u = d, for grids, meshes, shells and frames
(``docs/foundation_plan/adr/ADR-002_common_structure.md``, ``docs/foundations/prereg/FD_C01_structure.md``).

A :class:`LinearStructure` answers seven questions: what its unknowns are (:class:`Unknowns`), its stiffness and mass
over all of them, its load cases, how the conditions reduce them (u = T z + u₀,
:class:`~toporlogy.fem.mesh.constraints.Reduction`), what kind of matrix the stiffness is, and a digest of the whole.
:class:`~toporlogy.fem.mesh.model.ElasticModel` (a part on a mesh) and :class:`~toporlogy.fem.frame.Frame` (bars and
beams) answer them themselves; :class:`GridStructure` and :class:`ShellStructure` do it for a voxel design and a layered
shell, with the element matrices and supports of those objects, and :class:`MatrixStructure` for bare matrices.

What works for one of them works for all:

* :func:`static_solution`: displacements of all load cases, forces of the conditions K u − f, energy;
* :func:`free_motions`: motions that cost no energy and that no condition stops, found piece by piece;
* :func:`check_structure`: what has to hold for any linear structure, measured
  (as :func:`toporlogy.core.conformance.check_law` does for material laws);
* :func:`toporlogy.fem.modal_analysis.structural_model`: the same structure for the dynamics.

**Conventions.** Unknowns are numbered node by node, components of a node next to each other. Small displacements and
rotations; a rotation is a vector in radians. Loads and the forces of conditions act on the structure. Tension is
positive. Units are those of the caller; ``unit`` of an unknown is its dimension in the words of
:mod:`toporlogy.configuration.units`.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Protocol, runtime_checkable

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from toporlogy.core.conformance import LawFinding
from toporlogy.core.digest import digest
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.solvers.diagnostics import symmetric_pivots
from toporlogy.solvers.linear_system import solve_linear

__all__ = ["KINDS", "GridStructure", "LinearStructure", "MatrixStructure", "ShellStructure", "StaticSolution",
           "Unknowns", "check_structure", "free_motions", "motions_of_the_whole", "resultant", "static_solution"]

KINDS = ("spd", "symmetric_indefinite", "general")
"""Kinds of the stiffness after the conditions are eliminated: positive definite, symmetric, neither."""


@dataclass(frozen=True)
class Unknowns:
    """A group of unknowns: unknown ``first + i · step + c`` is component ``c`` at place ``i``.

    ``quantity``: displacement, rotation, shortening, pressure, temperature. ``unit``: its dimension (``"length"``,
    ``"1"``). ``places`` (m, dim). ``step`` 0: the group stands alone, as many as it has components. ``owner``: the name
    of a reference point or bolt, empty for the nodes. The component ``"r"`` is a displacement away from the axis x = 0
    of a body of revolution: the forces of a ring outwards have no resultant, and the body moves as a whole along y
    only."""

    quantity: str
    components: tuple[str, ...]
    unit: str
    places: np.ndarray
    first: int = 0
    step: int = 0
    owner: str = ""

    @property
    def between(self) -> int:
        """Numbers from one place to the next."""
        return self.step or len(self.components)

    def numbers(self, at: Any = None, components: Sequence[str] | None = None) -> np.ndarray:
        """(m, components) numbers of the unknowns at the places ``at`` (default all)."""
        i = np.arange(len(self.places)) if at is None else np.asarray(at, np.int64)
        names = self.components if components is None else tuple(components)
        missing = [c for c in names if c not in self.components]
        if missing:
            raise ValueError(f"{self.quantity} has the components {', '.join(self.components)}, not {missing[0]!r}")
        c = np.array([self.components.index(v) for v in names], np.int64)
        return np.asarray(self.first + self.between * i[:, None] + c)


@runtime_checkable
class LinearStructure(Protocol):
    """See the module notes. ``grounded``: springs tie the structure to the ground, so that K resists rigid motions."""

    kind: str

    @property
    def grounded(self) -> bool: ...

    def unknowns(self) -> tuple[Unknowns, ...]: ...

    def stiffness(self) -> sp.csr_matrix: ...

    def mass(self) -> sp.csr_matrix: ...

    def loads(self) -> tuple[list[str], np.ndarray]: ...

    def reduce(self, cases: Sequence[str]) -> Reduction: ...

    def fingerprint(self) -> str: ...


# ----------------------------------------------------------------------------------------------- motions and resultants
def _dim(groups: Sequence[Unknowns]) -> int:
    dims = {g.places.shape[1] for g in groups}
    if len(dims) != 1:
        raise ValueError(f"the unknowns are at places of {' and '.join(map(str, sorted(dims)))} coordinates")
    return int(dims.pop())


def _cross_rows(dim: int, r: np.ndarray) -> np.ndarray:
    """(m, dim, 1 or 3) matrices A(r) with A θ = θ × r."""
    if dim == 2:
        return np.stack([-r[:, 1], r[:, 0]], axis=1)[:, :, None]
    o = np.zeros(len(r))
    x, y, z = r.T
    return np.stack([np.stack([o, z, -y], axis=1), np.stack([-z, o, x], axis=1), np.stack([y, -x, o], axis=1)], axis=1)


def motions_of_the_whole(groups: Sequence[Unknowns], about: Any = None) -> np.ndarray:
    """(n, 3 or 6) unit translations and unit rotations about a point (default the origin) of all unknowns; zero for
    quantities that a rigid motion does not touch."""
    dim, n = _dim(groups), sum(len(g.places) * len(g.components) for g in groups)
    turns = 1 if dim == 2 else 3
    p = np.zeros(dim) if about is None else np.asarray(about, float)
    R = np.zeros((n, dim + turns))
    axes = {c: i for i, c in enumerate("xyz"[:dim])}
    for g in groups:
        at = g.numbers()
        if g.quantity == "displacement" and "r" in g.components:
            R[at[:, g.components.index("y")], 1] = 1.0
        elif g.quantity == "displacement":
            arm = _cross_rows(dim, g.places - p)
            for c, name in enumerate(g.components):
                R[at[:, c], axes[name]] = 1.0
                R[at[:, c], dim:] = arm[:, axes[name]]
        elif g.quantity == "rotation":
            for c, name in enumerate(g.components):
                R[at[:, c], dim + (0 if dim == 2 else axes[name])] = 1.0
    return R


def resultant(groups: Sequence[Unknowns], f: np.ndarray, about: Any = None) -> tuple[np.ndarray, np.ndarray]:
    """Force (dim,) and moment (1 or 3,) about a point of the generalised forces ``f`` (n,) or (n, k): Rᵀ f."""
    dim = _dim(groups)
    v = motions_of_the_whole(groups, about).T @ np.asarray(f, float)
    return v[:dim], v[dim:]


def _pieces(K: sp.csr_matrix, active: np.ndarray, groups: Sequence[Unknowns]) -> np.ndarray:
    """(n, m) candidates for motions without energy: the rigid motions of every connected piece of K, and unit vectors
    for unknowns that have no stiffness of their own."""
    n = K.shape[0]
    X = np.concatenate([g.places for g in groups])
    size = float(np.ptp(X, axis=0).max()) or 1.0
    R = motions_of_the_whole(groups, X.mean(axis=0))
    dim = X.shape[1]
    R[:, dim:] /= size
    count, piece = connected_components(K, directed=False)
    on = np.zeros(n, bool)
    on[active] = True
    empty = np.diff(K.indptr) == 0
    empty |= np.asarray(abs(K).sum(axis=1)).ravel() == 0.0
    cols = []
    whole = on & ~empty
    order = np.argsort(piece[whole], kind="stable")
    rows = np.flatnonzero(whole)[order]
    ends = np.flatnonzero(np.diff(piece[rows], prepend=-1, append=count))
    for a, b in zip(ends[:-1].tolist(), ends[1:].tolist(), strict=True):
        V = np.zeros((n, R.shape[1]))
        V[rows[a:b]] = R[rows[a:b]]
        keep = np.linalg.norm(V, axis=0) > 0.0
        Q, s, _ = np.linalg.svd(V[:, keep], full_matrices=False)                        # a straight frame has five
        cols.append(Q[:, s > 1e-10 * s.max(initial=0.0)])
    alone = np.flatnonzero(on & empty)
    if len(alone):
        V = np.zeros((n, len(alone)))
        V[alone, np.arange(len(alone))] = 1.0
        cols.append(V)
    return np.hstack(cols) if cols else np.zeros((n, 0))


def free_motions(s: LinearStructure, reduction: Reduction | None = None, tol: float = 1e-7) -> np.ndarray:
    """(n, m) motions of whole pieces that no condition stops and that cost no energy; m = 0 for a structure that is
    held. A mechanism inside a piece (a hinge too many) is no motion of a whole piece: the solution finds it."""
    red = s.reduce(s.loads()[0]) if reduction is None else reduction
    K = sp.csr_matrix(s.stiffness())
    V = _pieces(K, red.universe, s.unknowns())
    if not V.shape[1]:
        return V
    parts = []
    if red.C_used.shape[0]:
        C = red.C_used
        row = np.maximum(np.asarray(np.sqrt(C.multiply(C).sum(axis=1))).ravel(), 1e-300)
        A = np.asarray((sp.diags(1.0 / row) @ C) @ V)
        parts.append(A * np.sqrt(V.shape[0] / len(A)))
    if s.grounded:
        parts.append(np.asarray(K @ V) / max(float(abs(K).max()), 1e-300))
    if not parts:
        return V
    A = np.vstack(parts)
    A = np.linalg.qr(A, mode="r") if len(A) > A.shape[1] else A
    _, sv, Vt = np.linalg.svd(A, full_matrices=True)
    sv = np.concatenate([sv, np.zeros(V.shape[1] - len(sv))])
    return np.asarray(V @ Vt[sv < tol * max(1.0, float(sv.max(initial=0.0)))].T)


# ----------------------------------------------------------------------------------------------- the static solution
@dataclass
class StaticSolution:
    """Displacements ``U`` (n, cases), ``conditions`` K U − F: the forces of the conditions on the structure, zero up to
    rounding where none acts; the ``reduction`` that was used; the digest ``model`` of the structure."""

    groups: tuple[Unknowns, ...]
    cases: tuple[str, ...]
    U: np.ndarray
    F: np.ndarray
    conditions: np.ndarray
    reduction: Reduction
    model: str
    info: dict[str, Any] = field(default_factory=dict)

    def _case(self, case: str | None) -> int:
        if case is None:
            return 0
        if case not in self.cases:
            raise ValueError(f"no load case {case!r}; there are {', '.join(self.cases)}")
        return self.cases.index(case)

    def values(self, quantity: str = "displacement", case: str | None = None, owner: str = "") -> np.ndarray:
        """(places, components) of one quantity."""
        g = [g for g in self.groups if g.quantity == quantity and g.owner == owner]
        if not g:
            known = sorted({f"{v.quantity}{' of ' + v.owner if v.owner else ''}" for v in self.groups})
            raise ValueError(f"no {quantity}{' of ' + owner if owner else ''}; there are {', '.join(known)}")
        return np.asarray(self.U[:, self._case(case)][g[0].numbers()])

    def held(self, case: str | None = None, about: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """Force and moment of all conditions together."""
        return resultant(self.groups, self.conditions[:, self._case(case)], about)

    def energy(self, case: str | None = None) -> float:
        """½ uᵀ K u."""
        c = self._case(case)
        return 0.5 * float(self.U[:, c] @ (self.conditions[:, c] + self.F[:, c]))


def _held(s: LinearStructure, red: Reduction) -> None:
    free = free_motions(s, red)
    if free.shape[1]:
        raise MechanismError(f"the structure can move without strain ({free.shape[1]} way"
                             f"{'s' if free.shape[1] > 1 else ''}): {_in_words(s.unknowns(), free[:, -1])}. "
                             "Add supports or connections")


def _look_for_a_mechanism(s: LinearStructure, red: Reduction, K: sp.csr_matrix) -> None:
    """Raise :class:`~toporlogy.fem.mechanisms.MechanismError` if a system that was not solved belongs to a structure
    that can move inside (a hinge too many, a bar too few), with the place where it moves most."""
    if s.kind != "spd":
        return
    d = 1.0 / np.sqrt(np.maximum(np.abs(K.diagonal()), 1e-300 + 1e-15 * float(np.abs(K.diagonal()).max())))
    A = sp.csc_matrix(sp.diags(d) @ K @ sp.diags(d))
    v = np.random.default_rng(0).normal(size=A.shape[0])
    lu = splu(A + 1e-10 * sp.identity(A.shape[0], format="csc"))
    for _ in range(4):
        v = lu.solve(v)
        v /= np.linalg.norm(v)
    if float(v @ (A @ v)) < 1e-11:
        u = np.asarray(red.T @ (d * v)).reshape(-1)
        raise MechanismError("the structure can move inside without strain, most of all "
                             f"{_in_words(s.unknowns(), u)}. Add a member, a support or a stiff joint")


def _in_words(groups: Sequence[Unknowns], v: np.ndarray) -> str:
    """The largest part of a motion."""
    worst = max(groups, key=lambda g: float(np.abs(v[g.numbers()]).max(initial=0.0)))
    a = np.abs(v[worst.numbers()])
    i, c = np.unravel_index(int(np.argmax(a)), a.shape)
    at = ", ".join(f"{x:.4g}" for x in worst.places[i])
    return f"{worst.quantity} {worst.components[c]} at ({at}){' of ' + worst.owner if worst.owner else ''}"


def static_solution(s: LinearStructure, method: str = "auto") -> StaticSolution:
    """All load cases of a structure. A structure that can still move is refused
    (:class:`~toporlogy.fem.mechanisms.MechanismError`), and so is an answer that is not exact enough
    (:class:`~toporlogy.solvers.linear_system.NotSolved`). ``method``: that of
    :class:`~toporlogy.solvers.linear_system.LinearSolver`, whose report is ``info["solve"]``."""
    if s.kind not in KINDS:
        raise ValueError(f"kind of a structure: {' | '.join(KINDS)}, got {s.kind!r}")
    names, F = s.loads()
    red = s.reduce(names)
    if not F.any() and not red.u0.any():
        raise ValueError("the structure has no load")
    _held(s, red)
    K = sp.csr_matrix(s.stiffness())
    fr = red.reduce_load(K, F)
    z: np.ndarray = np.zeros((0, F.shape[1]))
    info: dict[str, Any] = {"unknowns": len(red.masters), "solve": None}
    if len(red.masters):
        Kr = red.reduce_matrix(K)
        answer = solve_linear(Kr, fr, s.kind, method)
        if not answer.report.ok:
            _look_for_a_mechanism(s, red, Kr)
        z, info["solve"] = answer.x.reshape(fr.shape), answer.report
    U = red.expand(z)
    U = np.broadcast_to(U if U.ndim == 2 else U[:, None], F.shape).copy()
    return StaticSolution(s.unknowns(), tuple(names), U, F, np.asarray(K @ U) - F, red, s.fingerprint(), info)


# ----------------------------------------------------------------------------------------------- the adapters
def _cases(loads: Any, n: int) -> tuple[list[str], np.ndarray]:
    """Names and columns of loads given as a table name → (n,) or as an array (n,) or (n, k)."""
    if loads is None:
        return ["load"], np.zeros((n, 1))
    if isinstance(loads, Mapping):
        if not loads:
            raise ValueError("an empty table of load cases")
        names = [str(k) for k in loads]
        F = np.stack([np.asarray(v, float).reshape(-1) for v in loads.values()], axis=1)
    else:
        F = np.asarray(loads, float)
        F = F[:, None] if F.ndim == 1 else F
        names = ["load"] if F.shape[1] == 1 else [f"load {i + 1}" for i in range(F.shape[1])]
    if F.shape[0] != n or not np.isfinite(F).all():
        raise ValueError(f"loads must be {n} finite numbers per case, got {F.shape}")
    return names, F


class MatrixStructure:
    """A structure given by its matrices: ``groups`` of unknowns, stiffness ``K`` and mass ``M`` over all of them (None:
    no mass), ``loads`` as in :class:`GridStructure`, unknowns ``held`` at zero."""

    def __init__(self, groups: Sequence[Unknowns], K: Any, M: Any = None, loads: Any = None, held: Any = (),
                 kind: str = "spd", grounded: bool = False) -> None:
        self.groups, self.K = tuple(groups), sp.csr_matrix(K, dtype=float)
        self.n = int(self.K.shape[0])
        self.M = sp.csr_matrix((self.n, self.n)) if M is None else sp.csr_matrix(M, dtype=float)
        self.names, self.F = _cases(loads, self.n)
        self.held, self.kind, self._grounded = np.unique(np.asarray(held, np.int64)), kind, bool(grounded)

    @property
    def grounded(self) -> bool:
        return self._grounded

    def unknowns(self) -> tuple[Unknowns, ...]:
        return self.groups

    def stiffness(self) -> sp.csr_matrix:
        return self.K

    def mass(self) -> sp.csr_matrix:
        return self.M

    def loads(self) -> tuple[list[str], np.ndarray]:
        return list(self.names), self.F

    def reduce(self, cases: Sequence[str]) -> Reduction:
        return LinearConstraints.fix(self.n, self.held).eliminate(np.arange(self.n))

    def fingerprint(self) -> str:
        return digest({"unknowns": list(self.groups), "K": self.K, "M": self.M, "held": self.held, "kind": self.kind,
                       "cases": self.names, "F": self.F})


class GridStructure:
    """A voxel design with the moduli ``E`` of its active elements (one, or (n_active,)) as a structure. ``physics``: an
    :class:`~toporlogy.fem.elastic.Elasticity`, with oblique supports and springs if it has them
    (:class:`~toporlogy.boundary.constrained.ConstrainedElasticity`). ``loads``: a table name → (ndof,), or an array.
    ``density``: one or one per active element."""

    kind = "spd"

    def __init__(self, physics: Any, E: Any = 1.0, loads: Any = None, density: Any = 0.0) -> None:
        self.physics, self.domain = physics, physics.domain
        self.n = int(self.domain.ndof)
        self.E, self.density = (self._per_element(v, w) for v, w in ((E, "moduli"), (density, "densities")))
        self.names, self.F = _cases(loads, self.n)
        self.sets: Any = getattr(physics, "constraints", None)                     # local axes and springs of supports

    def _per_element(self, v: Any, what: str) -> np.ndarray:
        a = np.asarray(v, float)
        m = len(self.physics.elements)
        if a.shape not in ((), (m,)) or not np.isfinite(a).all() or (a < 0.0).any():
            raise ValueError(f"{what}: one number >= 0 or {m}, one per active element, got shape {a.shape}")
        return np.broadcast_to(a, (m,)).copy()

    @property
    def grounded(self) -> bool:
        return self.sets is not None and len(self.sets.spring_nodes) > 0

    def unknowns(self) -> tuple[Unknowns, ...]:
        d = self.domain
        return (Unknowns("displacement", tuple("xyz"[:d.dim]), "length", np.asarray(d.node_coords(), float)),)

    def stiffness(self) -> sp.csr_matrix:
        p = self.physics
        KE = p.KE if p.ke_index is None else p.KE[p.ke_index]
        K = Pattern(p.edof, (self.n, self.n)).assemble((self.E * p.geom)[:, None, None] * KE)
        if self.sets is None or not self.grounded:
            return K
        dim = self.domain.dim
        dofs = dim * np.asarray(self.sets.spring_nodes, np.int64)[:, None] + np.arange(dim)
        i, j = np.repeat(dofs, dim, axis=1), np.tile(dofs, (1, dim))
        S = sp.csr_matrix((np.asarray(self.sets.spring_K, float).ravel(), (i.ravel(), j.ravel())), shape=K.shape)
        return sp.csr_matrix(K + S)

    def mass(self) -> sp.csr_matrix:
        from toporlogy.fem.modal import element_mass
        if not self.density.any():
            return sp.csr_matrix((self.n, self.n))
        d = self.domain
        size = d.h ** 3 if d.dim == 3 else d.thickness * d.h ** 2
        return Pattern(self.physics.edof, (self.n, self.n)).assemble(
            (self.density * size)[:, None, None] * element_mass(d.dim))

    def loads(self) -> tuple[list[str], np.ndarray]:
        return list(self.names), self.F

    def reduce(self, cases: Sequence[str]) -> Reduction:
        active, dim = self.domain.active_dofs, self.domain.dim
        fixed = np.intersect1d(self.physics.fixed, active)
        C = LinearConstraints.fix(self.n, fixed)
        for node, (axes, k) in (self.sets.frames if self.sets is not None else {}).items():
            for i in range(k):
                C = C + LinearConstraints.mpc(self.n, dim * int(node) + np.arange(dim), axes[:, i])
        return C.eliminate(active)

    def fingerprint(self) -> str:
        d, p = self.domain, self.physics
        sets = None if self.sets is None else {
            "frames": {str(k): [axes, n] for k, (axes, n) in self.sets.frames.items()},
            "springs": [self.sets.spring_nodes, self.sets.spring_K]}
        return digest({"grid": [d.shape, d.h, d.origin, d.thickness], "elements": p.elements, "element": p.element,
                       "D": p.D, "E": self.E, "density": self.density, "fixed": p.fixed, "supports": sets,
                       "cases": self.names, "F": self.F})


class ShellStructure:
    """A :class:`~toporlogy.fem.laminated_shell.LaminatedShell` as a structure: six unknowns per node. ``factor`` of the
    stiffness and of the mass of every element (one number or one per element); ``loads`` as in :class:`GridStructure`.
    """

    kind = "spd"
    grounded = False

    def __init__(self, shell: Any, factor: Any = 1.0, loads: Any = None, density: Any = 1.0) -> None:
        self.shell, self.factor, self.density = shell, shell._factors(factor), density
        self.names, self.F = _cases(loads, shell.ndof)

    def unknowns(self) -> tuple[Unknowns, ...]:
        X = np.asarray(self.shell.mesh.nodes, float)
        return (Unknowns("displacement", ("x", "y", "z"), "length", X, 0, 6),
                Unknowns("rotation", ("x", "y", "z"), "1", X, 3, 6))

    def stiffness(self) -> sp.csr_matrix:
        K = self.shell.assemble(self.factor[:, None, None] * self.shell.KE)
        return sp.csr_matrix(0.5 * (K + K.T))

    def mass(self) -> sp.csr_matrix:
        M = sp.csr_matrix(self.shell.mass_matrix(self.density))
        return sp.csr_matrix(0.5 * (M + M.T))

    def loads(self) -> tuple[list[str], np.ndarray]:
        return list(self.names), self.F

    def reduce(self, cases: Sequence[str]) -> Reduction:
        n = self.shell.ndof
        return LinearConstraints.fix(n, self.shell.fixed).eliminate(np.arange(n))

    def fingerprint(self) -> str:
        s = self.shell
        return digest({"nodes": s.mesh.nodes, "facets": s.mesh.facets, "C": s.C, "sections": s.section_of,
                       "directors": s.directors, "axis": s.axis, "drill": s.drill, "shear": s.shear,
                       "membrane": s.membrane, "factor": self.factor, "density": np.asarray(self.density, float),
                       "points": s.lumped, "fixed": s.fixed, "cases": self.names, "F": self.F})


# ----------------------------------------------------------------------------------------------- the checks
def _na(why: str) -> LawFinding:
    return LawFinding(None, None, None, why)


def _judged(value: float, limit: float, note: str = "") -> LawFinding:
    return LawFinding(float(value), limit, bool(value <= limit), note)


class _Seen:
    """The parts of a structure, asked for once."""

    def __init__(self, s: LinearStructure) -> None:
        self.s, self.groups = s, s.unknowns()
        self.K, self.M = sp.csr_matrix(s.stiffness()), sp.csr_matrix(s.mass())
        self.names, self.F = s.loads()
        self.R = motions_of_the_whole(self.groups, np.concatenate([g.places for g in self.groups]).mean(axis=0))
        self.dim = _dim(self.groups)
        self._red: Reduction | None = None

    @property
    def red(self) -> Reduction:
        if self._red is None:
            self._red = self.s.reduce(self.names)
        return self._red


def _numbers(v: _Seen) -> LawFinding:
    every = np.sort(np.concatenate([g.numbers().ravel() for g in v.groups]))
    n = len(every)
    fits = np.array_equal(every, np.arange(n)) and v.K.shape == v.M.shape == (n, n) and v.F.shape == (n, len(v.names))
    finite = all(np.isfinite(a).all() for a in (v.K.data, v.M.data, v.F))
    known = v.s.kind in KINDS and all(g.quantity and g.unit for g in v.groups)
    why = "" if fits else "the groups, the matrices and the loads do not have the same unknowns"
    return LawFinding(0.0 if fits and finite and known else 1.0, 0.0, bool(fits and finite and known),
                      why or ("" if finite else "a value that is not finite") or ("" if known else "kind or unit"))


def _symmetric(v: _Seen) -> LawFinding:
    if v.s.kind == "general":
        return _na("not claimed to be symmetric")
    return _judged(float(abs(v.K - v.K.T).max()) / max(float(abs(v.K).max()), 1e-300), 1e-12)


def _rigid(v: _Seen) -> LawFinding:
    if v.s.grounded:
        return _na("springs tie the structure to the ground")
    size = float(abs(v.K).sum(axis=1).max())
    r = np.abs(np.asarray(v.K @ v.R)).max(axis=0) / (size * np.maximum(np.abs(v.R).max(axis=0), 1e-300))
    return _judged(float(r.max()), 1e-12)


def _positive(v: _Seen) -> LawFinding:
    if v.s.kind != "spd":
        return _na("not claimed to be positive definite")
    if free_motions(v.s, v.red).shape[1]:
        return _na("the structure is not held")
    p = symmetric_pivots(v.red.reduce_matrix(v.K))
    low = float(p.min(initial=1.0))
    return LawFinding(low, 1e-13, low > 1e-13, "smallest pivot of the matrix with a unit diagonal")


def _mass(v: _Seen) -> LawFinding:
    if not abs(v.M).max() > 0.0:
        return _na("no mass")
    R = v.R[:, :v.dim]
    R = R[:, np.abs(R).max(axis=0) > 0.0]                                      # a body of revolution moves along y only
    T = R.T @ np.asarray(v.M @ R)
    m = np.diag(T)
    top = max(float(m.max()), 1e-300)
    skew = float(abs(v.M - v.M.T).max()) / max(float(abs(v.M).max()), 1e-300)
    off = float(np.abs(T - np.diag(np.diag(T))).max()) / top
    return _judged(max(float(np.ptp(m)) / top, off, skew), 1e-12, f"mass {top:.6g}")


def _conditions(v: _Seen) -> LawFinding:
    red = v.red
    if not red.C_used.shape[0]:
        return _na("no conditions")
    z = np.random.default_rng(0).normal(size=(len(red.masters), len(v.names)))
    U = np.asarray(red.T @ z) + red.u0
    r = np.asarray(red.C_used @ U) - red.d_used
    size = np.asarray(abs(red.C_used) @ np.abs(U)) + np.abs(red.d_used)
    return _judged(float(np.abs(r).max()) / max(float(size.max()), 1e-300), 1e-12)


def _balance(v: _Seen) -> LawFinding:
    if v.s.grounded:
        return _na("springs carry a part of the load to the ground")
    if not v.F.any() and not v.red.u0.any():
        return _na("no load")
    if free_motions(v.s, v.red).shape[1]:
        return _na("the structure is not held")
    r = static_solution(v.s)
    inner = r.conditions + r.F
    force, moment = resultant(v.groups, inner)
    X = np.concatenate([g.places for g in v.groups])
    size = np.maximum(np.abs(r.F).sum(axis=0), np.abs(r.conditions).sum(axis=0))
    span = max(float(np.abs(X).max()), 1e-300)
    worst = max(float((np.abs(force).max(axis=0) / size).max()),
                float((np.abs(moment).max(axis=0) / size).max()) / span)
    return _judged(worst, 1e-9)


def _repeatable(v: _Seen) -> LawFinding:
    a, b = v.s.fingerprint(), v.s.fingerprint()
    ok = isinstance(a, str) and len(a) >= 8 and a == b
    return LawFinding(0.0 if ok else 1.0, 0.0, ok, a if ok else "two calls gave two digests")


_CHECKS = {"numbers": _numbers, "symmetric": _symmetric, "rigid motions": _rigid, "positive": _positive, "mass": _mass,
           "conditions": _conditions, "balance": _balance, "repeatable": _repeatable}


def check_structure(s: LinearStructure) -> dict[str, LawFinding]:
    """What has to hold for any linear structure (module notes): check → value, limit, ``ok`` (None: does not apply,
    with the reason). A structure that raises where it should not gives a failed finding with the message."""
    if not isinstance(s, LinearStructure):
        raise TypeError(f"{type(s).__name__} does not answer the questions of a LinearStructure")
    try:
        v = _Seen(s)
    except (ValueError, ArithmeticError, IndexError, RuntimeError) as e:
        return {"numbers": LawFinding(None, None, False, f"{type(e).__name__}: {e}"[:200])}
    out = {}
    for name, f in _CHECKS.items():
        try:
            out[name] = f(v)
        except (ValueError, ArithmeticError, IndexError, RuntimeError) as e:
            out[name] = LawFinding(None, None, False, f"{type(e).__name__}: {e}"[:200])
    return out
