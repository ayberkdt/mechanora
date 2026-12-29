"""Buckling of a part under the loads of a case, and its vibrations while they act.

**Buckling.** With the stresses σ of a linear solution and the loads of a case times λ, a small further displacement φ
of the part costs the energy

    ½ φᵀ [K + G(held) + λ G(case)] φ,    G = ∫ ∇φ σ ∇φ dV − L,

``held`` being a case that is there all the time with its full size. At the factors λ where this stops being positive
the part has a second equilibrium beside the straight one. :func:`buckling` finds the smallest of them. **Sign:** λ > 0
acts in the direction of the case as it is; ``reverse`` is the first factor of the same loads turned around. σ is taken
at the points of the stiffness, so that G is the second derivative of the energy that the cells have. A part that is
held in tension or compression bends less or more under the growing loads, so with ``held`` their stresses are those of
the stiffness K + G(held).

**Loads that change when the part moves,** L:

* A *pressure* turns with its face and acts on the area that is there now. The derivative of its force is symmetric
  when the pressure is the same all over the face and the edge of the face is held, or when there is no edge.
  Otherwise the force comes from no energy, and its symmetric part is taken. That gives a lower bound of the factor at
  which there is a second equilibrium: where the whole matrix takes some φ to zero, the symmetric part has φᵀAφ = 0
  and is no longer positive. Such a load can also shake a part to pieces (flutter), which is not looked at. Every case
  with a pressure is calculated twice, with pressures that turn and with pressures that keep their direction, and the
  smaller factor counts: a ring in water buckles at 3 E I/R³ and not at 4.
* A *centrifugal force* grows with the distance from the axis.
* A *force at a reference point* moves with the end of its arm. The equations of a face that moves with a point are
  linear in the rotation θ; the second term of a turned arm r, ½ θ × (θ × r), is what makes a load on top of a mast
  worse than the same load at its foot. With the forces F that the nodes of the face take it is the matrix
  Σ sym(F ⊗ r) − (F · r) I of the rotations of the point. A moment at a point keeps the work M · θ (a semitangential
  moment).

All other loads keep their size and direction.

**Vibrations under load.** :func:`modes_under` solves (K + G) φ = ω² M φ: a tie under tension sounds higher, a strut
under pressure lower, and at its buckling load it does not vibrate at all. In a turning part the frequencies are those
in the turning frame without the forces of Coriolis.

**What the factor is not.** It is no load at which the part breaks down. The part as it was solved is straight, elastic
and moves little before it buckles; real ones are crooked, yield, and thin shells collapse at a small part of the
factor (:mod:`toporlogy.fem.imperfect`, histories with large displacements). A model in the plane cannot buckle out of
it, half of a symmetric part only in shapes that are symmetric, a sector only in shapes that are the same in every
sector. A body of revolution buckles in waves around the axis, which its section does not have: it is refused.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.tensor import voigt_pairs
from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.findings import Finding
from toporlogy.fem.mesh.history import follower_loads, pressure_at
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.recovery import _difference, estimate_error, recover_stress, von_mises_of
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.references import cite

__all__ = ["SAME", "Buckling", "added_stiffness", "arms_stiffness", "buckling", "deviated", "mode_errors",
           "modes_under", "stress_matrix", "turned_pressures", "vibrating", "yielded_before"]

SAME = 1e-3
"""Factors that differ by less than this part are one: any mixture of their shapes is a buckling shape, too."""
_SKEW = 1e-8
_FAR = 1e-4                               # factors beyond the first one of either direction / _FAR count as none
_PATIENCE = 300                                                                              # restarts of Lanczos


@dataclass(frozen=True)
class Buckling:
    """``factors`` (k,) ascending: the case times a factor buckles the part, with ``held`` acting all the time (none:
    nothing does). ``shapes`` (n_nodes, dim, k), largest displacement 1; ``vectors`` the same for all unknowns of the
    model. ``errors``: estimated part of each factor that the mesh is responsible for, of the shape (a factor that is
    too high) and of the stresses. ``groups``: factors that are one (:data:`SAME`). ``reverse``: first factor of the
    loads turned around. ``turning``, ``straight``: the factors with pressures that turn with their faces and with
    pressures that keep their direction; the first is None without a pressure. ``counted``: the number of factors below
    a value after the last group that is complete was counted without computing one, and it is right; None: not known.
    ``findings``: what a reader has to know."""

    case: str
    held: str | None
    factors: np.ndarray
    shapes: np.ndarray
    vectors: np.ndarray
    errors: np.ndarray
    groups: tuple[tuple[int, ...], ...]
    reverse: float | None
    turning: np.ndarray | None
    straight: np.ndarray
    counted: bool | None
    findings: tuple[Finding, ...] = ()


@dataclass
class _Added:
    """What the loads of a case add to the stiffness: ``fixed`` for loads that keep their direction, ``turned`` for the
    pressures that turn (None: there is no pressure), ``skew``: part of it that comes from no energy."""

    fixed: sp.csr_matrix
    turned: sp.csr_matrix | None = None
    skew: float = 0.0
    findings: list[Finding] = field(default_factory=list)

    def all(self, turning: bool) -> sp.csr_matrix:
        return self.fixed if self.turned is None or not turning else sp.csr_matrix(self.fixed + self.turned)


def _grown(A: sp.spmatrix, n: int) -> sp.csr_matrix:
    A = sp.csr_matrix(A)
    A.resize((n, n))
    return A


def added_stiffness(solution: ModelSolution, case: str | None = None, turning: bool = True) -> sp.csr_matrix:
    """G (n_total, n_total) of the module notes for the loads of a case or a combination; symmetric. ``turning``:
    pressures turn with their faces."""
    return _added(solution, case).all(turning)


def stress_matrix(m: ElasticModel, stress: np.ndarray) -> sp.csr_matrix:
    """∫ ∇Nᵀ σ ∇N dV (n_total, n_total) of a Voigt stress (cells, points, k) at the points of the stiffness."""
    w = m.problem.geom.dV * (m.thickness if m.dim == 2 else 1.0)
    size = m.mesh.ref.n_nodes * m.dim
    return _grown(m.problem.pattern.assemble_parts(m.problem.prestress(stress[b], w[b], b)
                                                   for b in kn.cell_blocks(m.mesh.n_cells, 8 * size * size)), m.n_total)


def _added(solution: ModelSolution, case: str | None) -> _Added:
    m = solution.model
    _refuse(solution)
    c = solution._c(case)
    name = solution.names[c]
    out = _Added(stress_matrix(m, solution.stress(name)))
    out.fixed = sp.csr_matrix(out.fixed + arms_stiffness(solution, c))
    weights = solution.made_of[name]
    for a in m.acts:
        f = weights.get(str(a.case), 0.0) if a.vector is not None else 0.0
        if a.kind == "spin" and f:
            out.fixed = sp.csr_matrix(out.fixed - f * _outwards(m, a.value))
            if any(np.any(M[m.dim:, m.dim:]) for _, M in m.point_mass):
                out.findings.append(Finding("warning", "point_mass", "the centrifugal force on the moments of inertia "
                                            "of a point mass is left out of the stability"))
    turned = turned_pressures(solution, name)
    if turned is not None:
        r = solution.reduction.reduce_matrix(turned)
        top = float(abs(r).max()) if r.nnz else 0.0
        out.skew = float(abs(r - r.T).max()) / top if top > 0.0 else 0.0
        out.turned = sp.csr_matrix(0.5 * (turned + turned.T))
    return out


def turned_pressures(solution: ModelSolution, case: str | None = None) -> sp.csr_matrix | None:
    """What the pressures of a case add to the stiffness because they turn with their faces and act on faces that grow
    (n_total, n_total), not symmetric where a pressure ends at a free edge; None without a pressure. Of a body of
    revolution for motions that are alike all around."""
    m, weights = solution.model, solution.made_of[solution.names[solution._c(case)]]
    push = [(a.facets, weights[str(a.case)] * pressure_at(m.mesh, a.facets, a.value)) for a in m.acts
            if a.kind == "pressure" and a.vector is not None and a.facets is not None and weights.get(str(a.case))]
    if not push:
        return None
    L = follower_loads(m.mesh, np.zeros(m.n), push, m.thickness if m.dim == 2 else 1.0, bool(m.around))[1]
    return sp.csr_matrix(-_grown(L, m.n_total))


def _refuse(solution: ModelSolution) -> None:
    m = solution.model
    if solution.large or not isinstance(solution.U, np.ndarray) or type(solution) is not ModelSolution:
        raise ModelError("buckling and vibrations under load start from a linear solution; a history counts the "
                         "negative eigenvalues of its tangent by itself")
    if m.around:
        raise ModelError("a body of revolution buckles and vibrates in waves around its axis, which its section does "
                         "not have; make a solid of it (revolved)")


def arms_stiffness(solution: ModelSolution, c: int) -> sp.csr_matrix:
    """Σ sym(F ⊗ r) − (F · r) I on the rotations of every reference point: F the forces that the nodes of its face take
    from it, r from the point to the nodes. With them a rigid turn of all of it costs what it has to: the work of the
    force on the way of the point."""
    m, dim = solution.model, solution.model.dim
    rows, cols, vals = [], [], []
    for name, p in m.points.items():
        if m._is_bolt(name):
            continue
        i = next(k for k, r in enumerate(m.rows) if r.label in (f"rigid face {name!r}", f"mean motion {name!r}"))
        F = solution._row_force(i, c)[:m.n].reshape(-1, dim)
        r = m.mesh.points - p.at
        along = float(np.einsum("ni,ni->", F, r))
        if dim == 2:
            S = np.array([[-along]])
        else:
            S = np.einsum("ni,nj->ij", F, r)
            S = 0.5 * (S + S.T) - along * np.eye(3)
        q = p.first + dim + np.arange(m.n_rot)
        rows.append(np.repeat(q, m.n_rot))
        cols.append(np.tile(q, m.n_rot))
        vals.append(S.ravel())
    if not rows:
        return sp.csr_matrix((m.n_total, m.n_total))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(m.n_total, m.n_total))


def _outwards(m: ElasticModel, value: Any) -> sp.csr_matrix:
    """ρ ω² ∫ Nᵀ P N dV with P across the axis: the derivative of the centrifugal force."""
    omega, _, e = value
    P = np.eye(m.dim) if e is None else np.eye(3) - np.outer(e, e)
    rho = np.array([v.rho for v in m.materials])[m.material_of]
    g = m.problem.at(kn.rule(m.mesh.ref.cell, 2 * m.mesh.ref.highest if m.mass_degree is None else m.mass_degree))
    one = kn.mass(g, rho * omega ** 2, 1, m.thickness if m.dim == 2 else 1.0)
    size = one.shape[1] * m.dim
    A = _grown(m.problem.pattern.assemble(np.einsum("eab,ij->eaibj", one, P).reshape(len(one), size, size)), m.n_total)
    for first, M in m.point_mass:
        i = first + np.arange(m.dim)
        r, c = np.meshgrid(i, i, indexing="ij")
        A = A + sp.csr_matrix(((M[0, 0] * omega ** 2 * P).ravel(), (r.ravel(), c.ravel())), shape=A.shape)
    return sp.csr_matrix(A)


def _negative(m: ElasticModel, A: sp.csr_matrix, unknowns: np.ndarray) -> int | None:
    """Number of negative eigenvalues; None: the factorisation cannot say."""
    try:
        f = Factorization(A, "symmetric_indefinite", order=m.problem.order, unknowns=unknowns, min_size=1)
    except RuntimeError:
        return None
    return f.report.negative


def _limits_of_the_model(m: ElasticModel, added: _Added, turning: bool) -> list[Finding]:
    out = list(added.findings)
    if added.skew > _SKEW and turning:
        out.append(Finding("warning", "no_energy", "the pressure that turns with its face has no energy here (its face "
                           "has a free edge, or it is not the same all over the face): the factor is a lower bound for "
                           "a second equilibrium, and flutter is not looked at"))
    for a in m.acts:
        if a.kind == "roller" and a.facets is not None:
            n = m.problem.facet_geometry(a.facets)[0].normal.reshape(-1, m.dim)
            if np.abs(n - n[0]).max() > 1e-6:
                out.append(Finding("warning", "curved_roller", "a roller on a curved face: that the part follows the "
                                   "curve is not part of the stability"))
                break
    if any(r.label.startswith("cyclic") for r in m.rows):
        out.append(Finding("warning", "sector", "a sector buckles and vibrates here only in shapes that are the same "
                           "in every sector"))
    if m.dim == 2:
        out.append(Finding("warning" if m.plane == "stress" else "note", "plane", "a model in the plane does not see "
                           "shapes that leave the plane" + ("; a thin part has them first" if m.plane == "stress"
                                                            else " or change along it")))
    return out


@cite("cook_2002", note="stress stiffness (ch. 18); the terms of the loads are derived in the notes of the module")
def buckling(solution: ModelSolution, case: str | None = None, n: int = 3, held: str | None = None,
             count: bool = True) -> Buckling:
    """The ``n`` smallest factors of a load case or a combination at which the part buckles, while the case ``held``
    acts with its full size; fewer if there are not so many (a tie has none, or very large ones). See the module notes.
    ``count=False`` leaves out the count that shows that none was missed; it takes a second factorisation, which is most
    of the memory of a large part."""
    m = solution.model
    n = int(n)
    if n < 1:
        raise ModelError(f"buckling needs a number of shapes of 1 or more, got {n}")
    if m.contacts:
        raise ModelError("the buckling of a part with faces that touch is not linear in the load; tie them or leave "
                         "them out")
    name = solution.names[solution._c(case)]
    if held is not None and solution._c(held) == solution._c(case):
        raise ModelError(f"the case {name!r} cannot grow and be held at the same time")
    there = None if held is None else _added(solution, held)
    more = _added(solution, name)
    m.check_motions()
    red = solution.reduction
    size = len(red.masters)
    if size < 4:
        raise ModelError(f"{size} unknowns are too few for a buckling shape")
    k = min(n + 1, size - 2)
    pressed = more.turned is not None or (there is not None and there.turned is not None)
    found: dict[bool, tuple[np.ndarray, np.ndarray, sp.csr_matrix, sp.csr_matrix, float | None, ModelSolution]] = {}
    for turning in ((True, False) if pressed else (False,)):
        grows = solution
        if there is None:
            A = red.reduce_matrix(solution.K)
            fact = m.factors(A, red)[0]
        else:
            K = sp.csr_matrix((solution.K if sp.issparse(solution.K) else solution.K.matrix()) + there.all(turning))
            A = red.reduce_matrix(K)
            below = _negative(m, A, red.masters)
            if below:
                raise ModelError(f"the loads of {held!r} alone buckle the part ({below} negative eigenvalue(s))")
            fact = Factorization(A, "spd", order=m.problem.order, unknowns=red.masters)
            grows = _increment(solution, name, K, fact)
            more = _added(grows, name)
        B = red.reduce_matrix(more.all(turning))

        def solve(b: np.ndarray, fact: Factorization = fact) -> np.ndarray:
            return np.asarray(fact.solve(b)).reshape(-1)
        top = _strongest(A, B, solve)
        mu, Phi = largest_inverse_factors(A, B, solve, k, patience=_PATIENCE) if top > 0.0 or \
            _negative(m, sp.csr_matrix(A + B / (_FAR * abs(top) or 1.0)), red.masters) else (np.zeros(0),
                                                                                             np.zeros((size, 0)))
        keep = mu > _FAR * abs(top)
        found[turning] = (1.0 / mu[keep], Phi[:, keep], A, B, -1.0 / top if top < 0.0 else None, grows)
    first = {q: (v[0][0] if len(v[0]) else np.inf) for q, v in found.items()}
    counts = min(first, key=lambda q: (first[q], not q))
    lam, Phi, A, B, reverse, grows = found[counts]
    said = _limits_of_the_model(m, _Added(more.fixed, more.turned, max(more.skew, there.skew if there else 0.0),
                                          [*more.findings, *(there.findings if there else [])]), counts)
    if pressed and np.isfinite(min(first.values())) and abs(first[True] - first[False]) > 1e-6 * min(first.values()):
        said.append(Finding("note", "pressure", f"the first factor is {first[True]:.4g} with pressures that turn with "
                            f"their faces and {first[False]:.4g} with pressures that keep their direction; the smaller "
                            "one counts"))
    groups = _groups(lam)
    counted = _count(m, A, B, red.masters, lam, groups) if count else None
    # the shapes that were asked for; the one more only shows whether the last group goes on
    lam, Phi = lam[:n], Phi[:, :n]
    if groups and groups[-1][0] < n <= groups[-1][-1]:
        said.append(Finding("note", "group", f"factor {n + 1} is the same as factor {n}: ask for one more shape"))
    if counted is False:
        said.append(Finding("error", "count", "the number of factors does not agree with the number of negative "
                            "eigenvalues: one was missed"))
    groups = tuple(tuple(i for i in g if i < n) for g in groups if g[0] < n)
    U = np.asarray(red.T @ Phi)                                                               # of the energy ½ each
    errors = _stress_errors(grows, name, lam, U, None if held is None else (solution, held))
    largest = np.linalg.norm(U[:m.n].reshape(m.mesh.n_nodes, m.dim, U.shape[1]), axis=1).max(axis=0, initial=0.0)
    U = U / np.where(largest > 0.0, largest, 1.0)
    errors += [_shape_error(m, U[:, i]) for i in range(U.shape[1])]
    return Buckling(name, held, lam, U[:m.n].reshape(m.mesh.n_nodes, m.dim, U.shape[1]), U, errors, groups, reverse,
                    found[True][0][:n] if pressed else None, found[False][0][:n], counted, tuple(said))


def _strongest(A: sp.csr_matrix, B: sp.csr_matrix, solve: Any) -> float:
    """The μ = 1/λ of largest size of A + λ B, with its sign."""
    n = A.shape[0]
    try:
        v = spla.eigsh(-B, k=1, M=A, Minv=spla.LinearOperator((n, n), matvec=solve, dtype=float), which="LM", tol=1e-6,
                       v0=np.random.default_rng(0).standard_normal(n), maxiter=_PATIENCE, return_eigenvectors=False)
    except spla.ArpackNoConvergence as e:
        v = np.asarray(e.eigenvalues)
    return float(v[0]) if len(v) else 0.0


def _groups(lam: np.ndarray) -> tuple[tuple[int, ...], ...]:
    out: list[list[int]] = []
    for i, v in enumerate(lam):
        if out and v <= lam[out[-1][-1]] * (1.0 + SAME):
            out[-1].append(i)
        else:
            out.append([i])
    return tuple(tuple(g) for g in out)


def _count(m: ElasticModel, A: sp.csr_matrix, B: sp.csr_matrix, unknowns: np.ndarray, lam: np.ndarray,
           groups: tuple[tuple[int, ...], ...]) -> bool | None:
    """Are there as many factors below a value between two groups as were found? By the law of Sylvester that is the
    number of negative eigenvalues of A + λ B."""
    if not len(lam):
        return None
    if len(groups) > 1:
        i = groups[-1][0]
        at, wanted = float(np.sqrt(lam[i - 1] * lam[i])), i
    else:
        at, wanted = float(lam[0]) * (1.0 - SAME), 0
    seen = _negative(m, sp.csr_matrix(A + at * B), unknowns)
    return None if seen is None else seen == wanted


def _shape_error(m: ElasticModel, u: np.ndarray) -> float:
    """Estimated part by which the mesh makes the energy of the shape ``u`` (n_total,) too high: the square of its
    energy error. A buckling factor is too high by this part, a frequency by half of it."""
    name = "one shape, no load case"
    U = np.asarray(u, float)[:, None]
    red = m.reduce([name])
    s = ModelSolution(m, [name], U, np.zeros_like(U), m.stiffness(), red, m._group_of(red))
    return float(estimate_error(s, name).relative ** 2)


def _increment(solution: ModelSolution, case: str, K: sp.csr_matrix, fact: Factorization) -> ModelSolution:
    """The solution for one more load on a part that has the stiffness ``K`` already, with the factors of K."""
    red, weights = solution.reduction, solution.made_of[case]
    names = [k for k in solution.names if solution.made_of[k] == {k: 1.0}]                          # no combinations
    at = [solution._c(k) for k in names]
    f = red.reduce_load(K, solution.F[:, at])
    U = red.expand(np.asarray(fact.solve(f)).reshape(f.shape))
    U = np.broadcast_to(U if U.ndim == 2 else U[:, None], (len(solution.U), len(at)))
    w = np.array([weights.get(k, 0.0) for k in names])
    warm = {case: solution.thermal[case]} if case in solution.thermal else {}
    return ModelSolution(solution.model, [case], (U @ w)[:, None], (solution.F[:, at] @ w)[:, None], K, red,
                         solution.group, solution.info, warm, {case: weights})


def _stress_errors(solution: ModelSolution, case: str, lam: np.ndarray, U: np.ndarray,
                   held: tuple[ModelSolution, str] | None = None) -> np.ndarray:
    """Part by which each factor changes when the smooth stresses take the place of those of the cells; ``U`` (n_total,
    k) with φᵀ [K + G(held)] φ = 1."""
    m = solution.model
    out = np.zeros(len(lam))
    if not len(lam):
        return out
    d, _, g, _ = _difference(solution, case, recover_stress(solution, case))
    there = None if held is None else _difference(*held, recover_stress(*held))[0]
    w = g.dV * (m.thickness if m.dim == 2 else 1.0)
    for i, f in enumerate(lam):
        ue = U[:m.n, i].reshape(-1, m.dim)[m.mesh.cells]
        for b in kn.cell_blocks(m.mesh.n_cells, 8 * g.dNdx[0].size * m.dim):
            H = np.einsum("eqna,enc->eqca", g.dNdx[b], ue[b])
            s = f * d[b] if there is None else f * d[b] + there[b]
            for v, (p, q) in enumerate(voigt_pairs(m.dim)):
                out[i] += (1.0 if p == q else 2.0) * float(np.einsum("eqc,eqc,eq,eq->", H[..., p], H[..., q], s[..., v],
                                                                     w[b]))
    return np.abs(out)


def modes_under(solution: ModelSolution, case: str | None = None, n: int = 6) -> tuple[np.ndarray, np.ndarray]:
    """The ``n`` lowest natural frequencies and shapes (as :meth:`~toporlogy.fem.mesh.model.ElasticModel.modes`) while
    the loads of a case or a combination act, with pressures that turn with their faces. A part that these loads have
    buckled already has none: :class:`~toporlogy.fem.mesh.model.ModelError`."""
    m = solution.model
    A = added_stiffness(solution, case)
    red = m.reduce(["load"])
    seen = _negative(m, red.reduce_matrix(m.stiffness() + A), red.masters)
    name = solution.names[solution._c(case)]
    if seen is None:
        raise ModelError(f"it cannot be told whether the loads of {name!r} have buckled the part")
    if seen:
        raise ModelError(f"the loads of {name!r} have buckled the part already ({seen} negative eigenvalue(s)); there "
                         "is nothing that it could vibrate about")
    return m.modes(n, added=A)


def vibrating(solution: ModelSolution, case: str | None = None) -> StructuralModel:
    """The part while the loads of ``case`` act, as the modal analysis and the frequency responses take it
    (:mod:`toporlogy.fem.modal_analysis`, :mod:`toporlogy.fem.frequency_response`)."""
    return structural_model(solution.model).plus(K=added_stiffness(solution, case))


def mode_errors(m: ElasticModel, frequencies: np.ndarray, shapes: np.ndarray, solution: ModelSolution | None = None,
                case: str | None = None) -> np.ndarray:
    """Estimated part by which each frequency of :meth:`~toporlogy.fem.mesh.model.ElasticModel.modes` is wrong: half of
    the square of the energy error of the shape. With the loads of a ``case`` (:func:`modes_under`) the energy of the
    shape is another one, and the error of the stresses comes in."""
    out = np.zeros(len(frequencies))
    U = np.zeros((m.n_total, len(frequencies)))
    U[:m.n] = shapes.reshape(m.n, -1)
    for i, f in enumerate(frequencies):
        if f > 0.0:
            out[i] = 0.5 * _shape_error(m, U[:, i])
            if solution is not None:
                out[i] *= float(U[:, i] @ (solution.K @ U[:, i])) / (2.0 * np.pi * f) ** 2
    if solution is not None and len(out):
        name = solution.names[solution._c(case)]
        more = _stress_errors(solution, name, np.ones(len(out)), U)
        out += 0.5 * np.divide(more, (2.0 * np.pi * np.asarray(frequencies)) ** 2, out=np.zeros(len(out)),
                               where=np.asarray(frequencies) > 0.0)
    return out


def deviated(mesh: Mesh, moves: Sequence[tuple[np.ndarray, float]], by: np.ndarray | None = None) -> Mesh:
    """``mesh`` with its nodes moved by size · shape for every pair of a shape (n_nodes, dim), for example one of
    :func:`buckling`, and a size, the way of the place that moves most. The sign of a shape is arbitrary, so it is
    taken such that the larger component of that place is positive: a negative size moves it to the other side. ``by``
    (n_nodes, dim): further ways, as they are (:mod:`toporlogy.fem.mesh.measured`)."""
    X = mesh.points + (0.0 if by is None else np.asarray(by, float).reshape(mesh.points.shape))
    for shape, size in moves:
        a = np.asarray(shape, float).reshape(X.shape)
        i = int(np.argmax(np.linalg.norm(a, axis=1)))
        top = float(np.linalg.norm(a[i]))
        if not top > 0.0:
            raise ModelError("a shape that does not move anything")
        X += float(size) / top * float(np.sign(a[i, int(np.argmax(np.abs(a[i])))])) * a
    return replace(mesh, points=X)


def yielded_before(solution: ModelSolution, b: Buckling, yields: Sequence[float | None]) -> float:
    """Part of the volume where the von Mises stress is above the yield stress of its material (one for each material of
    the model, None: not known) when the loads reach the first factor. A part that has yielded by then buckles earlier
    and in another way."""
    m = solution.model
    if not len(b.factors):
        return 0.0
    s = b.factors[0] * solution.full_stress(b.case)                # with ``held`` the stresses before it changed them
    if b.held is not None:
        s = s + solution.full_stress(b.held)
    limit = np.array([np.inf if v is None else float(v) for v in yields])[m.material_of]
    nu = np.array([v.nu for v in m.materials])[m.material_of][:, None]
    over = von_mises_of(s, m.plane, nu) > limit[:, None]
    dV = m.problem.geom.dV
    return float(dV[over].sum() / dV.sum())
