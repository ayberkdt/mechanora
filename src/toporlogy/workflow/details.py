"""What a detail is worth to a calculation: how much a result changes when a hole, a rounding or a boss is left out.

    bare = simplify(found, pick_features(found, "through hole", "fillet"))
    ... a solution on a mesh of bare.part ...
    for w in worth(found, bare, solution, goals): print(w)
    keep = [w.feature for w in worth(...) if not w.small(change=0.01, stress=200.0)]

The part is solved without the details, once. For each detail a small block around it is cut out of the part with it and
of the part without it. Both pieces are meshed and solved with the displacements of the bare part at their cuts. That
costs seconds and says two things: the stress at the detail, and what the detail does to the numbers that the
calculation is made for.

**The formula.** The rest of the part feels a piece by its cuts only, by the forces A u that belong to displacements u
of the cuts. Let u be the true displacement of the part with the detail, u₀ that of the bare part, and z the second
solution of a goal J on the bare part (a(v, z) = J(v) for all v). Then

    J(u) − J(u₀) = − ⟨ (A_real − A_bare) u, z ⟩        on the cuts,

exactly, if nothing that acts on the part and nothing that J counts lies in the block. ⟨A u, z⟩ is the energy
∫ σ(û) : ε(ẑ) dV of the two solutions û, ẑ in a piece that have these displacements at the cuts. A rigid motion costs no
energy on any mesh, and energies are what finite elements know best. The force of a support has the other sign.

**A natural frequency**, λ = ω² with a shape φ of unit modal mass: A becomes the stiffness for a motion with ω,
K − λ M, and δλ = ⟨(A_real − A_bare) φ, φ⟩. **The factor λ of a buckling load** with the shape ψ: K + λ K_g(u) with the
stresses of the piece; and because the detail also changes the stresses in the rest of the part, the second solution z
of the goal v → ∫ ∇ψ σ(v) ∇ψ dV comes in:

    c δλ = e_real − e_bare − λ ⟨(A_real − A_bare) u, z⟩ ,      e = ψ·(K + λ K_g) ψ ,      c = − ψ·K_g ψ of the whole.

**What makes it an estimate:** u is not known. The first estimate takes u₀ at the cuts, which is too stiff: a hole
changes less than it should, a rib more. The second one lets the rest of the part follow. The forces
r = (A_real − A_bare) u₀ that are left over at the cuts are put on the bare part with the other sign, which costs one
more solution with the matrix at hand, and the displacements they make are added to u₀. Repeated, this would end at the
solution of the real part; it is done once. For the work of the loads (a goal that is the load itself) something can be
proved, up to the error of the meshes: the first estimate is never above the truth, and the second never below the
first; for a detail that takes stiffness away the second is not above the truth either, and for one that adds stiffness
it is not below it, so that the two enclose it. (Let R ⪰ 0 be the stiffness of the rest at the cuts and
D = A_real − A_bare. The truth is −⟨D u₀, u₀⟩ + ⟨D (A_real + R)⁻¹ D u₀, u₀⟩, and the second estimate has A_bare in the
place of A_real.) For a frequency or a buckling factor the second estimate takes in the other shapes as if their own
values were infinitely high. The difference of the two estimates is reported as the doubt; the record GP_G5b measures
both against full solutions. Details nearer than their blocks see each other only in this second way.

A criterion by size is not offered: whether a detail may go is asked with a goal and a stress at hand."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.cad.features import PartFeatures
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.simplify import Simplified, _with_it, simplify
from toporlogy.core import tensor as T
from toporlogy.core.error_budget import ErrorBudget, Share
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.goals import Goal
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import goal_error, recover_stress, von_mises_of
from toporlogy.fem.mesh.stability import added_stiffness
from toporlogy.references import cite
from toporlogy.solvers.direct import DirectSolver
from toporlogy.workflow.meshing import SizeRule, mesh_part, weights_at

__all__ = ["BucklingOf", "DetailBlock", "DetailWorth", "ModeOf", "block_of", "detail_budget", "worth"]


@dataclass(frozen=True)
class ModeOf:
    """A natural frequency (cycles per time) as a goal: its value and shape on the bare part, unit modal mass."""

    name: str
    frequency: float
    shape: np.ndarray                                                                       # (n_nodes, 3)


@dataclass(frozen=True)
class BucklingOf:
    """A factor of a buckling load as a goal: its value and shape on the bare part, and the load case."""

    name: str
    factor: float
    shape: np.ndarray
    case: str | None = None


@dataclass(frozen=True)
class DetailBlock:
    """The block around a detail, cut out of the part with it (``real``) and without it (``bare``). ``cuts``: numbers of
    the faces of both that lie on the block; ``margin``: how far the cuts are from the detail; ``own``: faces of
    ``real`` that belong to the detail."""

    real: CadPart
    bare: CadPart
    cuts: tuple[tuple[int, ...], tuple[int, ...]]
    margin: float
    own: tuple[int, ...]


@dataclass(frozen=True)
class DetailWorth:
    """``changes``: goal to how much its value grows by the detail (real part less bare part); ``firsts``: the same with
    the cuts moving as in the bare part (notes of the module); ``values``: the goals on the bare part; ``stress``: the
    largest von Mises stress on the faces of the detail, ``at`` its place; ``elsewhere``: the largest one in the bare
    part; ``why_not``: when there is no estimate, the reason."""

    feature: int
    kind: str
    changes: Mapping[str, float]
    values: Mapping[str, float]
    stress: float
    at: tuple[float, float, float] | None
    elsewhere: float
    cells: int
    why_not: str | None = None
    firsts: Mapping[str, float] = field(default_factory=dict)

    def doubt(self, goal: str) -> float:
        """How far the two estimates of a change are from each other."""
        return abs(self.changes[goal] - self.firsts[goal])

    def small(self, change: float, stress: float) -> bool:
        """Whether the detail may be left out: every goal changes by no more than the share ``change``, the doubt
        included, and the stress at it stays below ``stress``. Without an estimate the answer is no."""
        return self.why_not is None and self.stress < stress and all(
            abs(d) + self.doubt(k) <= change * abs(self.values[k]) for k, d in self.changes.items())

    def __str__(self) -> str:
        if self.why_not is not None:
            return f"feature {self.feature} ({self.kind}): no estimate, {self.why_not}"
        told = ", ".join(f"{k} {d / self.values[k]:+.2%}" if self.values[k] else f"{k} {d:+.3g}"
                         for k, d in self.changes.items())
        return f"feature {self.feature} ({self.kind}): {told}; stress {self.stress:.4g} at it"


def _form(found: PartFeatures, feature: int) -> tuple[np.ndarray, np.ndarray, float]:
    """The box of a detail and its size: the middle one of its three, or the radius of its largest round face."""
    s = found.surfaces
    ids = _with_it(found, feature)
    own = sorted({s.of[f] for f in ids})
    P = np.concatenate([s.sheets[i].points for i in own if len(s.sheets[i].points)] or [
        np.array([found.part.faces[f].centre for f in ids])])
    lo, hi = P.min(axis=0), P.max(axis=0)
    r = max((s.sheets[i].form.radius or 0.0 for i in own if s.sheets[i].kind != "plane"), default=0.0)
    return lo, hi, max(float(np.sort(hi - lo)[1]), min(r, float((hi - lo).max())))


def block_of(found: PartFeatures, bare: Simplified, feature: int, reach: float = 2.5) -> DetailBlock | str:
    """The two pieces of a detail in a block whose sides are ``reach`` times its size away from it, or why there are
    none. The real piece has this detail and none of the others that were left out."""
    K = occ()
    others = [i for i in bare.removed if i != feature]
    real = simplify(found, others).part if others else found.part
    lo, hi, size = _form(found, feature)
    margin = reach * size
    lo, hi = lo - margin, hi + margin
    # a cut in the plane of a face of the part would be neither the one nor the other
    for f in (*real.faces, *bare.part.faces):
        if f.kind == "plane" and f.form.axis is not None and f.form.origin is not None:
            a = np.asarray(f.form.axis)
            k = int(np.abs(a).argmax())
            if abs(a[k]) > 1.0 - 1e-6:
                for box, sign in ((lo, -1.0), (hi, 1.0)):
                    if abs(f.form.origin[k] - box[k]) < 0.05 * margin:
                        box[k] += sign * 0.1 * margin
    if (lo < real.box[0]).all() and (hi > real.box[1]).all():
        return "the block around it holds the whole part"
    block = K.BRepPrimAPI_MakeBox(K.gp_Pnt(*lo.tolist()), K.gp_Pnt(*hi.tolist())).Shape()
    middle = np.array([found.part.faces[f].centre for f in _with_it(found, feature)])

    def pieces(part: CadPart) -> list[tuple[CadPart, tuple[int, ...]]]:
        whole = cad_part(K.BRepAlgoAPI_Common(part.shape, block).Shape(), "piece")
        out = []
        for solid in whole.parts_of_shape["solids"]:
            q = cad_part(solid, "piece")
            out.append((q, tuple(f.id for f in q.faces if _on_block(f, lo, hi))))
        return out

    def own_faces(q: CadPart) -> tuple[int, ...]:
        return tuple(f.id for f in q.faces if min(math.dist(f.centre, m) for m in middle.tolist())
                     < 1e-6 * margin + 1e-6)
    first = max(pieces(real), key=lambda q: len(own_faces(q[0])), default=None)
    if first is None or not own_faces(first[0]):
        return "the kernel could not cut a piece around it"
    if not first[1]:
        return "the piece around it has no cut"
    ends = [first[0].faces[f].centre for f in first[1]]
    second = [q for q in pieces(bare.part) if any(math.dist(q[0].faces[f].centre, c) < 1e-6 * margin + 1e-6
                                                  for f in q[1] for c in ends)]
    if len(second) != 1 or len(second[0][1]) != len(first[1]):
        return "the cuts of the part with it and of the part without it are not the same"
    return DetailBlock(first[0], second[0][0], (first[1], second[0][1]), margin, own_faces(first[0]))


def _on_block(f: Any, lo: np.ndarray, hi: np.ndarray) -> bool:
    if f.kind != "plane" or f.form.axis is None or f.form.origin is None:
        return False
    a = np.abs(np.asarray(f.form.axis))
    k = int(a.argmax())
    x = float(f.form.origin[k])
    return bool(a[k] > 1.0 - 1e-9 and min(abs(x - lo[k]), abs(x - hi[k])) < 1e-9 * (1.0 + abs(x)))


class _Bare:
    """The bare part with its solution, and what is asked of it again and again."""

    def __init__(self, solution: ModelSolution) -> None:
        self.s, self.m = solution, solution.model
        self.mass = self.m.mass()
        self._second: dict[str, tuple[np.ndarray, float]] = {}

    def field(self, case: str | None) -> np.ndarray:
        return np.asarray(self.s.U[:self.m.n, self.s._c(case)].reshape(-1, 3))

    def answer(self, f: np.ndarray, held: np.ndarray | None = None, metric: Any = None) -> np.ndarray:
        """(n,) displacements of the bare part by forces ``f`` (n,) on its nodes. With a shape ``held`` and the matrix
        ``metric`` the part of f that would drive the shape is taken out, and so is the shape from the answer."""
        s, m = self.s, self.m
        F = np.zeros(m.n_total)
        F[:m.n] = f
        if held is not None:
            v = np.zeros(m.n_total)
            v[:m.n] = held.reshape(-1)
            Mv = metric @ v
            own = float(v @ Mv)
            F -= float(v @ F) / own * Mv
        red = s.reduction
        z, _ = m._linear_solve(s.K, np.asarray(red.T.T @ F)[:, None], red, "auto")
        x = np.asarray(red.T @ z).ravel()
        if held is not None:
            x -= float(x @ Mv) / own * v
        return np.asarray(x[:m.n])

    def second(self, goal: Goal) -> tuple[np.ndarray, float]:
        if goal.name not in self._second:
            z, sign = goal.second(self.s)
            self._second[goal.name] = z.U[:self.m.n, 0].reshape(-1, 3), sign
        return self._second[goal.name]

    def driver(self, g: BucklingOf) -> np.ndarray:
        """The second solution of the goal v → ∫ ∇ψ σ(v) ∇ψ dV, for the shape ψ of ``g``."""
        key = f"driver of {g.name}"
        if key not in self._second:
            m, pr = self.m, self.m.problem
            geom = pr.geom
            grad = np.einsum("eni,eqnj->eqij", np.asarray(g.shape, float).reshape(-1, 3)[m.mesh.cells], geom.dNdx)
            twice = np.einsum("...ki,...kj->...ij", grad, grad)
            e = np.stack([twice[..., i, j] * (1.0 if i == j else 2.0) for i, j in T.voigt_pairs(3)], axis=-1)
            load = np.einsum("eqkj,eqk,eq->ej", pr.strain_matrix(geom), e @ m.materials[0].matrix(3, m.plane), geom.dV)
            f = np.zeros(m.n_total)
            f[:m.n] = assemble_vector(pr.ndof, pr.cell_dofs, load)
            self._second[key] = Goal(key, f).second(self.s)[0].U[:m.n, 0].reshape(-1, 3), 1.0
        return self._second[key][0]


class _Piece:
    """One of the two pieces: its mesh, its matrices, and solutions with the motion of the bare part at the cuts."""

    def __init__(self, part: CadPart, cut: Sequence[int], size: float, fine: float, material: Elastic,
                 own: Sequence[int] = (), around: np.ndarray | None = None) -> None:
        self.pm = mesh_part(part, max(size, fine), plan=[SizeRule(tuple(own), fine, "the detail")] if own else [],
                            around=[] if around is None else [(around, fine)], growth=0.4)
        self.model = ElasticModel(self.pm.mesh, material)
        self.K = self.model.stiffness().tocsr()
        cut_nodes = np.unique(np.concatenate([self.pm.mesh.facet_nodes(self.pm.facets(f)).ravel() for f in cut]))
        free = np.setdiff1d(self.pm.mesh.used_nodes(), cut_nodes)
        self.cut, self.free = cut_nodes, (3 * free[:, None] + np.arange(3)).ravel()
        self.held = (3 * cut_nodes[:, None] + np.arange(3)).ravel()
        self._lu: tuple[Any, DirectSolver] | None = None

    def follow(self, bare: _Bare) -> _Piece:
        """Find the nodes of the cuts in the bare part."""
        W, there = weights_at(bare.m.mesh, self.pm.mesh.points[self.cut])
        if not there.all():
            raise ValueError("a cut of the piece lies outside the bare part")
        self.W = sp.kron(W, sp.identity(3), format="csr")
        return self

    def ends(self, U: np.ndarray) -> np.ndarray:
        """What the cuts do when the bare part moves by U."""
        return np.asarray(self.W @ np.asarray(U, float).reshape(-1))

    def solve(self, ends: np.ndarray, A: sp.csr_matrix | None = None) -> np.ndarray:
        """(n,) with A u = 0 inside and ``ends`` at the cuts; A: the stiffness when nothing is given."""
        M = self.K if A is None else A
        u = np.zeros(self.model.n)
        u[self.held] = ends
        if self._lu is None or self._lu[0] is not A:
            lu = DirectSolver()
            lu.factor(sp.triu(M[self.free][:, self.free], format="csr"))
            self._lu = A, lu
        u[self.free] = self._lu[1].solve(-(M[self.free][:, self.held] @ ends))
        return u

    def solution(self, u: np.ndarray) -> ModelSolution:
        red = self.model.reduce(["load"])
        return ModelSolution(self.model, ["load"], u[:, None], np.zeros((self.model.n, 1)), self.K, red,
                             self.model._group_of(red))


def _thinned(X: np.ndarray, h: float) -> np.ndarray:
    """One of the places in every cube of size h that holds some."""
    _, first = np.unique(np.floor(X / h).astype(np.int64), axis=0, return_index=True)
    return np.asarray(X[np.sort(first)])


def _smallest(part: CadPart, face: int) -> float:
    """The size of a face that a mesh has to follow: a third of its circle, or its narrowest way across."""
    f = part.faces[face]
    r = f.form.minor if f.kind == "torus" else f.form.radius
    across = 2.0 * f.area / max(math.fsum(part.edges[e].length for e in part.face_edges[face]), 1e-300)
    return min(across, 0.5 * math.pi * r) if r else across


def _left_over(pair: Sequence[_Piece], full: Sequence[np.ndarray], A: Sequence[Any]) -> np.ndarray:
    """(n,) the forces (A_real − A_bare) u of the cuts, on the nodes of the bare part."""
    out = np.zeros(pair[0].W.shape[1])
    for p, u, M, sign in zip(pair, full, A, (1.0, -1.0), strict=True):
        out += sign * (p.W.T @ (M @ u)[p.held])
    return out


def _change(pair: Sequence[_Piece], bare: _Bare, goal: Goal | ModeOf | BucklingOf) -> tuple[float, float]:
    """By how much the detail changes a goal: the first and the second estimate (notes of the module)."""
    K = [p.K for p in pair]
    if isinstance(goal, Goal):
        z, sign = bare.second(goal)
        u = [p.solve(p.ends(bare.field(goal.case))) for p in pair]
        w = [p.solve(p.ends(z)) for p in pair]
        e = [float(a @ (M @ b)) for a, M, b in zip(u, K, w, strict=True)]
        more = float(_left_over(pair, w, K) @ bare.answer(_left_over(pair, u, K)))
        return -sign * (e[0] - e[1]), -sign * (e[0] - e[1] - more)
    shape = np.asarray(goal.shape, float).reshape(-1)
    if isinstance(goal, ModeOf):
        lam = (2.0 * math.pi * goal.frequency) ** 2
        A = [(p.K - lam * p.model.mass()).tocsr() for p in pair]
        v = [p.solve(p.ends(shape), M) for p, M in zip(pair, A, strict=True)]
        first = float(v[0] @ (A[0] @ v[0])) - float(v[1] @ (A[1] @ v[1]))
        r = _left_over(pair, v, A)
        second = first - float(r @ bare.answer(r, shape, bare.mass))

        def hertz(d: float) -> float:
            return math.sqrt(max(lam + d, 0.0)) / (2.0 * math.pi) - goal.frequency
        return hertz(first), hertz(second)
    lam, z = goal.factor, bare.driver(goal)
    u, w = ([p.solve(p.ends(x)) for p in pair] for x in (bare.field(goal.case), z))
    e = [float(a @ (M @ b)) for a, M, b in zip(u, K, w, strict=True)]
    A = [(p.K + lam * added_stiffness(p.solution(x))).tocsr() for p, x in zip(pair, u, strict=True)]
    v = [p.solve(p.ends(shape), M) for p, M in zip(pair, A, strict=True)]
    r = _left_over(pair, v, A)
    more = float(_left_over(pair, w, K) @ bare.answer(_left_over(pair, u, K)))
    flat = np.zeros(bare.m.n_total)
    flat[:bare.m.n] = shape
    scale = lam / float(flat @ (bare.s.K @ flat))
    first = float(v[0] @ (A[0] @ v[0])) - float(v[1] @ (A[1] @ v[1])) - lam * (e[0] - e[1])
    return scale * first, scale * (first - float(r @ bare.answer(r, shape, bare.s.K)) + lam * more)


@cite("gendre_2009", note="one step of the exchange between the whole and a piece, for the second estimate")
def worth(found: PartFeatures, bare: Simplified, solution: ModelSolution,
          goals: Sequence[Goal | ModeOf | BucklingOf] = (), features: Sequence[int] | None = None, reach: float = 2.5,
          cells: float = 3.0, case: str | None = None) -> tuple[DetailWorth, ...]:
    """The worth of the features that were left out of a part. ``solution``: of the bare part, one material, no
    temperature; ``goals``: linear ones (:mod:`toporlogy.fem.mesh.goals`), frequencies and buckling factors; ``cells``
    for the smallest size of a detail; ``case``: the load case of the stress."""
    m = solution.model
    if len(m.materials) != 1 or m.dim != 3:
        raise ValueError("a solid of one material")
    if solution.thermal:
        raise ValueError("a warm part: the free strains of its details are not in the formulas")
    names = [g.name for g in goals]
    if len(set(names)) < len(names):
        raise ValueError("two goals of one name")
    base = _Bare(solution)
    top = recover_stress(solution, case).largest()[0]
    values = {g.name: g.value(solution, g.case or case) if isinstance(g, Goal) else g.frequency
              if isinstance(g, ModeOf) else g.factor for g in goals}
    # places where something acts on the part: a detail that near has another formula
    held = [m.mesh.points[np.unique(a.nodes)] for a in m.acts if a.nodes is not None]
    heavy = sorted({a.kind for a in m.acts if a.nodes is None and a.vector is not None})
    out = []
    for i in features if features is not None else bare.removed:
        kind = found.items[i].kind

        def none(why: str, i: int = i, kind: str = kind) -> DetailWorth:
            return DetailWorth(i, kind, {}, values, math.nan, None, top, 0, why)
        if heavy:
            out.append(none(f"a force per volume acts on the part ({', '.join(heavy)})"))
            continue
        block = block_of(found, bare, i, reach)
        if isinstance(block, str):
            out.append(none(block))
            continue
        lo, hi = block.real.box
        if any(((x >= lo) & (x <= hi)).all(axis=1).any() for x in held):
            out.append(none("a load or a support lies in the block around it"))
            continue
        # one size for both, so that what the cells miss far from the detail cancels
        size = min(block.margin / 2.0, *(float(np.min(p.box[1] - p.box[0])) for p in (block.real, block.bare)))
        fine = min(_smallest(block.real, f) for f in block.own) / cells
        real = _Piece(block.real, block.cuts[0], size, fine, m.materials[0], own=block.own).follow(base)
        on = np.unique(np.concatenate([real.pm.mesh.facet_nodes(real.pm.facets(f)).ravel() for f in block.own]))
        pair = real, _Piece(block.bare, block.cuts[1], size, fine, m.materials[0],
                            around=_thinned(real.pm.mesh.points[on], fine)).follow(base)
        U = base.field(case).reshape(-1)
        U = U - base.answer(_left_over(pair, [p.solve(p.ends(U)) for p in pair], [p.K for p in pair]))
        s = recover_stress(real.solution(real.solve(real.ends(U)))).nodal()
        changes = {g.name: _change(pair, base, g) for g in goals}
        v = von_mises_of(s[on])
        k = int(np.argmax(v))
        x = real.pm.mesh.points[on[k]]
        out.append(DetailWorth(i, kind, {n: c[1] for n, c in changes.items()}, values, float(v[k]),
                               (float(x[0]), float(x[1]), float(x[2])), top, real.pm.mesh.n_cells,
                               firsts={n: c[0] for n, c in changes.items()}))
    return tuple(out)


def detail_budget(solution: ModelSolution, goal: Goal, details: Sequence[DetailWorth], others: Sequence[Share] = ()
                  ) -> ErrorBudget:
    """The parts of the error of one goal on the bare part: the details that were left out (the size of the sum of their
    changes), the cells, the equations that were not solved to the last digit, and ``others`` that the caller knows
    (scatter of the input, what the equations leave out). A detail without an estimate makes its share unknown."""
    lost = [w for w in details if w.why_not is not None]
    geometry = Share.unknown("geometry", f"{len(lost)} details have no estimate: {lost[0].why_not}") if lost else Share(
        "geometry", abs(math.fsum(w.changes[goal.name] for w in details)), "estimate",
        f"sum of the changes by {len(details)} details that were left out")
    mesh, _, value = goal_error(solution, goal, goal.case)
    c, red = solution._c(goal.case), solution.reduction
    left = red.T.T @ (solution.F[:, c] - np.asarray(solution.K @ solution.U[:, c]))
    z, _ = goal.second(solution)
    return ErrorBudget(value, (geometry, Share("discretization", abs(mesh), "estimate", "smooth stresses of the "
                                               "solution and of the second one for this goal"),
                               Share("algebraic", abs(float(z.U[red.masters, 0] @ left)), "estimate",
                                     "forces that the solver left over, times the second solution"), *others))
