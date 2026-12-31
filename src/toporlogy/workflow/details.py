"""What a detail is worth to a calculation: how much a result changes when a hole, a rounding or a boss is left out.

    bare = simplify(found, pick_features(found, "through hole", "fillet"))
    ... a solution on a mesh of bare.part ...
    for w in worth(found, bare, solution, goals): print(w)
    keep = [w.feature for w in worth(...) if not w.small(change=0.01, stress=200.0)]

The part is solved without the details, once. For each detail a small block around it is cut out of the part with it and
of the part without it, and both pieces are meshed. The rest of the part feels a piece by its cuts only, by the forces
A u that belong to displacements u of the cuts. So the part with the detail is the bare part with one term more,

    (K + Wᵀ D W) u = f ,        D = A_real − A_bare ,

where W gives the displacements of the cuts from those of the bare mesh. K has been factorised already, D is applied by
one solution in each piece. Conjugate gradients with K as preconditioner then need five to ten rounds, and no mesh of
the whole part with its detail. That costs seconds and gives the stress at the detail and what the detail does to the
numbers that the calculation is made for:

* **a linear goal** J with its second solution z on the bare part (a(v, z) = J(v) for all v):

      J(u) − J(u₀) = − ⟨ D W u, W z ⟩ ,

  exactly, if nothing that acts on the part and nothing that J counts lies in the block. ⟨A u, z⟩ is the energy
  ∫ σ(û) : ε(ẑ) dV of the two solutions û, ẑ in a piece that have these displacements at its cuts: a rigid motion costs
  nothing on any mesh, and energies are what finite elements know best. The force of a support has the other sign.
* **a natural frequency** and **the factor of a buckling load**: the quotient of energies over the shape φ₀ of the bare
  part and a few corrections of it, K⁻¹ times the forces that are left over (Davidson's method). Energies, masses and
  the stiffness that the stresses add are those of the bare part, less those of the bare piece, plus those of the real
  one; inside the pieces the shape is the one that is in balance at the first value. The stresses are those of the part
  with the detail.

**What the first round says.** With the displacements u₀ of the bare part at the cuts the change of a goal is
−⟨D W u₀, W z⟩ (``firsts``). For the work of the loads (a goal that is the load itself) this is never above the truth,
up to the error of the meshes: with R ⪰ 0 the stiffness of the rest at the cuts the truth is larger by
⟨D (A_real + R)⁻¹ D u₀, u₀⟩ ≥ 0. A hole is worth at least that much, and a rib no more.

**What is not exact.** The meshes of the pieces, the mesh of the bare part, and that every detail is looked at by
itself, the others left out. Both pieces are meshed twice, and the ``doubt`` is what the finer meshes change. The record
GP_G5b measures all this against full solutions.

A criterion by size is not offered: whether a detail may go is asked with a goal and a stress at hand."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from itertools import product
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment

from toporlogy.cad.features import PartFeatures
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.simplify import Simplified, _with_it, simplify
from toporlogy.core.error_budget import ErrorBudget, Share
from toporlogy.fem.mesh.goals import Goal
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import goal_error, recover_stress, von_mises_of
from toporlogy.fem.mesh.stability import added_stiffness
from toporlogy.references import cite
from toporlogy.solvers.direct import DirectSolver
from toporlogy.workflow.meshing import SizeRule, mesh_part, weights_at

__all__ = ["BucklingOf", "DetailBlock", "DetailWorth", "ModeOf", "block_of", "detail_budget", "worth"]


_ROUGH = 0.05                                       # of the displacements at the cuts, less rigid motions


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
    the cuts moving as in the bare part; ``doubts``: what finer meshes of the pieces changed; ``values``: the goals on
    the bare part; ``stress``: the largest von Mises stress on the faces of the detail, ``at`` its place;
    ``elsewhere``: the largest one in the bare part; ``why_not``: when there is no estimate, the reason; ``sharp``: it
    has an inner edge without a radius, where an elastic stress has no size."""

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
    doubts: Mapping[str, float] = field(default_factory=dict)
    sharp: bool = False

    def small(self, change: float, stress: float, sharp: bool = False) -> bool:
        """Whether the detail may be left out: every goal changes by no more than the share ``change``, the doubt
        included, and the stress at it stays below ``stress``. Without an estimate the answer is no, and also for a
        detail with a sharp inner edge, whose elastic stress grows with every finer mesh, unless ``sharp`` says that it
        shall not count."""
        if self.why_not is not None or (self.sharp and not sharp):
            return False
        return (self.sharp or self.stress < stress) and all(
            abs(d) + self.doubts[k] <= change * abs(self.values[k]) for k, d in self.changes.items())

    def __str__(self) -> str:
        if self.why_not is not None:
            return f"feature {self.feature} ({self.kind}): no estimate, {self.why_not}"
        told = ", ".join(f"{k} {d / self.values[k]:+.2%}" if self.values[k] else f"{k} {d:+.3g}"
                         for k, d in self.changes.items())
        return f"feature {self.feature} ({self.kind}): {told}; stress {self.stress:.4g} at it" + (
            ", which means little: it has a sharp inner edge" if self.sharp else "")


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


def block_of(found: PartFeatures, bare: Simplified, feature: int, reach: float = 2.0) -> DetailBlock | str:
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
    """The bare part with its solution, and answers of it to forces."""

    def __init__(self, solution: ModelSolution) -> None:
        self.s, self.m = solution, solution.model
        self._second: dict[str, tuple[np.ndarray, float]] = {}

    @cached_property
    def mass(self) -> sp.csr_matrix:
        return self.m.mass()

    def field(self, case: str | None) -> np.ndarray:
        return np.asarray(self.s.U[:self.m.n, self.s._c(case)])

    def second(self, goal: Goal) -> tuple[np.ndarray, float]:
        if goal.name not in self._second:
            z, sign = goal.second(self.s)
            self._second[goal.name] = z.U[:self.m.n, 0], sign
        return self._second[goal.name]

    @cached_property
    def _factors(self) -> Any:
        red = self.s.reduction
        return self.m.factors(red.reduce_matrix(self.s.K), red)[0]

    def answer(self, f: np.ndarray) -> np.ndarray:
        """(n,) displacements by forces ``f`` (n,) on the nodes, with the supports as they are."""
        F = np.zeros(self.m.n_total)
        F[:self.m.n] = f
        red = self.s.reduction
        return np.asarray(red.T @ np.asarray(self._factors.solve(red.T.T @ F)).ravel())[:self.m.n]

    def times(self, A: Any, v: np.ndarray) -> np.ndarray:
        x = np.zeros(self.m.n_total)
        x[:self.m.n] = v
        return np.asarray(A @ x)[:self.m.n]

    def stressed(self, case: str | None, U: np.ndarray) -> sp.csr_matrix:
        """The stiffness that the stresses of the displacements U add."""
        c = self.s._c(case)
        one = np.zeros((self.m.n_total, 1))
        one[:self.m.n, 0] = U
        return added_stiffness(ModelSolution(self.m, [self.s.names[c]], one, self.s.F[:, c:c + 1], self.s.K,
                                             self.s.reduction, self.s.group))


class _Piece:
    """One of the two pieces: its mesh, its matrices, and what is inside it when its cuts move by given functions."""

    def __init__(self, part: CadPart, cut: Sequence[int], size: float, fine: float, material: Elastic,
                 own: Sequence[int] = (), around: np.ndarray | None = None) -> None:
        self.pm = mesh_part(part, max(size, fine), plan=[SizeRule(tuple(own), fine, "the detail")] if own else [],
                            around=[] if around is None else [(around, fine)], growth=0.4)
        self.model = ElasticModel(self.pm.mesh, material)
        self.K = self.model.stiffness().tocsr()
        self.cut = np.unique(np.concatenate([self.pm.mesh.facet_nodes(self.pm.facets(f)).ravel() for f in cut]))
        free = np.setdiff1d(self.pm.mesh.used_nodes(), self.cut)
        self.free = (3 * free[:, None] + np.arange(3)).ravel()
        self.held = (3 * self.cut[:, None] + np.arange(3)).ravel()

    def inside(self, ends: np.ndarray, A: sp.csr_matrix) -> np.ndarray:
        """(n, m) fields with A u = 0 between the cuts, for the displacements ``ends`` (held, m) of the cuts."""
        lu = DirectSolver()
        lu.factor(sp.triu(A[self.free][:, self.free], format="csr"))
        out = np.zeros((self.model.n, ends.shape[1]))
        out[self.held] = ends
        out[self.free] = lu.solve(-(A[self.free][:, self.held] @ ends))
        return out

    def solution(self, u: np.ndarray) -> ModelSolution:
        red = self.model.reduce(["load"])
        return ModelSolution(self.model, ["load"], u[:, None], np.zeros((self.model.n, 1)), self.K, red,
                             self.model._group_of(red))


class _Swap:
    """The bare part with its piece taken out and the real piece put in. The two pieces are held together by the cuts,
    which move by polynomials of the place up to ``degree``: what the cuts do is smooth, and what a mesh makes of
    anything rougher would be another thing in each piece."""

    def __init__(self, bare: _Bare, block: DetailBlock, cells: float, degree: int = 4) -> None:
        # one size for both, so that what the cells miss far from the detail cancels
        size = min(block.margin / 2.0, *(float(np.min(p.box[1] - p.box[0])) for p in (block.real, block.bare)))
        size *= 3.0 / cells
        fine = min(_smallest(block.real, f) for f in block.own) / cells
        steel = bare.m.materials[0]
        real = _Piece(block.real, block.cuts[0], size, fine, steel, own=block.own)
        self.on = np.unique(np.concatenate([real.pm.mesh.facet_nodes(real.pm.facets(f)).ravel() for f in block.own]))
        other = _Piece(block.bare, block.cuts[1], size, fine, steel,
                       around=_thinned(real.pm.mesh.points[self.on], fine))
        self.bare, self.real, self.pair = bare, real, ((1.0, real), (-1.0, other))
        X = [p.pm.mesh.points[p.cut] for _, p in self.pair]
        P = np.concatenate(X)
        middle, half = 0.5 * (P.max(axis=0) + P.min(axis=0)), 0.5 * np.maximum(np.ptp(P, axis=0), 1e-300)
        e = np.array([q for q in product(range(degree + 1), repeat=3) if sum(q) <= degree])

        def powers(x: np.ndarray) -> np.ndarray:
            return np.asarray(np.prod(((x - middle) / half)[:, None, :] ** e, axis=2))
        # independent combinations of them on the nodes of both cuts
        Q, R, at = sla.qr(powers(P), mode="economic", pivoting=True)
        n = int(np.sum(np.abs(np.diag(R)) > 1e-7 * abs(R[0, 0])))
        self.basis = [np.kron(sla.solve_triangular(R[:n, :n], powers(x)[:, at[:n]].T, trans="T").T, np.eye(3))
                      for x in X]
        W, there = weights_at(bare.m.mesh, P)
        if not there.all():
            raise ValueError("a cut of the piece lies outside the bare part")
        self.of = sp.kron(W, sp.identity(3), format="csr"), np.kron(Q[:, :n], np.eye(3))
        self.at_rest = [p.inside(b, p.K) for (_, p), b in zip(self.pair, self.basis, strict=True)]
        self.D = self._less([p.K for _, p in self.pair], self.at_rest)
        self._moved: dict[str, np.ndarray] = {}

    def _less(self, A: Sequence[Any], inside: Sequence[np.ndarray]) -> np.ndarray:
        """(m, m) real piece less bare piece of the energy of A for the fields inside."""
        out = sum(sign * (E.T @ (B @ E)) for (sign, _), B, E in zip(self.pair, A, inside, strict=True))
        return np.asarray(0.5 * (out + out.T))

    def cuts(self, U: np.ndarray) -> np.ndarray:
        """(m,) what the cuts do when the bare part moves by U."""
        W, Q = self.of
        return np.asarray(Q.T @ (W @ U))

    def back(self, f: np.ndarray) -> np.ndarray:
        """Forces that belong to :meth:`cuts`, on the nodes of the bare part."""
        W, Q = self.of
        return np.asarray(W.T @ (Q @ f))

    def rough(self, case: str | None) -> float:
        """The share of the displacements at the cuts that the polynomials miss, less rigid motions."""
        W, Q = self.of
        u = W @ self.bare.field(case)
        x = np.concatenate([p.pm.mesh.points[p.cut] for _, p in self.pair])
        x = x - x.mean(axis=0)
        R = np.zeros((len(u), 6))
        R[:, :3] = np.tile(np.eye(3), (len(x), 1))
        for k in range(3):
            R[:, 3 + k] = np.cross(np.eye(3)[k], x).ravel()
        bent = u - R @ np.linalg.lstsq(R, u, rcond=None)[0]
        size = float(np.linalg.norm(bent))
        return float(np.linalg.norm(u - Q @ (Q.T @ u))) / size if size > 0.0 else 0.0

    def displacement(self, case: str | None, rtol: float = 1e-6, most: int = 60) -> np.ndarray:
        """Displacements of the part with the detail, on the nodes of the bare part."""
        name = self.bare.s.names[self.bare.s._c(case)]
        if name in self._moved:
            return self._moved[name]
        U0 = self.bare.field(case)
        r = -self.back(self.D @ self.cuts(U0))
        y = self.bare.answer(r)
        p, Kp, change, rho = y, r.copy(), np.zeros_like(U0), float(r @ y)
        first = rho
        for _ in range(most):
            if rho <= rtol ** 2 * first or first <= 0.0:
                break
            q = Kp + self.back(self.D @ self.cuts(p))
            curve = float(p @ q)
            if curve <= 0.0:
                raise ValueError("the part with this piece in it is not stable")
            a = rho / curve
            change, r = change + a * p, r - a * q
            y = self.bare.answer(r)
            rho, before = float(r @ y), rho
            p, Kp = y + rho / before * p, r + rho / before * Kp
        self._moved[name] = U0 + change
        return self._moved[name]

    def goal(self, g: Goal) -> tuple[float, float]:
        """The change of a linear goal, and its first estimate."""
        z, sign = self.bare.second(g)
        r = self.D @ self.cuts(z)
        return tuple(-sign * float(r @ self.cuts(u)) for u in (self.displacement(g.case),          # type: ignore[return-value]
                                                               self.bare.field(g.case)))

    def quotients(self, shapes: np.ndarray, B: Any, dK: np.ndarray, dB: np.ndarray, sign: float, lowest: bool,
                  rounds: int = 4) -> tuple[np.ndarray, np.ndarray]:
        """x of K v + sign · x · B v = 0 for the shapes (n, k) of the bare part: after ``rounds`` corrections of each,
        and with the shapes alone. ``dK``, ``dB``: what the pieces change in the energies of K and B. ``lowest``: the
        smallest values, whatever their shapes; otherwise those whose shapes are like the given ones."""
        V: list[np.ndarray] = []
        KV: list[np.ndarray] = []
        BV: list[np.ndarray] = []
        new, found = list(shapes.T), []
        for _ in range(rounds + 1):
            for v in new:
                for _ in range(2):                                                       # square to those before in K
                    for w, Kw in zip(V, KV, strict=True):
                        v = v - float(Kw @ v) / float(Kw @ w) * w
                size = float(np.abs(v).max())
                if not size > 1e-9 * max(1.0, float(np.abs(new[0]).max())):
                    continue
                v = v / size
                c = self.cuts(v)
                V.append(v)
                KV.append(self.bare.times(self.bare.s.K, v) + self.back(dK @ c))
                BV.append(self.bare.times(B, v) + self.back(dB @ c))
            K, P, Q = np.array(V), np.array(KV), np.array(BV)
            k, b = K @ P.T, K @ Q.T
            w, Y = sla.eigh(-sign * 0.5 * (b + b.T), 0.5 * (k + k.T))                    # 1/x, because K is definite
            n = shapes.shape[1]
            if lowest:
                at = np.argsort(-w)[:n]
            else:
                rows, columns = linear_sum_assignment(-np.abs(Y.T @ k[:, :n]))
                at = rows[np.argsort(columns)]
            found.append(1.0 / w[at])
            new = [-self.bare.answer(Y[:, i] @ (P + sign / w[i] * Q)) for i in at]
        return found[-1], found[0]

    def frequencies(self, goals: Sequence[ModeOf]) -> list[tuple[float, float]]:
        """Changes of frequencies that are nearly the same in the bare part. Which of them is which nobody can say, and
        so they are sorted."""
        f = np.array([g.frequency for g in goals])
        lam = (2.0 * math.pi * float(f.mean())) ** 2
        M = [p.model.mass().tocsr() for _, p in self.pair]
        E = [p.inside(b, (p.K - lam * m).tocsr()) for (_, p), b, m in zip(self.pair, self.basis, M, strict=True)]
        got = self.quotients(np.column_stack([np.asarray(g.shape, float).reshape(-1) for g in goals]), self.bare.mass,
                             self._less([p.K for _, p in self.pair], E), self._less(M, E), -1.0, False)
        a, b = (np.sort(np.sqrt(np.maximum(x, 0.0))) / (2.0 * math.pi) for x in got)
        rank = np.argsort(np.argsort(f, kind="stable"), kind="stable")
        return [(float(a[r] - g.frequency), float(b[r] - g.frequency)) for r, g in zip(rank, goals, strict=True)]

    def buckling(self, goals: Sequence[BucklingOf]) -> list[tuple[float, float]]:
        """Changes of the lowest factors of one load case. A shape more, made by lot, looks for a lower factor whose
        shape was not given, as in a tube that may buckle to every side."""
        case, first = goals[0].case, min(g.factor for g in goals)
        U = self.displacement(case)
        G = [added_stiffness(p.solution(E @ self.cuts(U))) for (_, p), E in zip(self.pair, self.at_rest, strict=True)]
        E = [p.inside(b, (p.K + first * q).tocsr()) for (_, p), b, q in zip(self.pair, self.basis, G, strict=True)]
        B = self.bare.stressed(case, U)
        lot = np.random.default_rng(0).standard_normal((self.bare.m.n, 1))
        for _ in range(3):
            lot = -self.bare.answer(self.bare.times(B, lot[:, 0]))[:, None]
        shapes = np.column_stack([*(np.asarray(g.shape, float).reshape(-1) for g in goals), lot[:, 0]])
        a, b = (np.sort(x) for x in self.quotients(shapes, B, self._less([p.K for _, p in self.pair], E),
                                                   self._less(G, E), 1.0, True))
        rank = np.argsort(np.argsort([g.factor for g in goals], kind="stable"), kind="stable")
        return [(float(a[r] - g.factor), float(b[r] - g.factor)) for r, g in zip(rank, goals, strict=True)]

    def changes(self, goals: Sequence[Goal | ModeOf | BucklingOf]) -> dict[str, tuple[float, float]]:
        """Name of a goal to its change and to the first estimate of it."""
        out = {g.name: self.goal(g) for g in goals if isinstance(g, Goal)}
        same: list[list[ModeOf]] = []
        for g in sorted((g for g in goals if isinstance(g, ModeOf)), key=lambda g: g.frequency):
            if same and g.frequency <= 1.01 * same[-1][0].frequency:
                same[-1].append(g)
            else:
                same.append([g])
        for few in same:
            out |= {g.name: c for g, c in zip(few, self.frequencies(few), strict=True)}
        loads: dict[str | None, list[BucklingOf]] = {}
        for q in goals:
            if isinstance(q, BucklingOf):
                loads.setdefault(q.case, []).append(q)
        for own in loads.values():
            out |= {q.name: c for q, c in zip(own, self.buckling(own), strict=True)}
        return out

    def stress(self, case: str | None) -> tuple[float, tuple[float, float, float]]:
        """The largest von Mises stress on the faces of the detail, and its place."""
        s = recover_stress(self.real.solution(self.at_rest[0] @ self.cuts(self.displacement(case)))).nodal()
        v = von_mises_of(s[self.on])
        k = int(np.argmax(v))
        x = self.real.pm.mesh.points[self.on[k]]
        return float(v[k]), (float(x[0]), float(x[1]), float(x[2]))


def _sharp(found: PartFeatures, feature: int) -> bool:
    """Whether a face of the detail meets another one in an inner edge without a radius."""
    s = found.surfaces
    return any(q.kind == "concave" for i in {s.of[f] for f in _with_it(found, feature)} for q in s.links(i))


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


@cite("gendre_2009", note="one step of the exchange between the whole and a piece, for the second estimate")
def worth(found: PartFeatures, bare: Simplified, solution: ModelSolution,
          goals: Sequence[Goal | ModeOf | BucklingOf] = (), features: Sequence[int] | None = None, reach: float = 2.0,
          cells: float = 4.0, case: str | None = None) -> tuple[DetailWorth, ...]:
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
        # the largest block that keeps clear of everything that acts
        near = reach
        while True:
            block = block_of(found, bare, i, near)
            if isinstance(block, str) and "whole part" not in block:
                break
            lo, hi = (found.part.box if isinstance(block, str) else block.real.box)
            clear = not any(((x >= lo) & (x <= hi)).all(axis=1).any() for x in held)
            if (clear and not isinstance(block, str)) or near < 0.8:
                break
            near /= 1.4
        if isinstance(block, str):
            out.append(none(block))
            continue
        if not clear:
            out.append(none("a load or a support lies too near"))
            continue
        fine = _Swap(base, block, cells)
        if fine.rough(case) > _ROUGH:
            out.append(none(f"the displacements at the cuts are not smooth ({fine.rough(case):.1%} is no polynomial)"))
            continue
        coarse = _Swap(base, block, cells / 1.4)
        now, less = fine.changes(goals), coarse.changes(goals)
        top_here, at = fine.stress(case)
        out.append(DetailWorth(i, kind, {n: c[0] for n, c in now.items()}, values, top_here, at, top,
                               fine.real.pm.mesh.n_cells, firsts={n: c[1] for n, c in now.items()},
                               doubts={n: abs(c[0] - less[n][0]) for n, c in now.items()}, sharp=_sharp(found, i)))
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
