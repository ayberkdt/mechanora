"""What a detail is worth to a calculation: how much a result changes when a hole, a rounding or a boss is left out.

    bare = simplify(found, select(found, "through hole", "fillet"))
    ... a solution on a mesh of bare.part ...
    for w in worth(found, bare, solution, goals): print(w)
    keep = [w.feature for w in worth(...) if not w.small(change=0.01, stress=200.0)]

The part is solved without the details, once. For each detail a small piece of the real part around it is meshed and
solved with the displacements of the bare part at its cuts; that costs seconds and says two things: the stress at the
detail, and what the detail does to the numbers that the calculation is made for.

**The formulas** are exact for the true displacement u of the part with its details. Let S be the bare part with the
solution u₀ and the second solution z of a goal J (a(v, z) = J(v) for all v), P the real part. Where P has less material
than S, Γ⁻ are the faces of P inside S; where it has more, Γ⁺ are the faces of S inside P; n points out of the part that
the face belongs to:

    J(u) − J(u₀) = − ∫_{Γ⁻} (σ(z) n_P) · u dA + ∫_{Γ⁺} (σ(u) n_S) · z dA .

They follow from a(u₀, v) = l(v) on S and a(u, v) = l(v) on P with the functions of one continued into the other, and
hold as long as no load, no support and nothing that J counts lies on the detail. For a natural frequency with
λ = ω² and shapes of unit modal mass the same integrals with both functions the shape give λ₀ − λ. For the factor λ of a
buckling load with the shape ψ₀ and g(u; ψ, ψ) = ∫ ∇ψ σ(u) ∇ψ dV the tractions are those of the growing deflection,
σ(ψ) n + λ₀ ∇ψ σ(u₀) n, and the change of the stress that drives the buckling comes on top, by a second solution of its
own (see :func:`_buckling_change`).

The tractions of a piece of material on which nothing acts have no resultant. A rigid motion therefore does no work with
them, but with the small errors of a mesh it would do much, because a detail moves far more than it deforms. The rigid
part of u and z on the faces is taken out, and what it stands for (the inertia of the detail in a vibration, the turning
of its stresses in buckling) is integrated over the volume of the detail.

**What makes it an estimate:** u in the integrals is that of the small piece, whose cuts move as in the bare part.
Details farther apart than their pieces do not see each other. The error falls with the size of the piece, and it is
measured against full solutions in the record GP_G5b.

A criterion by size is not offered: whether a detail may go is asked with a goal and a stress at hand."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.cad.features import PartFeatures
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.queries import inside_part
from toporlogy.cad.simplify import Simplified, _with_it
from toporlogy.core import tensor as T
from toporlogy.core.error_budget import ErrorBudget, Share
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.goals import Goal
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import goal_error, recover_stress
from toporlogy.workflow.meshing import field_at, mesh_part

__all__ = ["BucklingOf", "DetailWorth", "ModeOf", "Patch", "detail_budget", "patch_of", "worth"]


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
class Patch:
    """The piece of the real part around a detail. ``cut``: numbers of its faces that lie on the cuts; ``margin``: how
    far the cuts are from the detail."""

    part: CadPart
    cut: tuple[int, ...]
    margin: float


@dataclass(frozen=True)
class DetailWorth:
    """``changes``: goal to how much its value grows by the detail (real part less bare part); ``values``: the goals on
    the bare part; ``stress``: the largest von Mises stress on the faces of the detail, ``at`` its place; ``elsewhere``:
    the largest one in the bare part; ``why_not``: when there is no estimate, the reason."""

    feature: int
    kind: str
    changes: Mapping[str, float]
    values: Mapping[str, float]
    stress: float
    at: tuple[float, float, float] | None
    elsewhere: float
    cells: int
    why_not: str | None = None

    def small(self, change: float, stress: float) -> bool:
        """Whether the detail may be left out: every goal changes by no more than the share ``change``, and the stress
        at it stays below ``stress``. Without an estimate the answer is no."""
        return self.why_not is None and self.stress < stress and all(
            abs(d) <= change * abs(self.values[k]) for k, d in self.changes.items())

    def __str__(self) -> str:
        if self.why_not is not None:
            return f"feature {self.feature} ({self.kind}): no estimate, {self.why_not}"
        told = ", ".join(f"{k} {d / self.values[k]:+.2%}" if self.values[k] else f"{k} {d:+.3g}"
                         for k, d in self.changes.items())
        return f"feature {self.feature} ({self.kind}): {told}; stress {self.stress:.4g} at it"


def patch_of(found: PartFeatures, feature: int, reach: float = 2.5) -> Patch | str:
    """The real part inside a box around a detail, ``reach`` times the middle one of its three sizes away from it, or
    why there is none."""
    K, part = occ(), found.part
    s = found.surfaces
    ids = _with_it(found, feature)
    P = np.concatenate([s.sheets[i].points for i in {s.of[f] for f in ids} if len(s.sheets[i].points)] or [
        np.array([part.faces[f].centre for f in ids])])
    lo, hi = P.min(axis=0), P.max(axis=0)
    r = max((s.sheets[i].form.radius or 0.0) for i in {s.of[f] for f in ids} if s.sheets[i].kind != "plane") if any(
        s.sheets[i].kind != "plane" for i in {s.of[f] for f in ids}) else 0.0
    size = max(float(np.sort(hi - lo)[1]), min(r, float((hi - lo).max())))
    margin = reach * size
    lo, hi = lo - margin, hi + margin
    # a cut in the plane of a face of the part would be neither the one nor the other
    for f in part.faces:
        if f.kind == "plane" and f.form.axis is not None and f.form.origin is not None:
            a = np.asarray(f.form.axis)
            k = int(np.abs(a).argmax())
            if abs(a[k]) > 1.0 - 1e-6:
                for box, sign in ((lo, -1.0), (hi, 1.0)):
                    if abs(f.form.origin[k] - box[k]) < 0.05 * margin:
                        box[k] += sign * 0.1 * margin
    if (lo < part.box[0]).all() and (hi > part.box[1]).all():
        return "the piece around it is the whole part"
    block = K.BRepPrimAPI_MakeBox(K.gp_Pnt(*lo.tolist()), K.gp_Pnt(*hi.tolist())).Shape()
    whole = cad_part(K.BRepAlgoAPI_Common(part.shape, block).Shape(), "piece")
    middle = np.array([part.faces[f].centre for f in ids])
    best, piece = -1, None
    for solid in whole.parts_of_shape["solids"]:
        q = cad_part(solid, "piece")
        n = sum(min(math.dist(g.centre, m) for g in q.faces) < 1e-6 * margin + 1e-6 for m in middle.tolist())
        if n > best:
            best, piece = n, q
    if piece is None or best < 1:
        return "the kernel could not cut a piece around it"
    cut = []
    for f in piece.faces:
        if f.kind == "plane" and f.form.axis is not None and f.form.origin is not None:
            a = np.abs(np.asarray(f.form.axis))
            k = int(a.argmax())
            if a[k] > 1.0 - 1e-9 and min(abs(f.form.origin[k] - lo[k]), abs(f.form.origin[k] - hi[k])) < 1e-9 * (
                    1.0 + abs(f.form.origin[k])):
                cut.append(f.id)
    if not cut:
        return "the piece around it has no cut"
    return Patch(piece, tuple(cut), margin)


class _Bare:
    """The bare part with its solution, and what is asked of it again and again."""

    def __init__(self, solution: ModelSolution, part: CadPart) -> None:
        self.s, self.m, self.part = solution, solution.model, part
        self._stress: dict[str, np.ndarray] = {}
        self._second: dict[str, tuple[np.ndarray, np.ndarray, float]] = {}

    def fields(self, case: str | None) -> tuple[np.ndarray, np.ndarray]:
        """Nodal displacements (n, 3) and stresses (n, 6) of a load case."""
        name = self.s.names[self.s._c(case)]
        if name not in self._stress:
            self._stress[name] = recover_stress(self.s, name).nodal()
        return self.s.U[:self.m.n, self.s._c(case)].reshape(-1, 3), self._stress[name]

    def second(self, goal: Goal) -> tuple[np.ndarray, np.ndarray, float]:
        if goal.name not in self._second:
            z, sign = goal.second(self.s)
            self._second[goal.name] = z.U[:self.m.n, 0].reshape(-1, 3), recover_stress(z).nodal(), sign
        return self._second[goal.name]

    def driver(self, g: BucklingOf, psi: np.ndarray, turned: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """z and Q of :func:`_buckling_change`."""
        key = f"driver of {g.name}"
        if key not in self._second:
            m, pr = self.m, self.m.problem
            geom = pr.geom
            grad = np.einsum("eni,eqnj->eqij", psi[m.mesh.cells], geom.dNdx)
            D = m.materials[0].matrix(3, m.plane)
            load = np.einsum("eqkj,eqk,eq->ej", pr.strain_matrix(geom), _squared(grad) @ D, geom.dV)
            f = np.zeros(m.n_total)
            f[:m.n] = assemble_vector(pr.ndof, pr.cell_dofs, load)
            z, sign = Goal(key, f).second(self.s)
            self._second[key] = (z.U[:m.n, 0].reshape(-1, 3), recover_stress(z).nodal() - _squared(turned) @ D, sign)
        return self._second[key][:2]

    def of_shape(self, name: str, U: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        key = f"shape of {name}"
        if key not in self._stress:
            full = np.zeros((self.m.n_total, 1))
            full[:self.m.n, 0] = np.asarray(U, float).reshape(-1)
            shape = ModelSolution(self.m, [key], full, np.zeros_like(full), self.s.K, self.s.reduction, self.s.group)
            self._stress[key] = recover_stress(shape).nodal()
        return np.asarray(U, float).reshape(-1, 3), self._stress[key]


def _squared(G: np.ndarray) -> np.ndarray:
    """Voigt strains (…, 6) of ∇ψᵀ ∇ψ."""
    E = np.einsum("...ki,...kj->...ij", G, G)
    return np.stack([E[..., i, j] * (1.0 if i == j else 2.0) for i, j in T.voigt_pairs(3)], axis=-1)


def _tractions(S: np.ndarray, n: np.ndarray) -> np.ndarray:
    """σ n of Voigt stresses (q, 6) and normals (q, 3)."""
    return np.einsum("qij,qj->qi", _full(S), n)


def _full(S: np.ndarray) -> np.ndarray:
    out = np.zeros((len(S), 3, 3))
    for k, (i, j) in enumerate(T.voigt_pairs(3)):
        out[:, i, j] = out[:, j, i] = S[:, k]
    return out


class _Local:
    """The piece around a detail: its mesh, the faces that count, and solutions with the bare part's motion at the
    cuts."""

    def __init__(self, patch: Patch, bare: _Bare, material: Elastic, cells: float, ids: Sequence[Any]) -> None:
        part = patch.part
        size = float(np.min(part.box[1] - part.box[0]))
        near = [f.id for f in part.faces if f.id not in patch.cut]
        own = [f for f in near if any(math.dist(part.faces[f].centre, c) < 1e-6 * patch.margin + 1e-6 for c in ids)]
        from toporlogy.workflow.meshing import SizeRule
        fine = min((_smallest(part, f) for f in own), default=size) / cells
        plan = [SizeRule(tuple(own), fine, "the detail")] if own else []
        self.pm = mesh_part(part, max(patch.margin / 2.0, fine), plan=plan, growth=0.4)
        self.patch, self.bare, self.own = patch, bare, own
        self.model = ElasticModel(self.pm.mesh, material)
        self._lu: tuple[float, Any] | None = None
        self.cut = np.unique(np.concatenate([self.pm.mesh.facet_nodes(self.pm.facets(f)).ravel() for f in patch.cut]))
        self.free = np.setdiff1d(self.pm.mesh.used_nodes(), self.cut)
        self.K = self.model.stiffness().tocsc()
        # Γ⁻: faces of the piece inside the bare part, by the middle of each facet
        rest = np.concatenate([self.pm.facets(f) for f in near]) if near else np.empty((0, 2), int)
        fg, rest = self.model.problem.facet_geometry(rest)
        inner = inside_part(bare.part, fg.x.mean(axis=1), 1e-5 * patch.margin) > 0
        self.lost = _Faces(fg.x[inner].reshape(-1, 3), fg.normal[inner].reshape(-1, 3), fg.dS[inner].ravel())
        # Γ⁺: faces of the bare part inside the piece
        lo, hi = part.box
        b = bare.m.mesh.boundary_facets()
        X = bare.m.mesh.points[bare.m.mesh.facet_nodes(b)]
        b = b[((X.min(axis=1) <= hi) & (X.max(axis=1) >= lo)).all(axis=1)]
        self.gained = _Faces(np.empty((0, 3)), np.empty((0, 3)), np.empty(0))
        if len(b):
            fg, b = bare.m.problem.facet_geometry(b, degree=8)
            x = fg.x.reshape(-1, 3)
            here = inside_part(part, x, 1e-5 * patch.margin) > 0
            self.gained = _Faces(x[here], fg.normal.reshape(-1, 3)[here], fg.dS.ravel()[here])

    def solve(self, U: np.ndarray, shift: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
        """Displacements and stresses (nodal) of the piece whose cuts move as ``U`` of the bare part; ``shift``: λ of a
        vibration."""
        at = field_at(self.bare.m.mesh, U, self.pm.mesh.points[self.cut])
        if np.isnan(at).any():
            raise ValueError("a cut of the piece lies outside the bare part")
        A = self.K if not shift else (self.K - shift * self.model.mass()).tocsc()
        i = (3 * self.free[:, None] + np.arange(3)).ravel()
        c = (3 * self.cut[:, None] + np.arange(3)).ravel()
        u = np.zeros(self.model.n)
        u[c] = at.ravel()
        if self._lu is None or self._lu[0] != shift:
            self._lu = shift, spla.splu(A[i][:, i], permc_spec="COLAMD")
        u[i] = self._lu[1].solve(-(A[i][:, c] @ u[c]))
        red = self.model.reduce(["load"])
        whole = ModelSolution(self.model, ["load"], u[:, None], np.zeros((self.model.n, 1)), sp.csr_matrix(self.K), red,
                              self.model._group_of(red))
        return u.reshape(-1, 3), recover_stress(whole).nodal()

    def change(self, u: np.ndarray, su: np.ndarray, z: np.ndarray, sz: np.ndarray, inertia: float = 0.0) -> float:
        """The formula of the module: u and its stress on the piece, z and its stress on the bare part; ``inertia``:
        λ ρ of a vibration."""
        big, small = self.bare.m.mesh, self.pm.mesh
        out = 0.0
        if len(self.lost.x):
            t = _tractions(field_at(big, sz, self.lost.x), self.lost.n)
            rest, rigid = _without_rigid(self.lost, field_at(small, u, self.lost.x))
            out -= float(np.nansum((t * rest).sum(axis=1) * self.lost.w))
            if inertia:
                x, w = self.gone
                out -= inertia * float(np.nansum((field_at(big, z, x) * rigid.at(x)).sum(axis=1) * w))
        if len(self.gained.x):
            t = _tractions(field_at(small, su, self.gained.x), self.gained.n)
            rest, rigid = _without_rigid(self.gained, field_at(big, z, self.gained.x))
            out += float(np.nansum((t * rest).sum(axis=1) * self.gained.w))
            if inertia:
                x, w = self.come
                out += inertia * float(np.nansum((field_at(small, u, x) * rigid.at(x)).sum(axis=1) * w))
        return out

    @cached_property
    def gone(self) -> tuple[np.ndarray, np.ndarray]:
        """Places and volumes of the material that only the bare part has."""
        return self._only(self.bare.m, self.pm.part)

    @cached_property
    def come(self) -> tuple[np.ndarray, np.ndarray]:
        """Places and volumes of the material that only the real part has."""
        return self._only(self.model, self.bare.part)

    def _only(self, m: ElasticModel, other: CadPart) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = self.pm.part.box
        g = m.problem.geom
        x = np.einsum("qn,eni->eqi", m.mesh.ref.shape(g.rule.points), m.mesh.cell_points())
        near = ((x > lo) & (x < hi)).all(axis=2)
        X, w = x[near], g.dV[near]
        out = inside_part(other, X, 1e-6 * self.patch.margin) < 0 if len(X) else np.zeros(0, bool)
        return X[out], w[out]


@dataclass(frozen=True)
class _Rigid:
    """The motion c + W (x - o)."""

    c: np.ndarray
    W: np.ndarray
    o: np.ndarray

    def at(self, x: np.ndarray) -> np.ndarray:
        return np.asarray(self.c + (x - self.o) @ self.W.T)


def _without_rigid(f: _Faces, v: np.ndarray) -> tuple[np.ndarray, _Rigid]:
    """A field on faces less the rigid motion that is nearest to it, and that motion."""
    ok = np.isfinite(v).all(axis=1)
    x, w = f.x[ok], np.sqrt(f.w[ok])
    o = (f.x[ok] * f.w[ok, None]).sum(axis=0) / f.w[ok].sum()
    size = float(np.abs(x - o).max()) or 1.0
    A = np.zeros((len(x), 3, 6))
    A[:, :, :3] = np.eye(3)
    r = (x - o) / size
    for k, (i, j) in enumerate(((1, 2), (2, 0), (0, 1))):                                 # u_j = ω_k r_i, u_i = -ω_k r_j
        A[:, j, 3 + k], A[:, i, 3 + k] = r[:, i], -r[:, j]
    q, *_ = np.linalg.lstsq((A * w[:, None, None]).reshape(-1, 6), (v[ok] * w[:, None]).ravel(), rcond=None)
    W = np.zeros((3, 3))
    for k, (i, j) in enumerate(((1, 2), (2, 0), (0, 1))):
        W[j, i], W[i, j] = q[3 + k] / size, -q[3 + k] / size
    rigid = _Rigid(q[:3], W, o)
    return v - rigid.at(f.x), rigid


@dataclass(frozen=True)
class _Faces:
    x: np.ndarray
    n: np.ndarray
    w: np.ndarray


def _smallest(part: CadPart, face: int) -> float:
    """The size of a face that a mesh has to follow: a third of its circle, or its narrowest way across."""
    f = part.faces[face]
    r = f.form.minor if f.kind == "torus" else f.form.radius
    across = 2.0 * f.area / max(math.fsum(part.edges[e].length for e in part.face_edges[face]), 1e-300)
    return min(across, 0.5 * math.pi * r) if r else across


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
    base = _Bare(solution, bare.part)
    u0, _ = base.fields(case)
    top = recover_stress(solution, case).largest()[0]
    values = {g.name: g.value(solution, g.case or case) if isinstance(g, Goal) else g.frequency
              if isinstance(g, ModeOf) else g.factor for g in goals}
    # places where something acts on the part: a detail that near has another formula
    held = [m.mesh.points[np.unique(a.nodes)] for a in m.acts if a.nodes is not None and a.kind != "spin"]
    out = []
    for i in features if features is not None else bare.removed:
        kind = found.items[i].kind

        def none(why: str, i: int = i, kind: str = kind) -> DetailWorth:
            return DetailWorth(i, kind, {}, values, math.nan, None, top, 0, why)
        patch = patch_of(found, i, reach)
        if isinstance(patch, str):
            out.append(none(patch))
            continue
        lo, hi = patch.part.box
        ids = [found.part.faces[f].centre for f in _with_it(found, i)]
        P = np.array(ids)
        box = P.min(axis=0) - 0.1 * patch.margin, P.max(axis=0) + 0.1 * patch.margin
        if any(((x >= box[0]) & (x <= box[1])).all(axis=1).any() for x in held):
            out.append(none("a load or a support lies at it"))
            continue
        local = _Local(patch, base, m.materials[0], cells, ids)
        u, su = local.solve(u0)
        changes: dict[str, float] = {}
        for g in goals:
            if isinstance(g, Goal):
                z, sz, sign = base.second(g)
                w = (u, su) if g.case in (None, case) else local.solve(base.fields(g.case)[0])
                changes[g.name] = sign * local.change(*w, z, sz)
            elif isinstance(g, ModeOf):
                lam = (2 * math.pi * g.frequency) ** 2
                shape, stress = base.of_shape(g.name, g.shape)
                dl = -local.change(*local.solve(shape, lam), shape, stress, lam * m.materials[0].rho)
                changes[g.name] = math.sqrt(max(lam + dl, 0.0)) / (2 * math.pi) - g.frequency
            else:
                changes[g.name] = _buckling_change(local, base, g)
        on = np.unique(np.concatenate([local.pm.mesh.facet_nodes(local.pm.facets(f)).ravel() for f in local.own])) \
            if local.own else local.free
        s = su[on]
        v = np.sqrt(np.maximum(0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - s[:, 2]) ** 2 + (s[:, 2] - s[:, 0]) ** 2)
                               + 3.0 * (s[:, 3:] ** 2).sum(axis=1), 0.0))
        k = int(np.argmax(v))
        x = local.pm.mesh.points[on[k]]
        out.append(DetailWorth(i, kind, changes, values, float(v[k]), (float(x[0]), float(x[1]), float(x[2])), top,
                               local.pm.mesh.n_cells))
    return tuple(out)


def _gradient(m: ElasticModel, U: np.ndarray) -> np.ndarray:
    """(n_nodes, 3, 3) mean of ∂u_i/∂x_j over the cells around each node."""
    ref = m.mesh.ref
    X, u = m.mesh.cell_points(), U[m.mesh.cells]
    G = np.empty((m.mesh.n_cells, ref.n_nodes, 3, 3))
    for a, xi in enumerate(ref.nodes):
        d = ref.grad(xi[None])[0]
        J = np.einsum("eni,nj->eij", X, d)
        G[:, a] = np.einsum("eni,nj->eij", u, d) @ np.linalg.inv(J)
    at, n = m.mesh.cells.ravel(), m.mesh.n_nodes
    count = np.maximum(np.bincount(at, minlength=n), 1)
    return np.stack([np.bincount(at, G[..., i, j].ravel(), n) / count for i in range(3) for j in range(3)],
                    axis=1).reshape(n, 3, 3)


def _buckling_change(local: _Local, bare: _Bare, g: BucklingOf) -> float:
    """By how much the factor λ of a buckling load grows by the detail.

    a(ψ, v) + λ g(u; ψ, v) = 0 holds on both parts, with g(u; ψ, v) = ∫ ∇ψ σ(u) : ∇v dV. One function continued into the
    other part and the two equations subtracted give, to first order in the detail,

        g(u₀; ψ₀, ψ₀) δλ = X − λ B,
        X = − ∫_{Γ⁻} (P(ψ₀) n_P) · ψ dA + ∫_{Γ⁺} (P(ψ) n_S) · ψ₀ dA,       P(ψ) = σ(ψ) + λ ∇ψ σ(u),
        B = − ∫_{Γ⁻} (Q n_P) · u dA + ∫_{Γ⁺} (σ(u) n_S) · z dA + g(u₀; ψ₀, ψ₀) of the material that is gone.

    z is the second solution of the goal v → g(v; ψ₀, ψ₀) on the bare part, and Q = σ(z) − C : (∇ψ₀ᵀ ∇ψ₀) its stress
    without the sources inside. g(u₀; ψ₀, ψ₀) is −a(ψ₀, ψ₀)/λ."""
    m, lam = bare.m, g.factor
    psi, spsi = bare.of_shape(g.name, g.shape)
    u0, s0 = bare.fields(g.case)
    turned = _gradient(m, psi)
    z, sz = bare.driver(g, psi, turned)
    big, small = m.mesh, local.pm.mesh
    w, sw = local.solve(psi)
    u, su = local.solve(u0)
    X = 0.0
    if len(local.lost.x):
        P0 = _full(spsi) + lam * np.einsum("nik,nkj->nij", turned, _full(s0))
        t = np.einsum("qij,qj->qi", field_at(big, P0.reshape(-1, 9), local.lost.x).reshape(-1, 3, 3), local.lost.n)
        rest, rigid = _without_rigid(local.lost, field_at(small, w, local.lost.x))
        X -= float(np.nansum((t * rest).sum(axis=1) * local.lost.w))
        X += lam * _turned_work(big, turned, s0, rigid.W, *local.gone)
    if len(local.gained.x):
        bent = _gradient(local.model, w)
        P1 = _full(sw) + lam * np.einsum("nik,nkj->nij", bent, _full(su))
        there = field_at(small, P1.reshape(-1, 9), local.gained.x).reshape(-1, 3, 3)
        t = np.einsum("qij,qj->qi", there, local.gained.n)
        rest, rigid = _without_rigid(local.gained, field_at(big, psi, local.gained.x))
        X += float(np.nansum((t * rest).sum(axis=1) * local.gained.w))
        X -= lam * _turned_work(small, bent, su, rigid.W, *local.come)
    B = local.change(u, su, z, sz) + _turned_work(big, turned, s0, None, *local.gone)
    flat = np.zeros(m.n_total)
    flat[:m.n] = psi.reshape(-1)
    whole = -float(flat @ (bare.s.K @ flat)) / lam
    return (X - lam * B) / whole


def _turned_work(mesh: Any, G: np.ndarray, S: np.ndarray, W: np.ndarray | None, x: np.ndarray, w: np.ndarray) -> float:
    """∫ (G σ) : W over the places x with the volumes w; W: a matrix, or G itself when nothing is given."""
    if not len(x):
        return 0.0
    g, s = field_at(mesh, G.reshape(-1, 9), x).reshape(-1, 3, 3), _full(field_at(mesh, S, x))
    other = g if W is None else np.broadcast_to(W, g.shape)
    return float(np.nansum(np.einsum("qik,qkj,qij->q", g, s, other) * w))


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
