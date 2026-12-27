"""The state of a part on another mesh of the same part: displacements, internal variables, time.

A history that has reached some state on one mesh goes on from there on another one: a finer one, because the errors
grew (:mod:`toporlogy.fem.mesh.recovery`), or one with other cells. Both meshes are drawn on the unloaded part, where
the internal variables live, so the shape that the part has now plays no role.

**Displacements** are those of the old cells at the new nodes.

**Internal variables** are known at the integration points only. In the old cell around a new point (of the same law)
the values v_q at its points are taken as a linear function of the place, by least squares, and what is left of them,
interpolated with weights between 0 and 1:

    v(x) = L(x) + Σ_q w_q(x) (v_q − L(x_q)),    w_q ∝ |ξ − ξ_q|⁻²,  Σ_q w_q = 1

So a linear field is moved without an error, a point that was a point before keeps its value, and nothing is added that
is larger than what the linear function left over. Numbers (equivalent strains, damage, porosity) stay between the
smallest and the largest value that they had in the part.

**The stress is kept, not the plastic strain.** Displacements and plastic strains, each moved with a small error of its
own, leave the difference of two large strains as elastic strain: with 10 % of plastic strain an error of 1 % is the
strain at yield. So the elastic strain is moved, and the plastic strain is what the new displacements leave over it,

    ε_p = ε_p(x) + dev[ε(u) − ε(x)]      with ε(x), ε_p(x) moved as above, ε(u) from the new displacements,

only where the material has yielded; elsewhere it stays zero. The plastic strain gets no change of volume from this, so
the pressure is that of the new displacements; in plane stress the strain across the plane takes that part and all of
the stress is kept. With creep and no plastic flow the creep strain takes the place of ε_p, with a viscoelastic law the
strain that its branches remember.

The plastic deformation gradient Fp of laws for large strains is no field that may be averaged: the mean of two of them
changes the volume. Moved is the logarithm of the elastic stretch, e = ½ ln(Fe Feᵀ); then Fp = exp(−e) F of the new
displacements, with the determinant that was moved, and the unit matrix stays where nothing has yielded. The rotation
that is chosen with this has no effect on a law whose elastic energy is isotropic, and all laws with Fp here are.

**Equilibrium.** The moved state is not quite in equilibrium. One step without a change of the time or the loads
settles it (:class:`Transferred` says how far things moved): the internal forces before that step against the largest
forces, the change of the displacements, the energy stored before and after, and what was dissipated. The energy account
of the history goes on; its imbalance contains what the change of the mesh took or gave.

What this is not: a remeshing of a strongly distorted part. The gradients still refer to the unloaded shape.
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.core.constitutive import TimeStep
from toporlogy.fem.mesh.history import follower_loads
from toporlogy.fem.mesh.locate import inverse_map, locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.part_history import PartHistory, same_laws
from toporlogy.fem.mesh.reference import get
from toporlogy.references import cite

__all__ = ["Transferred", "move_field", "transfer_state"]

_STRAINS = ("plastic_strain", "creep_strain")                    # what takes the change of the strains, in this order
_FACTORS = ("Fp", "Fv")                                          # F = Fe Fx with a law that depends on Fe Feᵀ
_NOTHING = 1e-14                                                 # an inelastic strain below this has not begun


@dataclass(frozen=True)
class Transferred:
    """What the change of the mesh did (module notes). ``cells``: number of them before and after; ``beside``: new
    nodes and points that lay outside every old cell (a curved edge) and took the values of the nearest one;
    ``residual``: imbalance of the moved state over the largest forces; ``moved``: largest change of a displacement
    while it settled, over the largest displacement; ``stored`` and ``plastic`` (∫ p dV, None without a plastic strain):
    before and after; ``dissipated``: by the settling, and before it."""

    cells: tuple[int, int]
    beside: int
    residual: float
    moved: float
    stored: tuple[float, float]
    plastic: tuple[float, float] | None
    dissipated: tuple[float, float]

    def __str__(self) -> str:
        a, b = self.stored
        return (f"{self.cells[0]} -> {self.cells[1]} cells: settled by {100 * self.moved:.2g} % of the displacements, "
                f"stored energy {100 * (b - a) / a if a else 0.0:+.2g} %")


def _log(A: np.ndarray) -> np.ndarray:
    """½ ln of symmetric positive definite A (…, 3, 3)."""
    w, Q = np.linalg.eigh(A)
    return np.asarray(np.einsum("...ik,...k,...jk->...ij", Q, 0.5 * np.log(w), Q))


def _exp(E: np.ndarray) -> np.ndarray:
    w, Q = np.linalg.eigh(0.5 * (E + np.swapaxes(E, -1, -2)))
    return np.asarray(np.einsum("...ik,...k,...jk->...ij", Q, np.exp(w), Q))


def _dev(E: np.ndarray) -> np.ndarray:
    return np.asarray(E - (np.trace(E, axis1=-2, axis2=-1) / 3.0)[..., None, None] * np.eye(3))


def _around(mesh: Mesh, points: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Cell and reference coordinates of every point; those outside of all cells take the cell that they leave least."""
    at = locate(mesh, points)
    cell, xi = at.cell.copy(), at.xi.copy()
    out = np.flatnonzero(cell < 0)
    if len(out):
        X, ref = mesh.points[mesh.cells], mesh.ref
        near = min(8, mesh.n_cells)
        _, found = cKDTree(X.mean(axis=1)).query(points[out], k=near)
        ids = np.asarray(found).reshape(len(out), near)
        x, ok = inverse_map(ref, X[ids.ravel()], np.repeat(points[out], near, axis=0))
        nodes = np.asarray(ref.nodes, float)
        centre = nodes.mean(axis=0)
        far = np.where(ok, np.linalg.norm(x - centre, axis=1), np.inf).reshape(len(out), near)
        best, all_ = far.argmin(axis=1), np.arange(len(out))
        if (far[all_, best] > 1.5 * np.linalg.norm(nodes - centre, axis=1).max()).any():
            raise ModelError("the two meshes are not of the same part: a point of the new one lies beside the old one")
        cell[out], xi[out] = ids[all_, best], x.reshape(len(out), near, -1)[all_, best]
    return cell, xi, len(out)


def move_field(v: np.ndarray, own: np.ndarray, xi: np.ndarray, cell: np.ndarray) -> np.ndarray:
    """Values ``v`` (cells, points, …) at the reference points ``own`` (points, dim) of every cell, at the reference
    points ``xi`` (n, dim) of the cells ``cell`` (n,): the formula of the module notes."""
    nc, nq = v.shape[:2]
    flat = v.reshape(nc, nq, -1)
    A = np.column_stack([np.ones(nq), own]) if nq > own.shape[1] else np.ones((nq, 1))
    fit = np.linalg.pinv(A) @ flat                                                              # (cells, 1 + dim, m)
    left = flat - A @ fit
    B = np.column_stack([np.ones(len(xi)), xi])[:, :A.shape[1]]
    d2 = ((xi[:, None, :] - own[None]) ** 2).sum(axis=2)
    on = d2 < 1e-24
    w = np.where(on.any(axis=1, keepdims=True), on, 1.0 / np.maximum(d2, 1e-300))
    w = w / w.sum(axis=1, keepdims=True)
    out = np.einsum("nb,nbm->nm", B, fit[cell]) + np.einsum("nq,nqm->nm", w, left[cell])
    return np.asarray(out.reshape(len(xi), *v.shape[2:]))


def _seen(p: PartHistory, u: np.ndarray, through: np.ndarray | None, free: Any) -> np.ndarray:
    """The displacement gradients (points, 3, 3) of which the laws make stresses."""
    hp = p.hp
    H = np.asarray(hp.gradient(u[:hp.ndof]) if hp.measure == "finite" else hp._grad(u))
    H = H.reshape(-1, *H.shape[-2:])
    out = np.zeros((len(H), 3, 3))
    out[:, :H.shape[1], :H.shape[1]] = H
    if through is not None:
        out[:, 2, 2] = through[:, 0]
        if through.shape[1] == 3:
            out[:, 1, 2] = out[:, 2, 1] = 0.5 * through[:, 1]
            out[:, 0, 2] = out[:, 2, 0] = 0.5 * through[:, 2]
    if free is not None:
        out[:, (0, 1, 2), (0, 1, 2)] -= np.asarray(free, float).reshape(len(H), -1)
    return out if hp.measure == "finite" else 0.5 * (out + np.swapaxes(out, 1, 2))


def _elastic(Fx: np.ndarray, H: np.ndarray) -> np.ndarray:
    """e = ½ ln(Fe Feᵀ) with F = Fe Fx, of (n, …, 3, 3) factors at n gradients."""
    F = (np.eye(3) + H).reshape(len(H), *(1,) * (Fx.ndim - 3), 3, 3)
    Fe = F @ np.linalg.inv(Fx)
    return _log(Fe @ np.swapaxes(Fe, -1, -2))


def _move_state(old: PartHistory, new: PartHistory, u: np.ndarray, frees: tuple[Any, Any]
                ) -> tuple[dict[str, np.ndarray], int]:
    """Internal variables at the points of ``new`` with its displacements ``u``, law by law."""
    a, b = old.hp, new.hp
    state = dict(a.store.committed)
    if set(state) != set(b.store.committed):
        raise ModelError("the laws of the two histories have other internal variables")
    was = _seen(old, a.u, state.get("through"), frees[0])
    own, out, beside = np.asarray(a.geom.rule.points, float), {k: np.array(v) for k, v in b.store.committed.items()}, 0
    seen = np.empty((b.ne * b.nq, 3, 3))
    elastic = {k: np.empty_like(out[k]) for k in _FACTORS if k in out}
    volume = {k: np.empty(out[k].shape[:-2]) for k in elastic}
    used: set[int] = set()
    for i, law in enumerate(new.laws):
        same = [j for j, q in enumerate(old.laws) if same_laws(law, q)]
        if not same:
            raise ModelError(f"the old history has no law like {getattr(law, 'name', type(law).__name__)!r} of the new "
                             "one")
        used |= set(same)
        cells, there = np.flatnonzero(np.isin(old.law_of, same)), np.flatnonzero(new.law_of == i)
        body = Mesh(old.model.mesh.points, old.model.mesh.cells[cells], old.model.mesh.element)
        cell, xi, n = _around(body, b.geom.x[there].reshape(-1, b.dim))
        beside += n
        at = (there[:, None] * b.nq + np.arange(b.nq)).ravel()
        points = (cells[:, None] * a.nq + np.arange(a.nq)).ravel()

        def moved(v: np.ndarray, cell: np.ndarray = cell, xi: np.ndarray = xi) -> np.ndarray:
            return move_field(v.reshape(-1, a.nq, *v.shape[1:]), own, xi, cell)
        seen[at] = moved(was[points])
        for k, v in state.items():
            q = v[points]
            if k in elastic:
                elastic[k][at] = moved(_elastic(q, was[points]))
                volume[k][at] = np.exp(moved(np.log(np.linalg.det(q))))
                out[k][at] = _exp(moved(_log(np.swapaxes(q, -1, -2) @ q)))
            else:
                w = moved(q)
                out[k][at] = np.clip(w, q.min(), q.max()) if q.ndim == 1 else w
    if used != set(range(len(old.laws))):
        raise ModelError("the old history has a law that the new one does not know")
    _keep_stress(out, _seen(new, u, out.get("through"), frees[1]), seen, elastic, volume, a.measure == "finite")
    return out, beside


def _keep_stress(state: dict[str, np.ndarray], H: np.ndarray, seen: np.ndarray, elastic: Mapping[str, np.ndarray],
                 volume: Mapping[str, np.ndarray], large: bool) -> None:
    """Give what the new displacements add to the moved strains to the inelastic strain (module notes)."""
    thin = state.get("through")
    if large:
        for k, e in elastic.items():
            begun = np.abs(state[k] - np.eye(3)).max(axis=(-2, -1)) > _NOTHING
            F = np.array(np.broadcast_to((np.eye(3) + H).reshape(len(H), *(1,) * (e.ndim - 3), 3, 3), e.shape))
            if thin is not None and k == "Fp":                                     # the thickness keeps all of e
                F[:, 2, 2] *= np.exp(np.trace(e, axis1=1, axis2=2)) * volume[k] / np.linalg.det(F)
                thin[:, 0] = np.where(begun, F[:, 2, 2] - 1.0, thin[:, 0])
            Fx = _exp(-_dev(e)) @ F
            Fx *= np.cbrt(volume[k] / np.linalg.det(Fx))[..., None, None]
            state[k] = np.where(begun[..., None, None], Fx, state[k])
        return
    if "strain_prev" in state:
        state["strain_prev"] = H
        return
    more, open_ = H - seen, np.ones(len(H), bool)
    if thin is not None:
        more[:, 2, 2] = -(more[:, 0, 0] + more[:, 1, 1])
    for k in _STRAINS:
        if k in state:
            begun = open_ & (np.abs(state[k]).max(axis=(1, 2)) > _NOTHING)
            state[k][begun] += _dev(more[begun])
            open_ &= ~begun
    if thin is not None:
        thin[~open_, 0] += more[~open_, 2, 2]


def _displacements(old: PartHistory, new: PartHistory) -> tuple[np.ndarray, int]:
    a, b, dim = old.model, new.model, new.model.dim
    u = np.zeros(b.n_total)
    here = b.mesh.used_nodes()
    cell, xi, beside = _around(a.mesh, b.mesh.points[here])
    nodal = old.hp.u[:a.n].reshape(-1, dim)
    u[(here[:, None] * dim + np.arange(dim)).ravel()] = np.einsum(
        "pn,pni->pi", get(a.mesh.element).shape(xi), nodal[a.mesh.cells[cell]]).ravel()
    for name, p in b.points.items():
        k = dim + b.n_rot
        u[p.first:p.first + k] = old.hp.u[a.points[name].first:a.points[name].first + k]
    return u, beside


def _plastic(p: PartHistory) -> float | None:
    v = p._plastic()
    return None if v is None else p.hp.integrate(v)


def _imbalance(p: PartHistory, asked: Mapping[str, Any], t: float) -> float:
    """Sum of what the internal forces of the present state miss on the free unknowns."""
    hp = p.hp
    r = hp._evaluate(hp.u, TimeStep(t, 0.0), free_strain=asked.get("free_strain"))
    f = np.zeros(hp.n_total) if hp.added is None else np.asarray(hp.added @ hp.u)
    f[:hp.ndof] += hp._internal(r, hp.u)[0]
    f -= np.asarray(asked["f_ext"])
    if asked["followers"]:
        f[:hp.ndof] -= follower_loads(hp.mesh, hp.u[:hp.ndof], asked["followers"], hp.thickness)[0]
    return float(np.abs(asked["conditions"][0].T @ f).sum())


@cite("peric_1996", note="that a moved state has to respect equilibrium and the law; the formulas are not from it")
def transfer_state(old: PartHistory, new: PartHistory, tol: float = 1e-10, max_iter: int = 40) -> Transferred:
    """Give ``new``, a history of the same part on another mesh, the state that ``old`` has now (module notes). ``new``
    has the same laws, load cases and reference points; what it knew before is lost. It goes on with ``run``. ``tol``
    and ``max_iter``: of the step that settles it."""
    if old.large != new.large or old.cases != new.cases or set(old.model.points) != set(new.model.points) or \
            old.model.dim != new.model.dim or old.model.plane != new.model.plane:
        raise ModelError("the two histories are not of the same part: dimension, plane state, large displacements, "
                         "load cases and reference points must agree")
    if not old.log:
        raise ModelError("the old history has not begun")
    t = old.t
    new.reset()
    new.courses = list(old.courses)
    hp, asked, before = new.hp, new._at(new.courses, t), old._at(old.courses, t)
    T, masters, u0 = asked["conditions"]
    u, beside = _displacements(old, new)
    u = np.asarray(T @ u[masters] + u0)                                             # the supports hold in the new mesh
    state, more = _move_state(old, new, u, (before.get("free_strain"), asked.get("free_strain")))
    hp.u, hp.times = u, [t]
    hp.store.restore(state)
    out_of_balance = _imbalance(new, asked, t)
    r = hp.step(TimeStep(t, 0.0), start="tangent", tol=tol, max_iter=max_iter, energy=True, **asked)
    e = r.diagnostics.get("energy")
    stored = math.nan if e is None else hp.integrate(e) + (
        0.0 if hp.added is None else 0.5 * float(hp.u @ (hp.added @ hp.u)))
    gone = hp.integrate(r.diagnostics["dissipation"]) if "dissipation" in r.diagnostics else 0.0
    assert r.load is not None and r.reactions is not None
    new.log = [dict(q) for q in old.log]
    new.sums = replace(old.sums, f=r.load.copy(), rest=r.reactions.copy(), u=r.u.copy(),
                       dissipated=old.sums.dissipated + gone)
    if "free_strain" in asked:
        new.sums.free, new.sums.stress = np.array(asked["free_strain"]), new.normal_stresses(r)
    top, a, b = float(np.abs(old.hp.u).max()), _plastic(old), _plastic(new)
    return Transferred((old.hp.ne, hp.ne), beside + more, out_of_balance / (new.sums.forces or 1.0),
                       float(np.abs(r.u - u)[:new.model.n].max()) / top if top > 0.0 else 0.0,
                       (float(old.log[-1]["stored"]), stored), None if a is None or b is None else (a, b),
                       (gone, old.sums.dissipated))
