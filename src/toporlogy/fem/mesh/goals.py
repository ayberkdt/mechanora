"""Numbers that a calculation is made for: what they are of a solution, and how large their error is.

A goal is a linear function J of the displacements that has a finite answer for every part: a mean over a face or a
region, a motion of a reference point, the force of a support. A second solution z, with J in the place of the loads,
says how much each cell matters for it. With e and e* the errors of the two solutions

    J(u) − J(u_h) = a(e, e*),      force of a support: R − R_h = −a(e, e*),

where z of a support is the shape of the part when that support moves by one along the wanted direction and nothing else
acts (the errors of displacements that are exact at the supports do no work with z, but they do with e*). Both errors
come from smooth stresses (:mod:`toporlogy.fem.mesh.recovery`), so the result is an estimate and no bound.

The value at a point is not offered. For a displacement z would be the answer to a point load, whose energy is infinite,
and a stress at a point has no such z at all. The largest stress is found by refining where it is
(``adapt(…, peak=…)``).
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core import tensor as T
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.constraints import ContradictoryConstraints, LinearConstraints
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.references import cite

__all__ = ["Goal", "GoalError", "force_of_support", "mean_displacement", "mean_stress", "motion_of_point"]


class GoalError(ModelError):
    """A goal that has no error to speak of."""


@dataclass(frozen=True)
class Goal:
    """J(u) = ``weights`` · u, or the force of the support ``support`` along ``along``. ``name``: in words; ``case``:
    the only load case it is about, or None for all. ``free``: what a free strain in the cells takes away from it
    (n_cells, k), per volume."""

    name: str
    weights: np.ndarray | None = None
    support: str = ""
    along: np.ndarray | None = None
    case: str | None = None
    free: np.ndarray | None = None

    def value(self, solution: ModelSolution, case: str | None = None) -> float:
        """The goal of a load case."""
        if self.weights is None:
            assert self.along is not None
            return float(solution.reaction(self.support, case)[0][:len(self.along)] @ self.along)
        c, m = solution._c(case), solution.model
        out = float(self.weights @ solution.U[:len(self.weights), c])
        e0 = None if self.free is None else m._thermal_strain(solution.thermal.get(solution.names[c]))
        if e0 is None:
            return out
        assert self.free is not None
        w = m.problem.geom.dV * (m.thickness if m.dim == 2 and not m.around else 1.0)
        return out - float((np.einsum("eqk,ek->eq", e0, self.free) * w).sum())

    def size(self, solution: ModelSolution, case: str | None = None) -> float:
        """What the value is made of before its parts take each other away."""
        c = solution._c(case)
        return solution._forces(c) if self.weights is None else float(
            np.abs(self.weights * solution.U[:len(self.weights), c]).sum())

    @cite("becker_rannacher_2001", note="a second solution weighs the errors; the formula for supports is derived here")
    def second(self, solution: ModelSolution) -> tuple[ModelSolution, float]:
        """The solution z of the module notes on the same mesh, and the sign of a(e, e*)."""
        m, red = solution.model, solution.reduction
        if self.weights is not None:
            j = np.zeros(m.n_total)
            j[:len(self.weights)] = self.weights
            z, _ = m._linear_solve(solution.K, np.asarray(red.T.T @ j)[:, None], red, "auto")
            return ModelSolution(m, ["goal"], np.asarray(red.T @ z), j[:, None], solution.K, red, solution.group), 1.0
        con, group = m.constraints(solution.names)
        ids = [g for g, r in enumerate(m.rows) if r.support and r.label == self.support]
        if not ids:
            raise ModelError(f"no support {self.support!r} with equations; there are {', '.join(m.supports())}")
        move = np.zeros(m.n_total)
        assert self.along is not None
        move[:m.n] = np.tile(self.along, m.n // m.dim)
        for p in m.points.values():
            move[p.first:p.first + m.dim] = self.along
        d = np.where(np.isin(group, ids), con.C @ move, 0.0)
        try:
            own = LinearConstraints(con.C, d[:, None], con.labels).eliminate(
                np.concatenate([m.problem.active, np.arange(m.n, m.n_total)]), redundant="drop")
        except ContradictoryConstraints as e:
            raise GoalError(f"another support holds nodes of {self.support!r} in the same direction, so there is no "
                            f"telling whose force it is, and no error of it: {e}") from e
        F = np.zeros((m.n_total, 1))
        z, _ = m._linear_solve(solution.K, own.reduce_load(solution.K, F), own, "auto")
        U = own.expand(z)
        return ModelSolution(m, ["goal"], np.asarray(U).reshape(-1, 1), F, solution.K, own, solution.group), -1.0


def _direction(m: ElasticModel, along: Any) -> tuple[np.ndarray, str]:
    if isinstance(along, str):
        if along not in "xyz"[:m.dim]:
            raise ModelError(f"a direction is one of {', '.join('xyz'[:m.dim])} or a vector, got {along!r}")
        return np.eye(m.dim)["xyz".index(along)], along
    v = np.asarray(along, float)
    if v.shape != (m.dim,) or not np.linalg.norm(v) > 0.0:
        raise ModelError(f"a direction is one of {', '.join('xyz'[:m.dim])} or a vector of {m.dim} numbers")
    return v / np.linalg.norm(v), "(" + ", ".join(f"{x:.3g}" for x in v / np.linalg.norm(v)) + ")"


def mean_displacement(m: ElasticModel, where: Any, along: Any, case: str | None = None) -> Goal:
    """Mean over a face of the displacement along ``along`` (a letter or a vector)."""
    d, told = _direction(m, along)
    f = m.facets(where)
    fg, _ = m.problem.facet_geometry(f)
    area = float(fg.dS.sum()) * (m.thickness if m.dim == 2 and not m.around else 1.0)
    return Goal(f"mean displacement {told} of {where!r}", m.problem.traction(f, d) / area, case=case)


def motion_of_point(m: ElasticModel, point: str, motion: str, case: str | None = None) -> Goal:
    """A motion (``ux uy uz rx ry rz``, in the plane ``ux uy rz``) of a reference point."""
    j = np.zeros(m.n_total)
    j[m._point(point).first + m._motions(motion)[0]] = 1.0
    return Goal(f"{motion} of {point!r}", j, case=case)


def mean_stress(m: ElasticModel, normal: Any, along: Any, region: str | None = None, case: str | None = None) -> Goal:
    """Mean over a region (None: the part) of the stress ``along`` · σ · ``normal``: xx with x and x, xy with x and
    y."""
    n, a = _direction(m, normal), _direction(m, along)
    cells = np.arange(m.mesh.n_cells) if region is None else m.mesh.region(region)
    M = 0.5 * (np.outer(n[0], a[0]) + np.outer(a[0], n[0]))
    pr = m.problem
    pick = [(0, 0), (1, 1), (2, 2), (0, 1)] if m.around else T.voigt_pairs(m.dim)
    s = np.array([(M[i, j] if i < m.dim and j < m.dim else 0.0) * (1.0 if i == j else 2.0) for i, j in pick])
    f, volume, free = np.zeros(m.n_total), 0.0, np.zeros((m.mesh.n_cells, pr.k))
    for part in np.array_split(cells, max(1, len(cells) // 4096)):
        g = pr.at(pr.geom.rule, part)
        w = g.dV * (m.thickness if m.dim == 2 and not m.around else 1.0)
        D = pr.D if pr.D.ndim == 2 else pr.D[part]
        Ds = np.broadcast_to(D @ s, (len(part), pr.k))
        fe = np.einsum("eqki,ek,eq->ei", pr.strain_matrix(g, part), Ds, w)
        f[:m.n] += assemble_vector(m.n, pr.cell_dofs[part], fe)
        volume += float(w.sum())
        free[part] = Ds
    return Goal(f"mean stress {n[1]}{a[1]}" + ("" if region is None else f" of {region!r}"), f / volume, case=case,
                free=free / volume)


def force_of_support(m: ElasticModel, support: str, along: Any, case: str | None = None) -> Goal:
    """The force with which a support holds the part, along ``along``."""
    known: Sequence[str] = m.supports()
    if support not in known or support == "springs":
        raise ModelError(f"no support {support!r} that holds nodes; there are {', '.join(known) or 'none'}")
    d, told = _direction(m, along)
    return Goal(f"force {told} of {support!r}", support=support, along=d, case=case)
