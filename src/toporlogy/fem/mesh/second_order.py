"""How well small displacements describe a part: the next terms of large ones, from the linear solution and its factors.

A linear solution u₁ is the first term of what the part does while the loads grow by a factor λ,

    u(λ) = λ u₁ + λ² u₂ + λ³ u₃ + …

With the strain ε(u) + ½ Hᵀ H, H = ∇u, Hooke's law for it and loads that keep size and direction, the terms follow one
after the other from the same stiffness K:

    S₁ = D ε(u₁) (less the thermal part),           K u₁ = f
    S₂ = D [ε(u₂) + ½ H₁ᵀ H₁],                      K u₂ = −∫ B ᵀ D ½ H₁ᵀ H₁ + ∇Nᵀ H₁ S₁
    u₁ · K u₃ = −∫ ∇u₁ : [D sym(H₁ᵀ H₂) + H₁ S₂ + H₂ S₁]

:func:`second_order` gives three shares of the linear answer at λ = 1:

* ``softer``, (f·u₂ + f·u₃) / f·u₁: by how much more the loads move their points than the linear solution says. A strut
  that is bent as well gives P/P_cr here, a strip between two walls less than nothing, for it gets stiffer;
* ``stress``, by how much the largest von Mises stress of S₁ + S₂ differs from that of S₁, and ``field``, the size of
  the whole field S₂ against S₁, both in the norm of the energy;
* ``pressure``, what pressures that turn with their faces add to ``softer``.

They cost two solutions with factors that are there already, and are good while they are small: they are the first terms
of a series, not the solution with large displacements. A part for which they are not small needs that one
(``history`` with ``large`` in an analysis file).

A face that moves with a reference point as a rigid one has the second term of its turn, ½ θ × (θ × r), in u₂. The
third term is not calculated for a model with such points (``terms[1]`` is None there).
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.fem.mesh.recovery import von_mises_of
from toporlogy.fem.mesh.stability import added_stiffness, arms_stiffness

__all__ = ["SecondOrder", "second_order"]

_RING = ((0, 0), (1, 1), (2, 2), (0, 1))
_STILL = 1e-13                             # displacements over the size of the part that are rounding: no shares then


@dataclass(frozen=True)
class SecondOrder:
    """Shares of the linear answer (module notes). ``terms``: the parts of ``softer`` that grow with the load and with
    its square; ``pressure`` is None without a pressure."""

    case: str
    softer: float
    terms: tuple[float, float | None]
    stress: float
    field: float
    pressure: float | None = None

    @property
    def size(self) -> float:
        """The larger of the change of the displacements and of the largest stress, without signs."""
        return max(sum(abs(t) for t in self.terms if t is not None), abs(self.stress))


class _Points:
    """Gradients, strains and nodal forces at the integration points of a problem; a body of revolution has the strain
    around its axis as the third diagonal entry."""

    def __init__(self, m: ElasticModel) -> None:
        self.m, self.p = m, m.problem
        assert isinstance(self.p, ElasticProblem)
        self.g = self.p.geom
        self.w = self.g.dV * (m.thickness if m.dim == 2 else 1.0)
        self.pairs = _RING if self.p.around else kn.voigt_pairs(m.dim)
        self.n = 3 if self.p.around else m.dim
        self.B = self.p.strain_matrix(self.g)
        D = self.p.D
        self.D = D if D.ndim == 3 else np.broadcast_to(D, (m.mesh.n_cells, *D.shape))
        self.nodes = m.mesh.cells
        if self.p.around:
            r = self.g.x[..., 0]
            self.over = self.g.N[None] / np.maximum(r, 1e-9 * np.abs(m.mesh.points[:, 0]).max())[..., None]

    def gradient(self, u: np.ndarray) -> np.ndarray:
        """H (cells, points, n, n) of the displacements ``u`` (all unknowns of the model)."""
        ue = u[:self.m.n].reshape(-1, self.m.dim)[self.nodes]
        G = np.einsum("eai,eqaj->eqij", ue, self.g.dNdx)
        if not self.p.around:
            return G
        H = np.zeros((*G.shape[:2], 3, 3))
        H[..., :2, :2] = G
        H[..., 2, 2] = np.einsum("eqa,ea->eq", self.over, ue[..., 0])
        return H

    def strain(self, u: np.ndarray) -> np.ndarray:
        return np.einsum("eqkj,ej->eqk", self.B, u[:self.m.n].reshape(-1, self.m.dim)[self.nodes].reshape(
            len(self.nodes), -1))

    def _turned(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Which cells are thin, and the matrices that make sym(∇uᵀ ∇v) of the displacements v in them."""
        pick, row = self.p._thin(slice(None))
        if not len(pick):
            return pick, np.zeros(0)
        ue = u[:self.m.n].reshape(-1, self.m.dim)[self.nodes[pick]]
        return pick, self.p.thin_cells.matrix(self.g.rule.points, row, ue)

    def quadratic(self, u: np.ndarray, v: np.ndarray) -> np.ndarray:
        """sym(∇uᵀ ∇v) as a Voigt strain, its change of volume and the strains of thin cells treated like those of the
        cells."""
        A = np.einsum("eqki,eqkj->eqij", self.gradient(u), self.gradient(v))
        e = np.stack([A[..., i, i] if i == j else A[..., i, j] + A[..., j, i] for i, j in self.pairs], axis=-1)
        flat, B = self._turned(u)
        if len(flat):
            e[flat] = np.einsum("eqkj,ej->eqk", B, v[:self.m.n].reshape(-1, self.m.dim)[self.nodes[flat]].reshape(
                len(flat), -1))
        pick, degree, own = self.p._soft(slice(None))
        if own is not None:
            e[pick] = kn.soft_strains(e[pick][..., None], own, degree, self.p._shared)[..., 0]
        return e

    def stress(self, e: np.ndarray) -> np.ndarray:
        return np.asarray(np.einsum("ekl,eql->eqk", self.D, e))

    def tensor(self, s: np.ndarray) -> np.ndarray:
        S = np.zeros((*s.shape[:2], self.n, self.n))
        for v, (i, j) in enumerate(self.pairs):
            S[..., i, j] = S[..., j, i] = s[..., v]
        return S

    def forces(self, s: np.ndarray, turned: Sequence[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
        """∫ Bᵀ s + ∇Nᵀ (∇u s′) over the cells for every pair (u, s′) of ``turned``, as a vector of all unknowns of the
        model."""
        f = np.einsum("eqkj,eqk,eq->ej", self.B, s, self.w, optimize=True).reshape(len(self.nodes), -1, self.m.dim)
        d, P = self.m.dim, sum(self.gradient(u) @ self.tensor(t) for u, t in turned)
        for u, t in turned:
            flat, B = self._turned(u)
            if len(flat):
                P[flat] = 0.0
                f[flat] += np.einsum("eqkj,eqk,eq->ej", B, t[flat], self.w[flat], optimize=True).reshape(
                    len(flat), -1, d)
        f += np.einsum("eqij,eqaj,eq->eai", P[..., :d, :d], self.g.dNdx, self.w, optimize=True)
        if self.p.around:
            f[..., 0] += np.einsum("eq,eqa,eq->ea", P[..., 2, 2], self.over, self.w)
        out = np.zeros(self.m.n_total)
        out[:self.m.n] = assemble_vector(self.m.n, self.p.cell_dofs, f.reshape(len(self.nodes), -1))
        return out

    def across(self, s: np.ndarray) -> np.ndarray:
        """The stresses ``s`` with that across the plane in plane strain."""
        if self.m.dim == 3 or self.m.plane != "strain":
            return s
        nu = np.array([v.nu for v in self.m.materials])[self.m.material_of][:, None]
        return np.stack([s[..., 0], s[..., 1], nu * (s[..., 0] + s[..., 1]), s[..., 2]], axis=-1)

    def energy(self, s: np.ndarray) -> float:
        """∫ s : D⁻¹ s"""
        e = np.linalg.solve(self.D, np.swapaxes(s, 1, 2))
        return float(np.einsum("eqk,ekq,eq->", s, e, self.w))


def _turned_faces(m: ElasticModel, u: np.ndarray) -> np.ndarray | None:
    """½ θ × (θ × r) at the nodes of the rigid faces of all reference points; None without a point that turns."""
    points = [name for name in m.points if not m._is_bolt(name)]
    if not points:
        return None
    out, rigid = np.zeros(m.n_total), {r.label for r in m.rows}
    for q in m.acts:
        if q.kind != "remote" or q.facets is None or f"rigid face {q.value!r}" not in rigid:
            continue
        p, nodes = m.points[q.value], np.unique(m.mesh.facet_nodes(q.facets))
        theta = u[p.first + m.dim:p.first + m.dim + m.n_rot]
        r = m.mesh.points[nodes] - p.at
        turned = -0.5 * float(theta[0]) ** 2 * r if m.dim == 2 else 0.5 * np.cross(theta, np.cross(theta, r))
        out[(nodes[:, None] * m.dim + np.arange(m.dim)).ravel()] = turned.ravel()
    return out


def second_order(solution: ModelSolution, case: str | None = None) -> SecondOrder:
    """The next terms of a load case or a combination (module notes). For a linear solution by the direct method."""
    if solution.large or type(solution) is not ModelSolution:
        raise ModelError("second_order looks at a linear solution; this one knows large displacements already")
    if solution.info.get("method") != "direct":
        raise ModelError("second_order needs the factors of a direct solution (method: direct)")
    m, red = solution.model, solution.reduction
    c = solution._c(case)
    name = solution.names[c]
    u1 = np.asarray(solution.U[:, c])
    work = float(u1 @ (solution.K @ u1))
    if not work > 0.0 or float(np.abs(u1).max()) < _STILL * float(np.ptp(m.mesh.points, axis=0).max()):
        return SecondOrder(name, 0.0, (0.0, 0.0), 0.0, 0.0)
    K = red.reduce_matrix(solution.K)
    fact = m.factors(K, red)[0]
    at = _Points(m)
    s1 = solution.stress(name)
    e2 = 0.5 * at.quadratic(u1, u1)
    r2 = at.forces(at.stress(e2), [(u1, s1)])
    faces = _turned_faces(m, u1)
    offset = np.zeros(m.n_total) if faces is None else faces
    if faces is not None:
        r2 += arms_stiffness(solution, c) @ u1
    moved = np.asarray(solution.K @ offset)
    z = np.asarray(fact.solve(-(red.T.T @ (r2 + moved)))).reshape(-1)
    u2 = np.asarray(red.T @ z) + offset
    s2 = at.stress(at.strain(u2) + e2)
    a = -float(u1 @ (r2 + moved)) / work                                 # f · u₂; the loads do no work on the offset
    b = None
    if faces is None:
        r3 = at.forces(at.stress(at.quadratic(u1, u2)), [(u1, s2), (u2, s1)])
        b = -float(u1 @ r3) / work
    push = None
    if any(q.kind == "pressure" and solution.made_of[name].get(str(q.case)) for q in m.acts):
        turned: Any = added_stiffness(solution, name) - added_stiffness(solution, name, turning=False)
        push = -float(u1 @ (turned @ u1)) / work
    first = at.energy(s1)
    if not first > 0.0:
        return SecondOrder(name, a + (b or 0.0), (a, b), 0.0, 0.0, push)
    full = solution.full_stress(name)
    top, more = (float(von_mises_of(s).max()) for s in (full, full + at.across(s2)))
    return SecondOrder(name, a + (b or 0.0), (a, b), more / top - 1.0, math.sqrt(at.energy(s2) / first), push)
