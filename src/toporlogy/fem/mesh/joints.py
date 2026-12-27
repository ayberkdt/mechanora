"""Stresses on a joint of two regions, such as two plies, from the forces that they put on each other.

The stress in a cell is best at its middle. Between two plies it has to be known at their common face, where it is the
worst of all places: extrapolated from one row of cells after the other it was wrong by up to a factor of two
(FD_L02). The forces of the nodes know it better. With σ the calculated stress, the cells of one region hold

    f = Σ ∫ Bᵀ σ dV

at a node of the joint; the cells of the other region hold −f, because nothing else acts there. These are the work of
the traction t = σ n of the joint on the shape functions, ∫ N_a t dA = f_a, so that t follows from a system with the
mass matrix of the joint. It is in equilibrium with the loads however coarse the rows are.

**Where other forces act**, in a direction in which a node is held, loaded or tied to something else, the two sides
also carry these, and the joint takes the mean of the smooth stresses of both sides. The nodes at which the joint
reaches the surface of the part are its ``rim``: there the stress has no finite value in general, and only a mean over a
distance means something.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution, interface_facets
from toporlogy.fem.mesh.recovery import RecoveredStress, recover_stress
from toporlogy.fem.mesh.reference import get

__all__ = ["JointStress", "joint_stress"]

_OTHER = 0.02                                     # of the largest force of the joint: something else acts at this node


@dataclass(frozen=True)
class JointStress:
    """At the ``nodes`` (n,) of a joint: ``normal`` (n, 3) from the first region to the second, ``traction`` (n, 3) that
    the second puts on the first, ``rim`` (n,) nodes at the surface, ``smooth`` (n,) nodes that took smooth stresses,
    ``area`` (n,) of the joint that belongs to each, ``around`` (n, 3) the mean traction of the facets that meet there:
    where it is far from ``traction`` the stress changes within a cell."""

    nodes: np.ndarray
    points: np.ndarray
    normal: np.ndarray
    traction: np.ndarray
    rim: np.ndarray
    smooth: np.ndarray
    area: np.ndarray
    around: np.ndarray

    @property
    def across(self) -> np.ndarray:
        """(n,) the normal stress; positive: the joint is pulled open."""
        return np.asarray(np.einsum("ij,ij->i", self.traction, self.normal))

    @property
    def shear(self) -> np.ndarray:
        """(n,) the size of the stress along the joint."""
        return np.asarray(np.linalg.norm(self.traction - self.across[:, None] * self.normal, axis=1))

    def mean(self, distance: float) -> JointStress:
        """The same with the mean traction over the joint within ``distance`` of every node."""
        d = np.linalg.norm(self.points[:, None] - self.points[None], axis=2)
        w = np.where(d <= distance * (1.0 + 1e-9), self.area, 0.0)
        w /= w.sum(axis=1, keepdims=True)
        return replace(self, traction=w @ self.traction, around=w @ self.around)


def _forces(solution: ModelSolution, case: str | None, cells: np.ndarray) -> np.ndarray:
    """(n_nodes, 3) nodal forces that hold the stresses of some cells."""
    m = solution.model
    g = m.problem.at(m.problem.rule, cells)
    f = np.einsum("cpkj,cpk,cp->cj", m.problem.strain_matrix(g, cells), solution.stress(case, geometry=g, cells=cells),
                  g.dV, optimize=True)
    out = np.zeros((m.mesh.n_nodes, 3))
    np.add.at(out, m.mesh.cells[cells], f.reshape(len(cells), -1, 3))
    return out


def joint_stress(solution: ModelSolution, first: str, second: str, case: str | None = None,
                 smooth: RecoveredStress | None = None, mirrors: np.ndarray | None = None) -> JointStress:
    """The stresses between the regions ``first`` and ``second`` of a solid (module notes). ``mirrors`` (nf, 2): facets
    in planes of symmetry, at which a joint does not end."""
    m: ElasticModel = solution.model
    if m.dim != 3 or type(solution) is not ModelSolution:
        raise ModelError("a joint is one of two regions of an elastic solid")
    for name in (first, second):
        if name not in m.mesh.regions:
            raise ModelError(f"no region {name!r}; the mesh has {', '.join(m.mesh.regions) or 'none'}")
    facets = interface_facets(m.mesh, first, second)
    face, on = get(m.mesh.ref.facet_element), m.mesh.facet_nodes(facets)
    g = kn.facet_geometry(face, m.mesh.points[on], m.mesh.cell_centroids()[facets[:, 0]], 2 * face.degree + 2)
    nodes = np.unique(on)
    at, n, many = np.searchsorted(nodes, on), len(nodes), int(on.shape[1])
    beside = np.isin(m.mesh.cells, nodes).any(axis=1)
    sides = [_forces(solution, case, np.flatnonzero(beside & (m.mesh.cell_tags == m.mesh.regions[k])))[nodes]
             for k in (first, second)]
    load, rest = 0.5 * (sides[0] - sides[1]), np.abs(sides[0] + sides[1])
    other: Any = rest > _OTHER * max(float(np.abs(load).max()), 1e-300)
    for row in m.rows:                                    # held or tied: forces of both sides may well cancel there
        other |= (np.diff(row.C.tocsc().indptr)[:m.n].reshape(-1, 3) > 0)[nodes]
    M = np.einsum("fqa,fqb,fq->fab", *(np.broadcast_to(g.N, (len(facets), *g.N.shape[-2:])),) * 2, g.dS)
    A = sp.csr_matrix((M.ravel(), (np.repeat(at, many, axis=1).ravel(), np.tile(at, many).ravel())),
                      shape=(n, n))
    normal = np.zeros((n, 3))
    for a in range(many):
        np.add.at(normal, at[:, a], np.einsum("fqi,fq->fi", g.normal, g.dS))
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    t = np.zeros((n, 3))
    if other.any():
        r = recover_stress(solution, case) if smooth is None else smooth
        for k in (first, second):
            use = beside & (m.mesh.cell_tags == m.mesh.regions[k])
            c, a = np.nonzero(np.isin(m.mesh.cells, nodes) & use[:, None])
            i = np.searchsorted(nodes, m.mesh.cells[c, a])
            v = r.cells[c, a]
            S = np.stack([v[:, [0, 5, 4]], v[:, [5, 1, 3]], v[:, [4, 3, 2]]], axis=1)
            own, count = np.zeros((n, 3)), np.bincount(i, minlength=n)[:, None]
            np.add.at(own, i, np.einsum("nij,nj->ni", S, normal[i]))
            t += 0.5 * own / np.maximum(count, 1)
    for j in range(3):
        free = ~other[:, j]
        t[free, j] = 0.0
        if free.any():
            t[free, j] = np.atleast_1d(sp.linalg.spsolve(A[free][:, free].tocsc(), (load[:, j] - A @ t[:, j])[free]))
    f = m.mesh.boundary_facets()
    if mirrors is not None and len(mirrors):
        q = len(m.mesh.ref.facets)
        f = f[~np.isin(f[:, 0] * q + f[:, 1], mirrors[:, 0] * q + mirrors[:, 1])]
    whole, size = np.einsum("fab,fbi->fi", M, t[at]), np.repeat(g.dS.sum(axis=1), many)
    around = np.stack([np.bincount(at.ravel(), np.repeat(whole[:, i], many), n) for i in range(3)], axis=1)
    return JointStress(nodes, m.mesh.points[nodes], normal, t, np.isin(nodes, m.mesh.facet_nodes(f)),
                       other.any(axis=1), np.bincount(at.ravel(), M.sum(axis=2).ravel(), n),
                       around / np.bincount(at.ravel(), size, n)[:, None])
