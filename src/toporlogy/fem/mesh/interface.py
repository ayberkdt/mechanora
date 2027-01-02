"""Zero-thickness cohesive interface elements on the general mesh, small displacement (ASM Z2; preregistration
``docs/foundations/prereg/ASM_Z2_interface.md``; the interface law is :class:`toporlogy.core.cohesive.CohesiveLaw`).

Geometry. An interface is a list of paired faces: a "minus" face of a cell on one side and the coincident "plus" face
(same node positions, distinct nodes) on the other side, both with the facet node ordering of the minus face. The
unit normal n points from the minus side into the plus side (away from the minus cell's centroid); local frame rows
(n, t₁, t₂): 2-D t₁ = n rotated by +90°, t₂ = 0; 3-D t₁ = first facet tangent (normalised), t₂ = n × t₁. With a common
shear and tear strength the law is isotropic in the tangential plane, so the choice of t₁ does not change any result
(a 3-D interface with tear strength ≠ shear strength is refused: it would need a material in-plane direction).

Kinematics (small displacement, fixed reference frame; finite rotation and surface-measure terms are not derived and
not enabled): jump ⟦u⟧ = Σ_a N_a (u⁺_a − u⁻_a), local separation δ = R ⟦u⟧ = B_δ u_e with element DOFs ordered
[minus nodes, plus nodes]. Internal force f = Σ_q B_δᵀ t(δ) dA, tangent K = Σ_q B_δᵀ (∂t/∂δ) B_δ dA (2-D: the
(n, s) block), dA = w |J_s| (× thickness in 2-D). Interface energy Σ ψ dA, dissipation Σ D dA (J; J/m in 2-D per
thickness is included through dA).

:func:`split_mesh` duplicates the nodes of a mesh on the plane x_axis = value for the cells on the + side and returns
the paired faces. :class:`CohesiveProblem` solves a linear elastic bulk (:class:`toporlogy.fem.mesh.problem.
ElasticProblem` stiffness) with the cohesive interface by Newton per load step under prescribed displacements; the
interface state (per quadrature point) is committed on convergence, a failed step raises
:class:`toporlogy.fem.mesh.history.StepRejected` and leaves u and the state unchanged. Not implemented: contact with
active sets (only the law's frictionless compression penalty), friction, finite sliding, arc length.

A body that is pulled apart by a prescribed motion can snap back: a point of the interface separates, and up to the
next state of equilibrium the motion would have to go back a little. Under a motion that only grows the body falls to
that state, and Newton does not find it, since one point changes between loading and unloading in every iteration.
``step(..., settle=n)`` goes there by at most n iterations along which the energy of the step falls. The direction is
Newton's if the energy falls along it, and else that of a stiffness between the tangent and the secant one
(:meth:`CohesiveLaw.secant`), which is positive definite; its length is halved or doubled by the energy itself. Where
the law has no energy (another damage curve for each direction) this is a heuristic. What is accepted is the residual.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.history import StepRejected
from toporlogy.fem.mesh.linear import Factorization, smallest_ordered
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.solvers.ordering import MeshOrder

__all__ = ["CohesiveProblem", "CohesiveStep", "InterfaceElements", "SplitMesh", "split_mesh"]


@dataclass
class SplitMesh:
    """A mesh with duplicated interface nodes: ``minus_faces`` and ``plus_faces`` (nf, nfn) node indices (paired,
    same order), ``minus_centroids`` / ``plus_centroids`` (nf, dim) of the owning cells."""

    mesh: Mesh
    minus_faces: np.ndarray
    plus_faces: np.ndarray
    minus_centroids: np.ndarray
    plus_centroids: np.ndarray


def split_mesh(mesh: Mesh, axis: int, value: float, tol: float = 1e-9) -> SplitMesh:
    """Duplicate the nodes on the plane x_axis = ``value`` for the cells whose centroid lies above it (module
    notes). Raises ValueError if no cell facet lies on the plane."""
    P = mesh.points
    L = float(np.ptp(P, axis=0).max())
    on = np.abs(P[:, axis] - value) <= tol * L
    cent = mesh.cell_points().mean(axis=1)
    plus_cell = cent[:, axis] > value
    used = np.unique(mesh.cells[plus_cell])
    dup = np.flatnonzero(on & np.isin(np.arange(mesh.n_nodes), used))
    new_id = np.full(mesh.n_nodes, -1, np.int64)
    new_id[dup] = mesh.n_nodes + np.arange(len(dup))
    pts = np.vstack([P, P[dup]])
    cells = mesh.cells.copy()
    pc = cells[plus_cell]
    pc = np.where(new_id[pc] >= 0, new_id[pc], pc)
    cells[plus_cell] = pc
    ref = mesh.ref
    mf, pf, mc = [], [], []
    for e in np.flatnonzero(~plus_cell):
        for fl in ref.facets:
            nodes = mesh.cells[e, list(fl)]
            if np.all(on[nodes]):
                mf.append(nodes)
                pf.append(new_id[nodes])
                mc.append(cent[e])
    if not mf:
        raise ValueError("split_mesh: no cell facet lies on the plane")
    mf_a, pf_a = np.array(mf, np.int64), np.array(pf, np.int64)
    if np.any(pf_a < 0):
        raise ValueError("split_mesh: a facet on the plane has no cell on the + side")
    new = Mesh(pts, cells, mesh.element)
    pcent = new.cell_points().mean(axis=1)
    owner: dict[tuple[int, ...], int] = {}
    for e in np.flatnonzero(plus_cell):
        for fl in ref.facets:
            owner[tuple(sorted(cells[e, list(fl)].tolist()))] = int(e)
    pcs = np.array([pcent[owner[tuple(sorted(f.tolist()))]] for f in pf_a])
    return SplitMesh(new, mf_a, pf_a, np.array(mc), pcs)


class InterfaceElements:
    """Paired faces on ``mesh`` (module notes). Checks: equal shapes, coincident paired nodes (relative ``tol``),
    disjoint minus/plus nodes, non-degenerate faces and, when ``plus_centroids`` is given, that every plus cell lies
    on the + side of the normal."""

    def __init__(self, mesh: Mesh, minus_faces: Any, plus_faces: Any, minus_centroids: Any,
                 plus_centroids: Any = None, thickness: float = 1.0, degree: int | None = None,
                 tol: float = 1e-9) -> None:
        mf = np.asarray(minus_faces, np.int64)
        pf = np.asarray(plus_faces, np.int64)
        if mf.ndim != 2 or mf.shape != pf.shape or len(mf) == 0:
            raise ValueError("InterfaceElements: minus and plus faces must be equal non-empty (nf, nfn) arrays")
        if np.intersect1d(mf, pf).size:
            raise ValueError("InterfaceElements: a node appears on both sides (duplicated DOFs required)")
        P = mesh.points
        L = float(np.ptp(P, axis=0).max())
        if np.abs(P[mf] - P[pf]).max() > tol * L:
            raise ValueError("InterfaceElements: paired nodes do not coincide (face pairing error)")
        fref = kn.facet_reference(mesh.ref)
        if fref.n_nodes != mf.shape[1]:
            raise ValueError(f"InterfaceElements: faces of {mesh.element} have {fref.n_nodes} nodes")
        self.dim = int(mesh.dim)
        if mesh.dim == 3 and thickness != 1.0:
            raise ValueError("thickness applies to 2-D meshes only")
        deg = 2 * fref.degree if degree is None else int(degree)
        fg = kn.facet_geometry(fref, P[mf], np.asarray(minus_centroids, float), deg)
        n = fg.normal                                                   # (nf, nq, dim)
        if plus_centroids is not None:
            mid = P[mf][:, :fref.n_vertices].mean(axis=1)                # one side per facet, also when it is curved
            side = np.einsum("fqi,fq,fi->f", n, fg.dS, np.asarray(plus_centroids, float) - mid)
            if np.any(side <= 0.0):
                raise ValueError("InterfaceElements: a plus cell lies on the minus side (swapped faces/normals)")
        nf, nq = fg.dS.shape
        R = np.zeros((nf, nq, 3, self.dim))
        R[:, :, 0, :] = n
        if self.dim == 2:
            R[:, :, 1, 0], R[:, :, 1, 1] = -n[..., 1], n[..., 0]
        else:
            dN = fref.grad(rule(fref.cell, deg).points)                  # (nq, nfn, 2)
            t1 = np.einsum("fni,qn->fqi", P[mf], dN[..., 0])
            t1 = t1 - np.einsum("fqi,fqi->fq", t1, n)[..., None] * n
            t1 /= np.linalg.norm(t1, axis=-1, keepdims=True)
            R[:, :, 1, :] = t1
            R[:, :, 2, :] = np.cross(n, t1)
        nfn = mf.shape[1]
        Bj = np.zeros((nf, nq, self.dim, 2 * nfn * self.dim))           # jump ⟦u⟧ per component
        for a in range(nfn):
            for c in range(self.dim):
                Bj[:, :, c, a * self.dim + c] = -fg.N[:, a]
                Bj[:, :, c, (nfn + a) * self.dim + c] = fg.N[:, a]
        self.B = np.einsum("fqri,fqij->fqrj", R, Bj)                     # (nf, nq, 3, 2 nfn dim)
        self.dA = fg.dS * (float(thickness) if self.dim == 2 else 1.0)
        self.normal, self.x = n, fg.x
        self.nf, self.nq = nf, nq
        self.minus_faces, self.plus_faces = mf, pf
        self.dofs = np.concatenate([(mf[:, :, None] * self.dim + np.arange(self.dim)).reshape(nf, -1),
                                    (pf[:, :, None] * self.dim + np.arange(self.dim)).reshape(nf, -1)], axis=1)
        self.ndof = mesh.n_nodes * self.dim
        self.pattern = Pattern(self.dofs, (self.ndof, self.ndof))

    @property
    def area(self) -> float:
        """Total interface measure Σ dA."""
        return float(self.dA.sum())

    def separations(self, u: np.ndarray) -> np.ndarray:
        """Local separations δ = [δ_n, δ_s, δ_t] (nf·nq, 3)."""
        return np.einsum("fqrj,fj->fqr", self.B, np.asarray(u, float)[self.dofs]).reshape(-1, 3)

    def assemble(self, law: CohesiveLaw, u: np.ndarray, committed: dict[str, np.ndarray],
                 tangent: bool = True, secant: bool = False) -> tuple[np.ndarray, sp.csr_matrix | None, Any]:
        """(f_int, K or None, the law's update) at u from the committed interface state; ``secant``: K holds the damage
        of this u instead of following its change."""
        delta = self.separations(u)
        upd = law.update(delta, committed)
        t = upd.traction.reshape(self.nf, self.nq, 3)
        if self.dim == 2:
            t = t.copy()
            t[..., 2] = 0.0
        fe = kn.bts(self.B, t, self.dA)
        f = assemble_vector(self.ndof, self.dofs, fe)
        K = None
        if tangent:
            assert upd.tangent is not None
            C = law.secant(delta, upd.trial_state["damage"]) if secant else upd.tangent
            C = C.reshape(self.nf, self.nq, 3, 3).copy()
            if self.dim == 2:
                C[..., 2, :] = 0.0
                C[..., :, 2] = 0.0
            Ke = kn.btcb(self.B, C, self.dA)
            K = self.pattern.assemble(Ke)
        return f, K, upd


@dataclass
class CohesiveStep:
    """Converged step: u, reactions (internal force on prescribed DOFs, zero elsewhere), interface tractions and
    separations (nf·nq, 3), damage (nf·nq,), bulk energy ½uᵀKu, interface energy Σψ dA, step dissipation Σ D dA,
    Newton iterations."""

    u: np.ndarray
    reactions: np.ndarray
    traction: np.ndarray
    separation: np.ndarray
    damage: np.ndarray
    bulk_energy: float
    interface_energy: float
    dissipation: float
    iterations: int


class CohesiveProblem:
    """Linear elastic bulk (Voigt D, engineering shear; plane strain or plane stress as the caller builds D in 2-D)
    plus a cohesive interface (module notes)."""

    def __init__(self, mesh: Mesh, D: np.ndarray, interface: InterfaceElements, law: CohesiveLaw,
                 thickness: float = 1.0, solver: str = "auto") -> None:
        if interface.ndof != mesh.n_nodes * mesh.dim:
            raise ValueError("CohesiveProblem: the interface belongs to a different mesh")
        if mesh.dim == 3 and abs(law.T - law.S) > 0.0:
            raise ValueError("CohesiveProblem: a 3-D interface needs tear strength = shear strength (no material "
                             "in-plane direction is defined)")
        self.mesh, self.interface, self.law = mesh, interface, law
        self.Kb = ElasticProblem(mesh, D, thickness=thickness).K
        self.ndof = mesh.n_nodes * mesh.dim
        self.min_ordered = smallest_ordered(solver)
        self.order = MeshOrder(mesh.points, mesh.dim)
        self.u = np.zeros(self.ndof)
        self.state = law.initial_state(interface.nf * interface.nq)

    def residual(self, u: np.ndarray, state: dict[str, np.ndarray] | None = None,
                 f_ext: np.ndarray | None = None) -> np.ndarray:
        """Bulk plus interface internal force minus f_ext at u (from the committed state by default)."""
        fi, _, _ = self.interface.assemble(self.law, u, self.state if state is None else state, tangent=False)
        r = self.Kb @ u + fi
        return r if f_ext is None else r - f_ext

    def tangent(self, u: np.ndarray, state: dict[str, np.ndarray] | None = None) -> sp.csr_matrix:
        _, Ki, _ = self.interface.assemble(self.law, u, self.state if state is None else state, tangent=True)
        assert Ki is not None
        return (self.Kb + Ki).tocsr()

    def factorize(self, A: sp.csr_matrix, unknowns: np.ndarray, structure: str) -> Factorization:
        """Factorisation of a system whose rows are the DOFs ``unknowns`` (numbers >= ndof: multipliers)."""
        return Factorization(A, structure, order=self.order, unknowns=unknowns, min_size=self.min_ordered)

    def step(self, prescribed: tuple[np.ndarray, np.ndarray], f_ext: np.ndarray | None = None, tol: float = 1e-10,
             max_iter: int = 50, settle: int = 0) -> CohesiveStep:
        """Newton for one load step (module notes); a law with an unsymmetric tangent gets a general factorisation.
        ``settle``: where Newton does not converge, up to that many iterations along a falling energy go on from the
        last state to the one that the body falls to."""
        dofs, vals = np.asarray(prescribed[0], np.int64), np.asarray(prescribed[1], float)
        u = self.u.copy()
        u[dofs] = vals
        fixed = np.zeros(self.ndof, bool)
        fixed[dofs] = True
        if settle <= 0:
            return self._iterate(u, fixed, f_ext, tol, max_iter)
        try:
            return self._iterate(u, fixed, f_ext, tol, max_iter)
        except StepRejected:
            return self._fall(u, fixed, f_ext, tol, settle)

    def _fall(self, u: np.ndarray, fixed: np.ndarray, f_ext: np.ndarray | None, tol: float, most: int) -> CohesiveStep:
        """The state that the body falls to from u, by iterations along a falling energy (module notes)."""
        dA, free = self.interface.dA.reshape(-1), np.flatnonzero(~fixed)
        size, part = 0.0 if f_ext is None else float(np.abs(f_ext).max()), 0.0
        for it in range(most):
            r, Kt, upd, size, left = self._residual(u, fixed, f_ext, size)
            if left <= tol * size:
                return self._commit(u, fixed, r if f_ext is None else r + f_ext, upd, it)
            Ks: Any = self.interface.assemble(self.law, u, self.state, secant=True)[1]
            while True:
                K = (self.Kb + (1.0 - part) * Kt + part * Ks).tocsr()[free][:, free]
                du = np.zeros(self.ndof)
                try:
                    du[free] = self.factorize((0.5 * (K + K.T)).tocsr(), free, "symmetric_indefinite").solve(-r[free])
                    down = float(r @ du)
                except RuntimeError:
                    down = np.inf
                if part >= 1.0 or np.isfinite(down) and down < 0.0:
                    break
                part = min(1.0, max(0.25, 2.0 * part))
            Kd = self.Kb @ du
            slope, curve = float(u @ Kd) - (0.0 if f_ext is None else float(f_ext @ du)), 0.5 * float(du @ Kd)

            def energy(a: float, u: np.ndarray = u, du: np.ndarray = du, s: float = slope, c: float = curve) -> float:
                new: Any = self.law.update(self.interface.separations(u + a * du), self.state)
                return a * s + a * a * c + float((new.energy + new.dissipation) @ dA)
            start = float((upd.energy + upd.dissipation) @ dA)
            noise = 1e-13 * (abs(start) + 0.5 * abs(float(u @ (self.Kb @ u))))
            a, now = 1.0, energy(1.0)
            while not now < start + noise and a > 1e-6:
                a *= 0.5
                now = energy(a)
            while 1.0 <= a < 2.0 ** 20 and (more := energy(2.0 * a)) < now - noise:
                a, now = 2.0 * a, more
            part = 0.0 if part < 0.1 else 0.25 * part
            u = u + a * du
        raise StepRejected(f"CohesiveProblem.step: no equilibrium after {most} steps along the falling energy")

    def _residual(self, u: np.ndarray, fixed: np.ndarray, f_ext: np.ndarray | None, size: float
                  ) -> tuple[np.ndarray, sp.csr_matrix, Any, float, float]:
        """(residual, tangent of the interface, update of the law, size of the forces, largest free residual)."""
        fi, Ki, upd = self.interface.assemble(self.law, u, self.state)
        assert Ki is not None
        fb = self.Kb @ u
        r = fb + fi if f_ext is None else fb + fi - f_ext
        size = max(size, float(np.abs(fb).max()), float(np.abs(fi).max()))
        return r, Ki, upd, size, float(np.abs(r[~fixed]).max(initial=0.0))

    def _commit(self, u: np.ndarray, fixed: np.ndarray, fint: np.ndarray, upd: Any, it: int) -> CohesiveStep:
        self.u = u
        self.state = {k: np.array(v, float) for k, v in upd.trial_state.items()}
        dA = self.interface.dA.reshape(-1)
        return CohesiveStep(u.copy(), fint * fixed, upd.traction.copy(), self.interface.separations(u),
                            np.array(self.state["damage"]), 0.5 * float(u @ (self.Kb @ u)),
                            float(np.sum(upd.energy * dA)), float(np.sum(upd.dissipation * dA)), it)

    def _iterate(self, u: np.ndarray, fixed: np.ndarray, f_ext: np.ndarray | None, tol: float, max_iter: int
                 ) -> CohesiveStep:
        free, structure = np.flatnonzero(~fixed), "symmetric_indefinite" if self.law.symmetric_tangent else "general"
        size = 0.0 if f_ext is None else float(np.abs(f_ext).max())
        for it in range(max_iter + 1):
            r, Ki, upd, size, left = self._residual(u, fixed, f_ext, size)
            if left <= tol * size or left == 0.0:
                return self._commit(u, fixed, r if f_ext is None else r + f_ext, upd, it)
            if it == max_iter:
                break
            K = (self.Kb + Ki).tocsr()
            try:
                du = self.factorize(K[free][:, free], free, structure).solve(-r[free])
            except RuntimeError as e:                                   # exactly singular tangent (ASM Z3 run 1)
                raise StepRejected(f"CohesiveProblem.step: singular tangent at iteration {it} ({e})") from e
            if not np.all(np.isfinite(du)):
                raise StepRejected(f"CohesiveProblem.step: non-finite Newton update at iteration {it}")
            u = u.copy()
            u[free] += du
        raise StepRejected(f"CohesiveProblem.step: no convergence in {max_iter} Newton iterations")
