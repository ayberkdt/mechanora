"""The constants of a cross-section of any outline, for beams: from solutions on a mesh of the section.

    s = section_of(Outline(polygon(...)))          # meshes it, finer until the torsion constant is known to ``rtol``
    s.section                                      # for toporlogy.fem.frame.Frame
    s.torsion, s.polar                             # (from below, from above); the polar moment is something else
    s.stress([0, 0, 0, T, 0, 0])                   # σ_x, τ_xy, τ_xz at the nodes of the mesh

Coordinates (y, z) are those of the mesh; y is the direction ``up`` of a member. With r = (y, z) from the centroid:

**Torsion.** Saint-Venant: the section warps by θ′ ω(y, z), ∇²ω = 0, ∂ω/∂n = z n_y − y n_z. The torsion constant
J = I_p − ∫|∇ω|² comes out too large on a mesh. The stress function φ, −∇²φ = 2, zero on the outer edge and constant
along each hole, gives J = 2∫φ + 2 Σ φ_k A_k, too small on the same mesh. The truth lies between, but for the outline,
whose arcs the edges of the cells follow to third order. I_p is J for a circle and a circular tube and for nothing else.

**Shear.** Forces V bend the beam more and more along x, and the shear stress that this needs is τ = ∇ψ with
−∇²ψ = V · I⁻¹ r and ∂ψ/∂n = 0. The compliance γ = C V/G holds its energy, C_ij = ∫ ∇ψ_i · ∇ψ_j; the shear areas are
1/C_yy and 1/C_zz, and C_yz couples the two in a section without symmetry. This is the solution for a Poisson ratio of
zero, as the factors 5/6 and 6/7 of rectangle and circle are. The **shear centre** is where V has to act so that ψ
leaves no torque; torsion turns the section about the same point (Trefftz).

**Warping constant** C_w = ∫ω² about the shear centre, with the mean of ω taken out. Near an end where the warping is
held an open thin section is far stiffer in torsion than G J says; a :class:`~toporlogy.fem.frame.Frame` reckons with
it. A warping f(x) ω that changes along the member makes σ = E f′ ω, and that needs the shear stress τ = E f″ ∇χ with
−∇²χ = ω, ∂χ/∂n = 0, which carries the torque −E C_w f″. By its energy that is G J_s (θ′ − f) with **J_s** =
C_w²/∫|∇χ|². It goes with this torque alone: what it does together with a shear force in a section without two axes of
symmetry is left out."""
from __future__ import annotations

import math
from dataclasses import dataclass, replace
from functools import cached_property, partial
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import ConvexHull, cKDTree

from toporlogy.core.drawing import Outline
from toporlogy.fem.frame import Section
from toporlogy.fem.mesh.locate import interpolate, locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.planar import TooManyCells, mesh_outline
from toporlogy.fem.mesh.problem import Dirichlet, HeatProblem
from toporlogy.references import cite

__all__ = ["CrossSection", "cross_section", "section_of"]

_SHARP = math.radians(20.0)                                  # an inner corner that turns farther has no largest stress


@dataclass(frozen=True, eq=False)
class CrossSection:
    """``section``: for a :class:`~toporlogy.fem.frame.Frame`; ``torsion``: J from below and from above; ``shear``:
    (2, 2) C of the module notes; ``warping``: ω at the nodes about the shear centre, ``Cw`` its constant; ``sharp``:
    places of inner corners without a radius, where the shear stress of torsion has no largest value."""

    mesh: Mesh
    section: Section
    torsion: tuple[float, float]
    shear: np.ndarray
    warping: np.ndarray
    Cw: float
    flexure: np.ndarray                                                       # (n, 2) ψ for unit forces along y and z
    sharp: tuple[tuple[float, float], ...] = ()

    @property
    def polar(self) -> float:
        """I_y + I_z about the centroid. Not the torsion constant."""
        return self.section.Iy + self.section.Iz

    @cached_property
    def principal(self) -> tuple[float, float, float]:
        """The largest and the smallest second moment, and the angle (rad) from y to the direction along which the
        section is spread most."""
        s = self.section
        w, V = np.linalg.eigh(np.array([[s.Iz, s.Iyz], [s.Iyz, s.Iy]]))
        v = V[:, 1] if V[0, 1] > 0.0 or (V[0, 1] == 0.0 and V[1, 1] > 0.0) else -V[:, 1]
        return float(w[1]), float(w[0]), math.atan2(v[1], v[0])

    @property
    def wall(self) -> tuple[float, float]:
        """Mean thickness of the walls, from 2 A = t · border, and the length of a wall between two corners or a corner
        and an edge, as if the section were made of four of them, border/8, but no less than the thickness."""
        X = self.mesh.points
        b = self.mesh.boundary_facets()
        n = self.mesh.facet_nodes(b)
        border = float(np.linalg.norm(X[n[:, 1]] - X[n[:, 0]], axis=1).sum())
        t = 2.0 * self.section.A / border
        return t, max(border / 8.0, t)

    def warping_at(self, places: Any) -> np.ndarray:
        """ω at places (n, 2) of the section; beside the mesh continued from the nearest node."""
        P = np.asarray(places, float).reshape(-1, 2)
        out = interpolate(self.mesh, self.warping, locate(self.mesh, P))
        off = np.flatnonzero(np.isnan(out))
        if len(off):
            near = cKDTree(self.mesh.points).query(P[off])[1]
            G = _gradients(self.mesh, self.warping[:, None])[near, 0]
            out[off] = self.warping[near] + np.einsum("ni,ni->n", G, P[off] - self.mesh.points[near])
        return np.asarray(out)

    def stress(self, q: Any) -> np.ndarray:
        """(n, 3) σ_x, τ_xy, τ_xz at the nodes for section forces (N, V_y, V_z, T, M_y, M_z) about the origin of the
        coordinates, in the signs of a frame. Mean over the cells around a node."""
        s = self.section
        q = np.asarray(q, float)
        V = q[1:3]
        ys, zs = s.shear_centre or s.centroid
        twist = q[3] - (ys * V[1] - zs * V[0])
        G = _gradients(self.mesh, np.column_stack([self.warping, self.flexure]))
        r = self.mesh.points - np.array([ys, zs])
        t = twist / s.J * (G[:, 0] + np.stack([-r[:, 1], r[:, 0]], axis=1)) + np.einsum("ncd,c->nd", G[:, 1:], V)
        return np.column_stack([s.normal_stress(q, self.mesh.points), t])


def _gradients(mesh: Mesh, f: np.ndarray) -> np.ndarray:
    """(n, k, 2) gradients of nodal fields (n, k) at the nodes, mean over the cells."""
    ref = mesh.ref
    X, F = mesh.cell_points(), f[mesh.cells]
    out = np.zeros((mesh.n_nodes, f.shape[1], 2))
    for a, xi in enumerate(ref.nodes):
        d = ref.grad(xi[None])[0]
        J = np.einsum("eni,nj->eij", X, d)
        g = np.einsum("enk,nj,eji->eki", F, d, np.linalg.inv(J))
        np.add.at(out, mesh.cells[:, a], g)
    count = np.bincount(mesh.cells.ravel(), minlength=mesh.n_nodes)
    return np.asarray(out / np.maximum(count, 1)[:, None, None])


def _loops(mesh: Mesh) -> tuple[list[np.ndarray], list[float]]:
    """Nodes and enclosed areas of the closed edges of a section, the outer one of every piece first."""
    b = mesh.boundary_facets()
    nodes = mesh.facet_nodes(b)
    n, lab = connected_components(sp.coo_matrix((np.ones(len(nodes)), (nodes[:, 0], nodes[:, 1])),
                                                shape=(mesh.n_nodes, mesh.n_nodes)), directed=False)
    problem = HeatProblem(mesh)
    fg, b = problem.facet_geometry(b)
    area = 0.5 * np.einsum("eqi,eqi,eq->e", fg.x, fg.normal, fg.dS)                 # ½∮ r·n; negative around a hole
    of = lab[mesh.facet_nodes(b)[:, 0]]
    sets, areas = [], []
    for k in np.unique(of):
        sets.append(np.unique(mesh.facet_nodes(b[of == k])))
        areas.append(float(area[of == k].sum()))
    order = np.argsort([-a for a in areas])
    return [sets[i] for i in order], [areas[i] for i in order]


def _turn(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.asarray(a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0])


def _inner_corners(mesh: Mesh) -> tuple[tuple[float, float], ...]:
    """Vertices of the boundary at which the material covers more than half a turn and 20 degrees."""
    b = mesh.boundary_facets()
    X = mesh.points[mesh.facet_nodes(b)]
    inside = mesh.points[mesh.cells[b[:, 0]]].mean(axis=1)
    a, e = X[:, 0], X[:, 1]
    left = _turn(e - a, inside - a) > 0.0                                                  # material to the left
    mid = X[:, 2] if X.shape[1] > 2 else 0.5 * (a + e)
    out, into = 4.0 * mid - 3.0 * a - e, 3.0 * e + a - 4.0 * mid                           # tangents at the two ends
    start = np.where(left, mesh.facet_nodes(b)[:, 0], mesh.facet_nodes(b)[:, 1])
    end = np.where(left, mesh.facet_nodes(b)[:, 1], mesh.facet_nodes(b)[:, 0])
    go = np.where(left[:, None], out, -into)
    come = np.where(left[:, None], into, -out)
    leaves = {int(k): i for i, k in enumerate(start)}
    found = []
    for i, k in enumerate(end):
        j = leaves.get(int(k))
        if j is not None:
            turn = math.atan2(float(_turn(come[i], go[j])), float(come[i] @ go[j]))
            if turn < -_SHARP:
                found.append((float(mesh.points[k, 0]), float(mesh.points[k, 1])))
    return tuple(found)


@cite("cowper_1966", note="shear by the energy of the exact stress for a Poisson ratio of zero, not his mean rotation")
def cross_section(mesh: Mesh) -> CrossSection:
    """The constants of a section from its mesh (T3, T6, Q4 or Q9; T6 is meant), one material."""
    if mesh.dim != 2:
        raise ValueError("a mesh in the plane is needed")
    if mesh.components()[0] != 1:
        raise ValueError("the section is in several pieces, which do not hold each other")
    p = HeatProblem(mesh)
    g = p.geom
    cells = mesh.cells
    N = mesh.ref.shape(g.rule.points)
    x = g.x

    def over(f: np.ndarray) -> np.ndarray:
        """∫ N f for values f (e, q) at the points."""
        return np.bincount(cells.ravel(), np.einsum("qn,eq,eq->en", N, f, g.dV).ravel(), mesh.n_nodes)
    A = float(g.dV.sum())
    c = np.einsum("eqi,eq->i", x, g.dV) / A
    r = x - c
    inertia = np.einsum("eqi,eqj,eq->ij", r, r, g.dV)                                   # [[I_z, I_yz], [I_yz, I_y]]
    K = p.K
    held = Dirichlet.fixed([int(cells[0, 0])])
    # warping about the centroid
    f = np.bincount(cells.ravel(), np.einsum("eqn,eq,eq->en", g.dNdx[..., 0], r[..., 1], g.dV).ravel()
                    - np.einsum("eqn,eq,eq->en", g.dNdx[..., 1], r[..., 0], g.dV).ravel(), mesh.n_nodes)
    load = np.stack([over(r @ np.linalg.solve(inertia, e)) for e in np.eye(2)], axis=1)
    u = np.stack([p.solve(b, held).u.ravel() for b in (f, load[:, 0], load[:, 1])], axis=1)
    w, psi = u[:, 0], u[:, 1:]
    high = float(np.trace(inertia) - w @ (K @ w))
    C = psi.T @ (K @ psi)
    C = 0.5 * (C + C.T)
    torque, polar = -psi.T @ f, float(np.trace(inertia))                         # of ψ_y and ψ_z about the centroid
    ys, zs = c[0] + torque[1], c[1] - torque[0]
    # about the shear centre: ∂ω/∂y − (z − z_s) and ∂ω/∂z + (y − y_s) are the strains, whatever the pole
    w = w - (zs - c[1]) * mesh.points[:, 0] + (ys - c[0]) * mesh.points[:, 1]
    ones = over(np.ones_like(g.dV))
    w = w - float(ones @ w) / A
    at = w[cells] @ N.T
    Cw = float((at ** 2 * g.dV).sum())
    chi = p.solve(over(at), held).u.ravel()
    Js = Cw ** 2 / float(chi @ (K @ chi)) if Cw > 1e-9 * polar * A else 0.0
    # stress function: constant along every hole, which adds its area to the load
    sets, areas = _loops(mesh)
    if sum(a > 0.0 for a in areas) != 1:
        raise ValueError("the section has more than one outer edge")
    used = mesh.used_nodes()
    number = np.full(mesh.n_nodes, -1)
    loose = np.setdiff1d(used, np.concatenate(sets))
    number[loose] = np.arange(len(loose))
    for k, ring in enumerate(sets[1:]):
        number[ring] = len(loose) + k
    keep = np.flatnonzero(number >= 0)
    T = sp.csr_matrix((np.ones(len(keep)), (keep, number[keep])), shape=(mesh.n_nodes, len(loose) + len(sets) - 1))
    b = T.T @ (2.0 * ones)
    b[len(loose):] += [-2.0 * a for a in areas[1:]]
    low = float(b @ sp.linalg.spsolve((T.T @ K @ T).tocsc(), b)) if T.shape[1] else 0.0
    J = 0.5 * (low + high)
    sharp = _inner_corners(mesh)
    G = _gradients(mesh, w[:, None])[:, 0]
    t = G + np.stack([-(mesh.points[:, 1] - zs), mesh.points[:, 0] - ys], axis=1)
    top = float(np.linalg.norm(t[used], axis=1).max())
    edge = mesh.points[sets[0]]
    corners = tuple((float(a), float(b)) for a, b in edge[ConvexHull(edge).vertices])
    s = Section(A, float(inertia[0, 0]), float(inertia[1, 1]), J, float(inertia[0, 1]), float(1.0 / (A * C[0, 0])),
                float(1.0 / (A * C[1, 1])), (float(c[0]), float(c[1])), (float(ys), float(zs)), corners,
                0.0 if sharp else J / top, f"section of {mesh.n_cells} cells", kyz=float(A * C[0, 1]), Cw=float(Cw),
                Js=Js)
    return CrossSection(mesh, s, (low, high), C, w, Cw, psi, sharp)


def section_of(outline: Outline, rtol: float = 1e-3, name: str | None = None, most: int = 60_000) -> CrossSection:
    """The constants of a drawn section, on meshes that become finer, most of all at the sharp inner corners, until the
    torsion constant is known to ``rtol`` (half the distance of its two bounds) and the last mesh has changed neither
    the shear nor the warping constant by more, or until the next mesh would have more than ``most`` cells: then the
    bounds of the result say how far it came."""
    P = np.concatenate([[q.a for q in loop.sides] for loop in outline.loops])
    size = float(np.ptp(P, axis=0).max()) / 6.0
    got: CrossSection | None = None
    layers, tip = 2.0, size
    while True:
        h: Any = size
        if got is not None and len(got.sharp):
            h = partial(_near_corners, np.array(got.sharp), size, tip)
        try:
            mesh = mesh_outline(outline, h, "T6", arc=30.0 if got is None else 15.0, layers=layers, most=most)
        except TooManyCells:
            if got is None:
                raise
            break
        before, got = got, cross_section(mesh)
        low, high = got.torsion
        if high - low <= 2.0 * rtol * got.section.J and before is not None and _settled(before, got, rtol):
            break
        # a cell of degree two gives h⁴ of the energy where the stress is smooth and h^(4/3) at a corner of 270 degrees
        size, layers, tip = size / 1.6, layers * 1.6, min(tip, size / 4.0) / 4.0
    return replace(got, section=replace(got.section, name=name)) if name else got


def _settled(a: CrossSection, b: CrossSection, rtol: float) -> bool:
    shear = float(np.abs(b.shear - a.shear).max()) <= rtol * float(np.trace(b.shear))
    return shear and abs(b.Cw - a.Cw) <= rtol * max(b.Cw, 1e-3 * b.polar * b.section.A)


def _near_corners(corners: np.ndarray, size: float, tip: float, X: np.ndarray) -> np.ndarray:
    away = np.linalg.norm(X[:, None] - corners[None], axis=-1).min(axis=1)
    return np.minimum(size, tip + 0.3 * away)
