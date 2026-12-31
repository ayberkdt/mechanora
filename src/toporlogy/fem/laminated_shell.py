"""Layered shear-deformable shell of four-node elements (MITC4) with six unknowns per node.

The elements are general quadrilaterals, also warped ones, on a surface in space. Every element has the section of a
laminate (:class:`~toporlogy.core.laminate_section.LaminateSection`): membrane, bending, their coupling and the
transverse shear.

**Kinematics.** The reference surface is X = Σ N_i X_i with a unit director d_i at every corner, the displacement
u(z) = u + z φ with φ_i = θ_i × d_i (θ: rotation vector in global axes). With a local frame e₁, e₂ (tangent) and e₃
(normal) at a point, and (·),x along e₁, (·),y along e₂:

    ε_x = e₁·u,x                     κ_x = e₁·φ,x + d,x·u,x                    γ_xz = e₁·φ + d·u,x
    ε_y = e₂·u,y                     κ_y = e₂·φ,y + d,y·u,y                    γ_yz = e₂·φ + d·u,y
    γ_xy = e₁·u,y + e₂·u,x           κ_xy = e₁·φ,y + e₂·φ,x + d,x·u,y + d,y·u,x

These are the parts of the linear strain that are constant and linear in z; they vanish for every rigid motion. The
transverse shear is not taken from there but interpolated between the middles of the edges (Bathe and Dvorkin 1985):
γ_ξ varies linearly between the edges η = ±1, γ_η between ξ = ±1. ``shear="full"`` integrates the plain field (it
locks), ``"one_point"`` takes the centre value, as :class:`~toporlogy.fem.shell.FlatShell` does; both are controls.
Membrane, bending and shear use 2 × 2 points.

**Membrane.** With X,ξ = x_r + η x_d and X,η = x_s + ξ x_d (the same for u) the covariant membrane strains are

    e_ξξ = e_rr + η e₁ + η² e_d ,   e_ηη = e_ss + ξ e₂ + ξ² e_d ,   e_ξη = e_rs + ½ ξ e₁ + ½ η e₂ + ξη e_d

with e_d = x_d·u_d. In a warped element x_d leaves the tangent plane, e_d answers to a bending of the shell, and the
element locks. In a flat one x_d = c_r x_r + c_s x_s, and there

    e_d = c_r e₁ + c_s e₂ − c_r² e_rr − c_s² e_ss − 2 c_r c_s e_rs .

``membrane="mitc"`` takes this for e_d in every element, with the projection of x_d for c_r, c_s, and finds e_rr, e₁,
e_ss, e₂ from the strains at the middles of the edges and e_rs from the centre. That is the idea of the MITC4+ element
of Ko, Lee and Bathe (2017), derived here again. Flat elements are the same with ``"bilinear"``, the control.

``membrane="enhanced"`` adds to this the four strains E_ξξ = ξ α₁, E_ηη = η α₂, 2 E_ξη = ξ α₃ + η α₄ with amplitudes
that are eliminated in the element (Simo and Rifai 1990: components at the middle of the element, times J₀/J, so that
they do nothing under a constant stress). A wall that is bent in its own plane then needs one element over its height
instead of many. The strains at the middle of an element do not change; there are no derivatives with respect to the
sections.

**Directors.** ``"smooth"``: the normals that the mesh brings (:class:`~toporlogy.fem.shell.ShellMesh`), otherwise the
mean of the corner normals of the elements around a node, weighted with their corner angles; elements that meet at
more than ``crease`` degrees keep normals of their own, so an edge stays an edge. ``"facet"``: the normal of every
element at its centre, which makes the shell one of flat facets.

**Drilling.** The rotation about the normal has no stiffness in the theory. As in ``FlatShell`` it is tied to the spin
of the surface, ½ γ_d ∫ (θ·e₃ − ½ (e₂·u,x − e₁·u,y))² dA with γ_d = ``drill`` · A₆₆.

**Ply axes.** The angles of a section count from the projection of ``axis`` (a global vector, or one per element) onto
the surface, positive towards e₂ = e₃ × e₁; the plies are stacked along e₃.

A section enters linearly, K = Σ_e E_e ∫ Bᵀ C_e B dA, so :meth:`LaminatedShell.solve` is differentiable in the element
factors E and in the sections C, and with Torch in everything C comes from (angles, thicknesses). One mesh, one
factorisation per design (:class:`~toporlogy.fem.mesh.linear.Factorization`).

Also here: consistent mass with the rotary inertia of the section and natural frequencies; stress stiffness of the
membrane resultants and linear buckling, whose factor is that of the perfect elastic shell and not a collapse load;
loads from pressure, edges, acceleration and temperature; strains, resultants and ply stresses. The transverse shear
stress between the plies comes from the gradients of the strains (:mod:`~toporlogy.core.laminate_section`). The gradient
of an element is the slope of the plane fitted to the strains at the centres of the elements around it that have the
same section and no crease to it. At a border this plane is one-sided and picks up half a cell of the curvature of the
field, which is taken out again with the slopes of the slopes; what the gradients then miss of the shear resultant of
the element is added with the distribution F(z). On meshes with distorted cells the strains at the centres are only
first order accurate, and so is this stress.

Not here: large rotations, stress stiffness of moments, warping of thick sections beyond the first-order theory. Checks:
``docs/foundations/prereg/SD1_laminated_shell.md``.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

import numpy as np
import scipy.sparse as sp
import torch

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.base_motion import BaseMotion, base_motion
from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.linear import Factorization, smallest_ordered
from toporlogy.fem.modal import lowest_modes
from toporlogy.fem.shell import DRILL, ShellMesh, _check_drill, boundary_edges, edge_load
from toporlogy.references import cite
from toporlogy.solvers.ordering import MeshOrder

__all__ = ["SHEARS", "MEMBRANES", "DIRECTORS", "corner_directors", "LaminatedShell"]

SHEARS = ("mitc", "one_point", "full")
MEMBRANES = ("mitc", "bilinear", "enhanced")
DIRECTORS = ("smooth", "facet")
_C = np.array([[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]])
_G = 1.0 / np.sqrt(3.0)
_GAUSS = tuple((p * _G, q * _G) for p in (-1, 1) for q in (-1, 1))
_NORMAL_AXIS = 1e-3                              # smallest tangential part of ``axis`` over its length
_BORDER = 4                                      # corrections of one-sided gradients; each halves what is left


def _shape(xi: float, eta: float) -> tuple[np.ndarray, np.ndarray]:
    a, b = 1 + _C[:, 0] * xi, 1 + _C[:, 1] * eta
    return a * b / 4.0, np.stack([_C[:, 0] * b, _C[:, 1] * a]) / 4.0


def _corner_normals(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Unit normals (ne, 4, 3) of the elements at their corners and the corner angles (ne, 4)."""
    nxt, prv = np.roll(X, -1, axis=1) - X, np.roll(X, 1, axis=1) - X
    c = np.cross(nxt, prv)
    size = np.linalg.norm(c, axis=2)
    L = np.linalg.norm(nxt, axis=2) * np.linalg.norm(prv, axis=2)
    if not (size > 1e-12 * np.maximum(L, 1e-300)).all():
        bad = np.flatnonzero((size <= 1e-12 * np.maximum(L, 1e-300)).any(axis=1))
        raise kn.DegenerateElementError(f"{len(bad)} shell element(s) with a corner of zero area, first: "
                                        f"{bad[:10].tolist()}", bad)
    angle = np.arctan2(size, np.einsum("eci,eci->ec", nxt, prv))
    return c / size[:, :, None], angle


def _corner_pairs(mesh: ShellMesh, centre: np.ndarray, crease: float,
                  group: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Pairs (i, j) of element corners 4 e + c that meet at a node in elements whose centre normals differ by at most
    ``crease`` degrees (and that belong to the same ``group``); every corner with itself included."""
    flat = mesh.facets.ravel()
    order = np.argsort(flat, kind="stable")
    count = np.bincount(flat, minlength=mesh.nn)
    first = np.cumsum(count) - count
    n = count[flat[order]]                                             # partners of every corner, corners in ``order``
    i = np.repeat(order, n)
    j = order[np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(first[flat[order]], n)]
    ok = np.einsum("pi,pi->p", centre[i // 4], centre[j // 4]) >= np.cos(np.deg2rad(crease))
    if group is not None:
        ok &= group[i // 4] == group[j // 4]
    return i[ok], j[ok]


def corner_directors(mesh: ShellMesh, crease: float = 30.0) -> np.ndarray:
    """Directors (ne, 4, 3) of the option ``"smooth"`` (module notes)."""
    X = mesh.nodes[mesh.facets]
    n, angle = _corner_normals(X)
    centre = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
    centre /= np.linalg.norm(centre, axis=1)[:, None]
    if mesh.normals is not None:
        d = mesh.normals[mesh.facets]
        s = np.sign(np.einsum("eci,ei->ec", d, centre))
        if (s <= 0).any():
            bad = np.flatnonzero((s <= 0).any(axis=1))
            raise ValueError(f"the normals of the mesh point against the numbering of {len(bad)} element(s), first: "
                             f"{bad[:10].tolist()}")
        return np.asarray(d, float).copy()
    i, j = _corner_pairs(mesh, centre, crease)
    v = np.stack([np.bincount(i, (angle.ravel() * n[..., k].ravel())[j], 4 * mesh.ne) for k in range(3)], axis=1)
    return (v / np.linalg.norm(v, axis=1)[:, None]).reshape(n.shape)


class _ShellSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, C: torch.Tensor, F: torch.Tensor, model: LaminatedShell) -> torch.Tensor:
        e, c, f = (a.detach().cpu().double().numpy() for a in (E, C, F))
        u, fact = model._forward(e, c, f)
        ctx.model, ctx.u, ctx.fact, ctx.E, ctx.C = model, u, fact, e, c
        return torch.from_numpy(u).to(dtype=F.dtype)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[Any, Any, Any, None]:
        m: LaminatedShell = ctx.model
        G = g.detach().cpu().double().numpy()
        lam = np.zeros_like(G)
        lam[m.free] = ctx.fact.solve(G[m.free])
        dC = np.zeros((m.mesh.ne, 8, 8))
        for c in range(G.shape[1]):
            le, ue = lam[m.edof, c], ctx.u[m.edof, c]
            dC -= np.einsum("eqi,eqj,eq->eij", np.einsum("eqij,ej->eqi", m.B, le),
                            np.einsum("eqij,ej->eqi", m.B, ue), m.dA)
            dC[:, 2, 2] -= m.drill * np.einsum("eq,eq,eq->e", np.einsum("eqj,ej->eq", m.Bd, le),
                                               np.einsum("eqj,ej->eq", m.Bd, ue), m.dA)
        dE = np.einsum("eij,eij->e", dC, ctx.C)
        return (torch.from_numpy(dE), torch.from_numpy(dC * ctx.E[:, None, None]), torch.from_numpy(lam), None)


@cite("simo_rifai_1990", note="strains with amplitudes of their own: membrane='enhanced'")
@cite("bathe_dvorkin_1985", note="shear strains tied at the middles of the edges; the element is derived here, the "
                                 "paper was not read in this session")
class LaminatedShell:
    """The shell of ``mesh`` with ``sections`` (one, or a list with the index ``section_of`` (ne,)), module notes.
    ``fixed``: global DOFs held at 0, six per node: u, v, w, θx, θy, θz."""

    def __init__(self, mesh: ShellMesh, sections: LaminateSection | Sequence[LaminateSection],
                 fixed: Sequence[int] | np.ndarray = (), section_of: Any = None, axis: Any = (1.0, 0.0, 0.0),
                 directors: str | np.ndarray = "smooth", crease: float = 30.0, shear: str = "mitc",
                 membrane: str = "mitc", drill: float = DRILL, solver: str = "auto") -> None:
        self.lumped = np.zeros(6 * mesh.nn)                                            # :meth:`add_point_mass`
        self.sections = (sections,) if isinstance(sections, LaminateSection) else tuple(sections)
        if not self.sections or not all(isinstance(s, LaminateSection) for s in self.sections):
            raise TypeError("sections: a LaminateSection or a list of them")
        of = np.zeros(mesh.ne, np.int64) if section_of is None else np.asarray(section_of)
        if of.shape != (mesh.ne,) or not np.issubdtype(of.dtype, np.integer) or of.min() < 0 or \
                of.max() >= len(self.sections):
            raise ValueError(f"section_of must be ({mesh.ne},) integers in [0, {len(self.sections)})")
        if shear not in SHEARS:
            raise ValueError(f"shear: {' | '.join(SHEARS)}, got {shear!r}")
        if membrane not in MEMBRANES:
            raise ValueError(f"membrane: {' | '.join(MEMBRANES)}, got {membrane!r}")
        _check_drill(float(drill))
        self.mesh, self.section_of, self.shear, self.drill = mesh, of.astype(np.int64), shear, float(drill)
        self.membrane = membrane
        self.ndof = 6 * mesh.nn
        self.edof = (6 * mesh.facets[:, :, None] + np.arange(6)).reshape(mesh.ne, 24)
        X = self._X = mesh.nodes[mesh.facets]
        if isinstance(directors, str):
            if directors not in DIRECTORS:
                raise ValueError(f"directors: {' | '.join(DIRECTORS)} or an array (ne, 4, 3), got {directors!r}")
            if directors == "smooth":
                self.directors = corner_directors(mesh, crease)
            else:
                n = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
                self.directors = np.repeat((n / np.linalg.norm(n, axis=1)[:, None])[:, None], 4, axis=1)
        else:
            self.directors = np.array(directors, float)
            if self.directors.shape != (mesh.ne, 4, 3):
                raise ValueError(f"directors must be ({mesh.ne}, 4, 3), got {self.directors.shape}")
        a = np.asarray(axis, float)
        self.axis, self.crease = np.broadcast_to(a, (mesh.ne, 3)), float(crease)
        self._assumed = self._membrane_modes() if membrane != "bilinear" else None
        pts = [self._point(xi, eta) for xi, eta in _GAUSS]
        self.dA = np.stack([p["J"] for p in pts], axis=1)                              # (ne, 4), Gauss weights 1
        self.area = self.dA.sum(axis=1)
        kn.check_jacobian(self._signed_areas(pts), self.area, what=" of the shell")
        beside = np.array([s.offset for s in self.sections])[self.section_of]
        for p in pts if beside.any() else ():                    # the spin of the middle of the laminate, u + offset φ
            lean = 0.5 * (np.cross(p["dd"][:, 0], p["R"][:, 1]) - np.cross(p["dd"][:, 1], p["R"][:, 0]))
            for i in range(4):
                p["drill"][:, 6 * i + 3:6 * i + 6] += beside[:, None] * (np.cross(
                    self.directors[:, i], p["drill"][:, 6 * i:6 * i + 3]) + p["N"][i] * lean)
        self.B = np.stack([self._strain_matrix(p) for p in pts], axis=1)               # (ne, 4, 8, 24)
        self.Bd = np.stack([p["drill"] for p in pts], axis=1)                          # (ne, 4, 24)
        self._pts = pts
        self.frames = np.stack([p["R"] for p in pts], axis=1)                          # (ne, 4, 3, 3): e1, e2, e3
        fx = np.unique(np.asarray(fixed, np.int64))
        if fx.size and (fx.min() < 0 or fx.max() >= self.ndof):
            raise ValueError(f"fixed DOF index out of range [0, {self.ndof})")
        self.fixed, self.free = fx, np.setdiff1d(np.arange(self.ndof), fx)
        self._more = self._enhanced(pts) if membrane == "enhanced" else None
        self.matrices = np.stack([s.matrix for s in self.sections])
        self.C = self.matrices[self.section_of]                                        # (ne, 8, 8)
        self.KE = self.element_stiffness(self.C)
        self._pattern: Pattern | None = None
        self._order = MeshOrder(mesh.nodes, 6)
        self._min_ordered = smallest_ordered(solver)
        self._cache: tuple[np.ndarray, np.ndarray, sp.csr_matrix, Factorization] | None = None
        self._near: tuple[torch.Tensor, ...] | None = None
        self.n_factorizations = 0

    # ------------------------------------------------------------------------------------------ element
    def _point(self, xi: float, eta: float) -> dict[str, np.ndarray]:
        """Geometry and operators at one point of every element."""
        N, dN = _shape(xi, eta)
        X, d = self._X, self.directors
        Xx, Xe = np.einsum("n,eni->ei", dN[0], X), np.einsum("n,eni->ei", dN[1], X)
        n = np.cross(Xx, Xe)
        J = np.linalg.norm(n, axis=1)
        e3 = n / np.maximum(J, 1e-300)[:, None]
        t = self.axis - np.einsum("ei,ei->e", self.axis, e3)[:, None] * e3
        size, full = np.linalg.norm(t, axis=1), np.linalg.norm(self.axis, axis=1)
        if not (size > _NORMAL_AXIS * full).all():
            bad = np.flatnonzero(~(size > _NORMAL_AXIS * full))
            raise ValueError(f"the reference axis of the plies is normal to the surface of {len(bad)} element(s), "
                             f"first: {bad[:10].tolist()}; give another axis, or one per element")
        e1 = t / size[:, None]
        e2 = np.cross(e3, e1)
        Jm = np.stack([np.stack([np.einsum("ei,ei->e", a, b) for b in (e1, e2)], -1) for a in (Xx, Xe)], 1)
        inv = np.linalg.inv(Jm)
        g = np.einsum("eab,bn->ean", inv, dN)                                          # (ne, 2, 4): N,x and N,y
        drill = np.zeros((len(X), 24))
        spin = 0.5 * (g[:, 0, :, None] * e2[:, None, :] - g[:, 1, :, None] * e1[:, None, :])
        for i in range(4):
            drill[:, 6 * i:6 * i + 3] = -spin[:, i]
            drill[:, 6 * i + 3:6 * i + 6] = N[i] * e3
        return {"xi": np.array([xi, eta]), "N": N, "J": J, "R": np.stack([e1, e2, e3], 1), "inv": inv, "g": g,
                "dd": np.einsum("ean,eni->eai", g, d), "drill": drill}

    def _signed_areas(self, pts: Sequence[dict[str, np.ndarray]]) -> np.ndarray:
        """Area density at the points and the corners, negative where an element folds over its own centre normal."""
        X = self._X
        c = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
        c = c / np.maximum(np.linalg.norm(c, axis=1), 1e-300)[:, None]
        at = [np.einsum("ei,ei->e", p["R"][:, 2], c) * p["J"] for p in pts]
        for xi, eta in _C:
            _, dN = _shape(xi, eta)
            Xk = np.einsum("kn,eni->kei", dN, X)
            at.append(np.einsum("ei,ei->e", np.cross(Xk[0], Xk[1]), c))
        return np.stack(at, axis=1)

    def _covariant_shear(self, xi: float, eta: float, k: int) -> np.ndarray:
        """γ_ξ (k = 0) or γ_η (k = 1) at a point as a row (ne, 24): X,k·φ + d·u,k."""
        N, dN = _shape(xi, eta)
        Xk = np.einsum("n,eni->ei", dN[k], self._X)
        d = np.einsum("n,eni->ei", N, self.directors)
        out = np.zeros((len(self._X), 24))
        for i in range(4):
            out[:, 6 * i:6 * i + 3] = dN[k, i] * d
            out[:, 6 * i + 3:6 * i + 6] = N[i] * np.cross(self.directors[:, i], Xk)
        return out

    def _covariant_membrane(self, xi: float, eta: float, a: int, b: int) -> np.ndarray:
        """½ (X,a·u,b + X,b·u,a) at a point as a row (ne, 24)."""
        _, dN = _shape(xi, eta)
        Xk = np.einsum("kn,eni->kei", dN, self._X)
        out = np.zeros((len(self._X), 24))
        for i in range(4):
            out[:, 6 * i:6 * i + 3] = 0.5 * (dN[b, i] * Xk[a] + dN[a, i] * Xk[b])
        return out

    def _membrane_modes(self) -> tuple[np.ndarray, ...]:
        """The rows (ne, 24) of e_rr, e₁, e_ss, e₂, e_rs and e_d of the module notes."""
        X = self._X
        xr, xs, xd = (np.einsum("n,eni->ei", v / 4.0, X) for v in (_C[:, 0], _C[:, 1], _C[:, 0] * _C[:, 1]))
        G = np.stack([np.stack([np.einsum("ei,ei->e", a, b) for b in (xr, xs)], -1) for a in (xr, xs)], 1)
        c = np.linalg.solve(G, np.stack([np.einsum("ei,ei->e", xd, a) for a in (xr, xs)], -1)[..., None])[..., 0]
        cr, cs = c[:, 0, None], c[:, 1, None]
        A, B = self._covariant_membrane(0.0, 1.0, 0, 0), self._covariant_membrane(0.0, -1.0, 0, 0)
        C, D = self._covariant_membrane(1.0, 0.0, 1, 1), self._covariant_membrane(-1.0, 0.0, 1, 1)
        rs = self._covariant_membrane(0.0, 0.0, 0, 1)
        e1, e2, r, s = 0.5 * (A - B), 0.5 * (C - D), 0.5 * (A + B), 0.5 * (C + D)              # r = e_rr + e_d, s alike
        ed = (cr * e1 + cs * e2 - cr ** 2 * r - cs ** 2 * s - 2.0 * cr * cs * rs) / (1.0 - cr ** 2 - cs ** 2)
        return r - ed, e1, s - ed, e2, rs, ed

    def _enhanced(self, pts: Sequence[dict[str, np.ndarray]]) -> np.ndarray:
        """(ne, 4, 8, 4): the strains of ``membrane="enhanced"`` at the points."""
        middle = self._point(0.0, 0.0)
        a1, a2, b1, b2 = (middle["inv"][:, i, j] for i in (0, 1) for j in (0, 1))
        G = np.zeros((self.mesh.ne, len(pts), 8, 4))
        for q, p in enumerate(pts):
            xi, eta = p["xi"]
            E = np.array([[xi, 0, 0, 0], [0, eta, 0, 0], [0, 0, 0.5 * xi, 0.5 * eta]])                      # 11, 22, 12
            rows = ((a1 ** 2, a2 ** 2, 2.0 * a1 * a2), (b1 ** 2, b2 ** 2, 2.0 * b1 * b2),
                    (2.0 * a1 * b1, 2.0 * a2 * b2, 2.0 * (a1 * b2 + a2 * b1)))
            T = np.stack([np.stack(r, axis=1) for r in rows], axis=1)
            G[:, q, :3] = (middle["J"] / p["J"])[:, None, None] * (T @ E)
        return G

    def _strain_matrix(self, p: dict[str, np.ndarray]) -> np.ndarray:
        """(ne, 8, 24) at a point of :meth:`_point`."""
        g, dd = p["g"], p["dd"]
        e = p["R"][:, 0], p["R"][:, 1]
        B = np.zeros((len(self._X), 8, 24))
        for i in range(4):
            u, r = slice(6 * i, 6 * i + 3), slice(6 * i + 3, 6 * i + 6)
            gx, gy = g[:, 0, i, None], g[:, 1, i, None]
            r1, r2 = np.cross(self.directors[:, i], e[0]), np.cross(self.directors[:, i], e[1])  # e·(θ×d) = θ·(d×e)
            B[:, 0, u], B[:, 1, u], B[:, 2, u] = gx * e[0], gy * e[1], gy * e[0] + gx * e[1]
            B[:, 3, u], B[:, 4, u], B[:, 5, u] = gx * dd[:, 0], gy * dd[:, 1], gy * dd[:, 0] + gx * dd[:, 1]
            B[:, 3, r], B[:, 4, r], B[:, 5, r] = gx * r1, gy * r2, gy * r1 + gx * r2
        xi, eta = float(p["xi"][0]), float(p["xi"][1])
        inv = p["inv"]
        if self._assumed is not None:
            rr, e1, ss, e2, rs, ed = self._assumed
            m = (rr + eta * e1 + eta ** 2 * ed, ss + xi * e2 + xi ** 2 * ed,
                 rs + 0.5 * xi * e1 + 0.5 * eta * e2 + xi * eta * ed)
            a1, a2, b1, b2 = (inv[:, i, j, None] for i in (0, 1) for j in (0, 1))                 # ε = inv e invᵀ
            B[:, 0] = a1 ** 2 * m[0] + a2 ** 2 * m[1] + 2.0 * a1 * a2 * m[2]
            B[:, 1] = b1 ** 2 * m[0] + b2 ** 2 * m[1] + 2.0 * b1 * b2 * m[2]
            B[:, 2] = 2.0 * (a1 * b1 * m[0] + a2 * b2 * m[1] + (a1 * b2 + a2 * b1) * m[2])
        if self.shear == "mitc":
            nat = np.stack([0.5 * (1 - eta) * self._covariant_shear(0.0, -1.0, 0) + 0.5 * (1 + eta) *
                            self._covariant_shear(0.0, 1.0, 0),
                            0.5 * (1 - xi) * self._covariant_shear(-1.0, 0.0, 1) + 0.5 * (1 + xi) *
                            self._covariant_shear(1.0, 0.0, 1)], axis=1)
        else:
            a, b = (xi, eta) if self.shear == "full" else (0.0, 0.0)
            nat = np.stack([self._covariant_shear(a, b, 0), self._covariant_shear(a, b, 1)], axis=1)
            inv = inv if self.shear == "full" else self._point(0.0, 0.0)["inv"]
        B[:, 6:] = inv @ nat
        return B

    def element_stiffness(self, C: np.ndarray) -> np.ndarray:
        """(ne, 24, 24) for sections C (ne, 8, 8), the drilling term included."""
        K = kn.btcb(self.B, C, self.dA)
        if self._more is not None:
            side = kn.btcb(self._more, C, self.dA, left=self.B)
            K = K - side @ np.linalg.solve(kn.btcb(self._more, C, self.dA), side.transpose(0, 2, 1))
        K += kn.btcb(self.Bd[:, :, None, :], (self.drill * C[:, 2, 2])[:, None, None], self.dA)
        return K

    # ------------------------------------------------------------------------------------------ system
    def assemble(self, Ke: np.ndarray) -> sp.csr_matrix:
        """Global matrix (6 nn, 6 nn) of element matrices (ne, 24, 24)."""
        if self._pattern is None:
            self._pattern = Pattern(self.edof, (self.ndof, self.ndof))
        return self._pattern.assemble(Ke)

    def _factors(self, E: Any) -> np.ndarray:
        e = np.asarray(E, float)
        e = np.full(self.mesh.ne, float(e)) if e.ndim == 0 else e
        if e.shape != (self.mesh.ne,) or not np.isfinite(e).all():
            raise ValueError(f"element factors must be finite numbers ({self.mesh.ne},), got shape {e.shape}")
        return e

    def _sections(self, C: Any) -> np.ndarray:
        c = self.C if C is None else np.asarray(C, float)
        if c.shape != (self.mesh.ne, 8, 8) or not np.isfinite(c).all():
            raise ValueError(f"sections must be finite numbers ({self.mesh.ne}, 8, 8), got shape {c.shape}")
        return c

    def factorized(self, E: Any = 1.0, C: Any = None) -> tuple[sp.csr_matrix, Factorization]:
        """Stiffness of the free DOFs and its factorisation; the last one is kept."""
        e, c = self._factors(E), self._sections(C)
        if self._cache is None or not (np.array_equal(self._cache[0], e) and np.array_equal(self._cache[1], c)):
            self._cache = None
            Ke = self.KE if c is self.C else self.element_stiffness(c)
            K = self.assemble(e[:, None, None] * Ke)[self.free][:, self.free].tocsr()
            K = ((K + K.T) * 0.5).tocsr()
            f = Factorization(K, "spd", order=self._order, unknowns=self.free, min_size=self._min_ordered)
            self.n_factorizations += 1
            self._cache = (e.copy(), c.copy(), K, f)
        return self._cache[2], self._cache[3]

    def elimination(self, K: sp.csr_matrix) -> tuple[np.ndarray, np.ndarray]:
        """Elimination order of the free unknowns of ``K`` and the sizes of its blocks."""
        p = self._order.pattern(K if K.has_sorted_indices else K.sorted_indices(), self.free)
        return p.order, p.blocks

    def _forward(self, E: np.ndarray, C: np.ndarray, F: np.ndarray) -> tuple[np.ndarray, Factorization]:
        if F.ndim != 2 or F.shape[0] != self.ndof or not np.isfinite(F).all():
            raise ValueError(f"loads must be finite numbers ({self.ndof},) or ({self.ndof}, k), got shape {F.shape}")
        fact = self.factorized(E, C)[1]
        u = np.zeros(F.shape)
        u[self.free] = fact.solve(F[self.free]).reshape(len(self.free), -1)
        return u, fact

    def solve(self, E: Any, F: Any, C: Any = None) -> torch.Tensor:
        """Displacements (6 nn,) or (6 nn, k) for the element factors ``E`` (ne,) or one number, the loads ``F`` and
        optionally sections ``C`` (ne, 8, 8) instead of those of the object; differentiable in all three."""
        if self._more is not None and any(isinstance(v, torch.Tensor) and v.requires_grad for v in (E, C)):
            raise ValueError("membrane='enhanced' has no derivatives with respect to factors and sections")
        Et = torch.as_tensor(E, dtype=torch.float64)
        Et = Et.expand(self.mesh.ne) if Et.ndim == 0 else Et
        Ct = torch.from_numpy(self.C) if C is None else torch.as_tensor(C, dtype=torch.float64)
        Ft = torch.as_tensor(np.asarray(F, float) if not isinstance(F, torch.Tensor) else F, dtype=torch.float64)
        two = Ft if Ft.ndim == 2 else Ft[:, None]
        out: torch.Tensor = _ShellSolve.apply(Et, Ct, two, self)
        return out if Ft.ndim == 2 else out[:, 0]

    # ------------------------------------------------------------------------------------------ loads
    def pressure_load(self, p: Any) -> np.ndarray:
        """Consistent load (6 nn,) of a pressure along the normals e₃: one number or one per element."""
        q = np.broadcast_to(np.asarray(p, float), (self.mesh.ne,))
        f = np.zeros((self.mesh.ne, 24))
        for k, pt in enumerate(self._pts):
            for i in range(4):
                f[:, 6 * i:6 * i + 3] += (pt["N"][i] * self.dA[:, k] * q)[:, None] * pt["R"][:, 2]
        return assemble_vector(self.ndof, self.edof, f)

    def surface_load(self, t: Any) -> np.ndarray:
        """Consistent load of a force per area in global axes: (3,), (ne, 3) or a function of points (n, 3)."""
        f = np.zeros((self.mesh.ne, 24))
        for k, pt in enumerate(self._pts):
            if callable(t):
                v = np.asarray(t(np.einsum("n,eni->ei", pt["N"], self._X)), float)
            else:
                v = np.asarray(t, float)
            v = np.broadcast_to(v, (self.mesh.ne, 3))
            for i in range(4):
                f[:, 6 * i:6 * i + 3] += (pt["N"][i] * self.dA[:, k])[:, None] * v
        return assemble_vector(self.ndof, self.edof, f)

    def line_load(self, nodes: Any, force: Any) -> np.ndarray:
        """Load of a total ``force`` (3,) spread evenly over the free edges between ``nodes``
        (:func:`~toporlogy.fem.shell.edge_load`)."""
        return edge_load(self.mesh, nodes, force)

    def thermal_load(self, dT0: Any, dT1: Any = 0.0) -> np.ndarray:
        """Load (6 nn,) of the temperature change ΔT0 + z ΔT1, numbers or one per element."""
        T0, T1 = (np.broadcast_to(np.asarray(v, float), (self.mesh.ne,)) for v in (dT0, dT1))
        unit = np.stack([[s.thermal(1.0, 0.0), s.thermal(0.0, 1.0)] for s in self.sections])                # (ns, 2, 8)
        r = T0[:, None] * unit[self.section_of, 0] + T1[:, None] * unit[self.section_of, 1]
        return assemble_vector(self.ndof, self.edof, np.einsum("eqij,ei,eq->ej", self.B, r, self.dA))

    def acceleration_load(self, a: Any) -> np.ndarray:
        """Load of a uniform field ``a`` (3,), force per mass, on the shell and its point masses: gravity, or the
        negative of the acceleration of the supports."""
        return np.asarray(self.mass_matrix() @ np.tile(np.r_[np.asarray(a, float), np.zeros(3)], self.mesh.nn))

    # ------------------------------------------------------------------------------------------ results
    def strain_matrix(self, at: str = "centre") -> np.ndarray:
        """(ne, nq, 8, 24) at the ``"centre"`` (nq = 1) or the ``"gauss"`` points (nq = 4)."""
        if at not in ("centre", "gauss"):
            raise ValueError(f"at: centre | gauss, got {at!r}")
        return self.B if at == "gauss" else self._strain_matrix(self._point(0.0, 0.0))[:, None]

    def strains(self, u: Any, at: str = "centre") -> Any:
        """Generalised strains (ne, nq, 8) of the displacements ``u`` (6 nn,); Torch in, Torch out."""
        B = self.strain_matrix(at)
        if isinstance(u, torch.Tensor):
            return torch.einsum("eqij,ej->eqi", torch.from_numpy(B), u[torch.from_numpy(self.edof)])
        return np.einsum("eqij,ej->eqi", B, np.asarray(u, float)[self.edof])

    def resultants(self, u: Any, dT0: Any = 0.0, dT1: Any = 0.0, at: str = "centre") -> np.ndarray:
        """[N, M, Q] (ne, nq, 8) of the sections of the object, the thermal part subtracted."""
        e = np.asarray(self.strains(np.asarray(u, float), at))
        T0, T1 = (np.broadcast_to(np.asarray(v, float), (self.mesh.ne,)) for v in (dT0, dT1))
        out = np.einsum("eij,eqj->eqi", self.C, e)
        if T0.any() or T1.any():
            unit = np.stack([[s.thermal(1.0, 0.0), s.thermal(0.0, 1.0)] for s in self.sections])
            out -= (T0[:, None] * unit[self.section_of, 0] + T1[:, None] * unit[self.section_of, 1])[:, None]
        return out

    def ply_stresses(self, u: Any, dT0: Any = 0.0, dT1: Any = 0.0, at: str = "centre") -> list[np.ndarray]:
        """For every section the stresses (its elements, nq, plies, 2, 3) in ply axes at the bottom and top of the
        plies (:meth:`~toporlogy.core.laminate_section.LaminateSection.ply_stresses`)."""
        e = np.asarray(self.strains(np.asarray(u, float), at))
        T0, T1 = (np.broadcast_to(np.asarray(v, float), (self.mesh.ne,)) for v in (dT0, dT1))
        out = []
        for k, s in enumerate(self.sections):
            on = self.section_of == k
            out.append(np.asarray(s.ply_stresses(e[on], np.repeat(T0[on, None], e.shape[1], 1),
                                                 np.repeat(T1[on, None], e.shape[1], 1))))
        return out

    def _patches(self) -> tuple[torch.Tensor, ...]:
        """Pairs (i, j) of neighbours (elements that share a node, same section, no crease) and what turns the values of
        a field at their centres into its gradient at the centre of i: weights w (pairs, 2) of the least squares plane
        through the own value, the turn T (pairs, 3, 3) of the strains and q (pairs, 2, 2) of the axes from j to i, and
        S (ne, 2, 2, 2), the gradient that this plane finds in the quadratics ½ d_b d_c."""
        if self._near is None:
            ne = self.mesh.ne
            R, x0 = self._point(0.0, 0.0)["R"], self._X.mean(axis=1)
            i, j = _corner_pairs(self.mesh, R[:, 2], self.crease, self.section_of)
            key = np.unique((i // 4).astype(np.int64) * ne + j // 4)
            i, j = key // ne, key % ne
            i, j = i[i != j], j[i != j]
            d = np.einsum("pai,pi->pa", R[i, :2], x0[j] - x0[i])                              # in the plane of i

            def total(v: np.ndarray) -> np.ndarray:
                out = np.zeros((ne, *v.shape[1:]))
                np.add.at(out, i, v)
                return out

            val, vec = np.linalg.eigh(total(d[:, :, None] * d[:, None, :]))
            known = val > 1e-6 * np.maximum(val[:, -1:], 1e-300)                              # no neighbour that way: 0
            Mi = np.einsum("eak,ek,ebk->eab", vec, np.where(known, 1.0 / np.where(known, val, 1.0), 0.0), vec)
            w = np.einsum("pab,pb->pa", Mi[i], d)
            S = total(0.5 * w[:, :, None, None] * d[:, None, :, None] * d[:, None, None, :])
            q = np.einsum("pai,pbi->pab", R[i, :2], R[j, :2])                                 # axes of i against j
            a, b = q[:, 0], q[:, 1]
            T = np.stack([np.stack([a[:, 0] ** 2, a[:, 1] ** 2, a[:, 0] * a[:, 1]], 1),
                          np.stack([b[:, 0] ** 2, b[:, 1] ** 2, b[:, 0] * b[:, 1]], 1),
                          np.stack([2 * a[:, 0] * b[:, 0], 2 * a[:, 1] * b[:, 1],
                                    a[:, 0] * b[:, 1] + a[:, 1] * b[:, 0]], 1)], 1)           # strains of j in i
            self._near = tuple(torch.from_numpy(v) for v in (i, j, w, T, q, S))
        return self._near

    def strain_gradients(self, u: Any) -> tuple[Any, Any]:
        """Derivatives (ne, 6) of [ε⁰, κ] along x and y of the element frames at the centres (module notes); Torch in,
        Torch out."""
        if not isinstance(u, torch.Tensor):
            gx, gy = self.strain_gradients(torch.from_numpy(np.array(u, float)))
            return gx.numpy(), gy.numpy()
        i, j, w, T, q, S = self._patches()
        ne, e = self.mesh.ne, self.strains(u)[:, 0, :6].reshape(-1, 2, 3)

        def slope(there: torch.Tensor, own: torch.Tensor) -> torch.Tensor:
            jump = w.reshape(len(i), 2, *([1] * (own.ndim - 1))) * (there - own[i])[:, None]
            return torch.zeros(ne, *jump.shape[1:], dtype=u.dtype).index_add(0, i, jump)

        first = slope(torch.einsum("pkl,pcl->pck", T, e[j]), e)                               # (ne, 2, 2, 3)
        g = first
        for _ in range(_BORDER):                                                # H: curvature of the field
            H = slope(torch.einsum("pab,pkl,pbcl->pack", q, T, g[j]), g)
            g = first - torch.einsum("eabc,ebcxk->eaxk", S, 0.5 * (H + H.transpose(1, 2)))
        return g[:, 0].reshape(ne, 6), g[:, 1].reshape(ne, 6)

    def shear_stresses(self, u: Any, places: Sequence[float] = (-1.0, 0.0, 1.0)) -> list[np.ndarray]:
        """For every section the transverse shear stresses [τ_xz, τ_yz] (its elements, plies, places, 2) in the axes of
        the laminate at the centres of the elements and the relative heights ``places`` of the plies: from equilibrium
        with the gradients of the strains, and with the shear resultants of the solution (module notes)."""
        u = np.asarray(u, float)
        gx, gy = self.strain_gradients(u)
        Q = self.resultants(u)[:, 0, 6:]
        return [np.asarray(s.shear_from_gradients(gx[on], gy[on], places, Q[on]))
                for s, on in ((s, self.section_of == k) for k, s in enumerate(self.sections))]

    # ------------------------------------------------------------------------------------------ mass, frequencies
    def _masses(self) -> np.ndarray:
        """(ne, 3) [∫ρ dz, ∫ρz dz, ∫ρz² dz]."""
        m = [s.mass for s in self.sections]
        if any(v is None for v in m):
            raise ValueError("a mass was asked for, but a ply has no density (rho)")
        return np.stack(m)[self.section_of]                                                               # type: ignore[arg-type]

    @property
    def mass(self) -> float:
        """Total mass."""
        return float((self._masses()[:, 0] * self.area).sum())

    def add_point_mass(self, nodes: Any, mass: float, inertia: Any = 0.0) -> None:
        """Mass of an object without stiffness, shared equally by ``nodes``: ``mass`` in every direction, ``inertia``
        (one number or three about the global axes) on their rotations. Part of the mass matrix, not of :attr:`mass`."""
        n = np.unique(np.asarray(nodes, np.int64))
        if not n.size or n.min() < 0 or n.max() >= self.mesh.nn or not mass >= 0.0:
            raise ValueError("a point mass needs existing nodes and a mass >= 0")
        for c in range(3):
            self.lumped[6 * n + c] += mass / n.size
            self.lumped[6 * n + 3 + c] += np.broadcast_to(np.asarray(inertia, float), (3,))[c] / n.size

    def _motion(self, pt: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        """u and φ at a point as matrices (ne, 3, 24)."""
        Nu, Np = np.zeros((self.mesh.ne, 3, 24)), np.zeros((self.mesh.ne, 3, 24))
        for i in range(4):
            Nu[:, :, 6 * i:6 * i + 3] = pt["N"][i] * np.eye(3)
            d = self.directors[:, i]                                           # φ = θ × d
            Np[:, 0, 6 * i + 4], Np[:, 0, 6 * i + 5] = pt["N"][i] * d[:, 2], -pt["N"][i] * d[:, 1]
            Np[:, 1, 6 * i + 3], Np[:, 1, 6 * i + 5] = -pt["N"][i] * d[:, 2], pt["N"][i] * d[:, 0]
            Np[:, 2, 6 * i + 3], Np[:, 2, 6 * i + 4] = pt["N"][i] * d[:, 1], -pt["N"][i] * d[:, 0]
        return Nu, Np

    def mass_matrix(self, rho: Any = 1.0, I: Any = None, points: bool = True) -> sp.csr_matrix:
        """Consistent mass (6 nn, 6 nn) with the rotary inertia of the sections; ``rho``: factor per element; ``I``
        (ne, 3): inertias [∫ρ, ∫ρz, ∫ρz²] instead of those of the sections; ``points``: with the point masses."""
        I = (self._masses() if I is None else np.asarray(I, float)) * self._factors(rho)[:, None]
        Me = np.zeros((self.mesh.ne, 24, 24))
        for k, pt in enumerate(self._pts):
            Nu, Np = self._motion(pt)
            w = self.dA[:, k, None, None]
            uu, up, pp = (np.einsum("eia,eib->eab", a, b) for a, b in ((Nu, Nu), (Nu, Np), (Np, Np)))
            Me += w * (I[:, 0, None, None] * uu + I[:, 1, None, None] * (up + up.transpose(0, 2, 1)) +
                       I[:, 2, None, None] * pp)
        M = self.assemble(Me)
        return (M + sp.diags(self.lumped)).tocsr() if points and self.lumped.any() else M

    def modes(self, k: int = 6, E: Any = 1.0, rho: Any = 1.0, C: Any = None,
              I: Any = None, N: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """The ``k`` lowest circular frequencies ω and their mass-normalised modes (6 nn, k); ``C`` and ``I``: sections
        and inertias of the elements instead of those of the object. ``N``: membrane resultants that act meanwhile
        (:meth:`geometric_matrix`), such as those of a hot shell between cold supports,
        ``resultants(u, dT0, dT1, "gauss")[..., :3]``. Where they have buckled the shell ω² is negative, and ω comes
        back with a minus: the motion grows as exp(|ω| t)."""
        K, fact = self.factorized(E, C)
        M = self.mass_matrix(rho, I)[self.free][:, self.free]
        M = ((M + M.T) * 0.5).tocsr()
        if N is None:
            lam, V = lowest_modes(K, M, lambda b: fact.solve(b).reshape(-1), k)
            lam = np.maximum(lam, 0.0)
        else:
            Kg = self.geometric_matrix(N)[self.free][:, self.free]
            lam, V = self._modes_under((K + (Kg + Kg.T) * 0.5).tocsr(), M, k, lambda: float(
                lowest_modes(K, M, lambda b: fact.solve(b).reshape(-1), 1)[0][0]))
        full = np.zeros((self.ndof, k))
        full[self.free] = V
        return np.sign(lam) * np.sqrt(np.abs(lam)), full

    def _modes_under(self, K: sp.csr_matrix, M: sp.csr_matrix, k: int, unit: Callable[[], float]
                     ) -> tuple[np.ndarray, np.ndarray]:
        """The lowest modes of a stiffness that may have negative eigenvalues: from a shift below all of them, found in
        steps of the lowest eigenvalue without the load (``unit``) that double."""
        shift = 0.0
        for i in range(40):
            f = Factorization((K + shift * M).tocsr(), "general", order=self._order, unknowns=self.free, min_size=1)
            if f.report.negative == 0:
                return lowest_modes(K, M, lambda b: f.solve(b).reshape(-1), k, sigma=-shift)      # noqa: B023
            shift = unit() if i == 0 else 2.0 * shift
        raise ValueError("no shift below the spectrum was found: are the membrane resultants in the right units?")

    def effective_masses(self, phi: Any, rho: Any = 1.0, I: Any = None) -> tuple[np.ndarray, float]:
        """(k, 3) effective masses of the modes ``phi`` for a motion of all supports along x, y and z, and the total
        mass with the point masses. Over all modes they add up to the total less what the supports carry directly."""
        M, p = self.mass_matrix(rho, I), np.asarray(phi, float).reshape(self.ndof, -1)
        r = np.zeros((self.ndof, 3))
        for c in range(3):
            r[c::6, c] = 1.0
        gamma = p.T @ (M @ r)
        return gamma ** 2 / np.einsum("ik,ik->k", p, M @ p)[:, None], float(r[:, 0] @ (M @ r[:, 0]))

    def base_motion(self, direction: Any, k: int = 12, zeta: Any = 0.02, C: Any = None, I: Any = None) -> BaseMotion:
        """The shell on supports that all move along ``direction`` (3,), from ``k`` modes with the damping ratio
        ``zeta`` (one or one per mode) and the static rest; ``C`` and ``I`` as for :meth:`modes`."""
        d = np.asarray(direction, float)
        w, phi = self.modes(k, C=C, I=I)
        r = np.tile(np.r_[d / np.linalg.norm(d), np.zeros(3)], self.mesh.nn)
        fact = self.factorized(1.0, C)[1]
        return base_motion(fact.solve, self.mass_matrix(1.0, I), r, self.free, w ** 2, phi[self.free], zeta)

    # ------------------------------------------------------------------------------------------ buckling
    def geometric_matrix(self, N: Any) -> sp.csr_matrix:
        """Stress stiffness ∫ N_αβ u,α·u,β dA of the membrane resultants N = [N_x, N_y, N_xy] in the frames of the
        elements: (3,), (ne, 3) or (ne, 4, 3) at the Gauss points."""
        N = np.asarray(N, float)
        N = N[:, None] if N.shape == (self.mesh.ne, 3) else N
        if N.shape not in ((3,), (self.mesh.ne, 1, 3), (self.mesh.ne, 4, 3)) or not np.isfinite(N).all():
            raise ValueError(f"membrane resultants must be finite numbers (3,), ({self.mesh.ne}, 3) or "
                             f"({self.mesh.ne}, 4, 3), got shape {N.shape}")
        N = np.broadcast_to(N, (self.mesh.ne, 4, 3))
        Kg = np.zeros((self.mesh.ne, 24, 24))
        for k, pt in enumerate(self._pts):
            g = pt["g"]
            s = np.stack([np.stack([N[:, k, 0], N[:, k, 2]], -1), np.stack([N[:, k, 2], N[:, k, 1]], -1)], 1)
            h = np.einsum("ean,eab,ebm->enm", g, s, g) * self.dA[:, k, None, None]
            for c in range(3):
                Kg[:, c::6, c::6] += h
        return self.assemble(Kg)

    def buckling(self, F: Any = None, k: int = 4, E: Any = 1.0, N: Any = None,
                 C: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """The ``k`` smallest positive factors at which the perfect elastic shell bifurcates, and their modes (6 nn, k),
        for the load ``F`` (6 nn,), or for a membrane state ``N`` found otherwise (:meth:`geometric_matrix`; e.g. the
        resultants of a restrained temperature change). ``C``: sections of the elements instead of those of the object.
        Fewer factors come back when the state has fewer: tension does not buckle."""
        if (F is None) == (N is None):
            raise ValueError("give either the load F or the membrane state N")
        K, fact = self.factorized(E, C)
        if N is None:
            e = np.asarray(self.strains(np.asarray(self.solve(E, F, C)), "gauss"))
            N = np.einsum("eij,eqj->eqi", self._sections(C)[:, :3], e) * self._factors(E)[:, None, None]
        Kg = self.geometric_matrix(N)[self.free][:, self.free]
        mu, Phi = largest_inverse_factors(K, ((Kg + Kg.T) * 0.5).tocsr(), lambda b: fact.solve(b).reshape(-1), k)
        keep = mu > 1e-12 * max(float(np.abs(mu).max()), 1e-300)
        full = np.zeros((self.ndof, int(keep.sum())))
        full[self.free] = Phi[:, keep]
        return 1.0 / mu[keep], full

    # ------------------------------------------------------------------------------------------ energies of shapes
    def _shape_values(self, phi: Any) -> np.ndarray:
        p = np.asarray(phi.detach() if isinstance(phi, torch.Tensor) else phi, float)
        p = p[:, None] if p.ndim == 1 else p
        if p.shape[0] != self.ndof:
            raise ValueError(f"shapes have {p.shape[0]} rows, the shell {self.ndof} degrees of freedom")
        return p[self.edof]                                                              # (ne, 24, k)

    def stiffness_form(self, C: torch.Tensor, phi: Any) -> torch.Tensor:
        """φᵀ K(C) φ (k,) of the shapes ``phi`` (6 nn, k) for sections ``C`` (ne, 8, 8), differentiable in C. With the
        two forms below it gives the derivatives of eigenvalues: those of the Rayleigh quotient of a fixed mode."""
        if self._more is not None:
            raise ValueError("membrane='enhanced' has no derivatives with respect to the sections")
        p = self._shape_values(phi)
        s = np.einsum("eqij,ejk->eqik", self.B, p)
        W = np.einsum("eqik,eqjk,eq->ekij", s, s, self.dA)
        d = np.einsum("eqk,eq->ek", np.einsum("eqj,ejk->eqk", self.Bd, p) ** 2, self.dA) * self.drill
        return torch.einsum("eij,ekij->k", C, torch.from_numpy(W)) + torch.einsum("e,ek->k", C[:, 2, 2],
                                                                                  torch.from_numpy(d))

    def mass_form(self, I: torch.Tensor, phi: Any) -> torch.Tensor:
        """φᵀ M(I) φ (k,) for inertias ``I`` (ne, 3), point masses included; differentiable in I."""
        p = self._shape_values(phi)
        V = np.zeros((self.mesh.ne, 3, p.shape[2]))
        for k, pt in enumerate(self._pts):
            u, r = (np.einsum("eia,eak->eik", m, p) for m in self._motion(pt))
            for a, v in enumerate(((u * u).sum(1), 2.0 * (u * r).sum(1), (r * r).sum(1))):
                V[:, a] += self.dA[:, k, None] * v
        full = np.asarray(phi.detach() if isinstance(phi, torch.Tensor) else phi, float).reshape(self.ndof, -1)
        return torch.einsum("ea,eak->k", I, torch.from_numpy(V)) + torch.from_numpy(self.lumped @ full ** 2)

    def geometric_form(self, N: torch.Tensor, phi: Any) -> torch.Tensor:
        """φᵀ K_g(N) φ (k,) for membrane resultants ``N`` (ne, 4, 3) at the Gauss points; differentiable in N."""
        p = self._shape_values(phi).reshape(self.mesh.ne, 4, 6, -1)[:, :, :3]                        # (ne, 4, 3, k)
        G = np.empty((self.mesh.ne, 4, 3, p.shape[3]))
        for q, pt in enumerate(self._pts):
            x, y = (np.einsum("en,enck->eck", pt["g"][:, a], p) for a in (0, 1))
            for a, v in enumerate(((x * x).sum(1), (y * y).sum(1), 2.0 * (x * y).sum(1))):
                G[:, q, a] = self.dA[:, q, None] * v
        return torch.einsum("eqa,eqak->k", N, torch.from_numpy(G))

    def boundary_edges(self, nodes: Any) -> np.ndarray:
        """Free edges between ``nodes`` (:func:`~toporlogy.fem.shell.boundary_edges`)."""
        return boundary_edges(self.mesh, nodes)
