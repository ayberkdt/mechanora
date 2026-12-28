"""Linear static elasticity and heat conduction on a general :class:`~toporlogy.fem.mesh.mesh.Mesh`.

``K u = f`` with essential conditions given as (DOF, value) pairs (:class:`Dirichlet`): nonzero values, one column
per load case, conflicting values on one DOF refused. The constrained DOFs are eliminated,
``K_ff u_f = f_f − K_fc u_c``; reactions ``r = K u − f`` at the constrained DOFs. DOFs that no cell touches are not
unknowns. Before the first factorisation the supports are checked: in every connected piece of the mesh the rigid
motions (2-D: 3, 3-D: 6; heat: the constant) restricted to the constrained DOFs must have full rank, else
:class:`~toporlogy.fem.mechanisms.MechanismError` names the piece and the number of free rigid motions. Internal
mechanisms that are not rigid motions of a piece are caught by the residual check of every solve.

``around=True`` makes the mesh half of the section of a body of revolution (:mod:`toporlogy.fem.mesh.kernels`): all
integrals go once around the axis x = 0, elasticity has four strains, and only the motion along y is one of a rigid
body.

Not supported here, refused with an error: multi-point constraints, periodicity and oblique (rotated) supports
(:meth:`ElasticProblem.constrain` raises :class:`UnsupportedBoundaryCondition`; the general linear constraint
transform ``u = T z + u0`` lives in :mod:`toporlogy.fem.mesh.constraints`, the grid physics has
``ConstrainedElasticity``), loads on interior facets, D that is not symmetric positive definite (ν = 0.5
with a displacement-only element: use :mod:`toporlogy.fem.mesh.mixed`).
"""
from __future__ import annotations

import functools
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.core.linear_elastic import NotPositiveDefiniteError, check_positive_definite
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.linear import Factorization, smallest_ordered
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.solid_shell import ThinCells
from toporlogy.solvers.ordering import MeshOrder

__all__ = ["Dirichlet", "UnsupportedBoundaryCondition", "Solution", "ElasticProblem", "HeatProblem",
           "rigid_modes", "stiffness_nullity"]

MANY_CELLS = 20_000
"""Up to here the points of all cells are kept from the start. In larger meshes they are kept if somebody asks for them,
and the matrix, stresses and their errors are worked out for so many cells at a time."""
PART = 1 << 23
"""Entries of element matrices that are held in the memory together (64 MB)."""


class UnsupportedBoundaryCondition(ValueError):
    """A boundary-condition kind or combination the general mesh does not implement."""

    code = "unsupported_bc"


class Dirichlet:
    """Essential conditions: DOFs and their values (n, n_cases).

    ``Dirichlet([(dofs, value), ...], n_cases=1)``: each value is a scalar, an (n,) array (one value per DOF), or
    (n, n_cases). A DOF listed twice must get the same value in every case, else ``ValueError``.
    """

    def __init__(self, pairs: Sequence[tuple[Any, Any]] = (), n_cases: int = 1) -> None:
        self.n_cases = int(n_cases)
        vals: dict[int, np.ndarray] = {}
        for dofs, value in pairs:
            d = np.asarray(dofs, np.int64).ravel()
            v = np.asarray(value, float)
            if v.ndim == 0:
                v = np.full((len(d), self.n_cases), float(v))
            elif v.ndim == 1:
                if len(v) != len(d):
                    raise ValueError(f"{len(v)} values for {len(d)} DOFs")
                v = np.repeat(v[:, None], self.n_cases, axis=1)
            elif v.shape != (len(d), self.n_cases):
                raise ValueError(f"values must be ({len(d)}, {self.n_cases}) for {self.n_cases} load case(s), "
                                 f"got {v.shape}")
            for k, dof in enumerate(d.tolist()):
                if dof in vals and not np.array_equal(vals[dof], v[k]):
                    raise ValueError(f"DOF {dof} is constrained twice with different values "
                                     f"({vals[dof].tolist()} and {v[k].tolist()})")
                vals[dof] = v[k]
        order = sorted(vals)
        self.dofs = np.array(order, np.int64)
        self.values = np.array([vals[k] for k in order], float).reshape(len(order), self.n_cases)

    @classmethod
    def fixed(cls, dofs: Any, n_cases: int = 1) -> Dirichlet:
        return cls([(dofs, 0.0)], n_cases)


@dataclass
class Solution:
    """u (ndof, n_cases), reactions (ndof, n_cases) nonzero only at constrained DOFs, the constrained DOFs."""

    u: np.ndarray
    reactions: np.ndarray
    constrained: np.ndarray


def rigid_modes(X: np.ndarray, ncomp: int) -> np.ndarray:
    """(n · ncomp, n_modes) rigid motions of nodes X (n, dim), node-major, coordinates centred and scaled to unit
    size: translations, then rotations (2-D: 1, 3-D: 3). ncomp = 1: the constant."""
    n, dim = X.shape
    if ncomp == 1:
        return np.ones((n, 1))
    Y = X - X.mean(axis=0)
    Y = Y / max(float(np.abs(Y).max()), 1e-300)
    cols = []
    for d in range(dim):
        c = np.zeros((n, dim))
        c[:, d] = 1.0
        cols.append(c.ravel())
    if dim == 2:
        cols.append(np.column_stack([-Y[:, 1], Y[:, 0]]).ravel())
    else:
        x, y, z = Y.T
        o = np.zeros(n)
        cols += [np.column_stack([o, -z, y]).ravel(), np.column_stack([z, o, -x]).ravel(),
                 np.column_stack([-y, x, o]).ravel()]
    return np.column_stack(cols)


def stiffness_nullity(K: np.ndarray, rtol: float = 1e-10) -> int:
    """Number of eigenvalues of a small dense symmetric K with |λ| ≤ rtol · max |λ| (oracle use only)."""
    w = np.linalg.eigvalsh(0.5 * (K + K.T))
    return int((np.abs(w) <= rtol * np.abs(w).max()).sum())


class _Linear:
    """Common machinery: element matrices, pattern, loads, support check, elimination and solve."""

    ncomp: int

    def __init__(self, mesh: Mesh, ncomp: int, thickness: float, degree: int | None, solver: str = "auto",
                 around: bool = False) -> None:
        self.mesh, self.around = mesh, bool(around)
        self.min_ordered = smallest_ordered(solver)
        self.order = MeshOrder(mesh.points, int(ncomp))
        self.ref = mesh.ref
        self.ncomp = int(ncomp)
        self.thickness = float(thickness)
        if not (np.isfinite(self.thickness) and self.thickness > 0.0):
            raise ValueError(f"thickness must be a finite positive number, got {thickness!r}")
        if mesh.dim == 3 and thickness != 1.0:
            raise ValueError("thickness applies to 2-D meshes only")
        if self.around and (mesh.dim != 2 or thickness != 1.0):
            raise ValueError("a body of revolution has a plane mesh and no thickness")
        if self.around:
            kn.check_beside_axis(mesh.cell_points())
        if degree is None:
            q = kn.cell_rule(self.ref, mesh.cell_points(), self.around)
            self.degree = q.degree if self.ref.bubble else kn.ring_degree(self.ref) if self.around else \
                kn.default_degree(self.ref, mesh.cell_points())
        else:
            self.degree = int(degree)
            q = rule(self.ref.cell, self.degree)
        self.rule = q
        self._geom: kn.Geometry | None = None
        for piece in self.pieces():                                           # refuses cells that are inside out
            g = self.at(q, piece)
            self._geom = g if piece is None else None
        self.ndof = mesh.n_nodes * self.ncomp
        self.active = (np.unique(mesh.cells)[:, None] * self.ncomp + np.arange(self.ncomp)).ravel()
        self._K: sp.csr_matrix | None = None
        self._fact: tuple[tuple[int, bytes], Factorization] | None = None
        self._version = 0
        self._checked: set[bytes] = set()
        self.n_factorizations = 0

    def pieces(self) -> list[Any]:
        """The numbers of the cells in pieces of ``MANY_CELLS``; [None], all at once, for a mesh no larger than one."""
        n = self.mesh.n_cells
        return [None] if n <= MANY_CELLS else [np.arange(s, min(s + MANY_CELLS, n)) for s in range(0, n, MANY_CELLS)]

    @property
    def geom(self) -> kn.Geometry:
        """The points of the rule for the stiffness in all cells (a kilobyte for a tetrahedron of ten nodes)."""
        if self._geom is None:
            self._geom = self.at(self.rule)
        return self._geom

    @functools.cached_property
    def cell_dofs(self) -> np.ndarray:
        """(cells, m) the unknowns of every cell."""
        return self.mesh.cell_dofs(self.ncomp)

    def dofs_of(self, cells: np.ndarray) -> np.ndarray:
        """The same for some cells."""
        c = self.mesh.cells[cells]
        return np.asarray((c[:, :, None] * self.ncomp + np.arange(self.ncomp)).reshape(len(c), -1))

    @functools.cached_property
    def pattern(self) -> Pattern:
        """The places of the entries of the matrix."""
        return Pattern(self.cell_dofs, (self.ndof, self.ndof))

    def at(self, q: QuadratureRule, cells: np.ndarray | None = None) -> kn.Geometry:
        """The points of a rule in the cells (default all), dV with the way around the axis of a body of revolution."""
        g = kn.geometry(self.ref, self.mesh.cell_points(cells), q, cells=cells)
        return kn.all_around(g) if self.around else g

    # ------------------------------------------------------------------ matrices
    def _element_matrices(self) -> np.ndarray:
        raise NotImplementedError

    def _element_parts(self) -> Iterator[np.ndarray]:
        """The element matrices in pieces of the size that large meshes can afford (one piece by default)."""
        yield self._element_matrices()

    @property
    def K(self) -> sp.csr_matrix:
        """Full global matrix (CSR)."""
        if self._K is None:
            self._K = self.pattern.assemble_parts(self._element_parts())
        return self._K

    def _invalidate(self) -> None:
        self.forget()
        self._version += 1

    def forget(self) -> None:
        """Free the matrix and its factors, which are made again when somebody asks for them."""
        self._K = None
        self._fact = None

    # ------------------------------------------------------------------ loads
    def _check_facets(self, facets: np.ndarray) -> np.ndarray:
        f = np.asarray(facets, np.int64).reshape(-1, 2)
        if len(f) and ((f[:, 0] < 0).any() or (f[:, 0] >= self.mesh.n_cells).any()
                       or (f[:, 1] < 0).any() or (f[:, 1] >= len(self.ref.facets)).any()):
            raise ValueError("facet (cell, local facet) out of range")
        inner = ~self.mesh.is_boundary(f)
        if inner.any():
            raise UnsupportedBoundaryCondition(f"{int(inner.sum())} facet(s) are not on the boundary (a load on an "
                                               f"interior facet), first: {f[inner][:5].tolist()}")
        return f

    def facet_geometry(self, facets: np.ndarray, degree: int | None = None, flat: bool = False
                       ) -> tuple[kn.FacetGeometry, np.ndarray]:
        """Points, normals and areas of facets, and the facets as (nf, 2). ``flat``: of a body of revolution the lengths
        in the section instead of the areas."""
        f = self._check_facets(facets)
        fref = get(self.ref.facet_element)
        Xf = self.mesh.points[self.mesh.facet_nodes(f)]
        cen = self.mesh.cell_centroids()[f[:, 0]]
        deg = (2 * fref.degree + 2) if degree is None else int(degree)
        fg = kn.facet_geometry(fref, Xf, cen, deg)
        return kn.facets_all_around(fg) if self.around and not flat else fg, f

    def facet_dofs(self, facets: np.ndarray) -> np.ndarray:
        nodes = self.mesh.facet_nodes(facets)
        return (self.ncomp * nodes[:, :, None] + np.arange(self.ncomp)).reshape(len(nodes), -1)

    def body_force(self, b: Any, degree: int | None = None) -> np.ndarray:
        """Consistent global load of a body force b (vector per unit volume; constant or callable of x)."""
        g = self.geom if degree is None else self.at(rule(self.ref.cell, degree))
        fe = kn.body_load(g, b, self.ncomp, self.thickness)
        return assemble_vector(self.ndof, self.cell_dofs, fe)

    # ------------------------------------------------------------------ supports and solve
    def _check_supports(self, constrained: np.ndarray) -> None:
        key = constrained.tobytes()
        if key in self._checked:
            return
        n, lab = self.mesh.components()
        cmask = np.zeros(self.ndof, bool)
        cmask[constrained] = True
        problems = []
        for c in range(n):
            nodes = np.unique(self.mesh.cells[lab == c])
            R = rigid_modes(self.mesh.points[nodes], self.ncomp)
            R = R[:, 1:2] if self.around and self.ncomp == 2 else R
            dofs = (self.ncomp * nodes[:, None] + np.arange(self.ncomp)).ravel()
            Rc = R[cmask[dofs]]
            rank = 0 if not len(Rc) else int((np.linalg.svd(Rc, compute_uv=False) > 1e-8).sum())
            if rank < R.shape[1]:
                problems.append((c, R.shape[1] - rank, len(nodes)))
        if problems:
            txt = "; ".join(f"piece {c} ({nn} nodes): {m} free rigid motion(s)" for c, m, nn in problems)
            raise MechanismError(f"the essential conditions leave rigid motions, the system is singular: {txt}")
        self._checked.add(key)

    def solve(self, f: np.ndarray, bc: Dirichlet | None = None) -> Solution:
        """Solve for load(s) f (ndof,) or (ndof, n_cases) with essential conditions ``bc``."""
        F = np.asarray(f, float)
        F = F[:, None] if F.ndim == 1 else F
        if F.shape[0] != self.ndof:
            raise ValueError(f"load must have {self.ndof} rows, got {F.shape[0]}")
        bc = Dirichlet((), F.shape[1]) if bc is None else bc
        if bc.n_cases not in (1, F.shape[1]):
            raise ValueError(f"the Dirichlet values have {bc.n_cases} load case(s), the load {F.shape[1]}")
        c = bc.dofs
        if len(c) and (c.min() < 0 or c.max() >= self.ndof):
            raise ValueError("constrained DOF out of range")
        if not np.isin(c, self.active).all():
            raise ValueError("a constrained DOF belongs to no cell")
        self._check_supports(c)
        free = np.setdiff1d(self.active, c)
        K = self.K
        key = (self._version, c.tobytes())
        if self._fact is None or self._fact[0] != key:
            self._fact = (key, self.factorize(K, free))
            self.n_factorizations += 1
        fact = self._fact[1]
        Uc = np.broadcast_to(bc.values, (len(c), F.shape[1]))
        rhs = F[free] - K[free][:, c] @ Uc
        U = np.zeros_like(F)
        U[c] = Uc
        U[free] = fact.solve(rhs).reshape(rhs.shape)
        R = np.zeros_like(F)
        R[c] = (K[c] @ U) - F[c]
        return Solution(U, R, c)

    def factorize(self, K: sp.csr_matrix, free: np.ndarray) -> Factorization:
        """Factorisation of the block of the global SPD matrix ``K`` on the DOFs ``free``."""
        return Factorization(K[free][:, free], "spd", order=self.order, unknowns=free, min_size=self.min_ordered)

    def factorization(self) -> Factorization | None:
        return None if self._fact is None else self._fact[1]

    def element_values(self, u: np.ndarray) -> np.ndarray:
        """(ne, n_nodes, ncomp) nodal values of a global vector (one load case)."""
        return np.asarray(u, float).reshape(-1, self.ncomp)[self.mesh.cells]


class ElasticProblem(_Linear):
    """Linear static elasticity on a general mesh.

    Parameters
    ----------
    mesh : Mesh
    D : array
        Physical elasticity (Voigt, engineering shear): (k, k) or one per cell (n_cells, k, k); k = 3 in 2-D (plane
        stress or plane strain as the caller builds it, e.g.
        :func:`toporlogy.core.linear_elastic.isotropic_plane_strain`), 6 in 3-D, 4 for a body of revolution (xx, yy, zz,
        xy with z around the axis). Must be symmetric positive definite.
    thickness : float
        2-D only.
    degree : int, optional
        Quadrature degree (default: exact for Bᵀ D B on affine simplices / parallelograms).
    solver : {"auto", "dissection", "own"}
        Direct solver (:data:`toporlogy.fem.mesh.linear.SOLVERS`).
    volume : array, optional
        For each cell the degree (0 or 1) of the polynomial that its change of volume is reduced to, −1 for a cell that
        stays as it is (:func:`toporlogy.fem.mesh.kernels.soft_strains`): for material that hardly changes its volume.
        Not for plane stress. In plane strain the strain across the plane stays zero, and what the change of volume
        loses is shared by the two others.
    thin : array, optional
        For each H8 cell the direction (0, 1, 2) of the reference cell that is the thickness of a plate or shell, −1 for
        an ordinary cell (:mod:`toporlogy.fem.mesh.solid_shell`).
    """

    def __init__(self, mesh: Mesh, D: np.ndarray, thickness: float = 1.0, degree: int | None = None,
                 solver: str = "auto", around: bool = False, volume: np.ndarray | None = None,
                 thin: np.ndarray | None = None) -> None:
        super().__init__(mesh, mesh.dim, thickness, degree, solver, around)
        self.thin = None if thin is None or np.max(thin) < 0 else np.array(thin, np.int64)
        if self.thin is not None and (mesh.element != "H8" or self.thin.shape != (mesh.n_cells,) or self.thin.max() > 2
                                      or volume is not None and (np.asarray(volume)[self.thin >= 0] >= 0).any()):
            raise ValueError(f"thin: for each of the {mesh.n_cells} cells, which are H8, -1 or a direction 0, 1 or 2, "
                             "and no reduced change of volume in the same cell")
        self.k = 4 if self.around else 3 if mesh.dim == 2 else 6
        self.volume = None if volume is None or np.max(volume) < 0 else np.array(volume, np.int64)
        if self.volume is not None and (self.volume.shape != (mesh.n_cells,) or self.volume.max() > mesh.ref.degree - 1
                                        or self.volume.min() < -1):
            raise ValueError(f"volume: for each of the {mesh.n_cells} cells -1 or a degree up to {mesh.ref.degree - 1}")
        self.set_D(D)

    def set_D(self, D: np.ndarray) -> None:
        """New elasticity (same pattern; the factorisation is dropped)."""
        D = np.asarray(D, float)
        if D.shape not in ((self.k, self.k), (self.mesh.n_cells, self.k, self.k)):
            raise ValueError(f"D must be ({self.k}, {self.k}) or ({self.mesh.n_cells}, {self.k}, {self.k}), "
                             f"got {D.shape}")
        Ds = D.reshape(-1, self.k, self.k)
        for i in np.unique(Ds.reshape(len(Ds), -1), axis=0, return_index=True)[1]:
            try:
                check_positive_definite(Ds[i], "stiffness", "D")
            except NotPositiveDefiniteError as e:
                raise ValueError(f"D must be positive definite ({e}); a nearly incompressible or incompressible "
                                 "material needs the mixed u-p formulation (toporlogy.fem.mesh.mixed)") from None
        self.D = D
        if self.thin is not None:
            on = np.flatnonzero(self.thin >= 0)
            self._row = np.full(self.mesh.n_cells, -1)                                           # its number among them
            self._row[on] = np.arange(len(on))
            self.thin_cells = ThinCells(self.mesh.cell_points(on), D if D.ndim == 2 else D[on], self.rule,
                                        self.thin[on])
        self._invalidate()

    def _thin(self, cells: Any) -> tuple[np.ndarray, np.ndarray]:
        """Which of ``cells`` are thin, and their numbers among the thin ones."""
        row = np.zeros(0, int) if self.thin is None else self._row[cells]
        pick = np.flatnonzero(row >= 0)
        return pick, row[pick]

    def free_strain(self, e0: np.ndarray, g: kn.Geometry, cells: Any = slice(None)) -> np.ndarray:
        """The strain that takes no stress at the points of ``g`` in ``cells`` if the material alone would strain freely
        by ``e0`` there: more than that in thin cells, which move by themselves (:class:`ThinCells`). ``e0`` has the
        points of the stiffness rule in ``g.x`` or is linear in the cell."""
        pick, row = self._thin(cells)
        if not len(pick):
            return e0
        own = e0[pick] if len(g.rule.points) == len(self.rule.points) and np.array_equal(
            g.rule.points, self.rule.points) else np.einsum("qp,cpk->cqk", self._at_own(g.rule.points), e0[pick])
        out = np.array(e0)
        out[pick] += self.thin_cells.free(own, row, g.rule.points)
        return out

    def _at_own(self, x: np.ndarray) -> np.ndarray:
        """(own points, points ``x``): a linear function of the cell at the points of the stiffness from its values at
        ``x``."""
        def f(q: np.ndarray) -> np.ndarray:
            return np.column_stack([np.ones(len(q)), q])
        return np.asarray(f(np.asarray(self.rule.points)) @ np.linalg.pinv(f(np.asarray(x))))

    def strain_matrix(self, g: kn.Geometry, cells: Any = slice(None)) -> np.ndarray:
        """B (ne, nq, k, n_nodes · dim) at the points of ``g`` in ``cells``."""
        B = kn.ring_strain_matrix(g) if self.around else kn.strain_matrix(g.dNdx)
        pick, degree, own = self._soft(cells)
        if own is not None:
            there = kn.ring_strain_matrix(own) if self.around else kn.strain_matrix(own.dNdx)
            B[pick] = kn.soft_strains(there, own, degree, self._shared, kn.part_of(g, pick), B[pick])
        flat, row = self._thin(cells)
        if len(flat):
            B[flat] = self.thin_cells.matrix(g.rule.points, row)
        return B

    def prestress(self, s: np.ndarray, w: np.ndarray, cells: slice) -> np.ndarray:
        """Element matrices of what the stresses ``s`` (cells, points of the stiffness, Voigt) add to it; ``w``: the
        volumes, with the thickness."""
        k = kn.prestress_stiffness(self.geom.dNdx[cells], s, w)
        flat, row = self._thin(cells)
        if len(flat):
            k[flat] = self.thin_cells.prestress(s[flat], row)
        return k

    @property
    def _shared(self) -> int:
        """Normal strains that the change of volume is made of."""
        return 2 if self.k == 3 else 3

    def _soft(self, cells: Any) -> tuple[np.ndarray, np.ndarray, kn.Geometry | None]:
        """Which of ``cells`` have a reduced change of volume, its degrees and the points that it is fitted at."""
        if self.volume is None:
            return np.zeros(0, int), np.zeros(0, int), None
        degree = self.volume[cells]
        pick = np.flatnonzero(degree >= 0)
        return pick, degree[pick], kn.part_of(kn.part_of(self.geom, cells), pick) if len(pick) else None

    def strain_of(self, g: kn.Geometry, ue: np.ndarray, cells: Any = slice(None)) -> np.ndarray:
        """Voigt strain (ne, nq, k) at the points of ``g`` for displacements ``ue`` (ne, n_nodes, dim) of the nodes of
        ``cells``."""
        def at(g: kn.Geometry, ue: np.ndarray) -> np.ndarray:
            return self._strain(np.swapaxes(ue, 1, 2)[:, None] @ g.dNdx, g.N @ ue, g.x)
        e = at(g, ue)
        pick, degree, own = self._soft(cells)
        if own is not None:
            e[pick] = kn.soft_strains(at(own, ue[pick])[..., None], own, degree, self._shared, kn.part_of(g, pick),
                                      e[pick][..., None])[..., 0]
        flat, row = self._thin(cells)
        if len(flat):
            e[flat] = np.einsum("cpkj,cj->cpk", self.thin_cells.matrix(g.rule.points, row),
                                ue[flat].reshape(len(flat), -1))
        return e

    def _strain(self, G: np.ndarray, u: np.ndarray, x: np.ndarray) -> np.ndarray:
        """Voigt strain of the gradient ``G``; a body of revolution needs ``u`` and the place ``x`` as well."""
        e = _voigt(G)
        if not self.around:
            return e
        r = x[..., 0]
        far = r > 1e-9 * np.abs(self.mesh.points[:, 0]).max()
        hoop = np.where(far, u[..., 0] / np.where(far, r, 1.0), G[..., 0, 0])
        return np.stack([e[..., 0], e[..., 1], hoop, e[..., 2]], axis=-1)

    def _element_matrices(self) -> np.ndarray:
        return kn.stiffness(self.geom, self.D, self.thickness, self.strain_matrix(self.geom))

    def _element_parts(self) -> Iterator[np.ndarray]:
        m = self.cell_dofs.shape[1]
        step = max(1, PART // (m * m))
        for s in range(0, self.mesh.n_cells, step):
            part = slice(s, s + step)
            D = self.D if self.D.ndim == 2 else self.D[part]
            g = kn.part_of(self._geom, part) if self._geom is not None else self.at(
                self.rule, np.arange(s, min(s + step, self.mesh.n_cells)))
            yield kn.stiffness(g, D, self.thickness, self.strain_matrix(g, part))

    def element_stiffness(self) -> np.ndarray:
        return self._element_matrices()

    def stiffness_of(self, cells: np.ndarray) -> sp.csr_matrix:
        """Full matrix of the cells of the mask ``cells`` (n_cells,) alone."""
        def parts() -> Iterator[np.ndarray]:
            first = 0
            for Ke in self._element_parts():
                yield Ke * cells[first:first + len(Ke), None, None]
                first += len(Ke)
        return self.pattern.assemble_parts(parts())

    def traction(self, facets: np.ndarray, t: Any, degree: int | None = None) -> np.ndarray:
        """Consistent global load of a traction vector t (force per area; constant or callable of x)."""
        fg, f = self.facet_geometry(facets, degree)
        return assemble_vector(self.ndof, self.facet_dofs(f), kn.facet_load(fg, traction=t, thickness=self.thickness))

    def pressure(self, facets: np.ndarray, p: Any, degree: int | None = None) -> np.ndarray:
        """Consistent global load of a pressure p (t = −p n, n the outward normal)."""
        fg, f = self.facet_geometry(facets, degree)
        return assemble_vector(self.ndof, self.facet_dofs(f), kn.facet_load(fg, pressure=p, thickness=self.thickness))

    def constrain(self, kind: str, *args: Any, **kwargs: Any) -> None:
        """Always raises: this class knows values of single unknowns only, and says who knows the rest."""
        raise UnsupportedBoundaryCondition(f"{kind!r} constraints are not implemented in this class (only Dirichlet "
                                           "DOF values). Rollers on any face, springs, ties, cyclic faces, remote "
                                           "points and bolts: toporlogy.fem.mesh.model.ElasticModel; multi-point and "
                                           "periodic constraints as equations: toporlogy.fem.mesh.constraints")

    def mass(self, rho: float | np.ndarray = 1.0, lumped: bool = False, degree: int | None = None) -> sp.csr_matrix:
        """Global consistent (or HRZ-lumped, diagonal) mass matrix. ``degree`` of the rule: exact in straight cells if
        it is not given."""
        g = self.at(rule(self.ref.cell, 2 * self.ref.highest + self.around if degree is None else degree))
        if lumped:
            M = kn.mass(g, rho, self.ncomp, self.thickness)
            return sp.diags(assemble_vector(self.ndof, self.cell_dofs, kn.lumped_mass_hrz(M))).tocsr()
        r = np.broadcast_to(np.asarray(rho, float), (self.mesh.n_cells,))
        step = max(1, PART // self.cell_dofs.shape[1] ** 2)
        parts = (slice(s, s + step) for s in range(0, self.mesh.n_cells, step))
        return self.pattern.assemble_parts(kn.mass(kn.part_of(g, p), r[p], self.ncomp, self.thickness) for p in parts)

    def strain(self, u: np.ndarray, degree: int | None = None) -> tuple[np.ndarray, kn.Geometry]:
        """Voigt strain (ne, nq, k) at the points of a rule (default the stiffness rule) and that geometry."""
        g = self.geom if degree is None else self.at(rule(self.ref.cell, degree))
        B = self.strain_matrix(g)
        ue = np.asarray(u, float)[self.cell_dofs]
        return np.einsum("eqkj,ej->eqk", B, ue), g

    def stress(self, u: np.ndarray, degree: int | None = None) -> np.ndarray:
        """Voigt stress (ne, nq, k) = D ε at the rule points."""
        eps, _ = self.strain(u, degree)
        D = np.broadcast_to(self.D, (self.mesh.n_cells, self.k, self.k))
        return np.einsum("ekl,eql->eqk", D, eps)

    def errors(self, u: np.ndarray, exact: Any, exact_grad: Any, degree: int | None = None,
               chunk_points: int = 400_000) -> dict[str, float]:
        """Relative L2 and energy errors against an exact field: ``exact(x (n, dim)) -> (n, dim)``,
        ``exact_grad(x) -> (n, dim, dim)`` with [i, j] = ∂u_i/∂x_j. Rule degree default 2 · degree + 4; cells are
        processed in chunks of about ``chunk_points`` quadrature points."""
        deg = 2 * self.ref.degree + 4 if degree is None else int(degree)
        q = rule(self.ref.cell, deg)
        dim = self.mesh.dim
        ue_all = self.element_values(u)
        D_all = np.broadcast_to(self.D, (self.mesh.n_cells, self.k, self.k))
        acc = np.zeros(4)                                     # ∫|e|², ∫|u|², ∫ε_e:C:ε_e, ∫ε:C:ε
        step = max(1, chunk_points // len(q.weights))
        for s0 in range(0, self.mesh.n_cells, step):
            cells = np.arange(s0, min(s0 + step, self.mesh.n_cells))
            g = self.at(q, cells)
            ne, nq, _ = g.x.shape
            X = g.x.reshape(-1, dim)
            ue = ue_all[cells]
            uh = np.einsum("qn,eni->eqi", g.N, ue)
            Gh = kn.gradients(g, ue)
            ux = np.asarray(exact(X)).reshape(ne, nq, dim)
            Gx = np.asarray(exact_grad(X)).reshape(ne, nq, dim, dim)
            w = g.dV * (self.thickness if dim == 2 else 1.0)
            D = D_all[cells]
            de, ex = self._strain(Gh - Gx, uh - ux, g.x), self._strain(Gx, ux, g.x)
            acc += [np.einsum("eqi,eq->", (uh - ux) ** 2, w), np.einsum("eqi,eq->", ux ** 2, w),
                    np.einsum("eqk,ekl,eql,eq->", de, D, de, w), np.einsum("eqk,ekl,eql,eq->", ex, D, ex, w)]
        return {"l2": float(np.sqrt(acc[0] / acc[1])), "energy": float(np.sqrt(acc[2] / acc[3]))}


def _voigt(G: np.ndarray) -> np.ndarray:
    """Engineering Voigt strain of displacement gradients (..., dim, dim)."""
    if G.shape[-1] == 2:
        return np.stack([G[..., 0, 0], G[..., 1, 1], G[..., 0, 1] + G[..., 1, 0]], axis=-1)
    return np.stack([G[..., 0, 0], G[..., 1, 1], G[..., 2, 2], G[..., 1, 2] + G[..., 2, 1],
                     G[..., 0, 2] + G[..., 2, 0], G[..., 0, 1] + G[..., 1, 0]], axis=-1)


class HeatProblem(_Linear):
    """Steady heat conduction ``−∇·(κ∇T) = s`` with Dirichlet temperatures and Robin (convection) facets.

    κ: scalar, one per cell, or a tensor (dim, dim) / (n_cells, dim, dim). Robin facets add ``h ∫ T v dS`` to K and
    ``h T∞ ∫ v dS`` to the load (:meth:`robin`).
    """

    def __init__(self, mesh: Mesh, kappa: Any = 1.0, thickness: float = 1.0, degree: int | None = None,
                 solver: str = "auto", around: bool = False) -> None:
        super().__init__(mesh, 1, thickness, degree, solver, around)
        self.kappa = kappa
        self._robin: list[tuple[np.ndarray, np.ndarray]] = []
        self._bonds: list[sp.csr_matrix] = []

    def _element_matrices(self) -> np.ndarray:
        return kn.conduction(self.geom, self.kappa, self.thickness)

    @property
    def K(self) -> sp.csr_matrix:
        if self._K is None:
            K = self.pattern.assemble(self._element_matrices())
            for dofs, Kf in self._robin:
                K = K + Pattern(dofs, (self.ndof, self.ndof)).assemble(Kf)
            for B in self._bonds:
                K = K + B
            self._K = sp.csr_matrix(K)
        return self._K

    def bond(self, matrix: sp.csr_matrix) -> None:
        """Add a symmetric (n_nodes, n_nodes) matrix of heat that passes between nodes, with rows that add up to 0."""
        self._bonds.append(sp.csr_matrix(matrix))
        self._invalidate()
        self._checked.clear()

    def capacity(self, rho_cp: float | np.ndarray = 1.0, lumped: bool = False) -> sp.csr_matrix:
        """Global consistent (or HRZ-lumped, diagonal) heat-capacity matrix ``∫ ρ c_p N Nᵀ dV`` (ρ c_p scalar or one
        per cell, J / (m³ K); thickness included in 2-D). ``Σ_ij C_ij = ∫ ρ c_p dV``."""
        g = self.at(rule(self.ref.cell, 2 * self.ref.highest + self.around))
        C = kn.mass(g, rho_cp, 1, self.thickness)
        if lumped:
            return sp.diags(assemble_vector(self.ndof, self.cell_dofs, kn.lumped_mass_hrz(C))).tocsr()
        return self.pattern.assemble(C)

    def robin(self, facets: np.ndarray, h: float, T_inf: float) -> np.ndarray:
        """Add the convection term h ∫ T v dS on ``facets`` to K (h > 0); returns its load h T∞ ∫ v dS."""
        if not h > 0:
            raise ValueError("Robin coefficient h > 0 is required")
        fg, f = self.facet_geometry(facets)
        dofs = self.facet_dofs(f)
        self._robin.append((dofs, kn.facet_mass(fg, h, self.thickness)))
        self._robin_cells = np.union1d(getattr(self, "_robin_cells", np.zeros(0, np.int64)), f[:, 0])
        self._invalidate()
        self._checked.clear()
        fe = kn.facet_load(fg, traction=h * T_inf, ncomp=1, thickness=self.thickness)
        return assemble_vector(self.ndof, dofs, fe)

    def flux(self, facets: np.ndarray, q: Any) -> np.ndarray:
        """Load of a prescribed inward heat flux q (per area) on ``facets``."""
        fg, f = self.facet_geometry(facets)
        fe = kn.facet_load(fg, traction=q, ncomp=1, thickness=self.thickness)
        return assemble_vector(self.ndof, self.facet_dofs(f), fe)

    def _check_supports(self, constrained: np.ndarray) -> None:
        """Every connected piece needs a Dirichlet temperature or a convection facet (else T is free up to a
        constant)."""
        n, lab = self.mesh.components()
        if self._bonds:                                                        # pieces that heat passes between are one
            piece = np.full(self.mesh.n_nodes, -1)
            piece[self.mesh.cells.ravel()] = np.repeat(lab, self.mesh.cells.shape[1])
            pairs = sp.coo_matrix(sum(abs(B) for B in self._bonds))
            links = sp.coo_matrix((np.ones(pairs.nnz), (piece[pairs.row], piece[pairs.col])), shape=(n, n))
            n, together = connected_components(links, directed=False)
            lab = together[lab]
        held = np.zeros(n, bool)
        if len(constrained):
            node_piece = np.full(self.mesh.n_nodes, -1)
            node_piece[self.mesh.cells.ravel()] = np.repeat(lab, self.mesh.cells.shape[1])
            held[np.unique(node_piece[constrained])] = True
        rc = getattr(self, "_robin_cells", np.zeros(0, np.int64))
        held[np.unique(lab[rc])] = True
        if not held.all():
            raise MechanismError(f"pieces {np.flatnonzero(~held).tolist()} have neither a Dirichlet temperature nor "
                                 "a convection facet: the temperature is free up to a constant")
