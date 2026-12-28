"""A linear elastic model on a general mesh: materials per region, supports, connections and loads on named parts of the
boundary, static solution with a balance of forces, natural frequencies.

>>> m = ElasticModel(mesh, Elastic(E=210e3, nu=0.3))
>>> m.fix("left").pressure("bore", 12.0)
>>> r = m.solve()
>>> r.displacement(), r.reaction("left"), r.balance()

**Where.** ``where`` is the name of a facet set or node set of the mesh, an array of nodes or of (cell, facet) pairs,
or a function of the points (n, dim) that says yes or no.

**Supports.** :meth:`~ElasticModel.fix` components of the displacement (with a value: a prescribed displacement),
:meth:`~ElasticModel.roller` the displacement normal to a face, also on oblique and curved faces,
:meth:`~ElasticModel.springs` an elastic foundation per area.

**Connections.** :meth:`~ElasticModel.remote` ties a face to a reference point that has displacements and rotations of
its own: rigidly, or on the average, so that the face can deform. :meth:`~ElasticModel.tie` glues faces whose meshes
do not fit. :meth:`~ElasticModel.cyclic` makes a sector out of a ring. :meth:`~ElasticModel.pretension` tightens a
bolt that was cut with :func:`cut_open`.

**Loads** belong to a load case (``case="load"`` unless given). Total forces and moments on a face are spread as the
traction t = a + b × (x − c) with exactly that resultant.

**Bodies of revolution.** With ``plane="axisymmetric"`` the mesh is half of a section: x is the distance from the axis
x = 0 and y runs along it. Stresses are (xx, yy, zz, xy) with z around the axis. Forces, reactions, masses and energies
are those of the whole turn, and forces have a resultant along the axis only. Points on the axis stay there. Loads,
supports and modes that are not the same all the way around do not fit into such a model; it does not find them.

**How it is solved.** The conditions are linear equations C u = d. They are eliminated
(:mod:`toporlogy.fem.mesh.constraints`) and leave a symmetric positive definite system. What the supports carry comes
from the multipliers of the equations, so that every support has its own reaction, also where two of them meet. The
sum of loads and reactions is checked after every solution.

A piece of the model that can still move as a rigid body is refused before the solution, and the message says which
piece and how it can move.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator
from scipy.spatial import cKDTree

from toporlogy.core.digest import digest
from toporlogy.fem.elements import D_iso, D_plane_strain, D_plane_stress
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.matrix_free import CellStiffness, why_not
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.mortar import arms_over, mortar_pairs, mortar_weights, nearest_on_facets
from toporlogy.fem.mesh.iterative import modes_with_multigrid, solve_with_multigrid, solve_without_matrix
from toporlogy.fem.mesh.problem import ElasticProblem, rigid_modes
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.solid_shell import wall_axis
from toporlogy.fem.mesh.directions import turned_stiffness, turned_strain
from toporlogy.fem.structure import Unknowns, resultant
from toporlogy.solvers.amg import IterationError
from toporlogy.solvers.linear_system import common_report

__all__ = ["DILATATIONS", "PLANES", "Act", "Elastic", "ElasticModel", "ModelError", "ModelSolution", "OnMesh",
           "cut_open", "interface_facets"]

PLANES = ("stress", "strain", "axisymmetric")
"""What a plane mesh stands for."""
DILATATIONS = ("auto", "full", "projected")
"""What cells do with their change of volume: auto, as their material needs it; full, nothing; projected, all."""
Where = str | np.ndarray | Sequence[int] | Callable[[np.ndarray], np.ndarray]


class ModelError(ValueError):
    """The model is not complete or contradicts itself; the message says what and where."""

    code = "model"


@dataclass(frozen=True)
class Elastic:
    """Material: isotropic with ``E`` and ``nu``, or any ``D`` (Voigt matrix of the model's dimension; in plane stress
    or plane strain already reduced; of a body of revolution (4, 4) for xx, yy, zz, xy with z around the axis). ``rho``
    density, ``alpha`` thermal expansion (a number, or one per normal strain)."""

    E: float = 1.0
    nu: float = 0.3
    rho: float = 0.0
    alpha: float | tuple[float, ...] = 0.0
    D: Any = None

    def matrix(self, dim: int, plane: str) -> np.ndarray:
        if self.D is not None:
            return np.asarray(self.D, float)
        if not self.E > 0.0:
            raise ModelError(f"E must be positive, got {self.E!r}")
        if plane == "axisymmetric":
            return np.asarray(self.E * D_iso(self.nu)[np.ix_([0, 1, 2, 5], [0, 1, 2, 5])])
        unit = D_iso(self.nu) if dim == 3 else D_plane_strain(self.nu) if plane == "strain" else D_plane_stress(self.nu)
        return np.asarray(self.E * unit)

    def expansion(self, dim: int, plane: str) -> np.ndarray:
        """Free thermal strain per degree, Voigt. Plane strain: the part that the plane feels, (1 + ν) α."""
        if plane == "axisymmetric":
            return np.append(np.broadcast_to(np.asarray(self.alpha, float), (3,)), 0.0)
        a = np.broadcast_to(np.asarray(self.alpha, float), (dim,)) * (1.0 + self.nu if dim == 2 and plane == "strain"
                                                                      and self.D is None else 1.0)
        return np.concatenate([a, np.zeros(1 if dim == 2 else 3)])


@dataclass
class _Row:
    """One group of equations: ``C`` (m, n), right-hand sides per case, and what it is."""

    C: sp.csr_matrix
    d: dict[str, np.ndarray]
    label: str
    support: bool
    slaves: np.ndarray | None = None                                    # of a tie: the unknown that each equation gives


@dataclass(frozen=True)
class _Pair:
    """Two faces that may touch, or a face and a rigid plane (:mod:`toporlogy.fem.mesh.touching`): at every node of the
    slave its place, normal, tangents (n, dim − 1, dim) and area, the gap at the start, the relative motion as weights
    (n, n_nodes) of the displacements of all nodes, and ``means`` (n, n) that smooth a pressure. ``at``: the same pair
    with the nodes at other places, for faces that slide far."""

    name: str
    nodes: np.ndarray
    places: np.ndarray
    normals: np.ndarray
    tangents: np.ndarray
    area: np.ndarray
    gap: np.ndarray
    relative: sp.csr_matrix
    mu: float
    means: sp.csr_matrix
    at: Callable[[np.ndarray], _Pair] | None = None


@dataclass
class _Point:
    """A reference point: its place, the first of its unknowns (dim displacements, then 1 or 3 rotations)."""

    at: np.ndarray
    first: int


@dataclass(frozen=True)
class Act:
    """A support or a load as it was asked for: ``kind`` (the method of the model), the ``nodes`` it is put on (None:
    the whole part), its ``facets`` and ``value``, its ``case`` and the load ``vector`` that was made of it (None for a
    support). Another program can make its own of it (:mod:`toporlogy.execution.calculix`)."""

    kind: str
    nodes: np.ndarray | None = None
    facets: np.ndarray | None = None
    value: Any = None
    case: str | None = None
    vector: np.ndarray | None = None


# unknowns above which "auto" takes the iterative solver (measured: docs/foundations/prereg/GA6_multigrid.md)
_ITERATE_2D, _ITERATE_3D = 600_000, 100_000


class OnMesh:
    """Faces and nodes of ``mesh`` by a name, by a function of the points, or as numbers. ``drawn``: the same mesh
    before its nodes were moved a little (a deviation from the drawn shape); places are looked up there."""

    mesh: Mesh
    drawn: Mesh | None = None

    @property
    def places(self) -> Mesh:
        """The mesh on which places are looked up."""
        return self.mesh if self.drawn is None else self.drawn

    def facets(self, where: Where) -> np.ndarray:
        """(cell, facet) pairs on the boundary."""
        m = self.places
        if isinstance(where, str):
            if where in m.facet_sets:
                f = m.facet_sets[where]
            elif where in m.node_sets:
                raise ModelError(f"{where!r} is a set of nodes without faces; this condition needs a face")
            else:
                raise ModelError(f"no face {where!r}; the mesh has {', '.join(sorted(m.facet_sets)) or 'none'}")
        elif callable(where):
            f = m.facets_where(where)
        else:
            f = np.asarray(where, np.int64).reshape(-1, 2)
        if not len(f):
            raise ModelError(f"the face {where if isinstance(where, str) else 'chosen'!r} is empty")
        return np.asarray(f)

    def nodes(self, where: Where) -> np.ndarray:
        m = self.places
        if isinstance(where, str):
            if where in m.node_sets:
                n = m.node_sets[where]
            elif where in m.facet_sets:
                n = m.facet_nodes(m.facet_sets[where]).ravel()
            else:
                raise ModelError(f"no set {where!r}; the mesh has "
                                 f"{', '.join(sorted({*m.facet_sets, *m.node_sets})) or 'none'}")
        elif callable(where):
            n = m.nodes_where(where)
        else:
            a = np.asarray(where, np.int64)
            n = m.facet_nodes(a).ravel() if a.ndim == 2 else a
        n = np.intersect1d(n, m.used_nodes())
        if not len(n):
            raise ModelError(f"the set {where if isinstance(where, str) else 'chosen'!r} is empty")
        return np.asarray(n)


class ElasticModel(OnMesh):
    """See the module notes. ``materials`` is one :class:`Elastic` or a mapping from region to :class:`Elastic`.
    ``factor`` (n_cells,): how much stiffer or softer than its material a cell is, for a part that is not equally warm
    everywhere; Poisson's ratio stays. ``dilatation``: auto, the change of volume of the cells of a material that hardly
    changes its volume (ν from 0.45 on) is reduced to what the cells can follow
    (:func:`~toporlogy.fem.mesh.kernels.volume_degrees`); full, nowhere; projected, in all cells. ``thin``: the H8 cells
    that are thin or long and shall bend like plates, shells and beams (:mod:`toporlogy.fem.mesh.solid_shell`): True for
    all, names of regions, or a mask.

    ``axes`` (cells, 3, 3): the directions 1, 2, 3 of the material in every cell, as rows; ``D`` and ``alpha`` of the
    materials are then given in them (:mod:`~toporlogy.fem.mesh.directions`). A
    :class:`~toporlogy.fem.structure.LinearStructure`."""

    kind = "spd"

    def __init__(self, mesh: Mesh, materials: Elastic | Mapping[str, Elastic], plane: str = "stress",
                 thickness: float = 1.0, degree: int | None = None, drawn: Mesh | None = None,
                 factor: np.ndarray | None = None, dilatation: str = "auto",
                 thin: bool | str | Sequence[str] | np.ndarray = False, axes: np.ndarray | None = None) -> None:
        if dilatation not in DILATATIONS:
            raise ModelError(f"dilatation: {' | '.join(DILATATIONS)}, got {dilatation!r}")
        if drawn is not None and not (np.array_equal(drawn.cells, mesh.cells) and drawn.points.shape
                                      == mesh.points.shape):
            raise ModelError("the drawn mesh has the same cells, only its nodes lie elsewhere")
        self.drawn = drawn
        if plane not in PLANES:
            raise ModelError(f"plane: {' | '.join(PLANES)}, got {plane!r}")
        self.mesh, self.plane, self.thickness, self.dim = mesh, plane, float(thickness), mesh.dim
        self.around = plane == "axisymmetric"
        if self.around and (mesh.dim != 2 or self.thickness != 1.0):
            raise ModelError("an axisymmetric part is a plane mesh, x: distance from the axis, y: along it, and has no "
                             "thickness")
        table = {None: materials} if isinstance(materials, Elastic) else dict(materials)
        cell = np.zeros(mesh.n_cells, np.int64)
        self.materials: list[Elastic] = list(table.values())
        if None not in table:
            missing = [r for r in mesh.regions if r not in table]
            extra = [r for r in table if r not in mesh.regions]
            if extra:
                raise ModelError(f"no region {extra[0]!r}; the mesh has {', '.join(mesh.regions) or 'none'}")
            cell[:] = -1
            for i, name in enumerate(table):
                cell[mesh.region(str(name))] = i
            if (cell < 0).any():
                raise ModelError(f"{int((cell < 0).sum())} cell(s) without a material (regions without one: "
                                 f"{', '.join(missing) or 'cells of no region'})")
        self.material_of = cell
        D = np.stack([m.matrix(self.dim, plane) for m in self.materials])
        k = 4 if self.around else 3 if self.dim == 2 else 6
        if D.shape[1:] != (k, k):
            raise ModelError(f"D must be ({k}, {k}), got {D.shape[1:]}")
        self.factor = None if factor is None else np.asarray(factor, float)
        if self.factor is not None and (self.factor.shape != (mesh.n_cells,) or not (
                np.isfinite(self.factor) & (self.factor > 0.0)).all()):
            raise ModelError(f"factor: a positive number for each of the {mesh.n_cells} cells")
        self._elasticities = D
        self.axes = self._frames(axes)
        shell = self._thin_cells(thin)
        volume = None if dilatation == "full" else kn.volume_degrees(
            mesh.ref, np.full(mesh.n_cells, 0.5) if dilatation == "projected" and plane != "stress" else self.poisson())
        if self.axes is not None:
            D = turned_stiffness(D[cell], self.axes)
        else:
            D = D[0] if len(D) == 1 and self.factor is None else D[cell]
        self.problem = ElasticProblem(
            mesh, D if self.factor is None else D * self.factor[:, None, None], thickness, degree,
            around=self.around, thin=shell,
            volume=volume if volume is None or shell is None else np.where(shell >= 0, -1, volume))
        self.n = self.problem.ndof
        self.n_total = self.n
        self.rows: list[_Row] = []
        self.points: dict[str, _Point] = {}
        self.cases: dict[str, list[np.ndarray]] = {}
        self.thermal: dict[str, np.ndarray] = {}                            # case → temperature change, see _warmth
        self.springs_K: list[sp.csr_matrix] = []                                                    # to the ground
        self.inner: list[sp.csr_matrix] = []                                             # springs between two points
        self.acts: list[Act] = []                                              # supports and loads as they were given
        self.point_mass: list[tuple[int, np.ndarray]] = []
        self.contacts: list[_Pair] = []
        self.bolts: list[str] = []                                                    # those tightened by a force
        self.notes: list[str] = []
        self.warnings: list[str] = []
        self.heat: Any = None                         # the HeatSolution that its temperatures come from
        self.heat_history: Any = None                           # and the HeatHistory, whose last state is ``heat``
        self.heat_model: Any = None                                          # and the HeatModel, solved or to be solved
        self._kept: tuple[str, Factorization] | None = None                     # factors of the last direct solution
        self._tight: tuple[str, np.ndarray] | None = None                             # shortenings of tightened bolts
        self.mass_degree: int | None = None                               # of the rule for mass and weight; None: exact
        if self.around:
            used = mesh.used_nodes()
            on = used[mesh.points[used, 0] <= 1e-9 * float(np.ptp(mesh.points[used], axis=0).max())]
            if len(on):
                self._equations(np.arange(len(on)), 2 * on, np.ones(len(on)), len(on), {}, "axis", False)

    def _frames(self, axes: np.ndarray | None) -> np.ndarray | None:
        """The directions of the material in every cell, checked."""
        if axes is None:
            return None
        R = np.asarray(axes, float)
        if self.dim != 3 or R.shape != (self.mesh.n_cells, 3, 3):
            raise ModelError(f"axes: a frame (3, 3) for each of the {self.mesh.n_cells} cells of a solid")
        if np.abs(R @ np.swapaxes(R, 1, 2) - np.eye(3)).max() > 1e-9:
            raise ModelError("axes: the rows of a frame are three unit vectors at right angles")
        return R

    def expansions(self, cells: Any = slice(None)) -> np.ndarray:
        """(cells, k) free thermal strain per degree, Voigt."""
        a = np.stack([m.expansion(self.dim, self.plane) for m in self.materials])[self.material_of[cells]]
        return a if self.axes is None else turned_strain(a, self.axes[cells])

    def _thin_cells(self, thin: bool | str | Sequence[str] | np.ndarray) -> np.ndarray | None:
        """The direction of the thickness of every thin cell, −1 for the others."""
        if isinstance(thin, bool) and not thin:
            return None
        mesh, on = self.mesh, np.zeros(self.mesh.n_cells, bool)
        if mesh.element != "H8":
            raise ModelError(f"thin cells are H8 cells, got {mesh.element}")
        if isinstance(thin, bool):
            on[:] = True
        elif isinstance(thin, np.ndarray):
            if thin.dtype != bool or thin.shape != on.shape:
                raise ModelError(f"thin: True, names of regions or a mask of {mesh.n_cells} cells")
            on |= thin
        else:
            for name in [thin] if isinstance(thin, str) else thin:
                if name not in mesh.regions:
                    raise ModelError(f"thin: no region {name!r}; the mesh has {', '.join(mesh.regions) or 'none'}")
                on[mesh.region(name)] = True
        return np.where(on, wall_axis(mesh.cell_points(), mesh.cells), -1)

    def poisson(self) -> np.ndarray:
        """(cells,) Poisson's ratio of the cells where the plane does not give way: −1 in plane stress and for a
        material with a matrix D."""
        free = self.dim == 2 and self.plane == "stress"
        return np.array([-1.0 if free or m.D is not None else float(m.nu) for m in self.materials])[self.material_of]

    def _same_all_around(self, what: str) -> None:
        if self.around:
            raise ModelError(f"{what} is not the same all the way around, so it does not fit into an axisymmetric part")

    def _components(self, components: Any) -> list[int]:
        axes = "xyz"[:self.dim]
        c = list(range(self.dim)) if components in ("all", None) else \
            [axes.index(v) if isinstance(v, str) and v in axes else v for v in components] \
            if isinstance(components, (str, list, tuple)) else [int(components)]
        if not c or any(not isinstance(v, (int, np.integer)) or not 0 <= v < self.dim for v in c):
            raise ModelError(f"components: 'all' or letters of {axes!r}, got {components!r}")
        return sorted({int(v) for v in c})

    def _case(self, case: str) -> list[np.ndarray]:
        return self.cases.setdefault(str(case), [])

    def _on(self, kind: str, where: Where, value: Any = None, case: str | None = None) -> np.ndarray:
        """The facets ``where`` for a support or a connection of this ``kind``."""
        f = self.facets(where)
        self.acts.append(Act(kind, np.unique(self.mesh.facet_nodes(f)), f, value, case))
        return f

    def _put(self, kind: str, case: str, vector: np.ndarray, value: Any = None, facets: np.ndarray | None = None,
             nodes: np.ndarray | None = None) -> None:
        """A load of this ``kind`` with its ``vector``."""
        self._case(case).append(vector)
        n = nodes if facets is None else np.unique(self.mesh.facet_nodes(facets))
        self.acts.append(Act(kind, n, facets, value, str(case), vector))

    def _equations(self, r: Any, c: Any, v: Any, m: int, d: Mapping[str, Any], label: str, support: bool) -> None:
        C = sp.csr_matrix((np.asarray(v, float).ravel(), (np.asarray(r).ravel(), np.asarray(c).ravel())),
                          shape=(m, self.n_total))
        self.rows.append(_Row(C, {k: np.broadcast_to(np.asarray(x, float), (m,)).copy() for k, x in d.items()}, label,
                              support))

    # ------------------------------------------------------------------ supports
    def fix(self, where: Where, components: Any = "all", value: Any = 0.0, case: str | None = None) -> ElasticModel:
        """Hold the components of the displacement at ``value`` (a number, one per component, or a function of the
        points that gives (n, components)). With a value the condition belongs to ``case``; in other cases it holds
        what they prescribe there, or zero."""
        nodes, comp = self.nodes(where), self._components(components)
        self.acts.append(Act("fix", nodes, value=(tuple(comp), value), case=case))
        if callable(value):
            v = np.asarray(value(self.mesh.points[nodes]), float).reshape(len(nodes), len(comp))
        else:
            v = np.broadcast_to(np.asarray(value, float), (len(nodes), len(comp)))
        dofs = (self.dim * nodes[:, None] + np.array(comp)).ravel()
        d = {}
        if np.any(v):
            self._case(case or "load")
            d = {str(case or "load"): v.ravel()}
        self._equations(np.arange(len(dofs)), dofs, np.ones(len(dofs)), len(dofs), d, self._name(where, "fix"), True)
        return self

    def roller(self, where: Where, offset: float = 0.0, case: str | None = None) -> ElasticModel:
        """No displacement normal to the face (a symmetry plane, a frictionless guide); ``offset`` along the outward
        normal. On a curved face every node has the mean of the normals that the facets around it have there; where
        pieces meet at an angle of more than 30° the node is held normal to each."""
        f = self._on("roller", where, offset, case)
        nodes, normals = self._nodal_normals(f)
        rows = np.repeat(np.arange(len(nodes)), self.dim)
        cols = (self.dim * nodes[:, None] + np.arange(self.dim)).ravel()
        small = np.abs(normals) < 1e-12
        d = {}
        if offset:
            self._case(case or "load")
            d = {str(case or "load"): np.full(len(nodes), float(offset))}
        self._equations(rows, cols, np.where(small, 0.0, normals).ravel(), len(nodes), d, self._name(where, "roller"),
                        True)
        return self

    def _nodal_normals(self, f: np.ndarray, angle: float = 30.0, points: np.ndarray | None = None
                       ) -> tuple[np.ndarray, np.ndarray]:
        """Nodes and unit normals; a node on a kink appears once per piece. A curved facet has a normal of its own at
        each of its nodes: with its mean the ends of an arc were held askew. ``points``: other places of the nodes."""
        fg, _ = self.problem.facet_geometry(f, flat=True)
        conn, shape = self.mesh.facet_nodes(f), get(self.mesh.ref.facet_element)
        area = fg.dS.sum(axis=1)
        t = np.einsum("fai,naj->fnji", (self.mesh.points if points is None else points)[conn], shape.grad(shape.nodes))
        at = np.stack([t[:, :, 0, 1], -t[:, :, 0, 0]], axis=2) if self.dim == 2 else np.cross(t[:, :, 0], t[:, :, 1])
        at *= np.sign(np.einsum("fni,fqi,fq->fn", at, fg.normal, fg.dS))[:, :, None]
        at = (at / np.linalg.norm(at, axis=2)[:, :, None]).reshape(-1, self.dim)
        flat, own = conn.ravel(), np.repeat(np.arange(len(f)), conn.shape[1])
        order = np.argsort(flat, kind="stable")
        out_nodes, out_n = [], []
        cos = np.cos(np.radians(angle))
        start = np.flatnonzero(np.concatenate([[True], np.diff(flat[order]) > 0]))
        stop = np.append(start[1:], len(flat))
        for i, j in zip(start.tolist(), stop.tolist(), strict=True):
            around = own[order[i:j]]
            n = at[order[i:j]]
            left = np.ones(len(n), bool)
            while left.any():
                first = n[np.flatnonzero(left)[0]]
                group = left & (n @ first > cos)
                mean = (n[group] * area[around[group]][:, None]).sum(axis=0)
                out_nodes.append(int(flat[order[i]]))
                out_n.append(mean / np.linalg.norm(mean))
                left &= ~group
        return np.array(out_nodes), np.array(out_n)

    def springs(self, where: Where, normal: float = 0.0, tangential: float = 0.0) -> ElasticModel:
        """An elastic foundation: force per area ``normal`` · u_n and ``tangential`` · u_t against the displacement."""
        if normal < 0.0 or tangential < 0.0 or normal + tangential <= 0.0:
            raise ModelError("springs need stiffnesses >= 0, not both zero")
        fg, f = self.problem.facet_geometry(self._on("springs", where, (normal, tangential)))
        nn = np.einsum("fqi,fqj->fqij", fg.normal, fg.normal)
        k = normal * nn + tangential * (np.eye(self.dim) - nn)
        w = fg.dS * (self.thickness if self.dim == 2 else 1.0)
        Ke = np.einsum("qa,qb,fqij,fq->faibj", fg.N, fg.N, k, w)
        m = Ke.shape[1] * self.dim
        self.springs_K.append(sp.csr_matrix(Pattern(self.problem.facet_dofs(f), (self.n, self.n)).assemble(
            Ke.reshape(len(f), m, m))))
        return self

    # ------------------------------------------------------------------ connections
    @property
    def n_rot(self) -> int:
        return 1 if self.dim == 2 else 3

    def remote(self, name: str, where: Where, at: Any = None, rigid: bool = True) -> ElasticModel:
        """A reference point ``name`` at ``at`` (default: the middle of the face) with ``dim`` displacements and 1 or 3
        rotations. ``rigid``: the face moves with it as a rigid body. Otherwise the point takes the mean motion of the
        face (least squares over the area) and the face stays free to deform."""
        self._same_all_around("a face that moves with a point")
        if name in self.points:
            raise ModelError(f"a reference point {name!r} exists already")
        f = self._on("remote", where, name)
        fg, _ = self.problem.facet_geometry(f, 2 * get(self.mesh.ref.facet_element).degree + 2)
        centre = np.einsum("fqi,fq->i", fg.x, fg.dS) / fg.dS.sum()
        p = centre if at is None else np.asarray(at, float)
        if p.shape != (self.dim,):
            raise ModelError(f"a reference point has {self.dim} coordinates, got {at!r}")
        first, k = self.n_total, self.dim + self.n_rot
        self._grow(k)
        self.points[name] = _Point(p, first)
        q = first + np.arange(k)
        if rigid:
            nodes = np.unique(self.mesh.facet_nodes(f))
            A = _arm(self.mesh.points[nodes] - p)
            m = self.dim * len(nodes)
            rows = np.arange(m)
            dofs = (self.dim * nodes[:, None] + np.arange(self.dim)).ravel()
            comp = np.tile(np.arange(self.dim), len(nodes))
            r = [rows, rows, np.repeat(rows, self.n_rot)]
            c = [dofs, q[comp], np.tile(q[self.dim:], m)]
            v = [np.ones(m), -np.ones(m), -A.reshape(-1)]
            self._equations(np.concatenate(r), np.concatenate(c), np.concatenate(v), m, {}, f"rigid face {name!r}",
                            False)
            return self
        arm = _arm((fg.x - p).reshape(-1, self.dim)).reshape(*fg.x.shape[:2], self.dim, self.n_rot)
        R = np.concatenate([np.broadcast_to(np.eye(self.dim), (*fg.x.shape[:2], self.dim, self.dim)), arm], axis=3)
        G = np.einsum("fqik,fqil,fq->kl", R, R, fg.dS)
        H = np.einsum("fqik,qa,fq->fkai", R, fg.N, fg.dS).reshape(len(f), k, -1)        # (facet, motion, facet dof)
        W = np.linalg.solve(G / np.trace(G), H.transpose(1, 0, 2).reshape(k, -1) / np.trace(G)).reshape(k, len(f), -1)
        dofs = self.problem.facet_dofs(f)
        rows = np.repeat(np.arange(k), dofs.size)
        self._equations(np.concatenate([np.arange(k), rows]), np.concatenate([q, np.tile(dofs.ravel(), k)]),
                        np.concatenate([np.ones(k), -W.reshape(-1)]), k, {}, f"mean motion {name!r}", False)
        return self

    def _grow(self, k: int) -> None:
        self.n_total += k
        for r in self.rows:
            r.C.resize((r.C.shape[0], self.n_total))

    def _point(self, name: str) -> _Point:
        if name not in self.points:
            raise ModelError(f"no reference point {name!r}; there are {', '.join(self.points) or 'none'}")
        return self.points[name]

    def _motions(self, components: Any) -> list[int]:
        names = ["ux", "uy", "rz"] if self.dim == 2 else ["ux", "uy", "uz", "rx", "ry", "rz"]
        c = names if components in ("all", None) else [components] if isinstance(components, str) else list(components)
        if not c or any(v not in names for v in c):
            raise ModelError(f"motions of a reference point: 'all' or some of {', '.join(names)}, got {components!r}")
        return [names.index(v) for v in c]

    def fix_remote(self, name: str, components: Any = "all", value: Any = 0.0, case: str | None = None) -> ElasticModel:
        """Hold motions (``ux uy uz rx ry rz``, in the plane ``ux uy rz``) of a reference point."""
        p, c = self._point(name), self._motions(components)
        v = np.broadcast_to(np.asarray(value, float), (len(c),))
        d = {}
        if np.any(v):
            self._case(case or "load")
            d = {str(case or "load"): v}
        self._equations(np.arange(len(c)), p.first + np.array(c), np.ones(len(c)), len(c), d, f"fix {name}", True)
        return self

    def spring_remote(self, name: str, stiffness: Mapping[str, float]) -> ElasticModel:
        """Springs from a reference point to the ground: ``{"ux": k, "rz": c}``."""
        p = self._point(name)
        i = np.array([p.first + self._motions(k)[0] for k in stiffness])
        k = np.array([float(v) for v in stiffness.values()])
        if not (k > 0.0).all():
            raise ModelError("springs need positive stiffnesses")
        self.springs_K.append(sp.csr_matrix((k, (i, i)), shape=(self.n_total, self.n_total)))
        return self

    def mass_remote(self, name: str, mass: float, inertia: Any = 0.0) -> ElasticModel:
        """A rigid mass at a reference point, with its moments of inertia about that point (a number, one per axis or a
        matrix)."""
        p = self._point(name)
        J = np.asarray(inertia, float)
        J = J * np.eye(self.n_rot) if J.ndim == 0 else np.diag(J) if J.ndim == 1 else J
        M = np.zeros((self.dim + self.n_rot,) * 2)
        M[:self.dim, :self.dim] = float(mass) * np.eye(self.dim)
        M[self.dim:, self.dim:] = J
        if np.linalg.eigvalsh(M).min() < 0.0:
            raise ModelError("mass and moments of inertia must not be negative")
        self.point_mass.append((p.first, M))
        return self

    def joint(self, a: str, b: str, free: Any = (), label: str | None = None) -> ElasticModel:
        """Two reference points move together, except for the ``free`` motions (``ux uy uz rx ry rz``): ``free="rz"`` is
        a pin along z, ``("rx", "ry", "rz")`` a ball, ``("uz",)`` a slide along z. Points at different places are the
        two ends of a rigid piece between them, and the free motions are those at ``b``."""
        p, q = self._point(a), self._point(b)
        if a == b or self._is_bolt(a) or self._is_bolt(b):
            raise ModelError("a joint is between two reference points")
        d, k = self.dim, self.dim + self.n_rot
        loose = self._motions(free) if len(free) else []
        A = np.eye(k)
        A[:d, d:] = _arm((q.at - p.at)[None])[0]                                      # the motion of a, seen at b
        rows = [i for i in range(k) if i not in loose]
        if not rows:
            raise ModelError("a joint with all motions free holds nothing")
        r = np.repeat(np.arange(len(rows)), k)
        self._equations(np.concatenate([np.arange(len(rows)), r]),
                        np.concatenate([q.first + np.array(rows), np.tile(p.first + np.arange(k), len(rows))]),
                        np.concatenate([np.ones(len(rows)), -A[rows].ravel()]), len(rows), {},
                        label or f"joint {a!r} {b!r}", False)
        return self

    def spring_between(self, a: str, b: str, stiffness: Mapping[str, float]) -> ElasticModel:
        """Springs between two reference points against their relative motions: ``{"ux": k, "rz": c}``. Points at
        different places are taken as the two ends of a rigid piece that ends in the spring at ``b``."""
        p, q = self._point(a), self._point(b)
        k = np.array([float(v) for v in stiffness.values()])
        if a == b or not len(k) or not (k > 0.0).all():
            raise ModelError("springs between two different points need positive stiffnesses")
        d, n = self.dim, self.dim + self.n_rot
        A = np.eye(n)
        A[:d, d:] = _arm((q.at - p.at)[None])[0]
        rows = [self._motions(v)[0] for v in stiffness]
        G = np.zeros((len(rows), 2 * n))
        G[:, :n], G[np.arange(len(rows)), n + np.array(rows)] = -A[rows], 1.0
        at = np.concatenate([p.first + np.arange(n), q.first + np.arange(n)])
        S = G.T @ (k[:, None] * G)
        S = 0.5 * (S + S.T)
        i, j = np.meshgrid(at, at, indexing="ij")
        self.inner.append(sp.csr_matrix((S.ravel(), (i.ravel(), j.ravel())), shape=(self.n_total, self.n_total)))
        return self

    def tie(self, slave: Where, master: Where, tol: float | None = None, turn: tuple[Any, float] | None = None,
            method: str = "mortar", label: str | None = None) -> ElasticModel:
        """Glue the face ``slave`` to the face ``master``; the meshes need not fit. The softer or finer side should be
        the slave.

        ``"mortar"`` (:mod:`toporlogy.fem.mesh.mortar`): the faces move together in the mean, and a constant stress
        passes undisturbed. ``"nodes"``: every slave node keeps to the nearest point of the master; simpler, but the
        stress in the cells at the tie is disturbed by several percent, however fine the meshes are. Where a slave
        node is held by :meth:`fix` as well, the support has the right of way.

        Faces (or nodes) farther apart than ``tol`` (default a tenth of the facet size) are not glued; it is an error if
        nothing is. Across a gap the slave is carried by the turn of the master as by a rigid arm, so that a body that
        turns as a whole is not strained and no moment is lost (:func:`~toporlogy.fem.mesh.mortar.arms_over`). ``turn
        = (axis, degrees)``: the master is turned about the axis through the origin first, and so are its
        displacements."""
        if method not in ("mortar", "nodes"):
            raise ModelError(f"method: mortar or nodes, got {method!r}")
        if turn is not None:
            self._same_all_around("a turned face")
        sf, mf = self.facets(slave), self.facets(master)
        R = np.eye(self.dim) if turn is None else _turn(self.dim, *turn)
        X, Y = self.mesh.points, self.mesh.points @ R.T
        cs, cm = self.mesh.facet_nodes(sf), self.mesh.facet_nodes(mf)
        facet = self.mesh.ref.facet_element
        nv = get(facet).n_vertices
        size = float(np.linalg.norm(X[cs[:, :nv]] - X[cs[:, :nv]].mean(axis=1, keepdims=True), axis=2).max())
        limit = 0.1 * size if tol is None else float(tol)
        share = 1.0
        if method == "mortar":
            try:
                nodes, i, j, w, gap, share = mortar_weights(facet, X, cs, Y, cm, limit, self.around)
            except ValueError as e:
                raise ModelError(f"tie: {e} within {limit:.3g}") from None
        else:
            nodes = np.unique(cs)
            which, N, d, _ = nearest_on_facets(facet, Y[cm], X[nodes])
            on = d <= limit
            if not on.any():
                raise ModelError(f"tie: no node of the slave is within {limit:.3g} of the master")
            nodes, gap = nodes[on], float(d[on].max())
            k = N.shape[1]
            i, j, w = np.repeat(np.arange(len(nodes)), k), cm[which[on]].ravel(), N[on].ravel()
        if turn is None and len(np.intersect1d(nodes, cm)):                    # nodes of both faces are glued already
            keep = ~np.isin(nodes, cm)
            new = np.cumsum(keep) - 1
            stay = keep[i]
            i, j, w, nodes = new[i[stay]], j[stay], w[stay], nodes[keep]
        outside = len(np.unique(cs)) - len(nodes)
        if outside and turn is None:
            self.notes.append(f"tie: {outside} node(s) of the slave face do not lie on the master")
        if share < 0.5:
            self.warnings.append(f"tie: only {100 * share:.0f} % of the bond lies under whole facets of the slave "
                                 f"{slave if isinstance(slave, str) else 'face'}, the rest is held node by node and "
                                 "its edge is known to one facet only; take the smaller face or the finer mesh as "
                                 "slave, or make the mesh finer there")
        if gap > 1e-6 * size:
            self.notes.append(f"tie: gaps up to {gap:.3g} were bridged without moving nodes")
        at = np.zeros((len(nodes), self.dim))
        np.add.at(at, i, w[:, None] * Y[j])                             # the places on the master, and the arms to them
        a, b, arms = arms_over(facet, Y, cm, at, X[nodes] - at)
        blocks = np.concatenate([w[:, None, None] * np.eye(self.dim), arms]) @ R
        i, j = np.concatenate([i, a]), np.concatenate([j, b])
        m = self.dim * len(nodes)
        rows = np.arange(m)
        dof = (self.dim * nodes[:, None] + np.arange(self.dim)).ravel()
        r = (self.dim * i[:, None, None] + np.arange(self.dim)[None, :, None] + np.zeros((1, 1, self.dim), int)).ravel()
        c = (self.dim * j[:, None, None] + np.arange(self.dim)[None, None, :] + np.zeros((1, self.dim, 1), int)).ravel()
        v = -blocks.ravel()
        on = v != 0.0
        self._equations(np.concatenate([rows, r[on]]), np.concatenate([dof, c[on]]),
                        np.concatenate([np.ones(m), v[on]]), m, {}, label or "tie", False)
        self.rows[-1].slaves = dof
        return self

    def contact(self, slave: Where, master: Where, friction: float = 0.0, gap: float = 0.0,
                within: float | None = None, name: str | None = None, far: bool = False) -> ElasticModel:
        """The two faces press on each other where they touch and part where they do not; with ``friction`` they stick
        until the friction force reaches so many times the pressing one (:mod:`toporlogy.fem.mesh.touching`). Their
        meshes need not fit; the finer or softer face should be the slave. ``gap`` is added to the distance that the
        mesh has: a clearance, or negative an interference. Faces farther apart than ``within`` (default the size of a
        facet) cannot meet. One face for both: a face that can touch itself, such as the sides of a slot, is split by
        who looks at whom. ``far``: the faces may slide over many cells, and who meets whom is found again at the
        places that they have reached; otherwise it stays as it is drawn."""
        if not friction >= 0.0:
            raise ModelError("friction must not be negative")
        sf, mf = self.facets(slave), self.facets(master)
        X, facet = self.mesh.points, self.mesh.ref.facet_element
        nv = get(facet).n_vertices
        corners = X[self.mesh.facet_nodes(np.concatenate([sf, mf]))[:, :nv]]
        limit = 2.0 * float(np.linalg.norm(corners - corners.mean(axis=1, keepdims=True), axis=2).max()) \
            if within is None else float(within)
        if len(sf) == len(mf) and np.array_equal(np.unique(sf, axis=0), np.unique(mf, axis=0)):
            sf, mf = self._two_sides(sf, limit)
        cs, cm = self.mesh.facet_nodes(sf), self.mesh.facet_nodes(mf)
        if len(np.intersect1d(cs, cm)):
            raise ModelError("contact: the two faces share nodes, so they are one body there; draw them as two parts")
        told = name or f"contact {len(self.contacts) + 1}"

        def pair(Y: np.ndarray) -> _Pair:
            nodes, A, B, area, means = mortar_pairs(facet, Y, cs, Y, cm, limit, self.around)
            which, normals = self._nodal_normals(sf, 180.0, Y)
            n = normals[np.searchsorted(which, nodes)]
            R = sp.csr_matrix(A - B)
            return self._pair(told, nodes, n, area, gap - np.einsum("ni,ni->n", n, np.asarray(R @ X)), R, friction,
                              means, pair if far else None)
        try:
            return self._touches(pair(X))
        except ValueError as e:
            raise ModelError(f"contact: {e} within {limit:.3g}") from None

    def _two_sides(self, f: np.ndarray, limit: float) -> tuple[np.ndarray, np.ndarray]:
        """The facets ``f`` of a face that can touch itself as two sides that look at each other within ``limit``.
        Neighbours that look the same way are on the same side; facets that look at nobody, such as the round end of a
        slot, are on none."""
        g, _ = self.problem.facet_geometry(f, flat=True)
        area = g.dS.sum(axis=1)
        n = np.einsum("fqi,fq->fi", g.normal, g.dS)
        n /= np.linalg.norm(n, axis=1)[:, None]
        c = np.einsum("fqi,fq->fi", g.x, g.dS) / area[:, None]
        reach = area if self.dim == 2 else np.sqrt(area)
        on = self.mesh.facet_nodes(f)
        tree = cKDTree(c)
        pairs = tree.query_pairs(limit + 2.0 * float(reach.max()), output_type="ndarray")
        i, j = np.concatenate([pairs, pairs[:, ::-1]]).T
        d, turn = c[j] - c[i], (n[i] * n[j]).sum(axis=1)
        ahead = (d * n[i]).sum(axis=1)
        aside = np.linalg.norm(d - ahead[:, None] * n[i], axis=1)
        touch = (on[i][:, :, None] == on[j][:, None, :]).any(axis=(1, 2))
        faces = (turn < -0.5) & (ahead > -1e-9 * limit) & (ahead <= limit) & (aside <= 0.6 * (
            reach[i] + reach[j])) & ~touch
        beside, N = (turn > 0.7) & touch & np.isin(i, i[faces]) & np.isin(j, i[faces]), len(f)
        together = connected_components(sp.csr_matrix((np.ones(int(beside.sum())), (i[beside], j[beside])),
                                                      shape=(N, N)), directed=False)[1]
        side = np.zeros(together.max() + 1, int)
        a, b = together[i[faces]], together[j[faces]]
        if not len(a):
            raise ModelError(f"contact: no two parts of this face look at each other within {limit:.3g}")
        for start in np.unique(a).tolist():
            stack = [start] if not side[start] else []
            side[start] = side[start] or 1
            while stack:
                k = stack.pop()
                for m in np.unique(b[a == k]).tolist():
                    if side[m] == side[k]:
                        raise ModelError("contact: this face does not split into two sides that look at each other; "
                                         "name the two that can touch")
                    if not side[m]:
                        side[m] = -side[k]
                        stack.append(m)
        one, other = f[side[together] == 1], f[side[together] == -1]
        shared = np.isin(self.mesh.facet_nodes(one), self.mesh.facet_nodes(other)).any(axis=1)       # beside a tip
        return one[~shared], other

    def floor(self, face: Where, normal: Any = None, gap: float = 0.0, friction: float = 0.0, name: str | None = None
              ) -> ElasticModel:
        """A rigid plane that does not move: the ``face`` presses on it where it touches and leaves it where it is
        lifted. ``normal`` points from the plane to the part (a letter or a vector; default against the mean normal of
        the face). The plane goes through the place of the face that lies farthest on its side, or ``gap`` beyond it.
        Facets that stand steeper than 80° to the plane do not meet it. ``friction`` as for :meth:`contact`."""
        if not friction >= 0.0:
            raise ModelError("friction must not be negative")
        f = self.facets(face)
        g, _ = self.problem.facet_geometry(f, flat=True)
        if normal is None:
            up = -np.einsum("fqi,fq->i", g.normal, g.dS)
            if not np.linalg.norm(up) > 0.1 * float(g.dS.sum()):
                raise ModelError("floor: the face looks to all sides; give the normal of the plane")
        else:
            up = np.eye(3)["xyz".index(normal)][:self.dim] if isinstance(normal, str) else np.asarray(normal, float)
        if up.shape != (self.dim,) or not np.linalg.norm(up) > 0.0:
            raise ModelError(f"floor: the normal has {self.dim} components and is not zero")
        up = up / np.linalg.norm(up)
        down = np.einsum("fqi,i,fq->f", g.normal, up, g.dS) < -np.cos(np.radians(80.0)) * g.dS.sum(axis=1)
        if not down.any():
            raise ModelError("floor: no facet of the face looks at the plane, whose normal points from it to the part")
        X, c, facet = self.mesh.points, self.mesh.facet_nodes(f[down]), self.mesh.ref.facet_element
        height = X @ up
        size = float(np.ptp(X[c.ravel()], axis=0).max())
        # the conditions of the face itself: its nodes against a copy of it
        nodes, A, _, area, means = mortar_pairs(facet, X, c, X.copy(), c, 1e-9 * size, self.around)
        level = float(height[self.mesh.facet_nodes(f)].min()) - gap
        return self._touches(self._pair(name or f"floor {len(self.contacts) + 1}", nodes, np.tile(-up, (len(nodes), 1)),
                                        area, np.asarray(A @ height) - level, sp.csr_matrix(A), friction, means))

    def _touches(self, pair: _Pair) -> ElasticModel:
        if pair.name in [p.name for p in self.contacts]:
            raise ModelError(f"there is a contact {pair.name!r} already")
        self.contacts.append(pair)
        return self

    def _pair(self, name: str, nodes: np.ndarray, n: np.ndarray, area: np.ndarray, gap: np.ndarray, R: sp.csr_matrix,
              friction: float, means: sp.csr_matrix, at: Callable[[np.ndarray], _Pair] | None = None) -> _Pair:
        if self.dim == 2:
            t = np.stack([n[:, 1], -n[:, 0]], axis=1)[:, None]
        else:
            axis = np.eye(3)[np.argmin(np.abs(n), axis=1)]
            a = np.cross(n, axis)
            a /= np.linalg.norm(a, axis=1)[:, None]
            t = np.stack([a, np.cross(n, a)], axis=1)
        k = self.thickness if self.dim == 2 and not self.around else 2.0 * np.pi if self.around else 1.0
        return _Pair(name, nodes, self.mesh.points[nodes], n, t, area * k, gap, R, float(friction), means, at)

    def cyclic(self, low: Where, high: Where, degrees: float, axis: Any = "z") -> ElasticModel:
        """One sector of a ring of 360 / ``degrees`` equal ones, equally loaded: the face ``high`` is ``low`` turned
        about the ``axis`` through the origin, and so are its displacements."""
        return self.tie(high, low, turn=(axis, float(degrees)), label="cyclic")

    def pretension(self, name: str, force: float | None = None, shortening: float | None = None,
                   case: str = "load") -> ElasticModel:
        """Tighten a bolt cut open with :func:`cut_open`: its two halves are pulled together along the normal of the cut
        until the ``force`` acts, or by the length ``shortening``. The faces stay parallel. The result has the force
        and the shortening under ``name``. In every other load case the bolt keeps its length, and its force changes
        with the loads; in a history it has the force that the course of its case says."""
        if (force is None) == (shortening is None):
            raise ModelError("pretension needs a force or a shortening")
        a, b = f"{name}_a", f"{name}_b"
        fg, _ = self.problem.facet_geometry(self.facets(a))
        n = np.einsum("fqi,fq->i", fg.normal, fg.dS)
        n /= np.linalg.norm(n)
        if self.around and abs(n[0]) > 1e-9:
            raise ModelError("a bolt of an axisymmetric part is cut across the axis")
        na, nb = self.nodes(a), self.nodes(b)
        far, partner = cKDTree(self.mesh.points[nb]).query(self.mesh.points[na])
        if len(na) != len(nb) or far.max() > 1e-6 * np.ptp(self.mesh.points, axis=0).max() or \
                len(np.unique(partner)) != len(nb):
            raise ModelError(f"the two sides of the cut {name!r} do not have the same nodes")
        nb = nb[partner]
        s = self.n_total
        self._grow(1)
        self.points[name] = _Point(self.mesh.points[na].mean(axis=0), s)
        m = self.dim * len(na)
        rows = np.arange(m)
        comp = np.tile(np.arange(self.dim), len(na))
        dof = [(self.dim * v[:, None] + np.arange(self.dim)).ravel() for v in (na, nb)]
        # u_a − u_b = s n: the half a moves by s along its outward normal, into the half b
        self._equations(np.concatenate([rows, rows, rows]), np.concatenate([dof[0], dof[1], np.full(m, s)]),
                        np.concatenate([np.ones(m), -np.ones(m), -n[comp]]), m, {}, f"bolt {name!r}", False)
        self._case(case)
        if force is not None:
            self._extra_load(case, np.array([s]), np.array([float(force)]))
            self.bolts.append(name)
        else:
            self._equations([0], [s], [1.0], 1, {case: np.array([float(shortening or 0.0)])}, f"tighten {name}", True)
        return self

    # ------------------------------------------------------------------ loads
    def _extra_load(self, case: str, dofs: np.ndarray, values: np.ndarray) -> None:
        f = np.zeros(self.n_total)
        np.add.at(f, dofs, values)
        self._case(case).append(f)

    def pressure(self, where: Where, p: Any, case: str = "load") -> ElasticModel:
        """Pressure against the face (positive: into the body); a number or a function of the points."""
        f = self.facets(where)
        self._put("pressure", case, self.problem.pressure(f, p), p, f)
        return self

    def hydrostatic(self, where: Where, density: float, g: float, level: float, up: Any = None,
                    case: str = "load") -> ElasticModel:
        """The pressure ρ g (level − height) of a liquid below its ``level``; ``up`` is the direction of the height
        (default the last axis)."""
        u = np.eye(self.dim)[-1] if up is None else np.asarray(up, float) / np.linalg.norm(up)
        if self.around and u[0] != 0.0:
            raise ModelError("the surface of a liquid around an axisymmetric part lies across the axis: up is along y")
        return self.pressure(where, lambda x: density * g * np.maximum(level - x @ u, 0.0), case)

    def traction(self, where: Where, t: Any, case: str = "load") -> ElasticModel:
        """Force per area, a vector or a function of the points."""
        f = self.facets(where)
        self._put("traction", case, self.problem.traction(f, t), t, f)
        return self

    def force(self, where: Where, force: Any = None, moment: Any = None, about: Any = None,
              case: str = "load") -> ElasticModel:
        """A total ``force`` and ``moment`` (about ``about``, default the middle of the face) on a face, spread as the
        traction a + b × (x − c). On a set of nodes without faces the force is shared equally and a moment is refused.
        On a body of revolution: ``[0, force along the axis]`` of the whole turn, as an even traction."""
        F = np.zeros(self.dim) if force is None else np.asarray(force, float)
        M = np.zeros(self.n_rot) if moment is None else np.atleast_1d(np.asarray(moment, float))
        if F.shape != (self.dim,) or M.shape != (self.n_rot,):
            raise ModelError(f"a force has {self.dim} components and a moment {self.n_rot}")
        if self.around and (F[0] != 0.0 or M.any() or about is not None):
            raise ModelError("the resultant of a load on an axisymmetric part is a force along the axis, [0, F]; for "
                             "one outwards give a traction or a pressure")
        if isinstance(where, str) and where not in self.mesh.facet_sets and where in self.mesh.node_sets:
            if M.any():
                raise ModelError(f"a moment needs a face; {where!r} is a set of nodes")
            n = self.nodes(where)
            f = np.zeros(self.n)
            f.reshape(-1, self.dim)[n] += F / len(n)
            self._put("force", case, f, (F, M), nodes=n)
            return self
        facets = self.facets(where)
        fg, _ = self.problem.facet_geometry(facets, 2 * get(self.mesh.ref.facet_element).degree + 2)
        w = fg.dS * (self.thickness if self.dim == 2 else 1.0)
        if not w.sum() > 0.0:
            raise ModelError("the face lies on the axis and has no area")
        c = np.einsum("fqi,fq->i", fg.x, w) / w.sum()
        p = c if about is None else np.asarray(about, float)
        arm = _arm((fg.x - c).reshape(-1, self.dim)).reshape(*fg.x.shape[:2], self.dim, self.n_rot)
        J = np.einsum("fqik,fqil,fq->kl", arm, arm, w)
        Mc = M - _cross(c - p, F, self.dim)                                         # the force acts at c, not at p
        b = np.zeros(self.n_rot)
        if np.abs(Mc).max(initial=0.0) > 0.0:
            if np.linalg.cond(J) > 1e12:
                raise ModelError("the face is a line or a point for this moment")
            b = np.linalg.solve(J, Mc)

        def t(x: np.ndarray) -> np.ndarray:
            return np.asarray(F / w.sum() + _arm(x - c) @ b)
        v = self.problem.traction(facets, t, 2 * get(self.mesh.ref.facet_element).degree + 2)
        self._put("force", case, v, (F, M), facets)
        return self

    def bearing(self, where: Where, force: Any, case: str = "load") -> ElasticModel:
        """The ``force`` of a pin on a bore: pressure in proportion to the cosine of the angle to the force, on the
        half of the bore that the pin presses."""
        self._same_all_around("the force of a pin")
        F = np.asarray(force, float)
        size = float(np.linalg.norm(F))
        if F.shape != (self.dim,) or not size > 0.0:
            raise ModelError(f"a bearing force has {self.dim} components and is not zero")
        f = self.facets(where)
        fg, _ = self.problem.facet_geometry(f)
        q = np.maximum(-(fg.normal @ (F / size)), 0.0)
        w = fg.dS * (self.thickness if self.dim == 2 else 1.0)
        along = float((q * q * w).sum())
        if not along > 0.0:
            raise ModelError("the force pulls away from the whole face; a pin can only press")
        fe = np.einsum("qa,fqi,fq,fq->fai", fg.N, -fg.normal, q * size / along, w).reshape(len(f), -1)
        load = assemble_vector(self.n, self.problem.facet_dofs(f), fe)
        side = load.reshape(-1, self.dim).sum(axis=0) - F
        if np.linalg.norm(side) > size:
            raise ModelError("a pin presses across its bore, and this force points more along the bore than across it")
        if np.linalg.norm(side) > 0.05 * size:
            self.warnings.append("bearing: a pin cannot press in the direction of this force alone, or the pressed "
                                 f"half is not symmetric about it; {np.round(side, 6).tolist()} of the resultant "
                                 "point elsewhere")
        self._put("bearing", case, load, F, f)
        return self

    def gravity(self, g: Any, case: str = "load") -> ElasticModel:
        """The weight ρ g of all regions (``g``: acceleration vector) and of the masses at reference points."""
        a = np.asarray(g, float)
        if self.around and a[0] != 0.0:
            self._same_all_around("gravity across the axis")
        return self._inertia("gravity", a, case)

    def spin(self, omega: float, axis: Any = "z", point: Any = None, case: str = "load") -> ElasticModel:
        """The centrifugal force ρ ω² r of a steady rotation (rad per time) about the axis through ``point`` (in the
        plane: about the point; a body of revolution: about its own axis)."""
        if self.around:
            if point is not None or not (isinstance(axis, str) and axis in ("y", "z")):
                self._same_all_around("a rotation about another axis than its own")
            return self._inertia("spin", (float(omega), np.zeros(2), np.array([0.0, 1.0])), case)
        p = np.zeros(self.dim) if point is None else np.asarray(point, float)
        e = None if self.dim == 2 else np.eye(3)["xyz".index(axis)] if isinstance(axis, str) else \
            np.asarray(axis, float) / np.linalg.norm(axis)
        return self._inertia("spin", (float(omega), p, e), case)

    @staticmethod
    def _acceleration(kind: str, value: Any, x: np.ndarray) -> np.ndarray:
        """(n, dim) at the points x: of a ``"gravity"`` g, or of a ``"spin"`` (ω, point, axis; None: across the
        plane)."""
        if kind == "gravity":
            return np.broadcast_to(value, x.shape)
        omega, p, e = value
        r = x - p
        if e is not None:
            r = r - (r @ e)[:, None] * e
        return np.asarray(omega ** 2 * r)

    def body_load(self, kind: str, value: Any) -> np.ndarray:
        """(n,) load of the weight or the rotation of all regions, from ρ and the acceleration; :attr:`mass_degree`
        points."""
        rho = np.array([m.rho for m in self.materials])[self.material_of]
        d = 2 * self.mesh.ref.highest + self.around if self.mass_degree is None else self.mass_degree
        g = self.problem.at(kn.rule(self.mesh.ref.cell, d))
        acc = self._acceleration(kind, value, g.x.reshape(-1, self.dim)).reshape(g.x.shape)
        w = g.dV * rho[:, None] * (self.thickness if self.dim == 2 else 1.0)
        fe = np.einsum("qa,eqi,eq->eai", g.N, acc, w).reshape(self.mesh.n_cells, -1)
        return np.asarray(assemble_vector(self.n, self.problem.cell_dofs, fe))

    def _inertia(self, kind: str, value: Any, case: str) -> ElasticModel:
        if not any(m.rho for m in self.materials) and not self.point_mass:
            raise ModelError("no region has a density (rho)")
        self._put(kind, case, self.body_load(kind, value), value)
        for first, M in self.point_mass:
            name = next(k for k, v in self.points.items() if v.first == first)
            at = self._acceleration(kind, value, self.points[name].at[None])[0]
            self._extra_load(case, first + np.arange(self.dim), M[0, 0] * at)
        return self

    def temperature(self, change: Any, case: str = "load") -> ElasticModel:
        """A change of temperature: a number, one per node, or a function of the points. For a material whose expansion
        is no constant: free strain over ``alpha``, one value for every node of every cell (n_cells, nodes)."""
        t = np.asarray(change(self.mesh.points) if callable(change) else change, float)
        t = np.array(np.broadcast_to(t, self.mesh.cells.shape if t.ndim == 2 else (self.mesh.n_nodes,)))
        if not any(np.any(m.alpha) for m in self.materials):
            raise ModelError("no material has a thermal expansion (alpha)")
        self._case(case)
        self.thermal[case] = self._sum([self.thermal[case], t]) if case in self.thermal else t
        return self

    def _warmth(self, change: np.ndarray, pick: Any = slice(None)) -> np.ndarray:
        """(cells, nodes of a cell) of a change of temperature that is given for the nodes of the mesh or for those of
        every cell."""
        return np.asarray(change[pick] if change.ndim == 2 else change[self.mesh.cells[pick]])

    def _sum(self, changes: Sequence[np.ndarray]) -> np.ndarray:
        """Changes of temperature together, for the nodes if all of them are."""
        return np.asarray(sum(changes if all(c.ndim == 1 for c in changes) else [self._warmth(c) for c in changes]))

    def load_remote(self, name: str, force: Any = None, moment: Any = None, case: str = "load") -> ElasticModel:
        """Force and moment at a reference point."""
        p = self._point(name)
        F = np.zeros(self.dim) if force is None else np.asarray(force, float)
        M = np.zeros(self.n_rot) if moment is None else np.atleast_1d(np.asarray(moment, float))
        if F.shape != (self.dim,) or M.shape != (self.n_rot,):
            raise ModelError(f"a force has {self.dim} components and a moment {self.n_rot}")
        self._extra_load(case, p.first + np.arange(self.dim + self.n_rot), np.concatenate([F, M]))
        return self

    def _name(self, where: Where, kind: str) -> str:
        base = where if isinstance(where, str) else kind
        names = {r.label for r in self.rows}
        return base if base not in names else next(f"{base} ({i})" for i in range(2, 10 ** 6)
                                                   if f"{base} ({i})" not in names)

    # ------------------------------------------------------------------ system
    def _thermal_strain(self, change: np.ndarray | None) -> np.ndarray | None:
        """(ne, nq, k) free strain at the points of the stiffness rule for a change of temperature."""
        if change is None:
            return None
        a = self.expansions()
        T = np.einsum("qn,en->eq", self.problem.geom.N, self._warmth(change))
        return self.problem.free_strain(np.asarray(T[:, :, None] * a[:, None, :]), self.problem.geom)

    def loads(self) -> tuple[list[str], np.ndarray]:
        """Names of the cases and the load vectors (n_total, cases)."""
        names = list(self.cases) or ["load"]
        F = np.zeros((self.n_total, len(names)))
        B = None
        for c, name in enumerate(names):
            for f in self.cases.get(name, []):
                F[:len(f), c] += f
            e0 = self._thermal_strain(self.thermal.get(name))
            if e0 is not None:
                B = self.problem.strain_matrix(self.problem.geom) if B is None else B
                D = np.broadcast_to(self.problem.D, (self.mesh.n_cells, self.problem.k, self.problem.k))
                w = self.problem.geom.dV * (self.thickness if self.dim == 2 else 1.0)
                fe = np.einsum("eqkj,ekl,eql,eq->ej", B, D, e0, w)
                F[:self.n, c] += assemble_vector(self.n, self.problem.cell_dofs, fe)
        return names, F

    def stiffness(self) -> sp.csr_matrix:
        """K with springs and the (empty) rows of the reference points."""
        K = self.problem.K.copy()
        K.resize((self.n_total, self.n_total))
        S = self.springs_together()
        return sp.csr_matrix(K if S is None else K + S)

    def springs_together(self) -> sp.csr_matrix | None:
        """The stiffness of all springs, to the ground and between points; None without any."""
        if not (self.springs_K or self.inner):
            return None
        out = sp.csr_matrix((self.n_total, self.n_total))
        for S in [*self.springs_K, *self.inner]:
            S = S.copy()
            S.resize(out.shape)
            out = out + S
        return sp.csr_matrix(out)

    def mass(self) -> sp.csr_matrix:
        """Consistent mass matrix with the masses of the reference points."""
        rho = np.array([m.rho for m in self.materials])[self.material_of]
        M = self.problem.mass(rho, degree=self.mass_degree)
        M = sp.csr_matrix(M.tolil() if self.point_mass else M)
        M.resize((self.n_total, self.n_total))
        for first, P in self.point_mass:
            i = first + np.arange(len(P))
            r, c = np.meshgrid(i, i, indexing="ij")
            M = M + sp.csr_matrix((P.ravel(), (r.ravel(), c.ravel())), shape=M.shape)
        return sp.csr_matrix(M)

    def constraints(self, names: Sequence[str], locked: bool = True) -> tuple[LinearConstraints, np.ndarray]:
        """All equations C u = d (d: one column per case) and the group of each. ``locked``: a bolt that was tightened
        by a force keeps its length in the cases that do not tighten it; the last equations say so."""
        C, group = self._equations_of(names)
        if not (locked and self.bolts):
            return C, group
        s = np.array([self.points[b].first for b in self.bolts])
        L = sp.csr_matrix((np.ones(len(s)), (np.arange(len(s)), s)), shape=(len(s), self.n_total))
        return LinearConstraints(sp.vstack([C.C, L], format="csr"), np.vstack([C.d, self._shortened(names)]),
                                 [*C.labels, *(f"length of {b}" for b in self.bolts)]), np.concatenate(
                                     [group, np.full(len(s), -1)])

    def _shortened(self, names: Sequence[str]) -> np.ndarray:
        """(bolts, cases) shortening of the bolts: what the force of a case takes, zero in the cases without one."""
        every, F = self.loads()
        s = [self.points[b].first for b in self.bolts]
        out = np.zeros((len(s), len(names)))
        of = [c for c, k in enumerate(names) if k in every and F[s, every.index(k)].any()]
        if not of:
            return out
        key = digest({"K": self.stiffness(), "F": F, "rows": [[r.C, r.d] for r in self.rows], "names": list(names)})
        if self._tight is not None and self._tight[0] == key:
            return self._tight[1]
        C, _ = self._equations_of(names)
        E = np.eye(len(s))                                      # the cases with untouched bolts, then each bolt alone
        L = sp.csr_matrix((np.ones(len(s)), (np.arange(len(s)), s)), shape=(len(s), self.n_total))
        d = np.block([[C.d, np.zeros((C.C.shape[0], len(s)))], [np.zeros((len(s), len(names))), E]])
        red = LinearConstraints(sp.vstack([C.C, L], format="csr"), d, [*C.labels, *self.bolts]).eliminate(
            np.concatenate([self.problem.active, np.arange(self.n, self.n_total)]), redundant="drop")
        K = self.stiffness()
        G = np.zeros((self.n_total, len(names) + len(s)))
        for c, k in enumerate(names):
            if k in every:
                G[:, c] = F[:, every.index(k)]
        G[s] = 0.0
        U = red.expand(self.factors(red.reduce_matrix(K), red)[0].solve(red.reduce_load(K, G)))
        unit = U[:, len(names):]
        q = unit.T @ (K @ U - G)                                # force of every bolt in every column, by virtual work
        for c in of:
            wanted = F[s, every.index(names[c])]
            on = np.flatnonzero(wanted)
            out[on, c] = np.linalg.solve(q[on][:, len(names) + on], wanted[on] - q[on, c])
        self._tight = key, out
        return out

    def _equations_of(self, names: Sequence[str]) -> tuple[LinearConstraints, np.ndarray]:
        if not self.rows:
            return LinearConstraints(sp.csr_matrix((0, self.n_total)), np.zeros((0, len(names)))), np.zeros(0, int)
        C = sp.vstack([r.C for r in self.rows]).tocsr()
        d = np.vstack([np.stack([r.d.get(k, np.zeros(r.C.shape[0])) for k in names], axis=1) for r in self.rows])
        group = np.repeat(np.arange(len(self.rows)), [r.C.shape[0] for r in self.rows])
        single = [r.C.indices[r.C.indptr[:-1][np.diff(r.C.indptr) == 1]] for r in self.rows if r.support]
        held = np.unique(np.concatenate(single)) if single else np.zeros(0, int)
        keep = np.concatenate([np.ones(r.C.shape[0], bool) if r.slaves is None else ~np.isin(r.slaves, held)
                               for r in self.rows])
        self._a_value_per_case(C, d, group, keep, names)
        order = np.flatnonzero(keep)
        order = order[np.argsort([not self.rows[g].support for g in group[order]], kind="stable")]      # supports first
        C, d, group = C[order], d[order], group[order]
        labels = [self.rows[g].label for g in group.tolist()]
        return LinearConstraints(C, d, labels), group

    def _a_value_per_case(self, C: sp.csr_matrix, d: np.ndarray, group: np.ndarray, keep: np.ndarray,
                          names: Sequence[str]) -> None:
        """One equation for an unknown that several load cases move: a condition with a value for some cases is silent
        about the others. ``d`` and ``keep`` are changed. Two values for one case stay two equations."""
        given = np.array([[k in r.d for k in names] for r in self.rows])
        own = np.array([r.support for r in self.rows]) & given.any(axis=1)
        one = np.flatnonzero((np.diff(C.indptr) == 1) & own[group])
        unknown, factor = C.indices[C.indptr[one]], C.data[C.indptr[one]]
        order = np.argsort(unknown, kind="stable")
        for i in np.split(order, np.flatnonzero(np.diff(unknown[order])) + 1):
            if len(i) > 1 and given[group[one[i]]].sum(axis=0).max() == 1:
                rows = one[i]
                d[rows[0]] = factor[i[0]] * (d[rows] / factor[i][:, None]).sum(axis=0)
                keep[rows[1:]] = False

    def check_motions(self) -> None:
        """Raise :class:`~toporlogy.fem.mechanisms.MechanismError` when a piece can move as a rigid body."""
        n_piece, lab = self.mesh.components()
        cols, what = [], []
        for c in range(n_piece):
            nodes = np.unique(self.mesh.cells[lab == c])
            R = rigid_modes(self.mesh.points[nodes], self.dim)
            R = R[:, 1:2] if self.around else R
            V = np.zeros((self.n_total, R.shape[1]))
            V[(self.dim * nodes[:, None] + np.arange(self.dim)).ravel()] = R
            cols.append(V)
            what += [(c, nodes)] * R.shape[1]
        extra = np.arange(self.n, self.n_total)
        if len(extra):
            V = np.zeros((self.n_total, len(extra)))
            V[extra, np.arange(len(extra))] = 1.0
            cols.append(V)
        V = np.hstack(cols)
        V = V / np.linalg.norm(V, axis=0)
        parts = [np.zeros((1, V.shape[1]))]
        if self.rows:
            C = sp.vstack([r.C for r in self.rows]).tocsr()
            size = np.maximum(np.asarray(np.sqrt(C.multiply(C).sum(axis=1))).ravel(), 1e-300)
            A = np.asarray((sp.diags(1.0 / size) @ C) @ V)
            parts.append(A * np.sqrt(self.n_total / max(1, len(A))))
        for p in self.contacts:                                 # faces that may touch: along the normal, or in all ways
            R = np.stack([np.asarray(p.relative @ V[:self.n].reshape(-1, self.dim, V.shape[1])[:, i])
                          for i in range(self.dim)], axis=1)
            ways = p.normals[:, None] if p.mu == 0.0 else np.concatenate([p.normals[:, None], p.tangents], axis=1)
            A = np.einsum("nwi,nik->nwk", ways, R).reshape(-1, V.shape[1])
            parts.append(A * np.sqrt(self.n_total / len(A)))
        if self.bolts:
            s = [self.points[b].first for b in self.bolts]
            parts.append(V[s] * np.sqrt(self.n_total / len(s)))
        for S in [*self.springs_K, *self.inner]:
            S = S.copy()
            S.resize((self.n_total, self.n_total))
            A = np.asarray(S @ V)
            parts.append(A / max(float(np.abs(S.data).max(initial=0.0)), 1e-300))
        A = np.vstack(parts)
        _, sv, Vt = np.linalg.svd(np.linalg.qr(A, mode="r") if len(A) > A.shape[1] else A, full_matrices=True)
        sv = np.concatenate([sv, np.zeros(V.shape[1] - len(sv))])
        free = Vt[sv < 1e-7 * max(1.0, float(sv.max(initial=0.0)))]
        if not len(free):
            return
        u = V @ free[-1]
        text = []
        for c in range(n_piece):
            nodes = np.unique(self.mesh.cells[lab == c])
            U = u[:self.n].reshape(-1, self.dim)[nodes]
            if np.abs(U).max() > 1e-6 * np.abs(u).max():
                text.append(_describe(self.mesh.points[nodes], U, c, n_piece))
        raise MechanismError(f"the model can move without strain ({len(free)} way{'s' if len(free) > 1 else ''}): "
                             + ("; ".join(text) or "a reference point is not held") + ". Add supports or connections")

    def check_constraints(self) -> None:
        """Raise :class:`~toporlogy.fem.mesh.constraints.ConstraintError` if supports, connections and given
        displacements contradict each other in a load case."""
        self.reduce(self.loads()[0])

    # ------------------------------------------------------------------ as a structure (toporlogy.fem.structure)
    @property
    def grounded(self) -> bool:
        """Springs tie the model to the ground."""
        return bool(self.springs_K)

    def _is_bolt(self, name: str) -> bool:
        return any(r.label == f"bolt {name!r}" for r in self.rows)

    def unknowns(self) -> tuple[Unknowns, ...]:
        """The displacements of the nodes, then those of every reference point (displacements and rotations) and bolt
        (its shortening)."""
        axes = tuple("xyz"[:self.dim])
        out = [Unknowns("displacement", ("r", "y") if self.around else axes, "length", self.mesh.points)]
        for name, p in self.points.items():
            at, k = p.at[None], self.dim + self.n_rot
            if self._is_bolt(name):
                out.append(Unknowns("shortening", ("along",), "length", at, p.first, 1, name))
                continue
            out += [Unknowns("displacement", axes, "length", at, p.first, k, name),
                    Unknowns("rotation", ("z",) if self.dim == 2 else axes, "1", at, p.first + self.dim, k, name)]
        return tuple(out)

    def fingerprint(self) -> str:
        """Digest of everything that a solution depends on: mesh, materials, conditions, springs, masses, loads."""
        names, F = self.loads()
        return digest({
            **self._mean_volume(),
            "mesh": [self.mesh.element, self.mesh.points, self.mesh.cells], "plane": [self.plane, self.thickness],
            "degree": self.problem.degree, "D": self.problem.D, "of": self.material_of,
            "rho": [m.rho for m in self.materials], "heat": [[m.alpha for m in self.materials], self.thermal],
            "conditions": [[r.label, r.C, r.d] for r in self.rows],
            **({"contacts": [[p.name, p.relative, p.gap, p.mu, p.normals] for p in self.contacts]} if self.contacts
               else {}),
            "springs": [*self.springs_K, *self.inner], "masses": [[first, M] for first, M in self.point_mass],
            "cases": names, "F": F})

    def _mean_volume(self) -> dict[str, Any]:
        return {} if self.problem.volume is None else {"volume": self.problem.volume}

    def case_digests(self) -> dict[str, str]:
        """Load case → digest of what its solution depends on: the part with its materials, supports, connections and
        springs, and the loads, temperatures and given displacements of this case. The names of the cases and the other
        cases do not count."""
        names, F = self.loads()
        part = digest({
            **self._mean_volume(),
            "mesh": [self.mesh.element, self.mesh.points, self.mesh.cells], "plane": [self.plane, self.thickness],
            "degree": self.problem.degree, "D": self.problem.D, "of": self.material_of,
            "heat": [m.alpha for m in self.materials], "conditions": [r.C for r in self.rows],
            "springs": [*self.springs_K, *self.inner],
            **({"contacts": [[p.name, p.relative, p.gap, p.mu, p.normals] for p in self.contacts]} if self.contacts
               else {})})
        return {k: digest({"part": part, "F": F[:, c], "warmed": self.thermal.get(k),
                           "given": [r.d.get(k) for r in self.rows]}) for c, k in enumerate(names)}

    def supports(self) -> list[str]:
        """Names under which a solution has the reactions."""
        return [r.label for r in self.rows if r.support] + ["springs"] * bool(self.springs_K)

    # ------------------------------------------------------------------ solutions
    def solve(self, method: str = "auto") -> ModelSolution:
        """All load cases. ``method``: ``"direct"``, ``"iterative"`` (conjugate gradients with algebraic multigrid) or
        ``"auto"``: iterative above 100 000 unknowns in space and 600 000 in the plane, and direct after all if that
        does not converge in 150 iterations (thin walls). With nodes on the edges of the cells the iterative method
        works without the matrix (:mod:`toporlogy.fem.mesh.matrix_free`). ``info`` of the solution says what was done.
        The factors of a direct solution are kept and used again while the matrix stays the same (further load cases);
        :meth:`forget` frees them."""
        if method not in ("auto", "direct", "iterative"):
            raise ModelError(f"method: auto, direct or iterative, got {method!r}")
        names, F = self.loads()
        if not F.any() and not any(np.any(v) for r in self.rows for v in r.d.values()):
            raise ModelError("the model has no load")
        if self.contacts:
            if method == "iterative":
                raise ModelError("contact takes the direct method")
            from toporlogy.fem.mesh.touching import solve_touching
            self.check_motions()
            return solve_touching(self)
        self.check_motions()
        red = self.reduce(names)
        K = self._stiffness_for(method, len(red.masters))
        z, info = self._linear_solve(K, red.reduce_load(K, F), red, method)
        U = red.expand(z)
        U = np.broadcast_to(U if U.ndim == 2 else U[:, None], F.shape).copy()
        return ModelSolution(self, names, U, F, K, red, self._group_of(red), info)

    def reduce(self, cases: Sequence[str], locked: bool = True) -> Reduction:
        """All conditions of the load cases eliminated: u = T z + u0. ``locked``: see :meth:`constraints`."""
        C, self._groups = self.constraints(cases, locked)
        active = np.concatenate([self.problem.active, np.arange(self.n, self.n_total)])
        return C.eliminate(active, redundant="drop")

    def _group_of(self, red: Reduction) -> np.ndarray:
        return np.asarray(self._groups[red.rows] if len(red.rows) else np.zeros(0, int))

    def _iterates(self, method: str, n: int) -> bool:
        return method == "iterative" or (method == "auto" and n > (_ITERATE_3D if self.dim == 3 else _ITERATE_2D))

    def _stiffness_for(self, method: str, n: int) -> sp.csr_matrix | CellStiffness:
        """What a solution with ``n`` unknowns needs: the matrix, or products cell by cell where the iterative method
        can do without it."""
        if self._iterates(method, n) and self.mesh.ref.degree > 1 and why_not(self.problem) is None:
            return CellStiffness(self, (self._elasticities, self.material_of, self.factor) if self.axes is None else
                                 (self.problem.D, np.arange(self.mesh.n_cells), None))
        return self.stiffness()

    def _linear_solve(self, K: sp.csr_matrix | CellStiffness, f: np.ndarray, red: Reduction, method: str
                      ) -> tuple[np.ndarray, dict[str, Any]]:
        """Tᵀ K T z = f for the stiffness ``K`` of the whole model and the conditions ``red``."""
        n = len(red.masters)
        if not n:
            return np.zeros((0, f.shape[1])), {"method": "none", "unknowns": 0}
        note, free = {}, isinstance(K, CellStiffness)
        A: Any = LinearOperator((n, n), matvec=lambda z: red.T.T @ (K @ (red.T @ z)), dtype=float) if free else \
            red.reduce_matrix(K)
        if self._iterates(method, n):
            most = 400 if method == "iterative" else 150
            beside = self._following(red), self._rigid()
            try:
                z, report = solve_without_matrix(self.mesh, K, red.T, f, red.masters, *beside, max_iterations=most) \
                    if isinstance(K, CellStiffness) else \
                    solve_with_multigrid(self.mesh, A, f, red.masters, *beside, max_iterations=most)
                return z, {"method": "iterative", "matrix": not free, "unknowns": n, "iterations": report.iterations,
                           "residual": report.residual, "levels": report.levels, "report": report,
                           "solve": common_report(report, A, f, z, "spd")}
            except IterationError as e:
                if method == "iterative":
                    raise
                note = {"fallback": str(e)}
        K = red.reduce_matrix(K) if free else A
        fact, again = self.factors(K, red)
        z = fact.solve(f).reshape(f.shape)
        return z, {"method": "direct", "unknowns": n, "factors": "used again" if again else "new", **note,
                   "solve": common_report(fact, K, f, z, "spd")}

    def factors(self, K: sp.csr_matrix, red: Reduction) -> tuple[Factorization, bool]:
        """The factors of the stiffness ``K`` on the unknowns of ``red``, and whether they were there already."""
        key = digest({"K": K, "unknowns": red.masters})
        again = self._kept is not None and self._kept[0] == key
        if not again:
            self._kept = None                                                         # not two of them at the same time
            plain = red.pure_selection and self.n_total == self.n and not self.springs_K and not self.inner
            self._kept = key, self.problem.factorize(self.problem.K, red.masters) if plain else Factorization(K, "spd")
        assert self._kept is not None
        return self._kept[1], again

    def forget(self) -> ElasticModel:
        """Free the factors that :meth:`solve` keeps, and the matrix."""
        self._kept = None
        self.problem.forget()
        return self

    def _rigid(self) -> np.ndarray:
        """(n_total, 3 or 6) rigid motions of the whole model about the middle of the mesh, reference points included.
        """
        X = self.mesh.points
        c = X[self.mesh.used_nodes()].mean(axis=0)
        size = float(np.abs(X - c).max()) or 1.0
        t = self.dim
        k = 1 if t == 2 else 3
        V = np.zeros((self.n_total, t + k))
        V[:self.n] = np.concatenate([np.broadcast_to(np.eye(t), (len(X), t, t)), _arm((X - c) / size)],
                                    axis=2).reshape(self.n, -1)
        for name, p in self.points.items():
            if self._is_bolt(name):                                                          # its shortening: no motion
                continue
            V[p.first:p.first + t] = np.hstack([np.eye(t), _arm((p.at[None] - c) / size)[0]])
            V[p.first + t:p.first + t + k, t:] = np.eye(k) / size
        return V

    def modes(self, n: int = 6, shift: float | None = None, method: str = "auto", added: Any = None
              ) -> tuple[np.ndarray, np.ndarray]:
        """The ``n`` lowest natural frequencies (cycles per time) and shapes (n_nodes, dim, n) with unit modal mass.
        Without enough supports the rigid motions come first, with frequency zero. Loads and prescribed values play no
        part. ``method`` as in :meth:`solve`. ``added``: a matrix (n_total, n_total) that is added to the stiffness
        (:func:`~toporlogy.fem.mesh.stability.modes_under`); the direct method then."""
        from scipy.sparse.linalg import LinearOperator, eigsh
        if method not in ("auto", "direct", "iterative"):
            raise ModelError(f"method: auto, direct or iterative, got {method!r}")
        if self.contacts:
            raise ModelError("a part with faces that touch has no natural frequencies; tie them or leave them out")
        if added is not None:
            if method == "iterative":
                raise ModelError("modes with an added stiffness take the direct method")
            method = "direct"
        red = self.reduce(["load"])
        K = red.reduce_matrix(self.stiffness() if added is None else self.stiffness() + added)
        M = red.reduce_matrix(self.mass())
        if not M.nnz:
            raise ModelError("no region has a density (rho)")
        small = 1e-6 * float(np.abs(K.diagonal()).sum() / max(M.diagonal().sum(), 1e-300)) if shift is None else shift
        size = K.shape[0]
        n = min(int(n), size - 2)
        lam, Z = None, None
        if method == "iterative" or (method == "auto" and size > (_ITERATE_3D if self.dim == 3 else _ITERATE_2D)):
            try:
                self.check_motions()
                held = True
            except MechanismError:
                held = False
            try:
                lam, Z, _ = modes_with_multigrid(self.mesh, K, M, red.masters, self._following(red), self._rigid(), n,
                                                 0.0 if held and shift is None else small)
            except IterationError:
                if method == "iterative":
                    raise
        if lam is None or Z is None:
            fact = Factorization(sp.csr_matrix(K + small * M), "spd")
            op = LinearOperator(K.shape, matvec=lambda x: fact.solve(np.asarray(x).reshape(-1, 1)).ravel(), dtype=float)
            lam, Z = eigsh(K, n, M=M, sigma=-small, OPinv=op, which="LM", tol=1e-10,
                           v0=np.random.default_rng(0).normal(size=size), ncv=min(size - 1, max(2 * n + 1, 30)))
        order = np.argsort(lam)
        lam, Z = lam[order], Z[:, order]
        scale = float(np.abs(lam).max(initial=0.0))
        lam = np.where(np.abs(lam) < 1e-8 * scale, 0.0, lam)
        U = red.T @ Z
        return np.sqrt(np.maximum(lam, 0.0)) / (2.0 * np.pi), np.asarray(U[:self.n]).reshape(-1, self.dim, n)

    def _following(self, red: Reduction) -> np.ndarray:
        """(n_total,) unknowns that follow others (ties, rigid faces)."""
        out = np.zeros(self.n_total, bool)
        out[red.slaves] = np.diff(red.T.indptr)[red.slaves] > 0
        return out


def _arm(r: np.ndarray) -> np.ndarray:
    """(n, dim, 1 or 3) matrices with u = U + arm(r) θ for a small rotation θ: the columns of θ × r."""
    if r.shape[1] == 2:
        return np.stack([-r[:, 1], r[:, 0]], axis=1)[:, :, None]
    z = np.zeros(len(r))
    return np.stack([np.stack([z, r[:, 2], -r[:, 1]], axis=1), np.stack([-r[:, 2], z, r[:, 0]], axis=1),
                     np.stack([r[:, 1], -r[:, 0], z], axis=1)], axis=1)


def _cross(r: np.ndarray, F: np.ndarray, dim: int) -> np.ndarray:
    return np.array([r[0] * F[1] - r[1] * F[0]]) if dim == 2 else np.cross(r, F)


def _turn(dim: int, axis: Any, degrees: float) -> np.ndarray:
    from toporlogy.core.tensor import rotation_from_rotvec
    if dim == 2:
        c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
        return np.array([[c, -s], [s, c]])
    a = np.eye(3)["xyz".index(axis)] if isinstance(axis, str) else np.asarray(axis, float) / np.linalg.norm(axis)
    return np.asarray(rotation_from_rotvec(np.radians(degrees) * a))


def _place(v: np.ndarray, size: float) -> str:
    """A point in words; what is small against the ``size`` of the body is zero."""
    return "(" + ", ".join(f"{0.0 if abs(x) < 1e-6 * size else x:.4g}" for x in v) + ")"


def _along(v: np.ndarray) -> str:
    """A direction in words, either way round: an axis if it is one."""
    v = v / np.linalg.norm(v)
    k = int(np.argmax(np.abs(v)))
    return "xyz"[k] if abs(v[k]) > 1.0 - 1e-10 else _place(v * np.sign(v[k]), 1.0)


def _describe(X: np.ndarray, U: np.ndarray, piece: int, pieces: int) -> str:
    """The rigid motion U of the points X in words."""
    dim, c = X.shape[1], X.mean(axis=0)
    size = float(np.linalg.norm(X - c, axis=1).max())
    who = "the body" if pieces == 1 else f"piece {piece} (at {_place(c, size)})"
    R = np.concatenate([np.broadcast_to(np.eye(dim), (len(X), dim, dim)), _arm(X - c)], axis=2)
    q = np.linalg.lstsq(R.reshape(len(X) * dim, -1), U.ravel(), rcond=None)[0]
    t, w = q[:dim], q[dim:]
    if np.linalg.norm(w) * size < 1e-6 * np.linalg.norm(t):
        return f"{who} slides along {_along(t)}"
    if dim == 2:
        return f"{who} turns about the point {_place(c + np.array([-t[1], t[0]]) / w[0], size)}"
    return f"{who} turns about the axis through {_place(c + np.cross(w, t) / (w @ w), size)} along {_along(w)}"


def interface_facets(mesh: Mesh, a: str, b: str) -> np.ndarray:
    """Facets of the region ``a`` that it shares with the region ``b``."""
    for name in (a, b):
        if name not in mesh.regions:
            raise ModelError(f"no region {name!r}; the mesh has {', '.join(mesh.regions) or 'none'}")
    pairs, keys = mesh._all_facets()
    tag = mesh.cell_tags[pairs[:, 0]]
    _, back = np.unique(keys, axis=0, return_inverse=True)
    back = back.ravel()
    in_b = np.zeros(back.max() + 1, bool)
    in_b[back[tag == mesh.regions[b]]] = True
    out = pairs[(tag == mesh.regions[a]) & in_b[back]]
    if not len(out):
        raise ModelError(f"the regions {a!r} and {b!r} do not touch")
    return np.asarray(out)


def cut_open(mesh: Mesh, facets: np.ndarray, name: str = "cut") -> Mesh:
    """The mesh with its inside facets ``facets`` (cell, facet) opened: the cells on the other side get nodes of their
    own. The two sides are the facet sets ``name_a`` (the given facets) and ``name_b``. The cut must go through the
    whole part (a bolt shank from side to side)."""
    f = np.asarray(facets, np.int64).reshape(-1, 2)
    pairs, keys = mesh._all_facets()
    _, back = np.unique(keys, axis=0, return_inverse=True)
    back = back.ravel()
    index = f[:, 0] * len(mesh.ref.facets) + f[:, 1]
    face = back[index]
    other = np.flatnonzero(np.isin(back, face) & ~np.isin(np.arange(len(back)), index))
    if len(other) != len(f):
        raise ModelError("a cut needs facets inside the mesh, each given once")
    order = np.argsort(back[other], kind="stable")[np.argsort(np.argsort(face, kind="stable"), kind="stable")]
    fb = pairs[other[order]]
    from scipy.sparse.csgraph import connected_components
    inner = np.ones(len(back), bool)
    inner[np.isin(back, face)] = False
    P = sp.csr_matrix((np.ones(int(inner.sum())), (pairs[inner, 0], back[inner])), shape=(mesh.n_cells, back.max() + 1))
    _, lab = connected_components(P @ P.T, directed=False)
    side_b = np.isin(lab, np.unique(lab[fb[:, 0]]))
    if side_b[f[:, 0]].any():
        raise ModelError("the cut does not separate the part: cells beside it are still joined around its edge")
    nodes = np.unique(mesh.facet_nodes(f))
    new = np.arange(mesh.n_nodes)
    new[nodes] = mesh.n_nodes + np.arange(len(nodes))
    cells = mesh.cells.copy()
    cells[side_b] = new[cells[side_b]]
    out = replace(mesh, points=np.vstack([mesh.points, mesh.points[nodes]]), cells=cells,
                  cell_tags=mesh.cell_tags.copy(), facet_sets={**mesh.facet_sets, f"{name}_a": f, f"{name}_b": fb},
                  node_sets={k: np.union1d(v, new[np.intersect1d(v, nodes)]) for k, v in mesh.node_sets.items()})
    for k in (f"{name}_a", f"{name}_b"):
        out.node_sets[k] = np.unique(out.facet_nodes(out.facet_sets[k]))
    return out


@dataclass
class ModelSolution:
    """Displacements of all load cases, reactions per support, balance. ``case`` is a name; the first case by default.
    """

    model: ElasticModel
    names: list[str]
    U: np.ndarray                                                                # (n_total, cases)
    F: np.ndarray
    K: sp.csr_matrix | CellStiffness                                        # the matrix, or products cell by cell
    reduction: Reduction
    group: np.ndarray                                                            # support of each equation that is used
    info: dict[str, Any] = field(default_factory=dict)
    thermal: dict[str, np.ndarray] = field(default_factory=dict)       # case → change of temperature, as in the model
    made_of: dict[str, dict[str, float]] = field(default_factory=dict)           # combination → load cases, factors

    def __post_init__(self) -> None:
        self.thermal = {**{k: v for k, v in self.model.thermal.items() if k in self.names}, **self.thermal}
        self.made_of = {**{k: {k: 1.0} for k in self.names}, **self.made_of}
        r = np.asarray(self.K @ self.U) - self.F
        self.multipliers, self.multiplier_residual = self.reduction.multipliers(r)

    def combined(self, combinations: Mapping[str, Mapping[str, float]]) -> ModelSolution:
        """The solution with more cases: every combination is a sum of cases with factors. Nothing is solved again."""
        U, F, names, thermal = [self.U], [self.F], list(self.names), dict(self.thermal)
        made_of = dict(self.made_of)
        for name, factors in combinations.items():
            if name in names:
                raise ModelError(f"there is a load case {name!r} already")
            if not factors:
                raise ModelError(f"the combination {name!r} is empty")
            w = np.zeros(len(self.names))
            for case, f in factors.items():
                w[self._c(case)] += float(f)
            U.append((self.U @ w)[:, None])
            F.append((self.F @ w)[:, None])
            hot = [float(f) * self.thermal[c] for c, f in factors.items() if c in self.thermal]
            if hot:
                thermal[name] = self.model._sum(hot)
            names.append(name)
            made_of[name] = {}
            for case, f in factors.items():
                for k, v in self.made_of[case].items():
                    made_of[name][k] = made_of[name].get(k, 0.0) + float(f) * v
        return ModelSolution(self.model, names, np.hstack(U), np.hstack(F), self.K, self.reduction, self.group,
                             self.info, thermal, made_of)

    def _c(self, case: str | None) -> int:
        if case is None:
            return 0
        if case not in self.names:
            raise ModelError(f"no load case {case!r}; there are {', '.join(self.names)}")
        return self.names.index(case)

    def displacement(self, case: str | None = None) -> np.ndarray:
        """(n_nodes, dim)"""
        return np.asarray(self.U[:self.model.n, self._c(case)].reshape(-1, self.model.dim))

    def vector(self, case: str | None = None) -> np.ndarray:
        """All displacements of the mesh as one vector."""
        return np.asarray(self.U[:self.model.n, self._c(case)])

    def remote(self, name: str, case: str | None = None) -> np.ndarray:
        """Displacements and rotations of a reference point; of a bolt its shortening and force."""
        p = self.model._point(name)
        c = self._c(case)
        if self.model._is_bolt(name):
            force = -sum(float((self._row_force(g, c))[p.first]) for g, r in enumerate(self.model.rows)
                         if r.label == f"bolt {name!r}")
            return np.array([self.U[p.first, c], force])
        return np.asarray(self.U[p.first:p.first + self.model.dim + self.model.n_rot, c])

    def bolt(self, name: str, case: str | None = None) -> dict[str, float]:
        """What the shank of a tightened bolt carries where it is cut: ``tension``, ``shear``, ``bending`` about the
        middle of the cut and ``torsion``, and its ``shortening``."""
        m, c = self.model, self._c(case)
        p = m._point(name)
        if not m._is_bolt(name):
            raise ModelError(f"{name!r} is no bolt")
        f = -sum((self._row_force(g, c) for g, r in enumerate(m.rows) if r.label == f"bolt {name!r}"),
                 np.zeros(m.n_total))
        half = np.zeros(m.n_total)
        dof = (m.dim * m.nodes(f"{name}_a")[:, None] + np.arange(m.dim)).ravel()
        half[dof] = f[dof]                                                              # of the cut on the half a
        F, M = resultant(m.unknowns()[:1], -half[:m.n], p.at)
        fg, _ = m.problem.facet_geometry(m.facets(f"{name}_a"))
        n = np.einsum("fqi,fq->i", fg.normal, fg.dS)
        n /= np.linalg.norm(n)
        N = float(F @ n)
        along = float(M @ n) if m.dim == 3 else 0.0
        return {"tension": N, "shear": float(np.linalg.norm(F - N * n)),
                "bending": float(np.linalg.norm(M - along * n)) if m.dim == 3 else float(abs(M[0])),
                "torsion": along, "shortening": float(self.U[p.first, c])}

    def _row_force(self, g: int, c: int) -> np.ndarray:
        """Force of one group of equations on all unknowns."""
        on = self.group == g
        return np.asarray(self.reduction.C_used[on].T @ self.multipliers[on, c])

    def _resultant(self, f: np.ndarray, about: Any = None, case: int = 0) -> tuple[np.ndarray, np.ndarray]:
        """Force and moment of the nodal forces ``f``; small displacements: at the places of the undeformed body."""
        return resultant(self.model.unknowns(), f, about)

    @property
    def large(self) -> bool:
        """Forces act on the deformed body (:class:`~toporlogy.fem.mesh.part_history.HistorySolution`); not here."""
        return False

    def supports(self) -> list[str]:
        return self.model.supports()

    def reaction(self, support: str | None = None, case: str | None = None, about: Any = None
                 ) -> tuple[np.ndarray, np.ndarray]:
        """Force and moment (about ``about``, default the origin) that a support exerts on the body; without a name all
        supports together. Where two supports hold the same component of a node, the first one carries it."""
        c = self._c(case)
        f = np.zeros(self.model.n_total)
        known = self.supports()
        if support is not None and support not in known:
            raise ModelError(f"no support {support!r}; there are {', '.join(known) or 'none'}")
        for g, r in enumerate(self.model.rows):
            if r.support and support in (None, r.label):
                f += self._row_force(g, c)
        if support in (None, "springs"):
            for S in self.model.springs_K:
                S = S.copy()
                S.resize((self.model.n_total, self.model.n_total))
                f -= S @ self.U[:, c]
        return self._resultant(f, about, c)

    def balance(self, case: str | None = None) -> dict[str, Any]:
        """Applied and supporting forces and moments about the origin, and what is left over in parts of the sum of all
        nodal loads. Cyclic conditions carry forces from one side of the sector to the other and are counted with the
        supports."""
        c = self._c(case)
        load = self._resultant(self.F[:, c], None, c)
        held = self.reaction(None, case)
        extra = np.zeros(self.model.n_total)
        for g, r in enumerate(self.model.rows):
            if not r.support:
                extra += self._row_force(g, c)
        inner = self._resultant(extra, None, c)
        size = self._forces(c)
        span = float(np.ptp(self.model.mesh.points, axis=0).max())
        rest = (load[0] + held[0] + inner[0], load[1] + held[1] + inner[1])
        if float(np.abs(rest[0]).max()) > 1e-9 * size:                 # a part that is only moved: rounding of nothing
            size = max(size, 1e-9 * float((abs(self.K) @ np.abs(self.U[:, c])).sum()))
        return {"load": load, "supports": held, "connections": inner,
                "force error": float(np.abs(rest[0]).max() / size),
                "moment error": float(np.abs(rest[1]).max() / (size * max(span, float(np.abs(
                    self.model.mesh.points).max()))))}

    def _forces(self, c: int) -> float:
        """The size that the balance of a case is compared with."""
        return float(np.abs(self.F[:, c]).sum()) or float(np.abs(self.multipliers[:, c]).sum()) or 1.0

    def energy(self, case: str | None = None) -> float:
        """Strain energy of the body and the springs, ½ uᵀ K u − ∫ σ₀ : ε + … (thermal parts included)."""
        c = self._c(case)
        u = self.U[:, c]
        e0 = self.model._thermal_strain(self.thermal.get(self.names[c]))
        w = 0.5 * float(u @ (self.K @ u))
        if e0 is None:
            return w
        pr = self.model.problem
        D = np.broadcast_to(pr.D, (self.model.mesh.n_cells, pr.k, pr.k))
        dv = pr.geom.dV * (self.model.thickness if self.model.dim == 2 else 1.0)
        eps, _ = pr.strain(self.vector(case))
        s0 = np.einsum("ekl,eql->eqk", D, e0)
        w -= float(np.einsum("eqk,eqk,eq->", s0, eps - 0.5 * e0, dv))
        across = self._held_across(self.names[c], pr.geom, slice(None))
        return w if across is None else w + float(np.einsum("eq,eq,eq->", across[0], across[1], 0.5 * dv))

    def _held_across(self, case: str, g: kn.Geometry, pick: Any) -> tuple[np.ndarray, np.ndarray] | None:
        """(E α ΔT, α ΔT) at the points of a heated part in plane strain: what keeps it from growing across the plane.
        None for other parts, and zero where the material has a matrix D."""
        m = self.model
        if m.dim == 3 or m.plane != "strain" or case not in self.thermal:
            return None
        free = np.array([0.0 if v.D is not None else float(np.max(v.alpha)) for v in m.materials])
        of = m.material_of[pick]
        E = np.array([v.E for v in m.materials])[of] * (1.0 if m.factor is None else m.factor[pick])
        T = m._warmth(self.thermal[case], pick) @ g.N.T
        return (E * free[of])[:, None] * T, free[of][:, None] * T

    def stress(self, case: str | None = None, degree: int | None = None, geometry: kn.Geometry | None = None,
               cells: np.ndarray | None = None) -> np.ndarray:
        """Voigt stress (cells, points, k) at the points of a quadrature rule (default that of the stiffness), or of a
        ``geometry`` that is there already; ``cells``: the cells it belongs to (default all). k = 6, in the plane 3, of
        a body of revolution 4 (xx, yy, zz, xy)."""
        pr, c = self.model.problem, self.names[self._c(case)]
        parts = pr.pieces() if geometry is None and cells is None else [None]
        if len(parts) > 1:
            return np.concatenate([self.stress(case, degree, None, p) for p in parts])
        pick: Any = slice(None) if cells is None else cells
        nodes, g = pr.mesh.cells[pick], geometry
        if g is None:
            q = pr.rule if degree is None else kn.rule(pr.ref.cell, degree)
            g = pr.geom if degree is None and cells is None else kn.geometry(pr.ref, pr.mesh.points[nodes], q)
        eps = pr.strain_of(g, self.vector(case)[:pr.ndof].reshape(-1, pr.ncomp)[nodes], pick)
        if c in self.thermal:
            a = self.model.expansions(pick)
            eps -= pr.free_strain((self.model._warmth(self.thermal[c], pick) @ g.N.T)[..., None] * a[:, None, :], g,
                                  pick)
        D = pr.D if pr.D.ndim == 2 else pr.D[pick]
        return np.asarray(eps @ np.swapaxes(D, -1, -2))

    def full_stress(self, case: str | None = None, degree: int | None = None, geometry: kn.Geometry | None = None,
                    cells: np.ndarray | None = None) -> np.ndarray:
        """:meth:`stress` with all that is not zero: in plane strain k = 4 (xx, yy, zz, xy) with the stress across the
        plane, σ_zz = ν (σ_xx + σ_yy) − E α ΔT."""
        s, m = self.stress(case, degree, geometry, cells), self.model
        if m.dim == 3 or m.plane != "strain":
            return s
        pick: Any = slice(None) if cells is None else cells
        nu = np.array([v.nu for v in m.materials])[m.material_of[pick]][:, None]
        zz = nu * (s[..., 0] + s[..., 1])
        if self.thermal:
            g = geometry
            if g is None:
                g = m.problem.geom if degree is None and cells is None else kn.geometry(
                    m.mesh.ref, m.mesh.points[m.mesh.cells[pick]],
                    m.problem.rule if degree is None else kn.rule(m.mesh.ref.cell, degree))
            across = self._held_across(self.names[self._c(case)], g, pick)
            zz = zz if across is None else zz - across[0]
        return np.stack([s[..., 0], s[..., 1], zz, s[..., 2]], axis=-1)
