"""Meshes of several kinds of cells, and a part on one of them.

    m = BlockMesh(points, {"H8": hexahedra, "P5": pyramids, "T4": tetrahedra}, tags={"H8": [...], ...})
    m = read_blocks("part.msh")
    b = BlockModel(m.second_degree(), {"part": Elastic(E=210e3, nu=0.3)})
    b.fix(b.mesh.facets_where(lambda X: X[:, 0] < 1e-9)).traction(b.mesh.facet_sets["end"], (0, 0, -1.0))
    static_solution(b)

**The mesh** (:class:`BlockMesh`) holds points in space and any of the cells of
:func:`~toporlogy.fem.mesh.cells.cell_kinds`: lines, triangles, quadrilaterals, tetrahedra, prisms, pyramids, bricks.
That a cell can be stored, read or written does not say that anything can be calculated on it: :func:`cell_support` says
which can.

Solid cells fit together if the faces they share are the same: triangles T3 with quadrilaterals Q4, or T6 with one of Q8
and Q9. A mesh in which they are not is refused. The order of the nodes is that of gmsh.

**A part** (:class:`BlockModel`) is a :class:`~toporlogy.fem.structure.LinearStructure` on the solid cells, with an
elastic material for each tag, supports, tractions, weight; small strains, plain displacement elements. Cells of the
first degree lock in bending and near ν = 1/2. On prisms and pyramids that are not affine the products of two gradients
are rational: no rule is exact, constant stresses still are (patch tests to 1e-10). All that
:class:`~toporlogy.fem.mesh.model.ElasticModel` can do beyond this it does on meshes of one kind of cell only."""
from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.digest import digest
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.cells import CELL_EDGES, CELL_FACES, QUAD_FACES, SOLID_CELLS, cell_kind, cell_kinds, faces
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.directions import turned_stiffness, turned_strain
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.structure import Unknowns

__all__ = ["BlockMesh", "BlockModel", "Facets", "FlatModel", "cell_support", "swept", "transition"]

Facets = dict[str, np.ndarray]
"""{kind of cell: (f, 2) cell and local face}."""
_SECOND = {"L2": ("L3", "L3"), "T3": ("T6", "T6"), "Q4": ("Q8", "Q9"), "T4": ("T10", "T10"), "W6": ("W15", "W18"),
           "P5": ("P13", "P14"), "H8": ("H20", "H27")}


def cell_support() -> dict[str, dict[str, bool]]:
    """For every kind of cell what this library does with it: ``stored`` in a :class:`BlockMesh`, ``integrated``
    (functions and points), ``solid`` (a formulation in :class:`BlockModel`), ``plane`` (in :class:`FlatModel`), ``one
    kind`` (a :class:`Mesh` of it alone, with all that :class:`~toporlogy.fem.mesh.model.ElasticModel` has), ``shell``
    (:class:`~toporlogy.fem.laminated_shell.LaminatedShell` for Q4,
    :class:`~toporlogy.fem.shell_triangles.TriangleShell` for T3 and
    :class:`~toporlogy.fem.shell_triangles.SixNodeShell` for T6)."""
    from toporlogy.fem.mesh.reference import ELEMENTS
    return {k: {"stored": True, "integrated": True, "solid": k in SOLID_CELLS, "plane": cell_kind(k).dim == 2,
                "shell": k in ("T3", "Q4", "T6"),
                "one kind": k in ELEMENTS and k[0] != "L"} for k in cell_kinds()}


# ------------------------------------------------------------------------------------------------ the mesh
@dataclass(eq=False)
class BlockMesh:
    """``points`` (n, 3); ``cells``: {kind of cell: (m, nodes)}; ``tags``: {kind: (m,)} numbers of the regions, whose
    names are in ``regions``; ``facet_sets``: {name: {kind: (f, 2) cells and local faces}}; ``node_sets``: {name: (n,)}.
    :attr:`boundary` lists the faces of solid cells that have no neighbour."""

    points: np.ndarray
    cells: dict[str, np.ndarray]
    tags: dict[str, np.ndarray] = field(default_factory=dict)
    regions: dict[str, int] = field(default_factory=dict)
    facet_sets: dict[str, Facets] = field(default_factory=dict)
    node_sets: dict[str, np.ndarray] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.points = np.asarray(self.points, float)
        self.cells = {k: np.asarray(v, np.int64) for k, v in self.cells.items() if len(v)}
        if self.points.ndim != 2 or self.points.shape[1] != 3 or not self.cells:
            raise ValueError("points (n, 3) and at least one block of cells")
        for k, c in self.cells.items():
            e = cell_kind(k)
            if c.ndim != 2 or c.shape[1] != e.n_nodes or c.min() < 0 or c.max() >= len(self.points):
                raise ValueError(f"{k}: cells of {e.n_nodes} node numbers below {len(self.points)}, got {c.shape}")
        kinds = {f for k in self.solids for f, _ in faces(k)}
        if len(kinds & {"T3", "T6"}) > 1 or len(kinds & {"Q4", "Q8", "Q9"}) > 1 or \
                kinds in ({"T3", "Q8"}, {"T3", "Q9"}, {"T6", "Q4"}):
            raise ValueError(f"cells {', '.join(self.solids)} have faces {', '.join(sorted(kinds))}, which leave gaps "
                             "between them; second_degree() raises cells of the first degree together")
        self.tags = {k: np.asarray(self.tags.get(k, np.zeros(len(c))), np.int64).reshape(len(c))
                     for k, c in self.cells.items()}

    @classmethod
    def of(cls, m: Mesh) -> BlockMesh:
        """A mesh of one kind of cell, with its sets; plane ones get z = 0."""
        X = np.zeros((m.n_nodes, 3))
        X[:, :m.dim] = m.points
        return cls(X, {m.element: m.cells}, {m.element: m.cell_tags}, dict(m.regions),
                   {n: {m.element: f} for n, f in m.facet_sets.items()}, dict(m.node_sets))

    def alone(self) -> Mesh:
        """The :class:`Mesh` of the solid cells if they are of one kind that it knows; names of regions and sets
        stay."""
        if len(self.solids) != 1:
            raise ValueError(f"solid cells of {len(self.solids)} kinds: {', '.join(self.solids) or 'none'}")
        k = self.solids[0]
        used = np.unique(self.cells[k])
        new = np.full(self.n_nodes, -1)
        new[used] = np.arange(len(used))
        sets = {n: new[v][new[v] >= 0] for n, v in self.node_sets.items()}
        return Mesh(self.points[used], new[self.cells[k]], k, self.tags[k],
                    {n: f[k] for n, f in self.facet_sets.items() if k in f}, sets, dict(self.regions))

    @property
    def solids(self) -> tuple[str, ...]:
        return tuple(k for k in self.cells if k in SOLID_CELLS)

    @property
    def n_nodes(self) -> int:
        return len(self.points)

    @property
    def n_cells(self) -> int:
        return sum(len(c) for c in self.cells.values())

    def _all_faces(self) -> tuple[list[str], np.ndarray, np.ndarray]:
        """Kinds, (block, cell, face) and the sorted corners, −1 for the fourth of a triangle, for all solid cells."""
        rows, keys = [], []
        for b, k in enumerate(self.solids):
            c = self.cells[k]
            for j, f in enumerate(CELL_FACES[cell_kind(k).cell]):
                keys.append(np.column_stack([np.sort(c[:, f], axis=1), np.full((len(c), 4 - len(f)), -1)]))
                rows.append(np.column_stack([np.full(len(c), b), np.arange(len(c)), np.full(len(c), j)]))
        if not rows:
            raise ValueError("the mesh has no solid cells")
        return list(self.solids), np.concatenate(rows), np.concatenate(keys)

    @cached_property
    def boundary(self) -> Facets:
        """The faces of solid cells with one cell. A face with more than two is an error."""
        names, R, V = self._all_faces()
        _, inv, n = np.unique(V, axis=0, return_inverse=True, return_counts=True)
        n = n[inv.reshape(-1)]
        if n.max() > 2:
            raise ValueError("a face belongs to more than two cells")
        one = R[n == 1]
        return {k: one[one[:, 0] == b, 1:] for b, k in enumerate(names) if (one[:, 0] == b).any()}

    def facets_with(self, corners: np.ndarray) -> tuple[Facets, np.ndarray]:
        """The faces of solid cells with given corners (f, 3 or 4), and which of these are a face of no cell. Between
        two cells the first counts."""
        names, R, V = self._all_faces()
        q = np.sort(np.asarray(corners, np.int64), axis=1)
        q = np.column_stack([q, np.full((len(q), 4 - q.shape[1]), -1)])
        u, first, inv = np.unique(np.concatenate([V, q]), axis=0, return_index=True, return_inverse=True)
        at = first[inv.reshape(-1)[len(V):]]
        hit = at < len(V)
        got = R[at[hit]]
        return {k: np.unique(got[got[:, 0] == b, 1:], axis=0) for b, k in enumerate(names)
                if (got[:, 0] == b).any()}, ~hit

    def facet_nodes(self, kind: str, facets: np.ndarray) -> Iterator[tuple[str, np.ndarray, np.ndarray]]:
        """(element of the face, rows of ``facets``, their nodes), one for each local face that occurs."""
        f = np.asarray(facets, np.int64).reshape(-1, 2)
        for j, (name, nodes) in enumerate(faces(kind)):
            on = np.flatnonzero(f[:, 1] == j)
            if len(on):
                yield name, on, self.cells[kind][f[on, 0]][:, nodes]

    def nodes_on(self, facets: Mapping[str, np.ndarray]) -> np.ndarray:
        """Numbers of the nodes of faces."""
        got = [n.ravel() for k, f in facets.items() for _, _, n in self.facet_nodes(k, f)]
        if not got:
            raise ValueError("no facet")
        return np.unique(np.concatenate(got))

    def facets_where(self, where: Callable[[np.ndarray], Any]) -> Facets:
        """Boundary faces all of whose nodes satisfy a condition on their places."""
        ok = np.asarray(where(self.points), bool)
        out = {}
        for k, f in self.boundary.items():
            keep = np.zeros(len(f), bool)
            for _, on, nodes in self.facet_nodes(k, f):
                keep[on] = ok[nodes].all(axis=1)
            if keep.any():
                out[k] = f[keep]
        return out

    def measure(self) -> dict[str, float]:
        """{kind: volume, area or length of its cells}."""
        out = {}
        for k, c in self.cells.items():
            e = cell_kind(k)
            q = rule(e.cell, 3 * e.degree)
            J = np.einsum("eni,qnj->eqij", self.points[c], e.grad(q.points))
            if e.dim == 3:
                d = np.linalg.det(J)
            else:
                d = np.sqrt(np.linalg.det(np.swapaxes(J, -1, -2) @ J))
            out[k] = float((d @ q.weights).sum())
        return out

    def second_degree(self, full: bool = True) -> BlockMesh:
        """The same cells with nodes at the middles of the edges and, if ``full``, of faces with four sides and of
        bricks: W18, P14, H27 and Q9, else W15, P13, H20 and Q8."""
        if any(cell_kind(k).degree == 2 for k in self.cells):
            raise ValueError("the mesh has cells of the second degree already")
        groups: list[np.ndarray] = []
        for k, c in self.cells.items():
            cell = cell_kind(k).cell
            groups += [np.column_stack([np.sort(c[:, e], axis=1), np.full((len(c), 2), -1)]) for e in CELL_EDGES[cell]]
            groups += [np.sort(c[:, q], axis=1) for q in QUAD_FACES[cell] if full]
        u, inv = np.unique(np.concatenate(groups), axis=0, return_inverse=True)
        inv = inv.reshape(-1) + self.n_nodes
        w = (u >= 0).astype(float)
        X = [self.points, np.einsum("ij,ijk->ik", w, self.points[np.maximum(u, 0)]) / w.sum(axis=1)[:, None]]
        cells, at, n = {}, 0, self.n_nodes + len(u)
        for k, c in self.cells.items():
            cell = cell_kind(k).cell
            cols = [c]
            for _ in range(len(CELL_EDGES[cell]) + (len(QUAD_FACES[cell]) if full else 0)):
                cols.append(inv[at:at + len(c), None])
                at += len(c)
            if cell == "hex" and full:
                cols.append(np.arange(n, n + len(c))[:, None])
                X.append(self.points[c].mean(axis=1))
                n += len(c)
            cells[_SECOND[k][full]] = np.concatenate(cols, axis=1)

        def named(d: Mapping[str, np.ndarray]) -> dict[str, np.ndarray]:
            return {_SECOND[k][full]: v for k, v in d.items()}
        return BlockMesh(np.concatenate(X), cells, named(self.tags), dict(self.regions),
                         {n: named(f) for n, f in self.facet_sets.items()}, dict(self.node_sets))


def swept(m: Mesh, stations: Any, place: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
          full: bool = True, closed: bool = False) -> BlockMesh:
    """A plane mesh T3, T6, Q4 or Q9 pushed through ``stations`` (rows + 1 increasing numbers s): prisms and bricks of
    its degree. ``place(X, s)`` puts the points X (n, 2) at the stations s (n,) into space, (X, s) → (x, y, s) if
    nothing is given; the nodes of the second degree are placed by it, too, so that a round part gets round cells.
    ``full`` as in :meth:`BlockMesh.second_degree`. ``closed``: the last station is the first one again. Regions stay;
    facet sets get the names of the plane mesh, and "start" and "end" are the two ends of an open part."""
    kinds = {"T3": ("W6", "W6"), "Q4": ("H8", "H8"), "T6": ("W15", "W18"), "Q9": ("H20", "H27")}
    if m.element not in kinds or m.dim != 2:
        raise ValueError(f"a plane mesh {', '.join(kinds)} is needed, got {m.element}")
    s = np.asarray(stations, float)
    if s.ndim != 1 or len(s) < 2 or (np.diff(s) <= 0).any():
        raise ValueError("stations: increasing numbers, one more than rows")
    r, e, rows = m.ref.degree, cell_kind(kinds[m.element][full]), len(s) - 1
    t = s if r == 1 else np.sort(np.concatenate([s, 0.5 * (s[1:] + s[:-1])]))
    layers = len(t) - (1 if closed else 0)
    X, S = np.tile(m.points, (layers, 1)), np.repeat(t[:layers], m.n_nodes)
    P = np.column_stack([X, S]) if place is None else np.asarray(place(X, S), float)
    # the node of the plane cell and the layer of every node of the solid cell; prisms and bricks have z in [−1, 1]
    flat = np.array([int(np.linalg.norm(m.ref.nodes - v[:2], axis=1).argmin()) for v in e.nodes])
    level = np.rint((e.nodes[:, 2] + 1.0) * 0.5 * r).astype(int)
    middle = e.grad(e.nodes[:e.n_vertices].mean(axis=0)[None])[0]
    for high in (level, r - level):                                  # a place that mirrors: the cell stands on its head
        k = (np.arange(rows)[:, None] * r + high) % layers if closed else np.arange(rows)[:, None] * r + high
        cells = (k[:, None, :] * m.n_nodes + m.cells[:, flat][None]).reshape(-1, e.n_nodes)
        if np.linalg.det(np.einsum("ni,nj->ij", P[cells[0]], middle)) > 0:
            break
    n, corners = m.n_cells, CELL_FACES[e.cell]
    sides = [next(j for j, g in enumerate(corners) if {int(flat[v]) for v in g} == set(f[:2])) for f in m.ref.facets]
    sets = {name: {e.name: np.stack([(f[:, 0] + n * np.arange(rows)[:, None]).ravel(),
                                     np.tile(np.array(sides)[f[:, 1]], rows)], axis=1)}
            for name, f in m.facet_sets.items() if len(f)}
    if not closed:
        first, last = (next(j for j, g in enumerate(corners) if all(high[v] == q for v in g)) for q in (0, r))
        sets |= {"start": {e.name: np.column_stack([np.arange(n), np.full(n, first)])},
                 "end": {e.name: np.column_stack([np.arange(n) + n * (rows - 1), np.full(n, last)])}}
    used = np.unique(cells)
    new = np.full(len(P), -1)
    new[used] = np.arange(len(used))
    return BlockMesh(P[used], {e.name: new[cells]}, {e.name: np.tile(m.cell_tags, rows)}, dict(m.regions), sets)


def transition(m: Mesh, tets: np.ndarray) -> BlockMesh:
    """A mesh of bricks H8 in which the cells ``tets`` (a mask) become tetrahedra, with pyramids at the faces they share
    with bricks: each gets a point in its middle and six pyramids around it, and a pyramid that stands on no brick is
    cut in two along the diagonal through the lowest node number, the same from both sides."""
    if m.element != "H8":
        raise ValueError(f"a mesh of bricks H8 is needed, got {m.element}")
    on = np.asarray(tets, bool)
    if on.shape != (m.n_cells,):
        raise ValueError(f"tets: one value for each of the {m.n_cells} cells")
    X = m.points[m.cells[on]].mean(axis=1)
    top = np.full(m.n_cells, -1)
    top[on] = m.n_nodes + np.arange(int(on.sum()))
    owner: dict[tuple[int, ...], list[int]] = {}
    for c in range(m.n_cells):
        for f in CELL_FACES["hex"]:
            owner.setdefault(tuple(sorted(m.cells[c, list(f)].tolist())), []).append(c)
    pyramids, tetra, tp, tt = [], [], [], []
    for c in np.flatnonzero(on).tolist():
        for f in CELL_FACES["hex"]:
            q = m.cells[c, list(f)][::-1].tolist()                                      # seen from the middle: inwards
            other = [o for o in owner[tuple(sorted(q))] if o != c]
            if other and not on[other[0]]:
                pyramids.append([*q, int(top[c])])
                tp.append(int(m.cell_tags[c]))
                continue
            low = q.index(min(q))
            q = q[low:] + q[:low]
            tetra += [[q[0], q[1], q[2], int(top[c])], [q[0], q[2], q[3], int(top[c])]]
            tt += [int(m.cell_tags[c])] * 2
    cells = {"H8": m.cells[~on], "P5": np.array(pyramids, np.int64).reshape(-1, 5),
             "T4": np.array(tetra, np.int64).reshape(-1, 4)}
    tags = {"H8": m.cell_tags[~on], "P5": np.array(tp, np.int64), "T4": np.array(tt, np.int64)}
    return BlockMesh(np.concatenate([m.points, X]), cells, {k: t for k, t in tags.items() if len(t)}, dict(m.regions))


# ------------------------------------------------------------------------------------------------ the part
class BlockModel:
    """A part on the solid cells of a :class:`BlockMesh` (notes of the module). ``materials``: one, or {region:
    material}; ``finer``: degree of the points of integration beyond the usual one, for cells that are far from affine
    (there the products of two gradients are rational and no rule is exact). ``axes``: {kind: (cells, 3, 3)} directions
    1, 2, 3 of the material in every cell, as rows; ``D`` and ``alpha`` are then given in them. ``points``: {kind: rule}
    that is taken for everything instead of the usual one, as another program does it. ``incompatible``: kinds of cells
    (H8) that get the modes 1 − ξ², 1 − η², 1 − ζ² for each displacement, so that they bend without shear (Taylor,
    Beresford and Wilson 1976: with the Jacobian of the middle, which keeps the patch test). ``folded``: cells whose
    Jacobian is negative at a node are taken if it is positive at the points of integration, as other programs take
    them; the solution near such a cell is not to be trusted."""

    kind = "spd"
    grounded = False

    def __init__(self, mesh: BlockMesh, materials: Elastic | Mapping[str, Elastic], finer: int = 0,
                 axes: Mapping[str, np.ndarray] | None = None, points: Mapping[str, QuadratureRule] | None = None,
                 incompatible: Sequence[str] = (), folded: bool = False) -> None:
        self.mesh, self.n, self.finer, self.folded = mesh, 3 * mesh.n_nodes, int(finer), bool(folded)
        self.axes = {k: np.asarray(v, float) for k, v in (axes or {}).items()}
        self.points, self.incompatible = dict(points or {}), tuple(incompatible)
        if set(self.incompatible) - {"H8"}:
            raise ValueError("incompatible modes are for H8 cells")
        other = [k for k in mesh.cells if k not in mesh.solids]
        if other or not mesh.solids:
            raise ValueError(f"solid cells are needed; the mesh has {', '.join(other) or 'none'}")
        odd = [k for k, v in self.axes.items() if v.shape != (len(mesh.cells.get(k, ())), 3, 3)]
        if odd:
            raise ValueError(f"axes: three directions for each cell of the kind {odd[0]}")
        if isinstance(materials, Elastic):
            self._of = {k: [(materials, np.arange(len(c)))] for k, c in mesh.cells.items()}
        else:
            unknown = set(materials) - set(mesh.regions)
            if unknown:
                raise ValueError(f"no region {sorted(unknown)[0]!r}; the mesh has {', '.join(mesh.regions) or 'none'}")
            self._of = {k: [(q, np.flatnonzero(mesh.tags[k] == mesh.regions[n])) for n, q in materials.items()]
                        for k in mesh.cells}
            left = sum(len(c) for c in mesh.cells.values()) - sum(len(i) for v in self._of.values() for _, i in v)
            if left:
                raise ValueError(f"{left} cells have no material")
        self._held: dict[int, float] = {}
        self._cases: dict[str, np.ndarray] = {}

    def _geometry(self, kind: str, cells: np.ndarray, degree: int) -> kn.Geometry:
        e = cell_kind(kind)
        q = self.points.get(kind) or rule(e.cell, degree + self.finer)
        X = self.mesh.points[self.mesh.cells[kind][cells]]
        g = kn.geometry(e, X, q, cells, check=not self.folded)
        if self.folded:
            kn.check_jacobian(g.detJ, kn.element_scale(e, X), cells)
        return g

    def _matrix(self, k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
        """(6, 6), or one for each cell."""
        D = q.matrix(3, "strain")
        return turned_stiffness(D, self.axes[k][cells]) if k in self.axes else D

    def _modes(self, k: str, cells: np.ndarray, g: kn.Geometry) -> np.ndarray:
        """(cells, points, 6, 9): the strains of the incompatible modes."""
        e, X = cell_kind(k), self.mesh.points[self.mesh.cells[k][cells]]
        at = self.points.get(k) or rule(e.cell, 2 * e.degree + self.finer)
        middle = e.nodes.mean(axis=0)
        J = np.einsum("eni,nj->eij", X, e.grad(middle[None])[0])
        here = np.linalg.det(np.einsum("eni,qnj->eqij", X, e.grad(at.points)))
        d = -2.0 * (at.points - middle)[:, :, None] * np.eye(3)                                    # ∂(1 − ξ²)/∂ξ, …
        d = np.einsum("qmj,eji->eqmi", d, np.linalg.inv(J))
        return kn.strain_matrix(d * (np.linalg.det(J)[:, None] / here)[:, :, None, None])

    def _together(self, block: Callable[[str, Elastic, np.ndarray], np.ndarray]) -> sp.csr_matrix:
        out = sp.csr_matrix((self.n, self.n))
        for k, parts in self._of.items():
            for q, cells in parts:
                if len(cells):
                    dofs = (3 * self.mesh.cells[k][cells][:, :, None] + np.arange(3)).reshape(len(cells), -1)
                    out = out + Pattern(dofs, (self.n, self.n)).assemble(block(k, q, cells))
        out = 0.5 * (out + out.T)
        return sp.csr_matrix(out)

    def stiffness(self) -> sp.csr_matrix:
        def one(k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
            g, D = self._geometry(k, cells, 2 * cell_kind(k).degree), self._matrix(k, q, cells)
            B = kn.strain_matrix(g.dNdx)
            K = np.asarray(kn.btcb(B, D, g.dV))
            if k in self.incompatible:
                own = self._modes(k, cells, g)
                side = kn.btcb(own, D, g.dV, left=B)
                K = K - side @ np.linalg.solve(kn.btcb(own, D, g.dV), side.transpose(0, 2, 1))
            return K
        return self._together(one)

    def mass(self) -> sp.csr_matrix:
        def one(k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
            return np.asarray(kn.mass(self._geometry(k, cells, 2 * cell_kind(k).degree + 1), q.rho or 0.0, 3))
        return self._together(one)

    def unknowns(self) -> tuple[Unknowns, ...]:
        return (Unknowns("displacement", ("x", "y", "z"), "length", self.mesh.points),)

    # ------------------------------------------------------------------------------------------ conditions
    def fix(self, where: Mapping[str, np.ndarray] | np.ndarray, components: Sequence[int] = (0, 1, 2), value: Any = 0.0
            ) -> BlockModel:
        """Hold nodes, or those of facets: ``value`` one number, (3,), or (nodes, 3)."""
        n = self.mesh.nodes_on(where) if isinstance(where, Mapping) else np.asarray(where, np.int64)
        v = np.broadcast_to(np.asarray(value, float), (len(n), 3))
        for i, k in enumerate(n.tolist()):
            for c in components:
                self._held[3 * k + c] = float(v[i, c])
        return self

    def traction(self, facets: Mapping[str, np.ndarray], t: Any, case: str = "load") -> BlockModel:
        """Force per area: (3,), or a function of places (n, 3)."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k, q in facets.items():
            c = self.mesh.points[self.mesh.cells[k][np.asarray(q)[:, 0]][:, :cell_kind(k).n_vertices]].mean(axis=1)
            for name, on, nodes in self.mesh.facet_nodes(k, q):
                e = cell_kind(name)
                g = kn.facet_geometry(e, self.mesh.points[nodes], c[on], 2 * e.degree + 2)
                dofs = (3 * nodes[:, :, None] + np.arange(3)).reshape(len(nodes), -1)
                f += assemble_vector(self.n, dofs, kn.facet_load(g, traction=t))
        return self

    def body_force(self, b: Any, case: str = "load") -> BlockModel:
        """Force per volume: (3,), or a function of places (n, 3)."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k, c in self.mesh.cells.items():
            g = self._geometry(k, np.arange(len(c)), 2 * cell_kind(k).degree + 2)
            f += assemble_vector(self.n, (3 * c[:, :, None] + np.arange(3)).reshape(len(c), -1), kn.body_load(g, b, 3))
        return self

    def acceleration(self, a: Any, case: str = "load", cells: Mapping[str, np.ndarray] | None = None) -> BlockModel:
        """A field of force per mass, (3,) or a function of places (n, 3), on all ``cells`` or on {kind: numbers}."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k, parts in self._of.items():
            for q, on in parts:
                on = on if cells is None else np.intersect1d(on, cells.get(k, np.zeros(0, np.int64)))
                if len(on) and q.rho:
                    c = self.mesh.cells[k][on]
                    g = self._geometry(k, on, 2 * cell_kind(k).degree + 1)
                    f += assemble_vector(self.n, (3 * c[:, :, None] + np.arange(3)).reshape(len(c), -1),
                                         q.rho * kn.body_load(g, a, 3))
        return self

    def gravity(self, g: Any, case: str = "load") -> BlockModel:
        """An even field of force per mass on all cells."""
        return self.acceleration(np.asarray(g, float), case)

    def pressure(self, facets: Mapping[str, np.ndarray], p: Any, case: str = "load") -> BlockModel:
        """Against the faces: one number, or {kind: one for each of its rows}."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k, q in facets.items():
            c = self.mesh.points[self.mesh.cells[k][np.asarray(q)[:, 0]][:, :cell_kind(k).n_vertices]].mean(axis=1)
            size = np.broadcast_to(np.asarray(p[k] if isinstance(p, Mapping) else p, float), (len(q),))
            for name, on, nodes in self.mesh.facet_nodes(k, q):
                e = cell_kind(name)
                g = kn.facet_geometry(e, self.mesh.points[nodes], c[on], 2 * e.degree + 2)
                dofs = (3 * nodes[:, :, None] + np.arange(3)).reshape(len(nodes), -1)
                f += assemble_vector(self.n, dofs, size[on, None] * kn.facet_load(g, pressure=1.0))
        return self

    def _warm(self, k: str, q: Elastic, cells: np.ndarray, change: np.ndarray, g: kn.Geometry) -> np.ndarray:
        """(cells, points, 6) stress that would hold back the thermal strain of a change of temperature (cells, points).
        """
        e = q.expansion(3, "strain")
        s = np.asarray(q.matrix(3, "strain") @ e)
        if k in self.axes:
            s = np.einsum("eij,ej->ei", self._matrix(k, q, cells), turned_strain(e, self.axes[k][cells]))
        return change[..., None] * (s if s.ndim == 1 else s[:, None])

    def expand(self, region: str, strain: tuple[float, ...]) -> BlockModel:
        """Give a region another thermal strain per degree along 1, 2, 3."""
        tag = self.mesh.regions[region]
        for k, parts in self._of.items():
            self._of[k] = [(replace(q, alpha=strain) if len(c) and self.mesh.tags[k][c[0]] == tag else q, c)
                           for q, c in parts]
        return self

    def warmth(self, change: Any, case: str = "load") -> BlockModel:
        """A change of temperature: one number for each node, or {region: such a list}."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        names = {v: n for n, v in self.mesh.regions.items()}
        for k, parts in self._of.items():
            for q, cells in parts:
                if not len(cells) or not np.any(q.alpha):
                    continue
                c = self.mesh.cells[k][cells]
                T = change[names[int(self.mesh.tags[k][cells[0]])]] if isinstance(change, Mapping) else change
                T = np.asarray(T, float)
                g = self._geometry(k, cells, 2 * cell_kind(k).degree + (k not in self.incompatible))
                s = self._warm(k, q, cells, np.einsum("qa,ea->eq", g.N, T[c]), g)
                B = kn.strain_matrix(g.dNdx)
                F = kn.bts(B, s, g.dV)
                if k in self.incompatible:
                    own, D = self._modes(k, cells, g), self._matrix(k, q, cells)
                    amp = np.linalg.solve(kn.btcb(own, D, g.dV), kn.bts(own, s, g.dV)[..., None])
                    F = F - (kn.btcb(own, D, g.dV, left=B) @ amp)[..., 0]
                f += assemble_vector(self.n, (3 * c[:, :, None] + np.arange(3)).reshape(len(c), -1), F)
        return self

    def loads(self) -> tuple[list[str], np.ndarray]:
        if not self._cases:
            return ["load"], np.zeros((self.n, 1))
        return list(self._cases), np.stack(list(self._cases.values()), axis=1)

    def reduce(self, cases: Sequence[str]) -> Reduction:
        used = np.unique(np.concatenate([c.ravel() for c in self.mesh.cells.values()]))
        universe = (3 * used[:, None] + np.arange(3)).ravel()
        dofs = np.array(sorted(self._held), np.int64)
        return LinearConstraints.fix(self.n, dofs, np.array([self._held[d] for d in dofs.tolist()])).eliminate(universe)

    def fingerprint(self) -> str:
        names, F = self.loads()
        return digest({"points": self.mesh.points, "cells": self.mesh.cells, "tags": self.mesh.tags,
                       "materials": [[q.matrix(3, "strain"), q.rho or 0.0, c] for v in self._of.values() for q, c in v],
                       "axes": self.axes, "incompatible": list(self.incompatible),
                       "rules": {k: [q.points, q.weights] for k, q in self.points.items()},
                       "held": [[k, v] for k, v in sorted(self._held.items())], "cases": names, "F": F,
                       "finer": self.finer, "folded": self.folded})

    def stresses(self, u: np.ndarray, change: Any = None) -> dict[str, np.ndarray]:
        """{kind: (cells, 6)} stress (xx yy zz yz xz xy) at the middle of every cell for displacements (n,). ``change``
        of temperature as in :meth:`warmth`. The incompatible modes have no strain there."""
        U = np.asarray(u, float).reshape(-1, 3)
        names = {v: n for n, v in self.mesh.regions.items()}
        out = {}
        for k, parts in self._of.items():
            e = cell_kind(k)
            mid = QuadratureRule(e.cell, e.nodes[:e.n_vertices].mean(axis=0)[None], np.ones(1), 0, "middle")
            s = np.zeros((len(self.mesh.cells[k]), 6))
            for q, cells in parts:
                if len(cells):
                    c = self.mesh.cells[k][cells]
                    g = kn.geometry(e, self.mesh.points[c], mid, cells, check=not self.folded)
                    strain = np.einsum("ejk,ek->ej", kn.strain_matrix(g.dNdx)[:, 0], U[c].reshape(len(c), -1))
                    D = self._matrix(k, q, cells)
                    s[cells] = strain @ D.T if D.ndim == 2 else np.einsum("eij,ej->ei", D, strain)
                    if change is not None and np.any(q.alpha):
                        T = np.asarray(change[names[int(self.mesh.tags[k][cells[0]])]] if isinstance(change, Mapping)
                                       else change, float)
                        s[cells] -= self._warm(k, q, cells, np.einsum("qa,ea->eq", g.N, T[c]), g)[:, 0]
            out[k] = s
        return out

    def stress_stiffness(self, u: np.ndarray, change: Any = None) -> sp.csr_matrix:
        """What the stresses under the displacements ``u`` (n,) add to the stiffness, ∫ ∂N_a/∂x_i σ_ij ∂N_b/∂x_j dV;
        ``change`` of temperature as in :meth:`warmth`. The incompatible modes are left out of it."""
        U = np.asarray(u, float).reshape(-1, 3)
        names = {v: n for n, v in self.mesh.regions.items()}

        def one(k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
            g, D, c = self._geometry(k, cells, 2 * cell_kind(k).degree), self._matrix(k, q, cells), self.mesh.cells[k]
            strain = np.einsum("eqjk,ek->eqj", kn.strain_matrix(g.dNdx), U[c[cells]].reshape(len(cells), -1))
            s = strain @ D.T if D.ndim == 2 else np.einsum("eij,eqj->eqi", D, strain)
            if change is not None and np.any(q.alpha):
                T = change[names[int(self.mesh.tags[k][cells[0]])]] if isinstance(change, Mapping) else change
                s = s - self._warm(k, q, cells, np.einsum("qa,ea->eq", g.N, np.asarray(T, float)[c[cells]]), g)
            return kn.prestress_stiffness(g.dNdx, s, g.dV)
        return self._together(one)


class FlatModel:
    """A plane part, or one of revolution, on cells of any kind with two dimensions: T3, T6, Q4, Q8, Q9, together in one
    mesh. ``mesh``: a :class:`BlockMesh` of these cells in the plane z = 0; ``plane``: stress, strain or axisymmetric
    (x: distance from the axis, y: along it; forces are those of the whole circle); ``materials`` and ``points`` as in
    :class:`BlockModel`. A :class:`~toporlogy.fem.structure.LinearStructure` with two unknowns for each node. What
    :class:`~toporlogy.fem.mesh.model.ElasticModel` does beyond this it does for one kind of cell."""

    kind = "spd"
    grounded = False

    def __init__(self, mesh: BlockMesh, materials: Elastic | Mapping[str, Elastic], plane: str = "stress",
                 thickness: float = 1.0, points: Mapping[str, QuadratureRule] | None = None) -> None:
        if plane not in ("stress", "strain", "axisymmetric"):
            raise ValueError(f"plane: stress | strain | axisymmetric, got {plane!r}")
        odd = [k for k in mesh.cells if cell_kind(k).dim != 2]
        if odd or np.ptp(mesh.points[:, 2]) > 1e-9 * max(float(np.ptp(mesh.points, axis=0).max()), 1e-300):
            raise ValueError("triangles and quadrilaterals in a plane z = constant are needed")
        self.mesh, self.plane, self.points, self.n = mesh, plane, dict(points or {}), 2 * mesh.n_nodes
        self.around = plane == "axisymmetric"
        self.thickness = 1.0 if self.around else float(thickness)
        table = {None: materials} if isinstance(materials, Elastic) else dict(materials)
        self._of = {k: [(q, np.arange(len(c)) if n is None else np.flatnonzero(mesh.tags[k] == mesh.regions[n]))
                        for n, q in table.items()] for k, c in mesh.cells.items()}
        if mesh.n_cells != sum(len(i) for v in self._of.values() for _, i in v):
            raise ValueError("every cell needs one material")
        self._cases: dict[str, np.ndarray] = {}
        self._held: dict[int, float] = {}

    def _geometry(self, k: str, cells: np.ndarray, degree: int | None = None) -> kn.Geometry:
        """``degree``: of the polynomials that are integrated, None: what the stiffness needs."""
        e, X = cell_kind(k), self.mesh.points[self.mesh.cells[k][cells]][:, :, :2]
        q = self.points.get(k) or (kn.cell_rule(e, X, self.around) if degree is None else
                                   rule(e.cell, degree + self.around * (1 if e.kind == "Q" else 2)))
        g = kn.geometry(e, X, q, cells)
        return kn.all_around(g) if self.around else g

    def _numbers(self, nodes: np.ndarray) -> np.ndarray:
        return np.asarray((2 * nodes[:, :, None] + np.arange(2)).reshape(len(nodes), -1))

    def _together(self, block: Callable[[str, Elastic, np.ndarray], np.ndarray]) -> sp.csr_matrix:
        out = sp.csr_matrix((self.n, self.n))
        for k, parts in self._of.items():
            for q, cells in parts:
                if len(cells):
                    out = out + Pattern(self._numbers(self.mesh.cells[k][cells]), (self.n, self.n)).assemble(
                        block(k, q, cells))
        return sp.csr_matrix(0.5 * (out + out.T))

    def stiffness(self) -> sp.csr_matrix:
        def one(k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
            g = self._geometry(k, cells)
            B = kn.ring_strain_matrix(g) if self.around else kn.strain_matrix(g.dNdx)
            return np.asarray(kn.btcb(B, q.matrix(2, self.plane), g.dV * self.thickness))
        return self._together(one)

    def mass(self) -> sp.csr_matrix:
        def one(k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
            g = self._geometry(k, cells, 2 * cell_kind(k).degree + 1)
            return np.asarray(kn.mass(g, q.rho or 0.0, 2, self.thickness))
        return self._together(one)

    def unknowns(self) -> tuple[Unknowns, ...]:
        return (Unknowns("displacement", ("r" if self.around else "x", "y"), "length", self.mesh.points[:, :2]),)

    def fix(self, nodes: Any, components: Sequence[int] = (0, 1), value: float = 0.0) -> FlatModel:
        for k in np.asarray(nodes, np.int64).tolist():
            for c in components:
                self._held[2 * k + c] = float(value)
        return self

    def acceleration(self, a: Any, case: str = "load", cells: Mapping[str, np.ndarray] | None = None) -> FlatModel:
        """A field of force per mass, (2,) or a function of places (n, 2), on all ``cells`` or on {kind: numbers}."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k, parts in self._of.items():
            for q, on in parts:
                on = on if cells is None else np.intersect1d(on, cells.get(k, np.zeros(0, np.int64)))
                if len(on) and q.rho:
                    g = self._geometry(k, on, 2 * cell_kind(k).degree + 1)
                    f += assemble_vector(self.n, self._numbers(self.mesh.cells[k][on]),
                                         q.rho * kn.body_load(g, a, 2, self.thickness))
        return self

    def pressure(self, edges: Mapping[str, np.ndarray], p: Any, case: str = "load") -> FlatModel:
        """Against edges {kind: (m, 2) cell and local edge}: one number, or {kind: one for each row}."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        X = self.mesh.points[:, :2]
        for k, q in edges.items():
            size = np.broadcast_to(np.asarray(p[k] if isinstance(p, Mapping) else p, float), (len(q),))
            middle = X[self.mesh.cells[k][np.asarray(q)[:, 0]][:, :cell_kind(k).n_vertices]].mean(axis=1)
            for name, on, nodes in self.mesh.facet_nodes(k, q):
                e = cell_kind(name)
                g = kn.facet_geometry(e, X[nodes], middle[on], 2 * e.degree + 2)
                g = kn.facets_all_around(g) if self.around else g
                f += assemble_vector(self.n, self._numbers(nodes), size[on, None] * kn.facet_load(
                    g, pressure=1.0, thickness=self.thickness))
        return self

    def loads(self) -> tuple[list[str], np.ndarray]:
        if not self._cases:
            return ["load"], np.zeros((self.n, 1))
        return list(self._cases), np.stack(list(self._cases.values()), axis=1)

    def reduce(self, cases: Sequence[str]) -> Reduction:
        used = np.unique(np.concatenate([c.ravel() for c in self.mesh.cells.values()]))
        dofs = np.array(sorted(self._held), np.int64)
        return LinearConstraints.fix(self.n, dofs, np.array([self._held[d] for d in dofs.tolist()])).eliminate(
            (2 * used[:, None] + np.arange(2)).ravel())

    def fingerprint(self) -> str:
        names, F = self.loads()
        return digest({"points": self.mesh.points, "cells": self.mesh.cells, "plane": self.plane, "cases": names,
                       "F": F,
                       "thickness": self.thickness, "rules": {k: [q.points, q.weights] for k, q in self.points.items()},
                       "materials": [[q.matrix(2, self.plane), q.rho or 0.0, c] for v in self._of.values() for q,
                                     c in v],
                       "held": [[k, v] for k, v in sorted(self._held.items())]})
