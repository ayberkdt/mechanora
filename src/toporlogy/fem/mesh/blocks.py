"""Meshes of several kinds of cells, and a part on one of them.

    m = BlockMesh(points, {"H8": hexahedra, "P5": pyramids, "T4": tetrahedra}, tags={"H8": [...], ...})
    b = BlockModel(m.second_degree(), {"part": Elastic(E=210e3, nu=0.3)})
    b.fix(m2.facets_where(lambda X: X[:, 0] < 1e-9)).traction(facets, (0, 0, -1.0))
    static_solution(b)

**Cells.** Tetrahedra T4 and T10, prisms W6 and W18, pyramids P5 and P14, bricks H8 and H27. Those of the first degree
have flat triangles and bilinear quadrilaterals for faces, those of the second degree T6 and Q9, so that cells of one
degree fit together along whole faces without a gap. The order of the nodes is that of gmsh.

The functions of tetrahedra, prisms and bricks are polynomials. On a pyramid no polynomial fits to its neighbours; the
space is P_r(x, y, z) ⊕ Σ_k (x y/(1 − z))^(r−k) P_k(x, y), k < r (Bergot, Cohen and Duruflé 2010), five functions for
r = 1 and fourteen for r = 2, on the base [−1, 1]² with the tip at z = 1. It holds all polynomials of degree r, also on
an affine cell in space, and its traces are those of the other cells. The points of integration are Gauss points of a
brick that is collapsed to the tip; the products of two gradients are rational there and the rule is not exact, but
exact enough for constant stresses (patch tests to 1e-12).

**A part** (:class:`BlockModel`) is a :class:`~toporlogy.fem.structure.LinearStructure` with an elastic material for
each tag, supports, tractions, weight; small strains, plain displacement elements. Cells of the first degree lock in
bending and near ν = 1/2. All that :class:`~toporlogy.fem.mesh.model.ElasticModel` can do beyond this it does on meshes of one
kind of cell only."""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.digest import digest
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.quadrature import QuadratureRule, gauss_legendre, rule
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.structure import Unknowns
from toporlogy.references import cite

__all__ = ["CELLS", "BlockMesh", "BlockModel", "CellKind", "cell_kind", "transition"]

CELLS = {"T4": ("tet", 1), "T10": ("tet", 2), "W6": ("wedge", 1), "W18": ("wedge", 2), "P5": ("pyramid", 1),
         "P14": ("pyramid", 2), "H8": ("hex", 1), "H27": ("hex", 2)}
SECOND = {"T4": "T10", "W6": "W18", "P5": "P14", "H8": "H27"}
_CORNERS = {
    "tet": np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float),
    "wedge": np.array([[0, 0, -1], [1, 0, -1], [0, 1, -1], [0, 0, 1], [1, 0, 1], [0, 1, 1]], float),
    "pyramid": np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0], [0, 0, 1]], float),
    "hex": np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1],
                     [-1, 1, 1]], float)}
_FACES: dict[str, tuple[tuple[int, ...], ...]] = {
    "tet": ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)),
    "wedge": ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    "pyramid": ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    "hex": ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))}
# in the order of gmsh
_EDGES: dict[str, tuple[tuple[int, int], ...]] = {
    "tet": ((0, 1), (1, 2), (2, 0), (3, 0), (3, 2), (3, 1)),
    "wedge": ((0, 1), (0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (3, 5), (4, 5)),
    "pyramid": ((0, 1), (0, 3), (0, 4), (1, 2), (1, 4), (2, 3), (2, 4), (3, 4)),
    "hex": ((0, 1), (0, 3), (0, 4), (1, 2), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 7), (5, 6), (6, 7))}
_QUADS: dict[str, tuple[tuple[int, ...], ...]] = {
    "tet": (), "wedge": ((0, 1, 4, 3), (0, 2, 5, 3), (1, 2, 5, 4)), "pyramid": ((0, 1, 2, 3),),
    "hex": ((0, 3, 2, 1), (0, 1, 5, 4), (0, 4, 7, 3), (1, 2, 6, 5), (2, 3, 7, 6), (4, 5, 6, 7))}


def _powers(cell: str, r: int) -> list[tuple[int, int, int, int]]:
    """Exponents (a, b, c, m) of x^a y^b z^c · (1/(1 − z))^m."""
    n = range(r + 1)
    if cell == "hex":
        return [(a, b, c, 0) for c in n for b in n for a in n]
    if cell == "wedge":
        return [(a, b, c, 0) for c in n for a in n for b in n if a + b <= r]
    full = [(a, b, c, 0) for a in n for b in n for c in n if a + b + c <= r]
    if cell == "pyramid":
        full += [(a + r - k, b + r - k, 0, r - k) for k in range(r) for a in range(k + 1) for b in range(k + 1 - a)]
    return full


@dataclass(frozen=True, eq=False)
class CellKind:
    """An element of :data:`CELLS`: ``nodes`` on the reference cell, functions and gradients; ``facets``: (element of the
    face, its nodes), seen from outside."""

    name: str
    cell: str
    degree: int
    nodes: np.ndarray
    facets: tuple[tuple[str, tuple[int, ...]], ...]
    powers: tuple[tuple[int, int, int, int], ...]
    dim: int = 3
    bubble: bool = False

    @property
    def n_nodes(self) -> int:
        return len(self.nodes)

    @property
    def n_vertices(self) -> int:
        return len(_CORNERS[self.cell])

    @cached_property
    def _inverse(self) -> np.ndarray:
        return np.asarray(np.linalg.inv(self._functions(self.nodes)[0]))

    def _functions(self, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x, y, z = np.asarray(xi, float).T
        tip = np.abs(1.0 - z) < 1e-12                               # x y/(1 − z) is 0 there: |x|, |y| ≤ 1 − z
        q = 1.0 / np.where(tip, 1.0, 1.0 - z)
        V, D = np.empty((len(x), len(self.powers))), np.empty((len(x), len(self.powers), 3))

        def p(v: np.ndarray, k: int) -> np.ndarray:
            return v ** k if k > 0 else np.ones_like(v) if k == 0 else np.zeros_like(v)
        for i, (a, b, c, m) in enumerate(self.powers):
            w = np.where(tip, 0.0, q ** m) if m else np.ones_like(z)
            f, g, h = p(x, a), p(y, b), p(z, c)
            V[:, i] = f * g * h * w
            D[:, i, 0], D[:, i, 1] = a * p(x, a - 1) * g * h * w, b * f * p(y, b - 1) * h * w
            D[:, i, 2] = f * g * (c * p(z, c - 1) * w + (h * m * q ** (m + 1) * np.where(tip, 0.0, 1.0) if m else 0.0))
        return V, D

    def shape(self, xi: np.ndarray) -> np.ndarray:
        """(points, nodes)."""
        return np.asarray(self._functions(xi)[0] @ self._inverse)

    def grad(self, xi: np.ndarray) -> np.ndarray:
        """(points, nodes, 3)."""
        return np.asarray(np.einsum("pfi,fn->pni", self._functions(xi)[1], self._inverse))

    def points(self, degree: int) -> QuadratureRule:
        """Points for polynomials of ``degree`` on the cell."""
        if self.cell in ("tet", "hex"):
            return rule(self.cell, degree)
        if self.cell == "wedge":
            t = rule("tri", degree)
            x, w = gauss_legendre(degree // 2 + 1)
            P = np.concatenate([np.column_stack([t.points, np.full(len(t.points), v)]) for v in x])
            return QuadratureRule("wedge", P, np.concatenate([t.weights * v for v in w]), degree, "tri x line")
        x, w = gauss_legendre(degree // 2 + 1)
        z, v = gauss_legendre(degree // 2 + 2)                       # the brick shrinks with (1 − z)²: two degrees more
        z, v = 0.5 * (1.0 + z), 0.5 * v
        a, b, c = np.meshgrid(x, x, z, indexing="ij")
        W = w[:, None, None] * w[None, :, None] * v[None, None, :] * (1.0 - c) ** 2
        return QuadratureRule("pyramid", np.stack([a * (1 - c), b * (1 - c), c], axis=-1).reshape(-1, 3), W.ravel(),
                              degree, "collapsed brick")


_KNOWN: dict[str, CellKind] = {}


@cite("bergot_cohen_durufle_2010", note="the space of functions on pyramids")
def cell_kind(name: str) -> CellKind:
    """An element by name."""
    if name in _KNOWN:
        return _KNOWN[name]
    if name not in CELLS:
        raise ValueError(f"cells: {', '.join(CELLS)}, got {name!r}")
    cell, r = CELLS[name]
    X = _CORNERS[cell]
    if r == 2:
        more = [X[list(e)].mean(axis=0) for e in _EDGES[cell]] + [X[list(q)].mean(axis=0) for q in _QUADS[cell]]
        X = np.vstack([X, *(v[None] for v in more), *([X.mean(axis=0)[None]] if cell == "hex" else [])])
    facets = []
    for f in _FACES[cell]:
        c = _CORNERS[cell][list(f)]
        at = [c, 0.5 * (c + np.roll(c, -1, axis=0))] + ([c.mean(axis=0)[None]] if len(f) == 4 else [])
        P = np.vstack(at if r == 2 else at[:1])
        ids = tuple(int(np.linalg.norm(X - p, axis=1).argmin()) for p in P)
        facets.append(({(3, 1): "T3", (3, 2): "T6", (4, 1): "Q4", (4, 2): "Q9"}[len(f), r], ids))
    _KNOWN[name] = CellKind(name, cell, r, X, tuple(facets), tuple(_powers(cell, r)))
    return _KNOWN[name]


# ------------------------------------------------------------------------------------------------ the mesh
@dataclass(eq=False)
class BlockMesh:
    """``points`` (n, 3); ``cells``: {kind of cell: (m, nodes)}; ``tags``: {kind: (m,)} numbers of the regions, whose
    names are in ``regions``. A facet is (kind, cell, local face); :meth:`boundary` lists those with one cell. Cells of
    the first and of the second degree do not fit together and are refused."""

    points: np.ndarray
    cells: dict[str, np.ndarray]
    tags: dict[str, np.ndarray] = field(default_factory=dict)
    regions: dict[str, int] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.points = np.asarray(self.points, float)
        self.cells = {k: np.asarray(v, np.int64) for k, v in self.cells.items() if len(v)}
        if self.points.ndim != 2 or self.points.shape[1] != 3 or not self.cells:
            raise ValueError("points (n, 3) and at least one block of cells")
        for k, c in self.cells.items():
            e = cell_kind(k)
            if c.ndim != 2 or c.shape[1] != e.n_nodes or c.min() < 0 or c.max() >= len(self.points):
                raise ValueError(f"{k}: cells of {e.n_nodes} node numbers below {len(self.points)}, got {c.shape}")
        if len({CELLS[k][1] for k in self.cells}) > 1:
            raise ValueError("cells of the first and of the second degree in one mesh leave gaps between them; "
                             "second_degree() raises all of them")
        self.tags = {k: np.asarray(self.tags.get(k, np.zeros(len(c))), np.int64).reshape(len(c))
                     for k, c in self.cells.items()}

    @classmethod
    def of(cls, m: Mesh) -> BlockMesh:
        """A mesh of one kind of cell."""
        if m.element not in ("T4", "T10", "H8"):
            raise ValueError(f"solid cells T4, T10 or H8, got {m.element}")
        return cls(m.points, {m.element: m.cells}, {m.element: m.cell_tags}, dict(m.regions))

    @property
    def n_nodes(self) -> int:
        return len(self.points)

    @property
    def n_cells(self) -> int:
        return sum(len(c) for c in self.cells.values())

    @cached_property
    def boundary(self) -> dict[str, np.ndarray]:
        """{kind: (f, 2)} cells and local faces that have no neighbour. A face with more than two cells, or two cells
        whose faces share corners but not all nodes, is an error."""
        rows, keys = [], []
        for b, (k, c) in enumerate(self.cells.items()):
            for j, (name, nodes) in enumerate(cell_kind(k).facets):
                nv = 3 if name in ("T3", "T6") else 4
                v = np.sort(c[:, nodes[:nv]], axis=1)
                keys.append(np.column_stack([v, np.full((len(c), 4 - nv), -1)]))
                rows.append(np.column_stack([np.full(len(c), b), np.arange(len(c)), np.full(len(c), j)]))
        R, V = np.concatenate(rows), np.concatenate(keys)
        _, inv, n = np.unique(V, axis=0, return_inverse=True, return_counts=True)
        n = n[inv.reshape(-1)]
        if n.max() > 2:
            raise ValueError("a face belongs to more than two cells")
        names, out = list(self.cells), {}
        one = R[n == 1]
        for b, k in enumerate(names):
            out[k] = one[one[:, 0] == b, 1:]
        return out

    def facet_nodes(self, kind: str, facets: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """{element of the face: (rows of ``facets``, their nodes)}."""
        out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        f = np.asarray(facets, np.int64).reshape(-1, 2)
        for j, (name, nodes) in enumerate(cell_kind(kind).facets):
            on = np.flatnonzero(f[:, 1] == j)
            if len(on):
                c = self.cells[kind][f[on, 0]][:, nodes]
                old = out.get(name)
                out[name] = (on, c) if old is None else (np.concatenate([old[0], on]), np.concatenate([old[1], c]))
        return out

    def facets_where(self, where: Callable[[np.ndarray], Any]) -> dict[str, np.ndarray]:
        """Boundary facets all of whose nodes satisfy a condition on their places."""
        ok = np.asarray(where(self.points), bool)
        out = {}
        for k, f in self.boundary.items():
            keep = np.zeros(len(f), bool)
            for _, (on, nodes) in self.facet_nodes(k, f).items():
                keep[on] = ok[nodes].all(axis=1)
            if keep.any():
                out[k] = f[keep]
        return out

    def volume(self) -> float:
        return float(sum(kn.geometry(cell_kind(k), self.points[c], cell_kind(k).points(3 * CELLS[k][1]))          # type: ignore[arg-type]
                         .dV.sum() for k, c in self.cells.items()))

    def second_degree(self) -> BlockMesh:
        """The same cells with nodes at the middles of edges and of faces with four sides, and in the bricks."""
        if any(CELLS[k][1] == 2 for k in self.cells):
            raise ValueError("the cells are of the second degree already")
        groups: list[np.ndarray] = []
        for k, c in self.cells.items():
            cell = CELLS[k][0]
            groups += [np.column_stack([np.sort(c[:, e], axis=1), np.full((len(c), 2), -1)]) for e in _EDGES[cell]]
            groups += [np.sort(c[:, q], axis=1) for q in _QUADS[cell]]
        u, inv = np.unique(np.concatenate(groups), axis=0, return_inverse=True)
        inv = inv.reshape(-1) + self.n_nodes
        w = (u >= 0).astype(float)
        X = [self.points, np.einsum("ij,ijk->ik", w, self.points[np.maximum(u, 0)]) / w.sum(axis=1)[:, None]]
        cells, at, n = {}, 0, self.n_nodes + len(u)
        for k, c in self.cells.items():
            cell = CELLS[k][0]
            cols = [c]
            for _ in range(len(_EDGES[cell]) + len(_QUADS[cell])):
                cols.append(inv[at:at + len(c), None])
                at += len(c)
            if cell == "hex":
                cols.append(np.arange(n, n + len(c))[:, None])
                X.append(self.points[c].mean(axis=1))
                n += len(c)
            cells[SECOND[k]] = np.concatenate(cols, axis=1)
        return BlockMesh(np.concatenate(X), cells, {SECOND[k]: t for k, t in self.tags.items()}, dict(self.regions))


def transition(m: Mesh, tets: np.ndarray) -> BlockMesh:
    """A mesh of bricks H8 in which the cells ``tets`` (a mask) become tetrahedra, with pyramids at the faces they share
    with bricks: each gets a point in its middle and six pyramids around it, and a pyramid that stands on no brick is cut
    in two along the diagonal through the lowest node number, the same from both sides."""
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
        for f in _FACES["hex"]:
            owner.setdefault(tuple(sorted(m.cells[c, list(f)].tolist())), []).append(c)
    pyramids, tetra, tp, tt = [], [], [], []
    for c in np.flatnonzero(on):
        for f in _FACES["hex"]:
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
    """A part on a :class:`BlockMesh` (notes of the module). ``materials``: one, or {name of a region: material}."""

    kind = "spd"
    grounded = False

    def __init__(self, mesh: BlockMesh, materials: Elastic | Mapping[str, Elastic]) -> None:
        self.mesh, self.n = mesh, 3 * mesh.n_nodes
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

    def _geometry(self, kind: str, cells: np.ndarray, degree: int) -> Any:
        e = cell_kind(kind)
        return kn.geometry(e, self.mesh.points[self.mesh.cells[kind][cells]], e.points(degree), cells)          # type: ignore[arg-type]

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
            g = self._geometry(k, cells, 2 * CELLS[k][1])
            return np.asarray(kn.btcb(kn.strain_matrix(g.dNdx), q.matrix(3, "strain"), g.dV))
        return self._together(one)

    def mass(self) -> sp.csr_matrix:
        def one(k: str, q: Elastic, cells: np.ndarray) -> np.ndarray:
            return np.asarray(kn.mass(self._geometry(k, cells, 2 * CELLS[k][1] + 1), q.rho or 0.0, 3))
        return self._together(one)

    def unknowns(self) -> tuple[Unknowns, ...]:
        return (Unknowns("displacement", ("x", "y", "z"), "length", self.mesh.points),)

    # ------------------------------------------------------------------------------------------ conditions
    def nodes_of(self, facets: Mapping[str, np.ndarray]) -> np.ndarray:
        got = [n.ravel() for k, f in facets.items() for _, n in self.mesh.facet_nodes(k, f).values()]
        if not got:
            raise ValueError("no facet")
        return np.unique(np.concatenate(got))

    def fix(self, where: Mapping[str, np.ndarray] | np.ndarray, components: Sequence[int] = (0, 1, 2), value: Any = 0.0
            ) -> BlockModel:
        """Hold nodes, or those of facets: ``value`` one number, (3,), or (nodes, 3)."""
        n = self.nodes_of(where) if isinstance(where, Mapping) else np.asarray(where, np.int64)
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
            for name, (on, nodes) in self.mesh.facet_nodes(k, q).items():
                e = get(name)
                g = kn.facet_geometry(e, self.mesh.points[nodes], c[on], 2 * e.degree + 2)
                dofs = (3 * nodes[:, :, None] + np.arange(3)).reshape(len(nodes), -1)
                f += assemble_vector(self.n, dofs, kn.facet_load(g, traction=t))
        return self

    def body_force(self, b: Any, case: str = "load") -> BlockModel:
        """Force per volume: (3,), or a function of places (n, 3)."""
        f = self._cases.setdefault(case, np.zeros(self.n))
        for k, c in self.mesh.cells.items():
            g = self._geometry(k, np.arange(len(c)), 2 * CELLS[k][1] + 2)
            f += assemble_vector(self.n, (3 * c[:, :, None] + np.arange(3)).reshape(len(c), -1), kn.body_load(g, b, 3))
        return self

    def gravity(self, g: Any, case: str = "load") -> BlockModel:
        """A field of force per mass."""
        self._cases[case] = self._cases.get(case, np.zeros(self.n)) + np.asarray(
            self.mass() @ np.tile(np.asarray(g, float), self.mesh.n_nodes))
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
                       "held": [[k, v] for k, v in sorted(self._held.items())], "cases": names, "F": F})

    def stresses(self, u: np.ndarray) -> dict[str, np.ndarray]:
        """{kind: (cells, 6)} stress (xx yy zz yz xz xy) at the middle of every cell for displacements (n,)."""
        U = np.asarray(u, float).reshape(-1, 3)
        out = {}
        for k, parts in self._of.items():
            e = cell_kind(k)
            mid = QuadratureRule(e.cell, e.nodes[:e.n_vertices].mean(axis=0)[None], np.ones(1), 0, "middle")
            s = np.zeros((len(self.mesh.cells[k]), 6))
            for q, cells in parts:
                if len(cells):
                    c = self.mesh.cells[k][cells]
                    g = kn.geometry(e, self.mesh.points[c], mid, cells)                                       # type: ignore[arg-type]
                    B = kn.strain_matrix(g.dNdx)[:, 0]
                    s[cells] = np.einsum("ij,ejk,ek->ei", q.matrix(3, "strain"), B, U[c].reshape(len(c), -1))
            out[k] = s
        return out
