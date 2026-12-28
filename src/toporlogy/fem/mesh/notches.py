"""Sharp corners that have no finite stress, and averages of a stress over a distance, which are finite anywhere.

**Corners.** Where the free surface of a part turns inwards at a sharp corner, elasticity has a stress that grows like
r^(λ − 1) towards it, for every load that opens the corner. λ is the smallest root of sin(λω) = −λ sin ω for the angle ω
of the material around the corner (Williams; the wedge with free faces): 0.5445 for 270°, 0.5 for a crack, 1 for a
straight edge. The largest stress of a mesh is then a number of the mesh: with cells of half the size it is 2^(1 − λ)
times as large. :func:`sharp_corners` finds such corners from the angles of the cells: nodes of the boundary in the
plane, edges of the boundary in space, with more than ``SHARP`` degrees of material around them; beside a plane of
symmetry the material on its other side counts, too, so that the tip of a crack in half a part is found. A round hole
that is drawn with at least 13 straight sides stays below that. Corners between two materials and points with a force
can have no finite stress either; they are not found.

**Ends of a held face.** Where a face that is held, or moves as something rigid, ends at a free one, the angle ω of the
material between the two is enough: λ is then the smallest root of ::

    4 κ sin²(λω) + 4 λ² sin²ω = (κ + 1)²,      κ = 3 − 4ν (plane strain and space), (3 − ν)/(1 + ν) (plane stress)

(Williams; the wedge with one held and one free side): 0.711 for 90° and ν = 0.3, ½ ± iε where the face goes on straight
ahead, and 1 for 90° and ν = 0 in plane stress, a bar that is held at its end. :func:`held_ends` finds such ends.

**Averages.** :func:`ball_means` gives the mean of every component of the calculated stress over the material within a
distance of a node: over the part of a disc in the plane (weighted with the volume of the ring for a body of
revolution), of a ball in space, in cells of the same material. This number converges with the mesh at a sharp corner,
too. What distance has a meaning is a property of the material and of the kind of failure (critical distance); the
library knows none and has no default. The mean of the tensor is taken first, and then the measure of the mean, for
example von Mises. Beside a plane of symmetry the mirrored material counts, too: half a part and the whole one give the
same mean, without the shear stresses of the one half that the other takes away. :func:`first_means` is a cheap estimate
for many nodes at once, to choose those worth the exact one.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import cache
from typing import TYPE_CHECKING, Any

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import rule

if TYPE_CHECKING:
    from toporlogy.fem.mesh.model import ModelSolution

__all__ = ["SHARP", "BallMeans", "ball_means", "corner_exponent", "first_means", "held_ends", "held_exponent",
           "planes_of", "sharp_corners"]

SHARP = 210.0                                                      # degrees of material around a node or an edge
WEAK = 0.98                          # with a larger λ a stress grows by less than 1.4 % when the cells are halved
_FINE = {2: 12, 3: 8}                                              # degree of the rule in cells that a ball cuts


@cache
def corner_exponent(angle: float) -> float:
    """λ of the module notes for ``angle`` degrees of material, between 180 and 360: stresses grow like r^(λ − 1)."""
    if not 180.0 <= angle <= 360.0:
        raise ValueError(f"a corner that turns inwards has 180 to 360 degrees of material, got {angle!r}")
    w = np.radians(angle)
    if angle < 180.0 + 1e-6:
        return 1.0
    if angle > 360.0 - 1e-6:
        return 0.5
    return float(brentq(lambda v: np.sin(v * w) + v * np.sin(w), 0.5 - 1e-9, np.pi / w, xtol=1e-14))


@cache
def held_exponent(angle: float, nu: float, plane: str = "strain") -> float:
    """The real part of λ for a held face that ends at a free one, ``angle`` degrees of material between them (module
    notes); 1 where the stress is finite."""
    if not 0.0 < angle <= 360.0:
        raise ValueError(f"an angle between 0 and 360 degrees, got {angle!r}")
    k, w = (3.0 - nu) / (1.0 + nu) if plane == "stress" else 3.0 - 4.0 * nu, np.radians(angle)
    least = 1.0
    for x in np.linspace(0.05, 0.95, 19):
        for y in (0.0, 0.05, 0.2, 0.5):
            z = complex(x, y)
            for _ in range(60):
                f = 4.0 * k * np.sin(z * w) ** 2 + (2.0 * z * np.sin(w)) ** 2 - (k + 1.0) ** 2
                d = 4.0 * k * w * np.sin(2.0 * z * w) + 8.0 * z * np.sin(w) ** 2
                step = f / d if abs(d) > 1e-300 else 1.0
                z -= step
                if not abs(z) < 10.0 or abs(step) < 1e-14:
                    break
            f = 4.0 * k * np.sin(z * w) ** 2 + (2.0 * z * np.sin(w)) ** 2 - (k + 1.0) ** 2 if abs(z) < 10.0 else 1.0
            if abs(f) < 1e-10 * (k + 1.0) ** 2 and z.real > 1e-6:
                least = min(least, float(z.real))
    return least


def _angle(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Angle between vectors (…, d) in degrees."""
    c = (a * b).sum(-1) / np.sqrt((a * a).sum(-1) * (b * b).sum(-1))
    return np.asarray(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))))


def _edges_of(mesh: Mesh) -> list[tuple[int, int, list[list[int]]]]:
    """The straight edges of the reference cell in space: two vertices and the vertices of the two facets beside it."""
    ref = mesh.ref
    nv = ref.n_vertices
    facets = [[v for v in f if v < nv] for f in ref.facets]
    side = np.abs(ref.nodes[0] - ref.nodes[1]).sum()
    out = []
    for a in range(nv):
        for b in range(a + 1, nv):
            two = [f for f in facets if a in f and b in f]
            if len(two) == 2 and (ref.cell != "hex" or np.abs(ref.nodes[a] - ref.nodes[b]).sum() <= side):
                out.append((a, b, two))
    return out


def sharp_corners(mesh: Mesh, least: float = SHARP, mirrors: np.ndarray | None = None) -> dict[int, float]:
    """Node → angle of material around it, for the corners of the module notes with more than ``least`` degrees; in
    space the ends and the middle of an edge get the angle around the edge. ``mirrors``: facets (nf, 2) that lie in a
    plane of symmetry; between one of them and a free one the material counts twice."""
    nodes, total, beside = _around(mesh, [mirrors])
    total = np.minimum(total * np.where(beside[0] == 1, 2.0, 1.0), 360.0)
    out: dict[int, float] = {}
    for q in np.flatnonzero(total > least).tolist():
        for v in nodes(q):
            out[v] = max(out.get(v, 0.0), float(total[q]))
    return out


def held_ends(mesh: Mesh, held: np.ndarray, nu: Any = 0.3, plane: str = "strain", mirrors: np.ndarray | None = None
              ) -> dict[int, tuple[float, float]]:
    """Node → (angle, λ) where the facets ``held`` (nf, 2) end at free ones and the stress has no finite value
    (module notes). ``nu``: one number, or one for every cell. An end in a plane of symmetry (``mirrors``) is none."""
    if not len(held):
        return {}
    nodes, total, (own, other, poisson) = _around(mesh, [held, mirrors], np.broadcast_to(np.asarray(nu, float),
                                                                                         (mesh.n_cells,)))
    out: dict[int, tuple[float, float]] = {}
    for q in np.flatnonzero((own == 1) & (other == 0)).tolist():
        w = min(float(total[q]), 360.0)
        power = held_exponent(round(w, 3), round(float(poisson[q]), 6), plane)
        if power < WEAK:
            for v in nodes(q):
                if v not in out or power < out[v][1]:
                    out[v] = (w, power)
    return out


def _around(mesh: Mesh, sets: Sequence[np.ndarray | None], value: np.ndarray | None = None
            ) -> tuple[Callable[[int], list[int]], np.ndarray, list[np.ndarray]]:
    """For every node (in space: edge) of the surface: what gives its nodes, the angle of the cells around it, how many
    of its facets are in each of the ``sets``, and the ``value`` of the cells of the facets in the first of them."""
    ref, X, nv, n = mesh.ref, mesh.cell_points(), mesh.ref.n_vertices, mesh.n_nodes
    V, F = ref.nodes[:nv], mesh.boundary_facets()
    on, corners = mesh.facet_nodes(F), [[v for v in f if v < nv] for f in ref.facets]
    keys: list[np.ndarray] = []
    angles: list[np.ndarray] = []
    middle: dict[int, int] = {}
    if mesh.dim == 2:
        J = np.einsum("cni,qnj->cqij", X, ref.grad(V))
        for a in range(nv):
            b, c = (next(v for v in f if v != a) for f in corners if a in f)
            keys.append(mesh.cells[:, a])
            angles.append(_angle(*(np.einsum("cij,j->ci", J[:, a], V[k] - V[a]) for k in (b, c))))
        sides = np.stack([on[:, 0], on[:, 1]], axis=1)
    else:
        for a, b, two in _edges_of(mesh):
            m = 0.5 * (V[a] + V[b])
            J = np.einsum("cni,nj->cij", X, ref.grad(m[None])[0])
            t = np.einsum("cij,j->ci", J, V[b] - V[a])
            t /= np.linalg.norm(t, axis=1)[:, None]
            d = [np.einsum("cij,j->ci", J, V[f].mean(axis=0) - m) for f in two]
            lo, hi = np.sort(mesh.cells[:, [a, b]], axis=1).T
            keys.append(lo * n + hi)
            angles.append(_angle(*(v - (v * t).sum(axis=1)[:, None] * t for v in d)))
            for k in range(nv, ref.n_nodes):
                if np.abs(ref.nodes[k] - m).max() < 1e-12:
                    middle.update(zip(keys[-1].tolist(), mesh.cells[:, k].tolist(), strict=True))
        k = len(corners[0])
        ends = np.sort(np.stack([on[:, :k], np.roll(on[:, :k], -1, axis=1)], axis=2), axis=2)
        sides = ends[..., 0] * n + ends[..., 1]
    outside, back = np.unique(sides, return_inverse=True)
    code, beside = F[:, 0] * len(ref.facets) + F[:, 1], []
    for s in sets:
        inside = np.zeros(len(F), bool) if s is None or not len(s) else np.isin(code, s[:, 0] * len(ref.facets)
                                                                                 + s[:, 1])
        beside.append(np.bincount(back.reshape(-1), np.repeat(inside, sides.shape[1]), len(outside)))
        if value is not None and len(beside) == 1:
            mean = np.bincount(back.reshape(-1), np.repeat(inside * value[F[:, 0]], sides.shape[1]), len(outside))
    if value is not None:
        beside.append(mean / np.maximum(beside[0], 1.0))
    every, at = np.concatenate(keys), np.concatenate(angles)
    i = np.searchsorted(outside, every)
    i[i == len(outside)] = 0
    there = outside[i] == every

    def nodes(q: int) -> list[int]:
        key = int(outside[q])
        return [key] if mesh.dim == 2 else [*divmod(key, n), *([middle[key]] if key in middle else [])]
    return nodes, np.bincount(i[there], at[there], len(outside)), beside


def interface_ends(mesh: Mesh, material_of: np.ndarray, mirrors: np.ndarray | None = None) -> np.ndarray:
    """Nodes at which two materials that share them both reach the surface: the end of a joint or the free edge of a
    laminate. ``mirrors`` (nf, 2): facets in planes of symmetry, which are no surface."""
    f = mesh.boundary_facets()
    if mirrors is not None and len(mirrors):
        k = len(mesh.ref.facets)
        f = f[~np.isin(f[:, 0] * k + f[:, 1], mirrors[:, 0] * k + mirrors[:, 1])]
    on = mesh.facet_nodes(f)
    pair = np.unique(np.column_stack([on.ravel(), np.repeat(material_of[f[:, 0]], on.shape[1])]), axis=0)
    node, count = np.unique(pair[:, 0], return_counts=True)
    return np.asarray(node[count > 1])


def planes_of(mesh: Mesh, mirrors: np.ndarray, normals: np.ndarray) -> list[tuple[np.ndarray, float]]:
    """The planes (unit normal n, n·x) in which the facets ``mirrors`` (nf, 2) with ``normals`` (nf, dim) lie."""
    size = float(np.ptp(mesh.points, axis=0).max())
    out: list[tuple[np.ndarray, float]] = []
    for f, n in zip(mesh.facet_nodes(mirrors), normals, strict=True):
        at = float(mesh.points[f[0]] @ n)
        if not any(abs(abs(float(v @ n)) - 1.0) < 1e-9 and abs(float(np.sign(v @ n)) * at - c) < 1e-6 * size
                   for v, c in out):
            out.append((n / np.linalg.norm(n), at))
    return out


@dataclass(frozen=True)
class BallMeans:
    """Means over the material near nodes: ``stress`` (m, k) of the calculated stress, ``smooth`` (m, k) of the smooth
    one, ``coarse`` (m, k) of the calculated stress at the points of the stiffness only; ``volume`` (m,) of what was
    averaged; ``cells`` (m,): the number of cells with a point inside."""

    stress: np.ndarray
    smooth: np.ndarray
    coarse: np.ndarray
    volume: np.ndarray
    cells: np.ndarray


def first_means(solution: ModelSolution, nodes: np.ndarray, material: np.ndarray, distance: float,
                case: str | None = None, only: np.ndarray | None = None) -> np.ndarray:
    """(m, k): the means of :func:`ball_means` from the points of the stiffness alone; NaN where none is so near."""
    m = solution.model
    X = m.mesh.cell_points()
    use = np.arange(m.mesh.n_cells) if only is None else np.asarray(only)
    s, dV = solution.full_stress(case)[use], m.problem.geom.dV[use]
    P = np.einsum("qa,eai->eqi", m.problem.geom.N, X[use]).reshape(-1, m.mesh.dim)
    of = np.repeat(m.material_of[use], dV.shape[1])
    out = np.full((len(nodes), s.shape[-1]), np.nan)
    for kind in np.unique(material).tolist():
        on = np.flatnonzero(of == kind)
        w, v = dV.reshape(-1)[on], s.reshape(-1, s.shape[-1])[on]
        tree, rows = cKDTree(P[on]), np.flatnonzero(material == kind)
        for some in np.array_split(rows, max(1, len(rows) // 2000)):
            near = tree.query_ball_point(m.mesh.points[nodes[some]], distance)
            count = np.array([len(q) for q in near])
            at = np.concatenate([np.array(q, int) for q in near]) if count.sum() else np.zeros(0, int)
            row = np.repeat(np.arange(len(some)), count)
            size = np.bincount(row, w[at], len(some))
            with np.errstate(invalid="ignore", divide="ignore"):
                out[some] = np.stack([np.bincount(row, w[at] * v[at, i], len(some)) for i in range(s.shape[-1])],
                                     axis=1) / size[:, None]
    return out


_PLACES = {3: ((0, 0), (1, 1), (0, 1)), 4: ((0, 0), (1, 1), (2, 2), (0, 1)),
           6: ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))}


def _turned(R: np.ndarray, k: int) -> np.ndarray:
    """(k, k): the matrix that makes the components of R σ Rᵀ from those of σ."""
    out = np.zeros((k, k))
    for c, (i, j) in enumerate(_PLACES[k]):
        T = np.zeros((3, 3))
        T[i, j] = T[j, i] = 1.0
        T = R @ T @ R.T
        out[:, c] = [T[a, b] for a, b in _PLACES[k]]
    return out


def _images(planes: Sequence[tuple[np.ndarray, float]], dim: int, k: int
            ) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """The motions that a set of planes of symmetry (normal n, n·x) makes: x' = A x + b, with the matrix of the
    stresses that belongs to it. One reflection for every plane, and the products for planes at right angles."""
    out = [(np.eye(dim), np.zeros(dim), np.eye(k))]
    used: list[list[np.ndarray]] = [[]]
    for n, at in planes:
        A, b = np.eye(dim) - 2.0 * np.outer(n, n), 2.0 * at * n
        R = np.eye(3)
        R[:dim, :dim] = A
        for (B, c, Q), old in zip(list(out), list(used), strict=True):
            if all(abs(float(v @ n)) < 1e-9 for v in old):
                out.append((A @ B, A @ c + b, _turned(R, k) @ Q))
                used.append([*old, n])
    return out


def ball_means(solution: ModelSolution, smooth: np.ndarray, nodes: np.ndarray, material: np.ndarray, distance: float,
               case: str | None = None, only: np.ndarray | None = None,
               planes: Sequence[tuple[np.ndarray, float]] = ()) -> BallMeans:
    """See the module notes: for every pair of ``nodes`` (m,) and ``material`` (m,) (number of the material whose cells
    count). ``smooth`` (n_cells, nodes per cell, k): the recovered stress. ``only``: cells to which the averages are
    restricted. ``planes`` of symmetry (unit normal n, n·x): the material on their other side counts, too."""
    if not distance > 0.0:
        raise ValueError("an average needs a distance > 0")
    m = solution.model
    mesh, ref = m.mesh, m.mesh.ref
    X = mesh.cell_points()
    centre = 0.5 * (X.max(axis=1) + X.min(axis=1))
    reach = 0.75 * np.linalg.norm(X.max(axis=1) - X.min(axis=1), axis=1)                 # with room for curved sides
    use = np.arange(mesh.n_cells) if only is None else np.asarray(only)
    tree = cKDTree(centre[use])
    k = solution.full_stress(case, cells=use[:1]).shape[-1]
    dense, own = rule(ref.cell, _FINE[mesh.dim]), m.problem.geom.rule
    most, images = float(reach[use].max()), _images(planes, mesh.dim, k)
    total, size = np.zeros((3, len(nodes), k)), np.zeros((2, len(nodes)))
    count = np.zeros(len(nodes), int)
    for i, (node, kind) in enumerate(zip(nodes.tolist(), material.tolist(), strict=True)):
        for A, b, Q in images:                                           # σ at x' = A x + b is Q σ(x), and A⁻¹ = Aᵀ
            x = A.T @ (mesh.points[node] - b)
            near = use[np.array(tree.query_ball_point(x, distance + most), dtype=int)]
            near = near[(m.material_of[near] == kind)
                        & (np.linalg.norm(centre[near] - x, axis=1) < distance + reach[near])]
            for fine, q in ((True, dense), (False, own)):
                if not len(near):
                    continue
                g = kn.geometry(ref, X[near], q, check=False)
                if m.around:
                    g = kn.all_around(g)
                P = np.einsum("qa,eai->eqi", g.N, X[near])
                w = np.where(np.linalg.norm(P - x, axis=2) <= distance, g.dV, 0.0)
                size[0 if fine else 1, i] += w.sum()
                s = solution.full_stress(case, geometry=g, cells=near)
                total[0 if fine else 2, i] += Q @ np.einsum("eq,eqk->k", w, s)
                if fine:
                    r = np.einsum("qa,eak->eqk", g.N, smooth[near])
                    total[1, i] += Q @ np.einsum("eq,eqk->k", w, r)
                    count[i] += int((w.sum(axis=1) > 0.0).sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        return BallMeans(total[0] / size[0][:, None], total[1] / size[0][:, None], total[2] / size[1][:, None],
                         size[0], count)
