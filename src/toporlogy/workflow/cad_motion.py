"""How the surface of a CAD part moves when a dimension of its design changes
(``docs/foundations/prereg/GP_G11b_derivatives_by_dimensions.md``).

    made = design.make({"radius": 8.0})                                  # toporlogy.cad.parameters
    pm = mesh_part(made.part(), 4.0)
    m = motions(design, made, pm)                                        # one field per free dimension
    m.fields["radius"]                                                   # (n, 3): way of every node per millimetre

A CAD kernel gives shapes and no derivatives. But a face of the part has a counterpart in the part that is drawn with a
slightly larger and a slightly smaller value, and the kernel, or the formula of a plane or a cylinder, knows the point
of it that is nearest to a node. The difference of these points along the normal, over the difference of the values, is
the speed of the face there: a central difference of surfaces, not of meshes, with an error of second order in the step
and none from meshing. On an edge a node has to follow two faces, in a corner three; it gets the shortest way that
does. What a node does within its face does not change the shape and is left out.

The inside follows as an elastic body (:func:`toporlogy.optimization.shape.motion_field`) at the corners of the cells,
and the nodes in the middle of inner edges stay in the middle.

**Topology.** The two parts must have the same faces with the same neighbours as the part itself. If a hole breaks
through a side or a rounding eats a face, there is no speed of a face that is not there, and
:class:`TopologyChanged` says which parameter did it.
"""
from __future__ import annotations

import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import linear_sum_assignment

from toporlogy.cad.model import CadPart
from toporlogy.cad.parameters import CadDesign, Made
from toporlogy.cad.queries import at_face
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.optimization.shape import motion_field
from toporlogy.workflow.meshing import PartMesh

__all__ = ["NodeMotions", "TopologyChanged", "faces_again", "motions", "moved_mesh", "surface_speed"]


class TopologyChanged(ValueError):
    """A face appears, vanishes or gets other neighbours within the step of a parameter."""


@dataclass(frozen=True, eq=False)
class NodeMotions:
    """``fields``: name → (n, 3) way of every node per unit of the parameter (in its own unit); ``steps``: how far each
    was changed; ``doubt``: name → largest difference to the speeds from half the step, over the largest speed."""

    fields: dict[str, np.ndarray]
    steps: dict[str, float]
    doubt: dict[str, float]
    seconds: float
    faces: dict[str, tuple[int, ...]] = field(default_factory=dict)


def faces_again(a: CadPart, b: CadPart) -> tuple[int, ...]:
    """For every face of ``a`` its number in ``b``, a part that differs by a small change. :class:`TopologyChanged` if
    the faces, their kinds or their neighbours are not the same."""
    n = len(a.faces)
    if a.counts != b.counts:
        raise TopologyChanged(f"{a.counts} before and {b.counts} after")

    def fits(m: Sequence[int]) -> bool:
        return all(a.faces[i].kind == b.faces[j].kind for i, j in enumerate(m)) and all(
            sorted(m[k] for k in a.neighbours(i)) == sorted(b.neighbours(j)) for i, j in enumerate(m))
    same = tuple(range(n))
    if fits(same):
        return same
    size = float(np.linalg.norm(a.box[1] - a.box[0]))
    A, B = (np.array([[*f.centre, np.sqrt(f.area)] for f in p.faces]) for p in (a, b))
    cost = np.linalg.norm(A[:, None] - B[None], axis=2)
    cost += 10.0 * size * np.array([[f.kind != g.kind for g in b.faces] for f in a.faces])
    m = tuple(int(j) for j in linear_sum_assignment(cost)[1])
    if not fits(m):
        raise TopologyChanged("the faces have other kinds or other neighbours")
    return m


def surface_speed(part: CadPart, mesh: Mesh, others: Sequence[tuple[float, CadPart]]) -> tuple[np.ndarray, np.ndarray]:
    """Nodes on the boundary and their speeds (m, 3), from parts ``(weight, part)`` drawn with other values: the speed
    of a face is Σ weight · (its nearest point there) along the normal; the weights are those of a difference
    quotient."""
    nodes_of = {f.id: np.unique(mesh.facet_nodes(mesh.facet_sets[f"face {f.id}"])) for f in part.faces}
    maps = [faces_again(part, p) for _, p in others]
    n = mesh.n_nodes
    normals: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for f, at in nodes_of.items():
        X = mesh.points[at]
        # the middle of a side that was made straight lies beside the face, and one-sided weights do not add up to nothing
        here = at_face(part, f, X)
        N = here.normal
        way = np.zeros_like(X)
        for (w, p), m in zip(others, maps, strict=True):
            way += w * (at_face(p, m[f], X).point - here.point)
        normals.append((at, N, np.einsum("ij,ij->i", way, N)))
    who, N, v = (np.concatenate(q) for q in zip(*normals, strict=True))
    count = np.bincount(who, minlength=n)
    on = np.flatnonzero(count)
    order = np.argsort(who, kind="stable")
    N, v = N[order], v[order]
    start = np.concatenate([[0], np.cumsum(count[on])])
    V = np.zeros((n, 3))

    def follow(pick: np.ndarray) -> None:
        for k in np.unique(count[on[pick]]).tolist():
            some = pick[count[on[pick]] == k]
            rows = start[some][:, None] + np.arange(k)
            A = N[rows]                                              # faces that are tangent there say the same twice
            b = v[rows] - np.einsum("nij,nj->ni", A, V[on[some]])
            V[on[some]] += np.einsum("nij,nj->ni", np.linalg.pinv(A, rcond=1e-3), b)
    middle = np.zeros(n, bool)
    if mesh.element == "T10":
        ends = np.array(mesh.ref._edges)
        middle[mesh.cells[:, 4:]] = True
        follow(np.flatnonzero(~middle[on]))
        V[mesh.cells[:, 4:]] = 0.5 * (V[mesh.cells[:, ends[:, 0]]] + V[mesh.cells[:, ends[:, 1]]])
    follow(np.flatnonzero(middle[on] | (mesh.element != "T10")))
    return on, V[on]


def _inside(mesh: Mesh, on: np.ndarray, V: np.ndarray) -> np.ndarray:
    """All nodes, when those on the boundary move."""
    if mesh.element == "T4":
        return motion_field(mesh, {"surface": (on, V)})
    if mesh.element != "T10":
        raise ValueError(f"tetrahedra are needed, got {mesh.element}")
    corners = np.unique(mesh.cells[:, :4])
    number = np.full(mesh.n_nodes, -1)
    number[corners] = np.arange(len(corners))
    small = Mesh(mesh.points[corners], number[mesh.cells[:, :4]], "T4")
    at = number[on]
    out = np.zeros((mesh.n_nodes, 3))
    out[corners] = motion_field(small, {"surface": (at[at >= 0], V[at >= 0])})
    ends = np.array(mesh.ref._edges)
    out[mesh.cells[:, 4:]] = 0.5 * (out[mesh.cells[:, ends[:, 0]]] + out[mesh.cells[:, ends[:, 1]]])
    out[on] = V
    return out


def motions(design: CadDesign, made: Made, pm: PartMesh, names: Sequence[str] | None = None, step: float = 1e-4,
            steps: Mapping[str, float] | None = None, check: bool = True) -> NodeMotions:
    """Motions of the nodes of ``pm``, the mesh of ``made``, for the free parameters ``names`` of the design (all those
    that take any number and have a range).

    ``step``: of a parameter, as a part of its value or of a hundredth of the size of the part, whichever is larger;
    ``steps``: given for some. At a bound the difference is taken to one side, to the same order. ``check``: the speeds
    are worked out with half the step again, and ``doubt`` tells the difference."""
    t = time.perf_counter()
    part = made.part()
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    free = {p.name: p for p in design.parameters if p.driven_by is None and not p.whole and p.lower < p.upper}
    if names is not None and set(names) - set(free):
        raise KeyError(f"no such free parameters: {', '.join(sorted(set(names) - set(free)))}")
    fields: dict[str, np.ndarray] = {}
    used: dict[str, float] = {}
    doubt: dict[str, float] = {}

    def speeds(name: str, h: float) -> tuple[np.ndarray, np.ndarray]:
        p, x = free[name], made.values[name]
        if x - h >= p.lower and x + h <= p.upper:
            stencil = ((1.0, 0.5), (-1.0, -0.5))
        else:                                                                        # 0, 1, 2 steps away from the bound
            s = 1.0 if x + 2.0 * h <= p.upper else -1.0
            stencil = ((s, 2.0 * s), (2.0 * s, -0.5 * s))
        others = []
        for k, w in stencil:
            other = design.make({**made.values, name: x + k * h})
            if not other.ok:
                raise TopologyChanged(f"{name} = {x + k * h:.6g}: {'; '.join(other.why)}")
            others.append((w / h, other.part()))
        try:
            return surface_speed(part, pm.mesh, others)
        except TopologyChanged as e:
            raise TopologyChanged(f"{name} near {x:.6g}: {e}") from None
    for name in names if names is not None else free:
        p = free[name]
        own = 1e-2 * size if p.native[1] == "mm" else 1.0
        h = float((steps or {}).get(name, step * max(abs(made.values[name]), own / max(p.native[0] / p.value, 1e-300)
                                                     if p.value else own)))
        on, V = speeds(name, h)
        if check:
            _, W = speeds(name, 0.5 * h)
            top = float(np.abs(W).max(initial=0.0))
            doubt[name] = float(np.abs(V - W).max(initial=0.0)) / top if top > 0.0 else 0.0
            V = W
        fields[name], used[name] = _inside(pm.mesh, on, V), h
    return NodeMotions(fields, used, doubt, time.perf_counter() - t)


def moved_mesh(mesh: Mesh, m: NodeMotions, change: Mapping[str, float]) -> Mesh:
    """The mesh when the parameters change by ``change``."""
    X = mesh.points.copy()
    for k, d in change.items():
        X = X + d * m.fields[k]
    return replace(mesh, points=X)

