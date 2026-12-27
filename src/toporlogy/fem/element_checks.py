"""What has to hold for an element, whatever it is (``docs/foundations/prereg/FD_C02_elements.md``).

:func:`check_structure <toporlogy.fem.structure.check_structure>` looks at a finished structure. This module looks at
the element behind it. An :class:`ElementCase` says how a structure is made from points and cells and what is claimed of
the element: the motions that cost no energy, the states that it has to hold exactly, the mass, the numberings of a cell
that mean the same cell, geometry that has to be refused, and the orders of convergence. :func:`check_element` measures:

=====================  =============================================================================================
check                  what is measured
=====================  =============================================================================================
symmetric              largest skew part of K and M
motions                K_e R for the motions without energy R, cell by cell, over ‖K_e‖ ‖R‖
no other motion        further motions without energy of a single cell (hourglass modes), a count
exact states           a patch of distorted cells whose outside follows a state exactly: the nodes inside
energy                 ½ uᵀ K u of these states against their energy
mass                   Rᵀ M R against mass, centre and inertia of the body
loads                  force and moment of the consistent loads against those of the body
assembled              K of the patch against the sum of cells that are built one at a time, with plain loops
numbering              nodes and cells in another order, every cell begun at another corner
turned                 the patch turned and moved: K turns with it
refused                cells that are mirrored, collapsed or folded
convergence            claimed order minus the order measured on three meshes of a smooth problem, the worst norm
=====================  =============================================================================================

A check that does not apply says why; it does not count as passed. :func:`mesh_element` gives the cases of the cells of
:mod:`toporlogy.fem.mesh.reference` for plane stress, plane strain, bodies of revolution, solids and heat.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from itertools import permutations, product
from typing import Any

import numpy as np

from toporlogy.core.conformance import LawFinding
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.benchmarks import mms_case
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem, HeatProblem
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import ReferenceElement, get
from toporlogy.fem.structure import LinearStructure, MatrixStructure, Unknowns, motions_of_the_whole

__all__ = ["ELEMENT_PHYSICS", "ElementCase", "ExactState", "check_element", "mesh_element", "same_cell"]

ELEMENT_PHYSICS = ("plane stress", "plane strain", "axisymmetric", "solid", "heat", "axisymmetric heat")
_EXACT, _PATCH, _ORDER = 1e-12, 1e-10, 0.2


@dataclass(frozen=True)
class ExactState:
    """A state that the element holds exactly: ``values`` (n, dim) → (n, unknowns per node), ``energy`` of the patch.
    ``balanced`` False: it needs a load inside (constant transverse shear of a plate); only its energy is looked at."""

    name: str
    values: Callable[[np.ndarray], np.ndarray]
    energy: float
    balanced: bool = True


@dataclass(frozen=True)
class ElementCase:
    """An element and what is claimed of it (module notes).

    ``build(points, cells)``: a structure without conditions whose unknowns stand node by node; ``points`` (n, dim) and
    ``cells`` of a patch, ``inside`` its nodes that no exact state loads; ``motions(points)``: (n, per node, m) motions
    without energy (None: those of a rigid body); ``body``: Rᵀ M R of the patch about the origin; ``loads``: load case →
    Rᵀ f; ``numberings``: orders of the nodes of one cell that mean the same cell; ``turn``: a rotation and a shift
    after which the element is the same (None: a random one); ``broken``: name → a call that has to be refused, and with
    which exception; ``errors``: number of cells → norm → error of a smooth problem, with the claimed ``orders`` and the
    three ``sizes``; ``skip``: check → reason, for one that does not fit."""

    name: str
    build: Callable[[np.ndarray, np.ndarray], LinearStructure]
    points: np.ndarray
    cells: np.ndarray
    inside: np.ndarray
    states: tuple[ExactState, ...]
    motions: Callable[[np.ndarray], np.ndarray] | None = None
    body: np.ndarray | None = None
    loads: Mapping[str, np.ndarray] = field(default_factory=dict)
    numberings: Sequence[Sequence[int]] = ()
    turn: tuple[np.ndarray, np.ndarray] | None = None
    broken: Mapping[str, tuple[Callable[[], Any], type[Exception]]] = field(default_factory=dict)
    errors: Callable[[int], Mapping[str, float]] | None = None
    orders: Mapping[str, float] = field(default_factory=dict)
    sizes: tuple[int, ...] = (4, 8, 16)
    skip: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        unknown = set(self.skip) - set(ELEMENT_CHECKS)
        if unknown:
            raise ValueError(f"ElementCase: skip: unknown check {', '.join(sorted(unknown))}")


def _judged(value: float, limit: float, note: str = "") -> LawFinding:
    return LawFinding(float(value), limit, bool(value <= limit), note)


def _na(why: str) -> LawFinding:
    return LawFinding(None, None, None, why)


def _by_node(s: LinearStructure) -> np.ndarray:
    """(nodes, unknowns per node) numbers of the unknowns."""
    return np.hstack([g.numbers() for g in s.unknowns()])


def _dense(A: Any) -> np.ndarray:
    return np.asarray(A.toarray() if hasattr(A, "toarray") else A, float)


class _Patch:
    """The patch and its cells one by one, built once."""

    def __init__(self, case: ElementCase) -> None:
        self.case = case
        self.X, self.cells = np.asarray(case.points, float), np.asarray(case.cells, np.int64)
        self.whole = case.build(self.X, self.cells)
        self.at = _by_node(self.whole)
        self.K, self.M = _dense(self.whole.stiffness()), _dense(self.whole.mass())
        own = np.arange(self.cells.shape[1])[None]
        self.single = [case.build(self.X[c], own) for c in self.cells]
        self.Ke = [_dense(s.stiffness())[np.ix_(_by_node(s).ravel(), _by_node(s).ravel())] for s in self.single]
        self.Me = [_dense(s.mass())[np.ix_(_by_node(s).ravel(), _by_node(s).ravel())] for s in self.single]

    def motions(self, X: np.ndarray, s: LinearStructure) -> np.ndarray:
        """(n · per node, m) motions without energy, as they are given."""
        if self.case.motions is not None:
            R = np.asarray(self.case.motions(X), float)
            return R.reshape(-1, R.shape[-1])
        return motions_of_the_whole(s.unknowns())[_by_node(s).ravel()]

    def vector(self, state: ExactState) -> np.ndarray:
        """(nodes, per node)"""
        return np.asarray(state.values(self.X), float).reshape(self.at.shape)


def _symmetric(p: _Patch) -> LawFinding:
    return _judged(max(float(np.abs(A - A.T).max()) / max(float(np.abs(A).max()), 1e-300) for A in (p.K, p.M)), _EXACT)


def _motions(p: _Patch) -> LawFinding:
    worst = 0.0
    for c, s, K in zip(p.cells, p.single, p.Ke, strict=True):
        R = p.motions(p.X[c], s)
        worst = max(worst, float((np.abs(K @ R).max(axis=0) / (np.abs(K).sum(axis=1).max()
                                                               * np.maximum(np.abs(R).max(axis=0), 1e-300))).max()))
    return _judged(worst, _EXACT)


def _other_motions(p: _Patch) -> LawFinding:
    more, low = 0, math.inf
    for c, s, K in zip(p.cells, p.single, p.Ke, strict=True):
        d = np.sqrt(np.maximum(np.diag(K), 1e-300))
        R = p.motions(p.X[c], s)
        R = R / np.maximum(np.linalg.norm(R, axis=0), 1e-300)
        known = int((np.linalg.svd(R, compute_uv=False) > 1e-9).sum())
        w = np.sort(np.linalg.eigvalsh(K / d / d[:, None]))
        more = max(more, int((w <= 1e-9 * w[-1]).sum()) - known)
        low = min(low, float(w[known] / w[-1]) if known < len(w) else math.inf)
    return LawFinding(float(more), 0.0, more == 0, f"next eigenvalue {low:.1e} of the largest")


def _states(p: _Patch) -> LawFinding:
    inside = np.zeros(len(p.X), bool)
    inside[p.case.inside] = True
    states = [s for s in p.case.states if s.balanced]
    if not inside.any() or not states:
        return _na("no nodes inside the patch, or no state in balance without loads")
    size = float(np.ptp(p.X, axis=0).max())
    i, o = p.at[inside].ravel(), p.at[~inside].ravel()
    turning = np.concatenate([np.full(len(g.components), g.quantity == "rotation") for g in p.whole.unknowns()])
    worst, which = 0.0, ""
    for state in states:
        U = p.vector(state)
        u = np.zeros(p.K.shape[0])
        u[p.at] = U
        found = np.linalg.solve(p.K[np.ix_(i, i)], -p.K[np.ix_(i, o)] @ u[o])
        far = np.abs(found.reshape(-1, U.shape[1]) - U[inside]).max(axis=0)
        moved = max(float(np.abs(U[:, ~turning]).max(initial=0.0)),
                    size * float(np.abs(U[:, turning]).max(initial=0.0)))
        e = float((far * np.where(turning, size, 1.0)).max()) / max(moved, 1e-300)
        if e >= worst:
            worst, which = e, state.name
    return _judged(worst, _PATCH, f"worst: {which}")


def _energy(p: _Patch) -> LawFinding:
    if not p.case.states:
        return _na("no exact state is claimed")
    worst, which = 0.0, ""
    for state in p.case.states:
        u = np.zeros(p.K.shape[0])
        u[p.at] = p.vector(state)
        e = abs(0.5 * float(u @ p.K @ u) / state.energy - 1.0)
        if e >= worst:
            worst, which = e, state.name
    return _judged(worst, _PATCH, f"worst: {which}")


def _mass(p: _Patch) -> LawFinding:
    if p.case.body is None:
        return _na("no mass is claimed")
    R = p.motions(p.X, p.whole)
    n = p.at.ravel()
    got, want = R.T @ p.M[np.ix_(n, n)] @ R, np.asarray(p.case.body, float)
    size = np.sqrt(np.outer(np.diag(want), np.diag(want)))
    return _judged(float((np.abs(got - want) / size).max()), _EXACT)


def _loads(p: _Patch) -> LawFinding:
    if not p.case.loads:
        return _na("no load is claimed")
    names, F = p.whole.loads()
    R, n, worst = p.motions(p.X, p.whole), p.at.ravel(), 0.0
    for k, want in p.case.loads.items():
        f = F[n, names.index(k)]
        size = np.maximum(np.asarray(np.abs(f) @ np.abs(R)), 1e-300)
        worst = max(worst, float((np.abs(R.T @ f - np.asarray(want)) / size).max()))
    return _judged(worst, _EXACT)


def _assembled(p: _Patch) -> LawFinding:
    worst = 0.0
    for whole, parts in ((p.K, p.Ke), (p.M, p.Me)):
        A = np.zeros_like(whole)
        for c, part in zip(p.cells, parts, strict=True):
            numbers = p.at[c].ravel()
            for a, i in enumerate(numbers):
                for b, j in enumerate(numbers):
                    A[i, j] += part[a, b]
        worst = max(worst, float(np.abs(A - whole).max()) / max(float(np.abs(whole).max()), 1e-300))
    return _judged(worst, _EXACT)


def _numbering(p: _Patch) -> LawFinding:
    rng = np.random.default_rng(1)
    new = rng.permutation(len(p.X))                                                   # old node i has the number new[i]
    X = np.empty_like(p.X)
    X[new] = p.X
    ways = [np.asarray(w, np.int64) for w in p.case.numberings] or [np.arange(p.cells.shape[1])]
    cells = np.stack([new[c][ways[int(rng.integers(len(ways)))]] for c in p.cells])[rng.permutation(len(p.cells))]
    s = p.case.build(X, cells)
    n, worst = _by_node(s)[new].ravel(), 0.0
    for A, B in ((p.K, _dense(s.stiffness())), (p.M, _dense(s.mass()))):
        old = A[np.ix_(p.at.ravel(), p.at.ravel())]
        worst = max(worst, float(np.abs(B[np.ix_(n, n)] - old).max()) / max(float(np.abs(old).max()), 1e-300))
    return _judged(worst, _EXACT, f"{len(ways)} ways to number a cell")


def _turned(p: _Patch) -> LawFinding:
    dim = p.X.shape[1]
    if p.case.turn is None:
        rng = np.random.default_rng(2)
        Q = np.linalg.qr(rng.normal(size=(dim, dim)))[0]
        Q[:, 0] *= np.sign(np.linalg.det(Q))
        away = np.asarray(rng.normal(size=dim))
    else:
        Q, away = (np.asarray(a, float) for a in p.case.turn)
    s = p.case.build(p.X @ Q.T + away, p.cells)
    vectors = ("displacement", "rotation")
    blocks = [Q if g.quantity in vectors and len(g.components) == dim else np.eye(len(g.components))
              for g in p.whole.unknowns()]
    T = np.zeros((p.at.shape[1],) * 2)
    k = 0
    for b in blocks:
        T[k:k + len(b), k:k + len(b)] = b
        k += len(b)
    n, m, nn = p.at.ravel(), _by_node(s).ravel(), len(p.X)
    worst = 0.0
    for A, B in ((p.K, _dense(s.stiffness())), (p.M, _dense(s.mass()))):
        A4 = A[np.ix_(n, n)].reshape(nn, len(T), nn, len(T))
        want = np.einsum("ij,ajbk,lk->aibl", T, A4, T).reshape(len(n), len(n))
        worst = max(worst, float(np.abs(B[np.ix_(m, m)] - want).max()) / max(float(np.abs(want).max()), 1e-300))
    return _judged(worst, _EXACT)


def _refused(p: _Patch) -> LawFinding:
    if not p.case.broken:
        return _na("no broken cell is given")
    let = []
    for name, (call, error) in p.case.broken.items():
        try:
            call()
            let.append(f"{name}: accepted")
        except error:
            pass
        except Exception as e:  # noqa: BLE001 - another exception than the one that names the problem
            let.append(f"{name}: {type(e).__name__}")
    return LawFinding(float(len(let)), 0.0, not let, "; ".join(let) or ", ".join(p.case.broken))


def _convergence(p: _Patch) -> LawFinding:
    if p.case.errors is None:
        return _na("no smooth problem is given")
    rows = [p.case.errors(n) for n in p.case.sizes]
    h = np.log([1.0 / n for n in p.case.sizes])
    got = {k: float(np.polyfit(h, np.log([max(r[k], 1e-300) for r in rows]), 1)[0]) for k in p.case.orders}
    worst = max(p.case.orders[k] - got[k] for k in got)
    return _judged(worst, _ORDER, ", ".join(f"{k} {got[k]:.2f} (claimed {p.case.orders[k]:g})" for k in got))


ELEMENT_CHECKS: dict[str, Callable[[_Patch], LawFinding]] = {
    "symmetric": _symmetric, "motions": _motions, "no other motion": _other_motions, "exact states": _states,
    "energy": _energy, "mass": _mass, "loads": _loads, "assembled": _assembled, "numbering": _numbering,
    "turned": _turned, "refused": _refused, "convergence": _convergence}


def check_element(case: ElementCase) -> dict[str, LawFinding]:
    """Check → value, limit, ``ok`` (None: does not apply, with the reason), as the module notes list them."""
    p = _Patch(case)
    out = {}
    for name, f in ELEMENT_CHECKS.items():
        if name in case.skip:
            out[name] = _na(case.skip[name])
            continue
        try:
            out[name] = f(p)
        except (ValueError, ArithmeticError, IndexError, RuntimeError, np.linalg.LinAlgError) as e:
            out[name] = LawFinding(None, None, False, f"{type(e).__name__}: {e}"[:200])
    return out


# ------------------------------------------------------------------------------------- the cells of a general mesh
def same_cell(ref: ReferenceElement) -> list[tuple[int, ...]]:
    """All orders of the nodes that describe the same cell with the same orientation: turns of the reference cell."""
    X, out = ref.nodes, []
    if ref.cell in ("tri", "tet"):
        d = ref.dim
        V = np.vstack([np.zeros(d), np.eye(d)])
        for q in permutations(range(d + 1)):
            A = (V[list(q)][1:] - V[q[0]]).T
            if np.linalg.det(A) > 0:
                out.append((V[q[0]], A))
    else:
        for axes in permutations(range(ref.dim)):
            for signs in product((1.0, -1.0), repeat=ref.dim):
                A = np.zeros((ref.dim, ref.dim))
                A[np.arange(ref.dim), axes] = signs
                if np.linalg.det(A) > 0:
                    out.append((np.zeros(ref.dim), A))
    return [tuple(int(np.argmin(np.linalg.norm(X - (a + A @ x), axis=1))) for x in X) for a, A in out]


def _box_moments(lengths: Sequence[float], density: float) -> np.ndarray:
    """Rᵀ M R about the origin of a box from the origin, from a rule that is exact for squares."""
    x, w = np.polynomial.legendre.leggauss(2)
    axes = [(0.5 * L * (1.0 + x), 0.5 * L * w) for L in lengths]
    P = np.array(list(product(*(a[0] for a in axes))))
    W = np.array([math.prod(c) for c in product(*(a[1] for a in axes))])
    dim = len(lengths)
    R = motions_of_the_whole((Unknowns("displacement", tuple("xyz"[:dim]), "length", P),)).reshape(len(P), dim, -1)
    return np.asarray(density * np.einsum("p,pai,paj->ij", W, R, R))


def _even(name: str, counts: Sequence[int], L: Sequence[float]) -> Mesh:
    if len(counts) == 2:
        return rectangle(counts[0], counts[1], L[0], L[1], element=name)
    return box(counts[0], counts[1], counts[2], L[0], L[1], L[2], element=name)


def _linear(G: np.ndarray) -> Callable[[np.ndarray], np.ndarray]:
    return lambda X: np.asarray(X @ G.T)


def mesh_element(name: str, physics: str) -> ElementCase:
    """The case of a cell of :data:`~toporlogy.fem.mesh.reference.ELEMENTS` for one of :data:`ELEMENT_PHYSICS`:
    distorted cells with straight sides in a box, made of a material with numbers of size one."""
    ref = get(name)
    if physics not in ELEMENT_PHYSICS or (physics == "solid") != (ref.dim == 3) and physics != "heat":
        raise ValueError(f"{name}: physics {' | '.join(ELEMENT_PHYSICS)} that fits {ref.dim} dimensions, got "
                         f"{physics!r}")
    dim, L = ref.dim, (1.2, 0.9, 0.7)[:ref.dim]
    m = perturb(_even(name, (3, 3) if dim == 2 else (3, 2, 2), L), 0.06, seed=5)
    inside = np.setdiff1d(np.arange(m.n_nodes), m.boundary_nodes())
    t = 0.4 if dim == 2 else 1.0
    mirrored = m.points * np.array([-1.0] + [1.0] * (dim - 1))
    collapsed, folded = m.points.copy(), m.points.copy()
    c = m.cells[0, :ref.n_vertices]
    collapsed[m.cells[0]] = m.points[c[0]] + (m.points[m.cells[0]] - m.points[c[0]]) * ([1.0] * (dim - 1) + [0.0])
    folded[c[0]] = 2.5 * m.points[c].mean(axis=0) - 1.5 * m.points[c[0]]
    around, heat = physics.startswith("axisymmetric"), physics.endswith("heat")
    make = (_ring_heat_case if heat else _ring_case) if around else _heat_case if heat else _elastic_case
    build, states, body, loads, errors = make(name, physics, L, t, ref.degree)

    def broken(points: np.ndarray, error: type[Exception]) -> tuple[Callable[[], Any], type[Exception]]:
        return (lambda: build(points, m.cells[:1])), error
    refused = {"mirrored": broken(mirrored, kn.InvertedElementError),
               "collapsed": broken(collapsed, kn.DegenerateElementError),
               "folded": broken(folded, kn.InvertedElementError)}
    if around:
        refused["over the axis"] = broken(m.points - [0.1, 0.0], kn.InvertedElementError)
    motions = (lambda X: np.ones((len(X), 1, 1))) if heat else \
        (lambda X: np.tile([[0.0], [1.0]], (len(X), 1, 1))) if around else None
    return ElementCase(
        f"{name} {physics}", build, m.points, m.cells, inside, states, motions, body, loads, same_cell(ref),
        (np.eye(2), np.array([0.0, 0.7])) if around else None, refused, errors,
        {"l2": ref.degree + 1.0, "energy": float(ref.degree)}, _SIZES.get(name, (4, 8, 16)))


_SIZES = {"T3": (16, 24, 32), "H8": (4, 8, 12), "T4": (10, 13, 16), "T10": (6, 8, 10)}      # simplices show it late
_Parts = tuple[Callable[[np.ndarray, np.ndarray], LinearStructure], tuple[ExactState, ...], np.ndarray,
               dict[str, np.ndarray], Callable[[int], Mapping[str, float]]]


def _elastic_case(name: str, physics: str, L: Sequence[float], t: float, degree: int) -> _Parts:
    dim, E, nu, rho = len(L), 2.0, 0.3, 1.5
    plane = "strain" if physics == "plane strain" else "stress"
    material = Elastic(E, nu, rho=rho)
    D = material.matrix(dim, plane)
    g = np.array([0.3, -1.0, 0.6])[:dim]
    V = math.prod(L) * t

    def build(points: np.ndarray, cells: np.ndarray) -> LinearStructure:
        return ElasticModel(Mesh(points, cells, name), material, thickness=t, plane=plane).gravity(g, case="weight")
    pairs = [(i, i) for i in range(dim)] + ([(0, 1)] if dim == 2 else [(1, 2), (0, 2), (0, 1)])
    states = []
    for a, (i, j) in enumerate(pairs):
        G = np.zeros((dim, dim))
        G[i, j] += 0.5
        G[j, i] += 0.5
        states.append(ExactState(f"strain {'xyz'[i]}{'xyz'[j]}", _linear(G), 0.5 * float(D[a, a]) * V))
    if degree >= 2:
        states.append(_bending(E, nu, L, t, plane if dim == 2 else "solid"))
    body = _box_moments(L, rho * t)
    loads = {"weight": body[:, :dim] @ g}

    def errors(n: int) -> Mapping[str, float]:
        r = mms_case(name, n, 0.3, distort=0.15, seed=n, plane=plane)
        return {"l2": r["l2"], "energy": r["energy"]}
    return build, tuple(states), body, loads, errors


def _bending(E: float, nu: float, L: Sequence[float], t: float, plane: str) -> ExactState:
    """σ_x = y and nothing else (plane strain: with σ_z = ν σ_x): quadratic displacements in balance."""
    if plane == "strain":
        E, nu = E / (1.0 - nu * nu), nu / (1.0 - nu)

    def values(X: np.ndarray) -> np.ndarray:
        x, y = X[:, 0], X[:, 1]
        if X.shape[1] == 2:
            return np.stack([x * y, -0.5 * (x * x + nu * y * y)], axis=1) / E
        z = X[:, 2]
        return np.stack([x * y, -0.5 * (x * x + nu * (y * y - z * z)), -nu * y * z], axis=1) / E
    return ExactState("bending", values, L[0] * L[1] ** 3 / 3.0 * (L[2] if len(L) == 3 else t) / (2.0 * E))


def _ring_case(name: str, physics: str, L: Sequence[float], t: float, degree: int) -> _Parts:
    """A solid cylinder: the patch begins at the axis."""
    E, nu, rho, (R, H) = 2.0, 0.3, 1.5, L
    material, V = Elastic(E, nu, rho=rho), math.pi * R * R * H
    D = material.matrix(2, "axisymmetric")

    def build(points: np.ndarray, cells: np.ndarray) -> LinearStructure:
        return ElasticModel(Mesh(points, cells, name), material, "axisymmetric").gravity([0.0, -1.0], case="weight")
    wider, longer, sheared = np.array([[1.0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
    states = [ExactState("wider", _linear(np.diag([1.0, 0.0])), 0.5 * float(wider @ D @ wider) * V),
              ExactState("longer", _linear(np.diag([0.0, 1.0])), 0.5 * float(longer @ D @ longer) * V),
              ExactState("sheared", _linear(np.array([[0.0, 0.0], [1.0, 0.0]])), 0.5 * float(sheared @ D @ sheared) * V,
                         False)]                                                  # needs forces along the axis inside
    if degree >= 2:                                                               # a plate that bends into a sphere
        b = 2.0 * nu / (1.0 - nu)
        states.append(ExactState("spherical bending", lambda X: np.stack(
            [X[:, 0] * X[:, 1], -0.5 * (X[:, 0] ** 2 + b * X[:, 1] ** 2)], axis=1), E / (1.0 - nu) * V * H * H / 3.0))
    return build, tuple(states), np.array([[rho * V]]), {"weight": np.array([-rho * V])}, lambda n: _ring_errors(
        perturb(_even(name, (n, n), (1.0, 1.0)), 0.15 / n, seed=n))


def _surface(m: Mesh) -> np.ndarray:
    """Boundary nodes that are not on the axis alone, for a cylinder of radius and height 1."""
    n = m.boundary_nodes()
    x, y = m.points[n].T
    return np.asarray(n[(x > 1.0 - 1e-9) | (y < 1e-9) | (y > 1.0 - 1e-9)])


def _ring_errors(mesh: Mesh) -> dict[str, float]:
    """Relative errors of u = (sin πx, cos πx/2) sin πy in a cylinder of radius and height 1 that is held outside."""
    E, nu, a = 1.0, 0.3, np.pi
    lam, mu = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), E / (2.0 * (1.0 + nu))

    def u(X: np.ndarray) -> np.ndarray:
        return np.asarray(np.stack([np.sin(a * X[:, 0]), np.cos(a * X[:, 0] / 2.0)], axis=1) * np.sin(a * X[:, 1:2]))

    def slope(X: np.ndarray) -> np.ndarray:
        x, s, c = X[:, 0], np.sin(a * X[:, 1]), np.cos(a * X[:, 1])
        return np.stack([np.stack([a * np.cos(a * x) * s, a * np.sin(a * x) * c], axis=1),
                         np.stack([-a / 2.0 * np.sin(a * x / 2.0) * s, a * np.cos(a * x / 2.0) * c], axis=1)], axis=1)

    def body(X: np.ndarray) -> np.ndarray:
        x, s, c = X[:, 0], np.sin(a * X[:, 1]), np.cos(a * X[:, 1])
        v, w = u(X).T
        round_ = -a * a * v + a * np.cos(a * x) * s / x - v / x ** 2                  # v″ + v′/x − v/x²
        out = mu * (round_ - a * a * v) + (lam + mu) * (round_ - a * a / 2.0 * np.sin(a * x / 2.0) * c)
        up = mu * (-1.25 * a * a * w - a / 2.0 * np.sin(a * x / 2.0) * s / x) + (lam + mu) * (
            a * a * np.cos(a * x) * c + a * np.sin(a * x) * c / x - a * a * w)
        return -np.stack([out, up], axis=1)
    p = ElasticProblem(mesh, Elastic(E, nu).matrix(2, "axisymmetric"), around=True)
    n, axis = _surface(mesh), mesh.nodes_where(lambda X: X[:, 0] < 1e-9)
    f = p.body_force(body, degree=2 * mesh.ref.degree + 4)
    return p.errors(p.solve(f, Dirichlet.fixed(np.concatenate([2 * n, 2 * n + 1, 2 * axis]))).u[:, 0], u, slope)


def _ring_heat_case(name: str, physics: str, L: Sequence[float], t: float, degree: int) -> _Parts:
    k, c, (R, H) = 1.7, 2.5, L
    V = math.pi * R * R * H

    def build(points: np.ndarray, cells: np.ndarray) -> LinearStructure:
        p = HeatProblem(Mesh(points, cells, name), k, around=True)
        return MatrixStructure((Unknowns("temperature", ("T",), "temperature", points),), p.K, p.capacity(c),
                               {"source": p.body_force([0.8])})
    states = [ExactState("slope y", lambda X: X[:, 1:2], 0.5 * k * V),
              ExactState("slope x", lambda X: X[:, :1], 0.5 * k * V, False)]
    if degree >= 2:                                                                # x² − 2 y², its flow has no source
        states.append(ExactState("saddle", lambda X: X[:, :1] ** 2 - 2.0 * X[:, 1:2] ** 2,
                                 0.5 * k * V * (2.0 * R * R + 16.0 * H * H / 3.0)))
    return build, tuple(states), np.array([[c * V]]), {"source": np.array([0.8 * V])}, lambda n: _ring_heat_errors(
        perturb(_even(name, (n, n), (1.0, 1.0)), 0.15 / n, seed=n))


def _ring_heat_errors(mesh: Mesh) -> dict[str, float]:
    """Relative errors of T = cos(πx/2) sin(πy) in a cylinder of radius and height 1 with T = 0 around it."""
    a, p, deg = np.pi, HeatProblem(mesh, around=True), 2 * mesh.ref.degree + 4

    def source(X: np.ndarray) -> np.ndarray:
        x, s = X[:, :1], np.sin(a * X[:, 1:2])
        return np.asarray((1.25 * a * a * np.cos(a * x / 2.0) + a / 2.0 * np.sin(a * x / 2.0) / x) * s)
    u = p.solve(p.body_force(source, degree=deg), Dirichlet.fixed(_surface(mesh))).u[:, 0][mesh.cells]
    g = p.at(rule(mesh.ref.cell, deg))
    x, y = g.x[..., 0], g.x[..., 1]
    exact = np.cos(a * x / 2.0) * np.sin(a * y)
    slope = np.stack([-a / 2.0 * np.sin(a * x / 2.0) * np.sin(a * y), a * np.cos(a * x / 2.0) * np.cos(a * y)], axis=-1)
    d0, d1 = u @ g.N.T - exact, np.einsum("en,eqni->eqi", u, g.dNdx) - slope
    w = g.dV
    return {"l2": math.sqrt(float((d0 ** 2 * w).sum()) / float((exact ** 2 * w).sum())),
            "energy": math.sqrt(float((d1 ** 2 * w[..., None]).sum()) / float((slope ** 2 * w[..., None]).sum()))}


def _heat_case(name: str, physics: str, L: Sequence[float], t: float, degree: int) -> _Parts:
    dim, k, c = len(L), 1.7, 2.5
    V = math.prod(L) * t

    def problem(m: Mesh) -> HeatProblem:
        return HeatProblem(m, k, t if dim == 2 else 1.0)

    def build(points: np.ndarray, cells: np.ndarray) -> LinearStructure:
        p = problem(Mesh(points, cells, name))
        return MatrixStructure((Unknowns("temperature", ("T",), "temperature", points),), p.K, p.capacity(c),
                               {"source": p.body_force([0.8])})
    states = [ExactState(f"slope {'xyz'[i]}", _linear(np.eye(dim)[i:i + 1]), 0.5 * k * V) for i in range(dim)]
    if degree >= 2:                                                                   # x² − y², its flow has no source
        states.append(ExactState("saddle", lambda X: X[:, :1] ** 2 - X[:, 1:2] ** 2,
                                 0.5 * k * 4.0 * V * (L[0] ** 2 + L[1] ** 2) / 3.0))

    def errors(n: int) -> Mapping[str, float]:
        return _heat_errors(perturb(_even(name, (n,) * dim, (1.0,) * dim), 0.15 / n, seed=n))
    return build, tuple(states), np.array([[c * V]]), {"source": np.array([0.8 * V])}, errors


def _heat_errors(mesh: Mesh) -> dict[str, float]:
    """Relative errors of T = Π sin(π x_i) on the unit box with −ΔT = dim π² T and T = 0 around it."""
    dim, p = mesh.dim, HeatProblem(mesh)

    def T(x: np.ndarray) -> np.ndarray:
        return np.asarray(np.prod(np.sin(np.pi * x), axis=-1))
    deg = 2 * mesh.ref.degree + 4
    f = p.body_force(lambda x: dim * np.pi ** 2 * T(x)[:, None], degree=deg)
    u = p.solve(f, Dirichlet.fixed(mesh.boundary_nodes())).u[:, 0]
    g = kn.geometry(mesh.ref, mesh.cell_points(), rule(mesh.ref.cell, deg))
    ue = u[mesh.cells]
    exact, s, c = T(g.x), np.sin(np.pi * g.x), np.cos(np.pi * g.x)
    slope = np.stack([np.pi * c[..., i] * np.prod(np.delete(s, i, axis=-1), axis=-1) for i in range(dim)], axis=-1)
    d0 = ue @ g.N.T - exact
    d1 = np.einsum("en,eqni->eqi", ue, g.dNdx) - slope
    return {"l2": math.sqrt(float((d0 ** 2 * g.dV).sum()) / float((exact ** 2 * g.dV).sum())),
            "energy": math.sqrt(float((d1 ** 2 * g.dV[..., None]).sum()) / float((slope ** 2 * g.dV[..., None]).sum()))}
