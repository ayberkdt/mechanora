"""Memory of the direct solution and of the history solver (docs/foundations/prereg/SE5_memory.md, MM1-MM6)."""
from __future__ import annotations

import weakref
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.core.constitutive import TimeStep
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.core.viscoplastic import DruckerPrager, PhysicalJ2
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.history import HistoryProblem, _Free, _StepProblem
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.solvers.diagnostics import StepCost
from toporlogy.solvers.ordering import MeshOrder
from toporlogy.solvers.supernodal import CholeskyPivotError, SupernodalCholesky, SupernodalLDL, SupernodalLU

K, G, SY = 160e9, 80e9, 400e6                               # synthetic metal [Pa]


def _system(element: str = "H8") -> tuple[sp.csr_matrix, Any]:
    """Elastic stiffness of a clamped bar on its free DOFs and its order."""
    # 12 x 5 x 5 since run 4: the first bar, 8 x 3 x 3, had three blocks and only two update matrices
    m = box(12, 5, 5, 4.0, 1.0, 1.0) if element == "H8" else box(4, 2, 2, 4.0, 1.0, 1.0, element=element)
    p = ElasticProblem(m, isotropic_stiffness(1.0, 0.3))
    free = np.setdiff1d(np.arange(p.ndof), m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9)))
    A = p.K[free][:, free].tocsr()
    A.sort_indices()
    return A, MeshOrder(m.points, 3).pattern(A, free)


def _previous_cholesky(s: SupernodalCholesky, U: sp.csr_matrix, b: np.ndarray) -> np.ndarray:
    """The Cholesky as it was before this slice, every block an array of its own (entry-by-entry updates)."""
    data, L, pending = s._values(U), [], {}
    for k, blk in enumerate(s._blocks):
        ns, nr = blk.stop - blk.start, len(blk.struct)
        F = np.zeros((ns + nr, ns + nr))
        F11, F21 = np.zeros((ns, ns)), np.zeros((nr, ns))
        F11.ravel()[blk.dst11] = data[blk.src11]
        F21.ravel()[blk.dst21] = data[blk.src21]
        F[:ns, :ns], F[ns:, :ns] = np.tril(F11) + np.tril(F11, -1).T, F21
        where = np.concatenate([np.arange(blk.start, blk.stop), blk.struct])
        for c, *_ in blk.children:
            rows, Uc = pending.pop(c)
            at = np.searchsorted(where, rows)
            F[np.ix_(at, at)] += Uc
        L11 = np.linalg.cholesky(F[:ns, :ns])
        L21 = sla.solve_triangular(L11, F[ns:, :ns].T, lower=True).T
        pending[k] = (blk.struct, F[ns:, ns:] - L21 @ L21.T)
        L.append((L11, L21))
    y = b[s.order].copy()
    for blk, (L11, L21) in zip(s._blocks, L, strict=True):
        y[blk.start:blk.stop] = sla.solve_triangular(L11, y[blk.start:blk.stop], lower=True)
        y[blk.struct] -= L21 @ y[blk.start:blk.stop]
    for blk, (L11, L21) in zip(reversed(s._blocks), reversed(L), strict=True):
        r = y[blk.start:blk.stop] - L21.T @ y[blk.struct]
        y[blk.start:blk.stop] = sla.solve_triangular(L11.T, r, lower=False)
    x = np.empty_like(y)
    x[s.order] = y
    return x


def _views(s: Any) -> list[Any]:
    if isinstance(s, SupernodalCholesky):
        return [*s._L11, *s._L21]
    if isinstance(s, SupernodalLDL):
        return [*(d[0] for d in s._D), *s._Xt]
    return [t for f in s._f for t in (f[0], f[2], f[3])]


def _shift(A: sp.csr_matrix, factor: float) -> sp.csr_matrix:
    """A − factor · diag(A) with the pattern of A (a sparse difference drops the entries that are zero; run 1)."""
    B = A.copy()
    rows = np.repeat(np.arange(A.shape[0]), np.diff(A.indptr))
    B.data[A.indices == rows] *= 1.0 - factor
    return B


@pytest.mark.parametrize("kind", ["cholesky", "ldl", "lu"])
def test_mm1_mm3_one_array_used_again(kind: str) -> None:
    A, p = _system()
    B = _shift(A, 0.4) if kind == "ldl" else 1.7 * A
    skew = A.copy()
    if kind == "lu":
        rows = np.repeat(np.arange(A.shape[0]), np.diff(A.indptr))
        skew.data = A.data * (1.0 + 0.05 * np.sign(A.indices - rows))
        B = (1.7 * skew).tocsr()
    make = {"cholesky": SupernodalCholesky, "ldl": SupernodalLDL, "lu": SupernodalLU}[kind]
    s, fresh = make(p.order, p.blocks), make(p.order, p.blocks)

    def run(f: Any, M: sp.csr_matrix) -> None:
        f.factor(p.upper_triangle(M.data), *((M.data[p.mirror[p.upper]],) if kind == "lu" else ()))
    first = skew if kind == "lu" else (_shift(A, 0.2) if kind == "ldl" else A)
    run(s, first)
    start, size = s._store.__array_interface__["data"][0], len(s._store)
    pivots = sum((blk.stop - blk.start) ** 2 for blk in s._blocks)
    assert size == (2 * (s.peak_entries()[0] - pivots) + pivots if kind == "lu" else s.peak_entries()[0])
    lo, hi = start, start + 8 * size
    for v in _views(s):
        a = v.numpy()
        if a.size:
            at = a.__array_interface__["data"][0]
            assert lo <= at < hi and np.shares_memory(a, s._store)
    run(s, B)
    assert s._store.__array_interface__["data"][0] == start
    run(fresh, B)
    b = np.random.default_rng(1).normal(size=A.shape[0])
    x = s.solve(b)
    assert np.array_equal(x, fresh.solve(b)) and np.array_equal(s.pivots(), fresh.pivots())
    err = float(np.abs(B @ x - b).max() / (abs(B).sum(axis=1).max() * np.abs(x).max()))
    print(f"MM1/MM3 {kind}: {size} entries in one array, backward error after the second factorisation {err:.1e}")
    assert err <= 1e-13


@pytest.mark.parametrize("element", ["H8", "T10"])
def test_mm2_against_the_previous_implementation(element: str) -> None:
    A, p = _system(element)
    s = SupernodalCholesky(p.order, p.blocks)
    U = p.upper_triangle(A.data)
    s.factor(U)
    b = np.random.default_rng(0).normal(size=A.shape[0])
    x, y = s.solve(b), _previous_cholesky(s, U, b)
    d = float(np.abs(x - y).max() / np.abs(y).max())
    print(f"MM2 {element}: {A.shape[0]} unknowns, difference {d:.1e}")
    assert d <= 1e-12


def test_mm4_no_factor_after_a_failure() -> None:
    A, p = _system()
    s = SupernodalCholesky(p.order, p.blocks)
    s.factor(p.upper_triangle(A.data))
    b = np.ones(A.shape[0])
    s.solve(b)
    with pytest.raises(CholeskyPivotError):
        s.factor(p.upper_triangle(_shift(A, 0.4).data))
    with pytest.raises(RuntimeError, match="factor"):
        s.solve(b)


@pytest.mark.parametrize("element", ["H8", "T10", "Q4", "Q9"])
def test_mm5_strain_matrices_are_not_stored(element: str) -> None:
    m = (box(5, 4, 4, element="H8") if element == "H8" else box(3, 2, 2, element=element) if element == "T10"
         else rectangle(9, 7, element=element))
    law = DruckerPrager(K, G, 0.3, SY, hardening=2e9, a_flow=0.05)              # a tangent that is not symmetric
    p = HistoryProblem(m, law)
    u = 4e-3 * np.random.default_rng(2).normal(size=p.ndof) / max(5, m.n_cells ** (1 / m.dim))
    B = kn.strain_matrix(p.geom.dNdx)
    assert np.array_equal(p.B, B)
    eps = np.einsum("eqkj,ej->eqk", B, u[p.cell_dofs])
    H = p._grad(u).reshape(p.ne, p.nq, m.dim, m.dim)
    pairs = [(0, 0), (1, 1), (0, 1)] if m.dim == 2 else [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    got = np.stack([H[..., i, j] * (1.0 if i == j else 2.0) for i, j in pairs], -1)
    assert np.array_equal(got, eps)
    r = p._evaluate(u, TimeStep(0.0, 1.0))
    f, Ke = p._internal(r, u)
    sig, C = r.stress.reshape(p.ne, p.nq, p.k), r.tangent.reshape(p.ne, p.nq, p.k, p.k)
    assert np.array_equal(Ke, kn.btcb(B, C, p.dV)) and float(np.mean(r.diagnostics["plastic"])) > 0.1
    assert np.array_equal(f, np.bincount(p.cell_dofs.ravel(), kn.bts(B, sig, p.dV).ravel(), p.ndof))


def test_mm6_what_is_kept() -> None:
    m = box(6, 3, 3, 4.0, 1.0, 1.0)
    p = HistoryProblem(m, PhysicalJ2(K, G, SY, hardening=2e9))
    size = p.ne * p.nq * p.k * p.cell_dofs.shape[1]
    kept = [k for k, v in vars(p).items() if isinstance(v, np.ndarray) and v.size >= size]
    assert kept == []
    held = m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9))
    free = np.setdiff1d(np.arange(p.ndof), held)
    prob = _StepProblem(p, TimeStep(0.0, 1.0), np.ones(p.ndof), _Free(free, np.zeros(p.ndof), held), False, StepCost())
    lin = prob.linearize(np.zeros(len(free)))
    assert lin.matrix.shape == (p.ne, 24, 24)
    prob.solve(lin, lin.residual)
    assert lin.matrix is None


# ---------------------------------------------------------------------------------------------- second part
def _previous_pattern(rows: np.ndarray, shape: tuple[int, int], cols: np.ndarray, Ke: np.ndarray) -> sp.csr_matrix:
    """The pattern and the assembly as they were before this slice."""
    r = np.repeat(rows, cols.shape[1], axis=1).ravel()
    c = np.tile(cols, (1, rows.shape[1])).ravel()
    key, inv = np.unique(r * shape[1] + c, return_inverse=True)
    A = sp.csr_matrix((np.zeros(len(key)), (key // shape[1], key % shape[1])), shape=shape)
    A.sort_indices()
    A.data = np.bincount(inv.astype(np.int64), weights=Ke.ravel(), minlength=len(key))
    return A


@pytest.mark.parametrize("case", ["H8", "T10", "Q9", "T3", "rectangular", "unused rows"])
def test_mm7_pattern_and_assembly(case: str, monkeypatch: pytest.MonkeyPatch) -> None:
    import toporlogy.fem.mesh.assembly as asm
    rng = np.random.default_rng(4)
    if case in ("H8", "T10"):
        m = box(5, 4, 3, element=case)
    else:
        m = rectangle(9, 7, element=case if case in ("Q9", "T3") else "Q4")
    rows = np.asarray(m.cell_dofs(m.dim), np.int64)
    n = m.dim * m.n_nodes
    cols, shape = rows, (n, n)
    if case == "rectangular":
        cols, shape = np.asarray(m.cell_dofs(1), np.int64), (n, m.n_nodes)
    if case == "unused rows":
        rows, shape = rows + 6, (n + 11, n)
    Ke = rng.normal(size=(len(rows), rows.shape[1], cols.shape[1]))
    want = _previous_pattern(rows, shape, cols, Ke)
    for piece in (asm.PIECE, 1000):                          # in one piece and in many
        monkeypatch.setattr(asm, "PIECE", piece)
        got = Pattern(rows, shape, cols).assemble(Ke)
        assert np.array_equal(got.indptr, want.indptr) and np.array_equal(got.indices, want.indices)
        assert got.indices.dtype == want.indices.dtype and np.array_equal(got.data, want.data)


def test_mm8_released_before_the_factor_is_made(monkeypatch: pytest.MonkeyPatch) -> None:
    import toporlogy.fem.mesh.history as h
    m = box(6, 3, 3, 4.0, 1.0, 1.0)
    p = HistoryProblem(m, PhysicalJ2(K, G, SY, hardening=2e9))
    seen: dict[str, Any] = {}
    evaluate, assemble, real = p._evaluate, p.pattern.assemble, h.Factorization

    def watched_evaluate(*a: Any, **k: Any) -> Any:
        r = evaluate(*a, **k)
        seen["point tangents"] = weakref.ref(r.tangent)
        return r

    def watched_assemble(Ke: np.ndarray) -> Any:
        seen["element matrices"] = weakref.ref(Ke)
        A = assemble(Ke)
        seen["global tangent"] = weakref.ref(A)
        return A
    alive: list[list[str]] = []

    def factorization(*a: Any, **k: Any) -> Any:
        alive.append([name for name, r in seen.items() if r() is not None])
        return real(*a, **k)
    monkeypatch.setattr(p, "_evaluate", watched_evaluate)
    monkeypatch.setattr(p.pattern, "assemble", watched_assemble)
    monkeypatch.setattr(h, "Factorization", factorization)
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 4.0 - 1e-9)
    pd = np.concatenate([m.dofs(a), 3 * b])
    r = p.step(TimeStep(0.0, 1.0), prescribed=(pd, np.concatenate([np.zeros(3 * len(a)), np.full(len(b), 0.02)])))
    print(f"MM8: {len(alive)} factorisations in {r.iterations} iterations; still alive when each was made: {alive}")
    assert len(alive) >= 3 and all(names == [] for names in alive)


# ---------------------------------------------------------------------------------------------- third part
def _odd_order() -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    """A plate cut into 4 x 4 groups of nodes in a random order: blocks whose children are not the last ones made."""
    m = rectangle(19, 19, element="Q4")
    p = ElasticProblem(m, isotropic_stiffness(1.0, 0.3)[np.ix_([0, 1, 5], [0, 1, 5])])
    free = np.setdiff1d(np.arange(p.ndof), m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9)))
    A = p.K[free][:, free].tocsr()
    A.sort_indices()
    X = m.points[free // 2]
    group = np.minimum((4 * X[:, 0]).astype(int), 3) + 4 * np.minimum((4 * X[:, 1]).astype(int), 3)
    parts = [np.flatnonzero(group == g) for g in np.random.default_rng(3).permutation(16)]
    return A, np.concatenate(parts), np.array([len(q) for q in parts])


@pytest.mark.parametrize("case", ["H8", "T10", "odd order"])
def test_mm9_places_of_the_update_matrices(case: str) -> None:
    if case == "odd order":
        A, order, blocks = _odd_order()
        s = SupernodalCholesky(order, blocks)
        s.factor(sp.triu(A, format="csr"))
    else:
        A, p = _system(case)
        s = SupernodalCholesky(p.order, p.blocks)
        s.factor(p.upper_triangle(A.data))
    parent = {c[0]: b for b, blk in enumerate(s._blocks) for c in blk.children}
    held = [(b, parent[b], blk.at, blk.at + len(blk.struct) ** 2) for b, blk in enumerate(s._blocks) if len(blk.struct)]
    assert len(held) >= 3 and max(h[3] for h in held) == s._updates
    for i, (a0, a1, lo, hi) in enumerate(held):
        for b0, b1, lo2, hi2 in held[i + 1:]:
            assert b0 > a1 or b1 < a0 or hi <= lo2 or hi2 <= lo          # not alive together, or apart
    last_first = all(set(c[0] for c in blk.children) <= set(_newest(s, b, len(blk.children)))
                     for b, blk in enumerate(s._blocks))
    print(f"MM9 {case}: {len(held)} update matrices in {s._updates} entries (one after the other: "
          f"{sum(h[3] - h[2] for h in held)}); children always the newest: {last_first}")
    assert last_first == (case != "odd order")


def _newest(s: Any, b: int, k: int) -> list[int]:
    """The k update matrices made last among those alive before block b."""
    used = {c[0] for blk in s._blocks[:b] for c in blk.children}
    return [i for i in range(b - 1, -1, -1) if len(s._blocks[i].struct) and i not in used][:k]


@pytest.mark.parametrize("kind", ["cholesky", "ldl", "lu"])
def test_mm10_order_that_is_not_a_postorder(kind: str) -> None:
    import scipy.sparse.linalg as spla
    A, order, blocks = _odd_order()
    if kind == "ldl":
        A = _shift(A, 0.3)
    if kind == "lu":
        rows = np.repeat(np.arange(A.shape[0]), np.diff(A.indptr))
        A.data = A.data * (1.0 + 0.05 * np.sign(A.indices - rows))
    s: Any = {"cholesky": SupernodalCholesky, "ldl": SupernodalLDL, "lu": SupernodalLU}[kind](order, blocks)
    U = sp.triu(A, format="csr")
    s.factor(U, *((sp.tril(A).T.tocsr().data,) if kind == "lu" else ()))
    b = np.random.default_rng(5).normal(size=A.shape[0])
    x, y = s.solve(b), spla.splu(A.tocsc()).solve(b)
    d = float(np.abs(x - y).max() / np.abs(y).max())
    print(f"MM10 {kind}: {A.shape[0]} unknowns, difference {d:.1e}")
    assert d <= 1e-10
