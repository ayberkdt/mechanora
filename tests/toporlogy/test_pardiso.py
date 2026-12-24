"""The direct solvers where PARDISO is installed: no search for the library per factorisation, and no matrix that is taken
for symmetric without being so (docs/foundations/prereg/SE9_pardiso.md, PA1-PA4)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import scipy.sparse as sp

from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.mesh import ElasticProblem, box, perturb, rectangle
from toporlogy.fem.mesh.kernels import geometry, mass
from toporlogy.fem.mesh.linear import PROBE_TOL, Factorization, asymmetry_probe
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.solvers import pardiso
from toporlogy.solvers.direct import DirectSolver
from toporlogy.solvers.ordering import MeshOrder

SRC = Path(__file__).resolve().parents[2] / "src"


def solid(n: int, element: str = "H8") -> tuple[sp.csr_matrix, MeshOrder, np.ndarray]:
    """Stiffness of a held bar 2n × n × n with moduli over nine decades, its elimination order and its unknowns."""
    m = perturb(box(2 * n, n, n, 2.0, 1.0, 1.0, element=element), 0.1 / n, seed=1)
    p = ElasticProblem(m, D_iso(0.3))
    held = m.dofs(np.flatnonzero(m.points[:, 0] < 1e-9))
    E = 10.0 ** np.random.default_rng(3).uniform(-9.0, 0.0, m.n_cells)
    free = np.setdiff1d(np.arange(p.ndof), held)
    K = p.pattern.assemble(E[:, None, None] * p.element_stiffness()).tocsr()
    return K[free][:, free].tocsr(), MeshOrder(m.points, 3), free


def spoiled(A: sp.csr_matrix, by: float) -> sp.csr_matrix:
    """One entry off the diagonal changed by ``by`` times the largest one."""
    B = A.copy()
    row = A.shape[0] // 2
    at = next(k for k in range(B.indptr[row], B.indptr[row + 1]) if B.indices[k] != row)
    B.data[at] += by * np.abs(A.data).max()
    return B


# ---------------------------------------------------------------------------------------------- PA1
FAKE = '''
import os
import numpy as np
import scipy.sparse as sp
from types import SimpleNamespace
searches = 0
class pardiso_wrapper:
    class PyPardisoError(Exception):
        pass
class PyPardisoSolver:
    def __init__(self, mtype=11):
        global searches
        path = os.environ.get("PYPARDISO_MKL_RT")
        if path is None:
            searches, path = searches + 1, "/found/after/a/search/libmkl_rt.so"
        self.libmkl = SimpleNamespace(_name=path)
    def factorize(self, A):
        self.A = (A + sp.triu(A, k=1).T).toarray()
    def solve(self, A, B):
        self.factorize(A)
        return np.linalg.solve(self.A, B)
    def free_memory(self, everything=False):
        pass
'''


def test_pa1_one_search_with_a_stand_in(tmp_path: Path) -> None:
    """A package in the place of pypardiso counts its searches, so this runs on every machine."""
    (tmp_path / "pypardiso").mkdir()
    (tmp_path / "pypardiso" / "__init__.py").write_text(FAKE, encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if k not in ("PYPARDISO_MKL_RT", "TOPORLOGY_MKL_BIN", "TOPORLOGY_PYLIB")}
    env["PYTHONPATH"] = os.pathsep.join([str(tmp_path), str(SRC)])
    code = textwrap.dedent('''
        import toporlogy
        import numpy as np, scipy.sparse as sp, pypardiso
        from toporlogy.solvers.direct import DirectSolver
        A = sp.csr_matrix(np.array([[2.0, 0.5], [0.0, 1.0]]))
        s = DirectSolver("pardiso")
        for k in range(3):
            s.factor(A)
            x = s.solve(np.array([2.5, 1.5]))
        print(pypardiso.searches, x.tolist())
    ''')
    out = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    assert out.stdout.split()[0] == "1" and np.allclose(json.loads(out.stdout.split(" ", 1)[1]), [1.0, 1.0], atol=1e-14)


@pytest.mark.pardiso
def test_pa1_no_search_with_mkl(monkeypatch: pytest.MonkeyPatch) -> None:
    pp = pardiso.load()
    if pp is None:
        pytest.skip("PARDISO not loaded: nothing to search for")

    def search(*a: Any, **k: Any) -> Any:
        raise AssertionError("pypardiso searched for the library again")
    monkeypatch.setattr(pp.pardiso_wrapper.glob, "glob", search)
    monkeypatch.setattr(pp.pardiso_wrapper, "find_library", search)
    A, _, _ = solid(3)
    s = DirectSolver("pardiso")
    s.factor(sp.triu(A).tocsr())
    b = np.random.default_rng(4).standard_normal(A.shape[0])
    assert np.abs(A @ s.solve(b) - b).max() <= 1e-10


# ---------------------------------------------------------------------------------------------- PA2, PA3, PA4
@pytest.mark.parametrize("n", [2, 5, 10])
@pytest.mark.parametrize("structure", ["spd", "symmetric_indefinite"])
@pytest.mark.parametrize("ordered", [False, True])
def test_pa2_a_wrong_declaration_is_refused(n: int, structure: str, ordered: bool) -> None:
    A, order, free = solid(n)
    path: dict[str, Any] = {"order": order, "unknowns": free, "min_size": 1} if ordered else {}
    Factorization(A, structure, **path)                                                     # the unspoiled one is accepted
    B = spoiled(A, 1e-5)
    with pytest.raises(ValueError, match=f"declared '{structure}'"):
        Factorization(B, structure, **path)
    b = np.random.default_rng(5).standard_normal(A.shape[0])
    x = Factorization(B, "general", **path).solve(b)
    assert np.abs(B @ x - b).max() <= 1e-10 * (np.abs(B.data).max() * np.abs(x).max() + 1.0)
    print(f"PA2: {A.shape[0]} unknowns, probe {asymmetry_probe(A):.1e} and {asymmetry_probe(B):.1e}")


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_pa3_symmetric_matrices_pass(element: str) -> None:
    plane = element in ("T3", "T6", "Q4", "Q9")
    m = perturb(rectangle(30, 15, 2.0, 1.0, element=element) if plane else box(8, 4, 4, 2.0, 1.0, 1.0, element=element),
                0.01, seed=2)
    p = ElasticProblem(m, D_plane_stress(0.3) if plane else D_iso(0.3))
    E = 10.0 ** np.random.default_rng(6).uniform(-9.0, 0.0, m.n_cells)
    K = p.pattern.assemble(E[:, None, None] * p.element_stiffness()).tocsr()
    M = p.pattern.assemble(mass(geometry(p.ref, m.cell_points(), rule(p.ref.cell, 2 * p.ref.degree)), 1.0, m.dim)).tocsr()
    worst = max(asymmetry_probe(K), asymmetry_probe((K - 0.3 * M).tocsr()))
    print(f"PA3 {element}: {worst:.1e}")
    assert worst <= 1e-15 < PROBE_TOL


def test_pa4_the_probe_costs_little() -> None:
    """Against SuperLU, which has one thread. The share of a PARDISO factorisation grows with the number of its threads
    (1.4 % with one, first run), so it is not a check."""
    A, _, _ = solid(10)
    t0 = time.perf_counter()
    Factorization(A, "spd", solver=DirectSolver("splu"))
    whole = time.perf_counter() - t0
    probe = min(_timed(A) for _ in range(5))
    print(f"PA4: {A.shape[0]} unknowns, probe {1e3 * probe:.2f} ms of {1e3 * whole:.0f} ms ({100 * probe / whole:.2f} %)")
    assert probe <= 0.02 * whole


def _timed(A: sp.csr_matrix) -> float:
    t0 = time.perf_counter()
    asymmetry_probe(A)
    return time.perf_counter() - t0
