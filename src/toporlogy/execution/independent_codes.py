"""The same problem in another program (``docs/foundations/prereg/FD_C02_elements.md``).

A comparison with another program tests the numbers of an implementation, not the model: both solve the same equations.
Here a problem is handed over as mesh, material and loads; element matrices, assembly and solution are those of the
other program. When it is not installed, :class:`NotAvailable` says so.
"""
from __future__ import annotations

from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.fem.mesh.mesh import Mesh

__all__ = ["NotAvailable", "scikit_fem_elasticity"]


class NotAvailable(RuntimeError):
    """A program or data that a calculation needs is not there: nothing was calculated, so nothing was verified."""


def _nodes_at(mesh: Mesh, X: np.ndarray) -> np.ndarray:
    far, node = cKDTree(mesh.points).query(X)
    if far.max() > 1e-9 * float(np.ptp(mesh.points, axis=0).max()):
        raise ValueError("the two programs do not have the same nodes: are all sides of the cells straight?")
    return np.asarray(node)


def scikit_fem_elasticity(mesh: Mesh, D: np.ndarray, body: Any, held: Any) -> tuple[np.ndarray, Any, str]:
    """(displacements (nodes, dim), stiffness matrix over the unknowns of ``mesh``, version) from scikit-fem: elasticity
    ``D`` (Voigt), body force ``body`` (dim,), nodes ``held`` in all directions. Cells with straight sides."""
    try:
        import skfem as sk
        from skfem.helpers import sym_grad
    except ImportError as e:
        raise NotAvailable(f"scikit-fem is not installed ({e})") from None
    kinds = {"T3": (sk.MeshTri, sk.ElementTriP1, 2), "T6": (sk.MeshTri, sk.ElementTriP2, 2),
             "T4": (sk.MeshTet, sk.ElementTetP1, 2), "T10": (sk.MeshTet, sk.ElementTetP2, 2),
             "Q4": (sk.MeshQuad, sk.ElementQuad1, 2), "Q9": (sk.MeshQuad, sk.ElementQuad2, 4),
             "H8": (sk.MeshHex, sk.ElementHex1, 2)}
    make, element, order = kinds[mesh.element]
    ref, dim = mesh.ref, mesh.dim
    used, t = np.unique(mesh.cells[:, :ref.n_vertices], return_inverse=True)
    corners = np.asarray(make.elem.refdom.p, float).T                                         # (corners, dim) in [0, 1]
    own = ref.nodes[:ref.n_vertices] if ref.kind == "P" else 0.5 * (ref.nodes[:ref.n_vertices] + 1.0)
    pick = [int(np.argmin(np.linalg.norm(own - c, axis=1))) for c in corners]
    grid = make(mesh.points[used].T, t.reshape(-1, ref.n_vertices)[:, pick].T)
    basis = sk.Basis(grid, sk.ElementVector(element()), intorder=order)
    pairs = [(i, i) for i in range(dim)] + ([(0, 1)] if dim == 2 else [(1, 2), (0, 2), (0, 1)])
    b = np.asarray(body, float)

    def voigt(u: Any) -> list[Any]:
        e = sym_grad(u)
        return [e[i, j] * (1.0 if i == j else 2.0) for i, j in pairs]

    @sk.BilinearForm
    def energy(u: Any, v: Any, w: Any) -> Any:
        a, c = voigt(u), voigt(v)
        return sum(D[i, j] * a[j] * c[i] for i in range(len(D)) for j in range(len(D)))

    @sk.LinearForm
    def work(v: Any, w: Any) -> Any:
        return sum(b[i] * v.value[i] for i in range(dim))
    A, f = sk.asm(energy, basis), sk.asm(work, basis)
    number = np.empty(basis.N, np.int64)                                                      # its unknown → ours
    for c, at in enumerate(basis.split_indices()):
        number[at] = dim * _nodes_at(mesh, basis.doflocs[:, at].T) + c
    fixed = np.flatnonzero(np.isin(number // dim, np.asarray(held)))
    x = sk.solve(*sk.condense(A, f, D=fixed))
    u = np.zeros(mesh.n_nodes * dim)
    u[number] = x
    back = np.argsort(number)
    return u.reshape(-1, dim), A.tocsr()[back][:, back], f"scikit-fem {sk.__version__}"
