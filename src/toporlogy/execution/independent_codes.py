"""The same problem in another program (``docs/foundations/prereg/FD_C02_elements.md``, ``FD_C03_frames.md``,
``FD_C03_revolution.md``).

A comparison with another program tests the numbers of an implementation, not the model: both solve the same equations.
Here a problem is handed over as mesh, material and loads; element matrices, assembly and solution are those of the
other program. When it is not installed, :class:`NotAvailable` says so.
"""
from __future__ import annotations

from importlib.metadata import version
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

from toporlogy.fem.frame import Frame
from toporlogy.fem.mesh.mesh import Mesh

__all__ = ["NotAvailable", "pyfe3d_frame", "scikit_fem_elasticity"]


class NotAvailable(RuntimeError):
    """A program or data that a calculation needs is not there: nothing was calculated, so nothing was verified."""


def _nodes_at(mesh: Mesh, X: np.ndarray) -> np.ndarray:
    far, node = cKDTree(mesh.points).query(X)
    if far.max() > 1e-9 * float(np.ptp(mesh.points, axis=0).max()):
        raise ValueError("the two programs do not have the same nodes: are all sides of the cells straight?")
    return np.asarray(node)


def scikit_fem_elasticity(mesh: Mesh, D: np.ndarray, body: Any, held: Any, around: bool = False
                          ) -> tuple[np.ndarray, Any, str]:
    """(displacements (nodes, dim), stiffness matrix over the unknowns of ``mesh``, version) from scikit-fem: elasticity
    ``D`` (Voigt), body force ``body`` (dim,), nodes ``held`` in all directions. Cells with straight sides.
    ``around``: a body of revolution about x = 0, ``D`` (4, 4) for xx, yy, zz, xy."""
    try:
        import skfem as sk
        from skfem.helpers import dot, sym_grad
    except ImportError as e:
        raise NotAvailable(f"scikit-fem is not installed ({e})") from None
    kinds = {"T3": (sk.MeshTri, sk.ElementTriP1, 2), "T6": (sk.MeshTri, sk.ElementTriP2, 2),
             "T4": (sk.MeshTet, sk.ElementTetP1, 2), "T10": (sk.MeshTet, sk.ElementTetP2, 2),
             "Q4": (sk.MeshQuad, sk.ElementQuad1, 2), "Q9": (sk.MeshQuad, sk.ElementQuad2, 4),
             "H8": (sk.MeshHex, sk.ElementHex1, 2)}
    make, element, order = kinds[mesh.element]
    if around:
        order = {"T3": 2, "T6": 4, "Q4": 3, "Q9": 5}[mesh.element]
    ref, dim = mesh.ref, mesh.dim
    used, t = np.unique(mesh.cells[:, :ref.n_vertices], return_inverse=True)
    corners = np.asarray(make.elem.refdom.p, float).T                                         # (corners, dim) in [0, 1]
    own = ref.nodes[:ref.n_vertices] if ref.kind == "P" else 0.5 * (ref.nodes[:ref.n_vertices] + 1.0)
    pick = [int(np.argmin(np.linalg.norm(own - c, axis=1))) for c in corners]
    grid = make(mesh.points[used].T, t.reshape(-1, ref.n_vertices)[:, pick].T)
    basis = sk.Basis(grid, sk.ElementVector(element()), intorder=order)
    pairs = [(i, i) for i in range(dim)] + ([(0, 1)] if dim == 2 else [(1, 2), (0, 2), (0, 1)])
    b = np.asarray(body, float)

    def voigt(u: Any, w: Any) -> list[Any]:
        e = sym_grad(u)
        out = [e[i, j] * (1.0 if i == j else 2.0) for i, j in pairs]
        return [*out[:2], u[0] / w.x[0], out[2]] if around else out

    @sk.BilinearForm
    def energy(u: Any, v: Any, w: Any) -> Any:
        a, c = voigt(u, w), voigt(v, w)
        return sum(D[i, j] * a[j] * c[i] for i in range(len(D)) for j in range(len(D))) * (
            2.0 * np.pi * w.x[0] if around else 1.0)

    @sk.LinearForm
    def work(v: Any, w: Any) -> Any:
        return dot(v, b.reshape(-1, 1, 1)) * (2.0 * np.pi * w.x[0] if around else 1.0)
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


def pyfe3d_frame(frame: Frame) -> tuple[Any, Any, str]:
    """(stiffness, mass, version) of a frame in space from the beam ``BeamC`` of pyfe3d, over the unknowns of the frame.
    It gets the numbers of the sections and materials and derives its matrices itself. Beams with shear and with the
    shear centre at the centroid; no bars."""
    try:
        import pyfe3d as pf
        from pyfe3d.beamprop import BeamProp
    except ImportError as e:
        raise NotAvailable(f"pyfe3d is not installed ({e})") from None
    if frame.plane or frame.is_bar.any() or not frame.shear.all() or any(
            s.shear_centre not in (None, s.centroid) for s in frame.sections):
        raise ValueError("beams in space with shear, and with the shear centre at the centroid")
    data, probe, m = pf.BeamCData(), pf.BeamCProbe(), len(frame.members)
    size = {"K": data.KC0_SPARSE_SIZE, "M": data.M_SPARSE_SIZE}
    row, col = ({k: np.zeros(m * n, pf.INT) for k, n in size.items()} for _ in range(2))
    value = {k: np.zeros(m * n, pf.DOUBLE) for k, n in size.items()}
    X = frame.X.ravel().copy()
    for i in range(m):
        section, material = frame.sections[frame.section_of[i]], frame.materials[frame.material_of[i]]
        G, A, (yc, zc) = material.E / (2.0 * (1.0 + material.nu)), section.A, section.centroid
        p = BeamProp()
        p.A, p.E, p.G12, p.G13 = A, material.E, section.ky * G, section.kz * G
        p.Ay, p.Az, p.Iyz = A * yc, A * zc, section.Iyz + A * yc * zc
        p.Izz, p.Iyy = section.Iz + A * yc * yc, section.Iy + A * zc * zc
        p.GJ = G * section.J + p.G12 * A * zc * zc + p.G13 * A * yc * yc              # about the reference line
        p.intrho, p.intrhoy, p.intrhoz = material.rho * A, material.rho * p.Ay, material.rho * p.Az
        p.intrhoy2, p.intrhoz2, p.intrhoyz = material.rho * p.Izz, material.rho * p.Iyy, material.rho * p.Iyz
        beam = pf.BeamC(probe)
        beam.c1, beam.c2 = (int(6 * v) for v in frame.members[i])
        beam.init_k_KC0, beam.init_k_M = i * size["K"], i * size["M"]
        beam.update_rotation_matrix(*(float(v) for v in frame.T[i, 1]), X)
        beam.update_probe_xe(X)
        beam.update_KC0(row["K"], col["K"], value["K"], p)
        beam.update_M(row["M"], col["M"], value["M"], p)
    n = frame.X.size * 2
    K, M = (sp.csr_matrix((value[k], (row[k], col[k])), shape=(n, n)) for k in ("K", "M"))
    return K, M, f"pyfe3d {version('pyfe3d')}"
