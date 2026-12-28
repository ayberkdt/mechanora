"""Effective properties of a cell of several materials: stiffness, thermal expansion and conductivity, one contract for
all ways to find them.

A :class:`MaterialCell` has isotropic or anisotropic :class:`CellPhase` s and either a mesh with its lattice vectors or
voxels. :func:`effective` answers for it by finite elements (``way="mesh"``) or, for voxels, by the same elements
without a matrix and with a preconditioner in Fourier space (``way="fft"``), and returns the same :class:`Effective`
with the same checks. The solvers are those of :mod:`toporlogy.fem.mesh.homogenization` and
:mod:`toporlogy.fem.homogenization_fft`.

**From the unit strains to everything.** With u_i the displacements for the mean strain e_i (periodic, or u = ε̄ x on
the boundary) and σ_i = C ε(u_i) ::

    C*_ij = <ε(u_i) : C : ε(u_j)> ,        C* α* = t ,   t_i = <σ_i : α> ,

the second because a change of temperature with a mean strain of zero does the work t_i on the unit field; no other
problem has to be solved. With uniform tractions u_i belongs to a unit mean stress, <ε_i : C : ε_j> is the compliance
and α*_i = <σ_i : α>.

**What is checked** (:class:`Effective`): ``energy``, Hill and Mandel: the mean stress of the unit fields against C*, as
a part of the largest entry; ``symmetry`` of what came out before it was made symmetric; ``ordered``: C* lies between
the means of Reuss and Voigt (all eigenvalues of the differences ≥ 0), which holds for every arrangement. The bounds of
Hashin and Shtrikman (:func:`two_phase_bounds`) hold for two isotropic phases in an *isotropic* arrangement only; they
are returned to compare with, and never used as a check.

**How large must a cell be?** :func:`size_sweep` takes cells of several sizes from a generator and says for each size
the mean, the scatter from cell to cell and its error, with the periodic value between the two kinds of boundary
conditions. A single random cell is one draw; its value says nothing about the scatter.

Strength is not here: the stresses of a cell depend on its corners and its mesh, and an effective stiffness does not
imply an effective strength.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from typing import Any

import numpy as np

from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.homogenization_fft import homogenize_fft
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.homogenization import (
    MESH_BCS,
    homogenize_mesh_conduction,
    homogenize_mesh_elasticity,
)
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.references import cite

__all__ = ["MaterialCell", "Effective", "CellPhase", "effective", "nearest_isotropic", "random_discs", "size_sweep",
           "two_phase_bounds"]

WAYS = ("mesh", "fft")
_BLOCK = 20_000                                                                    # cells whose fields are kept at once


@dataclass(frozen=True)
class CellPhase:
    """One material: ``E`` and ``nu`` or a Voigt matrix ``D`` (k, k; in the plane that of plane stress), thermal
    expansion ``alpha`` (one number or a Voigt vector of free strains), conductivity ``k``."""

    E: float = 1.0
    nu: float = 0.3
    alpha: Any = 0.0
    k: float | None = None
    D: np.ndarray | None = None

    def matrix(self, dim: int) -> np.ndarray:
        if self.D is not None:
            return np.asarray(self.D, float)
        return np.asarray(self.E * (D_iso(self.nu) if dim == 3 else D_plane_stress(self.nu)))

    def expansion(self, dim: int) -> np.ndarray:
        a = np.asarray(self.alpha, float)
        return a if a.ndim else float(a) * np.array([1.0] * dim + [0.0] * (1 if dim == 2 else 3))


@dataclass(frozen=True)
class MaterialCell:
    """A cell of ``phases``: the number ``phase`` (n_cells,) of each cell of a ``mesh`` with ``lattice`` (dim, dim), one
    vector per row; or voxels of size 1, an array ``phase`` of the shape of the grid (:meth:`voxels`)."""

    phases: tuple[CellPhase, ...]
    phase: np.ndarray
    mesh: Mesh
    lattice: np.ndarray
    shape: tuple[int, ...] | None = None

    @classmethod
    def voxels(cls, phase: Any, phases: Sequence[CellPhase]) -> MaterialCell:
        of = np.asarray(phase)
        if of.ndim not in (2, 3) or min(of.shape) < 2:
            raise ValueError("voxels: a grid in the plane or in space, two or more along every axis")
        size = tuple(float(n) for n in of.shape)
        if of.ndim == 2:
            mesh = rectangle(of.shape[0], of.shape[1], size[0], size[1], "Q4")
        else:
            mesh = box(of.shape[0], of.shape[1], of.shape[2], size[0], size[1], size[2], "H8")
        i = np.floor(mesh.cell_centroids()).astype(int)                      # the mesh numbers its cells in its own way
        return cls(tuple(phases), of[tuple(i.T)], mesh, np.diag(size), of.shape)

    def __post_init__(self) -> None:
        of = np.asarray(self.phase)
        if of.shape != (self.mesh.n_cells,) or of.dtype.kind not in "iu" or of.min() < 0 or of.max() >= len(
                self.phases):
            raise ValueError(f"phase: for each of the {self.mesh.n_cells} cells the number of one of the "
                             f"{len(self.phases)} phases")
        k = 3 if self.mesh.dim == 2 else 6
        for i, p in enumerate(self.phases):
            D = p.matrix(self.mesh.dim)
            if D.shape != (k, k) or p.expansion(self.mesh.dim).shape != (k,):
                raise ValueError(f"phase {i}: a stiffness ({k}, {k}) and an expansion of one number or ({k},)")
            if not np.allclose(D, D.T) or np.linalg.eigvalsh(D)[0] <= 0.0:
                raise ValueError(f"phase {i}: the stiffness is symmetric and positive definite")

    @property
    def dim(self) -> int:
        return self.mesh.dim

    @cached_property
    def volumes(self) -> np.ndarray:
        """(n_cells,)"""
        return np.asarray(ElasticProblem(self.mesh, np.eye(3 if self.dim == 2 else 6)).geom.dV.sum(axis=1))

    @cached_property
    def fractions(self) -> np.ndarray:
        """(phases,) shares of the volume."""
        return np.bincount(self.phase, weights=self.volumes, minlength=len(self.phases)) / self.volumes.sum()


@dataclass(frozen=True)
class Effective:
    """``C`` (Voigt), ``alpha`` (free strains, Voigt), conductivity ``k`` (None: a phase has none), the ``fractions``,
    how it was found (``way``, ``bc``), and the checks of the module notes."""

    C: np.ndarray
    alpha: np.ndarray
    k: np.ndarray | None
    fractions: np.ndarray
    way: str
    bc: str
    energy: float
    symmetry: float
    ordered: bool
    info: dict[str, Any] = field(default_factory=dict)


def _means(cell: MaterialCell) -> tuple[np.ndarray, np.ndarray]:
    """The stiffness for a uniform strain (Voigt) and for a uniform stress (Reuss)."""
    D = np.array([p.matrix(cell.dim) for p in cell.phases])
    return np.einsum("p,pij->ij", cell.fractions, D), np.linalg.inv(np.einsum("p,pij->ij", cell.fractions,
                                                                              np.linalg.inv(D)))


def effective(cell: MaterialCell, way: str = "mesh", bc: str = "periodic", rtol: float = 1e-10) -> Effective:
    """The effective properties of a cell (module notes). ``bc``: periodic, kubc (u = ε̄ x on the boundary) or subc
    (uniform tractions); ``rtol``: residual of the iteration in Fourier space."""
    if way not in WAYS or bc not in MESH_BCS:
        raise ValueError(f"way: {' | '.join(WAYS)}; bc: {' | '.join(MESH_BCS)}; got {way!r}, {bc!r}")
    if way == "fft" and (cell.shape is None or bc != "periodic"):
        raise ValueError("fft needs voxels and is periodic")
    dim, mesh = cell.dim, cell.mesh
    D = np.array([p.matrix(dim) for p in cell.phases])
    a = np.array([p.expansion(dim) for p in cell.phases])
    info: dict[str, Any] = {}
    if way == "fft":
        assert cell.shape is not None
        i = np.floor(mesh.cell_centroids()).astype(int)
        of = np.empty(cell.shape, np.int64)
        of[tuple(i.T)] = cell.phase
        r = homogenize_fft(np.ones(cell.shape), D=D, phase=of, rtol=rtol, keep=True)
        assert r.fields is not None
        found, info["iterations"] = r.C, max(r.iterations)
        g = ElasticProblem(rectangle(1, 1, 1.0, 1.0, "Q4") if dim == 2 else box(1, 1, 1, 1.0, 1.0, 1.0, "H8"),
                           D[0]).geom
        B, w = kn.strain_matrix(g.dNdx), g.dV
        # the corners of a voxel here come in another order than in the solver in Fourier space
        from toporlogy.core.domain import Domain
        X, Y = mesh.points[mesh.cells[0]] - mesh.points[mesh.cells[0]].min(axis=0), np.asarray(
            Domain((1,) * dim).corners, float)
        at = [int(np.argmin(np.abs(Y - x).sum(axis=1))) for x in X]
        U = r.fields.reshape(len(r.fields), -1, dim, r.fields.shape[2])[:, at].reshape(r.fields.shape)
        phase = of.ravel()
    else:
        h = homogenize_mesh_elasticity(mesh, D[cell.phase], cell.lattice, bc=bc)
        found, P = h.C, ElasticProblem(mesh, D[cell.phase])
        B, w = kn.strain_matrix(P.geom.dNdx), P.geom.dV
        U, phase = h.u[P.cell_dofs], cell.phase
        info["unknowns"] = P.ndof
    nv = len(found)
    one, mean, t, V = np.zeros((nv, nv)), np.zeros((nv, nv)), np.zeros(nv), 0.0
    for s in (slice(i, i + _BLOCK) for i in range(0, len(U), _BLOCK)):
        b, dv = (B[s], w[s]) if len(B) > 1 or len(U) == 1 else (B, np.broadcast_to(w, (len(U[s]), w.shape[1])))
        eps = np.einsum("eqkj,ejl->eqkl", np.broadcast_to(b, (len(U[s]), *B.shape[1:])), U[s])
        sig = np.einsum("ekm,eqml->eqkl", D[phase[s]], eps)
        one += np.einsum("eqki,eqkj,eq->ij", eps, sig, dv)
        mean += np.einsum("eqki,eq->ki", sig, dv)
        t += np.einsum("eqki,ek,eq->i", sig, a[phase[s]], dv)
        V += float(dv.sum())
    one, mean, t = one / V, mean / V, t / V
    size = np.abs(found).max()
    symmetry = float(np.abs(one - one.T).max() / np.abs(one).max())
    if bc == "subc":                                                                  # unit stresses: the mean is them
        energy, alpha = float(np.abs(mean - np.eye(nv)).max()), t
    else:
        energy, alpha = float(np.abs(mean - found).max() / size), np.linalg.solve(found, t)
    high, low = _means(cell)
    scale = np.linalg.norm(high)
    ordered = min(np.linalg.eigvalsh(0.5 * (d + d.T))[0] for d in (high - found, found - low)) >= -1e-9 * scale
    k = None
    if all(p.k is not None for p in cell.phases) and bc == "periodic":
        k = homogenize_mesh_conduction(mesh, 1.0, cell.lattice, np.array([p.k for p in cell.phases])[cell.phase]).C
    return Effective(found, alpha, k, cell.fractions, way, bc, energy, symmetry, bool(ordered), info)


def nearest_isotropic(C: np.ndarray) -> tuple[float, float]:
    """Bulk and shear modulus of the isotropic stiffness nearest to ``C`` (in the plane: of area and shear)."""
    d = 2 if len(C) == 3 else 3
    n = np.array([1.0] * d + [0.0] * (len(C) - d))
    K = float(n @ C @ n) / d ** 2
    G = (float(np.trace(C[:d, :d])) - d * K + 2.0 * float(np.trace(C[d:, d:]))) / (d * (d + 1) - 2)
    return K, G


@cite("hashin_shtrikman_1963", note="two isotropic phases in space, and the same argument in the plane; written from "
                                    "memory and checked at the ends and against the coated-sphere value")
def two_phase_bounds(a: CellPhase, b: CellPhase, share: float, dim: int = 3
                     ) -> tuple[tuple[float, float], tuple[float, float]]:
    """((K low, K high), (G low, G high)) of an isotropic arrangement of two isotropic phases, ``share`` of ``b``. The
    phases have to be ordered: one is stiffer in both moduli."""
    if a.D is not None or b.D is not None or not 0.0 <= share <= 1.0:
        raise ValueError("two isotropic phases and a share from 0 to 1")

    def moduli(p: CellPhase) -> tuple[float, float]:
        K = p.E / (3.0 * (1.0 - 2.0 * p.nu)) if dim == 3 else p.E / (2.0 * (1.0 - p.nu))
        return K, p.E / (2.0 * (1.0 + p.nu))
    (Ka, Ga), (Kb, Gb) = moduli(a), moduli(b)
    if (Ka - Kb) * (Ga - Gb) < 0.0:
        raise ValueError("one phase has to be stiffer in bulk and in shear")

    def one(K1: float, G1: float, K2: float, G2: float, f2: float) -> tuple[float, float]:
        f1 = 1.0 - f2
        if dim == 3:
            x, y = 3.0 / (3.0 * K1 + 4.0 * G1), 6.0 * (K1 + 2.0 * G1) / (5.0 * G1 * (3.0 * K1 + 4.0 * G1))
        else:
            x, y = 1.0 / (K1 + G1), (K1 + 2.0 * G1) / (2.0 * G1 * (K1 + G1))
        K = K1 if K1 == K2 or f2 == 0.0 else K1 + f2 / (1.0 / (K2 - K1) + f1 * x)
        G = G1 if G1 == G2 or f2 == 0.0 else G1 + f2 / (1.0 / (G2 - G1) + f1 * y)
        return K, G
    p, q = one(Ka, Ga, Kb, Gb, share), one(Kb, Gb, Ka, Ga, 1.0 - share)
    return (min(p[0], q[0]), max(p[0], q[0])), (min(p[1], q[1]), max(p[1], q[1]))


def random_discs(n: int, fraction: float, radius: float, seed: int, dim: int = 2, tries: int = 200_000) -> np.ndarray:
    """An array of n^dim voxels with discs or balls of ``radius`` voxels (1) that do not overlap in the rest (0), at
    random places, periodic, up to about ``fraction`` of the volume."""
    rng = np.random.default_rng([seed, n, dim])
    one = math.pi * radius ** 2 if dim == 2 else 4.0 / 3.0 * math.pi * radius ** 3
    wanted, X = max(1, round(fraction * n ** dim / one)), np.zeros((0, dim))
    for _ in range(tries):
        if len(X) == wanted:
            break
        x = rng.uniform(0.0, n, dim)
        d = np.abs(X - x)
        if not len(X) or np.linalg.norm(np.minimum(d, n - d), axis=1).min() >= 2.0 * radius + 1.0:
            X = np.vstack([X, x])
    else:
        raise ValueError(f"no room for {wanted} discs of radius {radius:g} in {n} voxels: only {len(X)} fit")
    P = np.stack(np.meshgrid(*[np.arange(n) + 0.5] * dim, indexing="ij"), axis=-1)
    out = np.zeros((n,) * dim, np.int64)
    for x in X:
        d = np.abs(P - x)
        out[(np.minimum(d, n - d) ** 2).sum(axis=-1) < radius ** 2] = 1
    return out


def size_sweep(make: Callable[[int, int], MaterialCell], sizes: Sequence[int], draws: int,
               take: Callable[[Effective], float],
               way: str = "mesh", bounds: bool = True) -> list[dict[str, Any]]:
    """Cells ``make(size, seed)`` of every size, ``draws`` of each: mean of the number ``take`` finds in the periodic
    answer, its scatter from cell to cell, the standard error of the mean, the smallest and largest share of the last
    phase, and with ``bounds`` the means for uniform tractions and for u = ε̄ x on the boundary."""
    if draws < 3 or len(sizes) < 1:
        raise ValueError("one size or more, and three draws or more of each: a scatter needs them")
    out = []
    for n in sizes:
        cells = [make(int(n), s) for s in range(draws)]
        v = np.array([take(effective(c, way)) for c in cells])
        f = [float(c.fractions[-1]) for c in cells]
        row = {"size": int(n), "draws": draws, "mean": float(v.mean()), "scatter": float(v.std(ddof=1)),
               "error": float(v.std(ddof=1) / math.sqrt(draws)), "share": (min(f), max(f)), "values": v.tolist()}
        if bounds:
            for bc in ("subc", "kubc"):
                row[bc] = float(np.mean([take(effective(c, "mesh", bc)) for c in cells]))
        out.append(row)
    return out
