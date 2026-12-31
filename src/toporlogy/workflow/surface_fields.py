"""Surfaces that are not as drawn: random deviations with a length and a size on faces of a part
(``docs/foundations/prereg/GP_G12b_surface_fields.md``).

    f = surface_field(pm.mesh, pm.facets("skin"), length=40.0, size=0.2)     # correlated over 40 mm, 0.2 mm rms
    h = f.sample(seed=3)                                                     # heights along the normals at f.nodes
    rough = f.moved(h)                                                       # the mesh with this surface
    bent = f.moved(h, whole=True)                                            # a wall that is not flat: both sides go

The deviation is a Gaussian field with the covariance size² · ρ(d / length) of the distance d in space (the chord, which
gives a covariance on every surface; along a strongly bent face it is shorter than the way on it): ``gauss``
ρ = exp(−(d/l)²), smooth; ``exponential`` ρ = exp(−d/l), rough. It is written with the eigenvectors of the covariance
between the nodes, weighted with their areas (Karhunen and Loève, by Nyström's method), and as many of them as hold
``share`` of the variance. Heights that were measured at some nodes can be ``given``: the field then goes through them
and is random in between.

What the length and the size of the deviations of a real face are has to be measured. A field with invented numbers
says how sensitive a part is, not how it will be.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
import scipy.linalg as sla
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.optimization.shape import motion_field
from toporlogy.references import cite

__all__ = ["KERNELS", "SurfaceField", "surface_field"]

KERNELS = {"gauss": lambda r: np.exp(-r * r), "exponential": lambda r: np.exp(-r)}


@dataclass(frozen=True, eq=False)
class SurfaceField:
    """``nodes`` (m,) with unit ``normals`` (m, 3) and ``area`` (m,); ``mean`` (m,); ``shapes`` (m, k): eigenvectors
    times the roots of their eigenvalues, so that heights are mean + shapes ξ with independent standard normal ξ;
    ``share`` of the variance that they hold."""

    mesh: Mesh
    nodes: np.ndarray
    normals: np.ndarray
    area: np.ndarray
    mean: np.ndarray
    shapes: np.ndarray
    share: float

    def heights(self, xi: np.ndarray) -> np.ndarray:
        """Heights (m,) or (m, n) for numbers (k,) or (k, n)."""
        x = np.asarray(xi, float)
        return np.asarray((self.mean if x.ndim == 1 else self.mean[:, None]) + self.shapes @ x)

    def sample(self, seed: int = 0, n: int | None = None) -> np.ndarray:
        rng = np.random.default_rng(seed)
        return self.heights(rng.normal(size=self.shapes.shape[1] if n is None else (self.shapes.shape[1], n)))

    def covariance(self) -> np.ndarray:
        """(m, m) between the nodes, of the field as it is drawn."""
        return np.asarray(self.shapes @ self.shapes.T)

    def moved(self, heights: np.ndarray, whole: bool = False, still: Sequence[np.ndarray] = ()) -> Mesh:
        """The mesh with the nodes of the faces moved along their normals. The inside follows, and the other faces
        stay; with ``whole`` every node of the mesh goes with the nearest place of the faces, as a wall that is not
        flat. ``still``: nodes that do not move."""
        V = np.asarray(heights, float)[:, None] * self.normals
        if whole:
            d, i = cKDTree(self.mesh.points[self.nodes]).query(self.mesh.points, k=min(3, len(self.nodes)))
            d, i = d.reshape(self.mesh.n_nodes, -1), i.reshape(self.mesh.n_nodes, -1)
            near = d[:, 0]
            w = np.where(d <= near[:, None] * (1 + 1e-9) + 1e-12, 1.0, 0.0)                    # a tie: the mean of both
            ways = np.einsum("nk,nkd->nd", w / w.sum(axis=1, keepdims=True), V[i])
            for s in still:
                ways[np.asarray(s, int)] = 0.0
            return replace(self.mesh, points=self.mesh.points + ways)
        rest = np.setdiff1d(self.mesh.boundary_nodes(), self.nodes)
        ways = motion_field(self.mesh, {"faces": (self.nodes, V)}, [rest, *still])
        return replace(self.mesh, points=self.mesh.points + ways)


def _normals(mesh: Mesh, facets: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    nodes = mesh.facet_nodes(facets)
    nv = 3 if mesh.ref.cell == "tet" else 4
    X = mesh.points[nodes[:, :nv]]
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]) if nv == 3 else np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
    a = 0.5 * np.linalg.norm(n, axis=1)
    out = np.einsum("ij,ij->i", n, X.mean(axis=1) - mesh.cell_centroids()[facets[:, 0]])
    n = n * np.sign(out)[:, None]
    at = np.unique(nodes)
    N, A = np.zeros((mesh.n_nodes, 3)), np.zeros(mesh.n_nodes)
    for k in range(nodes.shape[1]):
        np.add.at(N, nodes[:, k], n)
        np.add.at(A, nodes[:, k], a / nodes.shape[1])
    return at, N[at] / np.linalg.norm(N[at], axis=1, keepdims=True), A[at]


@cite("ghanem_spanos_1991", note="the expansion of a random field; from memory")
def surface_field(mesh: Mesh, facets: np.ndarray, length: float, size: float, kernel: str = "gauss",
                  share: float = 0.999, given: tuple[np.ndarray, np.ndarray] | None = None) -> SurfaceField:
    """The field on ``facets`` (cell, facet). ``size``: its standard deviation; ``given``: nodes and their heights."""
    if kernel not in KERNELS or not (length > 0.0 and size > 0.0 and 0.0 < share <= 1.0):
        raise ValueError(f"length and size > 0, 0 < share <= 1, kernel {' or '.join(KERNELS)}")
    at, N, A = _normals(mesh, np.asarray(facets, np.int64).reshape(-1, 2))
    X = mesh.points[at]
    C = size ** 2 * KERNELS[kernel](cdist(X, X) / length)
    mean, held = np.zeros(len(at)), np.zeros(0, int)
    if given is not None:
        who, h = np.asarray(given[0], int), np.asarray(given[1], float)
        i = np.searchsorted(at, who)
        if (i >= len(at)).any() or (at[np.minimum(i, len(at) - 1)] != who).any():
            raise ValueError("a height is given at a node that is not on the faces")
        B = C[np.ix_(i, i)] + 1e-10 * size ** 2 * np.eye(len(i))
        G = sla.solve(B, C[i], assume_a="pos")
        mean, C, held = G.T @ h, C - C[i].T @ G, i
        mean[held] = h
    r = np.sqrt(A)
    lam, W = sla.eigh(r[:, None] * C * r)
    lam, W = np.maximum(lam[::-1], 0.0), W[:, ::-1]
    k = int(np.searchsorted(np.cumsum(lam), share * lam.sum() * (1 - 1e-12))) + 1
    shapes = W[:, :k] * np.sqrt(lam[:k]) / r[:, None]
    shapes[held] = 0.0                                             # nothing is random where a height was measured
    return SurfaceField(mesh, at, N, A, mean, shapes, float(lam[:k].sum() / lam.sum()))
