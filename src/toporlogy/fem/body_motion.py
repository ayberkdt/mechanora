"""The motion of a body as a whole, taken from its mass matrix M and its nodes X.

**Rigid motions.** The columns of R(x) are the unit translations e_i and the unit rotations e_k × (x − o) about a
point o (:func:`rigid_motions`). Isoparametric elements hold them exactly, so with a consistent mass matrix

    A = RᵀMR = [ m 1   −m r̂ ]
               [ m r̂    J_o ] ,   r = c − o ,

is not an approximation: it is the mass, the centre and the inertia tensor that :mod:`toporlogy.core.mass_properties`
finds without a mass matrix. A lumped matrix keeps m and changes J.

**Momentum.** (P, L_o) = R(x)ᵀ M v, with R at the present positions x = X + u of the nodes; exact for motions of any
size.

**Mean motion.** ξ = A⁻¹RᵀMv is the velocity of the centre and the angular velocity J⁻¹L of the *mean axes* (Tisserand).
The rest w = v − Rξ carries no momentum, the energies add, ½vᵀMv = ½ξᵀAξ + ½wᵀMw, and no other rigid motion leaves less
energy in the rest. The elastic modes of a free body have ξ = 0; Rᵀ Mφ of a mode is its participation in a motion of the
supports.

**Frame.** For large motions the rotation Q that makes ∫ρ |x − c − Q(X − C)|² dV least is the rotation in the polar
decomposition of ∫ρ (x − c)(X − C)ᵀ dV. In this frame ∫ρ Q(X − C) × (x − c) dV = 0, and the displacement
Qᵀ(x − c) − (X − C) is what linear elasticity may be applied to while the strains are small. Q does not follow from
integrating the angular velocity of the mean axes: a body that changes its shape can turn without angular momentum.

**Free body under load.** The rigid acceleration is α = A⁻¹Rᵀf, and f − MRα has no resultant
(:meth:`BodyMotion.balance`, "inertia relief"). It may then be solved on any supports that hold the body without
redundancy (:func:`determinate_supports`); they carry nothing. :mod:`toporlogy.fem.free_body` is that solution for
designs.

Nodes with ``dim`` displacements (solids), or with three displacements and three rotations (shells).
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla

from toporlogy.core.mass_properties import MassDistribution
from toporlogy.references import cite

__all__ = ["BodyFrame", "BodyMotion", "MeanMotion", "determinate_supports", "rigid_motions"]


def rigid_motions(X: Any, about: Any = None, per_node: int | None = None) -> np.ndarray:
    """(nn · per_node, 3 or 6) unit translations and unit rotations about the point ``about`` (default the origin) of
    the nodes ``X`` (nn, dim), numbered node by node. ``per_node`` = 6 in space, 3 in the plane: displacements and
    rotations."""
    X = np.asarray(X, float)
    nn, dim = X.shape
    c = dim if per_node is None else int(per_node)
    if dim not in (2, 3) or c not in ((2, 3) if dim == 2 else (3, 6)):
        raise ValueError(f"nodes in the plane have 2 or 3 degrees of freedom, in space 3 or 6; got dim {dim}, {c}")
    Y = X - (0.0 if about is None else np.asarray(about, float).reshape(-1)[:dim])
    R = np.zeros((nn, c, 3 if dim == 2 else 6))
    R[:, :dim, :dim] = np.eye(dim)
    if dim == 2:
        R[:, 0, 2], R[:, 1, 2] = -Y[:, 1], Y[:, 0]
        if c == 3:
            R[:, 2, 2] = 1.0
    else:
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):                             # e_i × y = y_j e_k − y_k e_j
            R[:, k, 3 + i], R[:, j, 3 + i] = Y[:, j], -Y[:, k]
        if c == 6:
            R[:, 3:, 3:] = np.eye(3)
    return R.reshape(nn * c, -1)


def determinate_supports(R: Any) -> np.ndarray:
    """Rows of the motions ``R`` (n, k), columns of :func:`rigid_motions` or combinations of them, that hold a body
    without redundancy: k degrees of freedom, far apart (QR with column pivoting of Rᵀ)."""
    R = np.asarray(R, float)
    size = np.abs(R).max(axis=0)
    k = R.shape[1]
    if k and R.shape[0] >= k and size.all():
        _, r, p = sla.qr((R / size).T, mode="economic", pivoting=True)
        if abs(r[k - 1, k - 1]) > 1e-9 * abs(r[0, 0]):
            return np.asarray(np.sort(p[:k]))
    raise ValueError("these nodes cannot hold the body: there are too few of them, or they lie on a line")


@dataclass(frozen=True)
class MeanMotion:
    """``velocity`` of the centre and ``spin`` (angular velocity) as vectors in space, the kinetic energies ``rigid``
    and ``elastic``, and the velocity ``rest`` (n,) that carries no momentum."""

    velocity: np.ndarray
    spin: np.ndarray
    rigid: float
    elastic: float
    rest: np.ndarray


@dataclass(frozen=True)
class BodyFrame:
    """``rotation`` Q (dim, dim), ``centre`` c of the mass now, and the displacement ``deformation`` (nn, dim) of the
    nodes in the axes that turn with the body: x = c + Q (X − C + deformation)."""

    rotation: np.ndarray
    centre: np.ndarray
    deformation: np.ndarray


class BodyMotion:
    """The rigid part of the motion of a body with the mass matrix ``M`` (n, n), a matrix or anything that multiplies
    vectors, and the nodes ``X`` (nn, dim); n = nn · ``per_node``. ``motions``: o ↦ (n, 3 or 6) rigid motions about the
    point o, for degrees of freedom that are not ``per_node`` at every node; the mass must be the same in every
    direction then."""

    def __init__(self, M: Any, X: Any, per_node: int | None = None,
                 motions: Callable[[Any], np.ndarray] | None = None) -> None:
        self.M, self.X = M, np.asarray(X, float)
        self.dim = self.X.shape[1]
        self.per_node = self.dim if per_node is None else int(per_node)
        self.own = motions is None
        if motions is None and M.shape != (len(self.X) * self.per_node,) * 2:
            raise ValueError(f"{len(self.X)} nodes with {self.per_node} degrees of freedom need a mass matrix of the "
                             f"order {len(self.X) * self.per_node}, got {M.shape}")
        rigid = motions or (lambda o: rigid_motions(self.X, o, self.per_node))
        o = self.X.mean(axis=0)                                                       # first about a point nearby
        m, r = self._centre(rigid(o))
        if not m > 0.0:
            raise ValueError("a body with a positive mass is required")
        self.centre = o + r
        self.R = rigid(self.centre)
        self.MR = np.column_stack([np.asarray(M @ c).reshape(-1) for c in self.R.T])
        self.A = 0.5 * (self.R.T @ self.MR + self.MR.T @ self.R)

    def _centre(self, R: np.ndarray) -> tuple[float, np.ndarray]:
        """Mass and centre relative to the point of R, from the coupling of translations and rotations."""
        d = self.dim
        MT = np.column_stack([np.asarray(self.M @ R[:, i]).reshape(-1) for i in range(d)])
        T, H = R[:, :d].T @ MT, R[:, d:].T @ MT                                       # m 1 and m r̂
        m = float(np.trace(T)) / d
        if d == 2:
            return m, np.array([H[0, 1], -H[0, 0]]) / max(m, 1e-300)
        return m, 0.5 * np.array([H[2, 1] - H[1, 2], H[0, 2] - H[2, 0], H[1, 0] - H[0, 1]]) / max(m, 1e-300)

    # ------------------------------------------------------------------ mass
    def _second_moments(self, Y: np.ndarray) -> np.ndarray:
        """∫ρ y (X − C)ᵀ dV (dim, dim) for nodal positions ``y``; the mass must be the same in every direction."""
        d, Z = self.dim, self.X - self.centre
        out, first = np.zeros((d, d)), None
        for j in range(d):
            for c in range(d):
                e = np.zeros((len(self.X), d))
                e[:, c] = Z[:, j]
                q = np.asarray(self.M @ e.ravel()).reshape(-1, d)
                if c == 0:
                    first = q[:, 0]
                    out[:, j] = Y.T @ first
                off = np.abs(np.delete(q, c, axis=1)).max(initial=0.0) + np.abs(q[:, c] - first).max()
                if off > 1e-9 * max(float(np.abs(q).max()), 1e-300):
                    raise ValueError("the mass differs between directions: such a body has no mass distribution")
        return out

    @property
    def distribution(self) -> MassDistribution:
        """Mass, centre and inertia of the mass matrix. Plane bodies lie in z = 0 and have no thickness."""
        if self.dim == 2 and (self.per_node == 3 or not self.own):
            raise ValueError("a plane frame has a moment of inertia about z only (A[2, 2]), not those about x and y")
        if self.per_node == 6 or not self.own:
            S = 0.5 * np.trace(self.A[3:, 3:]) * np.eye(3) - self.A[3:, 3:]
        else:
            S = np.zeros((3, 3))
            S[:self.dim, :self.dim] = self._second_moments(self.X - self.centre)
        c = np.zeros(3)
        c[:self.dim] = self.centre
        return MassDistribution(float(np.trace(self.A[:self.dim, :self.dim])) / self.dim, c, 0.5 * (S + S.T))

    # ------------------------------------------------------------------ velocities
    def _present(self, u: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(centre, R, A) at the positions X + u."""
        if u is None:
            return self.centre, self.R, self.A
        if self.per_node != self.dim or not self.own:
            raise ValueError("positions of a shell in a large motion are not available: give no u")
        U = np.asarray(u, float).reshape(self.X.shape)
        c = self.centre + (self.MR[:, :self.dim].T @ U.ravel()) / self.A[0, 0]
        R = rigid_motions(self.X + U, c)
        A = R.T @ np.column_stack([np.asarray(self.M @ q).reshape(-1) for q in R.T])
        return c, R, 0.5 * (A + A.T)

    def _split(self, s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The translational and the rotational part as vectors in space."""
        a, b = np.zeros(3), np.zeros(3)
        a[:self.dim] = s[:self.dim]
        b[-len(s[self.dim:]):] = s[self.dim:]
        return a, b

    def momentum(self, v: Any, u: Any = None, about: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """Linear momentum and angular momentum about the centre of mass, or about the point ``about``, of the velocity
        ``v`` (n,) at the displacement ``u`` (None: small)."""
        c, R, _ = self._present(u)
        P, L = self._split(R.T @ np.asarray(self.M @ np.asarray(v, float).ravel()).reshape(-1))
        if about is None:
            return P, L
        r = np.zeros(3)
        r[:self.dim] = c - np.asarray(about, float).reshape(-1)[:self.dim]
        return P, L + np.cross(r, P)

    def mean(self, v: Any, u: Any = None) -> MeanMotion:
        """Motion of the mean axes at the velocity ``v`` (module notes)."""
        w = np.asarray(v, float).ravel()
        _, R, A = self._present(u)
        s = np.linalg.solve(A, R.T @ np.asarray(self.M @ w).reshape(-1))
        rest = w - R @ s
        a, b = self._split(s)
        return MeanMotion(a, b, 0.5 * float(s @ A @ s), 0.5 * float(rest @ np.asarray(self.M @ rest).reshape(-1)), rest)

    @cite("eckart_1935", note="axes in which the vibrations have no angular momentum to first order; from memory")
    def frame(self, u: Any) -> BodyFrame:
        """Axes that turn with the body displaced by ``u`` (n,), of any size (module notes)."""
        if self.per_node != self.dim or not self.own:
            raise ValueError("a frame needs nodes with displacements alone; the rotations of a shell are not positions")
        U = np.asarray(u, float).reshape(self.X.shape)
        c = self.centre + (self.MR[:, :self.dim].T @ U.ravel()) / self.A[0, 0]
        y = self.X + U - c
        W, s, Vt = np.linalg.svd(self._second_moments(y))
        turn = np.ones(self.dim)
        turn[-1] = np.sign(np.linalg.det(W @ Vt))
        if s[-2] + turn[-1] * s[-1] <= 1e-12 * max(s[0], 1e-300):
            raise ValueError("the rotation of this body is not defined: its mass lies on a line, or it is turned "
                             "inside out")
        Q = (W * turn) @ Vt
        return BodyFrame(Q, c, y @ Q - (self.X - self.centre))

    # ------------------------------------------------------------------ loads
    def balance(self, f: Any) -> tuple[np.ndarray, np.ndarray]:
        """(f − M R α, α): the load (n,) or loads (n, k) of a free body with the inertia forces of its rigid
        acceleration α, the acceleration of the centre and the angular acceleration (3 or 6[, k])."""
        F = np.asarray(f, float)
        a = np.linalg.solve(self.A, self.R.T @ F)
        g = F - self.MR @ a
        return g - self.MR @ np.linalg.solve(self.A, self.R.T @ g), a          # once more: rounding of a large f

    def without_rigid_part(self, u: Any) -> np.ndarray:
        """``u`` (n,) or (n, k) less its rigid part: RᵀMu = 0."""
        U = np.asarray(u, float)
        U = U - self.R @ np.linalg.solve(self.A, self.MR.T @ U)
        return np.asarray(U - self.R @ np.linalg.solve(self.A, self.MR.T @ U))
