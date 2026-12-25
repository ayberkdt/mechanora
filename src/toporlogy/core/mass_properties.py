"""Mass, centre of mass, inertia and principal axes: of point masses, closed surfaces, sums of bodies and designs.

**What is stored.** A body is its mass m, its centre c and its central second moment Σ = ∫ρ (x − c)(x − c)ᵀ dV
(:class:`MassDistribution`). The inertia tensor is linear in it, J = tr(Σ) 1 − Σ and Σ = ½ tr(J) 1 − J. Products of
inertia carry the minus sign, J_xy = −∫ρ x y dV; some programs print them without it. Two bodies add without
cancellation,

    m = m₁ + m₂,   c = c₁ + (m₂/m) d,   Σ = Σ₁ + Σ₂ + (m₁m₂/m) d dᵀ,   d = c₂ − c₁ ,

while J_o − m(|c|² 1 − c cᵀ) loses as many digits as the body is small against its distance from the origin. A cavity is
a body of negative mass. A density ρ ≥ 0 with these moments exists exactly when Σ is positive semidefinite, which is the
same as the three triangle inequalities of the principal moments (Wensing, Kim & Slotine 2018).

**Principal axes** (:class:`PrincipalAxes`). An axis is known only as well as its moment is separated from the others:
an uncertainty δJ turns axis i by an angle with sin ≤ 2 ‖δJ‖₂ / min_j |J_i − J_j| (Davis & Kahan, in the form that needs
the gap of J alone). Equal moments have no axes but a plane, or every direction; they are reported as one group and
never as two arbitrary vectors that look meaningful.

**Rotation about an axis** (:class:`Unbalance`). With x_⊥ the part of x across the axis and z along it, the static
unbalance U = ∫ρ x_⊥ dV and the couple unbalance W = ∫ρ z x_⊥ dV load the bearings with Ω²U and Ω² a × W. Both vanish
exactly for a central principal axis, which correction masses in two planes always reach.

**Designs** (05 §3). Element e of the regular grid has mass m_e = ρ0 · ρ(x̄_e) · frac_e · V_e with V_e = h^dim (2-D: ×
thickness), uniform inside the element (a partial voxel is a full voxel of reduced density). Its own inertia about its
centre is that of a box with sides (h, h, h) in 3-D or (h, h, thickness) in 2-D; the tensor about a point o adds the
parallel-axis term:

    I_o = Σ_e [ I_e^c + m_e (|r_e|² 1 − r_e r_eᵀ) ],   r_e = c_e − o.

2-D parts lie in the plane z = 0, symmetric through the thickness, so the 3 × 3 tensor has I_xz = I_yz = 0. Void
elements contribute nothing. NumPy or Torch in, the same out: with Torch every quantity differentiates in x̄. The
cells of a general mesh enter through their own moments (:class:`ElementMoments`).

Pre-registered checks: ``docs/olcumler/kutle_ozellikleri_onkayit.md`` (MP1-MP9),
``docs/foundations/prereg/DY1_mass_distribution.md``.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.domain import require_grid
from toporlogy.core.tensor import check_rotation
from toporlogy.references import cite

__all__ = ["MassDistribution", "PrincipalAxes", "Unbalance", "ElementMoments", "MassProperties", "point_masses",
           "polyhedron_mass", "principal_axes", "principal_rates", "grid_moments", "mass_properties"]

EQUAL = 1e-9             #: principal moments closer than this share of the largest one count as equal


def _vector(v: Any, name: str, unit: bool = False) -> np.ndarray:
    a = np.asarray(v, float).reshape(-1)
    if a.size == 2 and not unit:
        a = np.append(a, 0.0)
    if a.shape != (3,) or not np.isfinite(a).all():
        raise ValueError(f"{name}: three finite numbers, got {v!r}")
    if unit:
        n = float(np.linalg.norm(a))
        if not n > 0.0:
            raise ValueError(f"{name}: a direction must not be zero")
        a = a / n
    return a


def _tensor(J: Any, name: str = "the inertia tensor") -> np.ndarray:
    A = np.asarray(J, float)
    if A.shape != (3, 3) or not np.isfinite(A).all():
        raise ValueError(f"{name} must be 3 x 3 and finite")
    if float(np.abs(A - A.T).max()) > 1e-10 * max(float(np.abs(A).max()), 1e-300):
        raise ValueError(f"{name} must be symmetric")
    return 0.5 * (A + A.T)


# ------------------------------------------------------------------------------------------------ principal axes
@dataclass(frozen=True)
class PrincipalAxes:
    """``moments`` (3,) ascending, ``axes`` (3, 3) with the axes as columns, right-handed; ``groups``: the positions of
    equal moments together. An axis is a direction only when its group has one member."""

    moments: np.ndarray
    axes: np.ndarray
    groups: tuple[tuple[int, ...], ...]

    @property
    def kind(self) -> str:
        """``"asymmetric"`` (three axes), ``"axisymmetric"`` (one axis and a plane) or ``"spherical"`` (no axis)."""
        return {3: "asymmetric", 2: "axisymmetric", 1: "spherical"}[len(self.groups)]

    @property
    def gap(self) -> np.ndarray:
        """(3,) distance of every moment from the nearest other one; 0 within a group."""
        d = np.abs(self.moments[:, None] - self.moments[None, :]) + np.diag([np.inf] * 3)
        for g in self.groups:
            d[np.ix_(g, g)] = np.where(np.eye(len(g), dtype=bool), np.inf, 0.0)
        return np.asarray(d.min(axis=1))

    def direction(self, i: int) -> np.ndarray:
        """Axis ``i`` (0 = smallest moment); ValueError when its moment is not the only one of its size."""
        if not any(g == (i,) for g in self.groups):
            raise ValueError(f"moment {i} of {self.moments} is repeated ({self.kind}): it has no axis of its own")
        return np.asarray(self.axes[:, i])

    def uncertainty(self, dJ: float) -> np.ndarray:
        """(3,) largest angle (rad) by which an error of the inertia tensor of size ``dJ`` (2-norm) can turn each axis:
        arcsin min(1, 2 dJ/gap)."""
        if not dJ >= 0.0:
            raise ValueError("dJ >= 0 is required")
        with np.errstate(divide="ignore", invalid="ignore"):
            s = np.where(self.gap > 0.0, 2.0 * dJ / self.gap, np.inf)
        return np.asarray(np.arcsin(np.minimum(s, 1.0)))

    def tilt(self, direction: Any) -> float:
        """Angle (rad) between ``direction`` and the nearest principal direction, 0 inside the plane of an axisymmetric
        body and for every direction of a spherical one."""
        a = _vector(direction, "direction", unit=True)
        best = max(float(np.linalg.norm(self.axes[:, g].T @ a)) for g in self.groups)
        rest = min(float(np.linalg.norm(a - self.axes[:, g] @ (self.axes[:, g].T @ a))) for g in self.groups)
        return float(np.arctan2(rest, best))


def principal_axes(J: Any, rtol: float = EQUAL) -> PrincipalAxes:
    """Principal moments and axes of a symmetric 3 x 3 tensor. The largest component of the first two axes is positive;
    the third completes a right-handed triad."""
    w, A = np.linalg.eigh(_tensor(J))
    tol = rtol * max(float(np.abs(w).max()), 1e-300)
    groups: list[tuple[int, ...]] = [(0,)]
    for i in (1, 2):
        if w[i] - w[i - 1] <= tol:
            groups[-1] += (i,)
        else:
            groups.append((i,))
    for i in (0, 1):
        A[:, i] *= np.sign(A[np.argmax(np.abs(A[:, i])), i])
    A[:, 2] = np.cross(A[:, 0], A[:, 1])
    return PrincipalAxes(w, A, tuple(groups))


def principal_rates(J: Any, dJ: Any, rtol: float = EQUAL) -> tuple[np.ndarray, np.ndarray]:
    """Derivative along ``dJ``: rates (3,) of the ascending moments, and the angular velocity (3,) of the triad of
    axes in its own components, dA = A ω̂. The moments of a group have one-sided rates, the eigenvalues of A_gᵀ dJ
    A_g; their axes have none, so a group that ``dJ`` splits raises."""
    p, D = principal_axes(J, rtol), _tensor(dJ, "dJ")
    H, rates = p.axes.T @ D @ p.axes, np.zeros(3)
    for g in p.groups:
        rates[list(g)] = np.linalg.eigvalsh(H[np.ix_(g, g)])
        if len(g) > 1 and np.abs(H[np.ix_(g, g)] - np.trace(H[np.ix_(g, g)]) / len(g) * np.eye(len(g))).max() \
                > 1e-12 * max(float(np.abs(H).max()), 1e-300):
            raise ValueError(f"the axes of the equal moments {g} have no derivative: dJ separates them")
    W = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            if not any(i in g and j in g for g in p.groups):
                W[i, j] = H[i, j] / (p.moments[j] - p.moments[i])
    return rates, np.array([W[2, 1], W[0, 2], W[1, 0]])


# ------------------------------------------------------------------------------------------------ one body
@dataclass(frozen=True)
class Unbalance:
    """A body that turns about the axis through ``point`` along ``axis``: ``static`` U = ∫ρ x_⊥ dV and ``couple``
    W = ∫ρ z x_⊥ dV (3,), both across the axis, z from ``point``."""

    static: np.ndarray
    couple: np.ndarray
    point: np.ndarray
    axis: np.ndarray

    def bearing_forces(self, speed: float, z1: float, z2: float) -> tuple[np.ndarray, np.ndarray]:
        """Forces (3,) of the bearings at ``z1`` and ``z2`` along the axis on the body, at the angular ``speed`` (rad/s)
        and in axes that turn with it."""
        c1, c2 = self.corrections(z1, z2)
        return speed ** 2 * c1, speed ** 2 * c2

    def corrections(self, z1: float, z2: float) -> tuple[np.ndarray, np.ndarray]:
        """Mass times radius (3,) to add in the planes ``z1`` and ``z2`` so that U = W = 0."""
        if z1 == z2:
            raise ValueError("two different planes are required")
        U, W, d = self.static, self.couple, z2 - z1
        return (W - z2 * U) / d, (z1 * U - W) / d


@dataclass(frozen=True)
class MassDistribution:
    """``mass``, ``centre`` (3,) and central second moment ``second`` (3, 3) (module notes)."""

    mass: float
    centre: np.ndarray
    second: np.ndarray

    def __post_init__(self) -> None:
        m = float(self.mass)
        if not np.isfinite(m) or m == 0.0:
            raise ValueError(f"mass must be finite and not zero, got {self.mass!r}")
        object.__setattr__(self, "mass", m)
        object.__setattr__(self, "centre", _vector(self.centre, "centre"))
        object.__setattr__(self, "second", _tensor(self.second, "the second moment"))

    @classmethod
    def from_inertia(cls, mass: float, centre: Any, inertia: Any) -> MassDistribution:
        """From the inertia tensor about the centre of mass."""
        J = _tensor(inertia)
        return cls(mass, centre, 0.5 * np.trace(J) * np.eye(3) - J)

    # -------------------------------------------------------------- tensors
    @property
    def inertia(self) -> np.ndarray:
        """Inertia tensor about the centre of mass."""
        return np.asarray(np.trace(self.second) * np.eye(3) - self.second)

    def inertia_about(self, point: Any) -> np.ndarray:
        r = self.centre - _vector(point, "point")
        return np.asarray(self.inertia + self.mass * (r @ r * np.eye(3) - np.outer(r, r)))

    def moment(self, axis: Any, point: Any = None) -> float:
        """Moment of inertia about the line through ``point`` (default: the centre) along ``axis``."""
        a = _vector(axis, "axis", unit=True)
        return float(a @ (self.inertia if point is None else self.inertia_about(point)) @ a)

    @property
    def radii(self) -> np.ndarray:
        """Radii of gyration (3,) of the principal moments, ascending."""
        return np.asarray(np.sqrt(np.maximum(self.principal.moments / self.mass, 0.0)))

    @property
    def principal(self) -> PrincipalAxes:
        return principal_axes(self.inertia)

    @cite("wensing_2018", note="Definition 7; the matrix is positive semidefinite exactly for a density >= 0")
    def pseudo_inertia(self, origin: Any = (0.0, 0.0, 0.0)) -> np.ndarray:
        """(4, 4) [[∫ρ x xᵀ, ∫ρ x], [∫ρ xᵀ, m]] with x from ``origin``."""
        r = self.centre - _vector(origin, "origin")
        return np.block([[self.second + self.mass * np.outer(r, r), self.mass * r[:, None]],
                         [self.mass * r[None, :], np.array([[self.mass]])]])

    def spatial(self, about: Any = (0.0, 0.0, 0.0)) -> np.ndarray:
        """(6, 6) matrix that gives momentum and angular momentum about the point ``about`` from its velocity and the
        angular velocity, [P, L] = S [v, ω]."""
        r = self.centre - _vector(about, "about")
        X = np.array([[0.0, -r[2], r[1]], [r[2], 0.0, -r[0]], [-r[1], r[0], 0.0]])
        return np.block([[self.mass * np.eye(3), -self.mass * X], [self.mass * X, self.inertia_about(about)]])

    # -------------------------------------------------------------- can it exist?
    def realizable(self, rtol: float = 1e-12) -> bool:
        """True when a density >= 0 with these moments exists: m > 0 and Σ positive semidefinite to ``rtol``."""
        w = np.linalg.eigvalsh(self.second)
        return bool(self.mass > 0.0 and w[0] >= -rtol * max(float(np.abs(w).max()), 1e-300))

    # -------------------------------------------------------------- sums and motions
    def __add__(self, other: MassDistribution) -> MassDistribution:
        m = self.mass + other.mass
        if m == 0.0:
            raise ValueError("the masses cancel: the sum has no centre")
        d = other.centre - self.centre
        return MassDistribution(m, self.centre + other.mass / m * d,
                                self.second + other.second + self.mass * other.mass / m * np.outer(d, d))

    def without(self, part: MassDistribution) -> MassDistribution:
        """This body without ``part`` of it (a cavity, a component that was removed)."""
        return self + MassDistribution(-part.mass, part.centre, -part.second)

    def moved(self, rotation: Any = None, shift: Any = (0.0, 0.0, 0.0)) -> MassDistribution:
        """The body after x → R x + t."""
        R = np.eye(3) if rotation is None else check_rotation(rotation)
        return MassDistribution(self.mass, R @ self.centre + _vector(shift, "shift"), R @ self.second @ R.T)

    def unbalance(self, point: Any, axis: Any) -> Unbalance:
        """Static and couple unbalance about the axis through ``point`` along ``axis`` (module notes)."""
        p, a = _vector(point, "point"), _vector(axis, "axis", unit=True)
        r = self.centre - p
        across = lambda v: v - (v @ a) * a                                                            # noqa: E731
        return Unbalance(self.mass * across(r), across(self.second @ a) + self.mass * (r @ a) * across(r), p, a)


def point_masses(masses: Any, points: Any, inertias: Any = None) -> MassDistribution:
    """Masses (n,) at ``points`` (n, 3) or (n, 2), each with its own inertia tensor (n, 3, 3) when given. The points and
    weights ρ dV of a quadrature rule are such a set."""
    m, x = np.atleast_1d(np.asarray(masses, float)), np.atleast_2d(np.asarray(points, float))
    if x.shape[1] == 2:
        x = np.column_stack([x, np.zeros(len(x))])
    if m.ndim != 1 or x.shape != (m.size, 3) or not (np.isfinite(m).all() and np.isfinite(x).all()):
        raise ValueError(f"masses (n,) and points (n, 3) are required, got {m.shape} and {x.shape}")
    M = float(m.sum())
    if M == 0.0:
        raise ValueError("the masses add up to zero")
    near = x[int(np.argmax(np.abs(m)))]                                     # a point of the body: no cancellation below
    first = near + m @ (x - near) / M
    d = x - first
    rest = m @ d / M
    S = (m[:, None] * d).T @ d - M * np.outer(rest, rest)
    if inertias is not None:
        J = np.asarray(inertias, float)
        if J.shape != (m.size, 3, 3):
            raise ValueError(f"inertias must be ({m.size}, 3, 3), got {J.shape}")
        S = S + 0.5 * np.einsum("nii->", J) * np.eye(3) - J.sum(axis=0)
    return MassDistribution(M, first + rest, 0.5 * (S + S.T))


def polyhedron_mass(vertices: Any, faces: Any, density: float = 1.0) -> MassDistribution:
    """Solid of uniform ``density`` inside a closed surface of triangles, exact for the polyhedron: every face makes a
    signed tetrahedron with one common point. ``faces`` (nf, 3) counter-clockwise seen from outside. A surface that is
    open, or whose neighbouring faces disagree about the outside, is refused."""
    V, F = np.asarray(vertices, float), np.asarray(faces, np.int64)
    if V.ndim != 2 or V.shape[1] != 3 or F.ndim != 2 or F.shape[1] != 3 or not len(F):
        raise ValueError("vertices (nv, 3) and triangles (nf, 3) are required")
    if not density > 0.0:
        raise ValueError("density > 0 is required")
    a, b = F.reshape(-1), F[:, [1, 2, 0]].reshape(-1)                      # every edge once in each direction
    _, edge = np.unique(np.minimum(a, b) * len(V) + np.maximum(a, b), return_inverse=True)
    open_edges = int(np.count_nonzero(np.bincount(edge, weights=np.where(a < b, 1.0, -1.0))))
    if open_edges:
        raise ValueError(f"the surface is not closed or not consistently oriented ({open_edges} edges)")
    near = V[np.unique(F)].mean(axis=0)
    p, q, r = (V[F[:, k]] - near for k in range(3))
    vol = np.einsum("ni,ni->n", p, np.cross(q, r)) / 6.0
    total = float(vol.sum())
    if not total > 0.0:
        raise ValueError(f"the surface encloses the volume {total:.3g}: the faces point inwards")
    s = p + q + r
    first = vol @ s / (4.0 * total)
    S = sum((vol[:, None] * t).T @ t for t in (p, q, r, s)) / 20.0 - total * np.outer(first, first)
    return MassDistribution(density * total, near + first, density * 0.5 * (S + S.T))


# ------------------------------------------------------------------------------------------------ designs


@dataclass
class MassProperties:
    mass: Any                       # scalar
    centre: Any                     # (3,)
    inertia: Any                    # (3, 3) about ``about``
    about: np.ndarray               # (3,) the reference point


def _backend(x: Any) -> Any:
    if type(x).__module__.startswith("torch"):
        import torch
        return torch
    return np


@dataclass(frozen=True)
class ElementMoments:
    """Volume (ne,), centre (ne, 3) and central second moment (ne, 3, 3) of every cell for unit density; (1, 3, 3) when
    all cells have the same one per volume."""

    volume: np.ndarray
    centre: np.ndarray
    second: np.ndarray

    def properties(self, density: Any, about: Any = "centre", fixed: MassDistribution | None = None) -> MassProperties:
        """Mass properties for the ``density`` (ne,) of the cells, NumPy or Torch, together with ``fixed`` masses that
        are not part of the design."""
        xp = _backend(density)

        def constant(a: Any) -> Any:
            return np.asarray(a, float) if xp is np else xp.as_tensor(np.array(a, float), dtype=density.dtype)
        w = density * constant(self.volume)
        near = self.volume @ self.centre / self.volume.sum()                # fixed point of the body: no cancellation
        X, M = constant(self.centre - near), w.sum()
        first = w @ X
        if fixed is not None:
            M, first = M + fixed.mass, first + constant(fixed.mass * (fixed.centre - near))
        c = first / M                                                       # centre from ``near``
        o = c if isinstance(about, str) and about == "centre" else constant(_vector(about, "about") - near)
        r = X - o
        S = constant(self.second)
        T = (w[:, None] * r).T @ r + (w.sum() * S[0] if len(S) == 1 else (w[:, None, None] * S).sum(0))
        if fixed is not None:
            q = constant(fixed.centre - near) - o
            T = T + constant(fixed.second) + fixed.mass * q[:, None] * q[None, :]
        I = (T[0, 0] + T[1, 1] + T[2, 2]) * constant(np.eye(3)) - T
        return MassProperties(M, c + constant(near), I, near + np.asarray(o if xp is np else o.detach().numpy(), float))


def grid_moments(domain: Any) -> ElementMoments:
    """Moments of all elements of the grid of ``domain`` (box numbering); elements outside the part have volume 0."""
    require_grid(domain, "grid_moments", "toporlogy.fem.mesh.kernels.cell_moments (a general mesh)")
    dim, h = domain.dim, float(domain.h)
    sides = np.array([h, h, h if dim == 3 else float(domain.thickness)])
    use = (np.asarray(domain.active, bool) & ~np.asarray(domain.void, bool)).ravel()
    c = np.zeros((domain.ne, 3))
    c[:, :dim] = np.asarray(domain.origin, float) + h * (np.argwhere(np.ones(domain.shape, bool)) + 0.5)
    return ElementMoments(np.prod(sides) * np.asarray(domain.frac, float).ravel() * use, c,
                          np.diag(sides ** 2 / 12.0)[None])


def mass_properties(domain: Any, xphys: Any, rho0: float = 1.0, density: Callable[[Any], Any] | None = None,
                    about: Any = "centre", fixed: MassDistribution | None = None) -> MassProperties:
    """Mass properties of ``xphys`` (``domain.shape``) on the regular grid; ``density`` maps x̄ to the relative mass
    density (default x̄, linear). ``about``: "centre" (the centre of mass) or a point (2 or 3 coordinates). ``fixed``:
    masses that are not part of the design."""
    require_grid(domain, "mass_properties", "ElementMoments of fem.mesh.kernels.cell_moments (a general mesh)")
    if tuple(xphys.shape) != tuple(domain.shape):
        raise ValueError(f"xphys must have the domain shape {tuple(domain.shape)}, got {tuple(xphys.shape)}")
    x = xphys.reshape(-1)
    return grid_moments(domain).properties(rho0 * (x if density is None else density(x)), about, fixed)
