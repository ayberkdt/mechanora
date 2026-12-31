"""Bars and beams in the plane and in space (``docs/foundations/prereg/FD_C03_frames.md``).

A :class:`Frame` is a :class:`~toporlogy.fem.structure.LinearStructure`: straight members between points, three unknowns
per point in the plane (u, v, θ), six in space.

**Member.** Section forces q = (N, V_y, V_z, T, M_y, M_z) and strains e = (ε, γ_y, γ_z, κ_x, κ_y, κ_z) at the
reference line belong together by a compliance, e = S q, which holds tension, shear (Timoshenko), torsion, bending about
any axes and the distances of the centroid and of the shear centre from the reference line. With R(x) the motion that a
rigid body has at the distance x,

    d(x) = R(x) d₁ + ∫₀ˣ R(x − s) S q(s) ds ,     q(s) = R(L − s)ᵀ p₂ + the loads between s and L .

At x = L this gives p₂ = F⁻¹ (d₂ − R(L) d₁) with F = ∫ R S Rᵀ, and so the stiffness; between the ends it gives the
displacement of the member, from which mass and loads follow. All integrals are polynomials and are taken exactly. The
displacements of the points are therefore those of the beam theory, whatever the number of members, and no thin beam
locks: without shear (``shear=False``) S has a zero there, and nothing else changes (Euler and Bernoulli). The mass is
that of a member that moves as under end loads, with one shear strain for the whole member. Frequencies therefore come
from above and depend on the number of members: for a motion like sin kx and members of length h, ω² is too high by the
part (k h)⁴/720 without shear, and with it also by (k h)²/12 of the share that shear has in the strain energy.

**Axes.** x runs from the first to the second point. In space ``up`` is a vector whose part across the member is y
(the direction of the height of a section); z = x × y. In the plane z points out of the plane. A rotation vector turns
by the right-hand rule. A section force is that of the part behind the cut on the part before it: N is positive in
tension, and σ = N/A + M_y z/I_y − M_z y/I_z for a section with these main axes.

A **bar** carries a force along itself only; a load across it goes to its ends without bending it. Points that are
joined by bars alone have no rotation. A **hinge** gives the end of a member a rotation of its own.

**Warping.** A section leaves its plane when it is twisted, u_x = f ω, and where it cannot, the member is stiffer; an
open thin one by far. A section with a warping constant ``Cw`` = ∫ω² gives its member one more unknown at each end, the
size f of the warping there. The bimoment B = E C_w f′ changes along the member, and that makes shear: the torque is
T = G J θ′ + G J_s (θ′ − f) with B′ = −G J_s (θ′ − f), solved exactly. ``Js`` is to torsion what a shear area is to
bending. It is large where walls are thin and open; without it f = θ′, which is Vlasov's theory. In a closed or full
section J_s is less than J, and what is held at an end is hardly felt. Members that go on in the next one share the
unknown: less than 20° apart, their C_w and J within a factor of two. Elsewhere, at a free end, at a hinge and at a
rigid link the section warps freely. :meth:`Frame.fix` holds it where it holds everything.

Not here: curved members, large rotations, derivatives by the sizes of sections that warp.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.core.digest import digest
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.constraints import LinearConstraints, Reduction
from toporlogy.fem.mesh.model import Elastic, ModelError
from toporlogy.fem.structure import StaticSolution, Unknowns, free_motions, resultant, static_solution
from toporlogy.references import cite
from toporlogy.solvers.eigen_count import certified_modes

__all__ = ["Frame", "FrameSolution", "Section"]

_WORDS = ("x", "y", "z", "rx", "ry", "rz")
_PLANE = np.array([0, 1, 5])


@dataclass(frozen=True)
class Section:
    """A cross-section. ``A``; ``Iy`` = ∫z², ``Iz`` = ∫y², ``Iyz`` = ∫yz about the centroid; ``J`` torsion constant;
    ``ky``, ``kz``: shear areas over A, ``kyz``: what a force along y shears along z, γ_z = kyz V_y/(G A), in a section
    without symmetry; ``centroid`` and ``shear_centre`` (y, z) from the reference line; ``corners``:
    places (y, z) from the reference line where stresses are asked for; ``Wt``: torque over the largest shear stress
    that it makes (0: not known); ``Cw``: warping constant about the shear centre (0: it is not looked at); ``Js``: the
    torsion constant of the shear that goes with a warping that changes (0: so large that it does not matter). A bar
    needs A alone."""

    A: float
    Iz: float = 0.0
    Iy: float = 0.0
    J: float = 0.0
    Iyz: float = 0.0
    ky: float = 5.0 / 6.0
    kz: float = 5.0 / 6.0
    centroid: tuple[float, float] = (0.0, 0.0)
    shear_centre: tuple[float, float] | None = None
    corners: tuple[tuple[float, float], ...] = ()
    Wt: float = 0.0
    name: str = "section"
    kyz: float = 0.0
    Cw: float = 0.0
    Js: float = 0.0

    def __post_init__(self) -> None:
        every = (self.A, self.Iz, self.Iy, self.J, self.Iyz, self.ky, self.kz, *self.centroid,
                 *(self.shear_centre or ()), self.Wt, self.kyz)
        if not all(math.isfinite(v) for v in (*every, self.Cw, self.Js)) or min(self.A, self.ky, self.kz) <= 0.0 or min(
                self.Iy, self.Iz, self.J, self.Cw, self.Js) < 0.0:
            raise ModelError(f"{self.name}: A, ky, kz > 0 and Iy, Iz, J, Cw, Js >= 0 are required")
        if self.Iyz != 0.0 and not self.Iy * self.Iz > self.Iyz ** 2:
            raise ModelError(f"{self.name}: Iy Iz > Iyz^2 is required")
        if self.kyz ** 2 * self.ky * self.kz >= 1.0:
            raise ModelError(f"{self.name}: kyz^2 < 1/(ky kz) is required")

    @classmethod
    def rectangle(cls, b: float, h: float) -> Section:
        """Width ``b`` along z, height ``h`` along y. Torsion from Saint-Venant's series, shear factor 5/6."""
        w, s = min(b, h), max(b, h)
        n = np.arange(1, 60, 2)
        turn = n * np.pi * s / (2.0 * w)
        J = s * w ** 3 / 3.0 * (1.0 - 192.0 / np.pi ** 5 * w / s * float(np.sum(np.tanh(turn) / n ** 5)))
        steep = w * (1.0 - 8.0 / np.pi ** 2 * float(np.sum(1.0 / (n ** 2 * np.cosh(np.minimum(turn, 700.0))))))
        return cls(b * h, b * h ** 3 / 12.0, h * b ** 3 / 12.0, J, Wt=J / steep, corners=tuple(
            (i * h / 2.0, k * b / 2.0) for i, k in ((-1, -1), (1, -1), (1, 1), (-1, 1))),
            name=f"rectangle {b:g} x {h:g}")

    @classmethod
    @cite("cowper_1966", note="shear factor of the circular tube, taken for a Poisson ratio of zero")
    def tube(cls, d: float, t: float | None = None) -> Section:
        """Outer diameter ``d``, wall ``t`` (None: solid)."""
        if t is not None and not 0.0 < t <= d / 2.0:
            raise ModelError(f"tube: 0 < t <= d/2, got {t!r}")
        i = 0.0 if t is None else d - 2.0 * t
        inertia, m = np.pi * (d ** 4 - i ** 4) / 64.0, i / d
        k = 6.0 * (1.0 + m * m) ** 2 / (7.0 * (1.0 + m * m) ** 2 + 20.0 * m * m)
        angle = np.pi * np.arange(16) / 8.0
        return cls(np.pi * (d * d - i * i) / 4.0, inertia, inertia, 2.0 * inertia, 0.0, k, k, Wt=4.0 * inertia / d,
                   corners=tuple((float(0.5 * d * np.cos(a)), float(0.5 * d * np.sin(a))) for a in angle),
                   name=f"tube {d:g}" + ("" if t is None else f" x {t:g}"))

    @classmethod
    @cite("bredt_1896", note="torsion of closed thin walls")
    def box(cls, b: float, h: float, t: float) -> Section:
        """Hollow rectangle with a thin wall ``t``: torsion constant 4 A_m² t / U_m (Bredt), shear factors from the
        energy of the shear flow in the middle of the walls."""
        if not 0.0 < 2.0 * t < min(b, h):
            raise ModelError("box: 0 < 2t < min(b, h) is required")

        def factor(b: float, h: float) -> float:
            inertia, a = h * h * (h + 3.0 * b) / 6.0, b * h / 4.0 + h * h / 8.0
            energy = h * h * b ** 3 / 24.0 + 2.0 * (a * a * h - a * h ** 3 / 12.0 + h ** 5 / 320.0)
            return inertia ** 2 / (energy * 2.0 * (b + h))
        r, i = cls.rectangle(b, h), cls.rectangle(b - 2.0 * t, h - 2.0 * t)
        bm, hm = b - t, h - t
        return cls(r.A - i.A, r.Iz - i.Iz, r.Iy - i.Iy, 2.0 * t * (bm * hm) ** 2 / (bm + hm), 0.0, factor(bm, hm),
                   factor(hm, bm), corners=r.corners, Wt=2.0 * bm * hm * t, name=f"box {b:g} x {h:g} x {t:g}")

    @classmethod
    def polygon(cls, points: Any, J: float, ky: float = 5.0 / 6.0, kz: float = 5.0 / 6.0,
                shear_centre: tuple[float, float] | None = None) -> Section:
        """Any outline (y, z) without crossings, from the reference line. The torsion constant is not worked out here
        and has to be given; the shear centre is taken at the centroid unless it is given."""
        P = np.asarray(points, float)
        if P.ndim != 2 or P.shape[1] != 2 or len(P) < 3:
            raise ModelError("polygon: at least three points (y, z)")
        y, z = P.T
        y1, z1 = np.roll(y, -1), np.roll(z, -1)
        c = y * z1 - y1 * z
        A = 0.5 * float(c.sum())
        if A < 0.0:
            return cls.polygon(P[::-1], J, ky, kz, shear_centre)
        if not A > 0.0:
            raise ModelError("polygon: the points have no area")
        yc, zc = (float(((v + w) * c).sum()) / (6.0 * A) for v, w in ((y, y1), (z, z1)))
        yy, zz = (float(((v * v + v * w + w * w) * c).sum()) / 12.0 for v, w in ((y, y1), (z, z1)))
        yz = float(((y * z1 + 2.0 * y * z + 2.0 * y1 * z1 + y1 * z) * c).sum()) / 24.0
        return cls(A, yy - A * yc * yc, zz - A * zc * zc, float(J), yz - A * yc * zc, ky, kz, (yc, zc), shear_centre,
                   tuple((float(a), float(b)) for a, b in P), name=f"polygon of {len(P)} points")

    # ------------------------------------------------------------------------------------ what the member needs
    def _arms(self) -> np.ndarray:
        """B with (forces about the centroid and the shear centre) = B (forces about the reference line)."""
        yc, zc = self.centroid
        ys, zs = self.centroid if self.shear_centre is None else self.shear_centre
        B = np.eye(6)
        B[3, 1], B[3, 2] = zs, -ys
        B[4, 0], B[5, 0] = -zc, yc
        return B

    def _about_the_shear_centre(self) -> np.ndarray:
        """(6,) motion of the reference line for a turn of one about the shear centre."""
        ys, zs = self.centroid if self.shear_centre is None else self.shear_centre
        return np.array([0.0, zs, -ys, 1.0, 0.0, 0.0])

    def compliance(self, m: Elastic, shear: bool = True, plane: bool = False) -> np.ndarray:
        """(6, 6), or (3, 3) for N, V_y, M_z in the plane: strains of the reference line for unit section forces."""
        E, G = float(m.E), float(m.E) / (2.0 * (1.0 + float(m.nu)))
        if m.D is not None:
            raise ModelError("a beam takes a material with E and nu, not a matrix D")
        if plane:
            if not self.Iz > 0.0:
                raise ModelError(f"{self.name}: a beam in the plane needs Iz > 0")
            S = np.diag([1.0 / (E * self.A), 1.0 / (G * self.ky * self.A) if shear else 0.0, 1.0 / (E * self.Iz)])
            B = self._arms()[np.ix_(_PLANE, _PLANE)]
            return np.asarray(B.T @ S @ B)
        if not (self.Iy > 0.0 and self.Iz > 0.0 and self.J > 0.0):
            raise ModelError(f"{self.name}: a beam in space needs Iy, Iz and J > 0")
        S = np.zeros((6, 6))
        S[0, 0], S[3, 3] = 1.0 / (E * self.A), 1.0 / (G * self.J)
        if shear:
            S[1, 1], S[2, 2] = 1.0 / (G * self.ky * self.A), 1.0 / (G * self.kz * self.A)
            S[1, 2] = S[2, 1] = self.kyz / (G * self.A)
        S[4:, 4:] = np.linalg.inv(E * np.array([[self.Iy, -self.Iyz], [-self.Iyz, self.Iz]]))
        B = self._arms()
        return np.asarray(B.T @ S @ B)

    def energies(self, q: np.ndarray, m: Elastic) -> np.ndarray:
        """(…, 4) strain energy per length of section forces ``q`` (…, 6): of the axial force, the shear forces, the
        torque about the shear centre and the bending moments."""
        E, G = float(m.E), float(m.E) / (2.0 * (1.0 + float(m.nu)))
        p = np.asarray(q, float) @ self._arms().T
        V = np.array([[1.0 / self.ky, self.kyz], [self.kyz, 1.0 / self.kz]]) / (G * self.A)
        M = np.linalg.inv(E * np.array([[self.Iy, -self.Iyz], [-self.Iyz, self.Iz]]))
        shear, bend = (np.einsum("...i,ij,...j", v, A, v) for v, A in ((p[..., 1:3], V), (p[..., 4:], M)))
        return 0.5 * np.stack([p[..., 0] ** 2 / (E * self.A), shear, p[..., 3] ** 2 / (G * self.J), bend], axis=-1)

    def inertia(self, rho: float) -> np.ndarray:
        """(6, 6) mass per length for the motion (u, v, w, θ_x, θ_y, θ_z) of the reference line."""
        yc, zc = self.centroid
        A, Qy, Qz = self.A, self.A * yc, self.A * zc                                                # ∫1, ∫y, ∫z
        yy, zz, yz = self.Iz + A * yc * yc, self.Iy + A * zc * zc, self.Iyz + A * yc * zc
        M = np.zeros((6, 6))
        M[0, 0] = M[1, 1] = M[2, 2] = A
        M[0, 4], M[0, 5], M[1, 3], M[2, 3] = Qz, -Qy, -Qz, Qy
        M[4, 5] = -yz
        M = M + np.triu(M, 1).T
        M[3, 3], M[4, 4], M[5, 5] = yy + zz, zz, yy
        return rho * M

    def normal_stress(self, q: np.ndarray, at: Any = None) -> np.ndarray:
        """σ (…, places) of section forces ``q`` (…, 6) at places (y, z) from the reference line (default the corners).
        """
        P = np.asarray(self.corners if at is None else at, float).reshape(-1, 2)
        if not len(P):
            raise ModelError(f"{self.name}: no corners are given, so say where")
        f = np.asarray(q, float) @ self._arms().T
        if (f[..., 4].any() and not self.Iy > 0.0) or (f[..., 5].any() and not self.Iz > 0.0):
            raise ModelError(f"{self.name}: it is bent about an axis without a moment of inertia")
        I = np.array([[self.Iy or 1.0, -self.Iyz], [-self.Iyz, self.Iz or 1.0]])
        k = np.linalg.solve(I, f[..., 4:].reshape(-1, 2).T).reshape(2, *f.shape[:-1])
        y, z = P[:, 0] - self.centroid[0], P[:, 1] - self.centroid[1]
        return np.asarray(f[..., :1] / self.A + k[0][..., None] * z - k[1][..., None] * y)


def _carry(x: np.ndarray, plane: bool) -> np.ndarray:
    """R(x) for lengths x (m,): motion at the distance x of a body that moves by d at x = 0."""
    n = 3 if plane else 6
    R = np.broadcast_to(np.eye(n), (len(x), n, n)).copy()
    if plane:
        R[:, 1, 2] = x
    else:
        R[:, 1, 5], R[:, 2, 4] = x, -x
    return R


def _t(A: np.ndarray) -> np.ndarray:
    return np.swapaxes(A, -1, -2)


_G = {n: np.polynomial.legendre.leggauss(n) for n in (2, 3, 4, 10)}
_ON = math.cos(math.radians(20.0))                                            # members that go on in the next one
_FLAT = 0.002           # κ L below which a member twists as if it had no G J: off by (κ L)²/200, as much as round-off
_FOUR = [3, 12, 9, 13]                                         # θ₁, f₁, θ₂, f₂ in the motions of a member that warps


@cite("vlasov_1961", note="torsion of thin open sections with warping that is held; the equations from memory, the "
                          "shear of the warping added by the energy of its stress")
@dataclass(frozen=True)
class _Torsion:
    """A member of length ``L`` that twists by θ(x) and warps by f(x) ω, without loads along it, for θ₁, f₁, θ₂, f₂:
    T = G J θ′ + G J_s (θ′ − f) and E C_w f″ = −G J_s (θ′ − f), so that f = T/(G J) + A e^(−κx) + B e^(−κ(L − x)) and
    θ′ = (1 − μ) T/(G J) + μ f with μ = J_s/(J + J_s), κ² = μ G J/(E C_w)."""

    L: float
    GJ: float
    ECw: float
    GJs: float                                                                                         # may be infinite

    @cached_property
    def mu(self) -> float:
        return 1.0 / (1.0 + self.GJ / self.GJs)

    @cached_property
    def a(self) -> float:
        """κ L."""
        return self.L * math.sqrt(self.mu * self.GJ / self.ECw)

    @cached_property
    def soft(self) -> float:
        """(1 − μ)/(G J): the twist per length of a section that cannot warp, for a torque of one."""
        return 0.0 if math.isinf(self.GJs) else 1.0 / (self.GJ + self.GJs)

    def _basis(self, s: np.ndarray, order: int) -> tuple[np.ndarray, np.ndarray]:
        """(len(s), 4) each: four motions, their θ and f L, differentiated ``order`` times by s = x/L."""
        a, zero, one = self.a, np.zeros_like(s), np.ones_like(s)
        if a < _FLAT:                                                       # 1, s, s²/2, s³/3 − 2 s E C_w/(G J_s L²)
            powers = [s ** max(p - order, 0) * (math.perm(p, order) if p >= order else 0) for p in range(4)]
            lag = 2.0 * self.ECw / (self.GJs * self.L ** 2)
            return (np.stack([powers[0], powers[1], powers[2] / 2.0, powers[3] / 3.0 - lag * powers[1]], axis=1),
                    np.stack([zero, *powers[:3]], axis=1))
        first, last = (-a) ** order * np.exp(-a * s), a ** order * np.exp(-a * (1.0 - s))
        return (np.stack([one if order == 0 else zero, s if order == 0 else one if order == 1 else zero, first, last],
                         axis=1),
                np.stack([zero, one if order == 0 else zero, -a / self.mu * first, a / self.mu * last], axis=1))

    @cached_property
    def _of_ends(self) -> np.ndarray:
        """(4, 4) how much of each motion there is for θ₁, f₁, θ₂, f₂."""
        turn, warp = self._basis(np.array([0.0, 1.0]), 0)
        return np.asarray(np.linalg.inv(np.stack([turn[0], warp[0], turn[1], warp[1]])) * [1.0, self.L, 1.0, self.L])

    def turn(self, x: np.ndarray, order: int = 0) -> np.ndarray:
        """(len(x), 4) θ or a derivative of it at x."""
        return np.asarray(self._basis(np.asarray(x, float) / self.L, order)[0] @ self._of_ends / self.L ** order)

    def warp(self, x: np.ndarray, order: int = 0) -> np.ndarray:
        """(len(x), 4) f or a derivative of it at x."""
        return np.asarray(self._basis(np.asarray(x, float) / self.L, order)[1] @ self._of_ends / self.L ** (order + 1))

    @cached_property
    def stiffness(self) -> np.ndarray:
        """(4, 4) torque and bimoment at the two ends."""
        if self.a >= _FLAT:
            T, B = self.GJ / self.L * self._of_ends[1], self.ECw * self.warp(np.array([0.0, self.L]), 1)
            K = np.stack([-T, -B[0], T, B[1]])
            return np.asarray(0.5 * (K + K.T))
        p, g = _G[4]                                                          # the energy of the motions without G J
        x = 0.5 * self.L * (1.0 + p)
        t, f, b = self.turn(x, 1), self.warp(x), self.warp(x, 1)
        K = self.GJ * (t.T * g) @ t + self.ECw * (b.T * g) @ b
        if self.soft:
            K = K + self.GJs * ((t - f).T * g) @ (t - f)
        return np.asarray(0.5 * self.L * K)


def _places(t: _Torsion) -> tuple[np.ndarray, np.ndarray]:
    """Places and weights along a member for products of its motions with polynomials: short pieces near the ends, where
    the exponentials are, as far as they are more than 1e-15."""
    L, step = t.L, min(1.0, 4.0 / max(t.a, 1e-300))
    d = np.minimum(step * np.arange(10), 1.0)
    cuts = np.unique(np.concatenate([d, 1.0 - d]))
    p, g = _G[10]
    h = np.diff(cuts)[:, None]
    return L * (cuts[:-1, None] + 0.5 * h * (1.0 + p)).ravel(), L * (0.5 * h * g).ravel()


@dataclass
class _Line:
    """Loads along members: (m, comp) at the two ends, in local axes; strains without stress (m, comp). ``field``:
    acceleration (m, comp) of a weight, which follows the sections."""

    q1: np.ndarray
    q2: np.ndarray
    free: np.ndarray
    field: np.ndarray | None = None


@cite("przemieniecki_1968", "friedman_kosmatka_1993", note="space frames; mass and loads that fit the exact stiffness")
class Frame:
    """Members (m, 2) between ``points`` (n, 2 or 3). ``sections`` and ``materials``: one, or a list with the numbers
    ``section_of``, ``material_of`` (m,). ``up`` (3,) or (m, 3): module notes (default the global z, for members along
    z the global x); ``bars``: numbers of the members that carry axial force only; ``shear``: deformation by shear
    forces, one answer or one for each member."""

    kind = "spd"

    def __init__(self, points: Any, members: Any, sections: Section | Sequence[Section],
                 materials: Elastic | Sequence[Elastic], section_of: Any = None, material_of: Any = None,
                 up: Any = None, bars: Any = (), shear: Any = True) -> None:
        self.X, self.members = np.asarray(points, float), np.asarray(members, np.int64).reshape(-1, 2)
        if self.X.ndim != 2 or self.X.shape[1] not in (2, 3) or not np.isfinite(self.X).all():
            raise ModelError(f"points must be (n, 2) or (n, 3) finite numbers, got {self.X.shape}")
        m, n, self.dim = len(self.members), len(self.X), self.X.shape[1]
        if not m or self.members.min() < 0 or self.members.max() >= n:
            raise ModelError(f"members: pairs of point numbers in [0, {n})")
        self.plane = self.dim == 2
        self.c = 3 if self.plane else 6                                                    # unknowns of a point
        self.sections = [sections] if isinstance(sections, Section) else list(sections)
        self.materials = [materials] if isinstance(materials, Elastic) else list(materials)
        self.section_of, self.material_of = (self._which(v, len(k), m, w) for v, k, w in (
            (section_of, self.sections, "section_of"), (material_of, self.materials, "material_of")))
        self.is_bar = np.zeros(m, bool)
        self.is_bar[np.asarray(bars, np.int64)] = True
        self.shear = np.broadcast_to(np.asarray(shear, bool), (m,)).copy()
        d = self.X[self.members[:, 1]] - self.X[self.members[:, 0]]
        self.L = np.linalg.norm(d, axis=1)
        size = float(np.ptp(self.X, axis=0).max())
        if (1e-12 * size >= self.L).any():
            raise ModelError(f"member {int(np.argmin(self.L))} has no length")
        self.T = self._axes(d / self.L[:, None], up)                                       # rows: local axes
        self.n = n * self.c
        self.numbers = (self.c * self.members[:, :, None] + np.arange(self.c)).reshape(m, 2 * self.c)
        self.places: list[tuple[str, np.ndarray, int]] = []                                # of the hinged ends
        self.rows: list[tuple[np.ndarray, np.ndarray, dict[str, float], str]] = []         # Σ v u = d, per case
        self.springs: list[tuple[np.ndarray, np.ndarray]] = []
        self.masses: list[tuple[np.ndarray, np.ndarray]] = []
        self.nodal: dict[str, list[tuple[np.ndarray, np.ndarray]]] = {}
        self.lines: dict[str, list[_Line]] = {}
        self.warp = self._warping_unknowns()                                               # (m, 2), −1: none
        self._matrices()

    @staticmethod
    def _which(v: Any, k: int, m: int, name: str) -> np.ndarray:
        a = np.zeros(m, np.int64) if v is None else np.asarray(v, np.int64)
        if a.shape != (m,) or a.min() < 0 or a.max() >= k:
            raise ModelError(f"{name}: {m} numbers in [0, {k})")
        return a

    def _axes(self, x: np.ndarray, up: Any) -> np.ndarray:
        if self.plane:
            if up is not None:
                raise ModelError("in the plane the height of a section lies in the plane: up is not needed")
            return np.stack([x, np.stack([-x[:, 1], x[:, 0]], axis=1)], axis=1)
        if up is None:
            u = np.where(np.abs(x[:, 2:]) > 0.999, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
        else:
            u = np.broadcast_to(np.asarray(up, float), x.shape)
        y = u - np.einsum("mi,mi->m", u, x)[:, None] * x
        size = np.linalg.norm(y, axis=1)
        if not (size > 1e-6 * np.linalg.norm(u, axis=1)).all():
            raise ModelError(f"up is parallel to member {int(np.argmin(size))}")
        y = y / size[:, None]
        return np.stack([x, y, np.cross(x, y)], axis=1)

    # ------------------------------------------------------------------------------------------------------ warping
    def _warps(self) -> np.ndarray:
        """Numbers of the members whose section warps: what is held at an end is felt for a length √(E C_w/(G J)) that
        is more than a thousandth of the size of the section."""
        if self.plane:
            return np.zeros(0, np.int64)
        has = np.array([s.Cw > 1e-6 * s.J * s.A for s in self.sections])
        return np.flatnonzero(has[self.section_of] & ~self.is_bar)

    def _warping_unknowns(self) -> np.ndarray:
        """One for each end, one for both where a member goes on in the next one (module notes)."""
        def alike(a: int, b: int) -> bool:
            p, q = self.sections[self.section_of[a]], self.sections[self.section_of[b]]
            return bool(abs(self.T[a, 0] @ self.T[b, 0]) > _ON and self.T[a, 1] @ self.T[b, 1] > _ON
                        and 0.5 * p.Cw < q.Cw < 2.0 * p.Cw and 0.5 * p.J < q.J < 2.0 * p.J)
        out = np.full((len(self.members), 2), -1, np.int64)
        at: dict[int, list[tuple[int, int]]] = {}
        for e in self._warps().tolist():
            for end in (0, 1):
                node = int(self.members[e, end])
                like = next((q for q in at.get(node, []) if alike(q[0], e)), None)
                if like is None:
                    out[e, end] = self.n
                    self.n += 1
                else:
                    out[e, end] = out[like]
                at.setdefault(node, []).append((e, end))
        return out

    def _with_warping(self) -> None:
        """Stiffness and mass (w, 14, 14) that warping adds to the members ``self.warping``, for the motions of their
        ends in local axes and the two rates of twist. The twist of a member without warping grows evenly and is in the
        other matrices; here is the difference."""
        w = self.warping = self._warps()
        if not np.array_equal(np.flatnonzero(self.warp[:, 0] >= 0), w):
            raise ModelError("sections that warp cannot take the place of others that do not, nor the other way round")
        self.K_warp, self.M_warp = np.zeros((len(w), 14, 14)), np.zeros((len(w), 14, 14))
        even = np.array([[1.0, 0.0, -1.0, 0.0], [0.0] * 4, [-1.0, 0.0, 1.0, 0.0], [0.0] * 4])
        for i, e in enumerate(w.tolist()):
            s, m, own = self.sections[self.section_of[e]], self.materials[self.material_of[e]], self._torsion(e)
            self.K_warp[i][np.ix_(_FOUR, _FOUR)] = own.stiffness - own.GJ / own.L * even
            x, g = _places(own)
            N, more, size = np.zeros((len(x), 6, 14)), self._warped(e, x), np.zeros((len(x), 14))
            N[:, :, :12] = self._shape(x, np.full(len(x), e))
            size[:, _FOUR] = own.warp(x)
            half = np.einsum("p,pia,ij,pjb->ab", g, more, self.I[e], N + 0.5 * more, optimize=True)
            self.M_warp[i] = half + half.T + float(m.rho) * s.Cw * (size.T * g) @ size

    def warping_unknown(self, node: int) -> tuple[int, np.ndarray, Section] | None:
        """The unknown f of the warping at a point, the axes (3, 3) of the member that ends there, in rows, and its
        section; None where no section warps. Refused where several of them end that do not go on in each other."""
        at = [(int(self.warp[e, k]), e) for e, k in self._warping_ends(node)]
        if len({q for q, _ in at}) > 1:
            raise ModelError(f"at point {node} several sections end that warp each for itself")
        return (at[0][0], self.T[at[0][1]], self.sections[self.section_of[at[0][1]]]) if at else None

    def _warping_ends(self, node: int) -> list[tuple[int, int]]:
        """Members that warp and end at a point without a hinge, and which end it is."""
        turns = self.c * node + self.dim
        return [(e, k) for e in self.warping.tolist() for k in (0, 1)
                if self.members[e, k] == node and self.numbers[e, self.c * k + self.dim] == turns]

    def _torsion(self, e: int) -> _Torsion:
        s, m = self.sections[self.section_of[e]], self.materials[self.material_of[e]]
        E, G = float(m.E), float(m.E) / (2.0 * (1.0 + float(m.nu)))
        return _Torsion(float(self.L[e]), G * s.J, E * s.Cw, G * s.Js if s.Js else math.inf)

    def _warped(self, e: int, x: np.ndarray) -> np.ndarray:
        """(len(x), 6, 14) what the motion of a member that warps has beyond that of :meth:`_shape`."""
        L, out = float(self.L[e]), np.zeros((len(x), 6, 14))
        even = np.stack([1.0 - x / L, 0.0 * x, x / L, 0.0 * x], axis=1)
        way = self.sections[self.section_of[e]]._about_the_shear_centre()
        out[:, :, _FOUR] = way[:, None] * (self._torsion(e).turn(x) - even)[:, None]
        return out

    def _warping_loads(self, case: str) -> np.ndarray:
        """(w, 14) what the loads along the members that warp do to them beyond :meth:`_member_loads`."""
        out = np.zeros((len(self.warping), 14))
        for line in self.lines.get(case, []):
            for i, e in enumerate(self.warping.tolist()):
                if line.q1[e].any() or line.q2[e].any():
                    x, g = _places(self._torsion(e))
                    q = line.q1[e] + (x / float(self.L[e]))[:, None] * (line.q2[e] - line.q1[e])
                    out[i] += np.einsum("p,pij,pi->j", g, self._warped(e, x), q)
        return out

    def _assembled_warping(self, local: np.ndarray) -> sp.csr_matrix:
        w = self.warping
        turn = np.zeros((len(w), 14, 14))
        turn[:, :12, :12], turn[:, 12, 12], turn[:, 13, 13] = self.turn[w], 1.0, 1.0
        at = np.concatenate([self.numbers[w], self.warp[w]], axis=1)
        return Pattern(at, (self.n, self.n)).assemble(_t(turn) @ local @ turn)

    # -------------------------------------------------------------------------------------------- matrices of members
    def _matrices(self) -> None:
        m, c = len(self.members), self.c
        self.S = np.zeros((m, c, c))
        self.I = np.zeros((m, c, c))
        for s, sec in enumerate(self.sections):
            for k, mat in enumerate(self.materials):
                here = (self.section_of == s) & (self.material_of == k)
                if not here.any():
                    continue
                I6 = sec.inertia(float(mat.rho))
                self.I[here] = I6[np.ix_(_PLANE, _PLANE)] if self.plane else I6
                for shear in (True, False):
                    at = here & ~self.is_bar & (self.shear == shear)
                    if at.any():
                        self.S[at] = sec.compliance(mat, shear, self.plane)
        self.EA = np.array([float(self.materials[k].E) * self.sections[s].A for s, k in zip(
            self.section_of, self.material_of, strict=True)])
        self.F1 = np.zeros((m, c, c))                                                      # F⁻¹
        b = np.flatnonzero(~self.is_bar)
        self.beams = b
        if len(b):
            self.F1[b] = np.linalg.inv(self._reach(b, self.L[b]))
        self.K_local = self._stiffness_of(self.F1, self.EA)
        M = np.zeros((m, 2 * c, 2 * c))
        for p, w in zip(*_G[4], strict=True):
            x = 0.5 * self.L * (1.0 + p)
            N = self._shape(x)
            M += (0.5 * w * self.L)[:, None, None] * (_t(N) @ self.I @ N)
        self.M_local = 0.5 * (M + _t(M))
        R = np.zeros((m, c, c))
        R[:, :self.dim, :self.dim] = self.T
        if self.plane:
            R[:, 2, 2] = 1.0
        else:
            R[:, 3:, 3:] = self.T
        self.turn = np.zeros((m, 2 * c, 2 * c))
        self.turn[:, :c, :c] = self.turn[:, c:, c:] = R
        self._with_warping()

    def _stiffness_of(self, F1: np.ndarray, EA: np.ndarray) -> np.ndarray:
        """(m, 2c, 2c) stiffness of the members in local axes; linear in F⁻¹ of the beams and E A of the bars."""
        m, c, b = len(self.members), self.c, self.beams
        K = np.zeros((m, 2 * c, 2 * c))
        RL, G = _carry(self.L[b], self.plane), F1[b]
        K[b, :c, :c], K[b, :c, c:] = _t(RL) @ G @ RL, -_t(RL) @ G
        K[b, c:, :c], K[b, c:, c:] = -G @ RL, G
        rod = np.flatnonzero(self.is_bar)
        k = EA[rod] / self.L[rod]
        for i, j, sign in ((0, 0, 1.0), (c, c, 1.0), (0, c, -1.0), (c, 0, -1.0)):
            K[rod, i, j] = sign * k
        return np.asarray(0.5 * (K + _t(K)))

    def _reach(self, b: np.ndarray, x: np.ndarray, S: np.ndarray | None = None) -> np.ndarray:
        """∫₀ˣ R(x − s) S R(L − s)ᵀ ds of the beams ``b`` for x (len(b),); ``S``: other compliances (m, c, c)."""
        out = np.zeros((len(b), self.c, self.c))
        C = (self.S if S is None else S)[b]
        for p, w in zip(*_G[2], strict=True):
            s = 0.5 * x * (1.0 + p)
            out += (0.5 * w * x)[:, None, None] * (_carry(x - s, self.plane) @ C
                                                   @ _t(_carry(self.L[b] - s, self.plane)))
        return out

    # ------------------------------------------------------------------------------------- other sections
    def resize(self, sections: Section | Sequence[Section]) -> Frame:
        """Give the members other sections, in the same order; weights follow, other loads stay."""
        new = [sections] if isinstance(sections, Section) else list(sections)
        if len(new) != len(self.sections):
            raise ModelError(f"{len(new)} sections for a frame with {len(self.sections)}")
        self.sections = new
        self._matrices()
        for lines in self.lines.values():
            for line in lines:
                if line.field is not None:
                    w = np.einsum("mij,mj->mi", self.I, line.field)
                    line.q1[:], line.q2[:] = w, w
        return self

    def change_of_members(self, dS: np.ndarray, dI: np.ndarray, dEA: np.ndarray, cases: Sequence[str] = ()
                          ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """First-order changes of the member matrices and loads in local axes for changes of the compliances ``dS``
        (m, c, c), the masses per length ``dI`` (m, c, c) and ``dEA`` (m,): (dK, dM) (m, 2c, 2c) and the forces that the
        loads of every case put on the ends, (cases, m, 2c). Everything here is linear in them but F⁻¹, whose change is
        −F⁻¹ dF F⁻¹."""
        if len(self.warping):
            raise ModelError("no derivatives by the sizes of sections that warp (Cw > 0)")
        m, c, b = len(self.members), self.c, self.beams
        dF1 = np.zeros((m, c, c))
        if len(b):
            dF1[b] = -self.F1[b] @ self._reach(b, self.L[b], dS) @ self.F1[b]
        dK, dM, df = self._stiffness_of(dF1, dEA), np.zeros((m, 2 * c, 2 * c)), np.zeros((len(cases), m, 2 * c))

        def changed_shape(x: np.ndarray) -> np.ndarray:
            dN = np.zeros((m, c, 2 * c))
            if len(b):
                dG = self._reach(b, x[b], dS) @ self.F1[b] + self._reach(b, x[b]) @ dF1[b]
                dN[b, :, :c], dN[b, :, c:] = -dG @ _carry(self.L[b], self.plane), dG
            return dN
        for p, w in zip(*_G[4], strict=True):
            x = 0.5 * self.L * (1.0 + p)
            N, dN = self._shape(x), changed_shape(x)
            half = _t(dN) @ self.I @ N
            dM += (0.5 * w * self.L)[:, None, None] * (half + _t(half) + _t(N) @ dI @ N)
        for k, case in enumerate(cases):
            for line in self.lines.get(case, []):
                for p, w in zip(*_G[3], strict=True):
                    t = 0.5 * (1.0 + p)
                    q = (1.0 - t) * line.q1 + t * line.q2
                    dq = np.zeros_like(q) if line.field is None else np.einsum("mij,mj->mi", dI, line.field)
                    df[k] += (0.5 * w * self.L)[:, None] * (
                        np.einsum("mij,mi->mj", changed_shape(t * self.L), q)
                        + np.einsum("mij,mi->mj", self._shape(t * self.L), dq))
                if line.free.any():
                    p2 = np.einsum("mij,mj->mi", dF1[b], self._free_end(line.free[b], b, self.L[b]))
                    df[k][b, c:] += p2
                    df[k][b, :c] -= np.einsum("mji,mj->mi", _carry(self.L[b], self.plane), p2)
                    r = np.flatnonzero(self.is_bar)
                    df[k][r, c] += dEA[r] * line.free[r, 0]
                    df[k][r, 0] -= dEA[r] * line.free[r, 0]
        return dK, 0.5 * (dM + _t(dM)), df

    def _shape(self, x: np.ndarray, which: np.ndarray | None = None) -> np.ndarray:
        """N (m, c, 2c): the motion at x (m,) of members without loads for the motions of their ends."""
        e = np.arange(len(self.members)) if which is None else np.asarray(which)
        c = self.c
        N = np.zeros((len(e), c, 2 * c))
        beam = ~self.is_bar[e]
        b = e[beam]
        if len(b):
            GF = self._reach(b, x[beam]) @ self.F1[b]
            N[beam, :, :c] = _carry(x[beam], self.plane) - GF @ _carry(self.L[b], self.plane)
            N[beam, :, c:] = GF
        r = np.flatnonzero(~beam)
        for i in range(self.dim):
            N[r, i, i], N[r, i, c + i] = 1.0 - x[r] / self.L[e[r]], x[r] / self.L[e[r]]
        return N

    def carries(self, points: Any) -> tuple[sp.csr_matrix, np.ndarray]:
        """(n · dim, unknowns) displacements of ``points`` (n, dim) that move with the cross-section at the nearest
        place of a member: its displacement there, and its rotation times the arm. Exact for a motion of the whole as a
        rigid body. And the length of every arm. A bar that is nearest carries without a rotation."""
        P = np.asarray(points, float).reshape(-1, self.dim)
        a, t = self.X[self.members[:, 0]], self.T[:, 0]
        s = np.clip(np.einsum("nmi,mi->nm", P[:, None] - a, t), 0.0, self.L)
        arm = P[:, None] - (a + s[..., None] * t)
        e = np.linalg.norm(arm, axis=2).argmin(axis=1)
        i = np.arange(len(P))
        arm, c, R = arm[i, e], self.c, self.turn[e][:, :self.c, :self.c]
        N = _t(R) @ self._shape(s[i, e], e) @ self.turn[e]                                               # global axes
        W = np.zeros((len(P), self.dim, c))
        W[:, :, :self.dim] = np.eye(self.dim)
        if self.plane:
            W[:, 0, 2], W[:, 1, 2] = -arm[:, 1], arm[:, 0]
        else:                                                                                              # θ × arm
            W[:, 0, 4], W[:, 0, 5], W[:, 1, 5] = arm[:, 2], -arm[:, 1], arm[:, 0]
            W[:, 1, 3], W[:, 2, 3], W[:, 2, 4] = -arm[:, 2], arm[:, 1], -arm[:, 0]
        rows, cols, values = [], [], []

        def put(which: np.ndarray, B: np.ndarray, numbers: np.ndarray) -> None:
            rows.append(np.broadcast_to((self.dim * which[:, None] + np.arange(self.dim))[:, :, None], B.shape).ravel())
            cols.append(np.broadcast_to(numbers[:, None, :], B.shape).ravel())
            values.append(B.ravel())
        put(i, W @ N, self.numbers[e])
        for k in self.warping.tolist():
            on = np.flatnonzero(e == k)
            if len(on):
                more = W[on] @ _t(R[on]) @ self._warped(k, s[on, k])
                put(on, more[:, :, :12] @ self.turn[k], self.numbers[e[on]])
                put(on, more[:, :, 12:], np.tile(self.warp[k], (len(on), 1)))
        return (sp.csr_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(self.dim * len(P), self.n)), np.linalg.norm(arm, axis=1))

    # ----------------------------------------------------------------------------------------- supports, joints, masses
    def _nodes(self, nodes: Any) -> np.ndarray:
        a = np.atleast_1d(np.asarray(nodes, np.int64))
        if a.ndim != 1 or not a.size or a.min() < 0 or a.max() >= len(self.X):
            raise ModelError(f"points are numbered from 0 to {len(self.X) - 1}")
        return a

    def _components(self, components: Any) -> list[int]:
        words = ("x", "y", "rz") if self.plane else _WORDS
        if components in ("all", None):
            return list(range(self.c))
        asked = components.replace(",", " ").split() if isinstance(components, str) else list(components)
        if any(v not in words for v in asked) or not asked:
            raise ModelError(f"components: 'all' or some of {' '.join(words)}, got {components!r}")
        return sorted({words.index(v) for v in asked})

    def fix(self, nodes: Any, components: Any = "all", value: Any = 0.0, case: str = "load",
            warping: bool | None = None) -> Frame:
        """Hold components (``"x y z rx ry rz"``, in the plane ``"x y rz"``) of points at ``value``, one or one for each
        component. A value that is not zero belongs to ``case``. ``warping``: whether the sections of the members that
        end there are kept from warping; as it is not said, where all six are held."""
        comp = self._components(components)
        v = np.broadcast_to(np.asarray(value, float), (len(comp),))
        for i in self._nodes(nodes):
            if len(comp) == 6 if warping is None else warping:
                for q in sorted({int(self.warp[e, k]) for e, k in self._warping_ends(int(i))}):
                    self.rows.append((np.array([q]), np.ones(1), {}, f"point {i} warping"))
            for k, x in zip(comp, v, strict=True):
                if x:
                    self.nodal.setdefault(case, [])
                self.rows.append((np.array([self.c * i + k]), np.ones(1), {case: float(x)} if x else {},
                                  f"point {i} {(('x', 'y', 'rz') if self.plane else _WORDS)[k]}"))
        return self

    def rigid(self, master: int, slaves: Any) -> Frame:
        """The points ``slaves`` move with the point ``master`` like parts of one rigid body."""
        a = int(self._nodes(master)[0])
        for i in self._nodes(slaves):
            r = self.X[i] - self.X[a]
            for k in range(self.c):
                at, v = [self.c * i + k, self.c * a + k], [1.0, -1.0]
                if self.plane and k < 2:                                            # θ × r = θ (−r_y, r_x)
                    at.append(self.c * a + 2)
                    v.append(r[1] if k == 0 else -r[0])
                elif not self.plane and k < 3:
                    j, h = (k + 1) % 3, (k + 2) % 3                                # (θ × r)_k = θ_j r_h − θ_h r_j
                    at += [self.c * a + 3 + j, self.c * a + 3 + h]
                    v += [-r[h], r[j]]
                self.rows.append((np.array(at), np.array(v), {}, f"rigid link {a}-{i}"))
        return self

    def hinge(self, member: int, end: int, axis: Any = None) -> Frame:
        """The ``end`` (0 or 1) of a member turns freely against its point; in space about every axis, or only about
        ``axis`` (global)."""
        if not 0 <= member < len(self.members) or end not in (0, 1):
            raise ModelError("hinge: the number of a member and its end 0 or 1")
        if self.is_bar[member]:
            raise ModelError(f"member {member} is a bar: it has hinges at both ends already")
        r = 1 if self.plane else 3
        own = slice(self.c * end + self.dim, self.c * (end + 1))
        node = self.members[member, end]
        old = self.c * node + np.arange(self.dim, self.c)
        if not np.array_equal(self.numbers[member, own], old):
            raise ModelError(f"member {member} has a hinge at end {end} already")
        other = slice(self.c * (1 - end) + self.dim, self.c * (2 - end))
        if axis is None and not self.plane and (self.numbers[member, other] >= len(self.X) * self.c).all() and not any(
                f"member {member}," in row[3] for row in self.rows):
            raise ModelError(f"member {member} would turn freely about itself between two ball joints: make it a bar, "
                             "or give the hinge an axis")
        first = self.n
        self.n += r
        self.numbers[member, own] = first + np.arange(r)
        q = int(self.warp[member, end])
        if q >= 0:                                                                 # and warps for itself from now on
            if np.count_nonzero(self.warp == q) > 1:
                self.warp[member, end] = self.n
                self.n += 1
            else:
                self.rows = [row for row in self.rows if not (len(row[0]) == 1 and row[0][0] == q)]
        label = f"hinge of member {member}, end {end}"
        self.places.append((label, self.X[node], first))
        if axis is not None:
            if self.plane:
                raise ModelError("in the plane a hinge has no axis")
            a = np.asarray(axis, float) / np.linalg.norm(axis)
            _, _, V = np.linalg.svd(a[None])
            for b in V[1:]:
                self.rows.append((np.concatenate([first + np.arange(3), old]), np.concatenate([b, -b]), {}, label))
        return self

    def spring(self, nodes: Any, stiffness: Mapping[str, float]) -> Frame:
        """Springs from points to the ground: component → force or moment per motion."""
        for name, k in stiffness.items():
            if not k > 0.0:
                raise ModelError(f"a spring needs a stiffness > 0, got {k!r}")
            at = self.c * self._nodes(nodes) + self._components([name])[0]
            self.springs.append((at, np.full(len(at), float(k))))
        return self

    def mass_at(self, nodes: Any, mass: float, inertia: Any = 0.0) -> Frame:
        """A body at points: ``mass`` and rotary ``inertia`` (one number, or one for each axis)."""
        if not mass >= 0.0:
            raise ModelError("a mass must be >= 0")
        J = np.broadcast_to(np.asarray(inertia, float), (self.c - self.dim,))
        for i in self._nodes(nodes):
            self.masses.append((self.c * i + np.arange(self.c), np.concatenate([np.full(self.dim, float(mass)), J])))
        return self

    # ------------------------------------------------------------------------------------------------------- loads
    def force(self, nodes: Any, force: Any = None, moment: Any = None, case: str = "load") -> Frame:
        """The same force and moment on each of the points."""
        F = np.zeros(self.dim) if force is None else np.asarray(force, float)
        r = self.c - self.dim
        M = np.zeros(r) if moment is None else np.atleast_1d(np.asarray(moment, float))
        if F.shape != (self.dim,) or M.shape != (r,) or not np.isfinite(np.concatenate([F, M])).all():
            raise ModelError(f"a force has {self.dim} and a moment {r} finite components")
        at = self.c * self._nodes(nodes)[:, None] + np.arange(self.c)
        self.nodal.setdefault(case, []).append((at.ravel(), np.tile(np.concatenate([F, M]), len(at))))
        return self

    def force_on_all(self, f: Any, case: str = "load") -> Frame:
        """Forces (n,) on all unknowns at once, such as those of inertia, ω² M φ."""
        v = np.asarray(f, float)
        if v.shape != (self.n,):
            raise ModelError(f"forces on all {self.n} unknowns are needed, got {v.shape}")
        self.nodal.setdefault(case, []).append((np.arange(self.n), v.copy()))
        return self

    def _line(self, members: Any, case: str) -> tuple[np.ndarray, _Line]:
        e = np.arange(len(self.members)) if members is None else np.atleast_1d(np.asarray(members, np.int64))
        if not e.size or e.min() < 0 or e.max() >= len(self.members):
            raise ModelError(f"members are numbered from 0 to {len(self.members) - 1}")
        z = np.zeros((len(self.members), self.c))
        line = _Line(z.copy(), z.copy(), z.copy())
        self.lines.setdefault(case, []).append(line)
        return e, line

    def line_load(self, members: Any, q: Any, q_end: Any = None, case: str = "load", axes: str = "global") -> Frame:
        """Force per length of the member, constant or from ``q`` at the first to ``q_end`` at the second end;
        ``members`` None: all; ``axes`` global | local."""
        if axes not in ("global", "local"):
            raise ModelError(f"axes: global or local, got {axes!r}")
        a, b = (np.asarray(v, float) for v in (q, q if q_end is None else q_end))
        if a.shape != (self.dim,) or b.shape != (self.dim,):
            raise ModelError(f"a load along a member has {self.dim} components")
        e, line = self._line(members, case)
        for to, v in ((line.q1, a), (line.q2, b)):
            to[e, :self.dim] = v if axes == "local" else self.T[e] @ v
        return self

    def gravity(self, g: Any, case: str = "load") -> Frame:
        """The weight of members and of masses at points; ``g``: acceleration vector."""
        a = np.asarray(g, float)
        if a.shape != (self.dim,):
            raise ModelError(f"an acceleration has {self.dim} components")
        if not self.I.any() and not self.masses:
            raise ModelError("no material has a density (rho)")
        _, line = self._line(None, case)
        acc = np.zeros((len(self.members), self.c))
        acc[:, :self.dim] = self.T @ a
        w = np.einsum("mij,mj->mi", self.I, acc)
        line.q1[:], line.q2[:], line.field = w, w, acc
        for at, m in self.masses:
            self.nodal.setdefault(case, []).append((at[:self.dim], m[:self.dim] * a))
        return self

    def temperature(self, members: Any, change: float, across: Any = 0.0, case: str = "load") -> Frame:
        """``change`` of the temperature at the reference line and its slope ``across`` the section, along y (and z in
        space), per length."""
        e, line = self._line(members, case)
        s = np.zeros(2)
        s[:self.dim - 1] = np.asarray(across, float)
        alpha = np.array([float(np.max(self.materials[k].alpha)) for k in self.material_of[e]])
        if not alpha.any():
            raise ModelError("no material of these members has a thermal expansion (alpha)")
        line.free[e, 0] = alpha * change
        alpha = np.where(self.is_bar[e], 0.0, alpha)                                       # a bar does not bend
        line.free[e, -1] = -alpha * s[0]
        if not self.plane:
            line.free[e, 4] = alpha * s[1]
        return self

    # ------------------------------------------------------------------------------------- as a structure
    @property
    def grounded(self) -> bool:
        return bool(self.springs)

    def unknowns(self) -> tuple[Unknowns, ...]:
        axes = ("x", "y", "z")[:self.dim]
        turns = ("z",) if self.plane else axes
        return (Unknowns("displacement", axes, "length", self.X, 0, self.c),
                Unknowns("rotation", turns, "1", self.X, self.dim, self.c),
                *(Unknowns("rotation", turns, "1", at[None], first, len(turns), label)
                  for label, at, first in self.places),
                *(Unknowns("warping", ("x",), "1/length", self.X[self.members[e, end]][None], q, 1,
                           f"warping {q}") for q, (e, end) in self._first_ends().items()))

    def _first_ends(self) -> dict[int, tuple[int, int]]:
        """Unknown of warping → a member and its end that have it."""
        out: dict[int, tuple[int, int]] = {}
        for e in self.warping.tolist():
            for end in (0, 1):
                out.setdefault(int(self.warp[e, end]), (e, end))
        return out

    def _assembled(self, local: np.ndarray) -> sp.csr_matrix:
        return Pattern(self.numbers, (self.n, self.n)).assemble(_t(self.turn) @ local @ self.turn)

    def _diagonal(self, what: list[tuple[np.ndarray, np.ndarray]]) -> sp.csr_matrix:
        d = np.zeros(self.n)
        for at, v in what:
            np.add.at(d, at, v)
        return sp.csr_matrix(sp.diags(d))

    def stiffness(self) -> sp.csr_matrix:
        K = self._assembled(self.K_local)
        if len(self.warping):
            K = sp.csr_matrix(K + self._assembled_warping(self.K_warp))
        return sp.csr_matrix(K + self._diagonal(self.springs)) if self.springs else K

    def mass(self) -> sp.csr_matrix:
        M = self._assembled(self.M_local)
        if len(self.warping):
            M = sp.csr_matrix(M + self._assembled_warping(self.M_warp))
        return sp.csr_matrix(M + self._diagonal(self.masses)) if self.masses else M

    def stiffness_of_tension(self, N: Any) -> sp.csr_matrix:
        """What axial forces ``N`` (m,) or (m, 2: at the two ends) add to the stiffness for motions across the members:
        ∫ (N/A) ∫_A |∂u_across/∂x|² dA dx, on the motions of the members themselves (module notes). Tension stiffens,
        compression softens. Moments, shear and torsion that act add nothing here: a deep beam that turns aside needs
        cells."""
        q = np.asarray(N, float)
        q = np.repeat(q[:, None], 2, axis=1) if q.ndim == 1 else q
        m, across = len(self.members), np.array([1] if self.plane else [1, 2, 3])
        if q.shape != (m, 2) or not np.isfinite(q).all():
            raise ModelError(f"axial forces: one for each of the {m} members, or two for their ends")
        J = np.stack([sec.inertia(1.0)[np.ix_(across, across)] / sec.A for sec in self.sections])[self.section_of]
        s = np.array([0.0, 1.0, 2.0, 3.0]) / 3.0                                # the motions are cubic: four places
        at = np.stack([self._shape(x * self.L)[:, across] for x in s])
        V = np.linalg.inv(np.vander(s, increasing=True))                        # coefficients of x⁰ … x³ from values
        K = np.zeros((m, 2 * self.c, 2 * self.c))
        for p, w in zip(*_G[4], strict=True):
            x = 0.5 * (1.0 + p)
            slope = np.tensordot(np.array([0.0, 1.0, 2.0 * x, 3.0 * x * x]) @ V, at, axes=1) / self.L[:, None, None]
            K += (0.5 * w * self.L * ((1.0 - x) * q[:, 0] + x * q[:, 1]))[:, None, None] * (_t(slope) @ J @ slope)
        whole = self._assembled(0.5 * (K + _t(K)))
        if not len(self.warping):
            return whole
        out = np.zeros((len(self.warping), 14, 14))
        for i, e in enumerate(self.warping.tolist()):                           # what the twist has beyond an even one
            own, L = self._torsion(e), float(self.L[e])
            z, g = _places(own)
            a, more = np.zeros((len(z), 3, 14)), np.zeros((len(z), 3, 14))
            powers = np.stack([0.0 * z, 0.0 * z + 1.0, 2.0 * z / L, 3.0 * (z / L) ** 2], axis=1)
            a[:, :, :12] = np.tensordot(powers @ V, at[:, e], axes=1) / L
            way = self.sections[self.section_of[e]]._about_the_shear_centre()[across]
            more[:, :, _FOUR] = way[:, None] * (own.turn(z, 1) - np.array([-1.0, 0.0, 1.0, 0.0]) / L)[:, None]
            force = q[e, 0] + z / L * (q[e, 1] - q[e, 0])
            half = np.einsum("p,pia,ij,pjb->ab", g * force, more, J[e], a + 0.5 * more, optimize=True)
            out[i] = half + half.T
        return sp.csr_matrix(whole + self._assembled_warping(out))

    def cases(self) -> list[str]:
        return list(dict.fromkeys([*self.nodal, *self.lines])) or ["load"]

    def _member_loads(self, case: str) -> np.ndarray:
        """(m, 2c) forces of the ends, in local axes, that do what the loads along the members do."""
        f = np.zeros((len(self.members), 2 * self.c))
        for line in self.lines.get(case, []):
            for p, w in zip(*_G[3], strict=True):
                x = 0.5 * (1.0 + p)
                q = (1.0 - x) * line.q1 + x * line.q2
                f += (0.5 * w * self.L)[:, None] * np.einsum("mij,mi->mj", self._shape(x * self.L), q)
            if line.free.any():
                b, c = self.beams, self.c
                D = self._free_end(line.free[b], b, self.L[b])
                p2 = np.einsum("mij,mj->mi", self.F1[b], D)
                f[b, c:] += p2
                f[b, :c] -= np.einsum("mji,mj->mi", _carry(self.L[b], self.plane), p2)
                r = np.flatnonzero(self.is_bar)
                f[r, c] += self.EA[r] * line.free[r, 0]
                f[r, 0] -= self.EA[r] * line.free[r, 0]
        return f

    def _free_end(self, e: np.ndarray, b: np.ndarray, x: np.ndarray) -> np.ndarray:
        """∫₀ˣ R(x − s) e ds for a constant strain."""
        out = np.zeros_like(e)
        for p, w in zip(*_G[2], strict=True):
            s = 0.5 * x * (1.0 + p)
            out += (0.5 * w * x)[:, None] * np.einsum("mij,mj->mi", _carry(x - s, self.plane), e)
        return out

    def loads(self) -> tuple[list[str], np.ndarray]:
        names = self.cases()
        F = np.zeros((self.n, len(names)))
        for k, case in enumerate(names):
            for at, v in self.nodal.get(case, []):
                np.add.at(F[:, k], at, v)
            fe = np.einsum("mji,mj->mi", self.turn, self._member_loads(case))
            np.add.at(F[:, k], self.numbers.ravel(), fe.ravel())
            if len(self.warping):
                w, more = self.warping, self._warping_loads(case)
                np.add.at(F[:, k], self.numbers[w], np.einsum("mji,mj->mi", self.turn[w], more[:, :12]))
                np.add.at(F[:, k], self.warp[w], more[:, 12:])
        idle = np.setdiff1d(np.arange(self.n), self._active())
        if F[idle].any():
            raise ModelError("a moment on a point that only bars meet, or a force on a point without members")
        return names, F

    def _active(self) -> np.ndarray:
        """Unknowns that take part: rotations only where a beam is fixed to the point, or something else holds them."""
        on = [self.numbers[self.beams].ravel(),
              (self.c * self.members[self.is_bar][:, :, None] + np.arange(self.dim)).ravel(),
              *(at for at, *_ in self.rows if len(at) > 1), *(at for at, _ in self.springs),
              self.warp[self.warp >= 0]]
        return np.unique(np.concatenate(on))

    def reduce(self, cases: Sequence[str]) -> Reduction:
        active = self._active()
        rows = [r for r in self.rows if np.isin(r[0], active).all()]
        if not rows:
            return LinearConstraints(sp.csr_matrix((0, self.n)), np.zeros((0, len(cases)))).eliminate(active)
        C = sp.csr_matrix((np.concatenate([r[1] for r in rows]), np.concatenate([r[0] for r in rows]),
                           np.cumsum([0, *(len(r[0]) for r in rows)])), shape=(len(rows), self.n))
        d = np.array([[r[2].get(k, 0.0) for k in cases] for r in rows])
        return LinearConstraints(C, d, [r[3] for r in rows]).eliminate(active, redundant="drop")

    def fingerprint(self) -> str:
        names, F = self.loads()
        more = {"warping": [self.warp, self.K_warp, self.M_warp]} if len(self.warping) else {}
        return digest({**more, "points": self.X, "members": self.members, "S": self.S, "I": self.I, "EA": self.EA,
                       "bars": self.is_bar, "axes": self.T, "numbers": self.numbers,
                       "conditions": [[r[3], r[0], r[1], r[2]] for r in self.rows], "springs": list(self.springs),
                       "masses": list(self.masses), "cases": names, "F": F})

    def solve(self, method: str = "auto") -> FrameSolution:
        """All load cases (:func:`~toporlogy.fem.structure.static_solution`)."""
        return FrameSolution(self, static_solution(self, method))

    def modes(self, n: int = 6, whole: bool = False) -> tuple[np.ndarray, np.ndarray]:
        """The ``n`` lowest natural frequencies (cycles per time) and the motions (points, c, n) of the points with unit
        modal mass, or of all unknowns (unknowns, n) with ``whole``; rigid motions of a free frame first with frequency
        zero. None is missed: all are computed, or for more than 400 unknowns counted
        (:func:`~toporlogy.solvers.eigen_count.certified_modes`)."""
        if not self.I.any() and not self.masses:
            raise ModelError("no material has a density (rho)")
        red = self.reduce(["load"])
        K, M = (sp.csr_matrix(red.reduce_matrix(A)) for A in (self.stiffness(), self.mass()))
        if K.shape[0] <= 400:
            lam, Z = sla.eigh(K.toarray(), M.toarray())
        else:
            c = certified_modes(K, M, n)
            lam, Z = c.lam, c.Phi
        lam, Z = lam[:n], Z[:, :n]
        lam[:free_motions(self, red).shape[1]] = 0.0
        U = np.asarray(red.T @ Z)
        return np.sqrt(np.maximum(lam, 0.0)) / (2.0 * np.pi), U if whole else U[:len(self.X) * self.c].reshape(
            len(self.X), self.c, -1)


class FrameSolution:
    """Motions of the points, forces of the supports, and everything along the members. ``base``: the
    :class:`~toporlogy.fem.structure.StaticSolution`. ``case``: a name, the first one by default."""

    def __init__(self, frame: Frame, base: StaticSolution) -> None:
        self.frame, self.base, self.cases = frame, base, base.cases
        self._loads = {k: frame._member_loads(k) for k in base.cases}
        self._ends: dict[str, np.ndarray] = {}

    def _name(self, case: str | None) -> str:
        return self.cases[self.base._case(case)]

    def displacement(self, case: str | None = None) -> np.ndarray:
        """(points, dim)"""
        return self.base.values("displacement", case)

    def rotation(self, case: str | None = None) -> np.ndarray:
        """(points, 1 or 3); of a point that only bars meet: zero."""
        return self.base.values("rotation", case)

    def reaction(self, nodes: Any, case: str | None = None, about: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """Force and moment (about a point, default the origin) of the supports and links of these points together, on
        the frame."""
        f = self.frame
        at = (f.c * f._nodes(nodes)[:, None] + np.arange(f.c)).ravel()
        r = np.zeros(f.n)
        r[at] = self.base.conditions[at, self.base._case(case)]
        return resultant(self.base.groups, r, about)

    def ends(self, case: str | None = None) -> np.ndarray:
        """(m, 2c) forces on the ends of the members in local axes."""
        f, k = self.frame, self._name(case)
        if k not in self._ends:
            u = np.einsum("mij,mj->mi", f.turn, self.base.U[:, self.base._case(case)][f.numbers])
            self._ends[k] = np.einsum("mij,mj->mi", f.K_local, u) - self._loads[k]
            w = f.warping
            if len(w):
                v = np.concatenate([u[w], self.base.U[:, self.base._case(case)][f.warp[w]]], axis=1)
                self._ends[k][w] += np.einsum("mij,mj->mi", f.K_warp[:, :12], v) - f._warping_loads(k)[:, :12]
        return self._ends[k]

    def warping(self, member: int, x: Any = None, case: str | None = None) -> np.ndarray:
        """(k, 2) at the distances ``x`` (default 21 places) from the first end: the size f of the warping and the
        bimoment E C_w f′. It makes the normal stress bimoment · ω/C_w, which comes to that of :meth:`stress`, with ω of
        the :class:`~toporlogy.fem.mesh.cross_section.CrossSection`."""
        f, L = self.frame, float(self.frame.L[member])
        s = np.linspace(0.0, L, 21) if x is None else np.atleast_1d(np.asarray(x, float))
        if f.plane or f.warp[member, 0] < 0:
            T = np.zeros(len(s)) if f.plane or f.is_bar[member] else (
                self.forces(member, s, case) @ f.sections[f.section_of[member]]._arms()[3])
            return np.column_stack([T * f.S[member][3, 3] if T.any() else T, np.zeros(len(s))])
        size, change, *_ = self._twisted(member, s, case)
        return np.column_stack([size, f._torsion(member).ECw * change])

    def _twisted(self, member: int, x: np.ndarray, case: str | None) -> tuple[np.ndarray, ...]:
        """f, f′, θ′ and the integral of θ′ from the first end, of a member that warps, and the torque about the shear
        centre. That is a parabola at most, T(x); f″ = κ² (f − T/(G J)) with f known at the two ends."""
        f, own, P = self.frame, self.frame._torsion(member), np.polynomial.polynomial
        L, a, s = own.L, own.a, x / own.L
        ends = self.base.U[:, self.base._case(case)][f.warp[member]]
        T0, T1, T2 = self.forces(member, L * np.array([0.0, 0.5, 1.0]), case) @ f.sections[
            f.section_of[member]]._arms()[3]
        T = np.array([T0, 4.0 * T1 - 3.0 * T0 - T2, 2.0 * (T0 + T2) - 4.0 * T1])
        if a < 0.3:                                                                                       # in rounds
            p: np.ndarray = np.zeros(1, float)
            for _ in range(7):
                q = P.polyint(P.polysub(a * a * p, T * own.mu * L * L / own.ECw), 2)
                p = P.polyadd(q, [ends[0], ends[1] - ends[0] - P.polyval(1.0, q)])
            A = B = 0.0
        else:
            p, e = (T + np.array([2.0 * T[2] / a ** 2, 0.0, 0.0])) / own.GJ, math.exp(-a)
            A, B = np.linalg.solve([[1.0, e], [e, 1.0]], ends - P.polyval([0.0, 1.0], p))
        here, there, last, torque = np.exp(-a * s), np.exp(-a * (1.0 - s)), math.exp(-a), P.polyval(s, T)
        size = P.polyval(s, p) + A * here + B * there
        way = L * (P.polyval(s, P.polyint(p)) + ((A * (1.0 - here) + B * (there - last)) / a if a >= 0.3 else 0.0))
        return (size, (P.polyval(s, P.polyder(p)) + a * (B * there - A * here)) / L, own.soft * torque + own.mu * size,
                own.soft * L * P.polyval(s, P.polyint(T)) + own.mu * way, torque)

    def energies(self, member: int, x: Any = None, case: str | None = None) -> np.ndarray:
        """(k, 5) strain energy per length at the distances ``x`` (default 21 places): of the axial force, the shear
        forces, the twist, the bending moments, and of the warping with its shear."""
        f, s = self.frame, np.linspace(0.0, float(self.frame.L[member]), 21) if x is None else np.atleast_1d(
            np.asarray(x, float))
        if f.plane:
            raise ModelError("a frame in space is needed")
        section, m = f.sections[f.section_of[member]], f.materials[f.material_of[member]]
        q = self.forces(member, s, case)
        if f.is_bar[member]:
            return np.column_stack([q[:, 0] ** 2 / (2.0 * float(m.E) * section.A), np.zeros((len(s), 4))])
        out = np.column_stack([section.energies(q, m), np.zeros(len(s))])
        if f.warp[member, 0] >= 0:
            own, (_, change, rate, _, torque) = f._torsion(member), self._twisted(member, s, case)
            out[:, 2] = 0.5 * own.GJ * rate ** 2
            out[:, 4] = 0.5 * own.ECw * change ** 2 + 0.5 * (torque - own.GJ * rate) ** 2 / own.GJs
        return np.asarray(out)

    def tension(self, case: str | None = None) -> np.ndarray:
        """(m, 2) axial forces at the ends of the members, positive in tension; for
        :meth:`Frame.stiffness_of_tension`."""
        p = self.ends(case)
        return np.stack([-p[:, 0], p[:, self.frame.c]], axis=1)

    def forces(self, member: int, x: Any = None, case: str | None = None) -> np.ndarray:
        """Section forces at the distances ``x`` from the first end (default 21 places): (k, 6) N, V_y, V_z, T, M_y,
        M_z, in the plane (k, 3) N, V, M (module notes)."""
        f, k = self.frame, self._name(case)
        L, c = float(f.L[member]), f.c
        s = np.linspace(0.0, L, 21) if x is None else np.atleast_1d(np.asarray(x, float))
        if s.min() < -1e-9 * L or s.max() > L * (1.0 + 1e-9):
            raise ModelError(f"member {member} is {L:g} long")
        out = np.einsum("kji,j->ki", _carry(L - s, f.plane), self.ends(case)[member, c:])
        for line in f.lines.get(k, []):
            for p, w in zip(*_G[2], strict=True):
                t = s + 0.5 * (L - s) * (1.0 + p)
                load = line.q1[member] + (t / L)[:, None] * (line.q2[member] - line.q1[member])
                out += (0.5 * w * (L - s))[:, None] * np.einsum("kji,kj->ki", _carry(t - s, f.plane), load)
        if f.is_bar[member]:
            out[:, 1:] = 0.0
        return np.asarray(out)

    def along(self, member: int, x: Any = None, case: str | None = None) -> np.ndarray:
        """Displacements and rotations (k, 6 or 3) in global axes at the distances ``x`` (default 21 places)."""
        f, k = self.frame, self._name(case)
        L, c = float(f.L[member]), f.c
        s = np.linspace(0.0, L, 21) if x is None else np.atleast_1d(np.asarray(x, float))
        u = f.turn[member] @ self.base.U[:, self.base._case(case)][f.numbers[member]]
        free = sum((line.free[member] for line in f.lines.get(k, [])), np.zeros(c))
        if f.is_bar[member]:
            d, S = np.zeros((len(s), c)), np.zeros((c, c))
            d[:, 0], S[0, 0] = u[0], 1.0 / f.EA[member]
            d[:, 1:f.dim] = (1.0 - s / L)[:, None] * u[1:f.dim] + (s / L)[:, None] * u[c + 1:c + f.dim]
        else:
            d, S = np.einsum("kij,j->ki", _carry(s, f.plane), u[:c]), f.S[member]
        for p, w in zip(*_G[4], strict=True):
            t = 0.5 * s * (1.0 + p)
            e = self.forces(member, t, case) @ S + free
            d += (0.5 * w * s)[:, None] * np.einsum("kij,kj->ki", _carry(s - t, f.plane), e)
        if not f.plane and f.warp[member, 0] >= 0:                      # instead of T/(G J), whose integral is in d
            sec = f.sections[f.section_of[member]]
            even = np.zeros(len(s))
            for p, w in zip(*_G[4], strict=True):
                T = self.forces(member, 0.5 * s * (1.0 + p), case) @ sec._arms()[3]
                even += 0.5 * w * s * T / f._torsion(member).GJ
            d += np.outer(self._twisted(member, s, case)[3] - even, sec._about_the_shear_centre())
        return np.asarray(d @ f.turn[member, :c, :c])

    def stress(self, member: int, x: Any = None, case: str | None = None, at: Any = None) -> np.ndarray:
        """Normal stress (k, places) at the corners of the section, or at places (y, z)."""
        f = self.frame
        section, q = f.sections[f.section_of[member]], self.forces(member, x, case)
        if f.is_bar[member]:
            return np.asarray(np.repeat(q[:, :1] / section.A, max(1, len(section.corners if at is None else at)), 1))
        if f.plane:
            full = np.zeros((len(q), 6))
            full[:, _PLANE] = q
            q = full
        return section.normal_stress(q, at)

    def torsion_stress(self, member: int, x: Any = None, case: str | None = None) -> np.ndarray:
        """(k,) the largest shear stress in the section from the torque, without the one of the shear forces."""
        f = self.frame
        section = f.sections[f.section_of[member]]
        if f.plane or f.is_bar[member]:
            return np.zeros(len(self.forces(member, x, case)))
        if not section.Wt > 0.0:
            raise ModelError(f"{section.name}: Wt (torque over its largest shear stress) is not known")
        return np.abs(self.forces(member, x, case) @ section._arms()[3]) / section.Wt

    def largest_stress(self, case: str | None = None, places: int = 21) -> tuple[float, int, float]:
        """(largest |σ| at the corners of the sections, member, distance from its first end), looked for at ``places``
        along every member."""
        best = (0.0, 0, 0.0)
        for e in range(len(self.frame.members)):
            x = np.linspace(0.0, float(self.frame.L[e]), places)
            s = np.abs(self.stress(e, x, case)).max(axis=1)
            if s.max() > best[0]:
                best = (float(s.max()), e, float(x[int(np.argmax(s))]))
        return best

    def energy(self, case: str | None = None) -> float:
        """½ uᵀ K u."""
        return self.base.energy(case)
