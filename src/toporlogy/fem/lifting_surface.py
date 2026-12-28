"""Thin wings in a stream: lift, how it is spread, induced drag, and the same for a wing that swings.

**Steady.** The wing is a flat surface near z = 0, cut into panels with sides along the stream (x). Each panel carries a
horseshoe vortex: along its line at a quarter of the chord, and from both ends of it to infinity behind the wing. In the
middle of the line at three quarters the flow has to follow the surface. For a stream at the Mach number M < 1 lengths
along x are divided by β = √(1 − M²) (Prandtl and Glauert); the lift of a vortex stays ρUΓ.

**Swinging.** A pressure doublet that oscillates with ω at the distance (x₀, y₀) in front of a point makes the
normalwash w/U = Δc_p dA/(8π) · K there. From p = −ρ(∂φ/∂t + U ∂φ/∂x) and the pressure of a source in a moving stream
follows for points in the plane, with r = |y₀|, R = √(x₀² + β²r²), k₁ = ωr/U, u₁ = (MR − x₀)/(β²r),

    K = e^{−iωx₀/U}/r² · [ ∫_{u₁}^∞ e^{−ik₁u}(1 + u²)^{−3/2} du + M r e^{−ik₁u₁}/(R√(1 + u₁²)) ] .

For ω = 0 this is (1 + x₀/R)/r², the horseshoe of zero width: the air goes up beside it, and the finite part of the
integral over the line in front of a point is negative. In the doublet lattice the pressure of a panel stands on
its quarter line. The steady part of the integral along the line is taken from the horseshoe, exactly. The rest is a
smooth function over (y − η)²; it is put through eight points of the line by a polynomial, whose finite part is known in
closed form by Legendre functions of the second kind (:func:`_line_weights`). The integral in K is reduced to one with
1 − u/√(1 + u²), for which a sum of exponentials is fitted once; its error is below 2 · 10⁻⁶ (:func:`_decays`).

**What comes out.** Pressure coefficients of the panels for any normalwash (:meth:`LiftingSurface.pressures`), lift and
moment, the lift along the span, and the induced drag from the wake far behind (Trefftz), for which the circulation of
the strips is put into a sine series over the span. ``mirror``: 1, the other half
of the wing does the same; −1, the opposite; 0, there is none.

Thin surface, small angles, no thickness, no separation, no shock waves, no drag of friction. Surfaces lie in one
plane, and their strips have to be in line where one stands behind the other. Checks:
``docs/foundations/prereg/FD_E03_wings.md``.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from functools import cache
from typing import Any

import numpy as np
import scipy.linalg as sla

from toporlogy.references import cite

__all__ = ["LiftingSurface", "WingLoads"]

_POINTS = 8                                                                 # of the polynomial along a line of doublets


@cache
def _decays() -> tuple[np.ndarray, np.ndarray]:
    """a_n and b_n with 1 − u/√(1 + u²) ≈ Σ a_n e^{−b_n u} for u ≥ 0."""
    b = np.geomspace(1.5e-3, 12.0, 34)
    u = np.concatenate([[0.0], np.geomspace(1e-4, 2e4, 3000)])
    f = 1.0 / (np.sqrt(1.0 + u * u) * (np.sqrt(1.0 + u * u) + u))
    size = 1.0 / (1e-3 + f)                                                 # the tail counts, too: it is long
    a, *_ = np.linalg.lstsq(np.exp(-np.outer(u, b)) * size[:, None], f * size, rcond=1e-13)
    return a, b


def _tail(u: np.ndarray, k: np.ndarray) -> np.ndarray:
    """∫_u^∞ e^{−ikt} (1 + t²)^{−3/2} dt for any real u and k ≥ 0."""
    a, b = _decays()
    v = np.abs(u)
    s = np.sqrt(1.0 + v * v)
    J = np.zeros(np.broadcast(u, k).shape, complex)
    start = np.zeros(np.shape(J))
    for an, bn in zip(a, b, strict=True):
        q = 1.0 / (bn + 1j * k)
        J += an * np.exp(-bn * v) * q
        start += an * (k * q.imag)                                                                    # Re(ik · −q)
    right = np.exp(-1j * k * v) * (1.0 / (s * (s + v)) - 1j * k * J)                                   # for u = |u|
    whole = 2.0 * (1.0 + start)                                                  # over the line: 2 Re of it from zero
    return np.asarray(np.where(u >= 0.0, right, whole - np.conj(right)))


def _numerator(x0: np.ndarray, r: np.ndarray, w: float, M: float) -> np.ndarray:
    """r² K at the distance (x0, r > 0) for ω/U = ``w``."""
    beta2 = 1.0 - M * M
    R = np.sqrt(x0 * x0 + beta2 * r * r)
    u1, k1 = (M * R - x0) / (beta2 * r), w * r
    end = M * r / (R * np.sqrt(1.0 + u1 * u1))
    if w == 0.0:
        root = np.sqrt(1.0 + u1 * u1)
        return np.asarray(np.where(u1 >= 0.0, 1.0 / (root * (root + np.abs(u1))), 1.0 - u1 / root) + end)
    return np.asarray(np.exp(-1j * w * x0) * (_tail(u1, k1) + end * np.exp(-1j * k1 * u1)))


@cache
def _gauss() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    t, g = np.polynomial.legendre.leggauss(_POINTS)
    P = np.polynomial.legendre.legvander(t, _POINTS - 1)
    return t, g, (P * (2.0 * np.arange(_POINTS) + 1.0) / 2.0 * g[:, None])


def _line_weights(x: np.ndarray) -> np.ndarray:
    """W (len(x), points) with ∫₋₁¹ F(t)/(x − t)² dt = Σ W F(t_m), as a finite part for |x| < 1: exact for polynomials
    F through the points. From ∫ P_n(t)/(x − t) dt = 2 Q_n(x)."""
    _, _, C = _gauss()
    far = np.abs(x) > 1.25                             # the recurrence for Q_n loses digits there; quadrature does not
    W = np.empty((len(x), _POINTS))
    T, G = np.polynomial.legendre.leggauss(32)
    W[far] = (G / (x[far, None] - T) ** 2) @ np.polynomial.legendre.legvander(T, _POINTS - 1) @ C.T
    z = x[~far]
    Q = np.empty((len(z), _POINTS))
    Q[:, 0] = 0.5 * np.log(np.abs((1.0 + z) / (1.0 - z)))
    Q[:, 1] = z * Q[:, 0] - 1.0
    for n in range(1, _POINTS - 1):
        Q[:, n + 1] = ((2 * n + 1) * z * Q[:, n] - n * Q[:, n - 1]) / (n + 1)
    dQ = np.empty_like(Q)
    dQ[:, 0] = 1.0 / (1.0 - z * z)
    for n in range(1, _POINTS):
        dQ[:, n] = n * (z * Q[:, n] - Q[:, n - 1]) / (z * z - 1.0)
    W[~far] = -2.0 * dQ @ C.T
    return W


@dataclass(frozen=True, eq=False)
class WingLoads:
    """For the pressure coefficients ``cp`` (panels,): ``lift`` and pitching ``moment`` about the y axis (nose up) over
    the dynamic pressure, of all panels there are (one half with ``mirror``); ``y`` and ``width`` of the strips,
    ``cl_chord``: lift per span over the dynamic pressure; ``induced_drag`` over the dynamic pressure (steady only)."""

    cp: np.ndarray
    lift: complex
    moment: complex
    y: np.ndarray
    width: np.ndarray
    cl_chord: np.ndarray
    induced_drag: float


@cite("albano_rodden_1969", note="the lattice of doublets with the steady part from horseshoes; the kernel is derived "
      "in the module notes, the integral along the line is another one")
@dataclass(frozen=True, eq=False)
class LiftingSurface:
    """Panels between the lines ``y1`` < ``y2``, whose front edge goes from ``x1`` to ``x2`` with the chords ``c1`` and
    ``c2`` (panels,); ``strip``: number of the strip that a panel is in. ``mirror`` about y = 0 (module notes)."""

    y1: np.ndarray
    y2: np.ndarray
    x1: np.ndarray
    x2: np.ndarray
    c1: np.ndarray
    c2: np.ndarray
    strip: np.ndarray
    mirror: int = 1
    _kept: dict[Any, Any] = field(default_factory=dict, repr=False)

    def __post_init__(self) -> None:
        if self.mirror not in (-1, 0, 1):
            raise ValueError("mirror: 1, −1 or 0")
        if not ((self.y2 > self.y1).all() and (self.c1 >= 0.0).all() and (self.c2 >= 0.0).all()
                and (self.c1 + self.c2 > 0.0).all()):
            raise ValueError("a panel needs y2 > y1 and a chord")
        if self.mirror and (self.y1 < -1e-12 * self.y2.max()).any():
            raise ValueError("with a mirror the panels lie on the side y >= 0")
        edge, mid = np.unique(np.concatenate([self.y1, self.y2])), 0.5 * (self.y1 + self.y2)
        if (np.abs(np.subtract.outer(mid, edge)) < 1e-3 * (self.y2 - self.y1)[:, None]).any():
            raise ValueError("the edge of one strip runs through the middle of another one: the strips of all surfaces "
                             "have to be in line")

    @staticmethod
    def wing(sections: Sequence[Sequence[float]], chordwise: int, spanwise: int | Sequence[int],
             spacing: str = "even", mirror: int = 1) -> LiftingSurface:
        """Trapezoids between ``sections`` (y, x of the front edge, chord) with growing y. ``spanwise``: number of
        strips of all or of each trapezoid; ``spacing`` of the strips: even, or cosine (finer at both ends of the
        whole)."""
        S = np.asarray(sections, float)
        if S.ndim != 2 or S.shape[1] != 3 or len(S) < 2 or (np.diff(S[:, 0]) <= 0.0).any():
            raise ValueError("wing: at least two sections (y, x, chord) with growing y are required")
        if spacing not in ("even", "cosine"):
            raise ValueError("spacing: even or cosine")
        y0, y3 = S[0, 0], S[-1, 0]
        if isinstance(spanwise, int):
            share = np.diff(S[:, 0]) / (y3 - y0) * spanwise
            each = np.maximum(1, np.round(share).astype(int))
        else:
            each = np.asarray(spanwise, int)
        if len(each) != len(S) - 1 or (each < 1).any() or chordwise < 1:
            raise ValueError("wing: a number of strips >= 1 for every trapezoid, and of panels along the chord")
        edges = [S[0, 0]]
        for i, n in enumerate(each):
            edges += list(np.linspace(S[i, 0], S[i + 1, 0], n + 1)[1:])
        y = np.array(edges)
        if spacing == "cosine":
            if len(S) > 2:
                raise ValueError("spacing: cosine is for one trapezoid")
            q = np.linspace(0.0, np.pi if not mirror else 0.5 * np.pi, len(y))
            y = y0 + (y3 - y0) * (0.5 * (1.0 - np.cos(q)) if not mirror else np.sin(q))
        x, c = np.interp(y, S[:, 0], S[:, 1]), np.interp(y, S[:, 0], S[:, 2])
        both = np.meshgrid(np.arange(len(y) - 1), np.arange(chordwise), indexing="ij")
        t, j = np.asarray(both[0].ravel()), np.asarray(both[1].ravel()) / chordwise
        return LiftingSurface(y[t], y[t + 1], x[t] + c[t] * j, x[t + 1] + c[t + 1] * j, c[t] / chordwise,
                              c[t + 1] / chordwise, t, mirror)

    @staticmethod
    def together(*parts: LiftingSurface) -> LiftingSurface:
        """Several surfaces in the plane as one."""
        first = np.cumsum([0, *(p.strip.max() + 1 for p in parts)])
        if len({p.mirror for p in parts}) > 1:
            raise ValueError("together: all surfaces need the same mirror")

        def all_(name: str) -> np.ndarray:
            return np.concatenate([getattr(p, name) for p in parts])
        return LiftingSurface(all_("y1"), all_("y2"), all_("x1"), all_("x2"), all_("c1"), all_("c2"),
                              np.concatenate([p.strip + k for p, k in zip(parts, first, strict=False)]),
                              parts[0].mirror)

    # ------------------------------------------------------------------ geometry
    def __len__(self) -> int:
        return len(self.y1)

    @property
    def y(self) -> np.ndarray:
        """Middle of every panel along the span."""
        return np.asarray(0.5 * (self.y1 + self.y2))

    @property
    def chord(self) -> np.ndarray:
        return np.asarray(0.5 * (self.c1 + self.c2))

    @property
    def area(self) -> np.ndarray:
        return np.asarray(self.chord * (self.y2 - self.y1))

    def points(self, at: float) -> np.ndarray:
        """(panels, 3) places in the middle of the span at the part ``at`` of the chord: 1/4 where the lift acts, 3/4
        where the flow follows the surface."""
        return np.column_stack([0.5 * (self.x1 + self.x2) + at * self.chord, self.y, np.zeros(len(self))])

    # ------------------------------------------------------------------ influence
    def _horseshoes(self, M: float, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Normal speed at (x, y) from horseshoes of the circulation 1, without the mirror."""
        beta = math.sqrt(1.0 - M * M)
        ax, bx = (self.x1 + 0.25 * self.c1) / beta, (self.x2 + 0.25 * self.c2) / beta
        px, py = x[:, None] / beta, y[:, None]
        x1, y1, x2, y2 = px - ax, py - self.y1, px - bx, py - self.y2
        R1, R2 = np.hypot(x1, y1), np.hypot(x2, y2)
        cross = x1 * y2 - x2 * y1
        lx, ly = bx - ax, self.y2 - self.y1
        size = np.hypot(lx, ly)
        with np.errstate(divide="ignore", invalid="ignore"):
            bound = np.where(np.abs(cross) > 1e-12 * size * np.maximum(R1, R2),
                             ((lx * x1 + ly * y1) / R1 - (lx * x2 + ly * y2) / R2) / cross, 0.0)
        # legs along x: from infinity to the first end, and back from the second one
        return np.asarray((bound - (1.0 + x1 / R1) / y1 + (1.0 + x2 / R2) / y2) / (4.0 * math.pi))

    def _increment(self, w: float, M: float, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """What swinging with ω/U = ``w`` adds to the normalwash of Δc_p = 1, without the mirror."""
        t, _, _ = _gauss()
        e, mid = 0.5 * (self.y2 - self.y1), self.y
        ax, bx = self.x1 + 0.25 * self.c1, self.x2 + 0.25 * self.c2
        out = np.zeros((len(x), len(self)), complex)
        strips, which = np.unique(np.column_stack([mid, e]), axis=0, return_inverse=True)
        which = np.asarray(which).reshape(-1)
        W = np.stack([_line_weights((y - m) / h) for m, h in strips], axis=1)                    # (points, strips, m)
        for m, tm in enumerate(t):
            x0 = x[:, None] - (0.5 * (ax + bx) + 0.5 * (bx - ax) * tm)
            r = np.abs(y[:, None] - (mid + e * tm))
            out += W[:, which, m] * (_numerator(x0, r, w, M) - _numerator(x0, r, 0.0, M))
        return np.asarray(out * self.chord / (8.0 * math.pi * e))

    def normalwash(self, k: float = 0.0, M: float = 0.0, x: np.ndarray | None = None, y: np.ndarray | None = None
                   ) -> np.ndarray:
        """w/U at the points (x, y), default where the flow follows the surface, for Δc_p = 1 on each panel; ``k``: ω/U
        [1/length] (:attr:`Aeroelastic.b` times this is the reduced frequency)."""
        if not 0.0 <= M < 1.0:
            raise ValueError("0 <= M < 1 is required")
        P = self.points(0.75)
        px, py = P[:, 0] if x is None else np.asarray(x, float), P[:, 1] if y is None else np.asarray(y, float)
        D = 0.5 * self.chord * self._horseshoes(M, px, py) + (self._increment(k, M, px, py) if k else 0.0)
        if self.mirror:
            D = D + self.mirror * (0.5 * self.chord * self._horseshoes(M, px, -py) + (
                self._increment(k, M, px, -py) if k else 0.0))
        return np.asarray(D)

    def pressures(self, wash: Any, k: float = 0.0, M: float = 0.0) -> np.ndarray:
        """Δc_p (panels, …) for the upward ``wash`` w/U (panels, …) where the flow follows the surface: the slope of the
        surface ∂z/∂x plus ik z."""
        key = (float(k), float(M))
        if key not in self._kept:
            if len(self._kept) >= 64:
                self._kept.clear()
            self._kept[key] = sla.lu_factor(self.normalwash(k, M))
        return np.asarray(sla.lu_solve(self._kept[key], np.asarray(wash)))

    # ------------------------------------------------------------------ results
    def loads(self, cp: np.ndarray, about: float = 0.0) -> WingLoads:
        """Lift, moment about the line x = ``about``, lift along the span and induced drag."""
        L = np.asarray(cp) * self.area
        n = int(self.strip.max()) + 1
        first = np.unique(self.strip, return_index=True)[1]
        y, width = self.y[first], (self.y2 - self.y1)[first]
        run = np.zeros(n, L.dtype)
        np.add.at(run, self.strip, L)
        run = run / width
        drag = math.nan if np.iscomplexobj(L) else self._trefftz(self.y1[first], self.y2[first], 0.5 * run)
        return WingLoads(np.asarray(cp), L.sum(), -((self.points(0.25)[:, 0] - about) * L).sum(), y, width, run, drag)

    def _trefftz(self, a: np.ndarray, b: np.ndarray, G: np.ndarray) -> float:
        """Induced drag over the dynamic pressure for the circulation ``G`` (over U) of strips from a to b, all that
        stand one behind the other added: with G = Σ A_n sin nθ, y = s cos θ, it is π/4 Σ n A_n², for one half π/8."""
        y, first, same = np.unique(np.round(0.5 * (a + b) / b.max(), 9), return_index=True, return_inverse=True)
        total = np.bincount(np.asarray(same).reshape(-1), G)
        width = (b - a)[first]
        lo, hi = (-b.max() if self.mirror else a.min()), b.max()
        t = np.arccos(np.clip((y * hi - 0.5 * (lo + hi)) / (0.5 * (hi - lo)), -1.0, 1.0))
        m = max(1, (len(y) + 1) // 2)
        n = {1: 2 * np.arange(m) + 1, -1: 2 * np.arange(m) + 2, 0: np.arange(m) + 1}[self.mirror]
        root = np.sqrt(width)
        A, *_ = np.linalg.lstsq(np.sin(np.outer(t, n)) * root[:, None], total * root, rcond=None)
        return float((0.125 if self.mirror else 0.25) * math.pi * np.sum(n * A * A))

    def flat(self, alpha: float, M: float = 0.0, about: float = 0.0) -> WingLoads:
        """The rigid flat wing at the angle ``alpha`` [rad]."""
        return self.loads(self.pressures(np.full(len(self), -float(alpha)), 0.0, M), about)
