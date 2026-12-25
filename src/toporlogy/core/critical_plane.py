"""Fatigue under stresses that change in more than one direction: what a material plane sees, criteria on planes and
criteria of invariants.

A history σ(t) at a point, any path, no assumption that the principal axes stand still. On the plane with the normal n
the normal stress is σ_n = nᵀσn and the shear stress a vector τ in the plane, whose tip runs through a closed curve.

**Amplitude of a curve.** The shear amplitude is the radius of the smallest circle around the curve, its middle the mean
shear. For a straight path this is half the range; for a path that turns, half the longest chord can be 13 % less. The
amplitude of the deviator is the radius of the smallest ball in five dimensions, √J₂,a = R/√2 with R in the norm
√(s:s). :func:`smallest_ball` finds both exactly by an active set.

**Criteria** for the endurance limit, each calibrated with the limits f (tension, fully reversed) and t (torsion, fully
reversed), so that both give the index one:

* Findley: max over planes of τ_a + kσ_n,max,  k/√(1+k²) = 2t/f − 1;
* Crossland: √J₂,a + (3t/f − √3) p_max;    Sines: with the mean pressure and the limit f₀ for loads from zero;
* Dang Van: the residual stress that an elastic structure settles into is −(middle of the ball); then the largest
  Tresca shear plus a p(t) at any instant, a = 3(t/f − ½).

With strains (:func:`strain_parameters`): Brown–Miller (γ_a + S Δε_n) and Fatemi–Socie (γ_a(1 + kσ_n,max/σ_y)), the
largest over all planes.

**Limits.** The criteria say whether cracks start under a load that repeats, not when; for lives use an S–N line with
the amplitude of the criterion. They disagree with each other for loads out of phase, and tests are needed to choose.
The plane is found on 1251 directions and refined; that is a search, not a proof. Formulas from memory; none of the
original papers was read.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["EnduranceLimits", "MaterialPlane", "directions", "invariant_amplitudes", "on_plane", "six",
           "smallest_ball", "strain_parameters", "worst_plane"]

_IJ = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))                                        # xx yy zz yz xz xy


def six(stress: Any) -> np.ndarray:
    """(T, 6) from (T, 6) or from plane stress (T, 3) = xx, yy, xy."""
    s = np.atleast_2d(np.asarray(stress, float))
    if s.shape[1] == 6:
        return s
    if s.shape[1] != 3:
        raise ValueError(f"stresses have 6 components, or 3 in plane stress; got {s.shape}")
    out = np.zeros((len(s), 6))
    out[:, [0, 1, 5]] = s
    return out


def _tensor(s: np.ndarray) -> np.ndarray:
    A = np.empty((len(s), 3, 3))
    for v, (i, j) in enumerate(_IJ):
        A[:, i, j] = A[:, j, i] = s[:, v]
    return A


def smallest_ball(points: Any, tol: float = 1e-13) -> tuple[np.ndarray, float]:
    """(centre (d,), radius) of the smallest ball around ``points`` (m, d) in a few dimensions: the centre walks towards
    the hull of the points that hold it until it lies inside (Fischer, Gärtner & Kutz)."""
    P = np.asarray(points, float)
    if P.ndim != 2 or not len(P):
        raise ValueError("points (m, d), at least one, are required")
    size = float(np.abs(P - P[0]).max())
    c = P.mean(axis=0)
    if size == 0.0:
        return P[0].copy(), 0.0
    held = [int(np.argmax(((P - c) ** 2).sum(1)))]
    for _ in range(100 * (P.shape[1] + 2)):
        s = P[held]
        B = (s[1:] - s[0]).T                                                        # the flat through the held points
        x = np.linalg.lstsq(B, c - s[0], rcond=None)[0] if B.size else np.zeros(0)
        d = s[0] + (B @ x if B.size else 0.0) - c
        if np.linalg.norm(d) <= tol * size:
            weight = np.concatenate([[1.0 - x.sum()], x])
            if weight.min() >= -1e-12 or len(held) == 1:
                break
            held.pop(int(np.argmin(weight)))
            continue
        r2, p2 = float(((s[0] - c) ** 2).sum()), ((P - c) ** 2).sum(1)
        along = (s[0] - P) @ d
        along[held] = 0.0
        t = np.full(len(P), np.inf)
        on = along > 1e-15 * size * float(np.linalg.norm(d))
        t[on] = np.maximum(r2 - p2[on], 0.0) / (2.0 * along[on])
        i = int(np.argmin(t))
        if t[i] >= 1.0:
            c = c + d
        else:
            c = c + t[i] * d
            held.append(i)
    return c, float(np.sqrt(((P - c) ** 2).sum(1).max()))


@dataclass(frozen=True)
class MaterialPlane:
    """What the plane with the ``normal`` sees: ``shear`` amplitude (radius of the smallest circle), ``shear_mean``
    (3,), largest normal stress ``normal_max``, its amplitude ``normal_amplitude`` and mean ``normal_mean``."""

    normal: np.ndarray
    shear: float
    shear_mean: np.ndarray
    normal_max: float
    normal_amplitude: float
    normal_mean: float


def _axes(n: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    e = np.eye(3)[int(np.argmin(np.abs(n)))]
    a = np.cross(n, e)
    a = a / np.linalg.norm(a)
    return a, np.cross(n, a)


def on_plane(stress: Any, normal: Any) -> MaterialPlane:
    """:class:`MaterialPlane` for the history ``stress`` (T, 6) or (T, 3)."""
    n = np.asarray(normal, float)
    n = n / np.linalg.norm(n)
    t = _tensor(six(stress)) @ n
    s = t @ n
    a, b = _axes(n)
    c, r = smallest_ball(np.column_stack([t @ a, t @ b]))
    return MaterialPlane(n, r, c[0] * a + c[1] * b, float(s.max()), 0.5 * float(s.max() - s.min()),
                         0.5 * float(s.max() + s.min()))


@lru_cache(maxsize=8)
def directions(level: int = 8) -> np.ndarray:
    """Unit vectors spread over half a sphere (n and −n are one plane): an octahedron, its faces cut into ``level``²
    triangles; (4 ``level``² + …)/2 of them, about 90°/``level`` apart at most."""
    m = int(level)
    if m < 1:
        raise ValueError("level >= 1 is required")
    P = [(i, j, k) for i in range(-m, m + 1) for j in range(-(m - abs(i)), m - abs(i) + 1)
         for k in {m - abs(i) - abs(j), -(m - abs(i) - abs(j))}]
    v = np.array([p for p in P if (p[2], p[1], p[0]) > (0, 0, 0)], float)
    v = np.sin(0.5 * math.pi * v / m)                                                              # more even spacing
    v /= np.linalg.norm(v, axis=1)[:, None]
    v.setflags(write=False)
    return v


def worst_plane(stress: Any, measure: Callable[[MaterialPlane], float], level: int = 25, rounds: int = 45
                ) -> tuple[float, MaterialPlane]:
    """(largest ``measure``, its plane) over all planes: search over :func:`directions`, then refinement of the best few
    by smaller and smaller steps."""
    s = six(stress)

    def at(n: np.ndarray) -> tuple[float, MaterialPlane]:
        p = on_plane(s, n)
        return float(measure(p)), p
    first = [(*at(n), n) for n in directions(level)]
    first.sort(key=lambda v: -v[0])
    seeds: list[np.ndarray] = []
    for _, _, n in first:
        if all(abs(float(n @ m)) < math.cos(math.radians(12.0)) for m in seeds):
            seeds.append(n)
        if len(seeds) == 4:
            break
    top = first[0][:2]
    for n in seeds:
        here, step = at(n), 2.0 / level
        for _ in range(rounds):
            a, b = _axes(here[1].normal)
            tries = [at(here[1].normal + step * (math.cos(q) * a + math.sin(q) * b))
                     for q in np.arange(8) * math.pi / 4]
            best = max(tries, key=lambda v: v[0])
            if best[0] > here[0]:
                here = best
            else:
                step *= 0.5
        top = max(top, here, key=lambda v: v[0])
    return top


def _deviator(s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(coordinates (T, 5) of the deviator with |x|² = s:s, hydrostatic stress p (T,))."""
    p = s[:, :3].mean(axis=1)
    d = s[:, :3] - p[:, None]
    x = np.column_stack([(d[:, 0] - d[:, 1]) / math.sqrt(2.0), d[:, 2] * math.sqrt(1.5),
                         *(math.sqrt(2.0) * s[:, 3:].T)])
    return x, p


def invariant_amplitudes(stress: Any) -> tuple[float, float, float]:
    """(√J₂,a of the smallest ball around the path of the deviator, largest hydrostatic stress, its mean)."""
    x, p = _deviator(six(stress))
    return smallest_ball(x)[1] / math.sqrt(2.0), float(p.max()), 0.5 * float(p.max() + p.min())


@dataclass(frozen=True)
class EnduranceLimits:
    """Amplitudes at the endurance limit (or at a given life): ``tension`` f and ``torsion`` t, fully reversed;
    ``repeated``: amplitude f₀ in tension from zero, for Sines. Every method returns an index: 1 at the limit."""

    tension: float
    torsion: float
    repeated: float | None = None

    def __post_init__(self) -> None:
        if not (self.tension > 0.0 and self.torsion > 0.0):
            raise ValueError("limits > 0 are required")

    @cite("findley_1959", note="shear amplitude and largest normal stress on the critical plane; from memory")
    def findley(self, stress: Any) -> tuple[float, MaterialPlane]:
        """(index, critical plane). Needs ½ < t/f < 1."""
        c = 2.0 * self.torsion / self.tension - 1.0
        if not 0.0 <= c < 1.0:
            raise ValueError(f"Findley's criterion needs 1/2 <= t/f < 1, got {self.torsion / self.tension:.3f}")
        k = c / math.sqrt(1.0 - c * c)
        v, p = worst_plane(stress, lambda q: q.shear + k * q.normal_max)
        return v / (self.torsion * math.sqrt(1.0 + k * k)), p

    @cite("crossland_1956", note="amplitude of √J₂ and largest hydrostatic stress; from memory")
    def crossland(self, stress: Any) -> float:
        a, top, _ = invariant_amplitudes(stress)
        return (a + (3.0 * self.torsion / self.tension - math.sqrt(3.0)) * top) / self.torsion

    @cite("sines_1959", note="amplitude of √J₂ and mean hydrostatic stress; from memory")
    def sines(self, stress: Any) -> float:
        """Index with the mean hydrostatic stress; needs the limit f₀. In fully reversed tension it says √J₂,a/t."""
        if self.repeated is None:
            raise ValueError("Sines' criterion needs the limit for tension from zero (repeated)")
        a, _, mean = invariant_amplitudes(stress)
        return (a + (3.0 * self.torsion / self.repeated - math.sqrt(3.0)) * mean) / self.torsion

    @cite("dang_van_1993", note="stress of the grain after elastic shakedown; from memory")
    def dang_van(self, stress: Any) -> float:
        s = six(stress)
        x, p = _deviator(s)
        c, _ = smallest_ball(x)
        y = x - c
        d = np.zeros_like(s)                                                              # back from the coordinates
        d[:, 2] = y[:, 1] / math.sqrt(1.5)
        d[:, 0], d[:, 1] = -0.5 * d[:, 2] + y[:, 0] / math.sqrt(2.0), -0.5 * d[:, 2] - y[:, 0] / math.sqrt(2.0)
        d[:, 3:] = y[:, 2:] / math.sqrt(2.0)
        w = np.linalg.eigvalsh(_tensor(d))
        tresca = 0.5 * (w[:, 2] - w[:, 0])
        return float((tresca + 3.0 * (self.torsion / self.tension - 0.5) * p).max()) / self.torsion


@cite("brown_miller_1973", note="shear and normal strain on the critical plane; from memory")
@cite("fatemi_socie_1988", note="shear strain and largest normal stress on the critical plane; from memory")
def strain_parameters(strain: Any, stress: Any, yield_stress: float, S: float = 1.0, k: float = 1.0
                      ) -> tuple[float, float]:
    """(Brown–Miller γ_a + S Δε_n, Fatemi–Socie γ_a(1 + kσ_n,max/σ_y)), each the largest over its planes. ``strain``
    (T, 6) with engineering shears yz, xz, xy; ``stress`` alike, same instants."""
    e, s = np.array(np.atleast_2d(np.asarray(strain, float))), six(stress)
    if e.shape != s.shape or e.shape[1] != 6:
        raise ValueError(f"strain (T, 6) for the instants of the stress is required, got {e.shape} and {s.shape}")
    e[:, 3:] *= 0.5                                                           # tensor components; γ is twice the shear

    def fatemi(p: MaterialPlane) -> float:
        n = p.normal
        return 2.0 * p.shear * (1.0 + k * max(float(((_tensor(s) @ n) @ n).max()), 0.0) / yield_stress)
    bm = worst_plane(e, lambda p: 2.0 * p.shear + S * 2.0 * p.normal_amplitude)[0]
    return bm, worst_plane(e, fatemi)[0]
