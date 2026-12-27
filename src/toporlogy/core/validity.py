"""Where a material law stops being valid (``docs/foundations/prereg/SB2_validity.md``).

A constructor refuses parameters for which the formulas make no sense. Between that and "always valid" lies a wide
field:

* :func:`limits_of` lists what is known of a law and its parameters: conditions that hold up to a stated deformation
  (``bounded``), properties without a known sufficient condition (``not proven``) and parameters that are possible but
  rare (``unusual``). Constructors turn the entries marked ``warn`` into a :class:`ValidityWarning`; none of them stops
  a calculation.
* :func:`effective_ranges` and :func:`excess` compare a calculated state with ranges of rotation, strain, stretch,
  volume, rate, stress, temperature and time, from the law or from a material card.
  :class:`~toporlogy.fem.mesh.history.HistoryProblem` does it after every step.

**Strong ellipticity** of the finite-strain laws: the acoustic tensor Q_ik(N) = A_iJkL N_J N_L, A = ∂P/∂F, has to be
positive definite for every direction N. Where it is not, short waves cannot travel and a mesh refines a shear band
without end. :func:`ellipticity_range` follows standard deformations and returns the first stretch without it.
Polyconvexity is sufficient for all deformations. In the decoupled form of :mod:`toporlogy.core.hyperelastic` a term of
the Ogden energy in the isochoric stretches, Σ λ̄_j^α = Σ λ_j^α / J^(α/3), is polyconvex for

    α ≥ 3/2   or   α ≤ −3:

(x, ζ) ↦ x^p / ζ^a is convex for x, ζ > 0 exactly if p ≥ a + 1 (from its second derivatives); with λ_j and J: p = α,
a = α/3; for α < 0 with the products λ_j λ_k and J: p = −α, a = −2α/3. Between these values the term alone loses
rank-one convexity when one stretch t grows and the other two are held: it contains t^(2α/3), or t^(−α/3) for α < 0,
which is not convex. A stiff volumetric energy moves the loss far out but does not remove it. The better known condition
|α| ≥ 1 (Ball 1977) belongs to incompressible energies, without the factor J^(−α/3); an exponent below 1 fails that one
too. The second invariant is the case α = −2: Ī₂ − 3 is not polyconvex, Ī₂^(3/2) is (Hartmann and Neff 2003, Lemmas 2.2
and 2.4), so C01 > 0 of the Mooney–Rivlin law has no guarantee either. The volumetric energy ½κ (ln J)² is convex only
up to J = e (ibid., Table 4).

**Chain length** of the Arruda–Boyce law: the chain stretch λ_c = √(Ī₁/3) has to stay below √N, where a chain of N
segments is straight; :func:`series_limit` gives the smaller stretch up to which the five-term series follows the
inverse Langevin function.

**Rotation** in small-strain laws: they leave out the strain ½ Hᵀ H. For a rotation by θ this is θ²/2 in the plane of
the rotation, and the law answers with a von Mises stress G θ². :func:`rotation_limit` is the angle at which that
reaches a given share of the yield stress (default 1 %; 0.4° for a metal). The share is a choice, not a law of nature.
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any

import numpy as np

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import ConstitutiveFailure, Kinematics, MaterialRequest, TimeStep
from toporlogy.core.linear_elastic import fibonacci_sphere
from toporlogy.references import cite

__all__ = ["DEFAULT_ROTATION", "DEFAULT_STRAIN", "DEFORMATIONS", "QUANTITIES", "EllipticityRange", "Excess", "Limit",
           "SmallStrainWarning", "ValidityWarning", "effective_ranges", "ellipticity_margin", "ellipticity_range",
           "excess", "finite_acoustic_tensor", "inverse_langevin", "limits_of", "ogden_term_polyconvex",
           "point_values", "rotation_limit", "series_limit", "warn_unusual"]

DEFAULT_ROTATION = math.radians(0.4)
"""Largest rotation of a small-strain analysis when the law has no strength to compare with [rad]."""
DEFAULT_STRAIN = 0.05
"""Largest strain of a small-strain analysis: stresses per original and per current area differ by about as much."""


class ValidityWarning(UserWarning):
    """Parameters that are possible but rare, or a state outside the range of a material law."""


class SmallStrainWarning(ValidityWarning):
    """A small-strain law was used in a body that turns or strains by more than its limit."""


@dataclass(frozen=True)
class Limit:
    """One condition: ``kind`` bounded | not proven | unusual, ``what`` it is about, ``detail``, the ``source`` of the
    condition, numbers in ``bounds`` (stretch, angle in degrees, …). ``warn``: said at construction."""

    kind: str
    what: str
    detail: str
    source: str
    bounds: Mapping[str, float] = field(default_factory=dict)
    warn: bool = False


@dataclass(frozen=True)
class EllipticityRange:
    """One deformation followed from the unloaded state: ``lost_at`` the first stretch (or shear) without strong
    ellipticity, None when it holds up to ``checked_to``; ``refused_at`` where the law itself gives up or its numbers
    leave the range in which rounding allows an answer."""

    lost_at: float | None
    refused_at: float | None
    checked_to: float


# ------------------------------------------------------------------------------------------------------ ellipticity
def _moduli(model: Any, F: np.ndarray) -> np.ndarray:
    """A_iJkL = ∂P_iJ/∂F_kL (n, 3, 3, 3, 3) = δ_ik S_JL + F_iM ℂ_MJNL F_kN of the unused law at F (n, 3, 3)."""
    n = len(F)
    step = TimeStep(0.0, 0.0) if model.state_fields else None
    with np.errstate(over="ignore", invalid="ignore"):
        r = model.evaluate(Kinematics(F - np.eye(3), "finite"), None, model.initial_state(n),
                           MaterialRequest(step=step))
    if not (np.isfinite(r.stress).all() and np.isfinite(r.tangent).all()):               # an exponential law, far out
        raise ArithmeticError("the law gives a stress or a tangent that is not finite")
    S, C = T.voigt_to_stress(r.stress), T.stiffness_to_tensor(r.tangent)
    X = (F @ C.reshape(n, 3, 27)).reshape(n, 3, 3, 3, 3)                                 # F_iM ℂ_MJNL
    A: np.ndarray = np.einsum("nkN,niJNL->niJkL", F, X)
    for i in range(3):
        A[:, i, :, i, :] += S
    return A


def _acoustic(A: np.ndarray, N: np.ndarray) -> np.ndarray:
    """Q_ik (n, m, 3, 3) of the moduli A (n, 3, 3, 3, 3) for directions N (m, 3), or (n, m, 3) of each state."""
    n = len(A)
    B = A.transpose(0, 1, 3, 2, 4).reshape(n, 9, 9)                                       # (n, ik, JL)
    NN = (N[..., :, None] * N[..., None, :]).reshape(*N.shape[:-1], 9)
    return np.asarray(np.swapaxes(B @ np.swapaxes(NN, -1, -2), 1, 2).reshape(n, N.shape[-2], 3, 3))


def finite_acoustic_tensor(model: Any, F: np.ndarray, N: np.ndarray) -> np.ndarray:
    """Q_ik = A_iJkL N_J N_L (n, m, 3, 3) of a finite-strain law at the deformation gradients ``F`` (n, 3, 3) for the
    unit vectors ``N`` (m, 3) in the undeformed body. A law with history answers from its unused state in a step of zero
    duration."""
    if model.kinematics != "finite":
        raise ValueError("finite_acoustic_tensor: a finite-strain law is needed")
    return _acoustic(_moduli(model, np.asarray(F, float).reshape(-1, 3, 3)), np.asarray(N, float).reshape(-1, 3))


def _smallest(A: np.ndarray, directions: int, rounds: int = 9) -> tuple[np.ndarray, np.ndarray]:
    """Smallest eigenvalue (n,) of the acoustic tensor over all directions: a sample of the half sphere, then ``rounds``
    of 25 directions around the best one, each round 2.5 times closer. And the largest one of the sample."""
    def eigenvalues(N: np.ndarray) -> np.ndarray:
        Q = _acoustic(A, N)
        return np.asarray(np.linalg.eigvalsh(0.5 * (Q + np.swapaxes(Q, 2, 3))))
    N0 = fibonacci_sphere(2 * directions)[:directions]                                      # Q(−N) = Q(N)
    w = eigenvalues(N0)
    v = w[:, :, 0]
    at = v.argmin(axis=1)
    best, n = N0[at], np.arange(len(A))
    grid = np.array([(a, b) for a in (-1.0, -0.5, 0.0, 0.5, 1.0) for b in (-1.0, -0.5, 0.0, 0.5, 1.0)])
    radius = 2.0 * math.sqrt(2.0 * math.pi / directions)
    out = v[n, at]
    for _ in range(rounds):
        side = np.where(np.abs(best[:, :1]) < 0.6, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
        t1 = np.cross(best, side)
        t1 /= np.linalg.norm(t1, axis=1, keepdims=True)
        t2 = np.cross(best, t1)
        N = best[:, None] + radius * (grid[None, :, :1] * t1[:, None] + grid[None, :, 1:] * t2[:, None])
        N /= np.linalg.norm(N, axis=2, keepdims=True)
        v = eigenvalues(N)[:, :, 0]
        at = v.argmin(axis=1)
        best, out = N[n, at], np.minimum(out, v[n, at])
        radius /= 2.5
    return np.asarray(out), np.asarray(w[:, :, 2].max(axis=1))


def ellipticity_margin(model: Any, F: np.ndarray, directions: int = 400) -> np.ndarray:
    """Smallest eigenvalue (n,) of the acoustic tensor over all directions, divided by the same number of the
    undeformed law. Positive: strongly elliptic, as far as a search over directions can tell. NaN where the sign is lost
    in rounding, that is below 1e-12 of the largest eigenvalue."""
    if model.kinematics != "finite":
        raise ValueError("ellipticity_margin: a finite-strain law is needed")
    A = _moduli(model, np.concatenate([np.eye(3)[None], np.asarray(F, float).reshape(-1, 3, 3)]))
    v, largest = _smallest(A, directions)
    return np.asarray(np.where(np.abs(v) > 1e-12 * largest, v / v[0], np.nan)[1:])


def _diag(a: float, b: float, c: float) -> np.ndarray:
    return np.diag([a, b, c]).astype(float)


#: name → (deformation gradient at a stretch or shear x, value of the unloaded state, end of the range)
DEFORMATIONS: Mapping[str, tuple[Callable[[float], np.ndarray], float, float]] = {
    "isochoric tension": (lambda x: _diag(x, x ** -0.5, x ** -0.5), 1.0, 8.0),
    "isochoric compression": (lambda x: _diag(x, x ** -0.5, x ** -0.5), 1.0, 0.1),
    "isochoric plane strain": (lambda x: _diag(x, 1.0 / x, 1.0), 1.0, 8.0),
    "simple shear": (lambda x: np.array([[1.0, x, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]), 0.0, 6.0),
    "uniaxial strain, compression": (lambda x: _diag(x, 1.0, 1.0), 1.0, 0.1),
    "uniform expansion": (lambda x: _diag(x, x, x), 1.0, 2.0),
    "uniform compression": (lambda x: _diag(x, x, x), 1.0, 0.1)}


def ellipticity_range(model: Any, names: tuple[str, ...] | None = None, points: int = 160,
                      directions: int = 400) -> dict[str, EllipticityRange]:
    """Strong ellipticity along the deformations ``names`` of :data:`DEFORMATIONS` (default: all): ``points`` states in
    equal steps of the logarithm (of the shear itself), the first loss then narrowed down to 1e-6 of its value."""
    out = {}
    for name in DEFORMATIONS if names is None else names:
        make, start, end = DEFORMATIONS[name]
        xs = np.linspace(start, end, points + 1) if start == 0.0 else np.geomspace(start, end, points + 1)

        def margin(x: Any, make: Callable[[float], np.ndarray] = make) -> np.ndarray | None:
            try:
                return ellipticity_margin(model, np.stack([make(float(v)) for v in np.atleast_1d(x)]), directions)
            except (ConstitutiveFailure, ArithmeticError):
                return None
        got = margin(xs)
        refused, last = None, len(xs) - 1
        if got is None:                                                                    # the law gives up on the way
            got = np.empty(0)
            for k, x in enumerate(xs):
                one = margin(x)
                if one is None:
                    refused, last = float(x), k - 1
                    break
                got = np.append(got, one)
        bad = np.flatnonzero(~(got > 0.0))
        lost = None
        if len(bad) and math.isnan(got[bad[0]]):
            refused, last = float(xs[bad[0]]), int(bad[0]) - 1
        elif len(bad):
            k = int(bad[0])
            lo, hi, refused = float(xs[k - 1]), float(xs[k]), None
            while abs(hi - lo) > 1e-6 * abs(hi):
                mid = 0.5 * (lo + hi)
                m = margin(mid)
                lo, hi = (mid, hi) if m is not None and m[0] > 0.0 else (lo, mid)
            lost = hi
        out[name] = EllipticityRange(lost, refused, float(xs[last]) if lost is None else lost)
    return out


@cite("hartmann_neff_2003", "ball_1977", note="the exponents 2 and -2, and the incompressible case; the "
      "condition itself is derived in the module notes")
def ogden_term_polyconvex(alpha: float) -> bool:
    """Whether Σ λ̄_j^α of the isochoric stretches is polyconvex (module notes)."""
    return alpha >= 1.5 or alpha <= -3.0


# ------------------------------------------------------------------------------------------------------ chain length
def inverse_langevin(x: Any) -> np.ndarray:
    """β with coth β − 1/β = x for 0 ≤ x < 1, by Newton from Cohen's formula x (3 − x²)/(1 − x²)."""
    v = np.asarray(x, float)
    if not np.all((v >= 0.0) & (v < 1.0)):
        raise ValueError("inverse_langevin: 0 <= x < 1 is required")
    small = v < 0.03                                         # five terms are exact to rounding there, Newton is not
    b = np.asarray(v * (3.0 - v * v) / (1.0 - v * v))
    for _ in range(30):
        c = np.where(small, 1.0, b)
        f = 1.0 / np.tanh(c) - 1.0 / c - v
        d = 1.0 / c ** 2 - 1.0 / np.sinh(np.minimum(c, 300.0)) ** 2
        step = np.where(small, 0.0, f / d)
        b = b - step
        if np.all(np.abs(step) <= 1e-14 * np.maximum(1.0, np.abs(b))):
            break
    y = v * v
    series = 3.0 * v * (1.0 + y * (3.0 / 5.0 + y * (99.0 / 175.0 + y * (513.0 / 875.0 + y * 42039.0 / 67375.0))))
    return np.asarray(np.where(small, series, b))


def _series_error(x: float) -> float:
    """Relative error of the five-term ∂ψ/∂Ī₁ at λ_c = x √N; the N drops out."""
    y = x * x
    series = 1.0 + y * (3.0 / 5.0 + y * (99.0 / 175.0 + y * (513.0 / 875.0 + y * 42039.0 / 67375.0)))
    return abs(3.0 * x * series / float(inverse_langevin(x)) - 1.0)


@lru_cache(maxsize=16)
def _series_share(tolerance: float) -> float:
    lo, hi = 0.03, 1.0 - 1e-9
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if _series_error(mid) <= tolerance else (lo, mid)
    return lo


def series_limit(N: float, tolerance: float = 0.01) -> float:
    """Largest chain stretch λ_c = √(Ī₁/3) at which the stress of the five-term Arruda–Boyce series is within
    ``tolerance`` of the law with the inverse Langevin function. Below 1 the series is wrong in the unloaded body
    already."""
    if not (N > 0.0 and 1e-9 <= tolerance < 1.0):
        raise ValueError("series_limit: N > 0 and 1e-9 <= tolerance < 1 are required")
    return _series_share(float(tolerance)) * math.sqrt(N)


# ------------------------------------------------------------------------------------------------------ rotation
def _strength(model: Any) -> float | None:
    for name in ("sy", "s0", "b0"):
        v = getattr(model, name, None)
        if isinstance(v, float) and v > 0.0:
            return v
    e, E = getattr(model, "eps0", None), getattr(model, "E", None)
    return e * E if isinstance(e, float) and isinstance(E, float) and e * E > 0.0 else None


def rotation_limit(model: Any, share: float = 0.01) -> float:
    """Rotation angle [rad] at which the stress of the strain ½ Hᵀ H, left out by a small-strain law, amounts to
    ``share`` of its strength: θ = √(share · strength / G); :data:`DEFAULT_ROTATION` for a law without a strength.
    Infinite for a finite-strain law."""
    if model.kinematics != "small":
        return math.inf
    if getattr(model, "laws", None):                                                       # several laws in one body
        return min(rotation_limit(m, share) for m in model.laws)
    G, strength = getattr(model, "G", getattr(model, "mu", None)), _strength(model)
    if strength is None or not isinstance(G, float) or not G > 0.0:
        return DEFAULT_ROTATION
    return math.sqrt(share * strength / G)


# ------------------------------------------------------------------------------------------------------ states
#: quantity → (unit of the ranges, unit and factor of the messages, both ends count or only the upper one)
QUANTITIES: Mapping[str, tuple[str, str, float, bool]] = {
    "rotation": ("rad", "degrees", 180.0 / math.pi, False),
    "strain": ("1", "%", 100.0, False),
    "stretch": ("1", "", 1.0, True),
    "volume": ("1", "", 1.0, True),
    "rate": ("1/s", "1/s", 1.0, False),
    "stress": ("Pa", "MPa", 1e-6, False),
    "temperature": ("K", "K", 1.0, True),
    "time": ("s", "s", 1.0, False)}


@dataclass(frozen=True)
class Excess:
    """A quantity outside its range: the ``value`` farthest out, the range, the cell with it and the share of the
    volume that is outside. ``of``: whose range it is, when it is not that of the whole calculation; the share is then
    one of the volume to which it belongs."""

    quantity: str
    value: float
    low: float
    high: float
    cell: int
    share: float
    of: str = ""

    def __str__(self) -> str:
        _, unit, f, both = QUANTITIES[self.quantity]
        limit = f"[{self.low * f:.4g}, {self.high * f:.4g}]" if both else f"the limit {self.high * f:.4g}"
        return ((f"{self.of}: " if self.of else "") + f"{self.quantity} {self.value * f:.4g}"
                f"{' ' + unit if unit else ''} against {limit} (cell {self.cell}, {100.0 * self.share:.3g} % of the "
                "volume outside)")


def effective_ranges(ranges: Mapping[str, tuple[float, float]]) -> dict[str, tuple[float, float]]:
    """``ranges`` (SI units, names of :data:`QUANTITIES`) as they are compared with a state. The largest value in the
    body counts against the upper end of rotation, strain, rate, stress and time, for stress against the larger absolute
    value of the two ends: a part of the body is always at rest or unloaded. Stretch, volume and temperature have two
    ends."""
    out = {}
    for name, pair in ranges.items():
        if name not in QUANTITIES:
            raise ValueError(f"validity: unknown quantity {name!r} (known: {', '.join(QUANTITIES)})")
        lo, hi = float(pair[0]), float(pair[1])
        if not lo <= hi:
            raise ValueError(f"validity: {name} needs low <= high, got {lo!r} and {hi!r}")
        if not QUANTITIES[name][3]:
            lo, hi = 0.0, max(abs(lo), abs(hi)) if name == "stress" else hi
        out[name] = (lo, hi)
    return out


def excess(quantity: str, values: np.ndarray, low: float, high: float, volume: np.ndarray) -> Excess | None:
    """The part of ``values`` (cells, points, …) outside [low, high], with the point volumes (cells, points); None when
    there is none. A value that is not finite counts as outside."""
    v = values.reshape(*volume.shape, -1)
    out = np.maximum(low - v, v - high)
    out = np.where(np.isfinite(v), out, np.inf)
    bad = (out > 0.0).any(axis=2)
    if not bad.any():
        return None
    at = np.unravel_index(int(out.argmax()), out.shape)
    return Excess(quantity, float(v[at]), low, high, int(at[0]), float(volume[bad].sum() / volume.sum()))


def _principal(A: np.ndarray, below: float) -> np.ndarray:
    """Largest absolute eigenvalue (n,) of symmetric matrices; the Frobenius norm where that is not above ``below``."""
    out = np.asarray(np.sqrt(np.einsum("nij,nij->n", A, A)))
    big = np.flatnonzero(out > below)
    if len(big):
        out[big] = np.abs(np.linalg.eigvalsh(A[big])).max(axis=1)
    return out


def _stretches(H: np.ndarray) -> np.ndarray:
    F = np.eye(H.shape[1]) + H
    return np.asarray(np.sqrt(np.maximum(np.linalg.eigvalsh(np.swapaxes(F, 1, 2) @ F), 0.0)))


def point_values(quantity: str, H: np.ndarray, measure: str, dt: float = 0.0, H0: np.ndarray | None = None,
                 stress: np.ndarray | None = None, below: float = 0.0) -> np.ndarray:
    """``quantity`` at n points from the displacement gradients ``H`` (n, dim, dim): rotation |½ curl u|; strain, the
    largest absolute principal strain (logarithmic for ``measure`` "finite"; values up to ``below`` may be given as an
    upper bound); stretch, all principal stretches (n, dim); volume, the ratio J of the volumes; rate, the largest
    principal strain rate since ``H0``; stress, von Mises of ``stress`` (n, 3, 3), a second Piola–Kirchhoff stress for
    "finite"."""
    d = H.shape[1]
    if quantity == "rotation":
        W = 0.5 * (H - np.swapaxes(H, 1, 2))
        return np.asarray(np.sqrt(0.5 * np.einsum("nij,nij->n", W, W)))
    if quantity == "stretch":
        return _stretches(H)
    if quantity == "volume":
        return np.asarray(np.linalg.det(np.eye(d) + H) if measure == "finite" else 1.0 + np.trace(H, axis1=1, axis2=2))
    if quantity == "strain":
        if measure == "finite":
            with np.errstate(divide="ignore"):
                return np.asarray(np.abs(np.log(_stretches(H))).max(axis=1))
        return _principal(T.sym(H), below)
    if quantity == "rate":
        if not dt > 0.0:
            return np.zeros(len(H))
        D = H if H0 is None else H - H0
        if measure == "finite":                                                 # ΔF F⁻¹ at the middle of the step
            D = D @ np.linalg.inv(np.eye(d) + H - 0.5 * D)
        return _principal(T.sym(D), below * dt) / dt
    if quantity == "stress":
        assert stress is not None
        s = stress
        if measure == "finite":
            F = np.broadcast_to(np.eye(3), (len(H), 3, 3)).copy()
            F[:, :d, :d] += H
            s = F @ s @ np.swapaxes(F, 1, 2) / np.linalg.det(F)[:, None, None]
        s = T.deviator(s)
        return np.asarray(np.sqrt(1.5 * np.einsum("nij,nij->n", s, s)))
    raise ValueError(f"point_values: {quantity!r} is not a quantity of a point")


# ------------------------------------------------------------------------------------------------------ all together
_HN = "Hartmann and Neff (2003), doi 10.1016/S0020-7683(03)00086-6"
_OWN = "derived in toporlogy.core.validity"


def limits_of(model: Any, numeric: bool = False) -> tuple[Limit, ...]:
    """What is known of the validity of ``model`` (a law of :mod:`toporlogy.core`, also a cohesive law). An empty answer
    means that nothing is recorded, not that the law is always valid. ``numeric``: also follow the deformations of
    :func:`ellipticity_range` for a finite-strain law without history (about a second)."""
    from toporlogy.core.cohesive import CohesiveLaw
    from toporlogy.core.creep import NortonBaileyCreep, NortonCreep
    from toporlogy.core.creep_plasticity import CreepPlasticJ2
    from toporlogy.core.finite_plasticity import FinitePerzynaHencky
    from toporlogy.core.hyperelastic import ArrudaBoyce, FiberTension, Gent, MooneyRivlin, Ogden, Yeoh
    from toporlogy.core.viscoplastic import Perzyna
    out: list[Limit] = []
    if isinstance(model, CohesiveLaw):
        if model.GIIc < model.GIc:
            out.append(Limit("unusual", "toughness", f"G_IIc = {model.GIIc:g} is smaller than G_Ic = {model.GIc:g} "
                             "J/m^2; in laminates and adhesives it is usually larger. Are the two exchanged?", _OWN,
                             warn=True))
        return tuple(out)
    kin = getattr(model, "kinematics", None)
    if kin == "small":
        a, own = rotation_limit(model), _strength(model) is not None
        of = "its strength" if own else "the strength of a metal (this law has none)"
        out.append(Limit("bounded", "rotation", f"rotations up to {math.degrees(a):.2f} degrees: beyond, the strain "
                         f"that the law leaves out gives more than 1 % of {of}", _OWN, {"degrees": math.degrees(a)}))
        out.append(Limit("bounded", "strain", f"strains up to {100 * DEFAULT_STRAIN:g} %: beyond, stresses per "
                         "original and per current area differ by more", "a choice", {"strain": DEFAULT_STRAIN}))
    rate = model.small if isinstance(model, FinitePerzynaHencky) else model
    exponent = "n" if isinstance(rate, (NortonCreep, NortonBaileyCreep, CreepPlasticJ2)) else (
        "m" if isinstance(rate, Perzyna) else None)
    if exponent is not None and float(getattr(rate, exponent)) < 1.0:
        v = float(getattr(rate, exponent))
        out.append(Limit("unusual", "stress exponent", f"{exponent} = {v:g} is below 1: the rate rises more slowly "
                         "than the stress, and its derivative has no bound where the flow starts. Is this the rate "
                         f"sensitivity 1/{exponent}?", _OWN, {exponent: v}, warn=True))
    base = model.base if isinstance(model, FiberTension) else model
    if isinstance(base, MooneyRivlin) and base.C01 > 0.0:
        out.append(Limit("not proven", "strong ellipticity", "C01 multiplies the isochoric second invariant, which is "
                         "not polyconvex; ellipticity_range gives the stretches of this law", _HN + ", Lemma 2.4",
                         {"alpha": -2.0}))
    if isinstance(base, Yeoh) and base.C20 < 0.0:
        out.append(Limit("not proven", "strong ellipticity", f"C20 = {base.C20:g} is negative: the energy rises with "
                         "the first invariant everywhere but is not convex in it; ellipticity_range gives the "
                         "stretches of this law", _OWN, {"C20": base.C20}))
    if isinstance(base, Ogden):
        for a in (a for a in base.alpha if not ogden_term_polyconvex(a)):
            small = abs(a) < 1.0
            out.append(Limit("not proven", "strong ellipticity", f"exponent {a:g} lies between -3 and 3/2: the term in "
                             "isochoric stretches is not polyconvex" + (", and below 1 it is not in an incompressible "
                             "body either" if small else "") + "; ellipticity_range gives the stretches of this law",
                             _OWN + (" and Ball (1977) as cited in arXiv 2612.12827" if small else ""),
                             {"alpha": float(a)}, warn=small))
    if isinstance(base, (MooneyRivlin, Yeoh, Gent, ArrudaBoyce, Ogden)):
        out.append(Limit("bounded", "volume", "the volumetric energy (ln J)^2 is convex up to J = e", _HN + ", Table 4",
                         {"J": math.e}))
    if isinstance(base, ArrudaBoyce):
        lock, series = math.sqrt(base.N), series_limit(base.N)
        early = series < 1.0
        out.append(Limit("unusual" if early else "bounded", "chain stretch", f"chains of N = {base.N:g} segments are "
                         f"straight at the chain stretch {lock:.3g}; the five-term series is within 1 % of the chain "
                         f"law up to {series:.3g}" + (", that is, not even in the unloaded body" if early else ""),
                         "eight-chain model of Arruda and Boyce (1993); error of the series computed here",
                         {"locking": lock, "series_1_percent": series}, warn=early))
    if isinstance(base, Gent):
        out.append(Limit("bounded", "first invariant", "the law locks at I1bar - 3 = Jm and refuses the state there",
                         "definition of the law", {"I1bar": 3.0 + base.Jm}))
    if numeric and kin == "finite" and not model.state_fields:
        for name, r in ellipticity_range(model).items():
            if r.lost_at is not None:
                out.append(Limit("bounded", "strong ellipticity", f"{name}: lost at {r.lost_at:.4g}", "computed here",
                                 {name: r.lost_at}))
    return tuple(out)


def warn_unusual(model: Any) -> None:
    """For constructors: a :class:`ValidityWarning` for every entry of :func:`limits_of` that is marked ``warn``."""
    for x in limits_of(model):
        if x.warn:
            warnings.warn(f"{type(model).__name__}: {x.what}: {x.detail}", ValidityWarning, stacklevel=3)
