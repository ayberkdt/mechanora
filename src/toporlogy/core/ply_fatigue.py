"""Plies of a laminate under repeated loads: how many cycles they bear, and how soft the laminate gets on the way.

>>> n = (1e3, 1e6)
>>> fibre = ConstantLife(2300, 1500, [RatioCurve(0.1, n, (1900, 1500)), RatioCurve(-1, n, (1200, 800))])
>>> ply = PlyFatigue(160e3, 9e3, 0.32, 5e3, fibre, transverse, shear, WearLaw(1.0, 0.95), WearLaw(1.0, 0.7))
>>> h = LaminateFatigue(ply, [0, 90, 90, 0], 0.125).run([Block(1000, [250, 0, 0, 0, 0, 0], ratio=0.1)])
>>> h.life, h.stiffness[:, 0], h.events, h.section(-1)

**No number of this module is known in advance.** Every curve comes from tests of the ply in question: strengths, curves
at a few stress ratios, and how much strength and stiffness are gone on the way. There are no defaults for them, and a
life that uses them outside of their data says so (``beyond``). A fatigue law of a metal does not stand in for them.

**Constant-life diagram.** For a number of cycles N each measured curve gives one point (mean, amplitude) of the stress.
These points, the tensile strength and the compressive strength are joined by straight lines; along a curve log S is
straight over log N, beginning with the static strength at one cycle. A stress cycle (σ_m, σ_a) has the life N whose
polygon goes through it.

**Two modes for each ply.** Its fibres see the cycles of σ₁₁. Its matrix sees those of σ₂₂ and τ₁₂ together; its life N
solves (Hashin and Rotem) ::

    (σ₂₂,a / A₂(N, σ₂₂,m))² + (τ₁₂,a / A₆(N, τ₁₂,m))² = 1 ,    A: the amplitude of the diagram.

**Strength that is left.** ρ is the part of the static strength that a mode still has, e the static index at the worse
end of the cycle (of degree one in the stresses). Under equal cycles ρ = 1 − (1 − e)(n/N)^k: it meets e at n = N, so
that the fatigue life and the static strength are one law. When the load changes, the cycles that count are those that
would have made the same ρ under the new load, n_eq/N = ((1 − ρ)/(1 − e))^{1/k}. A high load after a low one then does
something else than the other way round, and a mode whose strength has fallen to e fails at once.

**Stiffness that is left.** Each mode has an integrity m = 1 − (1 − m_f) x^q in the used part of its life x, dx = dn/N;
m_f is what is measured just before failure. It softens E₁ (fibres) or E₂ and G₁₂ (matrix), ν₁₂/E₁ stays. A mode that
has failed keeps ``broken`` of its stiffness.

**The laminate** carries given resultants [N, M]. Plies that get softer shed stress to the others, so the stresses, N
and e change with the cycles. This is followed with the midpoint rule in steps in which no mode uses more than ``share``
of a life; the steps end exactly at the end of a block, at the end of the stiffness curve of a mode and at a failure.
After a failure the stresses are calculated again, until no other mode fails under the same load. The laminate is broken
when its stiffness along the load has fallen below ``end`` of what it was.

**Energy.** At a constant load the compliance S grows. The load gives rᵀ dS r, half of it is stored and half is
dissipated, ½ rᵀ dS r = Σ ½ t σᵀ dS_ply σ over the plies: a sum in which no term can be negative. ``dissipated`` is
the first and ``dissipated_in_plies`` the second, calculated on its own.

Not here: delamination and transverse cracks one by one (their number and distance), temperature and moisture, load
that heats the ply, plies whose damage differs over their thickness (the worse of its two surfaces counts for all).
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.core.laminate import Laminate, Ply, abd_matrix, transformed_reduced_stiffness
from toporlogy.core.laminate_section import LaminateSection, ply_stress_matrix
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.references import cite

__all__ = ["Block", "ConstantLife", "FatigueHistory", "LaminateFatigue", "PlyFatigue", "RatioCurve", "WearLaw"]

_TINY = 1e-300


@dataclass(frozen=True)
class RatioCurve:
    """One measured curve: the largest magnitude ``peak`` of the stress in a cycle over the number of ``cycles`` to
    failure, at the stress ratio ``ratio`` = smallest over largest stress (0.1: tension, −1: alternating, 10:
    compression)."""

    ratio: float
    cycles: tuple[float, ...]
    peak: tuple[float, ...]

    def __post_init__(self) -> None:
        object.__setattr__(self, "cycles", tuple(float(v) for v in self.cycles))
        object.__setattr__(self, "peak", tuple(float(v) for v in self.peak))
        n, s = np.array(self.cycles), np.array(self.peak)
        if len(n) < 2 or len(n) != len(s):
            raise ValueError("a curve needs two points or more, as many stresses as numbers of cycles")
        if not (np.diff(n) > 0.0).all() or n[0] <= 1.0 or not (np.diff(s) < 0.0).all() or s[-1] <= 0.0:
            raise ValueError("cycles above 1 that rise, and positive stresses that fall")
        if self.ratio == 1.0 or not math.isfinite(self.ratio):
            raise ValueError("a stress ratio of 1 is no cycle")

    def point(self, N: float, strength: float) -> tuple[float, float]:
        """(mean, amplitude) of the stress for ``N`` cycles; ``strength``: the static one of the side that leads."""
        n, s = np.log([1.0, *self.cycles]), np.log([strength, *self.peak])
        x = math.log(N)
        i = min(int(np.searchsorted(n, x, side="right")), len(n) - 1)
        top = math.exp(s[i - 1] + (s[i] - s[i - 1]) * (x - n[i - 1]) / (n[i] - n[i - 1]))
        R = self.ratio
        if self.leads_tension:
            return 0.5 * (1.0 + R) * top, 0.5 * (1.0 - R) * top
        r = 1.0 / R if R != 0.0 else 0.0
        return -0.5 * (1.0 + r) * top, 0.5 * (1.0 - r) * top

    @property
    def leads_tension(self) -> bool:
        """The largest magnitude is a tension."""
        return -1.0 <= self.ratio < 1.0


class ConstantLife:
    """The diagram of one stress component (module notes) from its static strengths in ``tension`` and ``compression``
    (magnitudes) and curves at one or more stress ratios. A shear stress, which has no sign, has equal strengths; its
    curves are mirrored."""

    def __init__(self, tension: float, compression: float, curves: Sequence[RatioCurve], shear: bool = False) -> None:
        if not (tension > 0.0 and compression > 0.0 and len(curves)):
            raise ValueError("a diagram needs positive strengths and a measured curve at one stress ratio or more")
        self.tension, self.compression, self.shear = float(tension), float(compression), bool(shear)
        if shear and tension != compression:
            raise ValueError("a shear stress has one strength for both signs")
        own = list(curves)
        if shear:
            own += [RatioCurve(1.0 / c.ratio, c.cycles, c.peak) for c in curves if c.ratio not in (0.0, -1.0)]
        self.curves = tuple(own)
        if len({c.ratio for c in self.curves}) < len(self.curves):
            raise ValueError("a stress ratio is given twice")
        for c in self.curves:
            if c.peak[0] >= (self.tension if c.leads_tension else self.compression):
                raise ValueError(f"the curve at the ratio {c.ratio:g} begins above the static strength")
        self.cycles = (min(c.cycles[0] for c in self.curves), min(c.cycles[-1] for c in self.curves))
        own = sorted(self.curves, key=lambda c: math.atan2(*reversed(c.point(10.0, 1.0))))            # by their rays
        for n in np.geomspace(2.0, self.cycles[1], 60):
            mean = [c.point(n, self.tension if c.leads_tension else self.compression)[0] for c in own]
            if (np.diff(mean) >= 0.0).any():
                raise ValueError("the curves contradict each other: with a higher mean stress and a smaller amplitude "
                                 f"less is borne (stress ratios {', '.join(f'{c.ratio:g}' for c in own)}, {n:.3g} "
                                 "cycles)")

    def _polygon(self, N: float) -> tuple[np.ndarray, np.ndarray]:
        at = [(-self.compression, 0.0), (self.tension, 0.0)]
        at += [c.point(N, self.tension if c.leads_tension else self.compression) for c in self.curves]
        at.sort()
        m, a = np.array(at).T
        return m, a

    def amplitude(self, N: float, mean: float) -> float:
        """The amplitude that is borne ``N`` times about ``mean``; 0 beyond the strengths."""
        return float(np.interp(mean, *self._polygon(max(1.0, N)), left=0.0, right=0.0))

    def life(self, amplitude: float, mean: float) -> float:
        """Cycles to failure; ``inf`` where no curve goes so low (:attr:`cycles`: what the data cover)."""
        return life_of([(self, abs(amplitude), mean)])


def life_of(parts: Sequence[tuple[ConstantLife, float, float]]) -> float:
    """N with Σ (amplitude / A(N, mean))² = 1 over the ``parts`` (diagram, amplitude, mean): 1 where the first cycle is
    too much, ``inf`` where the last point of the curves is not reached."""
    def index(x: float) -> float:
        s = 0.0
        for d, a, m in parts:
            if a > 0.0 or d.amplitude(1.0, m) <= 0.0:
                b = d.amplitude(math.exp(x), m)
                if b <= 0.0:
                    return math.inf
                s += (a / b) ** 2
        return s - 1.0
    lo, hi = 0.0, math.log(min(d.cycles[1] for d, _, _ in parts))
    if index(lo) >= 0.0:
        return 1.0
    last = index(hi)
    if last < 0.0:
        return math.inf if last < -1e-12 else math.exp(hi)
    for _ in range(80):
        x = 0.5 * (lo + hi)
        lo, hi = (x, hi) if index(x) < 0.0 else (lo, x)
        if hi - lo < 1e-13:
            break
    return math.exp(0.5 * (lo + hi))


@dataclass(frozen=True)
class WearLaw:
    """How a mode wears: ``strength`` k of ρ = 1 − (1 − e)(n/N)^k (1: evenly, large: suddenly at the end), ``left`` m_f:
    the part of the stiffness just before failure, ``stiffness`` q of x^q, ``broken``: the part afterwards."""

    strength: float
    left: float
    stiffness: float = 1.0
    broken: float = 0.01

    def __post_init__(self) -> None:
        if not (self.strength > 0.0 and self.stiffness > 0.0 and 0.0 < self.broken <= self.left <= 1.0):
            raise ValueError("exponents above 0, and 0 < broken <= left <= 1")


@dataclass(frozen=True)
class PlyFatigue:
    """A ply: stiffnesses, the diagrams of σ₁₁, σ₂₂ and τ₁₂, and how its fibres and its matrix wear."""

    E1: float
    E2: float
    nu12: float
    G12: float
    fibre: ConstantLife
    transverse: ConstantLife
    shear: ConstantLife
    fibre_wear: WearLaw
    matrix_wear: WearLaw

    def __post_init__(self) -> None:
        if not (min(self.E1, self.E2, self.G12) > 0.0 and self.nu12 ** 2 * self.E2 < self.E1):
            raise ValueError("stiffnesses above 0, and nu12² E2 < E1")
        if not self.shear.shear:
            raise ValueError("the diagram of the shear stress needs shear=True")

    def compliance(self, fibre: Any = 1.0, matrix: Any = 1.0) -> np.ndarray:
        """(…, 3, 3) of [ε₁₁, ε₂₂, γ₁₂] from [σ₁₁, σ₂₂, τ₁₂] for the integrities of the two modes."""
        f, m = np.broadcast_arrays(np.asarray(fibre, float), np.asarray(matrix, float))
        S = np.zeros((*f.shape, 3, 3))
        S[..., 0, 0], S[..., 1, 1], S[..., 2, 2] = 1.0 / (f * self.E1), 1.0 / (m * self.E2), 1.0 / (m * self.G12)
        S[..., 0, 1] = S[..., 1, 0] = -self.nu12 / self.E1
        return S

    def efforts(self, s: np.ndarray) -> np.ndarray:
        """(…, 2) static index of the fibres and of the matrix for ply stresses (…, 3)."""
        a, b, t = s[..., 0], s[..., 1], s[..., 2]
        f = np.where(a >= 0.0, a / self.fibre.tension, -a / self.fibre.compression)
        q = np.where(b >= 0.0, b / self.transverse.tension, -b / self.transverse.compression)
        return np.stack([f, np.hypot(q, t / self.shear.tension)], axis=-1)

    @cite("hashin_rotem_1973", note="fibre and matrix as two modes, the matrix by a quadratic form; from memory")
    def lives(self, s0: np.ndarray, s1: np.ndarray) -> np.ndarray:
        """(2,) cycles of the fibres and of the matrix for a cycle between the ply stresses ``s0`` and ``s1`` (3,)."""
        a, m = 0.5 * np.abs(s1 - s0), 0.5 * (s0 + s1)
        return np.array([life_of([(self.fibre, a[0], m[0])]),
                         life_of([(self.transverse, a[1], m[1]), (self.shear, a[2], m[2])])])


@dataclass(frozen=True)
class Block:
    """``cycles`` between the resultants ``peak`` [N_x, N_y, N_xy, M_x, M_y, M_xy] and ``ratio`` times ``peak``, or
    ``valley``."""

    cycles: float
    peak: Any
    ratio: float | None = None
    valley: Any = None

    def ends(self) -> tuple[np.ndarray, np.ndarray]:
        a = np.asarray(self.peak, float)
        a = np.concatenate([a, np.zeros(6 - len(a))])
        if (self.ratio is None) == (self.valley is None):
            raise ValueError("a block needs one of ratio and valley")
        if self.valley is None:
            return a, float(self.ratio or 0.0) * a
        b = np.asarray(self.valley, float)
        return a, np.concatenate([b, np.zeros(6 - len(b))])


@dataclass
class FatigueHistory:
    """What happened: ``cycles`` (states,) with the integrities ``stiffness_left`` and strengths ``strength_left``
    (states, plies, 2) of fibres and matrix, ``stiffness`` (states, 3): E_x, E_y, G_xy of the laminate without bending,
    ``along`` (states,): its stiffness along the load over the first one, ``events`` (cycles, ply, mode), ``life``:
    cycles to the end (None: it bears the programme), and the energies of the module notes per area. ``beyond``: the
    cycles at which a life lay outside of the data."""

    laminate: LaminateFatigue
    cycles: np.ndarray
    stiffness_left: np.ndarray
    strength_left: np.ndarray
    stiffness: np.ndarray
    along: np.ndarray
    dissipated: np.ndarray
    dissipated_in_plies: np.ndarray
    events: list[tuple[float, int, str]]
    life: float | None
    beyond: list[str] = field(default_factory=list)

    validated = False                                                        # no measured life stands behind this code

    def section(self, state: int = -1) -> LaminateSection:
        """The laminate as it is in a state that was reached, for a shell, a plate or a modal analysis."""
        n = len(self.cycles)
        if not -n <= state < n:
            raise IndexError(f"{n} states were reached")
        if self.life is not None and state % n == n - 1:
            raise ValueError("the laminate is broken in this state; there is no part to vibrate or to load")
        return self.laminate.section(self.stiffness_left[state])

    def told(self) -> dict[str, Any]:
        """The results in short, for a report."""
        names = [f"ply {i + 1} at {a:g}" for i, a in enumerate(self.laminate.angles)]
        return {"life": self.life, "cycles": float(self.cycles[-1]),
                "stiffness left along the load": float(self.along[-1]),
                "events": [{"cycles": c, "ply": names[i], "mode": m} for c, i, m in self.events],
                "dissipated per area": float(self.dissipated[-1]), "outside the data": list(self.beyond),
                "validated": self.validated}


class LaminateFatigue:
    """Plies of one kind at ``angles`` (degrees, from below) with one ``thickness`` or one for each, under repeated
    resultants (module notes). ``rho``: density for :meth:`section`."""

    def __init__(self, ply: PlyFatigue, angles: Sequence[float], thickness: Any, rho: float | None = None,
                 transverse_shear: tuple[float, float] | None = None) -> None:
        self.ply, self.angles = ply, np.asarray(angles, float)
        self.t = np.broadcast_to(np.asarray(thickness, float), self.angles.shape).copy()
        if not len(self.angles) or not (self.t > 0.0).all():
            raise ValueError("a laminate needs plies with thicknesses above 0")
        self.rho, self.G3 = rho, transverse_shear or (ply.G12, ply.G12)

    # ----------------------------------------------------------------------------------------------- one state
    def _stiff(self, m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """ABD (6, 6) and the ply stresses (plies, 2 surfaces, 3, 6) per [ε⁰, κ]."""
        Q = np.linalg.inv(self.ply.compliance(m[:, 0], m[:, 1]))
        R = np.asarray(ply_stress_matrix(Q, self.angles, self.t))
        return np.asarray(abd_matrix(transformed_reduced_stiffness(Q, self.angles), self.t)), R

    def stresses(self, m: np.ndarray, r: np.ndarray) -> np.ndarray:
        """(plies, 2 surfaces, 3) ply stresses under the resultants ``r`` (6,)."""
        K, R = self._stiff(m)
        return np.asarray(np.einsum("ksij,j->ksi", R, np.linalg.solve(K, r)))

    def constants(self, m: np.ndarray) -> np.ndarray:
        """E_x, E_y, G_xy of the laminate that cannot bend."""
        A = self._stiff(m)[0][:3, :3]
        return np.asarray(1.0 / (np.diag(np.linalg.inv(A)) * self.t.sum()))

    def section(self, m: np.ndarray) -> LaminateSection:
        """The section with the integrities ``m`` (plies, 2)."""
        p, plies = self.ply, []
        for a, t, (f, q) in zip(self.angles, self.t, m, strict=True):
            E1, E2 = f * p.E1, q * p.E2
            nu12 = p.nu12 * f                                                                  # ν₁₂/E₁ stays
            C = ElasticTensor.orthotropic(E1, E2, E2, q * p.G12, self.G3[0], self.G3[1], nu12, nu12, 0.3)
            plies.append(Ply(C, float(a), float(t), rho=self.rho))
        return LaminateSection(Laminate(tuple(plies)))

    # ------------------------------------------------------------------------------------------------- the way
    @cite("broutman_sahu_1972", note="strength that falls with the cycles, here with an exponent; from memory")
    def run(self, blocks: Sequence[Block], most: float = 1e8, share: float = 0.02, end: float = 0.1,
            keep: int = 2000) -> FatigueHistory:
        """The ``blocks`` one after the other, again and again until the laminate is broken or ``most`` cycles are
        over."""
        if not blocks or not all(b.cycles > 0.0 for b in blocks):
            raise ValueError("a programme needs blocks with cycles above 0")
        n = len(self.angles)
        m, rho, x, failed = np.ones((n, 2)), np.ones((n, 2)), np.zeros((n, 2)), np.zeros((n, 2), bool)
        ends = [b.ends() for b in blocks]
        r0 = max((a for e in ends for a in e), key=lambda v: float(np.linalg.norm(v)))
        soft0 = float(r0 @ np.linalg.solve(self._stiff(m)[0], r0))
        out: dict[str, list[Any]] = {k: [] for k in ("cycles", "m", "rho", "E", "along", "D", "Dp")}
        events: list[tuple[float, int, str]] = []
        beyond: list[str] = []
        done, D, Dp, life = 0.0, 0.0, 0.0, None

        def note(force: bool = True) -> None:
            if force or done > out["cycles"][-1]:
                for k, v in (("cycles", done), ("m", m.copy()), ("rho", rho.copy()), ("E", self.constants(m)),
                             ("along", soft0 / float(r0 @ np.linalg.solve(self._stiff(m)[0], r0))), ("D", D),
                             ("Dp", Dp)):
                    out[k].append(v)

        def settle(r: tuple[np.ndarray, np.ndarray]) -> bool:
            """Failures under the present load, one after the other. Returns whether the laminate still holds."""
            nonlocal m, rho, D, Dp
            for _ in range(2 * n + 1):
                e = np.max([self.ply.efforts(self.stresses(m, v)).max(axis=1) for v in r], axis=0)
                new = ~failed & (e >= rho * (1.0 - 1e-9))
                if not new.any():
                    break
                before = m.copy()
                failed[new] = True
                for i, k in np.argwhere(new).tolist():
                    events.append((done, i, ("fibre", "matrix")[k]))
                    m[i, k] = (self.ply.fibre_wear, self.ply.matrix_wear)[k].broken
                    rho[i, k] = 0.0
                a, b = self._lost(before, m, r[0])
                D, Dp = D + a, Dp + b
            return soft0 / float(r0 @ np.linalg.solve(self._stiff(m)[0], r0)) >= end
        note()
        while life is None and done < most * (1.0 - 1e-12):
            start = done
            for b, r in zip(blocks, ends, strict=True):
                if not settle(r):
                    life = done
                    break
                left = most - done if len(blocks) == 1 else min(b.cycles, most - done)
                while left > 0.0:
                    N, e = self._rates(m, r)
                    self._tell(N, beyond)
                    used = self._used(rho, e)
                    alive = ~failed & np.isfinite(N)
                    if not alive.any():
                        done, left = done + left, 0.0
                        break
                    curve = alive & (x < 1.0)
                    rest = [*(N[alive] * (1.0 - used[alive])), *(N[curve] * (1.0 - x[curve]))]
                    dn = min(left, share * float(N[alive].min()), max(float(min(rest)), 1e-9 * done + 1e-9))
                    half = self._after(m, rho, x, failed, N, e, 0.5 * dn)
                    N2, e2 = self._rates(half[0], r)
                    m2, rho2, x2 = self._after(m, rho, x, failed, N2, e2, dn)
                    a, c = self._lost(m, m2, r[0])
                    D, Dp = D + a, Dp + c
                    m, rho, x = m2, rho2, x2
                    done, left = done + dn, left - dn
                    if not settle(r):
                        life = done
                        break
                    note(False)
                if life is not None:
                    break
            note(False)
            if done <= start:
                break
        if life is not None:
            note()
        pick = np.unique(np.linspace(0, len(out["cycles"]) - 1, min(keep, len(out["cycles"]))).astype(int))
        v = {k: np.array(out[k])[pick] for k in out}
        return FatigueHistory(self, v["cycles"], v["m"], v["rho"], v["E"], v["along"], v["D"], v["Dp"], events, life,
                              beyond)

    def _rates(self, m: np.ndarray, r: tuple[np.ndarray, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        """(plies, 2) lives and efforts of the modes, of the worse surface of each ply."""
        s = [self.stresses(m, v) for v in r]
        e = np.max([self.ply.efforts(v).max(axis=1) for v in s], axis=0)
        N = np.array([np.min([self.ply.lives(s[0][i, k], s[1][i, k]) for k in (0, 1)], axis=0)
                      for i in range(len(m))])
        return N, e

    def _laws(self) -> np.ndarray:
        """(3, 2): k, q and m_f of the two modes."""
        a, b = self.ply.fibre_wear, self.ply.matrix_wear
        return np.array([[a.strength, b.strength], [a.stiffness, b.stiffness], [a.left, b.left]])

    def _used(self, rho: np.ndarray, e: np.ndarray) -> np.ndarray:
        """n_eq/N of the module notes."""
        k = self._laws()[0]
        return np.asarray(np.minimum(((1.0 - rho) / np.maximum(1.0 - e, _TINY)) ** (1.0 / k), 1.0))

    def _after(self, m: np.ndarray, rho: np.ndarray, x: np.ndarray, failed: np.ndarray, N: np.ndarray, e: np.ndarray,
               dn: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        k, q, left = self._laws()
        step = np.where(failed | ~np.isfinite(N), 0.0, dn / N)
        new = 1.0 - (1.0 - e) * np.minimum(self._used(rho, e) + step, 1.0) ** k
        x1 = np.minimum(x + step, 1.0)
        return (np.where(failed, m, np.minimum(m, 1.0 - (1.0 - left) * x1 ** q)),
                np.where(failed | (step == 0.0), rho, np.minimum(rho, new)), np.where(failed, x, x1))

    def _lost(self, m0: np.ndarray, m1: np.ndarray, r: np.ndarray) -> tuple[float, float]:
        """Energy per area that a softer state costs at the load ``r``: from the laminate, and summed over the plies
        with the stresses of both states."""
        K0, R0 = self._stiff(m0)
        K1, R1 = self._stiff(m1)
        u0, u1 = np.linalg.solve(K0, r), np.linalg.solve(K1, r)
        dS = self.ply.compliance(m1[:, 0], m1[:, 1]) - self.ply.compliance(m0[:, 0], m0[:, 1])
        total = 0.0
        for g, w in ((-math.sqrt(0.6), 5.0 / 18.0), (0.0, 8.0 / 18.0), (math.sqrt(0.6), 5.0 / 18.0)):
            a, b = 0.5 * (1.0 - g), 0.5 * (1.0 + g)
            s0 = np.einsum("kij,j->ki", a * R0[:, 0] + b * R0[:, 1], u0)
            s1 = np.einsum("kij,j->ki", a * R1[:, 0] + b * R1[:, 1], u1)
            total += w * float(np.einsum("k,ki,kij,kj->", self.t, s0, dS, s1))
        return 0.5 * float(r @ (u1 - u0)), 0.5 * total

    def _tell(self, N: np.ndarray, beyond: list[str]) -> None:
        p = self.ply
        low = (p.fibre.cycles[0], min(p.transverse.cycles[0], p.shear.cycles[0]))
        for k, what in enumerate(("fibre", "matrix")):
            v = N[:, k]
            if np.isinf(v).any():
                text = f"{what}: stresses below the last point of the curves, taken as harmless"
            elif (v < low[k]).any():
                text = f"{what}: lives below the first point of the curves, joined to the static strength by a line"
            else:
                continue
            if text not in beyond:
                beyond.append(text)

    def against(self, tests: Sequence[Mapping[str, Any]], **how: Any) -> list[dict[str, Any]]:
        """Measured coupons of this laminate beside the calculation: ``tests`` with ``peak``, ``ratio`` and the measured
        ``life``. For each the calculated life, log₁₀ of calculated over measured, and what lay outside the data. A list
        to look at, no acceptance."""
        out = []
        for t in tests:
            h = self.run([Block(t.get("block", 1e3), t["peak"], t["ratio"])], **{"most": 1e3 * float(t["life"]), **how})
            ratio = None if h.life is None else math.log10(max(h.life, 1.0) / float(t["life"]))
            out.append({**t, "calculated": h.life, "log ratio": ratio, "outside the data": h.beyond})
        return out
