"""How fast a fatigue crack grows, and how many rounds of a programme of loads it takes from one length to another.

**Law.** A cycle in which the stress intensity goes from K_min to K_max lengthens the crack by ::

    da/dN = rate · (K_max (1 − R)^γ / at)^m · 1/((1 − R)(1 − K_max/K_c))         R = K_min/K_max, 0 where K_min < 0

``rate`` is the growth of one cycle at the range ``at`` for R = 0. γ is Walker's exponent: with γ = 1 only the range
ΔK = (1 − R) K_max counts (Paris), a smaller one makes a mean stress grow the crack faster. The last factor stands only
with ``forman``: it is Forman's equation C ΔK^m/((1 − R) K_c − ΔK) with C = rate · K_c/at^m. Below the ``threshold`` of
K_max (1 − R)^γ nothing grows. A crack that is pressed together is taken for closed: K below zero counts as zero.

**No closure.** Faces that touch before K reaches zero (plasticity in the wake, oxide, roughness) are not calculated.
They are in the numbers of a measured law, for the R, the thickness and the environment that it was measured with, and
γ is how much of it a law of this form can hold. Short cracks grow below the threshold of long ones.

**Range.** A measured law ends somewhere. ``inside`` gives a bound that rests on the data alone, for a rate that grows
with K: below the smallest measured range a cycle grows as much as there, and a crack whose largest cycle is beyond the
largest one is at its end.

**Overloads** (:class:`Retardation`, Wheeler). A cycle whose plastic zone r = zone · (K_max/σ_y)² ends inside that of
an earlier, larger one, which ended at z, grows only (r/(z − a))^p of its growth. ``p`` is a number fitted to tests of
one material and one kind of overload; a compression after the overload takes its effect away, which is not in it.

**Integration** (:func:`grow`). Without overloads the growth of one round is a function of the length, so the number of
rounds is ∫ da/g(a), by Gauss points in ``panels`` parts. With overloads the cycles are followed one after the other in
the order of their maxima. Passes in which the crack grows evenly are taken in one go: a pass at the beginning and one
at the end of the leap, their mean in between, and a leap is so short that the two differ by ``change`` at most.

Sources: the equations are those everyone writes; Paris and Erdogan, Walker, Forman and Wheeler were not read.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["CycleGroup", "GrowthCurve", "GrowthLaw", "Retardation", "grow", "kinked", "turn_of_the_crack"]

CycleGroup = tuple[float, np.ndarray]
"""How many passes, and the cycles (n, 2) of K_min and K_max in a pass, in the order of their maxima."""


@cite("paris_erdogan_1963", "walker_1970", "forman_kearney_1967", note="the equations as they are written everywhere")
@dataclass(frozen=True)
class GrowthLaw:
    """``rate`` at the range ``at``, slope ``m``, measured between the ranges ``of``; the rest: module notes."""

    rate: float
    at: float
    m: float
    of: tuple[float, float]
    gamma: float = 1.0
    threshold: float = 0.0
    toughness: float = math.inf
    forman: bool = False
    inside: bool = False
    source: str = ""

    def __post_init__(self) -> None:
        if not all(math.isfinite(v) and v > 0.0 for v in (self.rate, self.at, self.m, *self.of)):
            raise ValueError("rate, at, m and range are positive numbers")
        if not self.of[0] < self.of[1]:
            raise ValueError("range is a smaller and a larger stress intensity")
        if not 0.0 <= self.gamma <= 1.0 or not self.threshold >= 0.0 or not self.toughness > self.threshold:
            raise ValueError("gamma lies between 0 and 1, and the threshold between 0 and the toughness")
        if self.threshold >= self.of[1]:
            raise ValueError("the threshold is below the largest measured range")
        if self.forman and not math.isfinite(self.toughness):
            raise ValueError("forman needs the toughness")

    def range_at_zero(self, low: Any, high: Any) -> np.ndarray:
        """K_max (1 − R)^γ: the range with R = 0 that grows the crack as much."""
        top, bottom = np.maximum(np.asarray(high, float), 0.0), np.maximum(np.asarray(low, float), 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            R = np.where(top > 0.0, bottom / np.where(top > 0.0, top, 1.0), 0.0)
        return np.asarray(top * np.maximum(1.0 - R, 0.0) ** self.gamma)

    def __call__(self, low: Any, high: Any) -> np.ndarray:
        """Growth of a cycle between K_min and K_max; ``inf`` from the toughness on."""
        d, top = self.range_at_zero(low, high), np.maximum(np.asarray(high, float), 0.0)
        grows = (d > self.threshold) & (d > 0.0)
        x = np.maximum(d, self.of[0]) if self.inside else d
        out = self.rate * np.where(grows, x / self.at, 0.0) ** self.m
        if self.forman:
            left = (1.0 - np.maximum(np.asarray(low, float), 0.0) / np.where(top > 0.0, top, 1.0)) * (
                1.0 - top / self.toughness)
            with np.errstate(divide="ignore", invalid="ignore"):
                out = np.where(grows & (left > 0.0), out / np.where(left > 0.0, left, 1.0), out)
        return np.asarray(np.where(self.ends(low, high), np.inf, out))

    def ends(self, low: Any, high: Any) -> np.ndarray:
        """The cycle breaks the part, or with ``inside`` is beyond the data."""
        broken = np.asarray(high, float) >= self.toughness
        return np.asarray(broken | (self.range_at_zero(low, high) > self.of[1]) if self.inside else broken)


@cite("wheeler_1972", note="the equation as everyone writes it; not read")
@dataclass(frozen=True)
class Retardation:
    """Wheeler's exponent ``p``, the yield stress ``flow`` and ``zone``, the plastic zone over (K_max/σ_y)²: 1/π in
    plane stress and 1/(3π) in plane strain (twice Irwin's radius). An exponent belongs to the zone it was fitted with.
    """

    exponent: float
    flow: float
    zone: float = 1.0 / math.pi

    def __post_init__(self) -> None:
        if not all(math.isfinite(v) and v > 0.0 for v in (self.exponent, self.flow, self.zone)):
            raise ValueError("exponent, yield stress and zone are positive numbers")

    def reach(self, high: Any) -> np.ndarray:
        """Length of the plastic zone of a cycle."""
        return np.asarray(self.zone * (np.maximum(np.asarray(high, float), 0.0) / self.flow) ** 2)


@dataclass
class GrowthCurve:
    """``rounds`` and ``length`` at the points of the integration, the largest cycle there (``low``, ``high``: its
    K_min and K_max). ``ended``: ``length`` (asked for), ``toughness``, ``data`` (beyond the law, with ``inside``) or
    ``arrest``: from there on no cycle grows the crack; ``life`` is then inf. ``passes`` that were followed."""

    rounds: np.ndarray
    length: np.ndarray
    low: np.ndarray
    high: np.ndarray
    ended: str
    passes: int = 0
    events: list[dict[str, Any]] = field(default_factory=list)

    @property
    def life(self) -> float:
        return math.inf if self.ended == "arrest" else float(self.rounds[-1])


def turn_of_the_crack(K1: float, K2: float) -> float:
    """Angle [rad] by which a crack turns under K_I and K_II, from the axis 1 ahead of it towards the axis 2 (its side
    b): at right angles to the largest stress around the tip (Erdogan and Sih). K_II > 0 turns it towards side a."""
    if K2 == 0.0:
        return 0.0
    if not K1 > 0.0 and not math.isfinite(K1):
        raise ValueError("K_I is a finite number")
    return 2.0 * math.atan2(-2.0 * K2, K1 + math.sqrt(K1 * K1 + 8.0 * K2 * K2))


def kinked(K1: Any, K2: Any, turn: float) -> np.ndarray:
    """K_I of the crack at the beginning of a branch with the angle ``turn``: √(2πr) times the hoop stress there."""
    c, s = math.cos(0.5 * turn), math.sin(0.5 * turn)
    return np.asarray(c ** 3 * np.asarray(K1, float) - 3.0 * c * c * s * np.asarray(K2, float))


def _worst(law: GrowthLaw, groups: Sequence[CycleGroup]) -> tuple[float, float]:
    """The cycle with the largest K_max."""
    C = np.concatenate([c for _, c in groups])
    return (0.0, 0.0) if not len(C) else (float(C[k := int(np.argmax(C[:, 1])), 0]), float(C[k, 1]))


def _over(law: GrowthLaw, groups: Sequence[CycleGroup]) -> bool:
    return any(bool(law.ends(c[:, 0], c[:, 1]).any()) for _, c in groups)


def _edge(test: Callable[[float], bool], a: float, b: float) -> float:
    """Where a test that is false at ``a`` and true at ``b`` turns."""
    for _ in range(60):
        c = 0.5 * (a + b)
        a, b = (a, c) if test(c) else (c, b)
    return 0.5 * (a + b)


def grow(cycles: Callable[[float], Sequence[CycleGroup]], law: GrowthLaw, start: float, end: float,
         after: Retardation | None = None, panels: int = 400, change: float = 0.1, most: int = 200_000) -> GrowthCurve:
    """Rounds from the length ``start`` to ``end`` or to the toughness (module notes). ``cycles(a)``: the groups of a
    round at that length. With overloads (``after``) at most ``most`` passes are followed; more raise RuntimeError."""
    if not 0.0 <= start < end or not math.isfinite(end):
        raise ValueError("a crack grows from one length to a larger one")
    a = np.linspace(start, end, panels + 1) if start == 0.0 or end / start < 1.5 else np.geomspace(start, end,
                                                                                                    panels + 1)
    if _over(law, cycles(start)):
        low, high = _worst(law, cycles(start))
        why = "toughness" if high >= law.toughness else "data"
        return GrowthCurve(np.zeros(1), a[:1], np.array([low]), np.array([high]), why)
    ended, stop = "length", next((k for k in range(1, len(a)) if _over(law, cycles(float(a[k])))), None)
    if stop is not None:
        last = _edge(lambda x: _over(law, cycles(x)), float(a[stop - 1]), float(a[stop]))
        a = np.r_[a[:stop], last * (1.0 - 1e-12)] if last * (1.0 - 1e-12) > a[stop - 1] else a[:stop]
        ended = "toughness" if _worst(law, cycles(last * (1.0 + 1e-9)))[1] >= law.toughness else "data"
    return _even(cycles, law, a, ended) if after is None else _followed(cycles, law, a, ended, after, change, most)


def _even(cycles: Callable[[float], Sequence[CycleGroup]], law: GrowthLaw, a: np.ndarray, ended: str) -> GrowthCurve:
    """∫ da/g(a)."""
    def g(x: float) -> float:
        return float(sum(n * law(c[:, 0], c[:, 1]).sum() for n, c in cycles(x)))
    x, w = np.polynomial.legendre.leggauss(3)
    N, worst = [0.0], [_worst(law, cycles(float(a[0])))]
    for lo, hi in zip(a, a[1:], strict=False):
        rates = [g(float(0.5 * (lo + hi) + 0.5 * (hi - lo) * t)) for t in x]
        if min(rates) <= 0.0:
            ended = "arrest"
            break
        N.append(N[-1] + 0.5 * (hi - lo) * float(np.dot(w, 1.0 / np.array(rates))))
        worst.append(_worst(law, cycles(float(hi))))
    W = np.array(worst)
    return GrowthCurve(np.array(N), a[:len(N)], W[:, 0], W[:, 1], ended)


class _Follower:
    """The crack under cycles one after the other: its length ``a`` and the end ``z`` of the farthest plastic zone."""

    def __init__(self, cycles: Callable[[float], Sequence[CycleGroup]], law: GrowthLaw, after: Retardation,
                 a: np.ndarray, change: float, most: int) -> None:
        self.cycles, self.law, self.after, self.change, self.most = cycles, law, after, change, most
        self.end, self.scale, self.passes = float(a[-1]), float(a[-1] - a[0]) / 25.0, 0

    def once(self, a: float, z: float, c: np.ndarray) -> tuple[float, float]:
        """One pass of a group whose cycles are ``c`` at ``a``."""
        self.passes += 1
        if self.passes > self.most:
            raise RuntimeError(f"more than {self.most} passes of the programme had to be followed")
        rate, reach = self.law(c[:, 0], c[:, 1]), self.after.reach(c[:, 1])
        for d, r in zip(rate.tolist(), reach.tolist(), strict=True):
            left = z - a
            if r > 0.0 and d > 0.0:
                a += d if r >= left or left <= 1e-12 * a else d * (r / left) ** self.after.exponent
            z = max(z, a + r)
        return a, z

    def group(self, a: float, z: float, k: int, n: float) -> tuple[float, float, float]:
        """``n`` passes of group k; (a, z, passes done): fewer if the end of the crack comes first, and then with the
        part of the last pass that it took to get there."""
        done, leap = 0.0, 8.0
        while done < n and a < self.end:
            a1, z1 = self.once(a, z, self.cycles(a)[k][1])
            d, done = a1 - a, done + 1.0
            if d <= 0.0:
                return a1, z1, n
            if a1 >= self.end:
                return self.end, z1, done - (a1 - self.end) / d
            if done >= n:
                return a1, z1, done
            renewed = z1 > z
            a, z = a1, z1
            m = min(leap, n - done, (self.end - a) / d, self.scale / d)
            while m >= 2.0:
                b = a + m * d
                y = b + (z - a) if renewed else z
                b1, y1 = self.once(b, y, self.cycles(min(b, self.end))[k][1])
                e, off = b1 - b, abs(b1 - b - d) / d
                if off <= self.change and (y1 > y) == renewed:
                    go = 0.5 * m * (d + e)
                    if a + go >= self.end:
                        return self.end, z, done + m * (self.end - a) / go
                    a, z, done = a + go, (z + go if renewed else z), done + m
                    leap = m * min(3.0, max(0.5, 0.7 * self.change / max(off, 1e-12)))
                    break
                m, leap = 0.5 * m, 0.5 * m
        return a, z, done

    def round(self, a: float, z: float) -> tuple[float, float, float]:
        """A round of the programme; the share of it that was done when the crack reached its end."""
        groups = self.cycles(a)
        total, gone = sum(n for n, _ in groups), 0.0
        for k, (n, c) in enumerate(groups):
            if not len(c):
                gone += n
                continue
            a, z, done = self.group(a, z, k, n)
            gone += done
            if a >= self.end:
                return a, z, gone / total
        return a, z, 1.0


def _followed(cycles: Callable[[float], Sequence[CycleGroup]], law: GrowthLaw, lengths: np.ndarray, ended: str,
              after: Retardation, change: float, most: int) -> GrowthCurve:
    f = _Follower(cycles, law, after, lengths, change, most)
    a, z, N, leap = float(lengths[0]), 0.0, 0.0, 4.0
    A, R = [a], [0.0]

    def keep(length: float, rounds: float) -> None:
        A.append(length)
        R.append(rounds)
    while a < f.end:
        a1, z1, share = f.round(a, z)
        if a1 <= a:
            ended = "arrest"
            break
        N, d, before, a, z = N + share, a1 - a, z - a, a1, z1
        keep(a, N)
        if a >= f.end or abs((z - a) - before) > 0.02 * max(z - a, 1e-300):              # not yet the same every round
            continue
        m = float(math.floor(min(leap, (f.end - a) / d, f.scale / d)))
        while m >= 2.0:
            b = a + m * d
            b1, _, part = f.round(b, b + z - a) if b < f.end else (b, z, 0.0)
            if part < 1.0:
                m = float(math.floor(0.5 * m))
                continue
            e = b1 - b
            if (off := abs(e - d) / d) <= change:
                go = 0.5 * m * (d + e)
                part = min(1.0, (f.end - a) / go)
                a, z, N = min(a + go, f.end), z + go, N + m * part
                keep(a, N)
                leap = m * min(3.0, max(0.5, 0.7 * change / max(off, 1e-12)))
                break
            m = float(math.floor(0.5 * m))
            leap = max(m, 2.0)
    W = np.array([_worst(law, cycles(x)) for x in A])
    return GrowthCurve(np.array(R), np.array(A), W[:, 0], W[:, 1], ended, f.passes)
