"""What a calculated number may be off by: one share for every source of error, never one number for all of them.

**Shares** (:data:`SOURCES`). ``discretization``: the cells. ``algebraic``: the equations are not solved exactly.
``time steps``: a path in finite steps. ``input``: scatter of the numbers that went in. ``measurement``: of what the
number is compared with. ``model form``: what the equations leave out. A share is known, by a bound, an estimate or a
judgement with its reason, or it is *unknown*, and then it says so; it is never zero because nobody looked.
``geometry``: what was left out of the drawing or changed in it; it stands in a budget only when something was
(:data:`SOMETIMES`).

**Adding.** Shares are added as they are. Errors of one calculation have no reason to cancel, and nothing here is a
standard deviation. Shares that are independent of each other may be put together as the root of the sum of their
squares, if the caller names them and writes down why (``independent``).

**Verdict** (:meth:`ErrorBudget.verdict`). PASS if the number and all known shares stay within the limit *and* every
unknown share was accepted by name with a reason; those stay in the answer. FAIL if the number misses the limit even
with all known shares in its favour. UNVERIFIED in between. An estimate is no bound, so a PASS is no proof.

**Three meshes or more** (:func:`mesh_study`). With f(h) = f₀ + a h^p on three meshes h₁ < h₂ < h₃ the observed order p
follows from ::

    (f₃ − f₂)/(f₂ − f₁) = r₂₁^p (r₃₂^p − 1)/(r₂₁^p − 1) ,        r₂₁ = h₂/h₁ ,  r₃₂ = h₃/h₂ ,

which has one root p > 0 if the quotient is larger than ln r₃₂/ln r₂₁, and none otherwise. Then f₀ = f₁ − (f₂ − f₁)/
(r₂₁^p − 1), and the uncertainty is ``safety`` (1.25) times |f₁ − f₀|, the grid convergence index of Roache, with an
order that is not higher than the method allows; with three meshes, whose order nothing confirms, not higher than the
lowest one of the method. It is given only where the numbers *behave* like that law, because on
three meshes any three numbers have some order:

* with three meshes, the observed order lies in the range that the method allows for this number (``formal``), a
  quarter of it wider;
* with four or more, the orders of the two finest triples agree within :data:`AGREE` of the larger one. That also covers
  a solution with a sharp corner, which converges slowly but steadily.

Numbers that go to and fro, move apart, or settle at no order have an unknown discretization error.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED

__all__ = ["AGREE", "KNOWN_BY", "SOMETIMES", "SOURCES", "ErrorBudget", "MeshStudy", "Share", "mesh_study"]

SOURCES = ("discretization", "algebraic", "time steps", "input", "measurement", "model form")
SOMETIMES = ("geometry",)
KNOWN_BY = ("bound", "estimate", "judged", "unknown")
AGREE = 0.25
_SAME = 1e-10                                                         # of the size of the numbers: rounding


@dataclass(frozen=True)
class Share:
    """One source of error of a number: its ``size`` ≥ 0 in the unit of the number (None: unknown), how it is ``known``
    (:data:`KNOWN_BY`) and the ``basis`` in words, also why it is unknown."""

    source: str
    size: float | None
    known: str
    basis: str

    def __post_init__(self) -> None:
        if self.source not in SOURCES + SOMETIMES:
            raise ValueError(f"a share of the error is one of {', '.join(SOURCES + SOMETIMES)}, got {self.source!r}")
        if self.known not in KNOWN_BY or (self.known == "unknown") != (self.size is None):
            raise ValueError(f"{self.source}: known by {', '.join(KNOWN_BY[:3])} with a size, or unknown without one")
        if self.size is not None and not (math.isfinite(self.size) and self.size >= 0.0):
            raise ValueError(f"{self.source}: a finite size ≥ 0, got {self.size!r}")
        if len(self.basis.strip()) < 4:
            raise ValueError(f"{self.source}: say in words where this comes from")

    @staticmethod
    def unknown(source: str, why: str) -> Share:
        return Share(source, None, "unknown", why)


@dataclass(frozen=True)
class ErrorBudget:
    """A ``value`` with its ``shares``, at most one for each source; sources without one are unknown. ``independent``:
    sources whose shares go together as the root of the sum of squares → the reason, in one text for all of them."""

    value: float
    shares: tuple[Share, ...]
    independent: tuple[frozenset[str], str] | None = None

    def __post_init__(self) -> None:
        if not math.isfinite(self.value):
            raise ValueError(f"a finite value is needed, got {self.value!r}")
        names = [s.source for s in self.shares]
        if len(set(names)) < len(names):
            raise ValueError("one share for each source of error")
        there = {s.source: s for s in self.shares}
        missing = tuple(Share.unknown(k, "nobody has looked") for k in SOURCES if k not in there)
        object.__setattr__(self, "shares", tuple(sorted((*self.shares, *missing),
                                                        key=lambda s: (SOURCES + SOMETIMES).index(s.source))))
        if self.independent is not None:
            who, why = self.independent
            if len(who) < 2 or who - {s.source for s in self.shares if s.size is not None} or len(why.strip()) < 10:
                raise ValueError("independent: two known shares or more, and why they do not depend on each other")

    @property
    def total(self) -> float:
        """Sum of the known shares (module notes)."""
        size = {s.source: s.size for s in self.shares if s.size is not None}
        together = self.independent[0] if self.independent is not None else frozenset[str]()
        return sum(v for k, v in size.items() if k not in together) + math.sqrt(sum(size[k] ** 2 for k in together))

    @property
    def unknown(self) -> tuple[str, ...]:
        return tuple(s.source for s in self.shares if s.size is None)

    @property
    def interval(self) -> tuple[float, float]:
        """The value less and plus the known shares; the unknown ones are not in it."""
        return self.value - self.total, self.value + self.total

    def verdict(self, upper: float | None = None, lower: float | None = None,
                accepted: Mapping[str, str] | None = None) -> tuple[str, str]:
        """PASS, FAIL or UNVERIFIED (module notes) and why. ``accepted``: unknown share → the reason why it may be left
        out here."""
        if upper is None and lower is None:
            raise ValueError("a limit is needed: upper, lower or both")
        accepted = dict(accepted or {})
        for k, why in accepted.items():
            if k not in self.unknown or len(str(why).strip()) < 10:
                raise ValueError(f"accepted: {k!r} is no unknown share, or it has no reason")
        lo, hi = self.interval
        if (upper is not None and lo > upper) or (lower is not None and hi < lower):
            return FAIL, "it misses the limit whatever the known errors are"
        if (upper is not None and hi > upper) or (lower is not None and lo < lower):
            return UNVERIFIED, "the known errors reach the limit"
        open_ = [k for k in self.unknown if k not in accepted]
        if open_:
            return UNVERIFIED, f"unknown: {', '.join(open_)}"
        return PASS, "within the limit with all known errors" + (
            "; not in it: " + ", ".join(f"{k} ({why})" for k, why in accepted.items()) if accepted else "")


@dataclass(frozen=True)
class MeshStudy:
    """What the numbers of several meshes say, the finest first. ``behaviour``: ``order`` (they follow f₀ + a h^p),
    ``settled`` (they no longer change), ``no order``, ``to and fro``, ``apart``. ``order``: observed on the three
    finest meshes, ``before``: on the three before the finest. ``limit``: f₀. ``uncertainty``: of the finest number,
    None where the behaviour does not give one. ``why`` in words."""

    sizes: tuple[float, ...]
    values: tuple[float, ...]
    behaviour: str
    order: float | None
    before: float | None
    limit: float | None
    uncertainty: float | None
    why: str
    notes: tuple[str, ...] = field(default=())

    @property
    def share(self) -> Share:
        """The discretization error of the number on the finest mesh."""
        return Share.unknown("discretization", self.why) if self.uncertainty is None else Share(
            "discretization", self.uncertainty, "estimate", self.why)


def _order(h: Sequence[float], f: Sequence[float]) -> tuple[str, float | None]:
    """(behaviour, order) of three meshes, the finest first."""
    a, b = f[1] - f[0], f[2] - f[1]
    r, s = math.log(h[1] / h[0]), math.log(h[2] / h[1])
    if a == 0.0 or b == 0.0:
        return ("settled", None) if a == b else ("no order", None)
    q = b / a
    if q < 0.0:
        return "to and fro", None
    if q <= s / r:
        return "apart", None

    def g(p: float) -> float:                                                   # grows with p; ln q at the root
        return p * r + math.log(math.expm1(p * s) / math.expm1(p * r)) - math.log(q)
    lo, hi = 1e-9, 1.0
    while g(hi) < 0.0 and hi < 200.0:
        lo, hi = hi, 2.0 * hi
    for _ in range(200):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if g(m) < 0.0 else (lo, m)
        if hi - lo <= 1e-13 * hi:
            break
    return "order", 0.5 * (lo + hi)


def mesh_study(sizes: Sequence[float], values: Sequence[float], formal: tuple[float, float] | None = None,
               safety: float = 1.25) -> MeshStudy:
    """``values`` of one number on three meshes or more with cells of the ``sizes`` (any order). ``formal``: smallest
    and largest order that the method has for such a number on a smooth solution. Module notes."""
    h, f = np.asarray(sizes, float), np.asarray(values, float)
    if h.ndim != 1 or h.shape != f.shape or len(h) < 3 or not (np.isfinite(h).all() and np.isfinite(f).all()):
        raise ValueError("a mesh study needs finite numbers from three meshes or more")
    if not (h > 0.0).all() or len(np.unique(h)) < len(h):
        raise ValueError("a mesh study needs meshes of different sizes > 0")
    if formal is not None and not 0.0 < formal[0] <= formal[1]:
        raise ValueError(f"formal: smallest and largest order > 0, got {formal}")
    if not safety >= 1.0:
        raise ValueError("a safety factor is 1 or more")
    k = np.argsort(h)
    H, F = tuple(map(float, h[k])), tuple(map(float, f[k]))
    ratio = min(b / a for a, b in zip(H, H[1:], strict=False))
    notes = (f"neighbouring meshes differ by a factor of {ratio:.3g} only; from 1.3 on orders can be told from noise",
             ) if ratio < 1.3 else ()
    size = max(abs(v) for v in F)

    def answer(behaviour: str, why: str, order: float | None = None, before: float | None = None,
               limit: float | None = None, uncertainty: float | None = None) -> MeshStudy:
        return MeshStudy(H, F, behaviour, order, before, limit, uncertainty, why, notes)
    spread = max(F[:3]) - min(F[:3])
    if spread <= _SAME * size or size == 0.0:
        return answer("settled", "the numbers of the three finest meshes are the same up to rounding", limit=F[0],
                      uncertainty=safety * spread + _SAME * size)
    kind, p = _order(H[:3], F[:3])
    before = _order(H[1:4], F[1:4])[1] if len(H) > 3 else None
    if p is None:
        return answer(kind, {"to and fro": "the numbers go to and fro from mesh to mesh",
                             "apart": "the numbers move apart as the cells become smaller, or no closer",
                             "no order": "two of the three finest meshes give the same number, the third another one"
                             }.get(kind, kind), before=before)
    limit = F[0] - (F[1] - F[0]) / math.expm1(p * math.log(H[1] / H[0]))
    if len(H) > 3:
        steady = before is not None and abs(p - before) <= AGREE * max(p, before)
    else:
        steady = formal is not None and 0.75 * formal[0] <= p <= 1.25 * formal[1]
    if not steady:
        told = f"the observed order is {p:.2g}"
        told += f", {before:.2g} on the coarser meshes" if before is not None else ""
        told += "" if formal is None else f", and {formal[0]:g} to {formal[1]:g} belong to a smooth solution"
        return answer("no order", told + "; the meshes are too coarse for this number, or it has no order", p, before,
                      limit)
    used = p if formal is None else min(p, formal[1] if len(H) > 3 else formal[0])
    u = safety * abs(F[1] - F[0]) / math.expm1(used * math.log(H[1] / H[0]))
    return answer("order", f"{len(H)} meshes, observed order {p:.3g}" + (f" ({before:.3g} before)" if before else "")
                  + f"; {safety:g} times the distance to the extrapolated value", p, before, limit, u)
