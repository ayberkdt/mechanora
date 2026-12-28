"""Sandwich beams in three- and four-point bending: stiffness, the load at which each way of failing begins, which one
comes first, and the core as it was measured, not as a formula says.

>>> beam = SandwichBeam(section, 30.0, CoreData(S13=1.2, S23=0.8, cell=4.0), crush, faces=(400, 350))
>>> test = Bending(span=200.0, inner=0.0, pad=20.0)
>>> beam.stiffness(test), beam.modes(test), beam.first(test)
>>> beam.card(test, load=2500.0)                                                # what is known, what was not checked

**Stiffness.** The section (:class:`~toporlogy.core.sandwich.SandwichSection`) bends with D and shears with S per
width.
A load P on two rollers at the distance a (a = 0: one roller) between supports at the distance L, c = (L − a)/2 ::

    w = P c (3L² − 4c²)/(48 D b) + P c/(2 S b) ,

w the deflection in the middle. A narrow beam is free to curve across (``wide=False``: 1/D is a compliance of the whole
section), a wide one is not. The rollers press the faces into the core; that is not in w.

**Ways of failing**, each as the load P at which it begins:

===============  ====================================================================================  ============
name             condition                                                                             needs
===============  ====================================================================================  ============
face tension     mean stress of a face laminate = its strength in tension                              ``faces``
face compression mean stress of a face laminate = its strength in compression                          ``faces``
wrinkling        index 1 (:func:`~toporlogy.core.sandwich.wrinkling_index`), times ``knockdown``       core material
dimpling         index 1 (:func:`~toporlogy.core.sandwich.dimpling_index`), times ``knockdown``        ``core.cell``
core shear       P/(2 b d) = shear strength along the beam, d the distance of the faces' middles       ``core.S13``,
                                                                                                       or a curve
core crushing    mean pressure under the worst pad = strength of the ``crush`` curve                   ``crush``, pad
===============  ====================================================================================  ============

A way of failing whose data are missing is not left out: it stands in the list with no load and with what is missing,
and :meth:`SandwichBeam.first` says so. These are screening formulas for the begin of a failure. What a core does under
a roller while its face bends locally, and how these ways help each other, is not in them.

**The core as measured.** :class:`CoreCurve` takes points of a test, stress over strain, crushing or shear. It has no
default and no law behind it: honeycombs and foams differ by the direction, the density, the speed and the size of the
piece. Between its points it is straight, beyond the last one it ends. ``strength`` is its first peak, ``energy`` what
it takes up to a strain. With a ``shear`` curve the deflection follows it, since the shear force of these tests does
not depend on the stiffness: w = bending + γ(P/(2 b d)) c t_c/d, γ the strain of the core (:meth:`SandwichBeam.curve`).

**Map.** :func:`failure_map` gives the load and the first way of failing over the thicknesses of face and core.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.sandwich import CoreData, SandwichSection

__all__ = ["Bending", "CoreCurve", "FailureMap", "SandwichBeam", "Way", "failure_map"]

WAYS = ("face tension", "face compression", "wrinkling", "dimpling", "core shear", "core crushing")


@dataclass(frozen=True)
class CoreCurve:
    """A measured curve of a core (module notes): nominal ``stress`` over nominal ``strain``, both positive, from
    (0, 0) or a point near it. ``source``: which test, which direction."""

    strain: tuple[float, ...]
    stress: tuple[float, ...]
    source: str = ""

    def __post_init__(self) -> None:
        e, s = (tuple(float(v) for v in q) for q in (self.strain, self.stress))
        if e and e[0] > 0.0:
            e, s = (0.0, *e), (0.0, *s)
        object.__setattr__(self, "strain", e)
        object.__setattr__(self, "stress", s)
        if len(e) < 3 or len(e) != len(s) or not (np.diff(e) > 0.0).all() or min(s) < 0.0 or s[1] <= 0.0:
            raise ValueError("a curve needs two measured points or more, strains that rise and stresses above 0")

    @property
    def strength(self) -> float:
        """The first peak; the largest stress if there is none."""
        s = np.array(self.stress)
        fall = np.flatnonzero(np.diff(s) < 0.0)
        return float(s[fall[0]] if len(fall) else s[-1])

    def stress_at(self, strain: Any) -> Any:
        """The stress; nan beyond the last point."""
        return np.interp(strain, self.strain, self.stress, left=np.nan, right=np.nan)

    def strain_at(self, stress: float) -> float:
        """The strain at which the ``stress`` is first reached; nan above the first peak, since a load that is held
        there finds no equilibrium."""
        s, e = np.array(self.stress), np.array(self.strain)
        if stress > self.strength * (1.0 + 1e-12):
            return math.nan
        k = int(np.argmax(s >= stress * (1.0 - 1e-12)))
        if k == 0:
            return 0.0
        return float(e[k - 1] + (e[k] - e[k - 1]) * min(1.0, (stress - s[k - 1]) / (s[k] - s[k - 1])))

    def energy(self, strain: float) -> float:
        """Work per volume up to ``strain``, straight lines between the points."""
        if not 0.0 <= strain <= self.strain[-1]:
            raise ValueError(f"the test ends at the strain {self.strain[-1]:g}")
        e = np.array([v for v in self.strain if v < strain] + [strain])
        return float(np.trapezoid(np.interp(e, self.strain, self.stress), e))


@dataclass(frozen=True)
class Bending:
    """A bending test: ``span`` between the supports, ``inner`` between the two load rollers (0: one), ``pad``: length
    of the beam over which a roller or its plate presses, one number or (load, support)."""

    span: float
    inner: float = 0.0
    pad: float | tuple[float, float] | None = None

    def __post_init__(self) -> None:
        if not 0.0 <= self.inner < self.span:
            raise ValueError("0 <= inner < span")

    @property
    def arm(self) -> float:
        """From a support to the next load."""
        return 0.5 * (self.span - self.inner)


@dataclass(frozen=True)
class Way:
    """One way of failing: ``load`` at which it begins (None: not checked) and what is ``missing`` for it."""

    name: str
    load: float | None
    missing: str = ""


@dataclass(frozen=True)
class SandwichBeam:
    """A beam with the ``section`` along its length (axis x of the laminate). ``faces``: strengths (tension,
    compression) of a face laminate, as mean stresses. ``knockdown`` <= 1 of wrinkling and dimpling, from tests."""

    section: SandwichSection
    width: float
    core: CoreData | None = None
    crush: CoreCurve | None = None
    shear: CoreCurve | None = None
    faces: tuple[float, float] | None = None
    knockdown: float = 1.0
    wide: bool = False

    def __post_init__(self) -> None:
        if not self.width > 0.0 or not 0.0 < self.knockdown <= 1.0:
            raise ValueError("a width above 0 and 0 < knockdown <= 1")
        if self.core is not None and self.shear is not None and self.core.S13 is not None:
            raise ValueError("the shear strength is given twice: S13 and a curve")

    # -------------------------------------------------------------------------------------------- the section
    @property
    def distance(self) -> float:
        """Between the middles of the faces."""
        t, c = self.section.laminate.thicknesses, self.section.core
        return float(0.5 * t[:c].sum() + t[c] + 0.5 * t[c + 1:].sum())

    def _stiff(self) -> tuple[float, float, np.ndarray]:
        """D and S along the beam per width, and the generalised strains (6,) for a unit moment per width."""
        s = LaminateSection(self.section.laminate)
        C = s.matrix[:6, :6]
        if self.wide:                                                  # no curvature across, free to stretch
            keep = [0, 1, 2, 3]
            e = np.zeros(6)
            e[keep] = np.linalg.solve(C[np.ix_(keep, keep)], [0.0, 0.0, 0.0, 1.0])
        else:
            e = np.linalg.solve(C, [0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
        return 1.0 / float(e[3]), 1.0 / float(np.linalg.inv(s.shear_stiffness)[0, 0]), e

    def bending_part(self, test: Bending) -> float:
        """Deflection in the middle by bending, per load."""
        c, L = test.arm, test.span
        return c * (3.0 * L * L - 4.0 * c * c) / (48.0 * self._stiff()[0] * self.width)

    def shear_part(self, test: Bending) -> float:
        """Deflection in the middle by shear, per load."""
        return test.arm / (2.0 * self._stiff()[1] * self.width)

    def stiffness(self, test: Bending) -> float:
        """Load over the deflection in the middle, at the start."""
        return 1.0 / (self.bending_part(test) + self.shear_part(test))

    def curve(self, test: Bending, loads: Any) -> np.ndarray:
        """Deflections in the middle for ``loads``, the core sheared as its ``shear`` curve says; nan where the curve
        has its peak behind it."""
        if self.shear is None:
            raise ValueError("this needs a measured shear curve of the core (shear=CoreCurve(...))")
        P = np.asarray(loads, float)
        tau = P / (2.0 * self.width * self.distance)
        slide = np.array([self.shear.strain_at(float(v)) for v in tau.ravel()]).reshape(P.shape)
        return np.asarray(P * self.bending_part(test)
                          + slide * test.arm * self.section.core_thickness / self.distance)

    # ------------------------------------------------------------------------------------------- ways of failing
    def modes(self, test: Bending) -> list[Way]:
        """All ways of failing (module notes), in the order of the table."""
        b, d, lam = self.width, self.distance, self.section.laminate
        m = 0.5 * test.arm / b                                                       # moment per width and load
        N = self.section.face_resultants(self._stiff()[2] * m)                       # (2, 3)
        t = np.array([lam.thicknesses[:self.section.core].sum(), lam.thicknesses[self.section.core + 1:].sum()])
        mean = N[:, 0] / t

        def least(v: Any) -> float:
            q = np.asarray(v, float)
            q = q[q > 0.0]
            return float(q.min()) if len(q) else math.inf
        out = []
        for k, name in enumerate(WAYS[:2]):
            if self.faces is None:
                out.append(Way(name, None, "the strengths of the faces"))
            else:
                sign = 1.0 if k == 0 else -1.0
                out.append(Way(name, least([self.faces[k] / v for v in sign * mean if v > 0.0])))
        out.append(Way(WAYS[2], self.knockdown / float(self.section.wrinkling(N).index)))
        cell = None if self.core is None else self.core.cell
        out.append(Way(WAYS[3], None, "the cells of the core (core.cell)") if cell is None else
                   Way(WAYS[3], self.knockdown / float(self.section.dimpling(N, cell).max())))
        S, gone = self._core_shear()
        out.append(Way(WAYS[4], None, gone) if S is None else Way(WAYS[4], 2.0 * b * d * S))
        if self.crush is None or test.pad is None:
            none = [v for v, q in (("a measured crush curve", self.crush), ("the length of the pads", test.pad))
                    if q is None]
            out.append(Way(WAYS[5], None, " and ".join(none)))
        else:
            load, support = test.pad if isinstance(test.pad, tuple) else (test.pad, test.pad)
            share = max((0.5 if test.inner > 0.0 else 1.0) / load, 0.5 / support)
            out.append(Way(WAYS[5], self.crush.strength * b / share))
        return out

    def _core_shear(self) -> tuple[float | None, str]:
        """The shear strength of the core along the beam, or what is missing for it."""
        if self.shear is not None:
            return self.shear.strength, ""
        if self.core is None or self.core.S13 is None:
            return None, "the shear strength of the core (core.S13 and S23, or a curve)"
        turned = abs(math.remainder(self.section.laminate.plies[self.section.core].angle, 180.0))
        if turned < 1.0:
            return self.core.S13, ""
        if turned > 89.0:
            return self.core.S23, ""
        return None, f"the shear strength of the core at {turned:g} degrees to its ribbon"

    def first(self, test: Bending) -> tuple[Way, list[Way]]:
        """The way of failing with the smallest load, and those that were not checked."""
        ways = self.modes(test)
        known = [(w.load, w) for w in ways if w.load is not None]
        least = min(v for v, _ in known)
        return next(w for v, w in known if v <= least * (1.0 + 1e-9)), [w for w in ways if w.load is None]

    def card(self, test: Bending, load: float) -> dict[str, Any]:
        """The beam under a ``load`` in short: deflection, reserve (load of the failure over the load) of every way,
        and what was not checked."""
        ways = self.modes(test)
        first, open_ = self.first(test)
        return {"span": test.span, "inner": test.inner, "load": load, "stiffness": self.stiffness(test),
                "deflection": load / self.stiffness(test),
                "by shear": self.shear_part(test) * self.stiffness(test),
                "reserve": {w.name: None if w.load is None else w.load / load for w in ways},
                "first": first.name, "not checked": {w.name: w.missing for w in open_},
                "core curves": [c.source or "no source given" for c in (self.crush, self.shear) if c is not None]}


@dataclass(frozen=True)
class FailureMap:
    """Loads (faces, cores) and the number of the way in :data:`WAYS` that comes first, over the thicknesses of the
    ``faces`` and the ``cores``; ``missing``: ways that were not checked anywhere."""

    faces: np.ndarray
    cores: np.ndarray
    load: np.ndarray
    way: np.ndarray
    missing: tuple[str, ...]

    def text(self) -> str:
        """The map with one letter for each way, thick faces above."""
        letters = "TCWDSP"
        rows = [f"{t:>10.4g} " + "".join(letters[k] for k in row) for t, row in zip(self.faces[::-1], self.way[::-1],
                                                                                   strict=True)]
        used = sorted(set(self.way.ravel().tolist()))
        return "\n".join([f"face \\ core {self.cores[0]:.4g} ... {self.cores[-1]:.4g}", *rows,
                          ", ".join(f"{letters[k]}: {WAYS[k]}" for k in used),
                          *([f"not checked: {', '.join(self.missing)}"] if self.missing else [])])


def failure_map(beam: SandwichBeam, test: Bending, faces: Sequence[float], cores: Sequence[float]) -> FailureMap:
    """The beam with other thicknesses: each face scaled to one of ``faces``, the core to one of ``cores``."""
    lam, c = beam.section.laminate, beam.section.core
    load, way = np.zeros((len(faces), len(cores))), np.zeros((len(faces), len(cores)), int)
    missing: tuple[str, ...] = ()
    for i, tf in enumerate(faces):
        for j, tc in enumerate(cores):
            plies = []
            for k, p in enumerate(lam.plies):
                own = lam.thicknesses[:c].sum() if k < c else lam.thicknesses[c + 1:].sum()
                plies.append(Ply(p.material, p.angle, float(tc) if k == c else float(p.thickness * tf / own),
                                 p.alpha, p.rho))
            other = SandwichBeam(SandwichSection(Laminate(tuple(plies)), c), beam.width, beam.core, beam.crush,
                                 beam.shear, beam.faces, beam.knockdown, beam.wide)
            first, open_ = other.first(test)
            load[i, j], way[i, j] = first.load or 0.0, WAYS.index(first.name)
            missing = tuple(w.name for w in open_)
    return FailureMap(np.asarray(faces, float), np.asarray(cores, float), load, way, missing)
