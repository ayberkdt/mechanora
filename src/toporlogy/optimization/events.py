"""Where a response has no derivative, and how to tell (WP15-T4).

Yielding, contact, damage and changes of a mode divide the designs into regions. Inside a region a response is smooth;
on the border one of these holds:

====================  ==============================================================================================
``smooth``            both sides have the same derivative
``piecewise smooth``  smooth at this design, but another region begins within the range looked at
``directional``       continuous, with two derivatives: an adjoint returns one of them
``discontinuous``     the response jumps; whatever an adjoint returns, it is not the change of the response
``undefined``         the difference quotient does not settle: a vertical tangent, or an oscillation
====================  ==============================================================================================

What the usual events do (measured in ``tests/toporlogy/test_events.py``):

=========================================  ============================  ====================================
Event at the design                        Response                      Class
=========================================  ============================  ====================================
a contact closes                           compliance                    directional
a point begins to yield                    displacement, plastic strain  directional
a point begins to soften                   stress                        directional
two eigenvalues cross                      the smaller one               directional
two eigenvalues cross                      KS sum of both                smooth
the load reaches a limit point             displacement                  discontinuous
=========================================  ============================  ====================================

:func:`classify` decides from values of the response along one direction, whatever the physics behind it. It needs about
seventeen evaluations and says nothing about other directions. For a load history
:class:`~toporlogy.optimization.history_adjoint.SolvedHistory` counts the points next to a switch and looks for jumps
inside the steps by itself; it raises :class:`DerivativeRefused` where the path jumps.

A central difference returns the mean of the two sides. At a kink it can therefore confirm a derivative that is wrong on
either side; that is why the two sides are kept apart here.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Hashable
from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = ["CLASSES", "DerivativeRefused", "Directional", "classify", "region_of"]

CLASSES = ("smooth", "piecewise smooth", "directional", "discontinuous", "undefined")

_FLAT = 1.3                          # largest over smallest |f(h) - f(0)| of the last three halvings: a jump below it
_STEEP = 0.9                         # exponent a of |f(h) - f(0)| ~ h^a below which there is no slope
_SETTLED = 0.05                      # change of the difference quotient over the last halving, relative to its scale


class DerivativeRefused(ArithmeticError):
    """The response has no derivative here that would describe its change."""


@dataclass(frozen=True)
class Directional:
    """What :func:`classify` found: the class, the derivatives of the two sides (nan where there is none), the step
    from the left limit to the right one, and the values it was read from."""

    label: str
    left: float
    right: float
    jump: float
    steps: np.ndarray                # h > 0, falling
    below: np.ndarray                # f(-h)
    above: np.ndarray                # f(+h)

    @property
    def derivative(self) -> float:
        """The derivative where there is one; :class:`DerivativeRefused` otherwise."""
        if self.label not in ("smooth", "piecewise smooth"):
            raise DerivativeRefused(f"{self.label}: left {self.left:.6g}, right {self.right:.6g}, jump {self.jump:.6g}")
        return 0.5 * (self.left + self.right)


def _side(h: np.ndarray, d: np.ndarray, scale: float, noise: float) -> tuple[str, float]:
    """Behaviour of d(h) = f(h) - f(0) for h -> 0: (finite | jump | undefined, slope)."""
    last = np.abs(d[-4:])
    if (last <= 2.0 * noise).all():
        return "finite", 0.0
    if (last <= 2.0 * noise).any():                                  # falls into the noise: too fast for a jump
        k = int(np.flatnonzero(np.abs(d) > 2.0 * noise)[-1])
        return "finite", float(d[k] / h[k])
    if last.max() <= _FLAT * last.min() and abs(np.sign(d[-4:]).sum()) == 4:
        return "jump", math.nan
    s, a = d / h, float(np.polyfit(np.log(h[-4:]), np.log(last), 1)[0])
    if a < _STEEP or abs(s[-1] - s[-2]) > _SETTLED * scale or abs(s[-2] - s[-3]) > 2.0 * _SETTLED * scale:
        return "undefined", math.nan
    return "finite", float(2.0 * s[-1] - s[-2])


def classify(f: Callable[[float], float], span: float, levels: int = 8, tol: float = 1e-2, noise: float | None = None,
             pieces: Callable[[float], Hashable] | None = None) -> Directional:
    """Class of the function ``f`` at 0 from its values at 0 and ±``span`` · 2⁻ᵏ, k < ``levels``.

    ``tol``: difference of the two slopes, relative to the steepest quotient seen, that counts as a kink. ``noise``:
    absolute error of ``f`` (default 1e-12 of its largest value). ``pieces(h)``: anything that names the region of the
    design at h, such as the set of yielding points; with it a smooth point near a border is told from one without."""
    if not (span > 0.0 and levels >= 5):
        raise ValueError("classify: span > 0 and at least five levels are required")
    h = float(span) * 2.0 ** -np.arange(levels)
    f0 = float(f(0.0))
    up, down = np.array([float(f(x)) for x in h]), np.array([float(f(-x)) for x in h])
    values = np.concatenate([[f0], up, down])
    if not np.isfinite(values).all():
        raise ValueError("classify: the response is not finite in the range")
    eps = 1e-12 * float(np.abs(values).max()) if noise is None else float(noise)
    scale = max(float(np.abs((up - f0) / h).max()), float(np.abs((down - f0) / h).max()), 1e-300)
    (kr, right), (kl, left) = _side(h, up - f0, scale, eps), _side(h, down - f0, scale, eps)
    left = -left
    gap = float((2.0 * up[-1] - up[-2]) - (2.0 * down[-1] - down[-2])) if "jump" in (kl, kr) else 0.0
    if "jump" in (kl, kr):
        label = "discontinuous"
    elif "undefined" in (kl, kr):
        label = "undefined"
    elif abs(right - left) > max(tol * scale, 8.0 * eps / h[-1]):
        label = "directional"
    elif pieces is not None and any(pieces(s * x) != pieces(0.0) for x in h for s in (1.0, -1.0)):
        label = "piecewise smooth"
    else:
        label = "smooth"
    return Directional(label, left, right, gap, h, down, up)


def region_of(*fields: Any) -> Hashable:
    """A name for the region a design lies in, from boolean fields such as "this point yielded in this step"."""
    return tuple(np.packbits(np.asarray(a, bool)).tobytes() for a in fields)
