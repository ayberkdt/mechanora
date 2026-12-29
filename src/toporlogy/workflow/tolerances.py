"""Tolerances of a drawing as random dimensions, and what they do to a part
(``docs/foundations/prereg/GP_G12a_tolerances.md``).

    zones = [Tolerance("thickness", -0.2, 0.2), Tolerance("hole", *deviations(8.0, "H11"))]
    space = random_dimensions(design, values, zones)                    # a ParameterSpace of toporlogy.optimization.uq
    r = through_tolerances(design, values, zones, response, draws=64)   # parts drawn, measured, summed up
    r.nominal, r.mean, r.spread, r.shares, r.beyond(limit)

A tolerance says what is accepted, not how the shop works. *normal*: the shop is centred, and the zone is ``reach``
standard deviations wide to each side of its middle (3: a capability of 1); what lies outside is sorted out, so the
distribution ends there. *uniform*: nothing is known but the zone. The probabilities that come out are no better than
this choice, and :class:`ToleranceResult` carries it.

**Two ways.** By derivatives: spread² = Σ (∂r/∂x_i · σ_i)², with derivatives from
:func:`~toporlogy.workflow.cad_motion.motions` or from differences; it costs a few calculations and also says how much
of the spread each dimension causes. By drawing: every part of a sample is drawn, meshed and calculated. Scrambled Sobol
points give the same mean and spread with fewer parts than points by lot where the response is smooth; a probability
needs draws beyond the limit in any case, and its interval says when there were too few.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np

from toporlogy.cad.parameters import CadDesign, Made
from toporlogy.optimization.uq import Estimate, Parameter, ParameterSpace, exceedance_probability

__all__ = ["FirstOrder", "Tolerance", "ToleranceResult", "first_order", "random_dimensions", "through_tolerances"]

SPREADS = ("normal", "uniform")


@dataclass(frozen=True)
class Tolerance:
    """Deviations of a dimension from its nominal value that are accepted, ``low`` to ``high`` in its own unit."""

    name: str
    low: float
    high: float
    spread: str = "normal"
    reach: float = 3.0

    def __post_init__(self) -> None:
        if self.spread not in SPREADS or not self.low < self.high or not self.reach > 0.0:
            raise ValueError(f"{self.name}: low < high, reach > 0, and a spread of {' or '.join(SPREADS)}")

    @property
    def middle(self) -> float:
        return 0.5 * (self.low + self.high)

    @property
    def sigma(self) -> float:
        """Standard deviation of what is accepted."""
        w = 0.5 * (self.high - self.low)
        if self.spread == "uniform":
            return w / math.sqrt(3.0)
        k = self.reach                                                                 # a normal that ends at ± k sigma
        phi = math.exp(-0.5 * k * k) / math.sqrt(2.0 * math.pi)
        return w / k * math.sqrt(1.0 - 2.0 * k * phi / math.erf(k / math.sqrt(2.0)))

    def around(self, nominal: float) -> Parameter:
        a, b = nominal + self.low, nominal + self.high
        if self.spread == "uniform":
            return Parameter.uniform(self.name, a, b, nominal=min(max(nominal, a), b), source="tolerance")
        m = nominal + self.middle
        return Parameter.normal(self.name, m, 0.5 * (b - a) / self.reach, (a, b), min(max(nominal, a), b),
                                source="tolerance")


def random_dimensions(design: CadDesign, values: Mapping[str, float], zones: Sequence[Tolerance]) -> ParameterSpace:
    """The toleranced dimensions as independent random numbers. The bounds of the design are bounds of what an optimizer
    may choose and do not cut the tolerances off."""
    known = {p.name for p in design.parameters if p.driven_by is None}
    names = [z.name for z in zones]
    if set(names) - known or len(set(names)) != len(names) or not names:
        raise ValueError(f"tolerances of free dimensions, each once; the design has {', '.join(sorted(known))}")
    own = {p.name: p.value for p in design.parameters} | dict(values)
    return ParameterSpace(tuple(z.around(float(own[z.name])) for z in zones))


@dataclass(frozen=True, eq=False)
class ToleranceResult:
    """``nominal``: the response of the part as drawn; ``values`` (n, d) of the drawn dimensions and ``responses`` (n,);
    ``mean`` and ``spread`` (standard deviation) of them; ``refused``: parts that could not be made, with their reasons:
    they count as beyond every limit. ``shares``: which part of the variance a linear fit gives to each dimension."""

    names: tuple[str, ...]
    zones: tuple[Tolerance, ...]
    nominal: float
    values: np.ndarray
    responses: np.ndarray
    refused: dict[int, str]
    method: str
    seed: int

    @property
    def good(self) -> np.ndarray:
        return self.responses[np.isfinite(self.responses)]

    @property
    def mean(self) -> float:
        return float(self.good.mean())

    @property
    def spread(self) -> float:
        return float(self.good.std(ddof=1))

    @property
    def shares(self) -> dict[str, float]:
        on = np.isfinite(self.responses)
        X = self.values[on] - self.values[on].mean(axis=0)
        s = X.std(axis=0)
        A = np.column_stack([X / s, np.ones(len(X))])
        c = np.linalg.lstsq(A, self.responses[on], rcond=None)[0][:-1]
        return {n: float(v) for n, v in zip(self.names, c * c / max(float((c * c).sum()), 1e-300), strict=True)}

    def beyond(self, limit: float, level: float = 0.95) -> Estimate:
        """How likely the response is above the limit, with an interval that holds for draws by lot (``method`` "mc");
        for the others it is on the safe side."""
        return exceedance_probability(np.where(np.isfinite(self.responses), self.responses, math.inf), limit, level)


def through_tolerances(design: CadDesign, values: Mapping[str, float], zones: Sequence[Tolerance],
                       response: Callable[[Made], float], draws: int = 64, method: str = "sobol", seed: int = 0
                       ) -> ToleranceResult:
    """Draw parts within their tolerances and ask for the response of each. A part that cannot be made, and a response
    that raises :class:`ValueError` or :class:`RuntimeError`, is a refusal."""
    space = random_dimensions(design, values, zones)
    s = space.sample(draws, method, seed)
    first = design.make(values)
    if not first.ok:
        raise ValueError(f"the part as drawn: {'; '.join(first.why)}")
    nominal = float(response(first))
    out, refused = np.full(draws, np.nan), {}
    draw = getattr(design, "beyond_bounds", design.make)
    for i in range(draws):
        made = draw({**values, **s.row(i)})
        if not made.ok:
            refused[i] = "; ".join(made.why)
            continue
        try:
            out[i] = float(response(made))
        except (ValueError, RuntimeError) as e:
            refused[i] = f"{type(e).__name__}: {e}"
    return ToleranceResult(tuple(z.name for z in zones), tuple(zones), nominal, s.values, out, refused, method, seed)


@dataclass(frozen=True)
class FirstOrder:
    """``mean``, ``spread`` and the ``shares`` of the variance."""

    mean: float
    spread: float
    shares: dict[str, float]


def first_order(nominal: float, slopes: Mapping[str, float], zones: Sequence[Tolerance]) -> FirstOrder:
    """Mean and spread by derivatives: r ≈ r₀ + Σ slope · deviation, with independent deviations."""
    lost = [z.name for z in zones if z.name not in slopes]
    if lost:
        raise ValueError(f"no slope for {', '.join(lost)}")
    v = {z.name: (slopes[z.name] * z.sigma) ** 2 for z in zones}
    total = sum(v.values())
    return FirstOrder(nominal + sum(slopes[z.name] * z.middle for z in zones), math.sqrt(total),
                      {k: q / total if total > 0.0 else 0.0 for k, q in v.items()})

