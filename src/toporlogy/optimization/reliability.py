"""How likely a design misses a limit when its loads, stiffness and strength scatter, as a constraint with a derivative,
and the test of the result with draws it has not seen (``docs/foundations/prereg/FD_O06_reliability.md``).

**Four questions that are often mixed up.** *Worst case*: the largest value over a list of cases
(:class:`~toporlogy.optimization.robust.Robust`, an aggregate over load cases). *Average behaviour*: mean, or mean plus
k standard deviations, over a fixed set of draws (:class:`~toporlogy.optimization.uq.ScenarioCompliance`). *Tail
average*: CVaR, the same class. *Probability*: how often a limit is missed, this module. A design that is good for one
is not good for another, and none of the numbers is better than the distributions that went in: a probability of 1e-6 is
one of the model, not of the world.

**The limit.** :class:`UncertainLimit` is a response of a linear static study with random factors on its load cases, one
on the stiffness and one on the strength. One factorisation serves all draws, because displacements add up:

    u(ξ) = Σ_k ξ_k U_k / ξ_E ,        g(x, ξ) = r(u(ξ)) / (limit · ξ_S) − 1 ≤ 0 .

**The constraint.** With ξ = T(z), z independent standard normal numbers (Gaussian copula, then the marginals), the
constraint "missed with probability Φ(−β) at most" is taken in its first-order form (:class:`ReliableResponse`)

    G_β(x) = max { g(x, T(z)) : |z| = β } ≤ 0 ,

the performance measure approach. At the maximiser z* the derivative is ∂g/∂x at fixed ξ* = T(z*) (the maximiser moves,
but that changes nothing in first order). If g is linear in z this is exact; the limit surface of a sum of normal loads
is, and that of a product of lognormal factors. Otherwise it is not: a surface that bends towards the origin fails more
often than Φ(−β), and two points at the same distance count twice.

**The test.** :func:`failure_probability` therefore draws. Plain Monte Carlo gives a Clopper–Pearson interval: no
failure in n draws does not mean no risk, the interval ends at about 3.7/n. For rare failures it draws around all most
likely points that were found, with a tenth of the draws from the distribution itself, so that no weight exceeds ten and
the interval of the mean can be believed. :func:`judge_probability` compares the interval with what was asked:
``holds``, ``violated``, or ``undecided``, which asks for more draws. """
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy import stats
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri
import torch

from toporlogy.optimization.compose import Displacement
from toporlogy.optimization.pareto import CaseCompliance
from toporlogy.optimization.responses import Compliance, EvalContext, Response, meaning_of_parts
from toporlogy.optimization.uq import Estimate, Parameter, ParameterSpace, exceedance_probability
from toporlogy.references import cite

__all__ = ["DesignPoint", "FailureReport", "ReliableResponse", "UncertainLimit", "design_points",
           "failure_probability", "judge_probability", "worst_at_distance"]

Limit = Callable[[torch.Tensor], torch.Tensor]


# ------------------------------------------------------------------------------------------------ standard normal space
def _marginal(p: Parameter, s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(ξ, dξ/ds) of a parameter for standard normal scores ``s``: the quantile of the share Φ(s), written without the
    share itself, which has no digits left in the upper tail."""
    if p.kind == "fixed":
        return np.full(s.shape, p.nominal), np.zeros(s.shape)
    phi = np.exp(-0.5 * s * s) / math.sqrt(2.0 * math.pi)
    if p.kind == "uniform":
        return p.loc + p.scale * ndtr(s), p.scale * phi
    log = p.kind == "lognormal"
    ends = [math.log(v) if log and v > 0.0 else -math.inf if log else v for v in (p.lower, p.upper)]
    a, b = ((v - p.loc) / p.scale for v in ends)
    w = float(ndtr(b) - ndtr(a))
    x = np.where(s <= 0.0, ndtri(ndtr(a) + ndtr(np.minimum(s, 0.0)) * w),
                 -ndtri(ndtr(-b) + ndtr(-np.maximum(s, 0.0)) * w))
    slope = p.scale * w * phi * math.sqrt(2.0 * math.pi) * np.exp(0.5 * x * x)
    v = p.loc + p.scale * x
    return (np.exp(v), np.exp(v) * slope) if log else (v, slope)


def _mix(space: ParameterSpace) -> np.ndarray:
    return np.eye(space.dim) if space.correlation is None else np.linalg.cholesky(space.correlation)


def _values(space: ParameterSpace, z: np.ndarray) -> np.ndarray:
    """Parameter values of points (n, d) of the standard normal space (those of :meth:`ParameterSpace.transform`)."""
    s = np.atleast_2d(z) @ _mix(space).T
    return np.column_stack([_marginal(p, s[:, j])[0] for j, p in enumerate(space.parameters)])


def _chain(space: ParameterSpace, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(ξ, ∂ξ/∂z) at one point ``z`` (d,)."""
    L = _mix(space)
    s = L @ z
    q = [_marginal(p, s[j:j + 1]) for j, p in enumerate(space.parameters)]
    return np.array([v[0] for v, _ in q]), np.array([[k[0]] for _, k in q]) * L


class _InScores:
    """A limit as a function of the scores z, with its gradient."""

    def __init__(self, limit: Limit, space: ParameterSpace) -> None:
        self.limit, self.space, self.n = limit, space, 0

    def __call__(self, z: np.ndarray) -> tuple[float, np.ndarray]:
        xi, J = _chain(self.space, z)
        t = torch.from_numpy(xi).clone().requires_grad_(True)
        with torch.enable_grad():
            g = self.limit(t)
        (dg,) = torch.autograd.grad(g, t)
        self.n += 1
        return float(g.detach()), J.T @ dg.numpy()


def _starts(d: int, seed: int) -> np.ndarray:
    """Directions to begin from: every axis both ways, and as many others."""
    r = np.random.default_rng(seed).standard_normal((2 * d, d))
    return np.vstack([np.eye(d), -np.eye(d), r / np.linalg.norm(r, axis=1, keepdims=True)])


def _climb(f: _InScores, z: np.ndarray, beta: float, rtol: float, most: int = 300) -> tuple[np.ndarray, float]:
    """Local maximum of f on the sphere of radius beta: steps towards the gradient that never go down."""
    v, dv = f(z)
    for _ in range(most):
        n = float(np.linalg.norm(dv))
        if n == 0.0:
            break
        to = beta * dv / n
        if np.linalg.norm(to - z) <= rtol * beta:
            return to, f(to)[0]
        t = 1.0
        while t > 1e-6:
            y = z + t * (to - z)
            y *= beta / max(float(np.linalg.norm(y)), 1e-300)
            w, dw = f(y)
            if w >= v - 1e-14 * abs(v):
                break
            t *= 0.5
        else:
            break
        z, v, dv = y, w, dw
    return z, v


@cite("tu_1999", note="performance measure approach; not read, derived in the module notes")
def worst_at_distance(limit: Limit, space: ParameterSpace, beta: float, seed: int = 0, rtol: float = 1e-9
                      ) -> tuple[np.ndarray, float]:
    """(z*, g*): the largest value of ``limit`` at the distance ``beta`` from the most likely point, from several
    starts. ``limit`` maps parameter values (d,) to a scalar tensor."""
    if not beta > 0.0:
        raise ValueError("beta > 0")
    f = _InScores(limit, space)
    best = None
    seen: list[np.ndarray] = []
    for s in _starts(space.dim, seed):
        z, v = _climb(f, beta * s, beta, rtol)
        if any(np.linalg.norm(z - q) < 1e-3 * beta for q in seen):
            continue
        seen.append(z)
        if best is None or v > best[1]:
            best = (z, v)
    assert best is not None
    return best


@dataclass(frozen=True)
class DesignPoint:
    """A most likely point of failure: ``z`` in standard normal numbers, the parameter ``values`` there, its distance
    ``beta``, and ``shares`` (z/β)² of the parameters in it (with a correlation: of the independent scores)."""

    z: np.ndarray
    values: dict[str, float]
    beta: float
    shares: dict[str, float]


@cite("hasofer_lind_1974", "rackwitz_fiessler_1978", note="distance in standard normal space; the iteration is another "
                                                          "one; not read")
def design_points(limit: Limit, space: ParameterSpace, most: float = 8.0, wider: float = 1.5, seed: int = 0
                  ) -> list[DesignPoint]:
    """The points of the limit surface next to the origin, nearest first: that at the smallest distance at which the
    limit can be missed, and other local ones up to ``wider`` further out. Empty if it is not missed within ``most``."""
    f = _InScores(limit, space)
    centre = f(np.zeros(space.dim))[0]
    if centre > 0.0:
        raise ValueError(f"the limit is missed at the most likely values (g = {centre:.3g}): the design fails about "
                         "every other time or more")
    found: list[tuple[float, np.ndarray]] = []
    for s in _starts(space.dim, seed):
        def top(beta: float, s: np.ndarray = s) -> float:
            return _climb(f, beta * s, beta, 1e-9)[1]
        grid = np.linspace(0.25, most, 16)
        v = [top(b) for b in grid]
        hit = next((i for i, x in enumerate(v) if x >= 0.0), None)
        if hit is None:
            continue
        lo = 1e-6 if hit == 0 else grid[hit - 1]
        b = float(brentq(top, lo, grid[hit], xtol=1e-12, rtol=1e-12)) if top(lo) < 0.0 else float(lo)
        z = _climb(f, b * s, b, 1e-9)[0]
        if not any(np.linalg.norm(z - q) < 1e-2 * b for _, q in found):
            found.append((b, z))
    found.sort(key=lambda q: q[0])
    out = []
    for b, z in found:
        if b <= found[0][0] + wider:
            xi = _values(space, z)[0]
            out.append(DesignPoint(z, dict(zip(space.names, map(float, xi), strict=True)), b,
                                   dict(zip(space.names, map(float, (z / b) ** 2), strict=True))))
    return out


# ------------------------------------------------------------------------------------------------ a limit of a study
class UncertainLimit:
    """g(ξ) of a design (module notes): ``response`` ≤ ``limit`` with random factors.

    ``space``: distributions of the factors. ``loads``: parameter name → number of the load case that it multiplies;
    cases without one act as they are. ``modulus``: name of the factor on the stiffness; possible for displacements and
    compliances, which go with 1/ξ_E. ``strength``: name of the factor on the limit itself."""

    def __init__(self, response: Response, limit: float, space: ParameterSpace, loads: Mapping[str, int],
                 modulus: str | None = None, strength: str | None = None) -> None:
        if not (math.isfinite(float(limit)) and float(limit) > 0.0):
            raise ValueError(f"limit > 0 is required, got {limit}")
        if frozenset(response.needs) != {"u"}:
            raise ValueError(f"{response.name}: a reliability needs a response of the displacements, this one needs "
                             f"{sorted(response.needs) or 'its own solution'}")
        used = [*loads, *(n for n in (modulus, strength) if n is not None)]
        if sorted(used) != sorted(space.names):
            raise ValueError(f"every random parameter needs one place: {sorted(space.names)} and {sorted(used)}")
        if len(set(loads.values())) != len(loads):
            raise ValueError("two parameters for one load case")
        if modulus is not None and not isinstance(response, Displacement | Compliance | CaseCompliance):
            raise ValueError(f"{response.name}: a random stiffness of the whole part changes displacements and "
                             "compliances only; the stresses of a part under given loads stay as they are")
        self.response, self.limit, self.space = response, float(limit), space
        self.loads, self.modulus, self.strength = dict(loads), modulus, strength

    def _factors(self, xi: torch.Tensor, cases: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """(n, cases) factors of the load cases, (n,) of the stiffness and of the strength; ``xi`` (n, d)."""
        at = {n: i for i, n in enumerate(self.space.names)}
        by = {c: at[n] for n, c in self.loads.items()}
        if by and max(by) >= cases:
            raise ValueError(f"load case {max(by)} of {cases}")
        one = torch.ones(len(xi), dtype=xi.dtype)
        q = torch.stack([xi[:, by[c]] if c in by else one for c in range(cases)], dim=1)
        return (q, one if self.modulus is None else xi[:, at[self.modulus]],
                one if self.strength is None else xi[:, at[self.strength]])

    def at(self, ctx: EvalContext, xi: torch.Tensor) -> torch.Tensor:
        """g at the parameter values ``xi`` (d,), differentiable by them and by the design."""
        U, F = self._state(ctx)
        q, e, s = self._factors(xi[None], U.shape[1])
        # a compliance takes its load from the context as numbers, so F·u of the scaled loads is written out
        if isinstance(self.response, Compliance | CaseCompliance):
            v = (q[0] @ (ctx.loads().T @ U) @ q[0]) / e[0]
        else:
            v = self.response(replace(ctx, U=(U @ q[0])[:, None] / e[0], F=F[:, :1], extra={}))
        return v / (self.limit * s[0]) - 1.0

    def _state(self, ctx: EvalContext) -> tuple[torch.Tensor, np.ndarray]:
        """U and the given loads of a part whose displacements go with its loads; an error for any other."""
        if ctx.U is None or ctx.F is None:
            raise ValueError("UncertainLimit needs U and F")
        p = ctx.physics
        if p is not None and ("linear_elastic" not in getattr(p, "assumes", ()) or getattr(p, "own_strain", False)):
            raise ValueError(f"UncertainLimit: twice the load has to be twice the displacement; in physics "
                             f"{getattr(p, 'name', type(p).__name__)} it is not")
        return ctx.U, np.asarray(ctx.F, float)

    def many(self, ctx: EvalContext, xi: np.ndarray) -> np.ndarray:
        """g for the draws ``xi`` (n, d): sums for displacements and compliances, one evaluation each for others."""
        X = torch.from_numpy(np.asarray(xi, float))
        with torch.no_grad():
            r, (U, _) = self.response, self._state(ctx)
            q, e, s = self._factors(X, U.shape[1])
            if isinstance(r, Displacement):
                a = torch.stack([r(replace(ctx, U=U[:, [c]], extra={})) for c in range(U.shape[1])])
                v = q @ a / e
            elif isinstance(r, Compliance | CaseCompliance):
                v = ((q @ (ctx.loads().T @ U)) * q).sum(dim=1) / e
            else:
                return np.array([float(self.at(ctx, x)) for x in X])
            return np.asarray((v / (self.limit * s) - 1.0).numpy())

    def probability(self, ctx: EvalContext, draws: int = 100_000, seed: int = 1, level: float = 0.95) -> FailureReport:
        """:func:`failure_probability` of the design of ``ctx``."""
        return failure_probability(lambda xi: self.at(ctx, xi), lambda X: self.many(ctx, X), self.space, draws, seed,
                                   level)


class ReliableResponse(Response):
    """G_β of an :class:`UncertainLimit` (module notes), for ``Constraint(…, upper=0)``: the limit is missed with the
    probability ``probability`` at most, in first order. ``last``: the most likely failing values at the last design."""

    needs = frozenset({"u"})
    not_the_model = ("last", "last_z")

    def __init__(self, limit: UncertainLimit, probability: float, name: str | None = None, seed: int = 0) -> None:
        if not 0.0 < probability < 0.5:
            raise ValueError(f"probability: above 0 and below 0.5, got {probability}")
        r = limit.response
        if isinstance(r, Displacement) and r.case != 0:
            raise ValueError("a displacement under random loads is that of all load cases together: leave its case 0")
        self.uncertain, self.probability, self.seed = limit, float(probability), int(seed)
        self.beta = float(-stats.norm.ppf(probability))
        self.name = name or f"reliable_{r.name}"
        self.last: dict[str, float] = {}
        self.last_z = np.zeros(0)
        self.meaning = meaning_of_parts([r], "1", "where two sets of loads are equally likely to miss the limit")

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if ctx.U is None:
            raise ValueError("ReliableResponse needs U")
        still = replace(ctx, U=ctx.U.detach(), xphys=ctx.xphys.detach(), E=ctx.E.detach(), extra={})
        space = self.uncertain.space
        z, _ = worst_at_distance(lambda xi: self.uncertain.at(still, xi), space, self.beta, self.seed)
        xi = _values(space, z)[0]
        self.last, self.last_z = dict(zip(space.names, map(float, xi), strict=True)), z
        return self.uncertain.at(ctx, torch.from_numpy(xi))


# ------------------------------------------------------------------------------------------------ the test with draws
@dataclass(frozen=True)
class FailureReport:
    """What is known about the probability of missing a limit. ``first_order``: Φ(−β) of the nearest point, and
    ``points`` all that were found. ``plain``: Monte Carlo with its interval. ``weighted``: the draws around the
    points, None without one. ``decides``: the one with the narrower interval, for :func:`judge_probability`.
    ``failures`` of ``draws``: of the plain sample."""

    first_order: float
    points: list[DesignPoint]
    plain: Estimate
    weighted: Estimate | None
    draws: int
    failures: int

    @property
    def decides(self) -> Estimate:
        w, p = self.weighted, self.plain
        if w is None or w.value <= 0.0:
            return p
        return p if p.value > 0.0 and p.ci_high - p.ci_low < w.ci_high - w.ci_low else w


@cite("melchers_1989", "hesterberg_1995", note="sampling around the design points; a tenth of the draws from the "
                                               "distribution itself; not read")
def _weighted(many: Callable[[np.ndarray], np.ndarray], space: ParameterSpace, points: Sequence[DesignPoint], n: int,
              seed: int, level: float, own: float = 0.1) -> Estimate:
    d, rng = space.dim, np.random.default_rng(seed)
    share = np.array([stats.norm.sf(p.beta) for p in points])
    w = np.r_[own, (1.0 - own) * share / share.sum()]
    centre = np.vstack([np.zeros(d), *[p.z for p in points]])
    k = rng.choice(len(w), size=n, p=w)
    z = centre[k] + rng.standard_normal((n, d))
    # φ(z) / Σ_k w_k φ(z − c_k) = 1 / Σ_k w_k exp(c_k·z − |c_k|²/2)
    ratio = 1.0 / (np.exp(z @ centre.T - 0.5 * (centre ** 2).sum(axis=1)) @ w)
    y = np.where(many(_values(space, z)) > 0.0, ratio, 0.0)
    p, se = float(y.mean()), float(y.std(ddof=1) / math.sqrt(n))
    h = float(stats.norm.ppf(0.5 + level / 2)) * se
    return Estimate(p, max(p - h, 0.0), p + h, n, level, "around the design points", se, int((y > 0).sum()) >= 100)


def failure_probability(limit: Limit, many: Callable[[np.ndarray], np.ndarray], space: ParameterSpace,
                        draws: int = 100_000, seed: int = 1, level: float = 0.95) -> FailureReport:
    """Probability that ``limit`` (parameter values (d,) → scalar tensor) is above zero; ``many`` maps (n, d) values to
    (n,) numbers of the same function. The draws of ``seed`` are used for nothing else: give one that no design was made
    with."""
    y = many(space.sample(int(draws), "mc", seed).values)
    plain = exceedance_probability(y, 0.0, level)
    try:
        points = design_points(limit, space)
        first = float(stats.norm.sf(points[0].beta)) if points else 0.0
    except ValueError:                                                                       # missed at the centre
        points, first = [], math.nan
    weighted = _weighted(many, space, points, int(draws), seed + 1, level) if points else None
    return FailureReport(first, points, plain, weighted, int(draws), int((y > 0.0).sum()))


def judge_probability(e: Estimate, allowed: float, within: float = 0.1) -> str:
    """``holds`` when the whole interval is below ``allowed``·(1 + ``within``), ``violated`` when it is above,
    ``undecided`` when it contains it. A design with an active constraint has the allowed probability itself; ``within``
    is what one is willing to be wrong about that."""
    if not (0.0 < allowed < 1.0 and within >= 0.0):
        raise ValueError("0 < allowed < 1 and within >= 0")
    top = allowed * (1.0 + within)
    return "holds" if e.ci_high <= top else "violated" if e.ci_low > top else "undecided"
