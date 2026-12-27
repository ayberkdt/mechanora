"""From the tests of a material to the numbers of its law, and to what the tests cannot say.

**What is compared.** A test is a table of a movement x and a stress y (:data:`TESTS`). The answer of a law to x comes
from the law itself, as an analysis of a part would ask it: directions that are free have no stress, found with the
law's own tangent. Nothing is written twice, so the numbers of a fit mean the same in a part.

**The fit.** Weighted least squares over all points of the tests that may be used
(:mod:`toporlogy.optimization.identification`), every point with the scatter of its test, from several starts inside the
bounds. The best one counts, and how many others ended there is said. Mooney-Rivlin and Yeoh are linear in their numbers
when the volume is constant, so one of their starts is the solution of that linear problem. Parameters that make no law
are refused by the law and count as infinitely bad; for Yeoh, whose border is known, the fit moves along it instead
(C20 = t - sqrt(3 C10 C30), t > 0). The numbers of a metal differ by powers of ten and are fitted as logarithms.
Parameters that end at a border are named (``at_border``). Terms of a sum come out in a fixed order.

**A bar that is strained back and forth** is integrated exactly from one point of its table to the next. The law of the
library makes an implicit step instead, whose error grows with the spacing of the points: with 16 points a cycle a fit
of that step to the curves of the law itself gave C and gamma 25 to 30 % too large, at a misfit of 0.4 %, and nothing in
the outcome said so. A history of a part has that error of its steps, too, but there the steps can be made small. The
derivatives of a bar by its numbers come from complex steps and are exact to rounding; the other tests take differences.

**What the tests do not say.** The derivatives of all points by the parameters show whether some combination of
parameters changes nothing (:func:`~toporlogy.optimization.material_identification.identifiability_report`). Then no
error bar is given, but the name of that combination. A parameter that has to be positive and has an error bar larger
than itself is not seen by the tests either. The bulk modulus of a rubber is the usual case: a specimen whose sides are
free does not feel it, so it has to be given.

**Error bars** assume that the scatter was stated correctly. If the points lie farther from the law than the scatter
explains, the bars grow by that factor; that does not make a wrong law right. Whether the rest follows a pattern is said
for every test: ``pattern`` is the correlation of neighbouring differences, near 0 for scatter and near 1 when the law
has another shape than the data or the machine recorded faster than its error changes. Points that follow each other
count as fewer (``counts``), so a curve with thousands of points does not make the bars vanish.

The bars and their correlation describe an ellipse around the best numbers. A law that is curved in its numbers bends
it: ``bend`` compares the sum of squares one standard deviation away along its axes, where it should grow by one, with
that of a straight law. From about 0.5 on the single bars may still be right, but numbers drawn from the covariance do
not fit the tests.

**Tests that are held back** (``held_out``) are not part of the fit in any way: they are taken out before anything is
calculated, bounds and starts included. Their distance to the law is the only number here that says something about a
test that was not made yet. With two or more tests in the fit each one is also left out once (``left_out``), which shows
how much the numbers hang on a single test; that is no blind check, because the choice of the law has seen them all."""
from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.optimize import lsq_linear
from scipy.stats import qmc

from toporlogy.core.constitutive import Kinematics, MaterialRequest
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.hyperelastic import ArrudaBoyce, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.validity import ValidityWarning
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.optimization.identification import Identification, Observations, identify
from toporlogy.optimization.material_identification import IdentifiabilityReport, identifiability_report

__all__ = ["LAWS", "TESTS", "Calibration", "CalibrationError", "LawOfTests", "SpecimenTest", "answer", "calibrate",
           "parameter_names"]

TESTS: Mapping[str, str] = {
    "uniaxial": "pulled or pressed in one direction, the sides free; x: length over first length, y: force over first "
                "area",
    "planar": "a wide strip that is pulled, its width held, the thickness free; x and y as for uniaxial",
    "equibiaxial": "pulled the same in both directions of its plane, the thickness free; x and y as for uniaxial",
    "bar": "small strains of a bar along any path, back and forth as well, the sides free; x: strain, y: stress"}
_FREE = {"uniaxial": (1, 2), "planar": (2,), "equibiaxial": (2,)}
_PULLED = {"uniaxial": (0,), "planar": (0,), "equibiaxial": (0, 1)}
RUBBER = ("uniaxial", "planar", "equibiaxial")


class CalibrationError(ValueError):
    """The tests, the law and the parameters do not fit together."""


@dataclass(frozen=True)
class SpecimenTest:
    """One specimen: ``kind`` of :data:`TESTS`, points ``x`` and ``y``, ``scatter`` of y (one standard deviation, a
    number or one per point). ``held_out``: kept away from the fit and compared with it afterwards. ``digest``: of its
    file."""

    name: str
    kind: str
    x: np.ndarray
    y: np.ndarray
    scatter: Any
    held_out: bool = False
    digest: str = ""

    def __post_init__(self) -> None:
        x, y = np.asarray(self.x, float).reshape(-1), np.asarray(self.y, float).reshape(-1)
        if self.kind not in TESTS:
            raise CalibrationError(f"{self.name}: no kind of test {self.kind!r}; there are {', '.join(TESTS)}")
        if len(x) != len(y) or len(x) < 2 or not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise CalibrationError(f"{self.name}: needs two or more points with finite numbers in both columns")
        if self.kind != "bar" and not (x > 0.0).all():
            raise CalibrationError(f"{self.name}: x is the length over the first length and must be positive; a "
                                   "column of strains needs strain: true")
        s = np.broadcast_to(np.asarray(self.scatter, float), y.shape).copy()
        if not (np.isfinite(s).all() and (s > 0.0).all()):
            raise CalibrationError(f"{self.name}: the scatter must be positive")
        for k, v in (("x", x), ("y", y), ("scatter", s)):
            object.__setattr__(self, k, v)


@dataclass(frozen=True)
class LawOfTests:
    """A law that can be fitted: the ``tests`` it answers, its ``parameters`` (name → "stress" or "1"; a name with []
    comes once for every term), how it is built from numbers, those that may be zero or negative, and ``inside``, which
    turns coordinates that only have to be positive into parameters of a law."""

    tests: tuple[str, ...]
    parameters: Mapping[str, str]
    build: Callable[[Mapping[str, Any]], Any]
    zero: tuple[str, ...] = ()
    any_sign: tuple[str, ...] = ()
    inside: Callable[[dict[str, float]], dict[str, float]] | None = None


def _yeoh_inside(p: dict[str, float]) -> dict[str, float]:
    return {**p, "C20": p["C20"] - (3.0 * p["C10"] * p["C30"]) ** 0.5}


def _lame(p: Mapping[str, Any]) -> tuple[float, float]:
    return p["E"] / (3.0 * (1.0 - 2.0 * p["nu"])), p["E"] / (2.0 * (1.0 + p["nu"]))


LAWS: Mapping[str, LawOfTests] = {
    "mooney_rivlin": LawOfTests(RUBBER, {"C10": "stress", "C01": "stress", "kappa": "stress"},
                                lambda p: MooneyRivlin(p["C10"], p["C01"], p["kappa"]), ("C01",)),
    "yeoh": LawOfTests(RUBBER, {"C10": "stress", "C20": "stress", "C30": "stress", "kappa": "stress"},
                       lambda p: Yeoh(p["C10"], p["C20"], p["C30"], p["kappa"]), ("C30",), ("C20",), _yeoh_inside),
    "gent": LawOfTests(RUBBER, {"mu": "stress", "Jm": "1", "kappa": "stress"},
                       lambda p: Gent(p["mu"], p["Jm"], p["kappa"])),
    "arruda_boyce": LawOfTests(RUBBER, {"mu": "stress", "N": "1", "kappa": "stress"},
                               lambda p: ArrudaBoyce(p["mu"], p["N"], p["kappa"])),
    "ogden": LawOfTests(RUBBER, {"mu[]": "stress", "alpha[]": "1", "kappa": "stress"},
                        lambda p: Ogden(p["mu"], p["alpha"], p["kappa"]), (), ("alpha[]",)),
    "j2": LawOfTests(("bar",), {"E": "stress", "nu": "1", "yield": "stress", "hardening": "stress",
                                "saturation": "stress", "rate": "1"},
                     lambda p: PhysicalJ2(*_lame(p), p["yield"], p["hardening"], p["saturation"], p["rate"]),
                     ("hardening",)),
    "chaboche": LawOfTests(("bar",), {"E": "stress", "nu": "1", "yield": "stress", "C[]": "stress", "gamma[]": "1",
                                      "Q": "stress", "b": "1"},
                           lambda p: Chaboche(*_lame(p), p["yield"], C=p["C"], gamma=p["gamma"], Q=p["Q"], b=p["b"]),
                           ("gamma[]", "Q", "b"))}


def parameter_names(law: str, terms: int = 1) -> dict[str, str]:
    """All parameters of a law with ``terms`` terms: name → "stress" or "1"."""
    out: dict[str, str] = {}
    for n in range(max(1, terms)):
        out.update({k.replace("[]", f"[{n}]"): v for k, v in LAWS[law].parameters.items() if "[]" in k})
    return {**{k: v for k, v in LAWS[law].parameters.items() if "[]" not in k}, **out}


def _made(law: str, values: Mapping[str, float]) -> Any:
    """The law of the library with these numbers."""
    return LAWS[law].build(_grouped({k: float(v) for k, v in values.items()}))


def _bar(p: Mapping[str, Any], x: np.ndarray) -> np.ndarray:
    """The stress of a bar whose strain follows ``x`` from one point to the next while nothing acts on its sides, for
    the parameters ``p`` of J2 or Chaboche by the names of :data:`LAWS`, each a number or an array (n,) for n sets.

    Between two points the bar flows in one direction s, and the rate equations have a solution: with the plastic
    strain p since the last point, every backstress is s C/gamma + (a - s C/gamma) exp(-gamma p), the yield stress
    follows its law, and p is the root of one equation. The spacing of the points does not matter, as it does for the
    implicit steps of a history."""
    n = max(np.size(v) for k in p for v in (p[k] if k in ("C", "gamma") else [p[k]]))

    def one(v: Any) -> np.ndarray:
        return np.broadcast_to(np.asarray(v), (n,))
    E, sy, H = one(p["E"]), one(p["yield"]), one(p.get("hardening", 0.0))
    C, g = (np.array([one(v) for v in p.get(k, ())]).reshape(-1, n) for k in ("C", "gamma"))
    Q, b = (one(p["saturation"]) - sy, one(p["rate"])) if "saturation" in p else (one(p.get("Q", 0.0)),
                                                                                  one(p.get("b", 0.0)))
    kind = complex if any(np.iscomplexobj(v) for v in (E, sy, C, g, H, Q, b)) else float
    size = np.abs(np.real(sy)).max()
    a, plastic, total = np.zeros((len(C), n), kind), np.zeros(n, kind), np.zeros(n, kind)
    out = np.zeros((len(x), n), kind)
    with np.errstate(divide="ignore", invalid="ignore"):
        end = np.where(g != 0.0, C / np.where(g != 0.0, g, 1.0), 0.0)
    for k, e in enumerate(np.asarray(x, float)):
        try_ = E * (e - plastic) - a.sum(axis=0)
        s = np.where(np.real(try_) >= 0.0, 1.0, -1.0)
        room = s * try_ - (sy + H * total - Q * np.expm1(-b * total))
        flows = np.real(room) > 1e-14 * size
        dp = np.zeros(n, kind)
        if flows.any():
            low, high = np.zeros(n), np.real(room / E)                          # the root of a falling function
            dp = np.where(flows, room / (E + (C - s * g * a).sum(axis=0) + H + Q * b * np.exp(-b * total)), 0.0)
            for _ in range(60):
                f = np.exp(-g * dp)
                hard = np.where(g != 0.0, s * end * (1.0 - f) + a * (f - 1.0), s * C * dp).sum(axis=0)
                rest = s * try_ - E * dp - s * hard - (sy + H * (total + dp) - Q * np.expm1(-b * (total + dp)))
                slope = E + ((C - s * g * a) * f).sum(axis=0) + H + Q * b * np.exp(-b * (total + dp))
                low = np.where(np.real(rest) > 0.0, np.real(dp), low)
                high = np.where(np.real(rest) < 0.0, np.real(dp), high)
                new = dp + rest / slope
                new = np.where((np.real(new) < low) | (np.real(new) > high), 0.5 * (low + high), new)
                step, dp = np.where(flows, new - dp, 0.0), np.where(flows, new, 0.0)
                if np.abs(step).max() <= 1e-15 * max(np.abs(dp).max(), 1e-6):
                    break
            f = np.exp(-g * dp)
            a = np.where(g != 0.0, s * end + (a - s * end) * f, a + s * C * dp)
            plastic, total = plastic + s * dp, total + dp
        out[k] = E * (e - plastic)
    return out


def _numbers(law: Any) -> dict[str, Any]:
    """The parameters of a law of the library by the names of :data:`LAWS`."""
    E = 9.0 * law.K * law.G / (3.0 * law.K + law.G)
    if isinstance(law, Chaboche):
        return {"E": E, "yield": law.sy, "C": list(law.C), "gamma": list(law.gamma), "Q": law.Q, "b": law.b}
    out = {"E": E, "yield": law.sy, "hardening": law.H}
    return out if law.s_inf is None else {**out, "saturation": law.s_inf, "rate": law.delta}


def _bar_derivative(p: Mapping[str, float], x: np.ndarray, names: Sequence[str]) -> np.ndarray:
    """(points, names): derivatives of the stress of a bar by its numbers, all at once by complex steps, exact to
    rounding."""
    n, sets = len(names), {k: np.full(len(names), v, complex) for k, v in p.items()}
    for j, k in enumerate(names):
        sets[k][j] += 1e-30j
    return np.asarray(_bar(_grouped(sets), x).reshape(len(x), n).imag / 1e-30)


def _grouped(values: Mapping[str, Any]) -> dict[str, Any]:
    """``C[0]``, ``C[1]`` … as one list ``C``."""
    out: dict[str, Any] = {}
    for k, v in values.items():
        name, _, at = k.partition("[")
        if at:
            out.setdefault(name, []).append(v)
        else:
            out[k] = v
    return out


def answer(law: Any, kind: str, x: np.ndarray) -> np.ndarray:
    """The stress y that ``law`` (an object of :mod:`toporlogy.core`) gives for the movements ``x`` of a test."""
    x = np.asarray(x, float)
    if kind == "bar":
        return np.asarray(_bar(_numbers(law), x)[:, 0])
    free = _FREE[kind]
    F = np.ones((len(x), 3))
    F[:, _PULLED[kind]] = x[:, None]
    s = {"uniaxial": x ** -0.5, "planar": 1.0 / x, "equibiaxial": x ** -2.0}[kind]
    for _ in range(40):
        F[:, free] = s[:, None]
        H = np.einsum("ni,ij->nij", F - 1.0, np.eye(3))
        r = law.evaluate(Kinematics(H, "finite"), None, None, MaterialRequest())
        rest, C = r.stress[:, free[0]], r.tangent
        slope = sum(C[:, free[0], j] for j in free) * s
        step = rest / slope
        s = s - np.clip(step, -0.5 * s, 0.5 * s)
        if np.abs(step / s).max() < 1e-13:
            break
    # what is left on the free sides, a rounding of ln J times a large bulk modulus, acts in all directions: take it off
    return np.asarray((F[:, 0] ** 2 * r.stress[:, 0] - F[:, free[0]] ** 2 * rest) / F[:, 0])


@dataclass(frozen=True)
class Calibration:
    """The outcome: ``values`` of all parameters (``fixed`` ones included), standard deviations ``std`` and
    ``correlation`` of the fitted ones (None when the tests do not determine them), ``report`` on identifiability in
    parameters scaled so that each changes the points equally much, ``unseen`` parameters, for every test its ``misfit``
    (root mean square of the differences over that of the data), ``weighted`` (the same over the scatter) and
    ``pattern``, the fits with one test ``left_out``, how many of ``starts`` ended at the same place (``agree``), and
    ``bend`` (module notes; None without error bars). ``counts``: as how many points that scatter on their own the
    points of a test count."""

    law: str
    names: tuple[str, ...]
    values: dict[str, float]
    fixed: dict[str, float]
    std: dict[str, float] | None
    correlation: np.ndarray | None
    report: IdentifiabilityReport
    unseen: tuple[str, ...]
    misfit: dict[str, float]
    weighted: dict[str, float]
    pattern: dict[str, float | None]
    left_out: dict[str, dict[str, Any]]
    held_out: tuple[str, ...]
    starts: int
    agree: int
    at_border: tuple[str, ...] = ()
    bounds: dict[str, tuple[float, float]] = field(default_factory=dict)
    bend: float | None = None
    counts: dict[str, float] = field(default_factory=dict)

    @property
    def model(self) -> Any:
        return _made(self.law, self.values)

    @property
    def determined(self) -> bool:
        """Whether the tests say something about every parameter that was fitted."""
        return self.std is not None and not self.unseen

    @property
    def spread(self) -> float:
        """How much farther the points of the fit lie from the law than their scatter says (1: as said)."""
        return 1.0 if self.report.residual_std is None else float(self.report.residual_std)


def _limits(law: str, names: Sequence[str], tests: Sequence[SpecimenTest], given: Mapping[str, tuple[float, float]]
            ) -> tuple[dict[str, tuple[float, float]], dict[str, tuple[float, float]]]:
    """Bounds of the parameters and the box where the starts lie, both from the tests of the fit."""
    top = max(float(np.abs(t.y).max()) for t in tests) or 1.0
    reach = max(float(np.abs(t.x - (0.0 if t.kind == "bar" else 1.0)).max()) for t in tests)
    own = LAWS[law]
    bounds, start = {}, {}
    invariant = max([float(np.max(_stretched(t))) for t in tests if t.kind != "bar"], default=0.0)
    for k in names:
        plain = k.partition("[")[0] + ("[]" if "[" in k else "")
        kind = own.parameters[plain]
        if plain == "nu":
            b, s = (0.0, 0.495), (0.2, 0.4)
        elif plain == "E":
            b, s = (1e-2 * top / reach, 1e5 * top / reach), (top / reach, 100.0 * top / reach)
        elif plain in ("yield", "saturation"):
            b, s = (1e-3 * top, 10.0 * top), (0.2 * top, 1.2 * top)
        elif plain == "Jm":
            b, s = (1.0001 * invariant, 1e6), (1.2 * invariant + 0.1, 20.0 * invariant + 10.0)
        elif plain == "N":
            b, s = (1.0001, 1e6), (max(2.5, 0.4 * invariant), 5.0 * invariant + 20.0)
        elif plain == "alpha[]":
            b, s = (-30.0, 30.0), (-5.0, 5.0)
        elif plain in ("rate", "gamma[]", "b"):
            b, s = (0.0 if plain in own.zero else 1e-6, 1e6), (0.3 / reach, 100.0 / reach)
        elif plain == "C[]":
            b, s = (1e-6 * top, 1e6 * top / reach), (0.1 * top / reach, 30.0 * top / reach)
        elif plain == "kappa":
            b, s = (1e-2 * top, 1e9 * top), (10.0 * top, 1e4 * top)
        elif plain in own.any_sign:
            b, s = (-1e3 * top, 1e3 * top), (-0.05 * top, 0.05 * top)
        else:
            b, s = (0.0 if plain in own.zero else 1e-7 * top, 1e4 * top), (0.01 * top, top)
        if k in given:
            b = given[k]
            s = (max(s[0], b[0]), min(s[1], b[1])) if max(s[0], b[0]) < min(s[1], b[1]) else b
        assert kind in ("stress", "1")
        bounds[k], start[k] = (float(b[0]), float(b[1])), (float(s[0]), float(s[1]))
    return bounds, start


def _stretched(t: SpecimenTest) -> np.ndarray:
    """I1 − 3 of an incompressible material in the test."""
    x = t.x
    return np.asarray({"uniaxial": x ** 2 + 2.0 / x, "planar": x ** 2 + 1.0 + x ** -2.0,
                       "equibiaxial": 2.0 * x ** 2 + x ** -4.0}[t.kind] - 3.0)


def _straight(law: str, tests: Sequence[SpecimenTest], free: Sequence[str], held: Mapping[str, float]
              ) -> dict[str, float] | None:
    """The numbers of a law that is linear in them when the volume is constant; only a place to start from."""
    if law not in ("mooney_rivlin", "yeoh"):
        return None
    rows, right = [], []
    names = ("C10", "C01") if law == "mooney_rivlin" else ("C10", "C20", "C30")
    for t in tests:
        x, i = t.x, _stretched(t)
        g = 2.0 * {"uniaxial": x - x ** -2.0, "planar": x - x ** -3.0, "equibiaxial": x - x ** -5.0}[t.kind]
        other = {"uniaxial": 1.0 / x, "planar": np.ones_like(x), "equibiaxial": x ** 2}[t.kind]
        A = np.column_stack([g, g * other] if law == "mooney_rivlin" else [g, 2.0 * i * g, 3.0 * i ** 2 * g])
        rows.append(A / t.scatter[:, None])
        right.append(t.y / t.scatter)
    A, b = np.vstack(rows), np.concatenate(right)
    own = [k for k in names if k in free]
    b = b - A[:, [names.index(k) for k in names if k in held]] @ np.array([held[k] for k in names if k in held])
    A = A[:, [names.index(k) for k in own]]
    top = float(np.abs(b).max()) / max(float(np.abs(A).max()), 1e-300) * 1e6 + 1.0
    low = [-top if k == "C20" else 0.0 for k in own]
    return {k: float(v) for k, v in zip(own, lsq_linear(A, b, (low, [top] * len(own))).x, strict=True)}


def _in_order(law: str, p: dict[str, float], held: Mapping[str, float]) -> dict[str, float]:
    """The same law with its terms in a fixed order: which of them a fit calls the first says nothing."""
    by = {"ogden": "alpha", "chaboche": "gamma"}.get(law)
    if by is None or any("[" in k for k in held):
        return p
    n = sum(k.startswith(f"{by}[") for k in p)
    order = sorted(range(n), key=lambda i: -p[f"{by}[{i}]"])
    return {k: p[f"{k.partition('[')[0]}[{order[int(k.partition('[')[2][:-1])]}]"] if "[" in k else v
            for k, v in p.items()}


def _derivatives(model: Callable[[np.ndarray], np.ndarray], theta: np.ndarray, scale: np.ndarray) -> np.ndarray:
    """∂model/∂θ by central differences, from one side where the other one is no law."""
    cols, here = [], None
    for j, h in enumerate(1e-6 * scale):
        e = np.zeros_like(theta)
        e[j] = h
        up, down = model(theta + e), model(theta - e)
        if np.isfinite(up).all() and np.isfinite(down).all():
            cols.append((up - down) / (2.0 * h))
            continue
        here = model(theta) if here is None else here
        cols.append((up - here) / h if np.isfinite(up).all() else (here - down) / h)
    return np.column_stack(cols)


def _apart(z: np.ndarray) -> float:
    """The part of the points of a curve that count for the error bars: with a correlation r of neighbouring differences
    ``z`` the mean of n points is as uncertain as that of n (1 - r)/(1 + r) that scatter on their own. What a fit has
    left over is less correlated than the errors were, by about (2 + 4 r)/n when a mean and a trend were taken off; that
    is put back (CL14 of the registration measures it). An r that chance can give in so many points is taken as none."""
    size, n = float(z @ z), len(z)
    if n < 8 or size == 0.0:
        return 1.0
    r = float(z[1:] @ z[:-1]) / size
    if r <= 2.0 / math.sqrt(n):
        return 1.0
    r = min(r + (2.0 + 4.0 * r) / n, 0.99)
    return (1.0 - r) / (1.0 + r)


def _bend(misses: Callable[[np.ndarray], np.ndarray], theta: np.ndarray, rest: np.ndarray, J: np.ndarray, C: np.ndarray,
          push: np.ndarray) -> float:
    """How far the sum of squares is from that of a straight law one standard deviation away along the axes of the
    covariance ``C`` (of theta times ``push``), where it grows by one."""
    most = 0.0
    values, axes = np.linalg.eigh(C)
    for w, v in zip(values, axes.T, strict=True):
        step = math.sqrt(max(w, 0.0)) * v / push
        for way in (step, -step):
            there, straight = misses(theta + way), rest + J @ way
            if not np.isfinite(there).all():
                return math.inf
            most = max(most, abs(float(there @ there - straight @ straight)))
    return most


def calibrate(law: str, tests: Sequence[SpecimenTest], fixed: Mapping[str, float] | None = None, terms: int = 1,
              bounds: Mapping[str, tuple[float, float]] | None = None, starts: int = 8, seed: int = 0,
              kind: str = "measured") -> Calibration:
    """Fit ``law`` of :data:`LAWS` with ``terms`` terms to the ``tests`` that are not held out. ``fixed``: parameters
    that are given. ``kind``: "measured" or "synthetic", what the data are."""
    if law not in LAWS:
        raise CalibrationError(f"no law {law!r} can be fitted; there are {', '.join(LAWS)}")
    held = {k: float(v) for k, v in (fixed or {}).items()}
    known = parameter_names(law, terms)
    for k in (*held, *(bounds or {})):
        if k not in known:
            raise CalibrationError(f"{law} has no parameter {k!r}; it has {', '.join(known)}")
    free = tuple(k for k in known if k not in held)
    used = [t for t in tests if not t.held_out]
    if len({t.name for t in tests}) != len(tests):
        raise CalibrationError("two tests have the same name")
    if not used or not free:
        raise CalibrationError("nothing to fit: every " + ("test is held out" if not used else "parameter is fixed"))
    for t in tests:
        if t.kind not in LAWS[law].tests:
            raise CalibrationError(f"{t.name}: {law} does not answer a test of the kind {t.kind} here; it answers "
                                   f"{', '.join(LAWS[law].tests)}")
    if sum(len(t.x) for t in used) < len(free):
        raise CalibrationError(f"{sum(len(t.x) for t in used)} points cannot give {len(free)} parameters")
    with warnings.catch_warnings():                                              # of laws that are only tried
        warnings.simplefilter("ignore", ValidityWarning)
        return _calibrated(law, tests, used, held, known, free, bounds or {}, starts, seed, kind)


def _calibrated(law: str, tests: Sequence[SpecimenTest], used: Sequence[SpecimenTest], held: dict[str, float],
                known: Mapping[str, str], free: tuple[str, ...], given: Mapping[str, tuple[float, float]], starts: int,
                seed: int, kind: str) -> Calibration:
    limits, box = _limits(law, free, used, given)
    lo, hi = (np.array([limits[k][i] for k in free]) for i in (0, 1))
    inside = LAWS[law].inside if {"C10", "C20", "C30"} <= set(free) and "C20" not in given else None
    if inside is not None:                                                       # C20 is the way from the border now
        j = free.index("C20")
        lo[j] = 1e-9 * hi[j]
    logs = LAWS[law].tests == ("bar",)                     # numbers of a metal differ by powers of ten: logarithms
    if logs:
        lo, hi = np.log(np.maximum(lo, [1e-9 * box[k][1] for k in free])), np.log(hi)

    def made(theta: np.ndarray) -> dict[str, float]:
        p = {**held, **{k: float(v) for k, v in zip(free, np.exp(theta) if logs else theta, strict=True)}}
        return p if inside is None else inside(p)

    def model(which: Sequence[SpecimenTest], plain: bool = False) -> Callable[[np.ndarray], np.ndarray]:
        def f(theta: np.ndarray) -> np.ndarray:
            try:
                m = _made(law, {**held, **dict(zip(free, theta, strict=True))} if plain else made(theta))
                out = np.concatenate([answer(m, t.kind, t.x) for t in which])
            except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                return np.full(sum(len(t.x) for t in which), np.inf)
            return np.where(np.isfinite(out), out, np.inf)
        return f

    def slopes(which: Sequence[SpecimenTest], size: np.ndarray, plain: bool = False
               ) -> Callable[[np.ndarray], np.ndarray]:
        f = model(which, plain)

        def g(theta: np.ndarray) -> np.ndarray:
            if any(t.kind != "bar" for t in which):
                return _derivatives(f, theta, np.maximum(np.abs(theta), size))
            p = {**held, **{k: float(v) for k, v in zip(free, theta, strict=True)}} if plain else made(theta)
            J = np.vstack([_bar_derivative(p, t.x, free) for t in which])
            return J if plain else J * np.array([p[k] for k in free])                # by the logarithms
        return g

    def fitted(which: Sequence[SpecimenTest], start: np.ndarray, last: bool = True) -> Identification | None:
        f = model(which)
        if not np.isfinite(f(start)).all():
            return None
        size = np.ones(len(free)) if logs else np.maximum(np.abs(start), 1e-6 * np.maximum(
            np.abs(lo), np.minimum(np.abs(hi), 1e3)))
        data = Observations(np.concatenate([t.y for t in which]), np.concatenate([t.scatter for t in which]), kind)
        return identify(f, data, start, (lo, hi), free, slopes(which, 1e-3 * size), scale=size,
                        tolerance=1e-15 if last else 1e-9, most=500 if last else 60)

    draws = qmc.LatinHypercube(len(free), seed=seed).random(max(1, 4 * starts))
    places = [np.array([a * (b / a) ** v if a > 0.0 and b > 30.0 * a else a + (b - a) * v
                        for v, (a, b) in zip(u, (box[k] for k in free), strict=True)]) for u in draws]
    first = _straight(law, used, free, held)
    if first is not None:
        places.insert(0, np.array([first.get(k, places[0][i]) for i, k in enumerate(free)]))
    runs: list[Identification] = []
    for start in places:
        if inside is not None:
            a, c = max(start[free.index("C10")], 0.0), max(start[free.index("C30")], 0.0)
            start[j] += (3.0 * a * c) ** 0.5
        r = fitted(used, np.clip(np.log(np.maximum(start, 1e-300)) if logs else start, lo, hi), last=False)
        if r is not None:
            runs.append(r)
        if len(runs) >= starts:
            break
    if not runs:
        raise CalibrationError(f"no start inside the bounds is a {law} law for these tests; give bounds")
    runs.sort(key=lambda r: r.cost)
    best = fitted(used, runs[0].theta) or runs[0]
    p = _in_order(law, made(best.theta), held)
    for k in (k for k in free if logs and k.partition("[")[0] + ("[]" if "[" in k else "") in LAWS[law].zero):
        if p[k] <= 2e-9 * box[k][1]:                                        # a logarithm does not get to zero itself
            try:
                _made(law, {**p, k: 0.0})
                p[k] = 0.0
            except ValueError:
                pass
    theta = np.array([p[k] for k in free])
    size = np.maximum(np.abs(theta), 1e-3 * np.abs(np.array([box[k] for k in free])).max(axis=1))
    agree = sum(bool(r.cost <= 1.01 * runs[0].cost + 1e-6) for r in runs)
    low, high = (np.where(np.exp(lo) <= 1.1e-9 * np.array([box[k][1] for k in free]), 0.0, np.exp(lo)), np.exp(hi)) \
        if logs else (lo, hi)
    at = theta if inside is None else best.theta                             # for Yeoh C20 counts as the way from there
    near = 1e-6 * np.minimum(np.maximum(np.abs(at), size), np.maximum(high - low, 1e-300))
    border = tuple(k for k, v, a, b, n in zip(free, at, low, high, near, strict=True) if v - a < n or b - v < n)
    f = model(used, plain=True)
    sigma = np.concatenate([t.scatter for t in used])
    J = slopes(used, size, plain=True)(theta) / sigma[:, None]
    rest = (f(theta) - np.concatenate([t.y for t in used])) / sigma
    push = np.linalg.norm(J, axis=0)
    report = identifiability_report(J, free, 1.0 / np.where(push > 0.0, push, 1.0), rest)
    values = {k: p[k] for k in known}
    std, corr, bend, unseen = None, None, None, tuple(k for k, v in zip(free, push, strict=True) if v == 0.0)
    counts, spans, done = {}, [], 0
    for t in used:
        spans.append(slice(done, done + len(t.x)))
        done += len(t.x)
        counts[t.name] = len(t.x) * _apart(rest[spans[-1]])
    if report.identifiable and report.std_nominal is not None:
        grow = max(1.0, report.residual_std or 1.0)
        q = np.linalg.pinv(J / push)
        C = q @ q.T
        bend = _bend(lambda th: (f(th) - np.concatenate([t.y for t in used])) / sigma, theta, rest, J, C, push)
        B = np.zeros_like(C)
        for s, t in zip(spans, used, strict=True):
            B += (J[s] / push).T @ (J[s] / push) * len(t.x) / counts[t.name]
        C = C @ B @ C                                      # the same as C where all points scatter on their own
        std = {k: grow * float(v) for k, v in zip(free, np.sqrt(np.diag(C)) / push, strict=True)}
        corr = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
        own = LAWS[law]
        unseen = tuple(k for k in free if std[k] > abs(values[k]) and k.partition("[")[0] + ("[]" if "[" in k else "")
                       not in own.zero + own.any_sign)
    m = _made(law, values)
    misfit, weighted, pattern = {}, {}, {}
    for t in tests:
        d = answer(m, t.kind, t.x) - t.y
        misfit[t.name] = float(np.sqrt(np.mean(d ** 2) / np.mean(t.y ** 2)))
        z = d / t.scatter
        weighted[t.name] = float(np.sqrt(np.mean(z ** 2)))
        size_ = float(z @ z)
        pattern[t.name] = float(z[1:] @ z[:-1]) / size_ if len(z) >= 8 and size_ > 0.0 else None
    left_out: dict[str, dict[str, Any]] = {}
    if len(used) > 1:
        for t in used:
            r = fitted([u for u in used if u is not t], best.theta)
            if r is None:
                continue
            v = _in_order(law, made(r.theta), held)
            d = answer(_made(law, v), t.kind, t.x) - t.y
            left_out[t.name] = {"values": {k: v[k] for k in free}, "identifiable": bool(r.identifiable),
                                "misfit": float(np.sqrt(np.mean(d ** 2) / np.mean(t.y ** 2)))}
    return Calibration(law, free, values, held, std, corr, report, unseen, misfit, weighted, pattern, left_out,
                       tuple(t.name for t in tests if t.held_out), len(runs), agree, border, limits, bend, counts)
