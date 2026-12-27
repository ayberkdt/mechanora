"""From the tests of a material to its card and into an analysis: ``docs/foundations/prereg/FD_M07_calibration.md``.

* CL1, CL2: what a law answers to a test, and how the answer changes with its numbers.
* CL3 to CL5: numbers that are known come back, the error bars are as large as they should be, two other ways to fit.
* CL6 to CL8: what tests cannot tell, tests that are held out, a wrong law, a scatter that is stated too small.
* CL9 to CL12: the chain from the command to a part, the same bytes twice, units, mistakes in the file, the examples."""
from __future__ import annotations

import datetime
import json
import math
import warnings
from collections.abc import Mapping
from functools import cache
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
from scipy.stats import chi2, kstest

from toporlogy.configuration.calibration_file import read_calibration_file
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.constitutive import drive_material_point
from toporlogy.core.validity import ValidityWarning
from toporlogy.execution.analyse import Outcome, analyse
from toporlogy.execution.calibrate import run_calibration, write_calibration
from toporlogy.execution.cli import main
from toporlogy.fem.mesh.findings import _late
from toporlogy.optimization import calibration as cal
from toporlogy.optimization.calibration import Calibration, SpecimenTest, answer, calibrate
from toporlogy.optimization.material_cards import load_material_card

ROOT = Path(__file__).resolve().parents[2]
RUBBERS: dict[str, dict[str, float]] = {
    "mooney_rivlin": {"C10": 0.35, "C01": 0.06}, "yeoh": {"C10": 0.38, "C20": -0.012, "C30": 0.0011}, "gent": {"mu": 0.8, "Jm": 25.0},
    "arruda_boyce": {"mu": 0.75, "N": 6.0}, "ogden": {"mu[0]": 0.55, "alpha[0]": 2.8, "mu[1]": 0.12, "alpha[1]": -2.2}}
METALS: dict[str, dict[str, float]] = {
    "j2": {"E": 71e3, "nu": 0.33, "yield": 210.0, "hardening": 700.0, "saturation": 290.0, "rate": 70.0},
    "chaboche": {"E": 198e3, "nu": 0.29, "yield": 230.0, "Q": 45.0, "b": 9.0, "C[0]": 80e3, "gamma[0]": 700.0, "C[1]": 5e3, "gamma[1]": 25.0}}
UNI, PLANAR, EQUI = np.linspace(1.08, 2.6, 20), np.linspace(1.08, 2.3, 16), np.linspace(1.05, 1.75, 15)
SPECIMENS = {"uniaxial": UNI, "planar": PLANAR, "equibiaxial": EQUI}


def path(turns: list[float], steps: int) -> np.ndarray:
    """A strain that goes from one turn to the next."""
    out = [0.0]
    for a in turns:
        out += list(np.linspace(out[-1], a, steps + 1)[1:])
    return np.array(out[1:])


PULL = np.concatenate([np.linspace(0.0, 0.004, 9)[1:], np.linspace(0.004, 0.05, 18)[1:]])
CYCLES = path([0.009, -0.009] * 3, 10)


def invented(law: str, numbers: Mapping[str, float], which: Mapping[str, Any], part: float = 0.01, rng: Any = None, held: tuple[str, ...] = ()
             ) -> list[SpecimenTest]:
    """Tests of an invented material: ``which`` is name → movements (the kind is the first word), scatter ``part`` of the largest stress."""
    m, out = cal._made(law, numbers), []
    for name, x in which.items():
        kind = name.split()[0]
        y = answer(m, kind, x)
        s = part * float(np.abs(y).max())
        out.append(SpecimenTest(name, kind, x, y if rng is None else y + rng.normal(0.0, s, len(x)), s, name in held))
    return out


# ------------------------------------------------------------------------------------------ CL1, CL2: the answer
def energy(law: str, p: Mapping[str, float], s: Any) -> Any:
    """Energy at constant volume, written again from the definitions; ``s``: three principal stretches, complex ones too."""
    i1, i2 = sum(x ** 2 for x in s) - 3.0, sum(x ** -2 for x in s) - 3.0
    if law == "mooney_rivlin":
        return p["C10"] * i1 + p["C01"] * i2
    if law == "yeoh":
        return p["C10"] * i1 + p["C20"] * i1 ** 2 + p["C30"] * i1 ** 3
    if law == "gent":
        return -0.5 * p["mu"] * p["Jm"] * np.log(1.0 - i1 / p["Jm"])
    if law == "arruda_boyce":
        return p["mu"] * sum(c / p["N"] ** i * ((i1 + 3.0) ** (i + 1) - 3.0 ** (i + 1))
                             for i, c in enumerate((1 / 2, 1 / 20, 11 / 1050, 19 / 7000, 519 / 673750)))
    return sum(2.0 * p[f"mu[{k}]"] / p[f"alpha[{k}]"] ** 2 * (sum(x ** p[f"alpha[{k}]"] for x in s) - 3.0) for k in range(2) if f"mu[{k}]" in p)


def closed(law: str, p: Mapping[str, float], kind: str, x: np.ndarray) -> np.ndarray:
    """Force over first area from the work of the test: the derivative of the energy by the movement, by a complex step."""
    z = x + 1e-30j
    s = {"uniaxial": (z, z ** -0.5, z ** -0.5), "planar": (z, 1.0, 1.0 / z), "equibiaxial": (z, z, z ** -2.0)}[kind]
    return np.asarray(energy(law, p, s).imag / 1e-30 / (2.0 if kind == "equibiaxial" else 1.0))


@pytest.mark.parametrize("law", sorted(RUBBERS))
def test_cl1_the_answer_of_a_rubber(law: str) -> None:
    x = np.concatenate([np.linspace(0.6, 0.95, 5), np.linspace(1.05, 2.5, 12)])
    for kind in SPECIMENS:
        exact, off = closed(law, RUBBERS[law], kind, x), []
        for kappa in (1e3, 1e4, 1e5, 1e6):
            y = answer(cal._made(law, {**RUBBERS[law], "kappa": kappa}), kind, x)
            off.append(float(np.abs(y - exact).max() / np.abs(exact).max()))
        print(f"CL1 {law}, {kind}: " + ", ".join(f"{v:.1e}" for v in off))
        assert off[-1] <= 2e-5
        assert all(5.0 <= a / b <= 20.0 for a, b in zip(off, off[1:], strict=False))


@pytest.mark.parametrize("law", sorted(METALS))
def test_cl2_derivatives_along_a_path(law: str) -> None:
    """The derivative of every stress of a bar by every number of the law, against differences of fourth order."""
    p, x = METALS[law], path([0.009, -0.009, 0.004, -0.002, 0.012], 7)
    D = cal._bar_derivative(p, x, list(p))
    for j, k in enumerate(p):
        def y(t: float, k: str = k) -> np.ndarray:
            return answer(cal._made(law, {**p, k: p[k] * (1.0 + t)}), "bar", x)
        h = 2e-4
        d = (8.0 * (y(h) - y(-h)) - (y(2 * h) - y(-2 * h))) / 12.0 / h
        e = D[:, j] * p[k]                                                       # stress for a change of the whole number
        print(f"CL2 {law}, {k}: {np.abs(e - d).max() / 300.0:.1e}, largest {np.abs(e).max():.3g}")
        assert np.abs(e - d).max() <= 1e-7 * 300.0
        assert np.abs(e).max() <= 1e-9 * 300.0 if k == "nu" else np.abs(e).max() >= 1.0


def in_steps(law: Any, x: np.ndarray, finer: int) -> np.ndarray:
    """The bar with the implicit steps of the library, ``finer`` of them from one point to the next."""
    ends = np.concatenate([[0.0], x])
    way = np.concatenate([np.linspace(a, b, finer + 1)[1:] for a, b in zip(ends[:-1], ends[1:], strict=True)])
    e = np.zeros((len(way), 6))
    e[:, 0] = way
    return np.asarray(drive_material_point(law, e, np.zeros_like(e), np.arange(6) == 0, tol=1e-9 * law.sy).stress[finer - 1::finer, 0])


def by_rates(p: Mapping[str, float], x: np.ndarray) -> np.ndarray:
    """The same from the rate equations of Chaboche's law, written again and integrated by SciPy from turn to turn."""
    E, sy, Q, b = p["E"], p["yield"], p["Q"], p["b"]
    C, g = (np.array([p[f"{k}[{i}]"] for i in range(2)]) for k in ("C", "gamma"))
    z, before, out = np.zeros(4), 0.0, []                                                     # plastic strain, its length, two backstresses
    for e in x:
        s = math.copysign(1.0, e - before)
        first = z[0] + (s * (sy + Q * (1.0 - math.exp(-b * z[1]))) + z[2:].sum()) / E                                  # yields from this strain on
        start = first if s * (first - before) > 0.0 else before
        if s * (e - start) > 0.0:
            def rate(_: float, y: np.ndarray, s: float = s) -> np.ndarray:
                dp = E / (E + (C - s * g * y[2:]).sum() + Q * b * math.exp(-b * y[1]))
                return np.concatenate([[s * dp, dp], C * s * dp - g * y[2:] * dp]) * s
            z = solve_ivp(rate, (start, e), z, method="DOP853", rtol=1e-12, atol=1e-13).y[:, -1]
        before = e
        out.append(E * (e - z[0]))
    return np.array(out)


def test_cl13_the_spacing_of_the_points_does_not_matter() -> None:
    """After the slice was closed: a bar is integrated exactly between its points. Against the rate equations by SciPy, and against the implicit
    steps of the library, which come closer with their number (J2 has no such error)."""
    p, x = METALS["chaboche"], path([0.009, -0.009, 0.004, -0.002, 0.012], 7)
    law = cal._made("chaboche", p)
    y = answer(law, "bar", x)
    off = float(np.abs(by_rates(p, x) - y).max())
    steps = [in_steps(law, x, k) for k in (1, 8, 16, 32)]
    d = [float(np.abs(s - y).max()) for s in steps]
    limit = float(np.abs(2.0 * steps[3] - steps[2] - y).max())
    grown = np.abs(np.diff(x - y / p["E"], prepend=0.0)).max()
    bound = _late(law, np.array([grown]))
    whole = np.sort(np.concatenate([x[:7], np.linspace(0.0, 0.009, 50)[1:]]))
    dense = answer(law, "bar", whole)[np.searchsorted(whole, x[:7])]
    print(f"CL13: SciPy {off:.1e} MPa; implicit steps {', '.join(f'{v:.3g}' for v in d)} MPa, their limit {limit:.2g} MPa; more points {np.abs(dense - y[:7]).max():.1e}; "
          f"the page would say up to {bound:.3g} MPa for the first")
    assert off <= 1e-6 and 1.7 <= d[2] / d[3] <= 2.3 and limit <= 0.3 and d[0] > 10.0 and d[0] <= bound <= 4.0 * d[0]
    assert np.abs(dense - y[:7]).max() <= 1e-9
    j2 = cal._made("j2", METALS["j2"])
    assert np.abs(in_steps(j2, x, 1) - answer(j2, "bar", x)).max() <= 1e-8 * 300.0


def test_cl13_tests_that_the_fit_did_not_make() -> None:
    """Curves of the law with 64 steps between two points: the numbers come back, whatever the spacing. With the step of the points, as the slice had
    it first, C and gamma were 25 to 30 % too large and nothing said so."""
    p = {"E": 205e3, "nu": 0.3, "yield": 240.0, "Q": 60.0, "b": 12.0, "C[0]": 45e3, "gamma[0]": 300.0}
    law = cal._made("chaboche", p)
    T = [SpecimenTest(k, "bar", x, in_steps(law, x, 64), 3.0) for k, x in (("pulled", PULL), ("cycled", path([0.008, -0.008] * 3, 8)))]
    c = calibrate("chaboche", T, {"nu": 0.3}, starts=3, kind="synthetic")
    off = {k: c.values[k] / p[k] - 1.0 for k in c.names}
    print("CL13: " + ", ".join(f"{k} {100 * v:+.2f} %" for k, v in off.items()))
    assert max(abs(off[k]) for k in ("E", "yield", "C[0]", "gamma[0]")) <= 0.01 and max(abs(off[k]) for k in ("Q", "b")) <= 0.03


# ------------------------------------------------------------------------------------ CL3, CL4, CL5: numbers come back
@pytest.mark.parametrize("law", ["mooney_rivlin", "yeoh", "gent", "arruda_boyce", "ogden", "j2", "chaboche"])
def test_cl3_known_numbers_come_back(law: str) -> None:
    """Without scatter in the data, from starts that know nothing."""
    if law in RUBBERS:
        p, given, which = {**RUBBERS[law], "kappa": 1000.0}, {"kappa": 1000.0}, SPECIMENS
    else:
        p, given = METALS[law], {"nu": METALS[law]["nu"]}
        which = {"bar pulled": PULL} if law == "j2" else {"bar pulled": PULL, "bar cycled": CYCLES}
    terms = 2 if law in ("ogden", "chaboche") else 1
    c = calibrate(law, invented(law, p, which), given, terms=terms, starts=4, kind="synthetic")
    off = {k: abs(c.values[k] / p[k] - 1.0) for k in c.names}
    print(f"CL3 {law}: " + ", ".join(f"{k} {v:.0e}" for k, v in off.items()) + f"; {c.agree} of {c.starts} starts")
    assert c.determined and max(off.values()) <= 1e-6 and max(c.misfit.values()) <= 1e-7
    assert list(c.names) == [k for k in cal.parameter_names(law, terms) if k not in given]


def deviations(law: str, p: Mapping[str, float], which: Mapping[str, Any], given: dict[str, float], draws: int, seed: int, part: float = 0.015
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """For every draw of the scatter: distance of the fit from the truth in error bars, its square with their correlation, how much larger
    the sum of squares is at the truth than at the fit, and ``bend``."""
    rng, one, all_, more, bend = np.random.default_rng(seed), [], [], [], []
    for _ in range(draws):
        T = invented(law, p, which, part, rng)
        c = calibrate(law, T, given, starts=1, kind="synthetic")
        assert c.determined and c.report.std_nominal is not None and c.correlation is not None
        z = np.array([c.values[k] - p[k] for k in c.names]) / c.report.std_nominal
        one.append(z)
        all_.append(float(z @ np.linalg.solve(c.correlation, z)))
        true, best = (sum(float((((answer(cal._made(law, v), t.kind, t.x) - t.y) / t.scatter) ** 2).sum()) for t in T) for v in (p, c.values))
        more.append(true - best)
        bend.append(float(c.bend or 0.0))
    return np.array(one), np.array(all_), np.array(more), np.array(bend)


def judge(name: str, z: np.ndarray, q: np.ndarray, more: np.ndarray, bend: np.ndarray, ellipse: bool = True) -> None:
    n, p = z.shape
    inside = (np.abs(z) <= 1.959964).mean(axis=0)
    fit, best = float(kstest(q, chi2(p).cdf).pvalue), float(kstest(more, chi2(p).cdf).pvalue)
    print(f"CL4 {name}: {n} draws, inside 95 %: " + ", ".join(f"{100 * v:.0f}" for v in inside) + f" %; mean square {q.mean():.2f} for {p}; "
          f"mean {np.abs(z.mean(axis=0)).max():.2f}; p of the distribution {fit:.3f}; sum of squares at the truth {more.mean():.2f} above the best, "
          f"p {best:.3f}; bend {np.median(bend):.2g}, more than a half in {100 * (bend > 0.5).mean():.0f} %")
    assert inside.min() >= 0.95 - 4.0 * math.sqrt(0.95 * 0.05 / n)
    assert np.abs(z.mean(axis=0)).max() <= 4.0 / math.sqrt(n)
    assert abs(more.mean() - p) <= 4.0 * math.sqrt(2.0 * p / n) and best >= 1e-4                              # after the first run: the best place is the best
    assert (abs(q.mean() - p) <= 4.0 * math.sqrt(2.0 * p / n) and fit >= 1e-4) == ellipse
    assert (np.median(bend) < 0.5) == ellipse


@pytest.mark.parametrize("law", ["mooney_rivlin", "yeoh"])
def test_cl4_error_bars_are_as_large_as_they_should_be(law: str) -> None:
    p = {**RUBBERS[law], "kappa": 1000.0}
    judge(law, *deviations(law, p, {"uniaxial": UNI, "equibiaxial": EQUI}, {"kappa": 1000.0}, 60, 7))


@pytest.mark.slow
@pytest.mark.parametrize("law", ["gent", pytest.param("j2", marks=pytest.mark.xfail(
    strict=True, reason="missed as registered: with 1.5 % scatter one pull does not determine the rate in every draw, and in one of three the hardening ends at zero"))])
def test_cl4_error_bars_of_curved_laws(law: str) -> None:
    if law == "j2":
        judge(law, *deviations(law, METALS["j2"], {"bar pulled": PULL}, {"nu": 0.33}, 120, 11))
    else:
        p = {**RUBBERS[law], "kappa": 1000.0}
        judge(law, *deviations(law, p, {"uniaxial": UNI, "equibiaxial": EQUI}, {"kappa": 1000.0}, 120, 12))


@pytest.mark.slow
@pytest.mark.parametrize("part,ellipse", [(0.0005, True), (0.002, False)])
def test_cl4_a_metal_and_the_size_of_its_scatter(part: float, ellipse: bool) -> None:
    """After the first run: the same bar with less scatter, so that every number is several error bars away from zero. The single bars and the
    best place are right in both cases. With 0.2 % the numbers that fit do not lie in the ellipse of the covariance any more, and ``bend`` says so."""
    judge(f"j2, {100 * part:g} %", *deviations("j2", METALS["j2"], {"bar pulled": PULL}, {"nu": 0.33}, 120, 11, part), ellipse)


@pytest.mark.parametrize("seed", [17, 18])
def test_cl14_points_that_follow_each_other(seed: int) -> None:
    """After the slice was closed: curves with 200 points whose errors run along the curve (correlation 0.9 from one to the next), as a machine
    records them. The bars of points that scatter on their own would be four times too small; those of the fit hold the truth."""
    p, rng = {**RUBBERS["mooney_rivlin"], "kappa": 1000.0}, np.random.default_rng(seed)
    which = {"uniaxial": np.linspace(1.02, 2.6, 200), "equibiaxial": np.linspace(1.02, 1.75, 200)}
    inside, plain, counts = [], [], []
    for _ in range(60):
        T = []
        for t in invented("mooney_rivlin", p, which, 0.015):
            e = rng.normal(size=200)
            for i in range(1, 200):
                e[i] = 0.9 * e[i - 1] + math.sqrt(1.0 - 0.81) * e[i]
            T.append(SpecimenTest(t.name, t.kind, t.x, t.y + e * t.scatter, t.scatter))
        c = calibrate("mooney_rivlin", T, {"kappa": 1000.0}, starts=1, kind="synthetic")
        assert c.std is not None and c.report.std_nominal is not None
        off = np.array([c.values[k] - p[k] for k in c.names])
        inside.append(np.abs(off) <= 1.96 * np.array([c.std[k] for k in c.names]))
        plain.append(np.abs(off) <= 1.96 * c.report.std_nominal)
        counts += list(c.counts.values())
    a, b = np.mean(inside, axis=0), np.mean(plain, axis=0)
    print(f"CL14: inside 95 %: {100 * a.min():.0f} %, with bars of single points {100 * b.max():.0f} %; 200 points count as {np.median(counts):.0f}, by theory {200 * 0.1 / 1.9:.0f}")
    assert a.min() >= 0.95 - 4.0 * math.sqrt(0.95 * 0.05 / 60) and b.max() <= 0.7 and 5.0 <= np.median(counts) <= 25.0


@pytest.mark.parametrize("law", ["mooney_rivlin", "yeoh", "gent", "ogden"])
def test_cl5_two_other_ways_to_fit(law: str) -> None:
    """The closed forms of constant volume with the normal equations (Mooney-Rivlin, Yeoh) or with MINPACK (Gent, one term of Ogden)."""
    p = {k: v for k, v in RUBBERS[law].items() if not k.endswith("[1]")}
    kappa = 1e6
    T = invented(law, {**p, "kappa": kappa}, {"uniaxial": UNI, "equibiaxial": EQUI}, 0.02, np.random.default_rng(3))
    c = calibrate(law, T, {"kappa": kappa}, starts=4, kind="synthetic")
    y, s, names = np.concatenate([t.y for t in T]), np.concatenate([t.scatter for t in T]), list(c.names)

    def curve(_: Any, *th: float) -> np.ndarray:
        return np.concatenate([closed(law, dict(zip(names, th, strict=True)), t.kind, t.x) for t in T])
    if law in ("mooney_rivlin", "yeoh"):
        A = np.column_stack([curve(None, *row) for row in np.eye(len(names))]) / s[:, None]
        N = np.linalg.inv(A.T @ A)
        theta, cov = N @ (A.T @ (y / s)), N
    else:
        theta, cov = curve_fit(curve, None, y, [0.7 * p[k] for k in names], s, absolute_sigma=True, xtol=1e-12, ftol=1e-12)
    bar = np.sqrt(np.diag(cov))
    assert c.report.std_nominal is not None and c.correlation is not None
    off = np.abs(np.array([c.values[k] for k in names]) - theta) / bar
    print(f"CL5 {law}: numbers {off.max():.1e} of an error bar, error bars {np.abs(c.report.std_nominal / bar - 1).max():.1e}, "
          f"correlation {np.abs(c.correlation - cov / np.outer(bar, bar)).max():.1e}")
    assert off.max() <= 1e-2 and np.abs(c.report.std_nominal / bar - 1.0).max() <= 1e-3
    assert np.abs(c.correlation - cov / np.outer(bar, bar)).max() <= 1e-3


# ------------------------------------------------------------------------------ CL6, CL7, CL8: what tests cannot tell
def write_tests(folder: Path, T: list[SpecimenTest], factor: float = 1.0) -> dict[str, Any]:
    """The tables of the tests and their part of a calibration file."""
    out = {}
    for t in T:
        file = t.name.replace(" ", "_") + ".csv"
        column = "strain" if t.kind == "bar" else "stretch"
        folder.joinpath(file).write_text(f"{column},stress\n" + "".join(f"{a!r},{b * factor!r}\n" for a, b in zip(t.x.tolist(), t.y.tolist(), strict=True)),
                                         encoding="utf-8")
        out[t.name] = {"file": file, "kind": t.kind, "scatter": float(t.scatter[0]) * factor, "held_out": t.held_out}
    return out


def spec(law: str, tests: dict[str, Any], **more: Any) -> dict[str, Any]:
    return {"name": f"invented {law}", "units": {"stress": "MPa"}, "data": "synthetic", "date": datetime.date(2026, 12, 27), "law": law, "tests": tests,
            "starts": 4, **more}


def run_file(folder: Path, content: dict[str, Any], name: str = "tests") -> tuple[dict[str, Any], Path, int]:
    """The command on a file with this content: calibration.json, folder, exit code."""
    (folder / f"{name}.yaml").write_text(yaml.safe_dump(content, sort_keys=False), encoding="utf-8")
    _, out, code = write_calibration(folder / f"{name}.yaml", folder / f"out_{name}", lambda _: None)
    return json.loads((out / "calibration.json").read_text(encoding="utf-8")), out, code


CASES = {
    "the bulk modulus of a rubber": ("yeoh", {**RUBBERS["yeoh"], "kappa": 1000.0}, {"uniaxial": UNI, "planar": PLANAR}, {}, {"kappa"},
                                     {"fixed": {"kappa": 1000.0}}, {}),
    "Poisson's ratio of a bar": ("j2", METALS["j2"], {"bar pulled": PULL}, {}, {"nu"}, {"fixed": {"nu": 0.33}}, {}),
    "a wide strip alone": ("mooney_rivlin", {**RUBBERS["mooney_rivlin"], "kappa": 1000.0}, {"planar": PLANAR}, {"fixed": {"kappa": 1000.0}}, {"C10", "C01"},
                           {"fixed": {"kappa": 1000.0}}, {"uniaxial": UNI}),
    "a bar that does not yield": ("j2", METALS["j2"], {"bar pulled": np.linspace(2e-4, 2.5e-3, 12)}, {"fixed": {"nu": 0.33}},
                                  {"yield", "hardening", "saturation", "rate"}, {"fixed": {"nu": 0.33}}, {"bar pulled further": PULL})}


@pytest.mark.parametrize("case", sorted(CASES))
def test_cl6_what_the_tests_cannot_tell(tmp_path: Path, case: str) -> None:
    """The numbers that the tests do not determine are named, there is no card; with what is missing there is one."""
    law, p, which, fixed, names, enough, further = CASES[case]
    rng = np.random.default_rng(5)
    s, out, code = run_file(tmp_path, spec(law, write_tests(tmp_path, invented(law, p, which, 0.01, rng)), **fixed))
    said = " ".join(s["remarks"])
    print(f"CL6 {case}: {s['remarks']}")
    assert not s["determined"] and code == 1 and not (out / "card.yaml").exists()
    assert all(k in said for k in names)
    s, out, code = run_file(tmp_path, spec(law, write_tests(tmp_path, invented(law, p, {**which, **further}, 0.01, rng)), **enough), "tests")
    assert s["determined"] and code == 0 and (out / "card.yaml").exists()
    assert any("stretched in another way" in t for t in s["remarks"]) == (len({t["kind"] for t in s["tests"].values()}) == 1 and law not in METALS)


def test_cl7_the_fit_does_not_see_what_is_held_out(tmp_path: Path) -> None:
    """Other numbers in the table that is held out, another limit: the same fit to the last bit; only the verdict changes."""
    p, rng = {**RUBBERS["yeoh"], "kappa": 1000.0}, np.random.default_rng(9)
    T = invented("yeoh", p, {"uniaxial": UNI, "planar": PLANAR, "equibiaxial": EQUI}, 0.01, rng, ("equibiaxial",))
    wild = [t if not t.held_out else SpecimenTest(t.name, t.kind, np.linspace(1.2, 6.0, 40), np.linspace(50.0, -90.0, 40), 7.0, True) for t in T]
    same = [calibrate("yeoh", v, {"kappa": 1000.0}, kind="synthetic") for v in (T, wild, T[:2])]
    for c in same[1:]:
        assert c.values == same[0].values and c.std == same[0].std and c.at_border == same[0].at_border and c.agree == same[0].agree
        assert c.left_out == same[0].left_out
    more = {"fixed": {"kappa": 1000.0}, "accept": {"misfit": 0.04}}
    good, _, code = run_file(tmp_path, spec("yeoh", write_tests(tmp_path, T), **more))
    bad, _, other = run_file(tmp_path, spec("yeoh", write_tests(tmp_path, wild), **more))
    assert good["parameters"] == bad["parameters"] and good["correlation"] == bad["correlation"]
    assert good["remarks"] == [t for t in bad["remarks"] if not t.startswith("equibiaxial: ")]        # a remark on the table that is held out may come
    assert good["held out"]["equibiaxial"]["verdict"] == "confirmed" and code == 0
    assert bad["held out"]["equibiaxial"]["verdict"] == "refuted" and other == 1
    none, _, code = run_file(tmp_path, spec("yeoh", write_tests(tmp_path, T), fixed={"kappa": 1000.0}))
    assert none["held out"]["equibiaxial"]["verdict"] == "not judged" and code == 0
    print(f"CL7: held out {good['held out']['equibiaxial']['misfit']:.4f} of the right table, {bad['held out']['equibiaxial']['misfit']:.2f} of the wrong one")


def test_cl8_a_wrong_law_and_a_scatter_that_is_too_small(tmp_path: Path) -> None:
    """A rubber that stiffens, fitted up to a stretch of 2.6 and held out up to 4: Yeoh's law is confirmed, Mooney-Rivlin is not. A scatter
    that is stated three times too small shows in the distance of the points, and the error bars grow with it."""
    p, rng = {"C10": 0.33, "C20": -0.009, "C30": 0.0009, "kappa": 1000.0}, np.random.default_rng(21)
    which = {"uniaxial": np.linspace(1.05, 2.6, 30), "planar": np.linspace(1.05, 2.4, 25), "uniaxial far": np.linspace(1.2, 4.0, 25)}
    T, out = invented("yeoh", p, which, 0.01, rng, ("uniaxial far",)), {}
    for law in ("yeoh", "mooney_rivlin"):
        s, folder, code = run_file(tmp_path, spec(law, write_tests(tmp_path, T), fixed={"kappa": 1000.0}, accept={"misfit": 0.05}), law)
        out[law] = s
        v = s["held out"]["uniaxial far"]
        print(f"CL8 {law}: spread {s['spread']:.2f}, held out {100 * v['misfit']:.1f} % {v['verdict']}, remarks {s['remarks']}")
        assert (v["verdict"], code) == (("confirmed", 0) if law == "yeoh" else ("refuted", 1))
    assert out["yeoh"]["spread"] <= 1.4 and not any("another law" in t or "another shape" in t for t in out["yeoh"]["remarks"])
    assert out["mooney_rivlin"]["spread"] >= 1.5 and any("another law" in t for t in out["mooney_rivlin"]["remarks"])
    small = [SpecimenTest(t.name, t.kind, t.x, t.y, t.scatter / 3.0) for t in T[:2]]
    a, b = (calibrate("yeoh", v, {"kappa": 1000.0}, kind="synthetic") for v in (T[:2], small))
    assert a.std is not None and b.std is not None and a.report.std_nominal is not None
    n = sum(len(t.x) for t in small) - 3
    print(f"CL8: spread {b.spread:.2f} for a third of the scatter")
    assert abs(b.spread - 3.0 * float(a.report.residual_std or 0.0)) <= 1e-3 and abs(b.spread - 3.0) <= 3.0 * 4.0 / math.sqrt(2.0 * n)
    for i, k in enumerate(a.names):
        assert abs(b.std[k] / (float(a.report.std_nominal[i]) * float(a.report.residual_std or 0.0)) - 1.0) <= 1e-3


# --------------------------------------------------------------------------------------- CL9 to CL12: files and parts
@cache
def exact_fit(law: str) -> Calibration:
    p = {**RUBBERS[law], "kappa": 1000.0} if law in RUBBERS else METALS[law]
    which = SPECIMENS if law in RUBBERS else {"bar pulled": PULL} if law == "j2" else {"bar pulled": PULL, "bar cycled": CYCLES}
    return calibrate(law, invented(law, p, which), {"kappa": 1000.0} if law in RUBBERS else {"nu": p["nu"]}, terms=2 if law in ("ogden", "chaboche") else 1,
                     starts=2, kind="synthetic")


def part_file(folder: Path, card: str, kind: str, to: float, name: str, step: float = 0.125) -> Path:
    """One cell, two centimetres long, in metres and newtons, held and moved as the test does; a bar goes back and forth."""
    sides = {"uniaxial": (), "planar": ("front",), "equibiaxial": (), "bar": ()}[kind]
    length = 0.02
    loads = [{"type": "displacement", "where": "right", "components": "x", "value": (to if kind == "bar" else to - 1.0) * length}]
    if kind == "equibiaxial":
        loads.append({"type": "displacement", "where": "top", "components": "y", "value": (to - 1.0) * length})
    table = [[0, 0], [1, 1], [2, -1], [3, 1]] if kind == "bar" else [[0, 0], [1, 1]]
    content = {
        "name": name, "units": {"length": "m", "force": "N"}, "part": {"type": "box", "size": [length, length, 0.01], "cells": [1, 1, 1]},
        "mesh": {"element": "H8"}, "material": {"card": card},
        "supports": [{"type": "fixed", "where": "left", "components": "x"}, {"type": "fixed", "where": "bottom", "components": "y"},
                     {"type": "fixed", "where": "back", "components": "z"}, *({"type": "fixed", "where": s, "components": "z"} for s in sides)],
        "loads": {"move": loads}, "history": {"loads": {"move": {"table": table}}, "step": step, "large": kind != "bar", "report": {"end": table[-1][0]}},
        "results": [{"reaction": "left"}]}
    f = folder / f"{name}.yaml"
    f.write_text(yaml.safe_dump(content, sort_keys=False), encoding="utf-8")
    return f


@pytest.mark.parametrize("law", ["mooney_rivlin", "yeoh", "gent", "arruda_boyce", "ogden", "j2", "chaboche"])
def test_cl9_the_card_in_a_part(tmp_path: Path, law: str) -> None:
    """The force on a cell that an analysis calculates with the card is the one that the fitted law gave; the part says where it goes beyond the
    tests of its card."""
    p = {**RUBBERS[law], "kappa": 1000.0} if law in RUBBERS else METALS[law]
    which = SPECIMENS if law in RUBBERS else {"bar pulled": PULL} if law == "j2" else {"bar pulled": PULL, "bar cycled": CYCLES}
    given = {"fixed": {"kappa": 1000.0}} if law in RUBBERS else {"fixed": {"nu": p["nu"]}}
    s, out, code = run_file(tmp_path, spec(law, write_tests(tmp_path, invented(law, p, which)), terms=2 if law in ("ogden", "chaboche") else 1, **given))
    assert code == 0
    m = cal._made(law, {k: v["value"] for k, v in s["parameters"].items()})
    for kind, to in {"uniaxial": 2.4, "planar": 2.0, "equibiaxial": 1.6}.items() if law in RUBBERS else [("bar", 0.008)]:
        def pulled(step: float, kind: str = kind, to: float = to) -> tuple[Outcome, float]:
            o, _, _ = analyse(part_file(tmp_path, f"{out.name}/card.yaml", kind, to, f"{kind}_part", step), tmp_path / kind)
            return o, -float(o.summary["results"][0]["cases"]["end"]["value"][0])
        o, got = pulled(0.125)
        x = path([to, -to, to], 8) if kind == "bar" else np.array([to])
        force = answer(m, kind, x)[-1] * 1e6 * 0.02 * 0.01                                                      # MPa on 2 cm by 1 cm
        if law == "chaboche":                                       # after the slice was closed: the history has an error of its steps, the fit has none
            (_, two), (fine, four) = pulled(1 / 32), pulled(1 / 64)
            said = [[f["text"] for f in q.summary["findings"] if f["code"] == "steps"] for q in (o, fine)]
            assert said[0] and "history.step" in said[0][0] and not said[1]
            print(f"CL9 chaboche: {got / force - 1:.1e}, {two / force - 1:.1e} and {four / force - 1:.1e} off with 8, 32 and 64 steps a turn")
            assert abs(four / force - 1.0) <= 0.01 and 1.6 <= (two - force) / (four - force) <= 2.4
            got = 2.0 * four - two
        print(f"CL9 {law}, {kind}: {got:.8g} N and {force:.8g} N")
        assert abs(got / force - 1.0) <= (1e-3 if law == "chaboche" else 1e-7)
        assert not any(f["code"] == "beyond_tests" for f in o.summary["findings"])
        assert o.summary["records"]["material"]["digest"] and "law" not in o.summary["records"]["material"]["values"]
    far = ("uniaxial", 3.4) if law in RUBBERS else ("bar", 0.06)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ValidityWarning)
        o, _, _ = analyse(part_file(tmp_path, f"{out.name}/card.yaml", *far, "far_part"), tmp_path / "far")
    assert any(f["code"] == "beyond_tests" for f in o.summary["findings"])


def test_cl9_whose_range_it_is(tmp_path: Path) -> None:
    """After the first run: two materials, a card for one of them, and a card that forbids what its tests do not cover."""
    T = invented("yeoh", {**RUBBERS["yeoh"], "kappa": 1000.0}, {"uniaxial": np.linspace(1.05, 1.5, 12)})
    _, out, _ = run_file(tmp_path, spec("yeoh", write_tests(tmp_path, T), fixed={"kappa": 1000.0, "C30": RUBBERS["yeoh"]["C30"]}))
    f = tmp_path / "two.yaml"
    f.write_text(yaml.safe_dump({
        "name": "two", "units": {"length": "mm", "force": "N"}, "plane": "strain", "mesh": {"size": 3},
        "part": {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [20, 10], "names": ["bottom", "right", "top", "left"]},
                 "inside": [{"region": "stiff", "type": "rectangle", "lo": [3, 3], "hi": [8, 7]}]},
        "materials": {"part": {"card": f"{out.name}/card.yaml"}, "stiff": {"law": {"type": "yeoh", "C10": "20 MPa", "kappa": "50000 MPa"}}},
        "supports": [{"type": "fixed", "where": "left", "components": "x"}, {"type": "fixed", "where": "bottom", "components": "y"}],
        "loads": {"pull": [{"type": "displacement", "where": "right", "components": "x", "value": 14}]},
        "history": {"loads": {"pull": {"table": [[0, 0], [1, 1]]}}, "step": 0.125, "large": True, "report": {"end": 1}}}, sort_keys=False))
    o, _, _ = analyse(f, tmp_path / "a")
    said = [x for x in o.summary["findings"] if x["code"] == "beyond_tests"]
    print(f"CL9 two materials: {[x['text'] for x in said]}")
    assert len(said) == 1 and "stretch" in said[0]["text"] and "card.yaml" in said[0]["text"] and "stiff" not in said[0]["text"]
    card = out / "card.yaml"
    card.write_text(card.read_text().replace("extrapolation: warn", "extrapolation: forbid"))
    o, _, _ = analyse(f, tmp_path / "b")
    assert o.history is not None and "outside the range of validity" in o.history.stopped and "card.yaml" in o.history.stopped
    assert o.history.log[-1]["t"] < 1.0


def test_cl9_the_uncertainty_travels_with_the_card(tmp_path: Path) -> None:
    """The covariance that the card gives is the one of the fit, in SI units."""
    T = invented("yeoh", {**RUBBERS["yeoh"], "kappa": 1000.0}, {"uniaxial": UNI, "planar": PLANAR}, 0.01, np.random.default_rng(2))
    (tmp_path / "a.yaml").write_text(yaml.safe_dump(spec("yeoh", write_tests(tmp_path, T), fixed={"kappa": 1000.0})))
    r = run_calibration(read_calibration_file(tmp_path / "a.yaml"))
    assert r.card is not None and r.result.std is not None and r.result.correlation is not None
    names, C = load_material_card(r.card).covariance()
    s = np.array([r.result.std[k] for k in r.result.names]) * 1e6
    assert names == r.result.names and np.abs(C - r.result.correlation * np.outer(s, s)).max() <= 1e-9 * C.max()


def test_cl10_the_same_bytes_twice(tmp_path: Path) -> None:
    """Two folders, the same file and tables: the same three files, without a time or a path; one digit in a table changes its digest."""
    T = invented("mooney_rivlin", {**RUBBERS["mooney_rivlin"], "kappa": 1000.0}, SPECIMENS, 0.01, np.random.default_rng(4), ("planar",))
    seen = []
    for name in ("one", "another folder"):
        (tmp_path / name).mkdir()
        s, out, code = run_file(tmp_path / name, spec("mooney_rivlin", write_tests(tmp_path / name, T), fixed={"kappa": 1000.0}, accept={"misfit": 0.05}))
        assert code == 0
        seen.append({f.name: f.read_bytes() for f in sorted(out.iterdir())})
    assert set(seen[0]) == {"calibration.json", "card.yaml", "report.html"} and seen[0] == seen[1]
    assert all(str(tmp_path).encode() not in v for v in seen[0].values())
    assert {"digest of the file", "tests", "parameters", "correlation", "determined", "rank", "condition", "weakest combination", "left out", "held out",
            "covers", "seed"} <= set(s)
    assert all(len(t["sha256"]) == 64 for t in s["tests"].values())
    page = seen[0]["report.html"].decode()
    assert "http" not in page.replace("http://www.w3.org", "") and page.count("<svg") >= 4 and "Invented data" in page
    file = tmp_path / "one" / "uniaxial.csv"
    head, first, *rest = file.read_text(encoding="utf-8").splitlines()
    x, y = first.split(",")
    file.write_text("\n".join([head, f"{x},{float(y) * 1.001!r}", *rest]) + "\n", encoding="utf-8")
    _, _, code = write_calibration(tmp_path / "one" / "tests.yaml", tmp_path / "one" / "out_tests", lambda _: None)
    new = json.loads((tmp_path / "one" / "out_tests" / "calibration.json").read_text(encoding="utf-8"))
    assert code == 0 and new["digest of the file"] == s["digest of the file"] and new["parameters"] != s["parameters"]
    assert {k for k in s["tests"] if new["tests"][k]["sha256"] != s["tests"][k]["sha256"]} == {"uniaxial"}


def test_cl11_units_and_columns(tmp_path: Path) -> None:
    """The same tests in kilopascals; a column of strains; a scatter as a part of the largest stress."""
    T = invented("yeoh", {**RUBBERS["yeoh"], "kappa": 1000.0}, {"uniaxial": UNI, "planar": PLANAR}, 0.01, np.random.default_rng(8))
    a, _, _ = run_file(tmp_path, spec("yeoh", write_tests(tmp_path, T), fixed={"kappa": 1000.0}), "mpa")
    b, out, _ = run_file(tmp_path, {**spec("yeoh", write_tests(tmp_path, T, 1e3), fixed={"kappa": 1e6}), "units": {"stress": "kPa"}}, "kpa")
    for k in a["parameters"]:
        assert abs(b["parameters"][k]["value"] / a["parameters"][k]["value"] / 1e3 - 1.0) <= 1e-7
        assert b["parameters"][k]["unit"] == "kPa"
    ca, cb = (load_material_card(yaml.safe_load((tmp_path / f"out_{n}" / "card.yaml").read_text())) for n in ("mpa", "kpa"))
    assert abs(ca.model.C10 / cb.model.C10 - 1.0) <= 1e-7 and abs(ca.model.C10 / 1e6 / a["parameters"]["C10"]["value"] - 1.0) <= 1e-12
    for t in T:
        (tmp_path / f"{t.name}_e.csv").write_text("elongation,force per area\n" + "".join(
            f"{x - 1.0!r},{y!r}\n" for x, y in zip(t.x.tolist(), t.y.tolist(), strict=True)), encoding="utf-8")
    tests = {t.name: {"file": f"{t.name}_e.csv", "kind": t.kind, "x": "elongation", "y": "force per area", "strain": True} for t in T}
    c, _, _ = run_file(tmp_path, {**spec("yeoh", tests, fixed={"kappa": 1000.0}), "scatter": "1 %"}, "strain")
    for k in ("C10", "C20", "C30"):
        assert abs(c["parameters"][k]["value"] - a["parameters"][k]["value"]) <= 0.1 * a["parameters"][k]["std"]
    for t, mark in zip(T, (";", "\t"), strict=True):                               # as a spreadsheet writes it where 1,5 is one and a half
        rows = "".join(f"{x!r}{mark}{y!r}\n" for x, y in zip(t.x.tolist(), t.y.tolist(), strict=True)).replace(".", ",")
        (tmp_path / f"{t.name}_t.csv").write_text(f"stretch{mark}stress\n" + rows, encoding="utf-8-sig")
    d, _, _ = run_file(tmp_path, spec("yeoh", {t.name: {"file": f"{t.name}_t.csv", "kind": t.kind, "scatter": float(t.scatter[0])} for t in T}, fixed={"kappa": 1000.0}), "marks")
    assert d["parameters"] == a["parameters"]


MISTAKES = [
    ({"units": {"stress": "psi "}}, "units"), ({"law": "rubber"}, "law"), ({"terms": 2}, "terms"), ({"fixed": {"C40": 1.0}}, "fixed.C40"),
    ({"fixed": {"kappa": "much"}}, "fixed.kappa"), ({"bounds": {"C10": [2, 1]}}, "bounds.C10"), ({"accept": {"misfit": -1}}, "accept.misfit"),
    ({"date": "yesterday"}, "date"), ({"tests": {}}, "tests"), ({"data": "real"}, "data"), ({"source": {"title": "x"}}, "source.link"),
    ({"tests": {"a": {"file": "none.csv", "kind": "uniaxial", "scatter": 1.0}}}, "tests.a.file"),
    ({"tests": {"a": {"file": "uniaxial.csv", "kind": "uniaxial"}}}, "tests.a.scatter"),
    ({"tests": {"a": {"file": "uniaxial.csv", "kind": "bar", "x": "stretch", "scatter": 1.0}}}, "tests.a.kind"),
    ({"tests": {"a": {"file": "uniaxial.csv", "kind": "uniaxial", "scatter": "a lot"}}}, "tests.a.scatter"),
    ({"tests": {"a": {"file": "uniaxial.csv", "kind": "uniaxial", "x": "length", "scatter": 1.0}}}, "tests.a.x"),
    ({"tests": {"a": {"file": "uniaxial.csv", "kind": "uniaxial", "scatter": 1.0, "held_out": True}}}, "tests"),
    ({"scater": 1.0}, "scater")]


@pytest.mark.parametrize("change,place", MISTAKES, ids=[p + str(i) for i, (_, p) in enumerate(MISTAKES)])
def test_cl12_mistakes_have_a_place(tmp_path: Path, change: dict[str, Any], place: str, capsys: pytest.CaptureFixture[str]) -> None:
    T = invented("yeoh", {**RUBBERS["yeoh"], "kappa": 1000.0}, {"uniaxial": UNI, "planar": PLANAR})
    content = {**spec("yeoh", write_tests(tmp_path, T), fixed={"kappa": 1000.0}), **change}
    (tmp_path / "a.yaml").write_text(yaml.safe_dump(content), encoding="utf-8")
    with pytest.raises(ConfigError) as e:
        read_calibration_file(tmp_path / "a.yaml")
    assert place in [p for p, _ in e.value.errors]
    assert main(["calibrate", str(tmp_path / "a.yaml"), "--out", str(tmp_path / "o")]) == 2
    said = capsys.readouterr()
    assert place in said.out + said.err and not (tmp_path / "o").exists()


def test_cl12_cards_that_an_analysis_refuses(tmp_path: Path) -> None:
    """One source for one law; a card that is not there; a model that an analysis of a part does not know; a file without units."""
    out = write_calibration(ROOT / "examples" / "calibration" / "rubber.yaml", tmp_path / "rubber", lambda _: None)[1]
    good = yaml.safe_load(part_file(tmp_path, "rubber/card.yaml", "uniaxial", 1.5, "a").read_text())
    cards = ROOT / "examples" / "foundations" / "materials2"
    for material, units, place in (
            ({"card": "rubber/card.yaml", "law": {"type": "gent"}}, True, "material.law"), ({"card": "nowhere.yaml"}, True, "material.card"),
            ({"card": "rubber/card.yaml", "catalog": "steel"}, True, "material.catalog"), ({"card": "rubber/card.yaml"}, False, "material.card"),
            ({"card": str(cards / "foam_demonstration.yaml")}, True, "has no law"), ({"card": str(cards / "im7_8552_lamina.yaml")}, True, "'orthotropic'")):
        content = {**good, "material": material}
        if not units:
            del content["units"]
        (tmp_path / "b.yaml").write_text(yaml.safe_dump(content))
        with pytest.raises(ConfigError, match=place.replace(".", r"\.")):
            analyse(tmp_path / "b.yaml", tmp_path / "c")
    steel = {**good, "material": {"card": str(cards / "al_6061_t6_handbook.yaml")}, "history": {**good["history"], "large": False}}
    steel["loads"]["move"][0]["value"] = 0.02 * 0.02                                            # a strain of 2 %, beyond the yield stress
    (tmp_path / "b.yaml").write_text(yaml.safe_dump(steel))
    o, _, _ = analyse(tmp_path / "b.yaml", tmp_path / "c")
    y, E, H = 241.317, 68258.1, 600.0                                             # the numbers of the handbook, a straight line behind the yield stress
    stress = y + H * (0.02 - y / E) / (1.0 + H / E)
    got = -float(o.summary["results"][0]["cases"]["end"]["value"][0]) / 200.0
    print(f"CL12: a card of the handbook {got:.6f} MPa, by hand {stress:.6f} MPa")
    assert abs(got / stress - 1.0) <= 1e-7 and "literature" in o.summary["records"]["material"]["values"]["yield_stress"]["source"]
    assert (out / "card.yaml").exists()
    (tmp_path / "nothing.yaml").write_text((ROOT / "examples" / "calibration" / "rubber.yaml").read_text().replace("date: 2026-12-27\n", "").replace(
        "file: ", f"file: {ROOT / 'examples' / 'calibration'}/"))
    r, folder, code = write_calibration(tmp_path / "nothing.yaml", tmp_path / "rubber", lambda _: None)
    assert r.card is None and not (folder / "card.yaml").exists() and any("date" in t for t in r.summary["remarks"]) and code == 0


@pytest.mark.parametrize("name,true", [
    ("rubber", {"C10": 0.45, "C20": -0.02, "C30": 0.002}), ("steel", {"E": 205e3, "yield": 240.0, "C[0]": 45e3, "gamma[0]": 300.0, "Q": 60.0, "b": 12.0})])
def test_cl12_the_examples(tmp_path: Path, name: str, true: dict[str, float]) -> None:
    """The numbers that were put in lie within three error bars, and the test that was held out agrees."""
    s = write_calibration(ROOT / "examples" / "calibration" / f"{name}.yaml", tmp_path, lambda _: None)
    assert s[2] == 0 and s[0].card is not None
    off = {k: (s[0].summary["parameters"][k]["value"] - v) / s[0].summary["parameters"][k]["std"] for k, v in true.items()}
    print(f"CL12 {name}: " + ", ".join(f"{k} {v:+.1f}" for k, v in off.items()))
    assert max(map(abs, off.values())) <= 3.0
    assert all(v["verdict"] == "confirmed" for v in s[0].summary["held out"].values())
