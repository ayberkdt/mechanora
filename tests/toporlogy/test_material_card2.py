"""Material cards of schema 2 (docs/foundations/prereg/SB3_material_card_2.md, MR1-MR15). The numbers of the test cards are
invented unless a source is named."""
from __future__ import annotations

import copy
import math
import subprocess
import sys
import warnings
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml
from scipy.interpolate import RegularGridInterpolator

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import ArrudaBoyce, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.linear_elastic import isotropic_moduli
from toporlogy.core.material import Orthotropic
from toporlogy.core.properties import Constant, IsotropicModuliOfT, PropertyFunction, ThermoElasticPoint
from toporlogy.core.validity import SmallStrainWarning, ValidityWarning
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.mesh import box
from toporlogy.optimization.card_data import CARD_PROPERTIES, DATA_CLASSES, NOT_RECORDED, PROPERTY_FACTORS, RECORD_FIELDS
from toporlogy.optimization.material_cards import (MATERIAL_MODELS, MATERIAL_MODELS_2, load_material_card)
from toporlogy.optimization.material_identification import ValidityBoxError

ROOT = Path(__file__).resolve().parents[2]
ONE, TWO = ROOT / "examples" / "foundations" / "materials", ROOT / "examples" / "foundations" / "materials2"


def read(path: Path) -> dict[str, Any]:
    return dict(yaml.safe_load(path.read_text(encoding="utf-8")))


def base() -> dict[str, Any]:
    """A card that uses every block; numbers invented, called measured only to test the rules."""
    return {
        "schema": 2, "name": "base", "date": "2026-12-24", "model": "physical_j2",
        "units": {"stress": "MPa", "temperature": "K", "rate": "1/s", "angle": "deg", "time": "s"},
        "parameters": {"elasticity": {"E": 200e3, "nu": 0.3}, "yield_stress": 400.0, "hardening": 2000.0},
        "data": {"elasticity": {"class": "literature", "source": "book", "where": "Table 1"},
                 "yield_stress": {"class": "fitted", "calibration": "fit", "std": 8.0},
                 "hardening": {"class": "fitted", "calibration": "fit", "std": 150.0}},
        "correlation": {"parameters": ["yield_stress", "hardening"], "matrix": [[1.0, -0.6], [-0.6, 1.0]]},
        "validity": {"stress": [-600.0, 600.0], "temperature": [280.0, 320.0], "rotation": [0.0, 1.0]},
        "record": {"designation": "none", "specimen": "round bar", "extrapolation": "forbid", "samples": 4},
        "sources": {"book": {"title": "A book", "link": "https://example.org", "licence": "CC0-1.0", "read": "Table 1"},
                    "lab": {"title": "A test report", "link": NOT_RECORDED, "licence": NOT_RECORDED, "read": "all of it"}},
        "calibration": {"fit": {"data": ["bar 1", "bar 2"], "method": "least squares", "date": "2026-12-01",
                                "residual": "3 MPa"}},
        "validation": [{"data": ["bar 3"], "quantity": "stress at 2 % strain", "unit": "MPa", "predicted": 440.0,
                        "measured": 452.0, "band": 15.0, "date": "2026-12-02", "preregistered": "plan.md"},
                       {"data": ["bar 4"], "quantity": "stress at 5 % strain", "unit": "MPa", "predicted": 500.0,
                        "measured": 530.0, "band": 15.0, "date": "2026-12-02", "preregistered": False}],
        "properties": {"thermal": {"rho": {"value": 7.8, "unit": "g/cm^3", "class": "measured", "source": "lab",
                                           "where": "p. 3", "samples": 3}},
                       "fracture": {"G_Ic": {"value": 0.25, "unit": "kJ/m^2", "class": "assumed", "reason": "a guess",
                                             "range": [0.1, 0.5]}}}}


# ------------------------------------------------------------------------------------------------ MR1, MR2
FILES = sorted(TWO.glob("*.yaml"))


@pytest.mark.parametrize("card", [*(p.stem for p in FILES), "base"])
def test_mr1_round_trip(card: str) -> None:
    raw = base() if card == "base" else read(TWO / f"{card}.yaml")
    a = load_material_card(raw)
    d = a.to_dict()
    b = load_material_card(yaml.safe_load(yaml.safe_dump(d)))
    assert b.to_dict() == d and b.record() == a.record() and b.classes() == a.classes() and a.schema == 2


def test_mr2_cards_of_schema_1_are_read_as_before_and_say_what_they_do_not_know() -> None:
    files = sorted(ONE.glob("*.yaml"))
    assert len(files) == 10
    for p in files:
        raw = read(p)
        a, b = load_material_card(raw), load_material_card({"schema": 1, **raw})
        assert a.schema == b.schema == 1 and a.to_dict() == b.to_dict() and a.synthetic and a.label == "demonstration"
        assert set(a.classes().values()) == {"synthetic"} and a.on_outside == "warn"
        r = a.record()
        assert list(r) == list(RECORD_FIELDS) and len(r) == 22
        assert r["designation"] == r["calibration"] == r["validation"] == r["link"] == NOT_RECORDED
        assert r["source"] == raw["provenance"]["source"].strip()
    real = {**read(ONE / "physical_j2.yaml"), "provenance": {"source": "a report", "synthetic": False, "date": "2026-01-01",
                                                             "license": "CC0-1.0"}}
    assert load_material_card(real).label == NOT_RECORDED                       # schema 1 cannot say what the numbers are
    with pytest.raises(ValueError, match="needs schema: 2"):
        load_material_card({**read(ONE / "physical_j2.yaml"), "model": "gent"})
    for bad in (3, "2", True, 0):
        with pytest.raises(ValueError, match="^schema: "):
            load_material_card({**read(ONE / "physical_j2.yaml"), "schema": bad})


# ------------------------------------------------------------------------------------------------ MR3
def change(path: str, value: Any = None) -> Callable[[dict[str, Any]], None]:
    """Set the entry at a dotted path; without a value delete it."""
    def f(card: dict[str, Any]) -> None:
        *head, last = path.split(".")
        at: Any = card
        for k in head:
            at = at[int(k)] if isinstance(at, list) else at[k]
        if value is None:
            del at[last]
        else:
            at[last] = value
    return f


LIT = {"class": "literature", "source": "book", "where": "Table 1"}
REFUSED: dict[str, tuple[Callable[[dict[str, Any]], None], str]] = {
    "number without a class": (change("data.hardening"), "data.hardening"),
    "class unknown": (change("data.hardening.class", "tested"), "data.hardening.class"),
    "class missing": (change("data.hardening.class"), "data.hardening.class"),
    "entry without a number": (change("data.Q", LIT), "data.Q"),
    "measured without a source": (change("data.hardening", {"class": "measured", "where": "p. 1"}), "data.hardening.source"),
    "measured without a place": (change("data.hardening", {"class": "measured", "source": "lab"}), "data.hardening.where"),
    "place not recorded": (change("data.elasticity.where", NOT_RECORDED), "data.elasticity.where"),
    "source unknown": (change("data.elasticity.source", "paper"), "data.elasticity.source"),
    "literature with a fit": (change("data.hardening.class", "literature"), "data.hardening.calibration"),
    "fit without its data": (change("data.hardening.calibration"), "data.hardening.calibration"),
    "fit unknown": (change("data.hardening.calibration", "other"), "data.hardening.calibration"),
    "assumption with a source": (change("data.hardening", {"class": "assumed", "reason": "x", "range": [0.0, 1e4],
                                                           "source": "book"}), "data.hardening.source"),
    "assumption without a range": (change("data.hardening", {"class": "assumed", "reason": "x"}), "data.hardening.range"),
    "assumption without a reason": (change("data.hardening", {"class": "assumed", "range": [0.0, 1e4]}),
                                    "data.hardening.reason"),
    "assumption outside its range": (change("data.hardening", {"class": "assumed", "reason": "x", "range": [0.0, 1e3]}),
                                     "data.hardening.range"),
    "assumption for two numbers": (change("data.elasticity", {"class": "assumed", "reason": "x", "range": [0.0, 1e9]}),
                                   "data.elasticity.range"),
    "invented with a source": (change("data.hardening", {"class": "synthetic", "reason": "x", "source": "book"}),
                               "data.hardening.source"),
    "std of a block": (change("data.elasticity.std", 1.0), "data.elasticity.std"),
    "std negative": (change("data.hardening.std", -1.0), "data.hardening.std"),
    "samples not whole": (change("properties.thermal.rho.samples", 2.5), "properties.thermal.rho.samples"),
    "source not read": (change("sources.book.read", NOT_RECORDED), "sources.book"),
    "source without a licence entry": (change("sources.book.licence"), "sources.book.licence"),
    "empty field": (change("record.specimen", " "), "record.specimen"),
    "field that follows": (change("record.licence", "CC0"), "record.licence"),
    "field unknown": (change("record.colour", "red"), "record.colour"),
    "policy unknown": (change("record.extrapolation", "allow"), "record.extrapolation"),
    "fit checked with its own data": (change("validation.0.data", ["bar 1"]), "validation[0].data"),
    "band missing": (change("validation.0.band"), "validation[0].band"),
    "verdict written by hand": (change("validation.0.verdict", "passed"), "validation[0].verdict"),
    "band without a word on when": (change("validation.0.preregistered", ""), "validation[0].preregistered"),
    "invented number compared with a test": (change("data.elasticity", {"class": "synthetic", "reason": "x"}), "validation"),
    "calibration date": (change("calibration.fit.date", "1/12/2026"), "calibration.fit.date"),
    "correlation of a number without error": (change("correlation.parameters", ["yield_stress", "elasticity"]),
                                              "correlation.parameters"),
    "correlation not symmetric": (change("correlation.matrix", [[1.0, 0.5], [0.4, 1.0]]), "correlation.matrix"),
    "correlation above one": (change("correlation.matrix", [[1.0, 1.5], [1.5, 1.0]]), "correlation.matrix"),
    "property unknown": (change("properties.thermal.colour", {"value": 1.0, "unit": "1", **LIT}), "properties.thermal.colour"),
    "property in the wrong group": (change("properties.thermal.G_Ic", {"value": 1.0, "unit": "J/m^2", **LIT}),
                                    "properties.thermal.G_Ic"),
    "property without a class": (change("properties.thermal.rho.class"), "properties.thermal.rho.class"),
    "unit unknown": (change("properties.thermal.rho.unit", "lb/in^3"), "properties.thermal.rho.unit"),
    "property not positive": (change("properties.thermal.rho.value", -7.8), "properties.thermal.rho"),
    "model unknown": (change("model", "putty"), "model"), "key unknown": (change("note", "x"), "note"),
    "date missing": (change("date"), "date"), "parameters without data": (change("data"), "data"),
    "yaml number as text": (change("parameters.yield_stress", "4.0e2"), "parameters.yield_stress")}


@pytest.mark.parametrize("name", REFUSED)
def test_mr3_refusals_name_the_entry(name: str) -> None:
    mutate, path = REFUSED[name]
    card = base()
    mutate(card)
    with pytest.raises(ValueError) as e:
        load_material_card(card)
    assert str(e.value).startswith(path + ":"), str(e.value)


def test_mr4_every_class_has_a_way_in_and_shows_in_the_label() -> None:
    entry = {"measured": {"source": "lab", "where": "p. 1"}, "literature": {"source": "book", "where": "Table 1"},
             "fitted": {"calibration": "fit"}, "assumed": {"reason": "x", "range": [0.0, 1e4]}, "synthetic": {"reason": "x"}}
    assert set(entry) == set(DATA_CLASSES)
    label = {"measured": "sourced", "literature": "sourced", "fitted": "sourced", "assumed": "with assumptions",
             "synthetic": "demonstration"}
    for kind, d in entry.items():
        c = base()
        del c["validation"], c["correlation"], c["properties"]
        c["data"]["hardening"] = {"class": kind, **d}
        card = load_material_card(c)
        assert card.classes() == {"elasticity.E": "literature", "elasticity.nu": "literature", "yield_stress": "fitted",
                                  "hardening": kind}
        assert card.label == label[kind] and card.synthetic is (kind == "synthetic")
    card = load_material_card(base())
    assert card.classes()["properties.G_Ic"] == "assumed" and card.label == "with assumptions"


# ------------------------------------------------------------------------------------------------ MR5 .. MR7
def test_mr5_the_verdict_is_calculated() -> None:
    card = load_material_card(base())
    assert [c.inside for c in card.comparisons] == [True, False]
    assert [bool(c.preregistered) for c in card.comparisons] == [True, False]
    assert card.record()["validation"] == "1 of 2 comparisons inside their band, 1 of 2 with a band fixed beforehand"


def test_mr6_covariance_in_si_units() -> None:
    names, C = load_material_card(base()).covariance()
    s = np.array([8.0e6, 150.0e6])
    assert names == ("yield_stress", "hardening")
    assert np.allclose(C, [[s[0] ** 2, -0.6 * s[0] * s[1]], [-0.6 * s[0] * s[1], s[1] ** 2]], rtol=1e-14, atol=0.0)
    c = base()
    del c["correlation"]
    assert np.allclose(load_material_card(c).covariance()[1], np.diag(s ** 2), rtol=1e-14, atol=0.0)


T_, RATE, ANGLE = [300.0, 500.0, 800.0], [1e-4, 1e-2, 1.0, 1e3], [0.0, 45.0, 90.0]
TABLE = np.random.default_rng(7).uniform(300.0, 900.0, (3, 4, 3))


def with_table(policy: str = "forbid", **axes: Any) -> Any:
    c = {k: v for k, v in base().items() if k in ("schema", "name", "date", "sources")}
    c["validity"] = {}
    c["record"] = {"extrapolation": policy}
    c["properties"] = {"strength": {"yield_stress": {**axes, "unit": "MPa", "class": "measured", "source": "lab", "where": "x"}}}
    return load_material_card(c).properties["yield_stress"]


def test_mr7_tables_against_scipy() -> None:
    p = with_table(T=T_, rate=RATE, angle=ANGLE, values=TABLE.tolist())
    ref = RegularGridInterpolator((T_, np.log10(RATE), ANGLE), TABLE * 1e6)
    rng = np.random.default_rng(8)
    worst = 0.0
    for _ in range(200):
        t, r, a = rng.uniform(300.0, 800.0), 10.0 ** rng.uniform(-4.0, 3.0), rng.uniform(0.0, 90.0)
        want = float(ref((t, math.log10(r), a)))
        worst = max(worst, abs(p.at(t, r, a) / want - 1.0), abs(float(p.law(r, a)(t)) / want - 1.0))
    print(f"MR7: {worst:.1e}")
    assert worst <= 1e-12
    for i, t in enumerate(T_):
        for j, r in enumerate(RATE):
            for k, a in enumerate(ANGLE):
                assert abs(p.at(t, r, a) / (TABLE[i, j, k] * 1e6) - 1.0) <= 1e-14
    only = with_table(rate=RATE, values=TABLE[0, :, 0].tolist())
    assert abs(only.at(rate=1e-3) - 0.5e6 * (TABLE[0, 0, 0] + TABLE[0, 1, 0])) <= 1e-6 and isinstance(only.law(1.0), Constant)
    with pytest.raises(ValueError, match="depends on the rate"):
        only.at(temperature=300.0)


def test_mr7b_no_silent_extrapolation() -> None:
    p, q = with_table(T=T_, values=[1.0, 2.0, 3.0]), with_table("warn", T=T_, values=[1.0, 2.0, 3.0])
    for t in (299.0, 801.0, math.nan):
        with pytest.raises(ValueError, match="no extrapolation"):
            p.at(t)
    with pytest.warns(ValidityWarning, match="outside"):
        assert q.at(900.0) == 3.0e6
    with pytest.raises(ValueError):
        q.at(math.nan)
    with pytest.raises(ValueError):
        p.law()(900.0)


def test_mr8_property_laws_fit_the_models() -> None:
    c = read(TWO / "al_6061_t6_handbook.yaml")
    c["properties"]["elastic"] = {"E": {"T": [200.0, 400.0], "values": [70.0, 60.0], "unit": "GPa", "class": "synthetic",
                                        "reason": "test"}}
    c["properties"]["thermal"]["alpha"] = {"value": 2.3e-5, "unit": "1/K", "class": "synthetic", "reason": "test"}
    card = load_material_card(c)
    E, alpha = card.properties["E"].law(), card.properties["alpha"].law(domain=(200.0, 400.0))
    assert isinstance(E, PropertyFunction) and E.units == "Pa" and "synthetic" in E.source
    model = ThermoElasticPoint(IsotropicModuliOfT(E=E, nu=Constant(0.33, "1", "x", domain=(200.0, 400.0))), alpha, 293.0)
    assert abs(float(model.moduli.moduli(300.0).E) - 65.0e9) <= 1e-3
    assert abs(card.properties["k"].at(150.0) - 0.5 * (97.70 + 136.03)) <= 1e-12


# ------------------------------------------------------------------------------------------------ MR9 .. MR11
def model_card(model: str, parameters: dict[str, Any], validity: dict[str, Any], **units: str) -> dict[str, Any]:
    return {"schema": 2, "name": model, "date": "2026-12-24", "model": model, "units": {"stress": "MPa", **units},
            "parameters": parameters, "data": {"all": {"class": "synthetic", "reason": "test"}}, "validity": validity}


RUBBER = {"stretch": [0.4, 4.0], "volume": [0.9, 1.1]}
iso = isotropic_moduli(E=200e9, nu=0.3)
BUILT: dict[str, tuple[dict[str, Any], Any]] = {
    "chaboche": (model_card("chaboche", {"elasticity": {"E": 200e3, "nu": 0.3}, "yield_stress": 400.0, "C": [60e3, 10e3],
                                         "gamma": [600.0, 60.0], "Q": 60.0, "b": 8.0}, {"stress": [-600.0, 600.0]}),
                 Chaboche(iso.K, iso.G, 400e6, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0)),
    "finite_j2": (model_card("finite_j2", {"elasticity": {"E": 200e3, "nu": 0.3}, "yield_stress": 400.0, "hardening": 2000.0},
                             {"stress": [-900.0, 900.0]}), FiniteJ2Hencky(iso.K, iso.G, 400e6, hardening=2e9)),
    "mooney_rivlin": (model_card("mooney_rivlin", {"C10": 0.35, "C01": 0.15, "kappa": 1000.0}, RUBBER),
                      MooneyRivlin(0.35e6, 0.15e6, 1e9)),
    "yeoh": (model_card("yeoh", {"C10": 0.5, "C20": -0.02, "C30": 0.002, "kappa": 1000.0}, RUBBER), Yeoh(5e5, -2e4, 2e3, 1e9)),
    "gent": (model_card("gent", {"mu": 1.0, "Jm": 20.0, "kappa": 1000.0}, RUBBER), Gent(1e6, 20.0, 1e9)),
    "arruda_boyce": (model_card("arruda_boyce", {"mu": 1.0, "N": 8.0, "kappa": 1000.0}, RUBBER), ArrudaBoyce(1e6, 8.0, 1e9)),
    "ogden": (model_card("ogden", {"mu": [0.5, 0.1], "alpha": [1.3, -2.0], "kappa": 1000.0}, RUBBER),
              Ogden([0.5e6, 0.1e6], [1.3, -2.0], 1e9)),
    "cohesive": (model_card("cohesive", {"penalty": 1e15, "normal_strength": 30.0, "shear_strength": 60.0, "G_Ic": 0.3,
                                         "G_IIc": 0.9, "eta": 2.0}, {}, toughness="N/mm"),
                 CohesiveLaw(1e15, 30e6, 60e6, 300.0, 900.0, 2.0)),
    "orthotropic": (model_card("orthotropic", {"E1": 171e3, "E2": 9e3, "E3": 9e3, "G12": 5.3e3, "G13": 5.3e3, "G23": 3.4e3,
                                               "nu12": 0.32, "nu13": 0.32, "nu23": 0.4}, {}),
                    Orthotropic(171e9, 9e9, 9e9, 5.3e9, 5.3e9, 3.4e9, 0.32, 0.32, 0.4))}


def numbers(x: Any) -> list[float]:
    """All numbers in the attributes of a law, those of an inner small-strain law included."""
    out: list[float] = []
    for name, v in sorted(vars(x).items()):
        if name == "small":
            out.extend(numbers(v))
        elif isinstance(v, (int, float, tuple, list, np.ndarray)) and not isinstance(v, bool):
            a = np.asarray(v)
            if a.dtype.kind in "fi":
                out.extend(a.astype(float).ravel())
    return out


@pytest.mark.parametrize("name", MATERIAL_MODELS_2)
def test_mr9_new_models_are_the_ones_built_by_hand(name: str) -> None:
    raw, direct = BUILT[name]
    model = load_material_card(raw).model
    a, b = numbers(model), numbers(direct)
    assert type(model) is type(direct) and len(a) == len(b) > 2
    assert np.allclose(a, b, rtol=1e-14, atol=0.0)


def test_mr9b_the_cohesive_card_chooses_the_rule_of_the_mode_mix() -> None:
    p = {"penalty": 1e15, "normal_strength": 30.0, "shear_strength": 60.0, "G_Ic": 0.3, "G_IIc": 0.9, "eta": 2.0}
    for word, expected in ((None, "frozen"), ("frozen", "frozen"), ("current", "current")):
        card = load_material_card(model_card("cohesive", p if word is None else {**p, "history": word}, {}, toughness="N/mm"))
        assert card.model.history == expected and load_material_card(card.to_dict()).model.history == expected
    with pytest.raises(ValueError, match="history"):
        load_material_card(model_card("cohesive", {**p, "history": "last"}, {}, toughness="N/mm"))


def test_mr10_a_card_cannot_claim_stretches_without_ellipticity() -> None:
    card = load_material_card(read(TWO / "rubber_demonstration.yaml"))
    assert abs((card.ellipticity["uniform expansion"].lost_at or 0.0) - 1.3963) <= 1e-3
    assert "strong ellipticity lost in uniform expansion at 1.396" in card.record()["validity"]
    soft = lambda validity: model_card("ogden", {"mu": [1.0], "alpha": [0.5], "kappa": 1000.0}, validity)      # noqa: E731
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ValidityWarning)
        assert load_material_card(soft({"stretch": [0.3, 3.0], "volume": [0.9, 1.1]})).kind == "ogden"
        for bad in ({"stretch": [0.1, 8.0], "volume": [0.9, 1.1]}, {"stretch": [0.3, 3.0]}):
            with pytest.raises(ValueError, match=r"^validity.stretch: .* without strong ellipticity"):
                load_material_card(soft(bad))
        with pytest.raises(ValueError, match="^validity.stretch"):
            load_material_card(soft({}))


def turned(degrees: float, m: Any) -> np.ndarray:
    a = math.radians(degrees)
    R = np.array([[math.cos(a), -math.sin(a), 0.0], [math.sin(a), math.cos(a), 0.0], [0.0, 0.0, 1.0]])
    return np.asarray((m.points @ (R - np.eye(3)).T).reshape(-1))


def test_mr11_the_solver_takes_its_limits_from_the_card() -> None:
    m = box(2, 2, 2, 1.0, 1.0, 1.0)
    pd = np.arange(3 * m.n_nodes)
    c = base()
    card = load_material_card(c)                                                  # rotation up to 1 degree, forbid
    assert card.on_outside == "stop" and abs(card.validity.ranges["rotation"][1] - math.radians(1.0)) <= 1e-17
    p = HistoryProblem(m, card.model, validity=card.validity, on_outside=card.on_outside)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert p.step(TimeStep(0.0, 1.0, 300.0, 300.0), None, (pd, turned(0.9, m))).outside == ()
    with pytest.raises(StepRejected, match="rotation 1.1"):
        p.step(TimeStep(1.0, 1.0, 300.0, 300.0), None, (pd, turned(1.1, m)))
    with pytest.raises(StepRejected, match="temperature 330 K"):
        p.step(TimeStep(1.0, 1.0, 330.0, 300.0), None, (pd, turned(0.9, m)))
    c["record"]["extrapolation"] = "warn"
    card = load_material_card(c)
    p = HistoryProblem(m, card.model, validity=card.validity, on_outside=card.on_outside)
    with pytest.warns(SmallStrainWarning, match="rotation 1.1"):
        p.step(TimeStep(0.0, 1.0, 300.0, 300.0), None, (pd, turned(1.1, m)))
    with pytest.warns(ValidityWarning):
        card.check(temperature=400.0)
    with pytest.raises(ValidityBoxError):
        load_material_card(base()).check(temperature=400.0)
    # volume of a rubber
    card = load_material_card(read(TWO / "rubber_demonstration.yaml"))
    p = HistoryProblem(m, card.model, validity=card.validity, on_outside=card.on_outside)
    grow = lambda s: (pd, ((s - 1.0) * m.points).reshape(-1))                                                # noqa: E731
    assert p.step(TimeStep(0.0, 1.0), None, grow(1.01)).outside == ()
    with pytest.raises(StepRejected, match="volume 1.0"):
        p.step(TimeStep(1.0, 1.0), None, grow(1.02))


# ------------------------------------------------------------------------------------------------ MR12 .. MR15
def test_mr12_the_record_has_22_fields_and_hides_nothing() -> None:
    assert len(RECORD_FIELDS) == 22 and len(DATA_CLASSES) == 5
    r = load_material_card(base()).record()
    assert list(r) == list(RECORD_FIELDS)
    assert r["heat_treatment"] == r["process"] == NOT_RECORDED and r["samples"] == "4"
    assert r["temperature_range"] == "280 to 320 K" and r["strain_rate_range"] == NOT_RECORDED
    assert r["source"] == "[book] A book; [lab] A test report" and r["link"] == f"[book] https://example.org; [lab] {NOT_RECORDED}"
    assert r["location"] == "[book] Table 1; [lab] p. 3" and "bar 1, bar 2" in r["calibration"]
    assert r["correlation"] == "given for yield_stress, hardening"
    bare = {k: v for k, v in base().items() if k in ("schema", "name", "date", "model", "units", "parameters", "validity")}
    bare["data"] = {"all": {"class": "synthetic", "reason": "test"}}
    r = load_material_card(bare).record()
    assert sum(v == NOT_RECORDED for v in r.values()) >= 16
    assert r["validation"] == "not compared with a test" and r["calibration"] == "no number of this card was fitted here"


def test_mr13_command_line() -> None:
    out = subprocess.run([sys.executable, "-m", "toporlogy", "materials", "--card", str(TWO / "al_6061_t6_handbook.yaml")],
                         capture_output=True, text=True, encoding="utf-8", timeout=120, check=False)
    assert out.returncode == 0, out.stderr
    for text in ("with assumptions", "yield_stress", "literature", "assumed", "Table 3.6.2.0(b1)", NOT_RECORDED):
        assert text in out.stdout, text
    for name in RECORD_FIELDS:
        assert name in out.stdout
    bad = subprocess.run([sys.executable, "-m", "toporlogy", "materials", "--card", str(TWO / "nothing.yaml")],
                         capture_output=True, text=True, encoding="utf-8", timeout=120, check=False)
    assert bad.returncode != 0 and "nothing.yaml" in bad.stderr


def test_mr14_the_sourced_example_agrees_with_the_handbook_values_of_the_library() -> None:
    from toporlogy.core.material_data import engineering_material
    m, card = engineering_material("al_6061_t6"), load_material_card(read(TWO / "al_6061_t6_handbook.yaml"))
    model = card.model
    assert isinstance(model, PhysicalJ2)
    E = 9.0 * model.K * model.G / (3.0 * model.K + model.G)
    for value, key in ((E, "E"), (model.sy, "Fty"), (card.properties["ultimate_stress"].at(), "Ftu"),
                       (card.properties["rho"].at(), "rho"), (card.properties["elongation"].at(), "elongation")):
        assert abs(value / m.at(key) - 1.0) <= 1e-5, key
    for t in (100.0, 200.0, 300.0):
        assert abs(card.properties["k"].at(t) / m.at("k", t) - 1.0) <= 1e-4
    assert card.label == "with assumptions" and not card.synthetic
    assert {k for k, v in card.classes().items() if v == "assumed"} == {"hardening"}


def test_mr15_vocabulary() -> None:
    units = {u for g in CARD_PROPERTIES.values() for u in g.values()}
    assert units <= set(PROPERTY_FACTORS)
    names = [n for g in CARD_PROPERTIES.values() for n in g]
    assert len(names) == len(set(names)) and set(CARD_PROPERTIES) == {
        "elastic", "strength", "plastic", "rate", "thermal", "damage", "fracture", "fatigue", "creep"}
    assert not set(MATERIAL_MODELS) & set(MATERIAL_MODELS_2)
    assert set(BUILT) == set(MATERIAL_MODELS_2)
    c = copy.deepcopy(base())
    before = copy.deepcopy(c)
    load_material_card(c)
    assert c == before                                                                         # the input is not touched


def test_mr16_a_run_file_takes_a_card_of_schema_2() -> None:
    """Added after run 1: the same numbers in a card of schema 2 give the same structure, the resolved file can be written,
    and the first note says what the numbers are."""
    import json

    import torch

    from toporlogy.configuration.build import build_setup
    from toporlogy.configuration.resolve import read_config, resolve
    cfg = read_config(ROOT / "examples" / "foundations" / "creep_service.yaml")
    one = read(ONE / "norton_isothermal.yaml")
    two = {"schema": 2, "date": yaml.safe_load("2026-12-24"), "record": {"extrapolation": "warn"},
           "data": {"all": {"class": "synthetic", "reason": "test"}}, **{k: v for k, v in one.items() if k != "provenance"}}
    a, b = build_setup({**cfg, "material": one}), build_setup({**cfg, "material": two})
    assert b.notes[0] == f"material card {one['name']!r}: demonstration" and b.notes[1:] == a.notes
    w = torch.full((a.structure.ne,), 0.5, dtype=torch.float64)
    ra, rb = a.structure.response(w), b.structure.response(w)
    assert torch.equal(ra.u, rb.u) and torch.equal(ra.compliance, rb.compliance) and float(ra.compliance[-1]) > 0.0
    json.dumps(resolve({**cfg, "material": two}))
