"""Yield stress of printed IN625 against orientation: Hill's law calibrated at 0, 45 and 90 degrees predicts the other
angles (docs/foundations/prereg/SB5b_in625_orientation.md, VI1-VI4). Model, calibration rule and criteria were committed
before the data were read."""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

from toporlogy.core.cyclic_plasticity import Hill48, hill48_from_yields
from toporlogy.optimization.measured_data import MeasuredData, read_measured

SET = Path(__file__).resolve().parents[2] / "examples" / "foundations" / "measured" / "in625_orientation_moser_2024"


@lru_cache(maxsize=1)
def data() -> MeasuredData:
    return read_measured(SET)


def rows(scan: str) -> dict[float, tuple[float, float, str]]:
    """angle → (yield stress, standard deviation, role) of the valid tests."""
    d = data()
    return {float(a): (float(y), float(s), r) for k, a, y, s, r in zip(
        d.text("scan"), d.column("angle"), d.column("yield stress"), d.column("yield sd"), d.roles, strict=True)
        if k == scan and not math.isnan(y)}


def hill(y: tuple[float, float, float], angle: float) -> float:
    """Uniaxial yield stress of the law of the library at ``angle`` degrees from the axis."""
    t = math.radians(angle)
    n = np.array([math.sin(t), 0.0, math.cos(t)])
    law = Hill48(160e9, 80e9, y[0], hill48_from_yields(*y))
    return y[0] / float(law.yield_value(np.outer(n, n)[None])[0])


@lru_cache(maxsize=1)
def prediction() -> dict[float, dict[str, float]]:
    r = rows("XY")
    cal = {a: v for a, v in r.items() if v[2] == "calibration"}
    angles = tuple(sorted(cal))
    y: tuple[float, float, float] = (cal[angles[0]][0], cal[angles[1]][0], cal[angles[2]][0])
    sd = [cal[a][1] for a in angles]
    out = {}
    for a, (mean, s, role) in r.items():
        if role != "validation":
            continue
        slope = []
        for k in range(3):
            up, down = [list(y) for _ in range(2)]
            up[k], down[k] = y[k] * 1.001, y[k] * 0.999
            slope.append((hill((up[0], up[1], up[2]), a) - hill((down[0], down[1], down[2]), a)) / (0.002 * y[k]))
        model = math.sqrt(sum((g * x) ** 2 for g, x in zip(slope, sd, strict=True)))
        out[a] = {"measured": mean, "sd": s, "hill": hill(y, a), "model sd": model, "isotropic": sum(y) / 3.0,
                  "lines": float(np.interp(a, angles, y)), "band": 2.0 * math.hypot(s, model)}
    return out


def test_vi0_the_roles_follow_the_rule_of_the_preregistration() -> None:
    for scan in ("XY", "X"):
        valid = rows(scan)
        between = min((a for a in valid if 0.0 < a < 90.0), key=lambda a: (abs(a - 45.0), a))
        want = {a: "calibration" if a in (0.0, between, 90.0) else "validation" for a in valid}
        assert {a: v[2] for a, v in valid.items()} == want
    assert sorted(prediction()) == [30.0, 60.0]
    for a, p in prediction().items():
        print(f"VI {a:g} degrees: measured {p['measured'] / 1e6:.1f} ± {p['sd'] / 1e6:.1f} MPa; Hill {p['hill'] / 1e6:.1f} "
              f"({100 * (p['hill'] / p['measured'] - 1):+.1f} %), ± {p['model sd'] / 1e6:.1f} from the calibration, band "
              f"{p['band'] / 1e6:.1f}; isotropic {p['isotropic'] / 1e6:.1f}, straight lines {p['lines'] / 1e6:.1f}")


MISSED = pytest.param(60.0, marks=pytest.mark.xfail(strict=True, reason="pre-registered VI1 failed on the first run (24 Dec "
                      "2026): Hill's law gives 740.8 MPa at 60 degrees, measured 719.0 MPa, 21.8 MPa apart with a band of "
                      "21.7 MPa"))


@pytest.mark.parametrize("angle", [30.0, MISSED])
def test_vi1_the_held_out_angles_lie_in_the_band(angle: float) -> None:
    p = prediction()[angle]
    assert abs(p["hill"] - p["measured"]) <= p["band"]


def error(name: str) -> float:
    return float(np.mean([abs(p[name] - p["measured"]) for p in prediction().values()]))


@pytest.mark.xfail(strict=True, reason="pre-registered VI2 failed on the first run (24 Dec 2026): mean error 23.4 MPa, that "
                   "of an isotropic law 10.2 MPa")
def test_vi2_hill_is_closer_than_an_isotropic_law() -> None:
    print(f"VI2: mean error Hill {error('hill') / 1e6:.1f} MPa, isotropic {error('isotropic') / 1e6:.1f} MPa")
    assert error("hill") < error("isotropic")


@pytest.mark.xfail(strict=True, reason="pre-registered VI3 failed on the first run (24 Dec 2026): mean error 23.4 MPa, that "
                   "of straight lines between the calibration angles 13.9 MPa")
def test_vi3_hill_is_closer_than_straight_lines() -> None:
    print(f"VI3: mean error Hill {error('hill') / 1e6:.1f} MPa, straight lines {error('lines') / 1e6:.1f} MPa")
    assert error("hill") < error("lines")


def test_vi4_the_card_holds_the_measured_values() -> None:
    import yaml

    from toporlogy.optimization.material_cards import load_material_card
    path = SET.parents[1] / "materials2" / "in625_lpbf_as_built.yaml"
    card = load_material_card(yaml.safe_load(path.read_text(encoding="utf-8")))
    for a, (y, _, _) in rows("XY").items():
        assert card.properties["yield_stress"].at(angle=a) == pytest.approx(y, rel=1e-12)
    assert card.model is None and card.label == "sourced"
    assert abs(card.properties["yield_stress"].at(angle=15.0) - 0.5e6 * (653.8 + 715.9)) <= 1.0
    with pytest.raises(ValueError, match="no extrapolation"):
        card.properties["yield_stress"].at(angle=95.0)
