"""Test data kept as files (docs/foundations/prereg/SB5_measured_data.md, MD1-MD6), and the Hill48 coefficients from three
yield stresses (docs/foundations/prereg/SB5b_in625_orientation.md, HY1-HY2)."""
from __future__ import annotations

import math
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest

from toporlogy.core.constitutive import Kinematics, MaterialRequest
from toporlogy.core.cyclic_plasticity import Hill48, hill48_from_yields
from toporlogy.optimization.measured_data import MEASURED_ROLES, data_checksum, read_measured

SETS = Path(__file__).resolve().parents[2] / "examples" / "foundations" / "measured"
HEADER = "angle [deg],strength [MPa],n [1],note,role\n"
ROWS = "0,500,3,first,calibration\n45,,3,no value,validation\n90,700.5,2,last,validation\n"


def write(d: Path, text: str = HEADER + ROWS, **change: str) -> Path:
    d.mkdir(exist_ok=True)
    (d / "values.csv").write_bytes(text.encode())
    meta = {"name": "test", "title": "t", "link": "l", "licence": "c", "read": "all", "acquisition": "invented",
            "sha256": data_checksum(d / "values.csv"), "split": "s", "material": "none", **change}
    (d / "source.yaml").write_text("".join(f"{k}: {v!r}\n" for k, v in meta.items() if v is not None), encoding="utf-8")
    return d


@pytest.mark.parametrize("path", sorted(p for p in SETS.iterdir() if p.is_dir()), ids=lambda p: p.name)
def test_md1_every_set_of_the_repository(path: Path) -> None:
    m = read_measured(path)
    assert len(m) >= 5 and set(m.roles) <= set(MEASURED_ROLES) and m.source.read and m.source.licence
    for key in ("material", "method", "scatter", "split", "acquisition"):
        assert m.notes[key].strip(), key
    print(f"MD1 {path.name}: {len(m)} rows, " + ", ".join(f"{m.roles.count(r)} {r}" for r in MEASURED_ROLES))


def test_md2_a_changed_number_is_refused(tmp_path: Path) -> None:
    d = write(tmp_path / "a")
    read_measured(d)
    f = d / "values.csv"
    f.write_bytes(f.read_bytes().replace(b"700.5", b"700.4"))
    with pytest.raises(ValueError, match="checksum"):
        read_measured(d)


def test_md3_line_ends_do_not_matter(tmp_path: Path) -> None:
    d = write(tmp_path / "a")
    f, before = d / "values.csv", data_checksum(d / "values.csv")
    f.write_bytes(f.read_bytes().replace(b"\n", b"\r\n"))
    assert data_checksum(f) == before
    assert list(read_measured(d).column("strength")[[0, 2]]) == [500e6, 700.5e6]


def test_md4_roles_keep_the_rows_apart(tmp_path: Path) -> None:
    m = read_measured(write(tmp_path / "a"))
    assert list(m.column("strength", "calibration")) == [500e6] and list(m.rows("validation")) == [1, 2]
    assert math.isnan(m.column("strength", "validation")[0]) and list(m.column("angle")) == [0.0, 45.0, 90.0]
    assert m.text("note", "validation") == ("no value", "last") and list(m.column("n")) == [3.0, 3.0, 2.0]
    assert m.notes["material"] == "none" and m.units["strength"] == "MPa"
    with pytest.raises(ValueError, match="role"):
        m.rows("test")
    for bad in (lambda: m.column("note"), lambda: m.text("strength"), lambda: m.column("nothing")):
        with pytest.raises(KeyError):
            bad()


def test_md5_mixed_units_by_row(tmp_path: Path) -> None:
    m = read_measured(write(tmp_path / "a", "quantity,value,sd,unit,role\nE,200,2,GPa,input\nG_Ic,0.3,,kJ/m^2,input\n"))
    assert m.value("E") == 200e9 and m.value("G_Ic") == 300.0
    assert m.column("sd")[0] == 2e9 and math.isnan(m.column("sd")[1])
    with pytest.raises(KeyError, match="0 rows"):
        m.value("nu")


BROKEN: dict[str, tuple[Callable[[Path], Path], str]] = {
    "role missing": (lambda d: write(d, "a [1],b\n1,x\n"), "role"),
    "role unknown": (lambda d: write(d, "a [1],role\n1,test\n"), "line 2: role 'test'"),
    "unit unknown": (lambda d: write(d, "a [ksi],role\n1,input\n"), "unknown unit"),
    "unit of a row unknown": (lambda d: write(d, "quantity,value,unit,role\nE,1,psi,input\n"), "line 2: unknown unit 'psi'"),
    "cells missing": (lambda d: write(d, "a [1],role\n1\n"), "line 2: 1 cells"),
    "not a number": (lambda d: write(d, "a [1],role\nx,input\n"), "column 'a'"),
    "name twice": (lambda d: write(d, "a [1],a,role\n1,2,input\n"), "different names"),
    "no rows": (lambda d: write(d, "a [1],role\n"), "at least one row"),
    "licence missing": (lambda d: write(d, licence=""), "licence"), "split missing": (lambda d: write(d, split=""), "split")}


@pytest.mark.parametrize("name", BROKEN)
def test_md6_broken_sets_are_refused(name: str, tmp_path: Path) -> None:
    make, text = BROKEN[name]
    with pytest.raises(ValueError, match=text):
        read_measured(make(tmp_path / "a"))


# ------------------------------------------------------------------------------------------------ Hill48
def uniaxial(degrees: float) -> np.ndarray:
    """Unit tension at an angle to axis 3, in the plane of the axes 1 and 3."""
    t = math.radians(degrees)
    d = np.array([math.sin(t), 0.0, math.cos(t)])
    return np.outer(d, d)


@pytest.mark.parametrize("angle", [30.0, 45.0, 60.0])
def test_hy1_the_three_yield_stresses_come_back(angle: float) -> None:
    y0, y1, y2 = 620e6, 730e6, 700e6
    law = Hill48(160e9, 80e9, y0, hill48_from_yields(y0, y1, y2, angle))
    q = law.yield_value(np.array([uniaxial(a) for a in (0.0, angle, 90.0)]))
    assert np.abs(y0 / q / np.array([y0, y1, y2]) - 1.0).max() <= 1e-12
    # the same across the axis in every direction, and von Mises for three equal stresses
    around = [np.outer(d, d) for t in (0.0, 0.4, 1.1) for d in [np.array([math.cos(t), math.sin(t), 0.0])]]
    assert np.abs(y0 / law.yield_value(np.array(around)) / y2 - 1.0).max() <= 1e-12
    assert np.allclose(hill48_from_yields(1.0, 1.0, 1.0, angle), (0.5, 0.5, 0.5, 1.5, 1.5, 1.5), atol=1e-14)
    # and the law flows there: 0.1 % below elastic, 0.1 % above not
    s = uniaxial(20.0) * y0 / float(law.yield_value(uniaxial(20.0)[None])[0])
    eps = s / (2.0 * law.G) - np.eye(3) * np.trace(s) * (1.0 / (2.0 * law.G) - 1.0 / (3.0 * law.K)) / 3.0
    for f, flows in ((0.999, False), (1.001, True)):
        r = law.evaluate(Kinematics((f * eps)[None], "small"), None, law.initial_state(1), MaterialRequest())
        assert bool(r.trial_state["alpha"][0] > 0.0) is flows


def test_hy2_refusals() -> None:
    for args in ((0.0, 1.0, 1.0), (1.0, 1.0, 1.0, 0.0), (1.0, 1.0, 1.0, 90.0)):
        with pytest.raises(ValueError):
            hill48_from_yields(*args)
    with pytest.raises(ValueError, match="positive definite"):                    # no Hill law has these three stresses
        Hill48(160e9, 80e9, 1.0, hill48_from_yields(1.0, 1.0, 3.0))
