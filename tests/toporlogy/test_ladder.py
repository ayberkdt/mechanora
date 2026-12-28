"""LD — sizes and solvers at equal accuracy (preregistration: docs/foundations/prereg/FD_S06_ladder.md)."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from toporlogy.execution.cli import main
from toporlogy.execution.ladder import COLUMNS, model_of, run_step, steps_for, unknowns_of
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel

RECORD = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "fd_s06_ladder.json"


@pytest.mark.parametrize(("k", "element"), [(4, "T10"), (12, "H8"), pytest.param(12, "T10", marks=pytest.mark.slow)])
def test_ld1_ld2_ld6_two_solvers(k, element):
    a, b = run_step(k, element, "iterative"), run_step(k, element, "direct")
    print("LD1", k, element, a["work"] / b["work"] - 1.0, a["error_of_work"], b["error_of_work"], a["iterations"], a["second_iterations"], a["warm_iterations"])
    assert a["status"] == b["status"] == "ok" and a["unknowns"] == b["unknowns"] == unknowns_of(k, element)
    assert a["work"] == pytest.approx(b["work"], rel=1e-7)
    assert max(a["error_of_work"], b["error_of_work"]) <= 1e-8
    assert a["warm_iterations"] <= 0.8 * a["second_iterations"]
    assert all(a[c] is not None for c in COLUMNS if c not in ("modes_s", "frequency", "modes_status"))


def test_ld3_ld4_ld5_the_ladder_that_was_run():
    """The record of the whole ladder (docs/olcumler): what the test session itself has no time for."""
    r = json.loads(RECORD.read_text())
    assert r["dtype"] == "float64" and r["environment"]["cores"] and len(r["steps"]) == 14
    at = {(q["element"], q["method"], round(np.log10(q["unknowns"]))): q for q in r["steps"]}
    for e in ("H8", "T10"):
        small, big, direct = at[e, "iterative", 4], at[e, "iterative", 6], at[e, "direct", 6]
        print("LD3", e, big["unknowns"], big["iterations"], small["iterations"], big["peak_gb"], direct["status"])
        assert big["unknowns"] > 9e5 and big["status"] == "ok" and big["error_of_work"] <= 1e-8
        assert big["iterations"] <= 2 * small["iterations"]
        assert big["peak_gb"] < 7.0 and sum(big[k] for k in ("model_s", "setup_s", "first_s")) < 1200.0
        assert direct["status"].startswith("blocked")
        for n in (3, 4, 5) if e == "H8" else (4, 5):
            a, b = at[e, "iterative", n], at[e, "direct", n]
            assert a["status"] == b["status"] == "ok" and a["work"] == pytest.approx(b["work"], rel=1e-7)


@pytest.mark.parametrize("contrast", [1.0, 1000.0])
@pytest.mark.parametrize(("k", "element"), [(4, "T10"), (12, "H8")])
def test_ld7_frequencies(k, element, contrast):
    m = model_of(k, element, contrast)
    f, V = m.modes(6, method="iterative")
    d = m.modes(6, method="direct")[0]
    M = m.mass()
    W = V.reshape(-1, V.shape[2])
    print("LD7", k, element, contrast, np.abs(f / d - 1.0).max())
    assert np.abs(f / d - 1.0).max() < 1e-8
    np.testing.assert_allclose(W.T @ (M @ W), np.eye(6), atol=1e-8)


def test_ld8_free_and_equal_frequencies():
    m = ElasticModel(box(16, 4, 4, 4.0, 1.0, 1.0, "H8"), Elastic(1.0, 0.3, rho=1.0))
    f, d = (m.modes(12, method=k)[0] for k in ("iterative", "direct"))
    print("LD8", f[:7], f[6:] / d[6:] - 1.0)
    assert np.abs(f[:6]).max() < 1e-4 * f[6] and np.abs(f[6:] / d[6:] - 1.0).max() < 1e-7
    assert f[7] / f[6] - 1.0 < 1e-9                                                    # a square section bends both ways alike


def test_ld9_what_blocks_a_step(tmp_path, capsys):
    small = run_step(12, "T10", "direct", memory=0.35)
    late = run_step(12, "T10", "direct", timeout=0.5)
    print("LD9", small["status"], late["status"])
    assert small["status"] == "blocked: more than 0.35 GB of memory" and late["status"] == "no result within 0.5 s"
    assert small["unknowns"] == 90000 and "work" not in small
    code = main(["bench", "--ladder", "500", "--modes", "2", "--json", str(tmp_path / "a.json"), "--csv", str(tmp_path / "a.csv")])
    assert code == 0 and "RECORD" in capsys.readouterr().out
    r = json.loads((tmp_path / "a.json").read_text())
    rows = list(csv.reader((tmp_path / "a.csv").open()))
    assert len(r["steps"]) == 4 and rows[0] == list(COLUMNS) and len(rows) == 5
    f = [q["frequency"] for q in r["steps"]]
    assert f[0] == pytest.approx(f[1], rel=1e-8) and f[2] == pytest.approx(f[3], rel=1e-8)
    assert steps_for((1e3, 1e4, 1e5, 1e6), "H8") == [4, 12, 24, 56] and steps_for((1e3, 1e4), "T10") == [4]
    for bad in ({"k": 5}, {"k": 0}, {"k": 4, "element": "T4"}, {"k": 4, "method": "magic"}, {"k": 4, "contrast": 0.0}, {"k": 4, "tolerance": 2.0}):
        with pytest.raises(ValueError):
            run_step(**bad)
