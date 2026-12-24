"""Performance record (docs/foundations/prereg/SE4_bench.md, BN1-BN9). Times are printed, not judged, except for one
ratio with a wide margin (BN3); the acceptance table is a recorded run, not a test."""
from __future__ import annotations

import copy
import json
import math

import numpy as np
import pytest

from toporlogy.execution import bench
from toporlogy.execution.cli import main
from toporlogy.execution.record import environment, peak_memory

TABLE = ("assembly_s", "factor_s", "material_s", "iterations", "total_s", "peak_mb", "residual", "virtual_work",
         "energy_mismatch")                                  # with the two differences of BN5: the ten of the request


def test_bn1_environment_and_peak_memory() -> None:
    e = environment()
    for key in ("python", "numpy", "scipy", "torch", "platform", "processor", "cores", "blas", "threads", "git"):
        assert key in e, key
    assert json.loads(json.dumps(e)) == e
    before = peak_memory()
    if before is None:
        pytest.skip("peak memory cannot be read on this platform")
    size = max(200_000_000, before)                          # above every earlier peak of this process
    a = np.ones(size // 8)
    after = peak_memory()
    print(f"BN1 {e['processor']}, {e['blas']}; peak {before / 2**20:.0f} -> {(after or 0) / 2**20:.0f} MB")
    assert a[-1] == 1.0 and after is not None and after >= before + 0.5 * (size - before)


def test_bn2_ten_parts() -> None:
    parts = bench.run_parts(quick=True)
    assert [p.name for p in parts] == ["assembly", "factorization", "iteration", "material", "tangent", "history",
                                       "gradient", "refinement", "cell problem", "output"]
    for p in parts:
        print(f"BN2 {p.name}: {p.value:.3g} against {p.reference:.3g} {p.unit}, ratio {p.ratio:.3g}")
        assert p.value > 0.0 and p.reference > 0.0 and math.isfinite(p.value) and p.better in ("higher", "lower")
    with pytest.raises(ValueError, match="unknown part"):
        bench.run_parts(["speed"])


def test_bn3_element_products() -> None:
    assert bench.run_parts(["tangent"], quick=True)[0].ratio >= 5.0


@pytest.mark.xfail(strict=True, reason="pre-registered BN4 failed on the first run (24 Dec 2026): the small size of the "
                   "part was a bar with 2 cells across (243 unknowns), where the old and the new start need the same nine "
                   "factorisations; the difference begins at 3 cells (9 against 11) and is 11 against 48 at 6")
def test_bn4_iterations_are_counted_not_timed() -> None:
    a, b = (bench._iterations(2) for _ in range(2))
    assert (a.value, a.reference, a.extra) == (b.value, b.reference, b.extra) and a.value < a.reference


def test_bn4b_post_hoc_iterations_at_three_cells() -> None:
    a, b = (bench.run_parts(["iteration"], quick=True)[0] for _ in range(2))
    assert (a.value, a.reference, a.extra) == (b.value, b.reference, b.extra) and a.value < a.reference


@pytest.mark.parametrize("law, element", [("j2", "H8"), ("finite-j2", "H8"), ("drucker-prager", "H8"), ("j2", "T10")])
def test_bn5_whole_problem_and_the_old_way(law: str, element: str) -> None:
    new, old = bench.bars_against_old(1 if element == "T10" else 2, law, element)
    assert "failed" not in new and "failed" not in old, (new.get("failed"), old.get("failed"))
    for b in (new, old):
        assert all(k in b for k in TABLE)
        assert b["residual"] <= 1e-10 and b["virtual_work"] <= 1e-9 and b["peak_mb"] > 50.0
    assert new["iterations"] == old["iterations"] and new["factorizations"] == old["factorizations"]
    assert new["displacement_difference"] <= 1e-9 and new["reaction_difference"] <= 1e-9
    parts = new["assembly_s"] + new["factor_s"] + new["analysis_s"] + new["solve_s"] + new["material_s"]
    assert 0.0 < parts <= new["total_s"] * (1 + 1e-9)
    print(f"BN5 {law} {element}: du {new['displacement_difference']:.1e}, dR {new['reaction_difference']:.1e}, energy "
          f"{new['energy_mismatch']:.1e}")


def test_bn6_energy_balance_known_to_the_law() -> None:
    b = bench.run_bar(2, "j2")
    assert 0.0 < b["energy_mismatch"] < 0.05                 # first order in the step (HN13); 4 steps: 1.1e-2


def test_bn7_comparison_finds_what_got_worse() -> None:
    parts = bench.run_parts(["tangent", "material", "iteration"], quick=True)
    bar = {"n": 2, "law": "j2", "element": "H8", "method": "new", "factorizations": 10, "speedup": 20.0}
    old = json.loads(json.dumps(bench.record(parts, [bar])))
    assert bench.compare_records(old, old) == []
    new = copy.deepcopy(old)
    new["parts"][0]["ratio"] /= 3.0                          # tangent: higher is better
    new["parts"][1]["ratio"] *= 3.0                          # material: lower is better
    new["bars"][0] |= {"factorizations": 30, "speedup": 5.0}
    found = bench.compare_records(new, old)
    assert len(found) == 4 and found[0].startswith("tangent") and found[1].startswith("material")
    new["bars"][0]["failed"] = "MemoryError"
    assert any("MemoryError" in f for f in bench.compare_records(new, old))
    new["parts"][0]["ratio"] = 100.0 * old["parts"][0]["ratio"]          # better is not worse
    assert not any(f.startswith("tangent") for f in bench.compare_records(new, old))
    with pytest.raises(ValueError, match="schema"):
        bench.compare_records(new, {"schema": 0})
    with pytest.raises(ValueError, match="worse"):
        bench.compare_records(new, old, worse=1.0)


def test_bn8_a_run_that_fails_says_so() -> None:
    b = bench.run_bar(3, timeout=0.05)
    assert "no result after" in b["failed"]
    head, rows = bench.bar_table([b])
    assert len(rows[0]) == len(head) and "no result" in rows[0][-1]
    with pytest.raises(ValueError, match="law"):
        bench.run_bar(2, law="steel")


def test_bn9_command(tmp_path, capsys) -> None:
    f = tmp_path / "a.json"
    assert main(["bench", "--quick", "--part", "tangent", "--part", "history", "--json", str(f)]) == 0
    text = capsys.readouterr().out
    assert "tangent" in text and "ratio" in text and "history" in text
    d = json.loads(f.read_text(encoding="utf-8"))
    assert [p["name"] for p in d["parts"]] == ["tangent", "history"] and d["environment"]["numpy"] == np.__version__
    assert main(["bench", "--quick", "--part", "history", "--compare", str(f)]) == 0
    d["parts"][1]["ratio"] /= 10.0                           # a record that was ten times better
    f.write_text(json.dumps(d), encoding="utf-8")
    assert main(["bench", "--quick", "--part", "history", "--compare", str(f)]) == 1
    assert "WORSE" in capsys.readouterr().out
    assert main(["bench", "--bar", "1", "--law", "j2", "--no-parts"]) == 0
    assert "n=1" in capsys.readouterr().out
    assert main(["bench", "--part", "speed"]) == 2
