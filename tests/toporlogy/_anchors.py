"""Anchors recorded in the reference environment: bit for bit there, numerical elsewhere.

Many tests of the form "the default path is unchanged by this change" compare with numbers or file hashes written by
the code before the change. Floating-point results are not bitwise portable between operating systems, BLAS libraries,
CPUs and NumPy / SciPy / torch versions, so such an anchor is exact only where it was recorded: the reference
environment in the ``meta`` block of ``baseline/examples.json`` (the policy of test_baseline.py). Elsewhere

* :func:`assert_anchor` compares numbers to a relative tolerance, everything else (keys, counts, texts) exactly;
* :func:`hash_not_verified` skips the comparison of a hash with the status NOT VERIFIED;
* :func:`rounding` relaxes a threshold that was preregistered within a factor of the rounding error measured in the
  reference environment (100 x); the preregistered number stays the criterion there;
* the marker ``rounding_level`` on a strict xfail (conftest.py) says that the recorded failure is a rounding-level one
  that another environment may not show, so an unexpected pass is reported and does not fail the run;
* :func:`path_dependent` holds the registered checks on the end of an optimisation that does not converge and follows
  the rounding errors: a miss is an xfail there.

Until 22 Dec 2026 these tests demanded the reference bits everywhere: 37 tests failed on Linux and 30 on Windows in CI.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pytest

BASELINE = Path(__file__).resolve().parent / "baseline" / "examples.json"
REL_TOL = 1e-9


@lru_cache(maxsize=1)
def mismatch() -> dict[str, tuple[Any, Any]]:
    """Differences between the reference environment and this one ({}: this is the reference environment)."""
    from test_baseline import environment_mismatch
    return environment_mismatch(json.loads(BASELINE.read_text(encoding="utf-8"))["meta"])


def is_reference() -> bool:
    return not mismatch()


def rounding(tol: float) -> float:
    return tol if is_reference() else 100.0 * tol


def hash_not_verified(what: str) -> None:
    """Skip (NOT VERIFIED) a comparison of bytes or hashes outside the reference environment."""
    if not is_reference():
        diff = ", ".join(f"{k} {a} vs {b}" for k, (a, b) in mismatch().items())
        pytest.skip(f"{what}: bytes recorded in the reference environment ({diff})")


def path_dependent(checks: dict[str, bool], why: str) -> None:
    """Registered checks on the last iterate of an optimisation that stops unconverged and whose path follows the
    rounding errors: all of them hold in the reference environment; elsewhere a miss is reported as an xfail."""
    missed = [name for name, ok in checks.items() if not ok]
    if missed and not is_reference():
        pytest.xfail(f"{', '.join(missed)} missed outside the reference environment: {why}")
    assert not missed, missed


def _numbers(v: Any) -> np.ndarray | None:
    """The value as a float array when it is a number or a (nested) list of numbers, else None."""
    if isinstance(v, bool | str | bytes | dict) or v is None:
        return None
    try:
        return np.asarray(v, float)
    except (TypeError, ValueError):
        return None


def assert_anchor(now: Any, ref: Any, rel: float = REL_TOL, where: str = "") -> None:
    """``now`` equals the recorded ``ref``: bit for bit in the reference environment, elsewhere every number to ``rel``
    times the largest number of its list (hexadecimal floats count as numbers)."""
    if is_reference():
        assert now == ref, where
        return
    if isinstance(ref, dict):
        assert isinstance(now, dict) and sorted(now) == sorted(ref), where
        for k in ref:
            assert_anchor(now[k], ref[k], rel, f"{where}.{k}")
        return
    a, b = _numbers(now), _numbers(ref)
    if a is None or b is None:
        if isinstance(ref, list | tuple) and isinstance(now, list | tuple):
            assert len(now) == len(ref), where
            for i, (x, y) in enumerate(zip(now, ref, strict=True)):
                assert_anchor(x, y, rel, f"{where}[{i}]")
            return
        assert now == ref, where
        return
    assert a.shape == b.shape, f"{where}: shape {a.shape} vs {b.shape}"
    if b.size:
        scale = max(float(np.abs(b).max()), 1e-300)
        worst = float(np.abs(a - b).max()) / scale
        assert worst <= rel, f"{where}: relative difference {worst:.2e} > {rel:g} (environment differs)"


def assert_study_anchor(now: tuple[str, str, str, tuple[int, ...]], ref: tuple[str, str, str, tuple[int, ...]]) -> None:
    """(repr of the objective, hash of its gradient, hash of the load, load shape): everything in the reference
    environment; elsewhere the objective to REL_TOL and the shape (the arrays are recorded as hashes only)."""
    if is_reference():
        assert now == ref
        return
    assert_anchor(float(now[0]), float(ref[0]), where="objective")
    assert now[3] == ref[3]
