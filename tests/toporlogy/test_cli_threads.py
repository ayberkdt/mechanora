"""torch threads set once by the CLI (docs/olcumler/hizlandirma_onkayit.md, TT1-TT2, pre-registered before the code;
TT2 measured inside the run, see the record), and kept by the parallel loops of the signed distance
(docs/foundations/prereg/SE12_thread_count.md, TC1-TC2)."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest
import torch
import yaml

from toporlogy.execution.cli import main
from toporlogy.optimization.study import Study

CFG = {"domain": {"type": "box", "shape": [12, 6], "h": 1.0},
       "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
       "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]},
                                  "force": [0, -1]}]}],
       "chain": [{"type": "density_filter", "rmin": 1.5}],
       "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 3}}


@pytest.mark.parametrize(("env", "want"), [(None, 1), ("3", 3)])
def test_tt2_threads_inside_the_run_and_restored(env: str | None, want: int, tmp_path: Path,
                                                 monkeypatch: pytest.MonkeyPatch) -> None:
    if env is None:
        monkeypatch.delenv("TOPORLOGY_TORCH_THREADS", raising=False)
    else:
        monkeypatch.setenv("TOPORLOGY_TORCH_THREADS", env)
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump(CFG), encoding="utf-8")
    seen = []
    real = Study.evaluate

    def spy(self, x, gradients=True):
        seen.append(torch.get_num_threads())
        return real(self, x, gradients)
    monkeypatch.setattr(Study, "evaluate", spy)
    before = torch.get_num_threads()
    main(["run", str(p), "--out", str(tmp_path / "r"), "-q"])
    assert seen and set(seen) == {want}
    assert torch.get_num_threads() == before


SURFACE = """
import sys, toporlogy, torch, numpy as np
from toporlogy.post import sdf
torch.set_num_threads(1)
assert torch.get_num_threads() == 1         # torch applies its number once more when it is asked for the first time
x = np.stack(np.meshgrid(*3 * [np.arange(12.0)], indexing="ij"))
f = np.sqrt(((x - 5.5) ** 2).sum(axis=0)) - 3.3
if sys.argv[1] == "guarded":
    d = sdf.redistance(f, 1.0)
    assert abs(d[5, 5, 5] - f[5, 5, 5]) < 0.5
else:
    sdf._disk_radii(np.zeros((*f.shape, 3)), f < 0, 0.75, 0.65)
print("threads", torch.get_num_threads())
"""


def _threads_after(what: str) -> int:
    """Number of torch threads of a new process that had one and then computed ``what``."""
    env = dict(os.environ, OMP_NUM_THREADS="1",
               PYTHONPATH=os.pathsep.join([str(Path(__file__).resolve().parents[2] / "src"),
                                           os.environ.get("PYTHONPATH", "")]))
    r = subprocess.run([sys.executable, "-c", SURFACE, what], env=env, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr
    return int(r.stdout.split("threads")[-1])


def test_tc1_a_surface_step_keeps_the_number_of_threads() -> None:
    assert _threads_after("guarded") == 1


def test_tc2_control_the_loop_alone_does_not() -> None:
    n = _threads_after("loop alone")
    if n == 1:
        pytest.skip("numba and torch do not share an OpenMP here, or there is one core")
    assert n > 1
