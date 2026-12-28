"""Run folder: settings, git revision, environment, per-iteration history, final design (docs/mimari_plan.md §2)."""
from __future__ import annotations

import json
import platform
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

__all__ = ["Recorder", "environment", "git_revision", "peak_memory"]


def git_revision(path: str | Path = ".") -> str | None:
    """``git rev-parse HEAD`` (+ "-dirty" with uncommitted changes) or None outside a repository."""
    try:
        rev = subprocess.run(["git", "rev-parse", "HEAD"], cwd=path,  # noqa: S607
                             capture_output=True, text=True, timeout=10, check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=path,  # noqa: S607
                               capture_output=True, text=True, timeout=10, check=True).stdout.strip()
        return rev + ("-dirty" if dirty else "")
    except Exception:  # noqa: BLE001 - not a repo, git missing, no commit yet
        return None


def environment() -> dict[str, Any]:
    """What a measured time depends on besides the code: versions, processor, cores, BLAS and thread settings; and the
    git revision."""
    import os

    import scipy
    import torch

    from toporlogy.solvers import pardiso
    try:
        config: Any = np.show_config(mode="dicts")
        blas = config["Build Dependencies"]["blas"]
        blas_name = f"{blas.get('name', '?')} {blas.get('version', '')}".strip()
    except (KeyError, TypeError):
        blas_name = "unknown"
    return {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
            "torch": torch.__version__, "platform": platform.platform(), "processor": _processor(),
            "cores": os.cpu_count(), "blas": blas_name,
            "threads": {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
            "torch_threads": torch.get_num_threads(), "pardiso": pardiso.state(),
            "git": git_revision(Path(__file__).parent)}


def _processor() -> str:
    info = Path("/proc/cpuinfo")
    if info.is_file():
        for line in info.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.lower().startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def peak_memory() -> int | None:
    """Largest resident memory of this process so far in bytes (Windows: peak working set), None when it cannot be
    read. On Linux from ``VmHWM``: the ``ru_maxrss`` of a child process can still hold the size of its parent."""
    status = Path("/proc/self/status")
    if status.is_file():
        for line in status.read_text(encoding="utf-8").splitlines():
            if line.startswith("VmHWM:"):
                return 1024 * int(line.split()[1])
    if sys.platform != "win32":
        import resource
        most = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return int(most) if sys.platform == "darwin" else 1024 * int(most)
    return _windows_peak()


def _windows_peak() -> int | None:
    import ctypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong),  # noqa: RUF012
                    *((n, ctypes.c_size_t) for n in ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                                                     "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage",
                                                     "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage"))]
    try:
        kernel = getattr(ctypes, "WinDLL")("kernel32")  # noqa: B009 - not defined for the type checker elsewhere
        kernel.GetCurrentProcess.restype = ctypes.c_void_p
        kernel.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong]
        c = Counters()
        c.cb = ctypes.sizeof(Counters)
        ok = kernel.K32GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(c), c.cb)
        return int(c.PeakWorkingSetSize) if ok else None
    except (AttributeError, OSError):
        return None


class Recorder:
    """Writes ``setup.json``, ``history.jsonl`` and ``result.npz`` + ``result.json`` into ``folder``.

    ``snapshot_every`` > 0 also stores x̄ every k iterations (float16) in ``snapshots.npz``.
    """

    def __init__(self, folder: str | Path, snapshot_every: int = 0, meta: dict[str, Any] | None = None) -> None:
        self.folder = Path(folder)
        self.snapshot_every = int(snapshot_every)
        self.meta = dict(meta or {})
        self._snaps: dict[str, np.ndarray] = {}
        self._t0 = 0.0
        self.go_on = False                              # the next run of the study is a further round: append to it
        self._last = self._before = 0

    def start(self, study: Any) -> None:
        if self.go_on:
            self._before = self._last
            return
        self.folder.mkdir(parents=True, exist_ok=True)
        import torch
        setup = {"created": time.strftime("%Y-%m-%dT%H:%M:%S"), "git": git_revision(Path(__file__).parent),
                 "python": platform.python_version(), "numpy": np.__version__, "torch": torch.__version__,
                 "machine": platform.platform(), "settings": study.settings(), "meta": self.meta}
        (self.folder / "setup.json").write_text(json.dumps(setup, indent=1, default=str), encoding="utf-8")
        (self.folder / "history.jsonl").write_text("", encoding="utf-8")
        self._study = study
        self._t0 = time.perf_counter()

    def log(self, it: int, ev: Any, change: float, state: dict[str, float]) -> None:
        it = self._last = self._before + it
        row = {"it": it, "t": round(time.perf_counter() - self._t0, 4), "f0": ev.f0, "change": change,
               **ev.values, **state}
        with open(self.folder / "history.jsonl", "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row) + "\n")
        if self.snapshot_every and it % self.snapshot_every == 0:
            self._snaps[f"it{it:05d}"] = ev.xphys.astype(np.float16)

    def finish(self, res: Any) -> None:
        np.savez_compressed(self.folder / "result.npz", x=res.x, xphys=res.xphys)
        if self._snaps:
            # numpy stub: **kwds could also bind the keyword-only allow_pickle: bool
            np.savez_compressed(self.folder / "snapshots.npz", **self._snaps)  # type: ignore[arg-type]
        out = {"iterations": res.iterations, "converged": res.converged, "seconds": res.seconds,
               "objective": res.objective if (res.final is not None or res.history["f0"]) else None,
               "constraints": res.constraint_values, "termination": getattr(res, "termination", ""),
               "feasible": getattr(res, "feasible", None), "max_violation": getattr(res, "max_violation", None),
               "feasibility_tol": getattr(res, "feasibility_tol", None),
               "kkt_residual": getattr(res, "kkt_residual", None),
               "stationarity": getattr(res, "stationarity", None),
               "remaining_violation": getattr(res, "remaining_violation", None), "settings": res.settings}
        (self.folder / "result.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
