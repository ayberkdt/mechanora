"""What the eight demonstrators of the geometry programme (GP_G17) share, on top of ``examples/demonstrators/common.py``:
frozen numbers and targets in a YAML file of the same name, written before the first run, stages, a report that does not
flatter. New here: the CAD files that come out are kept beside the report with their digests, a chain of steps
(:class:`~toporlogy.workflow.thread.DigitalThread`) can be kept, and the machine is named.

    python examples/geometry_program/demos/d6_shaft.py              # full size, into runs/d6_shaft
    python examples/geometry_program/demos/d6_shaft.py --reduced
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import warnings
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "demonstrators"))
from common import CLOSED, OTHER, OURS, Demonstrator, NotInstalled  # noqa: E402

__all__ = ["CLOSED", "OTHER", "OURS", "CadDemonstrator", "NotInstalled", "by_freecad", "in_calculix", "main", "stress_at"]

HERE = Path(__file__).resolve().parent


class CadDemonstrator(Demonstrator):
    def __init__(self, name: str, reduced: bool = False, out: str | Path | None = None) -> None:
        super().__init__(name, reduced, out, HERE)
        self.files: dict[str, str] = {}
        self.kept: dict[str, Any] = {}

    def keep(self, part: Any, name: str) -> Path:
        """A CAD part or assembly as ``name``.step beside the report."""
        from toporlogy.cad.files import write_cad
        from toporlogy.core.digest import file_digest
        p = write_cad(part, self.folder / f"{name}.step")
        self.files[p.name] = file_digest(p)
        return p

    def file(self, path: Path) -> Path:
        """A file that was written into the folder of the report by others."""
        from toporlogy.core.digest import file_digest
        self.files[path.name] = file_digest(path)
        return path

    def back_to_freecad(self, part: Any, name: str, cells: Sequence[tuple[str, float, str, str]] = ()) -> dict[str, float]:
        """``name``.FCStd with the final part, and what FreeCAD itself measures on ``name``.step: volume and faces."""
        from toporlogy.cad.freecad import NoFreeCad, read_by_freecad, write_freecad
        step = self.folder / f"{name}.step"
        if not step.is_file():
            self.keep(part, name)
        try:
            p = self.folder / f"{name}.FCStd"
            p.unlink(missing_ok=True)
            self.file(write_freecad(part, p, cells=cells))
            _, told = read_by_freecad(step)
        except NoFreeCad as e:
            raise NotInstalled(str(e)) from e
        return next(iter(told.values()))

    def report(self) -> dict[str, Any]:
        r = super().report()
        r["files"], r["kept"] = self.files, self.kept
        r["machine"] = {"cores": os.cpu_count(), "threads": os.environ.get("OMP_NUM_THREADS", "not set")}
        (self.folder / "report.json").write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8")
        return r


def by_freecad(script: str, folder: Path, **said: str) -> str:
    """Run one of the scripts of this folder in FreeCAD's own Python; the text that it wrote."""
    from toporlogy.cad.freecad import NoFreeCad, find_freecad
    try:
        program = find_freecad()
    except NoFreeCad as e:
        raise NotInstalled(str(e)) from e
    env = {**os.environ, "DEMO_FOLDER": str(folder), "FREECAD_USER_HOME": str(folder), "QT_QPA_PLATFORM": "offscreen", **said}
    r = subprocess.run([program.path, str(HERE / script)], env=env, capture_output=True, text=True, timeout=600)
    if r.returncode or "Traceback" in r.stdout + r.stderr or "Exception while processing" in r.stdout + r.stderr:
        raise RuntimeError(f"FreeCAD: {(r.stdout + r.stderr)[-800:]}")
    return r.stdout


def stress_at(solution: Any, points: Any, case: str, displacement: Any = None) -> Any:
    """Von Mises stress at places in the material, from the smoothed stress of a solution. ``displacement``: of another
    program on the same mesh, instead of ours."""
    from dataclasses import replace

    import numpy as np

    from toporlogy.fem.mesh.locate import interpolate, locate
    from toporlogy.fem.mesh.recovery import recover_stress, von_mises_of
    if displacement is not None:
        U = solution.U.copy()
        U[:solution.model.n, solution.names.index(case)] = np.asarray(displacement).ravel()
        solution = replace(solution, U=U)
    mesh = solution.model.mesh
    got = von_mises_of(interpolate(mesh, recover_stress(solution, case).nodal(), locate(mesh, np.asarray(points, float))))
    if np.isnan(got).any():
        raise ValueError(f"{int(np.isnan(got).sum())} of {len(got)} places lie outside the material")
    return got


def in_calculix(model: Any, folder: Path, case: str, modes: int = 0, **more: Any) -> Any:
    """One load case, or natural frequencies, of a model in CalculiX."""
    from toporlogy.execution.calculix import run_calculix
    from toporlogy.execution.independent_codes import NotAvailable
    try:
        return run_calculix(model, folder, case, modes=modes, **more)
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e


def main(name: str, run: Callable[[CadDemonstrator], None], argv: Sequence[str] | None = None) -> dict[str, Any]:
    p = argparse.ArgumentParser(prog=name)
    p.add_argument("--reduced", action="store_true", help="coarser meshes and fewer steps")
    p.add_argument("--out", help="folder of the report (runs/<name>)")
    a = p.parse_args(argv)
    warnings.filterwarnings("ignore")
    d = CadDemonstrator(name, a.reduced, a.out)
    run(d)
    return d.report()
