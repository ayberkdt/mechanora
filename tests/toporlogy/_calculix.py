"""Runs CalculiX CrunchiX (``ccx``, another team's finite element code, GPL) on a mesh of this library and reads its
printed tables. Used by tests that are skipped without the program (Debian / Ubuntu: ``apt-get install calculix-ccx``)."""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

from toporlogy.fem.mesh.files import write_mesh

CCX = shutil.which("ccx")


def deck(folder: Path, mesh, step: str, model: str = "", etype: str | None = None, name: str = "job") -> Path:
    """``mesh`` as an .inp file followed by the lines of ``model`` and ``step``; ``etype`` replaces the element type."""
    p = write_mesh(folder / f"{name}.inp", mesh)
    text = p.read_text()
    if etype:
        text = re.sub(r"TYPE=C[A-Z0-9]+", f"TYPE={etype}", text)
    every = f"*ELSET, ELSET=EVERY, GENERATE\n1, {mesh.n_cells}\n*NSET, NSET=NALL, GENERATE\n1, {mesh.n_nodes}\n"
    p.write_text(text + every + model.strip() + "\n" + step.strip() + "\n")
    return p


def run(p: Path, threads: int = 1) -> dict[str, np.ndarray]:
    """Tables of the .dat file: title → (rows, columns), last one of each title."""
    r = subprocess.run([CCX, "-i", p.stem], cwd=p.parent, capture_output=True, text=True, timeout=600,
                       env={"OMP_NUM_THREADS": str(threads), "PATH": "/usr/bin:/bin"})
    dat = p.with_suffix(".dat")
    if r.returncode or not dat.exists() or "*ERROR" in r.stdout:
        raise RuntimeError(r.stdout[-3000:] + r.stderr[-1000:])
    return tables(dat.read_text())


def tables(text: str) -> dict[str, np.ndarray]:
    out: dict[str, list[list[float]]] = {}
    title = ""
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        v = s.split()
        try:
            row = [float(x) for x in v]
        except ValueError:
            title = re.sub(r"\s+and time\s+\S+$", "", re.sub(r"\s+", " ", s))
            out[title] = []
            continue
        out.setdefault(title, []).append(row)
    return {k: np.array(v) for k, v in out.items() if v}
