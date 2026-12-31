"""CalculiX on a whole input file, with a table of all displacements added (GP_G9b)."""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pytest

CCX = shutil.which(os.environ.get("CCX", "ccx"))
_PRINT = ("*NODEPRINT", "*ELPRINT", "*SECTIONPRINT", "*FACEPRINT", "*CONTACTPRINT")


@dataclass
class Printed:
    """``U`` [(n, 4) node and displacement], ``frequencies``, ``factors``, one for each step that has them."""

    U: list[np.ndarray] = field(default_factory=list)
    frequencies: list[np.ndarray] = field(default_factory=list)
    factors: list[np.ndarray] = field(default_factory=list)
    said: str = ""


def solved_by_calculix(path: Path | str, seconds: float = 300.0) -> Printed:
    if CCX is None:
        pytest.skip("CalculiX (ccx) not installed")
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    ids, on = [], False
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("**") or not s:
            continue
        if s.startswith("*"):
            on = s.split(",")[0].upper().replace(" ", "") == "*NODE"
        elif on:
            ids.append(int(float(s.split(",")[0])))
    rows = [", ".join(map(str, ids[i:i + 12])) for i in range(0, len(ids), 12)]
    out: list[str] = []
    named = skip = False
    for line in text.splitlines():
        s = line.strip()
        word = s.split(",")[0].upper().replace(" ", "")
        if s.startswith("*") and not s.startswith("**"):
            skip = word in _PRINT
        if skip:
            continue
        if word == "*STEP" and not named:
            out += ["*NSET, NSET=ALLOFTHEM", *rows]
            named = True
        if word == "*ENDSTEP":
            out += ["*NODE PRINT, NSET=ALLOFTHEM", "U"]
        out.append(line)
    with tempfile.TemporaryDirectory() as where:
        d = Path(where)
        (d / "job.inp").write_text("\n".join(out) + "\n", encoding="utf-8")
        r = subprocess.run([CCX, "-i", "job"], cwd=d, capture_output=True, text=True, timeout=seconds, check=False,
                           env={"OMP_NUM_THREADS": "1", "PATH": os.environ.get("PATH", "/usr/bin:/bin")})
        dat = (d / "job.dat").read_text(encoding="utf-8") if (d / "job.dat").exists() else ""
    p = Printed(said=" ".join(re.findall(r"\*ERROR.*(?:\n.*){0,3}", r.stdout)[:1]))
    title, table = "", []

    def close() -> None:
        if not table:
            return
        a = np.array([v for v in table if len(v) == len(table[0])])
        if title == "U":
            p.U.append(a)
        elif title == "modes":
            p.frequencies.append(a[:, 3])
        elif title == "factors":
            p.factors.append(a[:, 1])
    for line in dat.splitlines():
        s = line.strip()
        if not s:
            continue
        try:
            table.append([float(x) for x in s.split()])
        except ValueError:
            close()
            table = []
            title = "U" if s.startswith("displacements") else "modes" if s.startswith("E I G E N V A L U E   O") else \
                "factors" if s.startswith("B U C K L I N G") else title if s.split()[0] in (
                    "MODE", "REAL", "(RAD/TIME)", "FACTOR") else ""
    close()
    return p


def against(shape: object, printed: np.ndarray) -> float:
    """Largest difference of the displacements over the largest one."""
    u = shape.at(printed[:, 0].astype(int))[:, :3]                                            # type: ignore[attr-defined]
    return float(np.abs(u - printed[:, 1:4]).max() / np.abs(printed[:, 1:4]).max())
