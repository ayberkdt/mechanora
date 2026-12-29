"""The measurements of GP_G10d (about an hour): ``python tests/toporlogy/_rebuild_cases.py [names]`` writes
``docs/olcumler/GP_G10d_tasarimlar.json``."""
from __future__ import annotations

import ctypes
import gc
import json
import multiprocessing
import pickle
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from _designs import DUTY, NAMES, finished
from _ngsolve_judge import by_others
from toporlogy.cad.files import write_cad
from toporlogy.cad.findings import examine
from toporlogy.fem.mesh.model import Elastic
from toporlogy.workflow.rebuild import Rebuilt, rebuild
from toporlogy.workflow.reshape import Duty, corrected, mechanics_of, mechanics_of_field

STORE = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G10d_tasarimlar.json"
STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
SIZE, CELLS = 3.0, 2.5


def duty(name: str) -> Duty:
    return Duty(*DUTY[name], material=STEEL)


def second(made: Rebuilt, d: Duty, size: float = 2.5, order: int = 2) -> dict[str, Any]:
    """Netgen and NGSolve on the STEP file, in a process of their own that gives its memory back."""
    where = {k: [(made.part.faces[f].centre, made.part.faces[f].area) for f in made.regions[k].faces] for k in d.regions}
    gc.collect()
    if sys.platform == "linux":
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    with tempfile.TemporaryDirectory() as t, ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as other:
        return other.submit(by_others, write_cad(made.part, Path(t) / "part.step"), where, d.held, d.cases, STEEL.E, STEEL.nu, STEEL.rho,
                            size, order, 1).result()


def look(made: Rebuilt, d: Duty) -> dict[str, Any]:
    return {"report": {k: v for k, v in made.report.items() if k != "surface"},
            "findings": sorted({f"{f.level} {f.code}" for f in examine(made.part)}),
            "regions": {q: {"faces": len(made.regions[q].faces), "area": made.regions[q].area,
                            "off": max(made.regions[q].turn, made.regions[q].shift, made.regions[q].radius)} for q in made.regions
                        if made.regions[q].there}}


def one(name: str, tell: Any = print, later: Path | None = None) -> dict[str, Any]:
    """``later``: a folder for what the others shall calculate when this process has given its memory back."""
    r, d, t = finished(name), duty(name), time.time()
    out: dict[str, Any] = {"field": mechanics_of_field(r, d, 1.5, ()).summary()}

    def others(key: str, made: Rebuilt, size: float = 2.5, order: int = 2) -> Any:
        if later is None:
            return second(made, d, size, order)
        where = {k: [(made.part.faces[f].centre, made.part.faces[f].area) for f in made.regions[k].faces] for k in d.regions}
        ask = (str(write_cad(made.part, later / f"{key}.step")), where, d.held, d.cases, STEEL.E, STEEL.nu, STEEL.rho, size, order, 1)
        (later / f"{key}.pickle").write_bytes(pickle.dumps(ask))
        return None
    tell(name, "field", out["field"]["compliance"], out["field"]["volume"], round(time.time() - t), "s", flush=True)
    c = corrected(r, d, SIZE, CELLS, rounds=5, name=name, tell=lambda h: tell(name, h, round(time.time() - t), "s", flush=True))
    out["history"] = c.history
    for key, made, m in (("without", c.first, c.mechanics[0]), ("with", c.best, c.mechanics[1])):
        out[key] = {**look(made, d), "here": m.summary(), "others": others(key, made)}
        tell(name, key, out[key]["here"], out[key]["others"], round(time.time() - t), "s", flush=True)
    out["patches"] = {}
    for size in (4.0, 3.0, 2.0) if name in ("cantilever", "crank") else (2.0,):
        made = rebuild(r, size, volume=c.first.volume, name=name)
        m = mechanics_of(made, d, CELLS, ())
        out["patches"][str(size)] = {"size": made.size, "patches": made.report["patches"], "faces": len(made.part.faces), "rms": made.net.rms,
                                     "compliance": m.compliance, "total": m.total, "volume": m.volume}
        tell(name, size, out["patches"][str(size)], round(time.time() - t), "s", flush=True)
    if name == "crank":
        out["cubic"] = others("cubic", c.best, 3.0, 3)
    out["seconds"] = round(time.time() - t)
    return out


def alone(f: Any, *a: Any) -> Any:
    """In a process of its own."""
    with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as p:
        return p.submit(f, *a).result()


def both(name: str) -> dict[str, Any]:
    """:func:`one`, and then the others, each with the whole memory of the machine."""
    with tempfile.TemporaryDirectory() as t:
        out: dict[str, Any] = alone(one, name, print, Path(t))
        for q in sorted(Path(t).glob("*.pickle")):
            got = alone(by_others, *pickle.loads(q.read_bytes()))
            print(name, q.stem, "others", got, flush=True)
            if q.stem == "cubic":
                out["cubic"] = got
            else:
                out[q.stem]["others"] = got
    return out


if __name__ == "__main__":
    for n in sys.argv[1:] or NAMES:
        found = both(n)
        got = json.loads(STORE.read_text()) if STORE.is_file() else {}
        STORE.write_text(json.dumps({**got, n: found}, indent=1, sort_keys=True) + "\n")
