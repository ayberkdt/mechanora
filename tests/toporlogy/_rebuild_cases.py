"""The measurements of GP_G10d (about an hour): ``python tests/toporlogy/_rebuild_cases.py [names]`` writes
``docs/olcumler/GP_G10d_tasarimlar.json``; with the name "bracket in its bosses" (half an hour) the numbers of MJ7; with
``--times`` how long the way from a density to a solid takes (``docs/geometry_program/times_rebuilding.json``); with
``--triangles`` the field of two designs with cells of several sizes (``docs/olcumler/GP_G10d_ucgenler.json``, 15 minutes)."""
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

import numpy as np
from _designs import BOSSES, DUTY, NAMES, finished
from _ngsolve_judge import by_others

from toporlogy.cad.files import read_cad, write_cad
from toporlogy.cad.findings import examine
from toporlogy.fem.mesh.model import Elastic
from toporlogy.workflow.rebuild import Rebuilt, rebuild
from toporlogy.workflow.reshape import ALL, Duty, _calculated, _meshed, corrected, mechanics_of, mechanics_of_field

STORE = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G10d_tasarimlar.json"
STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
AGAIN = STORE.with_name("GP_G10d_braket_mesnedi.json")
TIMES = STORE.parents[1] / "geometry_program" / "times_rebuilding.json"
TRIANGLES = STORE.with_name("GP_G10d_ucgenler.json")
WORK = STORE.parents[2] / "runs" / "rebuild"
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


def shapes(name: str, folder: Path) -> dict[str, Any]:
    """The design rebuilt without and with the correction, and with other patches; the solids as files in ``folder``."""
    r, d, t = finished(name), duty(name), time.time()
    out: dict[str, Any] = {"field": mechanics_of_field(r, d, 1.5, ()).summary()}

    def tell(*a: Any) -> None:
        print(name, *a, round(time.time() - t), "s", flush=True)

    def kept(key: str, made: Rebuilt) -> None:
        write_cad(made.part, folder / f"{key}.brep")
        write_cad(made.part, folder / f"{key}.step")
        faces = {k: list(made.regions[k].faces) for k in d.regions}
        where = {k: [(made.part.faces[f].centre, made.part.faces[f].area) for f in v] for k, v in faces.items()}
        (folder / f"{key}.pickle").write_bytes(pickle.dumps((faces, where, list(made.free_faces), len(made.part.faces))))
    tell("field", out["field"]["compliance"], out["field"]["volume"])
    c = corrected(r, d, SIZE, CELLS, rounds=5, name=name, ask=(), tell=tell)
    out["history"] = c.history
    for key, made in (("without", c.first), ("with", c.best)):
        out[key] = look(made, d)
        kept(key, made)
    out["patches"] = {}
    for size in (4.0, 3.0, 2.0) if name in ("cantilever", "crank") else (2.0,):
        made = rebuild(r, size, volume=c.first.volume, name=name)
        m = mechanics_of(made, d, CELLS, ())
        out["patches"][str(size)] = {"size": made.size, "patches": made.report["patches"], "faces": len(made.part.faces), "rms": made.net.rms,
                                     "compliance": m.compliance, "total": m.total, "volume": m.volume}
        tell(size, out["patches"][str(size)])
    out["seconds"] = round(time.time() - t)
    return out


def ours(name: str, key: str, folder: Path) -> dict[str, float]:
    """Compliance, stress, frequency and buckling of a solid in ``folder``."""
    d = duty(name)
    faces, where, free, n = pickle.loads((folder / f"{key}.pickle").read_bytes())
    part = read_cad(folder / f"{key}.brep").one()
    assert len(part.faces) == n and all(abs(part.faces[f].area - a) < 1e-9 * a for k in faces for f, (_, a) in zip(faces[k], where[k], strict=True))
    mesh = _meshed(part, CELLS, 30.0)
    on = {k: np.concatenate([mesh.facet_sets[f"face {f}"] for f in v]) for k, v in faces.items()}
    return _calculated(mesh, on, np.concatenate([mesh.facet_sets[f"face {f}"] for f in free]), d, ALL).summary()


def others(name: str, key: str, folder: Path, size: float = 2.5, order: int = 2) -> dict[str, Any]:
    d = duty(name)
    where = pickle.loads((folder / f"{key}.pickle").read_bytes())[1]
    return by_others(folder / f"{key}.step", where, d.held, d.cases, STEEL.E, STEEL.nu, STEEL.rho, size, order, 1)


def alone(f: Any, *a: Any) -> Any:
    """In a process of its own."""
    with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as p:
        return p.submit(f, *a).result()


def both(name: str) -> dict[str, Any]:
    """Shapes, then our own calculation and that of the others, each with the whole memory of the machine. What a stage
    has found stands in ``runs/rebuild``; a run that was stopped goes on from there."""
    folder = WORK / name
    folder.mkdir(parents=True, exist_ok=True)
    at = folder / "stages.json"
    done: dict[str, Any] = json.loads(at.read_text()) if at.is_file() else {}

    def stage(key: str, f: Any, *a: Any) -> Any:
        if key not in done:
            done[key] = alone(f, *a)
            at.write_text(json.dumps(done))
            print(name, "stage", key, "is done", flush=True)
        return done[key]
    out: dict[str, Any] = dict(stage("shapes", shapes, name, folder))
    for key in ("without", "with"):
        out[key] = {**out[key], "here": stage(f"{key} here", ours, name, key, folder), "others": stage(f"{key} others", others, name, key, folder)}
        print(name, key, out[key]["here"], out[key]["others"], flush=True)
    if name == "crank":
        out["cubic"] = stage("cubic", others, name, "with", folder, 3.0, 3)
    return out


def least_possible(volume: float, reach: float, far: float, loads: list[tuple[float, float, float]]) -> float:
    """No steel body of this volume that is held at x <= reach only has a lower compliance under the loads, spread evenly
    around x = far: with the motion (b, a, c) (x - reach) beyond the support, (F . u)^2 <= C . integral(e : D : e)."""
    G = STEEL.E / (2 * (1 + STEEL.nu))
    M = STEEL.E * (1 - STEEL.nu) / ((1 + STEEL.nu) * (1 - 2 * STEEL.nu))
    return sum((far - reach) ** 2 / volume * (f[0] ** 2 / M + (f[1] ** 2 + f[2] ** 2) / G) for f in loads)


def bracket_again() -> dict[str, Any]:
    """MJ7: the bracket with the supports that it was made for."""
    r, d = finished(BOSSES), duty(BOSSES)
    f = mechanics_of_field(r, d, 1.5, ())
    print("field", f.total, f.volume, flush=True)
    c = corrected(r, d, SIZE, CELLS, rounds=5, name="bracket", ask=(), tell=lambda *a: print(*a, flush=True))
    out: dict[str, Any] = {"field": f.summary(), "history": c.history}
    del f
    fine = rebuild(r, 2.0, volume=c.first.volume, name="bracket")
    p = mechanics_of(fine, d, CELLS, ())
    out["patches"] = {"2.0": {"size": fine.size, "patches": fine.report["patches"], "total": p.total, "volume": p.volume}}
    del p, fine
    for key, made, m in (("without", c.first, c.mechanics[0]), ("with", c.best, c.mechanics[1])):
        out[key] = {**look(made, d), "here": {"compliance": m.compliance, "total": m.total, "volume": m.volume}}
    out["least"] = least_possible(c.first.volume, 6.0, 48.0, [v for q in d.cases.values() for _, v in q])
    first, best = c.first, c.best
    del c, m, made
    for key, made in (("without", first), ("with", best)):
        out[key]["others"] = second(made, d)
        print(key, out[key]["here"], out[key]["others"], flush=True)
    return out


def timed(name: str) -> dict[str, Any]:
    """Seconds and memory from a finished density to one valid solid, in a process of its own."""
    import resource

    from toporlogy.execution.record import environment
    t = [time.time()]
    r = finished(name)
    t.append(time.time())
    made = rebuild(r, SIZE)
    t.append(time.time())
    return {"faces": len(made.part.faces), "patches": made.report["patches"], "voxels": int(np.prod(r.grid.shape)),
            "seconds": {"finished density": t[1] - t[0], "solid": t[2] - t[1]}, "memory": 1024 * resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "machine": environment()}


def triangles() -> dict[str, dict[str, dict[str, float]]]:
    """Compliance (sum of the cases), volume and unknowns of the finished field itself by the size of the cells."""
    out: dict[str, dict[str, dict[str, float]]] = {}
    for name, sizes in (("cantilever", (2.0, 1.5, 1.0)), ("stool", (2.0, 1.5, 1.25))):
        r, d = finished(name), duty(name)
        for h in sizes:
            q = mechanics_of_field(r, d, h, ()).summary()
            out.setdefault(name, {})[str(h)] = {k: q[k] for k in ("total", "volume", "unknowns")}
            print(name, h, out[name][str(h)], flush=True)
    return out


if __name__ == "__main__":
    if "--triangles" in sys.argv[1:]:
        TRIANGLES.write_text(json.dumps(triangles(), indent=1, sort_keys=True) + "\n")
        raise SystemExit
    if sys.argv[1:] == ["--times"]:
        rows = {}
        for n in NAMES:
            with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as alone:
                rows[n] = alone.submit(timed, n).result()
            print(n, rows[n], flush=True)
        TIMES.write_text(json.dumps(rows, indent=1) + "\n")
        sys.exit()
    if sys.argv[1:] == [BOSSES]:
        AGAIN.write_text(json.dumps(bracket_again(), indent=1, sort_keys=True) + "\n")
        sys.exit()
    for n in sys.argv[1:] or NAMES:
        found = both(n)
        got = json.loads(STORE.read_text()) if STORE.is_file() else {}
        STORE.write_text(json.dumps({**got, n: found}, indent=1, sort_keys=True) + "\n")
