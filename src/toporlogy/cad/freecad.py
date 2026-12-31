"""FreeCAD as a program that is started, asked once and gone (ADR-008).

    program = find_freecad()                              # NoFreeCad when there is none
    doc = open_freecad("bracket.FCStd")                   # objects, parameters, shapes
    doc.parameters, doc.assembly()
    design = FreeCadDesign("bracket.FCStd", {"width": ("Sizes.width", 40, 90)})
    made = design.make({"width": 72.0})                   # the document again with this width; the file stays as it is
    write_freecad(whole, "back.FCStd", cells=[...])       # parts, tree, numbers and texts for FreeCAD

**Safety.** A document is looked at as data first (:func:`toporlogy.cad.fcstd.look_into`). One that would run code or
open other files is refused with the reasons, unless ``allow_code=True``. FreeCAD works on a copy in a folder of its
own, with settings of its own, so that neither the user's macros nor his addons are loaded; ``addons=True`` lets them
in. It is ended after ``timeout`` seconds together with everything that it started.

**The original is never written.** Its digest is taken before and after; a difference is an error.

**Versions.** 1.1 and 26.x. Older ones are refused: they do not keep names of faces."""
from __future__ import annotations

import json
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad.assembly import CadAssembly, CadNode
from toporlogy.cad.freecad_studies import WORKBENCH
from toporlogy.cad.fcstd import FcDocument, look_into
from toporlogy.cad.files import CadSource, write_cad
from toporlogy.cad.kernel import brep_shape, cad_kernel
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.parameters import CadParameter, Made, complete, judged
from toporlogy.core.digest import digest, file_digest

__all__ = ["FreeCadDesign", "FreeCadDocument", "FreeCadError", "FreeCadProgram", "NoFreeCad", "find_freecad",
           "open_freecad", "read_by_freecad", "write_freecad"]

WORKER = Path(__file__).with_name("_freecad_worker.py")
NAMES = ("FreeCADCmd", "freecadcmd", "FreeCADCmd.exe", "freecadcmd-daily", "freecad.cmd")
PLACES = ("/usr/lib/freecad/bin", "/usr/local/bin", "/opt/freecad/bin",
          "/Applications/FreeCAD.app/Contents/Resources/bin", r"C:\Program Files\FreeCAD 1.1\bin",
          r"C:\Program Files\FreeCAD 26.3\bin")
OLDEST, TESTED = (1, 1), ((1, 1),)


class NoFreeCad(RuntimeError):
    """There is no FreeCAD, or it is too old."""


class FreeCadError(RuntimeError):
    """FreeCAD could not do what it was asked for. ``stage``: "refused", "start", "open", "set", "recompute", "export",
    "save", "make" or "time"; ``log``: the last lines that it wrote."""

    def __init__(self, says: str, stage: str, log: str = "", **more: Any) -> None:
        super().__init__(says)
        self.stage, self.log, self.more = stage, log, more


@dataclass(frozen=True)
class FreeCadProgram:
    """``tested``: the tests of this library ran with this version; ``can``: workbenches that it has."""

    path: str
    version: tuple[int, int, str]
    kernel: str
    can: tuple[str, ...]
    tested: bool


_FOUND: dict[tuple[str, float], FreeCadProgram] = {}


def find_freecad(path: str | Path | None = None) -> FreeCadProgram:
    """The FreeCAD that will be used: ``path``, the environment variable ``TOPORLOGY_FREECADCMD``, a ``FreeCADCmd`` in
    the search path, or one in the usual folders."""
    given = str(path) if path is not None else os.environ.get("TOPORLOGY_FREECADCMD")
    tried = [given] if given else [w for w in (shutil.which(n) for n in NAMES) if w] + \
        [str(Path(d) / n) for d in PLACES for n in NAMES[:3] if (Path(d) / n).is_file()]
    if not tried or not Path(tried[0]).is_file():
        raise NoFreeCad(f"there is no FreeCAD{f' at {given}' if given else ''}; install version 1.1 or later, or "
                        "name its FreeCADCmd in TOPORLOGY_FREECADCMD")
    exe = str(Path(tried[0]).resolve())
    key = (exe, Path(exe).stat().st_mtime)
    if key not in _FOUND:
        code = ("import FreeCAD, Part, importlib.util as u, json; print('@@' + json.dumps([FreeCAD.Version()[:3], "
                "Part.OCC_VERSION, [m for m in ('PartDesign', 'Sketcher', 'Spreadsheet', 'Import', 'Assembly', 'Fem', "
                "'Materials', 'TechDraw', 'Path') if u.find_spec(m)]]))")
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "ask.py").write_text(code, encoding="utf-8")
            out, log = _run(exe, Path(d) / "ask.py", Path(d), 60.0, False, {})
        m = re.search(r"@@(\[.*\])", out)
        if m is None:
            raise NoFreeCad(f"{exe} does not answer: {log[-400:]}")
        v, kernel, can = json.loads(m.group(1))
        version = (int(v[0]), int(v[1]), str(v[2]))
        _FOUND[key] = FreeCadProgram(exe, version, kernel, tuple(can), version[:2] in TESTED)
    program = _FOUND[key]
    if program.version[:2] < OLDEST:
        raise NoFreeCad(f"{exe} is version {program.version[0]}.{program.version[1]}; 1.1 or later is needed")
    return program


def _run(exe: str, script: Path, folder: Path, timeout: float, addons: bool, more: Mapping[str, str]
         ) -> tuple[str, str]:
    """Output and errors of FreeCAD running a script; it and its children are ended after ``timeout`` seconds."""
    home = folder / "home"
    home.mkdir(exist_ok=True)
    env = {**os.environ, "QT_QPA_PLATFORM": "offscreen", **more}
    env.pop("PYTHONPATH", None)                                            # the packages of our Python are not its own
    env.pop("PYTHONHOME", None)
    if not addons:
        env |= {"FREECAD_USER_HOME": str(home), "FREECAD_USER_DATA": str(home), "FREECAD_USER_TEMP": str(home)}
    group = {"start_new_session": True} if os.name == "posix" else {}
    with open(folder / "out.txt", "w+", encoding="utf-8", errors="replace") as fh:
        p = subprocess.Popen(  # type: ignore[call-overload]                                              # noqa: S603
            [exe, str(script)], stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=folder,
            **group)
        try:
            p.wait(timeout)
        except subprocess.TimeoutExpired:
            if os.name == "posix":
                os.killpg(p.pid, signal.SIGKILL)
            p.kill()
            p.wait()
            raise FreeCadError(f"FreeCAD did not finish within {timeout:g} s and was ended", "time") from None
        fh.seek(0)
        text = fh.read()
    return text, text


def _ask(program: FreeCadProgram, request: dict[str, Any], folder: Path, timeout: float, addons: bool = False
         ) -> dict[str, Any]:
    (folder / "request.json").write_text(json.dumps(request), encoding="utf-8")
    answer = folder / "answer.json"
    answer.unlink(missing_ok=True)
    _, log = _run(program.path, WORKER, folder, timeout, addons, {"TOPORLOGY_FREECAD": str(folder)})
    log = "\n".join(s for s in log.splitlines() if s.strip() and "%" not in s)[-3000:]
    if not answer.is_file():
        raise FreeCadError(f"FreeCAD ended without an answer: {log[-300:] or 'it wrote nothing'}", "start", log)
    got: dict[str, Any] = json.loads(answer.read_text(encoding="utf-8"))
    if not got.get("ok"):
        more = {k: v for k, v in got.items() if k in ("target", "object", "trace")}
        raise FreeCadError(str(got.get("says")), str(got.get("stage")), log, **more)
    got["log"] = log
    return got


# ------------------------------------------------------------------------------------------------ documents
@dataclass(frozen=True, eq=False)
class FreeCadDocument:
    """A document as FreeCAD sees it after a recompute. ``objects``: name, label, type, state, placement of each;
    ``parameters``: everything that can be set, and what depends on it; ``errors``: objects that could not be made."""

    path: str
    digest: str
    program: FreeCadProgram
    look: FcDocument
    objects: tuple[dict[str, Any], ...]
    parameters: tuple[CadParameter, ...]
    errors: tuple[dict[str, Any], ...]
    shape: CadAssembly | None
    faces: Mapping[str, tuple[str, ...]]
    measures: Mapping[str, dict[str, Any]]
    log: str

    def assembly(self) -> CadAssembly:
        """The visible shapes with their places; an error when the document has none."""
        if self.shape is None:
            raise FreeCadError(f"{Path(self.path).name}: no visible object has faces", "export", self.log)
        return self.shape

    def parameter(self, target: str) -> CadParameter:
        found = [p for p in self.parameters if target in (p.target, p.name)]
        if len(found) != 1:
            raise KeyError(f"{Path(self.path).name} has {len(found)} parameters called {target!r}; there are "
                           + ", ".join(p.target for p in self.parameters))
        return found[0]


def _checked(path: str | Path, allow_code: bool) -> FcDocument:
    look = look_into(path)
    # the objects of our own workbench hold numbers and links; without addons FreeCAD does not even find their class
    code = [s for s in look.runs_code if not s.endswith(f" {WORKBENCH}")]
    if (code or look.other_files) and not allow_code:
        why = [*code[:4], *(f"it opens {f}" for f in look.other_files[:4])]
        raise FreeCadError(f"{Path(path).name} was not opened: " + "; ".join(why)
                           + ". If you trust it: allow_code=True", "refused")
    return look


def _parameters(rows: Sequence[Mapping[str, Any]]) -> tuple[CadParameter, ...]:
    out = []
    for r in rows:
        if r["unit"] in ("mm", "deg", "") and np.isfinite(r["value"]):
            out.append(CadParameter(r["target"], r["value"], r["unit"], target=r["target"], driven_by=r["driven_by"],
                                    note=r["note"]))
    return tuple(out)


def _work(path: str | Path, values: Mapping[str, tuple[float, str]], program: FreeCadProgram, look: FcDocument,
          timeout: float, addons: bool, objects: Sequence[str] | None, save: str | Path | None, shapes: bool = True
          ) -> FreeCadDocument:
    before = file_digest(path)
    with tempfile.TemporaryDirectory(prefix="toporlogy-") as d:
        folder = Path(d)
        copy = folder / "document.FCStd"
        shutil.copyfile(path, copy)
        for other in look.other_files:                             # allowed by the caller: they go along as copies
            place = (folder / other).resolve()
            if not place.is_relative_to(folder.resolve()) or not (Path(path).parent / other).is_file():
                raise FreeCadError(f"{Path(path).name} links to {other}, which is not beside it", "open")
            place.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(Path(path).parent / other, place)
        steps: list[dict[str, Any]] = []
        if values:
            steps.append({"step": "set", "values": {k: list(v) for k, v in values.items()}})
        steps.append({"step": "recompute", "all": not values})
        steps.append({"step": "inspect"})
        if shapes:
            own = [o for o in look.objects if o.script == WORKBENCH]
            steps.append({"step": "export", "folder": str(folder), "objects": objects, "studies": [o.name for o in own],
                          "show": [o.properties["Part"] for o in own if o.properties.get("Part")]})
        if save is not None:
            steps.append({"step": "save", "path": str(folder / "saved.FCStd")})
        got = _ask(program, {"document": str(copy), "steps": steps}, folder, timeout, addons)
        by = {s["step"]: a for s, a in zip(steps, got["steps"], strict=True)}
        whole = _assembly(by["export"], look, program, path, by["inspect"]["materials"]) if shapes else None
        if save is not None:
            target = Path(save)
            if target.exists() and target.samefile(path):
                raise FreeCadError("a document is never written over itself; give another name", "save")
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(folder / "saved.FCStd", target)
    if file_digest(path) != before:
        raise FreeCadError(f"{path} changed while FreeCAD worked on a copy of it", "save", got["log"])
    parts = by["export"]["parts"] if shapes else {}
    names = {v["label"]: tuple(v["names"]) for v in parts.values()}
    errors = tuple(by["recompute"]["errors"]) + tuple({"object": o, "says": "the body is empty"}
                                                      for o in by["recompute"]["empty"])
    errors += tuple({"object": r["target"], "says": f"its value is {r['value']}"}
                    for r in by["inspect"]["parameters"] if not np.isfinite(r["value"]))
    return FreeCadDocument(str(path), before, program, look, tuple(by["inspect"]["objects"]),
                           _parameters(by["inspect"]["parameters"]), errors, whole, names,
                           {v["label"]: v["measures"] for v in parts.values()}, got["log"])


def open_freecad(path: str | Path, *, program: FreeCadProgram | None = None, allow_code: bool = False,
                 addons: bool = False, objects: Sequence[str] | None = None, timeout: float = 300.0,
                 save: str | Path | None = None) -> FreeCadDocument:
    """Open a copy of a document, recompute it and bring back what is in it. ``objects``: names of the ones whose shapes
    are wanted (all visible results otherwise); ``save``: a new file for the recomputed document."""
    look = _checked(path, allow_code)
    return _work(path, {}, program or find_freecad(), look, timeout, addons, objects, save)


def read_by_freecad(path: str | Path, *, program: FreeCadProgram | None = None, timeout: float = 300.0
                    ) -> tuple[CadAssembly, dict[str, dict[str, Any]]]:
    """A STEP, IGES or BREP file as FreeCAD reads it, and FreeCAD's own measures of every part: a second opinion on
    files that this library wrote. The kernel behind it is of the same family but of another version
    (``program.kernel``)."""
    program = program or find_freecad()
    with tempfile.TemporaryDirectory(prefix="toporlogy-") as d:
        folder = Path(d)
        steps = [{"step": "bring", "path": str(Path(path).resolve())},
                 {"step": "export", "folder": d, "objects": None}]
        got = _ask(program, {"document": None, "steps": steps}, folder, timeout)
        out = got["steps"][1]
        whole = _assembly(out, None, program, path, {})
    if whole is None:
        raise FreeCadError(f"FreeCAD found no shape in {Path(path).name}", "export", got["log"])
    return whole, {v["label"]: v["measures"] for v in out["parts"].values()}


def _assembly(got: Mapping[str, Any], look: FcDocument | None, program: FreeCadProgram, path: str | Path,
              materials: Mapping[str, Any]) -> CadAssembly | None:
    """The tree of the export with its BREP files."""
    if not got["tree"]:
        return None
    parts: dict[str, CadPart] = {}
    key: dict[str, str] = {}
    for k, v in got["parts"].items():
        shape = brep_shape(Path(v["file"]).read_bytes())
        if shape is None:
            raise FreeCadError(f"the shape of {v['label']} did not arrive", "export")
        name, n = v["label"], 1
        while name in parts:
            n += 1
            name = f"{v['label']}({n})"
        m = materials.get(k, {})
        parts[name] = replace(cad_part(shape, name), material=m.get("name"), density=m.get("density"))
        key[k] = name

    def node(n: Mapping[str, Any]) -> CadNode:
        T = np.array(n["place"], float).reshape(4, 4)
        U, _, V = np.linalg.svd(T[:3, :3])
        T[:3, :3] = U @ V
        if n.get("part") is not None:
            return CadNode(n["name"], T, key[n["part"]])
        return CadNode(n["name"], T, children=tuple(node(c) for c in n["children"]))
    top = tuple(node(n) for n in got["tree"])
    root = top[0] if len(top) == 1 else CadNode(Path(path).stem, children=top)
    source = CadSource(str(path), look.digest if look is not None else file_digest(path), "FCStd" if look is not None
                       else Path(path).suffix[1:].upper(), f"FreeCAD {look.program}" if look is not None else "",
                       "FreeCAD " + ".".join(str(v) for v in program.version), "millimetre", 1.0,
                       f"{cad_kernel().version} from {program.kernel}")
    return CadAssembly(parts, root, source)


# ------------------------------------------------------------------------------------------------ a design
class FreeCadDesign:
    """The parameters of a document as design variables. ``bind``: {name: target}, or {name: (target, lower, upper)} in
    the parameter's own unit; ``None`` binds every cell, variable and named dimension that depends on nothing, without
    bounds. ``limits``: conditions on the values, {text: function of the values that is true when they are allowed}.

    :meth:`make` starts FreeCAD once for every question. Failed recomputes, bodies without a volume, parts that fall to
    pieces and errors that are found on a shape are answers with their reasons."""

    def __init__(self, path: str | Path, bind: Mapping[str, Any] | None = None, *, objects: Sequence[str] | None = None,
                 limits: Mapping[str, Any] | None = None, allow_code: bool = False, addons: bool = False,
                 pieces: int | None = 1, timeout: float = 300.0, program: FreeCadProgram | None = None) -> None:
        self.path, self.objects, self.pieces, self.timeout, self.addons = Path(path), objects, pieces, timeout, addons
        self.limits = dict(limits or {})
        self.program = program or find_freecad()
        self.look = _checked(path, allow_code)
        self.start = _work(path, {}, self.program, self.look, timeout, addons, objects, None)
        there = {p.target: p for p in self.start.parameters}
        if bind is None:
            free = [p for p in there.values() if p.driven_by is None and "." in p.target and self._named(p.target)]
            bind = {p.target.rpartition(".")[2]: p.target for p in free}
            if len(bind) != len(free):
                bind = {p.target: p.target for p in free}
        own = []
        for name, what in bind.items():
            target, lower, upper = (what, -np.inf, np.inf) if isinstance(what, str) else what
            if target not in there:
                raise KeyError(f"{self.path.name} has no parameter {target!r}; there are {', '.join(there)}")
            if there[target].driven_by is not None:
                raise ValueError(f"{target} follows {there[target].driven_by!r}; bind what it depends on")
            own.append(replace(there[target], name=name, lower=float(lower), upper=float(upper)))
        self._own = tuple(own)
        self.history: list[Made] = []

    def _named(self, target: str) -> bool:
        kind = next((o["type"] for o in self.start.objects if o["name"] == target.partition(".")[0]), "")
        return kind in ("Spreadsheet::Sheet", "App::VarSet") or ".Constraints." in target

    @property
    def parameters(self) -> tuple[CadParameter, ...]:
        return self._own

    @property
    def digest(self) -> str:
        return digest(self.look.digest, [(p.name, p.target, p.unit, p.lower, p.upper) for p in self._own],
                      self.program.version, sorted(self.limits))

    def make(self, values: Mapping[str, float] | None = None, save: str | Path | None = None) -> Made:
        """The shape for these values. ``save``: a new file for the changed document."""
        own, t = complete(self._own, values), time.perf_counter()
        key = digest(self.digest, sorted(own.items()))
        broken = tuple(f"not allowed: {text}" for text, allowed in self.limits.items() if not allowed(own))
        if broken:
            return self._kept(Made(own, None, broken, time.perf_counter() - t, key))
        ask = {p.target: p.at(own[p.name]).native for p in self._own}
        try:
            doc = _work(self.path, ask, self.program, self.look, self.timeout, self.addons, self.objects, save)
        except FreeCadError as e:
            if e.stage in ("start", "refused"):
                raise
            return self._kept(Made(own, None, (f"{e.stage}: {e}",), time.perf_counter() - t, key))
        driven = {p.target: p.value for p in doc.parameters if p.driven_by is not None}
        why = tuple(f"{e.get('label', e['object'])}: {e['says']}" for e in doc.errors)
        if doc.shape is None:
            why = (*why, "no visible object has faces")
        found: tuple[Any, ...] = ()
        if not why and doc.shape is not None:
            why, found = judged(doc.shape, self.pieces)
        return self._kept(Made(own, None if why else doc.shape, why, time.perf_counter() - t, key, found, driven))

    def _kept(self, m: Made) -> Made:
        self.history.append(m)
        return m


# ------------------------------------------------------------------------------------------------ into FreeCAD
def write_freecad(what: CadPart | CadAssembly, path: str | Path, *, cells: Sequence[tuple[str, float, str, str]] = (),
                  texts: Mapping[str, str] | None = None, program: FreeCadProgram | None = None, timeout: float = 300.0,
                  sheet: str = "Mechanora") -> Path:
    """A new document with the shapes of ``what``: groups as ``App::Part``, a part that repeats as one object and links
    to it, places as placements. ``cells``: (name, value, unit, note) for a spreadsheet, with the name as alias, for
    example the parameters of a finished design; ``texts``: reports. An existing file is not overwritten."""
    p = Path(path)
    if p.suffix.lower() != ".fcstd":
        raise ValueError(f"{p.name}: .FCStd")
    if p.exists():
        raise FileExistsError(f"{p} is there; a document is not overwritten")
    whole = what if isinstance(what, CadAssembly) else \
        CadAssembly({what.name: what}, CadNode(what.name, part=what.name))
    program = program or find_freecad()
    with tempfile.TemporaryDirectory(prefix="toporlogy-") as d:
        folder = Path(d)
        files = {k: {"file": str(write_cad(q, folder / f"{i}.brep"))} for i, (k, q) in enumerate(whole.parts.items())}

        def node(n: CadNode) -> dict[str, Any]:
            own = {"name": n.name, "place": n.place.ravel().tolist()}
            return {**own, "part": n.part} if n.part is not None else {**own, "children": [node(c) for c in n.children]}
        steps = [{"step": "make", "tree": [node(whole.root)], "parts": files, "cells": [list(c) for c in cells],
                  "texts": dict(texts or {}), "sheet": sheet}, {"step": "save", "path": str(folder / "out.FCStd")}]
        _ask(program, {"document": None, "steps": steps}, folder, timeout)
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(folder / "out.FCStd", p)
    return p
