"""The way from a CAD file to a report: what depends on what, what is still true, and what was done
(``docs/foundations/prereg/GP_G14a_thread.md``).

    t = DigitalThread("study")                                            # a folder that keeps results by their digest
    t.file("drawing", "bracket.step")
    t.given("size", 4.0)
    t.step("part", lambda drawing: read_cad(drawing).one())        # its arguments are the names of what it takes
    t.step("mesh", lambda part, size: mesh_part(part, size))
    t.run("mesh")                                                  # calculates, or takes what is there
    t.given("size", 3.0)
    t.state()["mesh"].why                                          # ('size: 4.0 -> 3.0',)
    t.after("size")                                                # {'mesh', …}: everything that follows
    t.record()                                                     # inputs, digests, code, versions, seconds of all

**When a result is true.** A step has a key: the digest of the values that it takes, and of the code that it runs with
the versions of all packages (:func:`~toporlogy.core.code_digest.code_of`). Its result is used again only under the
same key, so a changed dimension, load, file, constant of a script, line of this library or version of a mesher makes a
new key. A step whose new result is the same as before keeps what follows true. A hidden value that has no digest is an
error, not a guess. What the module notes of ``code_of`` say cannot be seen has to be handed over as an input: seeds,
versions of programs, files that are opened by name.

**What is kept.** Numbers, texts, tables, arrays, sparse matrices, files, meshes, CAD parts (their exact shape with the
names of the faces), and dataclasses of this library made of these. A step always gets what the store gives back, also
when the result was just made, so that a first run and a later one see the same. A result that cannot be kept, such as a
factorised model, lives in the process; what follows it is known by its key. Nothing is pickled: a store that somebody
else wrote can hold wrong numbers but runs no code. A damaged entry is noticed by its digest and calculated again.
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib
import inspect
import io
import json
import math
import os
import shutil
import tempfile
import time
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass, fields, is_dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.code_digest import changed, code_of

__all__ = ["CannotKeep", "ResultStore", "KeptStep", "StepState", "DigitalThread", "value_digest"]

_MARK = "~"


class CannotKeep(TypeError):
    """A value for which the store knows no form."""


# ------------------------------------------------------------------------------------------------ values as bytes
class _Write:
    """A value as a tree of JSON and a list of byte strings. Kinds are kept apart: 3, 3.0, True and "3" are not the
    same, nor are a list and a tuple, nor two arrays with other types of numbers."""

    def __init__(self) -> None:
        self.blobs: list[bytes] = []

    def blob(self, b: bytes) -> int:
        self.blobs.append(b)
        return len(self.blobs) - 1

    def array(self, a: np.ndarray) -> int:
        if a.dtype.kind not in "biufcUS":
            raise CannotKeep(f"an array of {a.dtype}")
        f = io.BytesIO()
        np.lib.format.write_array(f, np.ascontiguousarray(a) if a.ndim else a, allow_pickle=False)
        return self.blob(f.getvalue())

    def node(self, x: Any) -> Any:                                                                # noqa: PLR0911
        if x is None or isinstance(x, bool | str) or type(x) is int:
            return x
        if type(x) is float:
            return x if math.isfinite(x) else {_MARK: "float", "v": repr(x)}
        if isinstance(x, np.ndarray):
            return {_MARK: "array", "v": self.array(x)}
        if isinstance(x, np.generic):
            return {_MARK: "number", "v": self.array(np.asarray(x))}
        if isinstance(x, complex):
            return {_MARK: "complex", "v": [self.node(x.real), self.node(x.imag)]}
        if isinstance(x, bytes):
            return {_MARK: "bytes", "v": self.blob(x)}
        if type(x) is list:
            return [self.node(v) for v in x]
        if type(x) is tuple:
            return {_MARK: "tuple", "v": [self.node(v) for v in x]}
        if isinstance(x, set | frozenset):
            return {_MARK: "set" if isinstance(x, set) else "frozenset", "v": [self.node(v) for v in sorted(x,
                                                                                                            key=repr)]}
        if isinstance(x, Mapping):
            if all(isinstance(k, str) for k in x) and _MARK not in x:
                return {k: self.node(v) for k, v in x.items()}
            return {_MARK: "table", "v": [[self.node(k), self.node(v)] for k, v in x.items()]}
        if sp.issparse(x):
            A = sp.csr_matrix(x)
            return {_MARK: "sparse", "shape": list(map(int, A.shape)), "v": [self.array(np.asarray(v)) for v in
                                                                             (A.data, A.indices, A.indptr)]}
        if isinstance(x, Path):
            return {_MARK: "file", "name": x.name, "v": self.blob(x.read_bytes())}
        kind = type(x)
        where = f"{kind.__module__}:{kind.__qualname__}"
        if where == "toporlogy.cad.model:CadPart":
            return self.part(x)
        if is_dataclass(x) and kind.__module__.startswith("toporlogy."):
            return {_MARK: "dataclass", "of": where, "v": {f.name: self.node(getattr(x, f.name)) for f in fields(x)
                                                           if f.init}}
        raise CannotKeep(f"a {kind.__qualname__} of {kind.__module__}")

    def part(self, p: Any) -> Any:
        from toporlogy.cad.kernel import occ
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "part.bin"
            occ().BinTools.Write_s(p.shape, str(f))
            shape = f.read_bytes()
        said = {k: self.node(getattr(p, k)) for k in ("name", "colour", "material", "density")}
        return {_MARK: "part", "v": self.blob(shape), "said": said, "counts": p.counts,
                "faces": [[f.name, self.node(f.colour)] for f in p.faces]}


class _Bytes:
    """Bytes in memory that can be opened like a file."""

    def __init__(self, b: bytes) -> None:
        self.b = b

    def open(self, mode: str = "rb") -> io.BytesIO:
        return io.BytesIO(self.b)

    def read_bytes(self) -> bytes:
        return self.b


def _read(node: Any, blob: Callable[[int], Any]) -> Any:                                         # noqa: PLR0911
    if isinstance(node, list):
        return [_read(v, blob) for v in node]
    if not isinstance(node, dict):
        return node
    kind, v = node.get(_MARK), node.get("v")
    if kind is None:
        return {k: _read(q, blob) for k, q in node.items()}
    if kind == "float":
        return float(v)                                                                        # type: ignore[arg-type]
    if kind in ("array", "number"):
        a = _array(blob(int(v)))                                                                # type: ignore[arg-type]
        return a if kind == "array" else a[()]
    if kind == "bytes":
        return blob(int(v)).read_bytes()                                                       # type: ignore[arg-type]
    if kind == "file":
        return blob(int(v))                                                                    # type: ignore[arg-type]
    if kind == "sparse":
        return sp.csr_matrix(tuple(_array(blob(i)) for i in v or ()), shape=tuple(node["shape"]))
    if kind == "part":
        return _part(node, blob)
    if kind == "table":
        return {_read(k, blob): _read(q, blob) for k, q in v or ()}
    if kind == "dataclass":
        module, _, name = str(node["of"]).partition(":")
        if not module.startswith("toporlogy.") or not name.isidentifier():
            raise CannotKeep(f"a class {node['of']!r} is not made from a store")
        c = getattr(importlib.import_module(module), name)
        if not (isinstance(c, type) and is_dataclass(c)):
            raise CannotKeep(f"{node['of']!r} is no dataclass")
        return c(**{k: _read(q, blob) for k, q in dict(v or {}).items()})
    own = [_read(q, blob) for q in v or ()]
    if kind == "complex":
        return complex(*own)
    return tuple(own) if kind == "tuple" else set(own) if kind == "set" else frozenset(own)


def _array(b: Any) -> np.ndarray:
    with b.open("rb") as f:
        return np.asarray(np.lib.format.read_array(f, allow_pickle=False))


def _part(node: Mapping[str, Any], blob: Callable[[int], Any]) -> Any:
    from toporlogy.cad.kernel import brep_shape
    from toporlogy.cad.model import cad_part
    said = {k: _read(v, blob) for k, v in node["said"].items()}
    p = cad_part(brep_shape(blob(int(node["v"])).read_bytes(), binary=True), said["name"])
    if p.counts != node["counts"]:
        raise ValueError(f"{p.name}: the kept shape has other numbers of faces and edges")
    faces = tuple(replace(f, name=n, colour=_read(c, blob)) for f, (n, c) in zip(p.faces, node["faces"], strict=True))
    return replace(p, faces=faces, colour=said["colour"], material=said["material"], density=said["density"])


def _sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _packed(x: Any) -> tuple[str, bytes, list[bytes]]:
    w = _Write()
    tree = json.dumps(w.node(x), ensure_ascii=False).encode()
    return _sha(b"\n".join([tree, *(_sha(b).encode() for b in w.blobs)])), tree, w.blobs


def value_digest(x: Any) -> str:
    """The digest of a value as the store would keep it; :class:`CannotKeep` for what it does not know."""
    return _packed(x)[0]


# ------------------------------------------------------------------------------------------------ the store
@dataclass(frozen=True)
class KeptStep:
    """What is known of one calculation: ``inputs`` {argument: [what, digest]}, ``code`` {module: digest or version},
    ``value``: digest of the result; ``kept``: whether the store has it."""

    step: str
    key: str
    inputs: Mapping[str, Sequence[str]]
    code: Mapping[str, str]
    value: str
    kept: bool
    seconds: float
    when: str
    size: int = 0


class ResultStore:
    """A folder with one entry for each key. Entries are written beside their place and moved there at once, so that a
    broken run leaves no half of one, and two processes may use one folder."""

    def __init__(self, folder: str | Path) -> None:
        self.folder = Path(folder)
        self.folder.mkdir(parents=True, exist_ok=True)

    def _at(self, key: str) -> Path:
        return self.folder / key[:2] / key

    def record(self, key: str) -> KeptStep | None:
        """What is written about an entry; None when there is none, or when it was changed since it was written."""
        try:
            said = json.loads((self._at(key) / "record.json").read_text(encoding="utf-8"))
            return KeptStep(**said) if said.pop("sum") == self._sum(said) else None
        except (AttributeError, KeyError, OSError, TypeError, ValueError):
            return None

    @staticmethod
    def _sum(said: dict[str, Any]) -> str:
        return _sha(json.dumps(said, ensure_ascii=False, sort_keys=True).encode())

    def put(self, r: KeptStep, packed: tuple[str, bytes, list[bytes]]) -> KeptStep:
        value, tree, blobs = packed
        r = replace(r, value=value, kept=True, size=len(tree) + sum(map(len, blobs)))
        at = self._at(r.key)
        at.parent.mkdir(exist_ok=True)
        new = Path(tempfile.mkdtemp(prefix=".new", dir=at.parent))
        try:
            (new / "tree.json").write_bytes(tree)
            for i, b in enumerate(blobs):
                (new / f"{i}.bin").write_bytes(b)
            said = {**r.__dict__, "sum": self._sum(json.loads(json.dumps(r.__dict__)))}
            (new / "record.json").write_text(json.dumps(said, ensure_ascii=False, indent=1), encoding="utf-8")
            if at.exists():
                shutil.rmtree(at, ignore_errors=True)
            try:
                os.replace(new, at)
            except OSError:                                                    # another process was there first
                if self.record(r.key) is None:
                    raise
        finally:
            shutil.rmtree(new, ignore_errors=True)
        return r

    def get(self, key: str) -> Any:
        """The value; ``ValueError`` if its bytes are not those that were written."""
        r, at = self.record(key), self._at(key)
        if r is None or not r.kept:
            raise KeyError(key)
        tree = (at / "tree.json").read_bytes()
        n = len(list(at.glob("*.bin")))
        if _sha(b"\n".join([tree, *(_sha((at / f"{i}.bin").read_bytes()).encode() for i in range(n))])) != r.value:
            raise ValueError(f"{r.step}: the entry {key[:12]} was damaged")
        return _read(json.loads(tree), lambda i: at / f"{i}.bin")

    def records(self) -> Iterator[KeptStep]:
        for p in sorted(self.folder.glob("??/*/record.json")):
            r = self.record(p.parent.name)
            if r is not None:
                yield r

    def size(self) -> int:
        """Bytes."""
        return sum(f.stat().st_size for f in self.folder.rglob("*") if f.is_file())

    def trim(self, most: int) -> int:
        """Entries that were not used for the longest time go until the store has ``most`` bytes. How many went."""
        entries = sorted((p.stat().st_mtime, p.parent) for p in self.folder.glob("??/*/record.json"))
        left, gone = self.size(), 0
        for _, at in entries:
            if left <= most:
                break
            left -= sum(f.stat().st_size for f in at.iterdir())
            shutil.rmtree(at, ignore_errors=True)
            gone += 1
        return gone

    def used(self, key: str) -> None:
        with contextlib.suppress(OSError):
            os.utime(self._at(key) / "record.json")


# ------------------------------------------------------------------------------------------------ the graph
@dataclass(frozen=True)
class StepState:
    """``true``: there is a result for the inputs and the code of now. ``why`` not; ``sure``: False for a step that only
    follows one that is not true, and may turn out to be true when that one has the same result again."""

    true: bool
    why: tuple[str, ...] = ()
    sure: bool = True


@dataclass(frozen=True)
class _Source:
    """``packed``: the value as bytes, so that nobody changes it from outside; or ``path`` of a file, whose content is
    looked at again before every use."""

    words: str
    packed: tuple[str, bytes, list[bytes]] | None = None
    path: Path | None = None

    @property
    def digest(self) -> str:
        if self.path is None:
            assert self.packed is not None
            return self.packed[0]
        return _sha(self.path.name.encode() + b"\n" + _sha(self.path.read_bytes()).encode())

    @property
    def value(self) -> Any:
        if self.path is not None:
            return self.path
        assert self.packed is not None
        _, tree, blobs = self.packed
        return _read(json.loads(tree), lambda i: _Bytes(blobs[i]))


@dataclass(frozen=True)
class _Step:
    function: Callable[..., Any]
    takes: Mapping[str, str]
    keep: bool
    about: str


class DigitalThread:
    """Sources and steps. ``store``: a folder or a :class:`ResultStore`."""

    def __init__(self, store: ResultStore | str | Path, name: str = "study",
                 say: Callable[[str], None] = lambda s: None) -> None:
        self.store = store if isinstance(store, ResultStore) else ResultStore(store)
        self.name, self.say = name, say
        self.sources: dict[str, _Source] = {}
        self.steps: dict[str, _Step] = {}
        self.counted: dict[str, int] = {}                                      # how often each step was calculated here
        self._held: dict[str, Any] = {}                                               # key: value that is not kept
        self._code: dict[str, dict[str, str]] = {}
        self._last = self._read_last()

    # -------------------------------------------------------------------------------------------- what there is
    def given(self, name: str, value: Any) -> None:
        """A value from outside: a dimension, a load, a table of a material with its source, a setting, a seed."""
        self._free(name, self.steps)
        if isinstance(value, Path):
            raise ValueError(f"{name}: a file is given with file()")
        self.sources[name] = _Source(_short(value), _packed(value))

    def file(self, name: str, path: str | Path) -> None:
        """A file from outside. Its content and its name count, not its folder and not its date."""
        self._free(name, self.steps)
        p = Path(path)
        self.sources[name] = _Source(f"file {p.name}, sha256 {_sha(p.read_bytes())}", path=p)

    def step(self, name: str, function: Callable[..., Any], keep: bool = True, about: str = "", **takes: str) -> None:
        """A calculation. Its arguments are named like the sources and steps that they come from; ``takes`` says it for
        those that are not. ``keep=False``: its result stays in this process. ``about``: a sentence for the record."""
        self._free(name, self.sources)
        for p in inspect.signature(function).parameters.values():
            if p.kind in (p.VAR_KEYWORD, p.VAR_POSITIONAL):
                raise ValueError(f"{name}: a step has named arguments only")
            if p.name not in takes and (p.default is p.empty or p.name in self.sources or p.name in self.steps):
                takes[p.name] = p.name
        self.steps[name] = _Step(function, dict(takes), keep, about)
        self._order()

    def _free(self, name: str, others: Mapping[str, Any]) -> None:
        if name in others or not name:
            raise ValueError(f"{name!r} is there already as " + ("a step" if others is self.steps else "a source"))

    def _order(self) -> list[str]:
        """The steps, each behind what it takes; an error for a circle. What is missing yet is no error."""
        out: list[str] = []
        busy: list[str] = []

        def visit(n: str) -> None:
            if n in out or n not in self.steps:
                return
            if n in busy:
                raise ValueError("a circle: " + " -> ".join([*busy[busy.index(n):], n]))
            busy.append(n)
            for q in self.steps[n].takes.values():
                visit(q)
            busy.pop()
            out.append(n)
        for n in self.steps:
            visit(n)
        return out

    def after(self, *names: str) -> set[str]:
        """Every step that depends on these, through others or not."""
        out = set(names)
        for n in self._order():
            if out & set(self.steps[n].takes.values()):
                out.add(n)
        return out - set(names)

    def before(self, name: str) -> set[str]:
        """Everything that a step depends on."""
        out: set[str] = set()
        todo = [name]
        while todo:
            n = todo.pop()
            for q in self.steps[n].takes.values() if n in self.steps else ():
                if q not in out:
                    out.add(q)
                    todo.append(q)
        return out

    # -------------------------------------------------------------------------------------------- keys
    def code(self, name: str) -> dict[str, str]:
        if name not in self._code:
            self._code[name] = code_of(self.steps[name].function, value_digest)
        return self._code[name]

    def _inputs(self, name: str, digests: Mapping[str, str]) -> dict[str, list[str]]:
        return {a: [q, digests[q]] for a, q in sorted(self.steps[name].takes.items())}

    def _key(self, name: str, inputs: Mapping[str, Sequence[str]]) -> str:
        said = {"inputs": {a: q[1] for a, q in inputs.items()}, "code": self.code(name)}
        return _sha(json.dumps(said, sort_keys=True).encode())

    def _known(self) -> tuple[dict[str, str], dict[str, str]]:
        """Digests of all values that are known without a calculation, and the keys of the steps whose inputs are. A
        result that is not kept is known by its key."""
        self._code.clear()
        d = {k: v.digest for k, v in self.sources.items()}
        keys: dict[str, str] = {}
        for n in self._order():
            if all(q in d for q in self.steps[n].takes.values()):
                keys[n] = self._key(n, self._inputs(n, d))
                r = self.store.record(keys[n])
                if r is not None:
                    d[n] = r.value
                elif not self.steps[n].keep:
                    d[n] = _by(keys[n])
        return d, keys

    def state(self) -> dict[str, StepState]:
        """For every step whether its result is true, and why not."""
        d, keys = self._known()
        out: dict[str, StepState] = {}
        for n in self._order():
            if n in d and (self.steps[n].keep or keys[n] in self._held or self._last.get(n, {}).get("key") == keys[n]):
                out[n] = StepState(True)
                continue
            missing = [q for q in self.steps[n].takes.values() if q not in d]
            why = tuple(f"follows {q!r}" if q in self.steps else f"{q!r} is not given" for q in dict.fromkeys(missing))
            out[n] = StepState(False, (*self._differences(n, d), *why) or ("never calculated",), n in keys)
        return out

    def _differences(self, name: str, d: Mapping[str, str]) -> tuple[str, ...]:
        """What is not as it was at the last result of this step."""
        last = self._last.get(name)
        if last is None:
            return ()
        out = []
        for a, q in self.steps[name].takes.items():
            old = last["inputs"].get(a)
            if old is None:
                out.append(f"{q}: a new input")
            elif q in d and old[1] != d[q]:
                out.append(f"{q}: {self._last.get(q, {}).get('words', 'another value')} -> {self._words(q)}"
                           if q in self.sources else f"{q}: another result")
        out += [f"the input {last['inputs'][a][0]} is gone" for a in last["inputs"] if a not in self.steps[name].takes]
        return (*out, *(f"code: {k}" for k in changed(last["code"], self.code(name))))

    def _words(self, source: str) -> str:
        q = self.sources[source]
        return q.words if q.path is None else f"file {q.path.name}, sha256 {_sha(q.path.read_bytes())}"

    # -------------------------------------------------------------------------------------------- calculation
    def run(self, *names: str) -> Any:
        """The value of a step, or {name: value} of some. Only what is needed and not true is calculated."""
        for n in names:
            if n not in self.steps and n not in self.sources:
                raise KeyError(f"no source and no step {n!r}")
        self._code.clear()
        for n in names:
            if n in self.steps:
                self._digest(n)
        got = {n: self._value(n) for n in names}
        self._write_last()
        return got[names[0]] if len(names) == 1 else got

    def _digest(self, name: str) -> str:
        """The digest of a source or a result, calculated if it is not there."""
        if name in self.sources:
            return self.sources[name].digest
        if name not in self.steps:
            raise KeyError(f"{name!r} is not given")
        s = self.steps[name]
        inputs = self._inputs(name, {q: self._digest(q) for q in s.takes.values()})
        key = self._key(name, inputs)
        self._last[name] = {"inputs": inputs, "code": self.code(name), "key": key}
        if not s.keep:
            return _by(key)
        r = self.store.record(key)
        return (self._calculate(name, key, inputs) if r is None else r).value

    def _calculate(self, name: str, key: str, inputs: Mapping[str, Sequence[str]]) -> KeptStep:
        s = self.steps[name]
        args = {a: self._value(q) for a, q in s.takes.items()}
        self.say(f"{name} ...")
        t = time.perf_counter()
        value = s.function(**args)
        seconds = time.perf_counter() - t
        self.counted[name] = self.counted.get(name, 0) + 1
        r = KeptStep(name, key, inputs, self.code(name), _by(key), False, seconds,
                       time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        self.say(f"{name}: {seconds:.3g} s")
        if s.keep:
            try:
                return self.store.put(r, _packed(value))
            except CannotKeep as e:
                raise CannotKeep(f"{name}: the store cannot keep {e}; take keep=False, or return what follows needs "
                                 "from it") from None
        self._held[key] = value
        return r

    def _value(self, name: str) -> Any:
        if name in self.sources:
            return self.sources[name].value
        d, s = self._digest(name), self.steps[name]
        inputs = self._inputs(name, {q: self._digest(q) for q in s.takes.values()})
        key = self._key(name, inputs)
        if not s.keep:
            if key not in self._held:
                self._calculate(name, key, inputs)
            return self._held[key]
        try:
            value = self.store.get(key)
        except (KeyError, ValueError, OSError) as e:
            self.say(f"{name}: calculated again ({e})")
            if self._calculate(name, key, inputs).value != d:
                raise ValueError(f"{name}: calculated again it has another result; it depends on something that it "
                                 "does not say, such as a random number or the time") from None
            value = self.store.get(key)
        self.store.used(key)
        return value

    def again(self, name: str) -> bool:
        """Calculate a step once more: whether its result is the same. Where it is not, it depends on something that it
        does not say, and its kept result is one of many."""
        self._code.clear()
        d = self._digest(name)
        s = self.steps[name]
        if not s.keep:
            raise ValueError(f"{name}: its result is not kept and cannot be compared")
        return value_digest(s.function(**{a: self._value(q) for a, q in s.takes.items()})) == d

    def forget(self) -> None:
        """Let go of results that are held in the process only."""
        self._held.clear()

    # -------------------------------------------------------------------------------------------- records
    def _place(self) -> Path:
        return self.store.folder / f"{''.join(c if c.isalnum() or c in '-_' else '_' for c in self.name)}.last.json"

    def _read_last(self) -> dict[str, Any]:
        try:
            return dict(json.loads(self._place().read_text(encoding="utf-8")))
        except (OSError, ValueError):
            return {}

    def _write_last(self) -> None:
        for k in self.sources:
            self._last[k] = {"words": self._words(k)}
        new = self._place().with_suffix(f".{os.getpid()}")
        new.write_text(json.dumps(self._last, ensure_ascii=False, indent=1), encoding="utf-8")
        os.replace(new, self._place())

    def record(self) -> dict[str, Any]:
        """The whole way as a table for a file: sources with their digests, steps with what they took, the code and the
        versions, their digests, seconds and time of making. Steps that are not true say why."""
        d, keys = self._known()
        states = self.state()
        out: dict[str, Any] = {"name": self.name, "sources": {k: {"digest": v.digest, "what": self._words(k)}
                                                              for k, v in self.sources.items()}, "steps": {}}
        for n in self._order():
            r = self.store.record(keys[n]) if n in keys else None
            s = self.steps[n]
            out["steps"][n] = {"takes": dict(s.takes), "about": s.about, "true": states[n].true,
                               "why not": list(states[n].why)}
            if r is not None:
                out["steps"][n] |= {k: getattr(r, k) for k in ("key", "value", "seconds", "when", "size")} | {
                    "inputs": {k: list(v) for k, v in r.inputs.items()}, "code": dict(r.code)}
            elif n in keys and keys[n] in self._held:
                out["steps"][n]["held"] = True
        return out

    def drawing(self) -> str:
        """The graph as a text for Mermaid; steps that are not true have a dashed border."""
        ids = {n: f"n{i}" for i, n in enumerate([*self.sources, *self._order()])}
        states = self.state()
        rows = ["flowchart TD", *(f'  {ids[n]}[("{n}")]' for n in self.sources),
                *(f'  {ids[n]}["{n}"]' for n in self._order())]
        for n in self._order():
            rows += [f"  {ids[q]} --> {ids[n]}" for q in dict.fromkeys(self.steps[n].takes.values()) if q in ids]
        old = [ids[n] for n, s in states.items() if not s.true]
        return "\n".join(rows + ([f"  style {q} stroke-dasharray: 4 4" for q in old]))


def _by(key: str) -> str:
    return f"by its key {key}"


def _short(x: Any) -> str:
    if isinstance(x, bool | int | float | str) or x is None:
        t = repr(x)
        return t if len(t) < 60 else t[:57] + "..."
    if isinstance(x, np.ndarray):
        return f"array {x.shape} {value_digest(x)[:12]}"
    if isinstance(x, Mapping | list | tuple):
        try:
            t = json.dumps(x, ensure_ascii=False)
        except (TypeError, ValueError):
            t = ""
        return t if t and len(t) < 60 else f"{type(x).__name__} of {len(x)} {value_digest(x)[:12]}"
    return f"{type(x).__name__} {value_digest(x)[:12]}"
