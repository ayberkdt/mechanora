"""A STEP file as text, read without any CAD kernel (ISO 10303-21, clear text encoding).

It answers what the kernel does not tell: which kinds of entities are in the file and how many, what its unit is, which
program wrote it, which volumes it declares. It also is the second opinion on what the kernel read: names, uses of
parts, numbers of faces and solids, radii, and with :mod:`toporlogy.cad.step_measures` areas and volumes.

    text = StepText.read("part.step")
    text.count("ADVANCED_FACE"), text.length_unit, text.products

Only the layout of the file is interpreted here, not the schema: an entity is a type with a list of values. References
are :class:`Ref`, enumerations (``.T.``) :class:`StepWord`, ``$`` and ``*`` become ``None``."""
from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["Ref", "StepError", "StepText", "StepWord"]


class StepError(ValueError):
    """The text is not that of a STEP file."""


class Ref(int):
    """The number of another entity."""


class StepWord(str):
    """An enumeration, without its dots."""


_ENTITY = re.compile(rb"#(\d+)\s*=\s*")
_TOKEN = re.compile(r"\s*(?:(?P<str>'(?:[^']|'')*')|(?P<ref>#\d+)|(?P<num>[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)"
                    r"|(?P<enum>\.[A-Za-z0-9_]+\.)|(?P<name>[A-Za-z_][A-Za-z0-9_\-]*)|(?P<bin>\"[0-9A-Fa-f]*\")"
                    r"|(?P<p>[(),$*]))")
_REF, _QUOTED = re.compile(r"#(\d+)"), re.compile(r"'(?:[^']|'')*'")
_X2 = re.compile(r"\\X2\\([0-9A-Fa-f]*)\\X0\\")
_X = re.compile(r"\\X\\([0-9A-Fa-f]{2})")
METRES = {"METRE": 1.0, "INCH": 0.0254, "FOOT": 0.3048, "MIL": 2.54e-5}
PREFIX = {"MILLI": 1e-3, "CENTI": 1e-2, "DECI": 1e-1, "MICRO": 1e-6, "KILO": 1e3, None: 1.0}


def _string(s: str) -> str:
    s = s[1:-1].replace("''", "'")
    if "\\" in s:
        s = _X2.sub(lambda m: bytes.fromhex(m.group(1)).decode("utf-16-be", "replace"), s)
        s = _X.sub(lambda m: bytes.fromhex(m.group(1)).decode("latin-1"), s)
    return s


def _values(text: str, at: int = 0) -> tuple[list[Any], int]:
    """The values up to the bracket that closes the one before ``at``."""
    out: list[Any] = []
    while True:
        m = _TOKEN.match(text, at)
        if m is None:
            raise StepError(f"cannot read {text[at:at + 40]!r}")
        at, kind = m.end(), m.lastgroup
        t = m.group(kind) if kind else ""
        if kind == "p":
            if t == ")":
                return out, at
            if t == "(":
                inner, at = _values(text, at)
                out.append(inner)
            elif t in "$*":
                out.append(None)
        elif kind == "str":
            out.append(_string(t))
        elif kind == "ref":
            out.append(Ref(t[1:]))
        elif kind == "num":
            out.append(float(t) if any(c in t for c in ".eE") else int(t))
        elif kind == "enum":
            out.append(StepWord(t[1:-1]))
        elif kind == "name":                                                               # a typed value, NAME(...)
            m = _TOKEN.match(text, at)
            if m is None or m.group("p") != "(":
                raise StepError(f"{t} without its value")
            inner, at = _values(text, m.end())
            out.append((t.upper(), inner))
        else:
            out.append(t)


@dataclass(eq=False)
class StepText:
    """``raw``: number of an entity to its text after the "="; values are read when they are asked for."""

    path: str
    header: dict[str, list[Any]]
    raw: dict[int, str]
    _read: dict[int, dict[str, list[Any]]] = field(default_factory=dict, repr=False)

    @classmethod
    @cite("iso_10303_21", note="clear text encoding, from memory and from files")
    def read(cls, path: str | Path) -> StepText:
        data = Path(path).read_bytes()
        if not data[:200].lstrip().startswith(b"ISO-10303-21"):
            raise StepError(f"{path}: this is not a STEP file")
        a, b = data.find(b"HEADER;"), data.find(b"DATA")
        if a < 0 or b < 0:
            raise StepError(f"{path}: no header or no data")
        head = {}
        for s in _statements(data[a + 7:b]):
            m = re.match(r"\s*([A-Za-z_0-9]+)\s*\(", s)
            if m:
                head[m.group(1).upper()] = _values(s, m.end())[0]
        raw = {}
        for s in _statements(data[b:]):
            m2 = re.match(r"\s*#(\d+)\s*=\s*", s)
            if m2:
                raw[int(m2.group(1))] = s[m2.end():]
        return cls(str(path), head, raw)

    def __getitem__(self, i: int) -> dict[str, list[Any]]:
        """The entity i as {type: values}; one that is made of several types has several entries."""
        if i not in self._read:
            s = self.raw[i].strip()
            if s.startswith("("):
                out, at = {}, 1
                while True:
                    m = re.compile(r"\s*([A-Za-z_][A-Za-z0-9_]*)\s*\(").match(s, at)
                    if m is None:
                        break
                    out[m.group(1).upper()], at = _values(s, m.end())
            else:
                m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)\s*\(", s)
                if m is None:
                    raise StepError(f"#{i} is not an entity: {s[:40]!r}")
                out = {m.group(1).upper(): _values(s, m.end())[0]}
            self._read[i] = out
        return self._read[i]

    # ------------------------------------------------------------------------------------------ kinds of entities
    @cached_property
    def missing(self) -> tuple[int, ...]:
        """Numbers of entities that others name and that the file does not hold; a sound file has none."""
        named: set[str] = set()
        for s in self.raw.values():
            named.update(_REF.findall(_QUOTED.sub("", s) if "'" in s else s))
        return tuple(sorted({int(n) for n in named} - self.raw.keys()))

    @cached_property
    def kinds(self) -> Counter[str]:
        """How many entities of each type there are; one of several types counts for each."""
        out: Counter[str] = Counter()
        for s in self.raw.values():
            t = s.lstrip()
            if t.startswith("("):
                out.update(_outer_names(t))
            else:
                out[t.partition("(")[0].strip().upper()] += 1
        return out

    def count(self, *kinds: str) -> int:
        return sum(self.kinds[k] for k in kinds)

    def of(self, kind: str) -> Iterator[tuple[int, list[Any]]]:
        """Numbers and values of all entities of a type."""
        for i, s in self.raw.items():
            if kind in s.upper():
                e = self[i]
                if kind in e:
                    yield i, e[kind]

    # ------------------------------------------------------------------------------------------ the file
    @property
    def schema(self) -> str:
        v = self.header.get("FILE_SCHEMA", [[""]])[0]
        return str(v[0] if isinstance(v, list) and v else v).split("{")[0].strip()

    @property
    def program(self) -> str:
        """The preprocessor and the program that wrote the file, as it says itself."""
        v = self.header.get("FILE_NAME", [])
        return " / ".join(str(x) for x in v[4:6] if x) if len(v) >= 6 else ""

    @cached_property
    def length_unit(self) -> tuple[str, float]:
        """Name and size in metres of the unit of length that the shapes use; ("", nan) when there is none."""
        seen: Counter[tuple[str, float]] = Counter()
        for _, v in self.of("GLOBAL_UNIT_ASSIGNED_CONTEXT"):
            for u in v[0]:
                got = self._length(u)
                if got is not None:
                    seen[got] += 1
        return seen.most_common(1)[0][0] if seen else ("", float("nan"))

    @cached_property
    def length_units(self) -> dict[str, float]:
        """All units of length that contexts of the file name; more than one deserves a look."""
        out = {}
        for _, v in self.of("GLOBAL_UNIT_ASSIGNED_CONTEXT"):
            for u in v[0]:
                got = self._length(u)
                if got is not None:
                    out[got[0]] = got[1]
        return out

    def _length(self, u: int) -> tuple[str, float] | None:
        e = self[u]
        if "LENGTH_UNIT" not in e:
            return None
        if "SI_UNIT" in e:
            prefix, name = (e["SI_UNIT"] + [None, None])[:2]
            if name != "METRE":
                return None
            return ((str(prefix).lower() if prefix else "") + "metre", PREFIX.get(prefix, float("nan")))
        if "CONVERSION_BASED_UNIT" in e:
            name, factor = e["CONVERSION_BASED_UNIT"][:2]
            m = next(iter(self[factor].values()))
            size = m[0][1][0] if isinstance(m[0], tuple) else m[0]
            base = self._length(m[1]) if isinstance(m[1], Ref) else None
            return (str(name).lower(), float(size) * (base[1] if base else float("nan")))
        return None

    # ------------------------------------------------------------------------------------------ parts and their uses
    @cached_property
    def products(self) -> dict[int, str]:
        """Names by the number of the product definition."""
        out = {}
        for i, v in self.of("PRODUCT_DEFINITION"):
            formation = next(iter(self[v[2]].values()))
            product = next(iter(self[formation[2]].values()))
            out[i] = str(product[1] or product[0])
        return out

    @cached_property
    def uses(self) -> list[tuple[str, str, str, np.ndarray]]:
        """(name of the use, assembly, part, place) of every part in an assembly; the place is 4 × 4 in millimetres."""
        scale = self.length_unit[1] * 1000.0
        place = {}
        for _, v in self.of("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"):
            shape = self[self[v[1]]["PRODUCT_DEFINITION_SHAPE"][2]]
            if "NEXT_ASSEMBLY_USAGE_OCCURRENCE" not in shape:
                continue
            rel = self[v[0]]
            op = rel.get("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION", [None])[0]
            t = self[op].get("ITEM_DEFINED_TRANSFORMATION") if op is not None else None
            if t is not None:
                A, B = self.axes(t[2]), self.axes(t[3])
                A[:3, 3], B[:3, 3] = A[:3, 3] * scale, B[:3, 3] * scale
                pair = rel["REPRESENTATION_RELATIONSHIP"]
                T = B @ np.linalg.inv(A)
                whole = self._representation_of(self[self[v[1]]["PRODUCT_DEFINITION_SHAPE"][2]]
                                                ["NEXT_ASSEMBLY_USAGE_OCCURRENCE"][3])
                # which of the two frames belongs to the part depends on the order of the two representations
                place[int(self[v[1]]["PRODUCT_DEFINITION_SHAPE"][2])] = np.linalg.inv(T) if pair[2] == whole else T
        out = []
        for i, v in self.of("NEXT_ASSEMBLY_USAGE_OCCURRENCE"):
            out.append((str(v[1] or v[0]), self.products[v[3]], self.products[v[4]], place.get(i, np.eye(4))))
        return out

    def _representation_of(self, definition: int) -> int | None:
        for _, v in self.of("SHAPE_DEFINITION_REPRESENTATION"):
            owner = self[v[0]].get("PRODUCT_DEFINITION_SHAPE")
            if owner is not None and owner[2] == definition:
                return int(v[1])
        return None

    def point(self, i: int) -> np.ndarray:
        return np.array(self[i]["CARTESIAN_POINT"][1], float)

    def direction(self, i: int | None, default: Any) -> np.ndarray:
        d = np.array(default if i is None else self[i]["DIRECTION"][1], float)
        return np.asarray(d / np.linalg.norm(d))

    def axes(self, i: int) -> np.ndarray:
        """An AXIS2_PLACEMENT_3D as a 4 × 4 matrix."""
        v = self[i]["AXIS2_PLACEMENT_3D"]
        z = self.direction(v[2], (0.0, 0.0, 1.0))
        x = self.direction(v[3], (1.0, 0.0, 0.0) if abs(z[0]) < 0.9 else (0.0, 1.0, 0.0))
        x = x - (x @ z) * z
        x = x / np.linalg.norm(x)
        T = np.eye(4)
        T[:3, 0], T[:3, 1], T[:3, 2], T[:3, 3] = x, np.cross(z, x), z, self.point(v[1])
        return T


def _statements(data: bytes) -> Iterator[str]:
    """Pieces up to each ";" that is in no string and no comment."""
    text = data.decode("latin-1")
    start, i, n = 0, 0, len(text)
    stop = re.compile(r"[;'/]")
    while True:
        m = stop.search(text, i)
        if m is None:
            return
        i, c = m.end(), m.group()
        if c == "'":
            i = text.find("'", i) + 1                                     # a doubled quote ends one and begins the next
            if i == 0:
                raise StepError("a string has no end")
        elif c == "/" and i < n and text[i] == "*":
            end = text.find("*/", i)
            if end < 0:
                raise StepError("a comment has no end")
            text = text[:i - 1] + " " + text[end + 2:]
            n = len(text)
        elif c == ";":
            yield text[start:i - 1]
            start = i


def _outer_names(t: str) -> list[str]:
    """Types of an entity that is made of several: names in front of a bracket at the first level."""
    out, depth, i = [], 0, 0
    word = re.compile(r"[A-Za-z_][A-Za-z0-9_]*|'(?:[^']|'')*'|[()]")
    last = ""
    for m in word.finditer(t):
        g = m.group()
        if g == "(":
            depth += 1
            if depth == 2 and last:
                out.append(last.upper())
            last = ""
        elif g == ")":
            depth -= 1
        else:
            last = g if depth == 1 and not g.startswith("'") else ""
    del i
    return out
