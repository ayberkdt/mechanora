"""What is in a FreeCAD document, without FreeCAD.

An ``.FCStd`` file is a ZIP archive with ``Document.xml`` and the shapes as BREP files. :func:`look_into` reads it as
data: objects, properties, expressions, spreadsheets, named dimensions, links to other files, and **everything that
would run code** when FreeCAD opens it. Use it on a file from elsewhere before FreeCAD sees it;
:mod:`toporlogy.cad.freecad` does so by itself and refuses a document with scripted objects unless the caller allows
them.

What runs code: an object with a ``Proxy`` is handled by a class of a Python module, which FreeCAD imports while it
reads the file (since 1.1 only from its own folders and from installed addons). Expressions are formulas and cannot call
programs; they are listed all the same, because they can read other documents.

:func:`stored_shapes` hands out the shapes that are kept in the file, as they were when it was saved."""
from __future__ import annotations

import base64
import json
import re
import zipfile
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from typing import Any
from xml.etree import ElementTree

import numpy as np

from toporlogy.cad._trial import trouble
from toporlogy.cad.kernel import brep_shape
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.core.digest import file_digest

__all__ = ["FcDocument", "FcObject", "FcStdError", "look_into", "stored_shapes"]

MOST_BYTES = 2 ** 31                                    # what all members together may unpack to
MOST_RATIO = 1000.0                                                  # of a member larger than a megabyte


class FcStdError(ValueError):
    """The file is no FreeCAD document, or its archive is not one that should be opened."""


@dataclass(frozen=True)
class FcObject:
    """``properties``: name to value; numbers, truths and texts as they are, links as names of objects, anything else as
    ``None``. ``script``: module and class of the code that handles it, if there is one."""

    name: str
    label: str
    kind: str
    properties: Mapping[str, Any]
    kinds: Mapping[str, str]
    expressions: Mapping[str, str]
    script: str | None = None
    shape: str | None = None
    placement: np.ndarray | None = None


@dataclass(frozen=True, eq=False)
class FcDocument:
    """``runs_code``: a sentence for every object that would run code; ``other_files``: documents that this one opens;
    ``included``: files of other kinds that are packed into it."""

    path: str
    digest: str
    program: str
    objects: tuple[FcObject, ...]
    runs_code: tuple[str, ...] = ()
    other_files: tuple[str, ...] = ()
    included: tuple[str, ...] = ()
    dimensions: Mapping[str, float] = field(default_factory=dict)

    @property
    def safe(self) -> bool:
        """Nothing in it runs code and it opens no other file."""
        return not self.runs_code and not self.other_files

    def object(self, name: str) -> FcObject:
        found = [o for o in self.objects if o.name == name] or [o for o in self.objects if o.label == name]
        if len(found) != 1:
            raise KeyError(f"{Path(self.path).name} has {len(found)} objects called {name!r}")
        return found[0]


def _members(z: zipfile.ZipFile, name: str) -> None:
    total = 0
    for i in z.infolist():
        p = PurePosixPath(i.filename.replace("\\", "/"))
        if p.is_absolute() or ".." in p.parts or re.match(r"[A-Za-z]:", i.filename):
            raise FcStdError(f"{name}: a member of the archive points outside ({i.filename!r})")
        total += i.file_size
        if total > MOST_BYTES or (i.file_size > 2 ** 20 and i.file_size > MOST_RATIO * max(i.compress_size, 1)):
            raise FcStdError(f"{name}: {i.filename} unpacks to {i.file_size / 1e6:.0f} MB from "
                             f"{i.compress_size / 1e3:.0f} kB; this archive is not opened")


def look_into(path: str | Path) -> FcDocument:
    """The document as data. Nothing in it is executed and FreeCAD is not needed."""
    p = Path(path)
    if not zipfile.is_zipfile(p):
        raise FcStdError(f"{p.name}: not a FreeCAD document (no ZIP archive)")
    with zipfile.ZipFile(p) as z:
        _members(z, p.name)
        if "Document.xml" not in z.namelist():
            raise FcStdError(f"{p.name}: the archive has no Document.xml")
        text = z.read("Document.xml")
        known = ("Document.xml", "GuiDocument.xml", "StringHasher.Table.txt")
        included = tuple(n for n in z.namelist() if n not in known and not re.search(
            r"\.(brp|brep|Map\.txt|bin)$|^thumbnails/|^StringHasher|\.Table\.txt$|^[^.]*$", n, re.I))
    if b"<!DOCTYPE" in text[:4096] or b"<!ENTITY" in text:
        raise FcStdError(f"{p.name}: the document declares entities; that is not read")
    try:
        root = ElementTree.fromstring(text)                                      # noqa: S314 - no entities, see above
    except ElementTree.ParseError as e:
        raise FcStdError(f"{p.name}: Document.xml cannot be read ({e})") from e
    kinds = {o.get("name", ""): o.get("type", "") for o in root.iterfind("Objects/Object")}
    objects, code, others = [], [], []
    dimensions: dict[str, float] = {}
    for d in root.iterfind("ObjectData/Object"):
        o = _object(d, kinds.get(d.get("name", ""), ""))
        objects.append(o)
        if o.script is not None:
            code.append(f"{o.name} ({o.label}) is handled by {o.script}")
        elif o.kind.endswith("Python"):
            code.append(f"{o.name} ({o.label}) is a scripted object ({o.kind}) without a class")
        for x in d.iter("XLink"):
            if x.get("file"):
                others.append(str(x.get("file")))
        dimensions |= _dimensions(d, o)
    return FcDocument(str(p), file_digest(p), root.get("ProgramVersion", ""), tuple(objects), tuple(code),
                      tuple(dict.fromkeys(others)), included, dimensions)


_PLAIN = {"Float": float, "Integer": int, "String": str, "Bool": lambda s: s == "true", "Link": lambda s: s or None}


def _object(d: ElementTree.Element, kind: str) -> FcObject:
    values: dict[str, Any] = {}
    types: dict[str, str] = {}
    expressions: dict[str, str] = {}
    script = shape = place = None
    for p in d.iterfind("Properties/Property"):
        name = p.get("name", "")
        types[name] = p.get("type", "")
        first = next(iter(p), None)
        values[name] = None
        if first is None:
            continue
        if first.tag in _PLAIN and first.get("value") is not None:
            values[name] = _PLAIN[first.tag](first.get("value"))                                  # type: ignore[operator]
            words = [e.get("value") for e in p.iterfind("CustomEnumList/Enum")]
            if words and 0 <= values[name] < len(words):
                values[name] = words[values[name]]
        elif first.tag == "LinkList":
            values[name] = tuple(x.get("value") for x in first)
        elif first.tag == "LinkSubList":
            values[name] = tuple((x.get("obj"), x.get("sub")) for x in first)
        elif first.tag == "PropertyVector":
            values[name] = tuple(float(first.get(f"value{c}", "nan")) for c in "XYZ")
        elif first.tag == "ExpressionEngine":
            expressions |= {str(x.get("path")): str(x.get("expression")) for x in first}
        elif first.tag == "Python":
            values[name] = _state(first)
            if first.get("module") or first.get("class"):
                script = f"{first.get('module')}.{first.get('class')}"
        elif first.tag == "Part" and name == "Shape":
            shape = first.get("file")
        elif first.tag == "PropertyPlacement" and name == "Placement":
            place = _placement(first)
        elif first.tag == "Cells":
            values[name] = {c.get("alias"): c.get("content") for c in first.iter("Cell") if c.get("alias")}
        elif first.tag == "PropertyMaterial":
            values[name] = first.get("uuid")
    return FcObject(d.get("name", ""), str(values.get("Label") or d.get("name", "")), kind, values, types, expressions,
                    script, shape or None, place)


def _state(e: ElementTree.Element) -> str | None:
    """What a scripted object has written down about itself, if it is a text. It is read as JSON and nothing else."""
    try:
        raw = e.get("value", "")
        got = json.loads(base64.b64decode(raw, validate=True) if e.get("encoded") == "yes" else raw)
    except (ValueError, UnicodeDecodeError):
        return None
    return got if isinstance(got, str) else None


def _placement(e: ElementTree.Element) -> np.ndarray:
    q = np.array([float(e.get(k, 0.0)) for k in ("Q0", "Q1", "Q2", "Q3")])
    x, y, z, w = q / max(float(np.linalg.norm(q)), 1e-300)
    T = np.eye(4)
    T[:3, :3] = [[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                 [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                 [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]]
    T[:3, 3] = [float(e.get(k, 0.0)) for k in ("Px", "Py", "Pz")]
    return T


def _dimensions(d: ElementTree.Element, o: FcObject) -> dict[str, float]:
    """Named dimensions of sketches and aliases of spreadsheets whose content is a number."""
    out = {}
    for c in d.iter("Constrain"):
        if c.get("Name") and c.get("IsDriving", "1") == "1":
            value = float(c.get("Value", "nan"))
            out[f"{o.name}.Constraints.{c.get('Name')}"] = np.degrees(value) if c.get("Type") == "9" else value
    for alias, content in ((o.properties.get("cells") or {}) if o.kind == "Spreadsheet::Sheet" else {}).items():
        m = re.fullmatch(r"=?\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*(mm|deg|°)?", content or "")
        if m:
            out[f"{o.name}.{alias}"] = float(m.group(1))
    return out


def stored_shapes(path: str | Path, limit: float | None = None) -> Iterator[tuple[FcObject, CadPart | None]]:
    """Every object of a document that has a shape with faces, and that shape as it was saved; None in place of a
    shape that is in the file but that the kernel cannot read. ``limit``: as in
    :func:`toporlogy.cad.files.read_cad`."""
    doc = look_into(path)
    why = None if limit is None else trouble(path, limit)
    if why is not None:
        raise FcStdError(f"{Path(path).name}: {why}")
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        for o in doc.objects:
            if o.shape is None or o.shape not in names or z.getinfo(o.shape).file_size == 0:
                continue
            shape = brep_shape(z.read(o.shape), o.shape.lower().endswith(".bin"))
            part = None if shape is None else cad_part(shape, o.label)
            if part is None or part.faces:
                yield o, part
