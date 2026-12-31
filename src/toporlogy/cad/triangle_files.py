"""Files of triangles: STL, PLY, OBJ and 3MF. They hold no faces, edges or solids of a drawing, only an approximation.

:func:`read_triangles` gives points in millimetres where the file says its unit (3MF) and as they are where it does not
(STL, PLY, OBJ have none); ``unit`` tells which. Polygons are cut into triangles from their first corner. Names of
objects and groups are kept. PLY and OBJ are written by :mod:`toporlogy.post.export`."""
from __future__ import annotations

import re
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from xml.etree import ElementTree

import numpy as np

from toporlogy.geometry import read_stl, write_stl
from toporlogy.references import cite

__all__ = ["SurfaceTriangles", "TriangleFileError", "read_triangles", "write_3mf", "write_triangles"]

UNIT_MM = {"micron": 1e-3, "millimeter": 1.0, "centimeter": 10.0, "inch": 25.4, "foot": 304.8, "meter": 1000.0}
MOST = 2 ** 30                                             # bytes that a member of an archive may unpack to
_CORE = "{http://schemas.microsoft.com/3dmanufacturing/core/2015/02}"


class TriangleFileError(ValueError):
    """The file cannot be read as triangles, or something in it does not fit together."""


@dataclass(frozen=True, eq=False)
class SurfaceTriangles:
    """``cells`` (m, 3) on ``points`` (n, 3); ``group`` (m,): the number of a name in ``names`` for each triangle;
    ``unit``: "mm" when the file says how long its numbers are, ``None`` when it does not."""

    points: np.ndarray
    cells: np.ndarray
    group: np.ndarray
    names: tuple[str, ...]
    unit: str | None

    def __post_init__(self) -> None:
        if len(self.cells) and not 0 <= int(self.cells.min()) <= int(self.cells.max()) < len(self.points):
            raise TriangleFileError("a triangle names a point that is not there")
        if not np.isfinite(self.points).all():
            raise TriangleFileError("a coordinate is not a number")


def read_triangles(path: str | Path) -> SurfaceTriangles:
    """The triangles of an STL, PLY, OBJ or 3MF file."""
    p = Path(path)
    kind = p.suffix.lower()
    if kind == ".stl":
        V, F = read_stl(p)
        return SurfaceTriangles(V, F, np.zeros(len(F), int), (p.stem,), None)
    if kind == ".ply":
        return _read_ply(p)
    if kind == ".obj":
        return _read_obj(p)
    if kind == ".3mf":
        return _read_3mf(p)
    raise TriangleFileError(f"{p.name}: .stl, .ply, .obj or .3mf")


def write_triangles(path: str | Path, points: Any, cells: Any, name: str = "part") -> Path:
    """An STL (binary, single precision) or a 3MF file (millimetres, with a name)."""
    p = Path(path)
    if p.suffix.lower() == ".stl":
        return write_stl(p, points, cells)
    if p.suffix.lower() == ".3mf":
        return write_3mf(p, {name: (points, cells)})
    raise TriangleFileError(f"{p.name}: .stl or .3mf here; .ply and .obj by toporlogy.post.export")


def _fans(faces: list[list[int]]) -> tuple[np.ndarray, np.ndarray]:
    cells = [(f[0], f[i], f[i + 1]) for f in faces for i in range(1, len(f) - 1)]
    own = [k for k, f in enumerate(faces) for _ in range(1, len(f) - 1)]
    return np.array(cells, np.int64).reshape(-1, 3), np.array(own, np.int64)


# ------------------------------------------------------------------------------------------------ PLY
_PLY = {"char": "i1", "int8": "i1", "uchar": "u1", "uint8": "u1", "short": "i2", "int16": "i2", "ushort": "u2",
        "uint16": "u2", "int": "i4", "int32": "i4", "uint": "u4", "uint32": "u4", "float": "f4", "float32": "f4",
        "double": "f8", "float64": "f8"}


@cite("turk_1994", note="header and the three encodings; layout from memory")
def _read_ply(path: Path) -> SurfaceTriangles:
    raw = path.read_bytes()
    end = raw.find(b"end_header")
    if not raw.startswith(b"ply") or end < 0:
        raise TriangleFileError(f"{path.name}: not a PLY file")
    at = raw.index(b"\n", end) + 1
    form = ""
    elements: list[tuple[str, int, list[Any]]] = []
    for line in raw[:end].decode("ascii", "replace").splitlines():
        w = line.split()
        if w[:1] == ["format"]:
            form = w[1]
        elif w[:1] == ["element"]:
            elements.append((w[1], int(w[2]), []))
        elif w[:1] == ["property"]:
            elements[-1][2].append((w[-1], w[2:4] if w[1] == "list" else w[1]))
    if form not in ("ascii", "binary_little_endian", "binary_big_endian"):
        raise TriangleFileError(f"{path.name}: format {form!r}")
    order = ">" if form.endswith("big_endian") else "<"
    words = raw[at:].split() if form == "ascii" else []
    points, faces, k = np.empty((0, 3)), [], 0
    for name, count, props in elements:
        lists = any(isinstance(t, list) for _, t in props)
        if form == "ascii":
            if not lists:
                A = np.array(words[k:k + count * len(props)], float).reshape(count, len(props))
                k += count * len(props)
                if name == "vertex":
                    points = A[:, [[q for q, _ in props].index(c) for c in "xyz"]]
                continue
            for _ in range(count):
                for q, t in props:
                    if isinstance(t, list):
                        n = int(words[k])
                        if name == "face" and q in ("vertex_indices", "vertex_index"):
                            faces.append([int(v) for v in words[k + 1:k + 1 + n]])
                        k += 1 + n
                    else:
                        k += 1
            continue
        if not lists:
            dt = np.dtype([(q, order + _PLY[str(t)]) for q, t in props])
            B = np.frombuffer(raw, dt, count, at)
            at += count * dt.itemsize
            if name == "vertex":
                points = np.stack([B[c].astype(float) for c in "xyz"], axis=1)
            continue
        at = _ply_lists(raw, at, count, props, order, faces if name == "face" else [])
    cells, _ = _fans(faces)
    return SurfaceTriangles(points, cells, np.zeros(len(cells), int), (path.stem,), None)


def _ply_lists(raw: bytes, at: int, count: int, props: list[Any], order: str, faces: list[list[int]]) -> int:
    if len(props) == 1 and count:                                       # only triangles: one array instead of a loop
        size, index = (np.dtype(order + _PLY[x]) for x in props[0][1])
        first = int(np.frombuffer(raw, size, 1, at)[0])
        dt = np.dtype([("n", size), ("i", index, (first,))])
        if at + count * dt.itemsize <= len(raw):
            B = np.frombuffer(raw, dt, count, at)
            if (B["n"] == first).all():
                faces += B["i"].astype(int).tolist()
                return at + count * dt.itemsize
    for _ in range(count):
        for q, t in props:
            if isinstance(t, list):
                n0, t0 = np.dtype(order + _PLY[t[0]]), np.dtype(order + _PLY[t[1]])
                n = int(np.frombuffer(raw, n0, 1, at)[0])
                at += n0.itemsize
                if q in ("vertex_indices", "vertex_index"):
                    faces.append(np.frombuffer(raw, t0, n, at).astype(int).tolist())
                at += n * t0.itemsize
            else:
                at += np.dtype(_PLY[str(t)]).itemsize
    return at


# ------------------------------------------------------------------------------------------------ OBJ
def _read_obj(path: Path) -> SurfaceTriangles:
    V: list[list[float]] = []
    faces: list[list[int]] = []
    names, own, now = [path.stem], [], 0
    for line in path.read_text(encoding="utf-8", errors="replace").replace("\\\n", " ").splitlines():
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        if w[0] == "v":
            V.append([float(x) for x in w[1:4]])
        elif w[0] == "f":
            i = [int(x.partition("/")[0]) for x in w[1:]]
            faces.append([k - 1 if k > 0 else len(V) + k for k in i])
            own.append(now)
        elif w[0] in ("o", "g"):
            name = " ".join(w[1:]) or path.stem
            if name not in names:
                names.append(name)
            now = names.index(name)
    cells, k = _fans(faces)
    group = np.array(own, int)[k] if len(cells) else np.zeros(0, int)
    used = sorted(set(group.tolist()))
    new = {g: i for i, g in enumerate(used)}
    return SurfaceTriangles(np.array(V, float).reshape(-1, 3), cells, np.array([new[g] for g in group.tolist()], int),
                            tuple(names[g] for g in used), None)


# ------------------------------------------------------------------------------------------------ 3MF
def _xml(z: zipfile.ZipFile, name: str) -> ElementTree.Element:
    info = z.getinfo(name)
    if info.file_size > MOST:
        raise TriangleFileError(f"{name} unpacks to {info.file_size} bytes")
    text = z.read(name)
    if b"<!DOCTYPE" in text[:4096] or b"<!ENTITY" in text:
        raise TriangleFileError(f"{name} declares entities; that is not read")
    return ElementTree.fromstring(text)                                          # noqa: S314 - no entities, see above


def _motion(text: str | None) -> np.ndarray:
    T = np.eye(4)
    if text:
        T[:3, :] = np.array(text.split(), float).reshape(4, 3).T               # rows of the transposed 4 × 3 matrix
    return T


@cite("3mf_core_2015", note="unit, objects, components, build items and their 4 × 3 matrices; from memory")
def _read_3mf(path: Path) -> SurfaceTriangles:
    with zipfile.ZipFile(path) as z:
        rels = _xml(z, "_rels/.rels")
        start = next((r.get("Target", "") for r in rels if r.get("Type", "").endswith("3dmodel")), "3D/3dmodel.model")
        root = _xml(z, start.lstrip("/"))
    unit = UNIT_MM.get(root.get("unit", "millimeter"))
    if unit is None:
        raise TriangleFileError(f"{path.name}: unit {root.get('unit')!r}")
    objects = {o.get("id"): o for o in root.iter(_CORE + "object")}
    X: list[np.ndarray] = []
    C: list[np.ndarray] = []
    G: list[np.ndarray] = []
    names: list[str] = []
    count = 0

    def put(key: str | None, T: np.ndarray, depth: int = 0) -> None:
        nonlocal count
        if key not in objects or depth > 32:
            raise TriangleFileError(f"{path.name}: object {key} does not exist, or it contains itself")
        o = objects[key]
        mesh, label = o.find(_CORE + "mesh"), o.get("name") or f"object {key}"
        if mesh is not None:
            P = np.array([[float(v.get(c, "nan")) for c in "xyz"] for v in mesh.iter(_CORE + "vertex")]).reshape(-1, 3)
            F = np.array([[int(t.get(c, "-1")) for c in ("v1", "v2", "v3")] for t in mesh.iter(_CORE + "triangle")],
                         np.int64).reshape(-1, 3)
            if len(F) and (F.min() < 0 or F.max() >= len(P)):
                raise TriangleFileError(f"{path.name}: a triangle of {label} names a point that is not there")
            if np.linalg.det(T[:3, :3]) < 0.0:
                F = F[:, ::-1]
            names.append(label)
            X.append((P @ T[:3, :3].T + T[:3, 3]) * unit)
            C.append(F + count)
            G.append(np.full(len(F), len(names) - 1))
            count += len(P)
        for c in o.iter(_CORE + "component"):
            put(c.get("objectid"), T @ _motion(c.get("transform")), depth + 1)
    for i in root.iter(_CORE + "item"):
        put(i.get("objectid"), _motion(i.get("transform")))
    if not X:
        raise TriangleFileError(f"{path.name}: nothing is built")
    return SurfaceTriangles(np.concatenate(X), np.concatenate(C), np.concatenate(G), tuple(names), "mm")


def write_3mf(path: str | Path, parts: dict[str, tuple[Any, Any]]) -> Path:
    """Closed surfaces with their names, in millimetres."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    L = ['<?xml version="1.0" encoding="UTF-8"?>', f'<model unit="millimeter" xml:lang="en-US" xmlns="{_CORE[1:-1]}">',
         "<resources>"]
    for k, (name, (V, F)) in enumerate(parts.items(), 1):
        label = re.sub(r"[<>&\"]", "_", name)
        L += [f'<object id="{k}" type="model" name="{label}"><mesh><vertices>',
              *[f'<vertex x="{x!r}" y="{y!r}" z="{z!r}"/>' for x, y, z in np.asarray(V, float).tolist()],
              "</vertices><triangles>",
              *[f'<triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in np.asarray(F, int).tolist()],
              "</triangles></mesh></object>"]
    L += ["</resources><build>", *[f'<item objectid="{k}"/>' for k in range(1, len(parts) + 1)], "</build></model>"]
    types = ('<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/'
             'content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.'
             'relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-'
             '3dmodel+xml"/></Types>')
    rels = ('<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/'
            'relationships"><Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/'
            '3dmanufacturing/2013/01/3dmodel"/></Relationships>')
    with zipfile.ZipFile(p, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", types)
        z.writestr("_rels/.rels", rels)
        z.writestr("3D/3dmodel.model", "\n".join(L))
    return p
