"""Meshes with fields for ParaView, and meshes for Code_Aster (``docs/foundations/prereg/GP_G9d_fields.md``).

    f = fields_of(model, solve_step(model, said, step=0), solve_step(model, said, step=1))
    write_fields("bracket.xdmf", f)            # with bracket.h5 beside it; also .vtu (one step) and .pvd (many)
    write_mail("bracket.mail", model)          # mesh and groups for Code_Aster

A :class:`FieldSeries` is one mesh with cells of any kinds and, for each step, values at its nodes and cells. A static
answer is one step; every mode is one, whose time is its frequency or its factor. Displacements and rotations are
vectors, stresses whole tensors of 3 × 3 in rows, so that no order of six numbers has to be known. Cells without a
value have NaN.

* ``.xdmf`` with ``.h5``: XDMF 3, the numbers in HDF5 with a unit and a meaning at every array (needs h5py), or in the
  XML itself (``data="xml"``). Every step points to the same mesh.
* ``.vtu``: one step, numbers as text to the last digit (:mod:`toporlogy.core.vtu`); ``.pvd``: a list of them.
* ``.mail``: the text format of Code_Aster by its manual U3.01.00, with the order of nodes of R3.01.01: names of nodes
  N1 …, of cells M1 …, groups up to 24 characters, lines up to 80. Sides that belong to a surface become cells of
  their own, which is how loads on them are given there. **Code_Aster is not at hand: no file was read by it.**
"""
from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.core.vtu import write_blocks_vtu
from toporlogy.exchange.bulk_data import nastran_order
from toporlogy.exchange.model import EngineeringModel
from toporlogy.exchange.solving import StepAnswer, ShapeOfNodes
from toporlogy.fem.mesh.cells import cell_kind, faces
from toporlogy.fem.mesh.files import vtk_block

__all__ = ["FieldSeries", "FieldStep", "fields_of", "write_fields", "write_mail", "xdmf_cells"]


@dataclass
class FieldStep:
    """``time``: a number that orders the steps; ``point``: {name: (n,) or (n, k)}; ``cell``: {name: {kind of cell:
    (m,) or (m, k)}}; ``units``: {name of a field: its unit}."""

    time: float = 0.0
    name: str = ""
    point: dict[str, np.ndarray] = field(default_factory=dict)
    cell: dict[str, dict[str, np.ndarray]] = field(default_factory=dict)
    units: dict[str, str] = field(default_factory=dict)


@dataclass
class FieldSeries:
    """``points`` (n, 3), ``cells`` {kind: (m, k)} rows of points in the order of this library, "V1" for single points;
    ``steps``; ``ids`` and ``cell_ids``: numbers of the nodes and cells in the model; ``meta``: anything as text."""

    points: np.ndarray
    cells: dict[str, np.ndarray]
    steps: list[FieldStep] = field(default_factory=list)
    ids: np.ndarray | None = None
    cell_ids: dict[str, np.ndarray] | None = None
    meta: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.points = np.asarray(self.points, float)
        self.cells = {k: np.asarray(c, np.int64) for k, c in self.cells.items() if len(c)}
        n = len(self.points)
        if self.points.shape != (n, 3) or not np.isfinite(self.points).all():
            raise ValueError(f"points: finite numbers (n, 3) are needed, got {self.points.shape}")
        if not self.cells:
            raise ValueError("no cells")
        for k, c in self.cells.items():
            if c.min() < 0 or c.max() >= n:
                raise ValueError(f"{k}: a cell with a point that is not there")
        if not self.steps:
            self.steps = [FieldStep()]
        for s in self.steps:
            for name, v in s.point.items():
                if len(v) != n:
                    raise ValueError(f"{name}: {n} rows are needed, got {len(v)}")
            for name, d in s.cell.items():
                for k, c in self.cells.items():
                    if k not in d or len(d[k]) != len(c):
                        raise ValueError(f"{name}: {len(c)} rows are needed for the cells {k}")

    @property
    def n_cells(self) -> int:
        return sum(len(c) for c in self.cells.values())


def _tensor(s: np.ndarray) -> np.ndarray:
    """(m, 9) from (m, 6) xx yy zz yz xz xy."""
    return np.asarray(s[:, [0, 5, 4, 5, 1, 3, 4, 3, 2]])


def fields_of(m: EngineeringModel, *answers: StepAnswer) -> FieldSeries:
    """The mesh of a model with the displacements, rotations, reactions and stresses of answers to its steps."""
    cells: dict[str, list[np.ndarray]] = {}
    ids: dict[str, list[np.ndarray]] = {}
    for b in m.blocks:
        cells.setdefault(b.kind, []).append(m.rows(b.nodes))
        ids.setdefault(b.kind, []).append(b.ids)
    C, E = ({k: np.concatenate(v) for k, v in d.items()} for d in (cells, ids))
    u = m.units
    steps: list[FieldStep] = []

    def moved(s: ShapeOfNodes, names: tuple[str, str]) -> dict[str, np.ndarray]:
        v = s.at(m.nodes.ids)
        return {names[0]: v[:, :3], **({names[1]: v[:, 3:]} if v[:, 3:].any() else {})}
    for a in answers:
        if a.kind == "static":
            assert a.shape is not None
            q = FieldStep(float(len(steps)), a.step or "static", moved(a.shape, ("displacement", "rotation")))
            if a.reactions is not None:
                q.point |= moved(a.reactions, ("force", "moment"))
            if a.stress:
                none = np.full(6, np.nan)
                q.cell["stress"] = {k: _tensor(np.array([a.stress.get(int(e), none) for e in v])) for k, v in E.items()}
            q.units = {"displacement": u.length, "rotation": "1", "force": u.force,
                       "moment": f"{u.force} {u.length}".strip(),
                       "stress": f"{u.force}/{u.length}^2" if u.force and u.length else ""}
            steps.append(q)
            continue
        values = a.frequencies if a.kind == "modes" else a.factors
        for i, (v, s) in enumerate(zip(values.tolist(), a.modes, strict=False), 1):
            word = f"{v:.6g} Hz" if a.kind == "modes" else f"factor {v:.6g}"
            steps.append(FieldStep(v, f"{a.step} {i}: {word}".strip(), moved(s, ("displacement", "rotation"))))
    if [q.time for q in steps] != sorted({q.time for q in steps}):
        for i, q in enumerate(steps):                                            # times that do not grow are no times
            q.time = float(i)
    return FieldSeries(m.nodes.points, C, steps, m.nodes.ids, E, {"model": m.name, "units": {
        k: getattr(u, k) for k in ("length", "force", "mass", "time")}, "fingerprint": m.fingerprint()})


# ------------------------------------------------------------------------------------------------ ParaView
_XDMF = {"V1": 1, "L2": 2, "T3": 4, "Q4": 5, "T4": 6, "P5": 7, "W6": 8, "H8": 9, "L3": 34, "Q9": 35, "T6": 36, "Q8": 37,
         "T10": 38, "P13": 39, "P14": 39, "W15": 40, "W18": 41, "H20": 48, "H27": 50}
"""Numbers of the cells in a mixed topology of XDMF; points and lines are followed by how many nodes they have."""
_XDMF_NAMES = {"V1": "Polyvertex", "L2": "Polyline", "T3": "Triangle", "Q4": "Quadrilateral", "T4": "Tetrahedron",
               "P5": "Pyramid", "W6": "Wedge", "H8": "Hexahedron", "L3": "Edge_3", "Q9": "Quadrilateral_9",
               "T6": "Triangle_6",
               "Q8": "Quadrilateral_8", "T10": "Tetrahedron_10", "P13": "Pyramid_13", "P14": "Pyramid_13",
               "W15": "Wedge_15",
               "W18": "Wedge_18", "H20": "Hexahedron_20", "H27": "Hexahedron_27"}


def _vtk(kind: str, c: np.ndarray) -> tuple[int, np.ndarray]:
    return (1, c) if kind == "V1" else vtk_block(kind, c)


def write_fields(path: str | Path, f: FieldSeries, data: str = "hdf") -> list[Path]:
    """The files that were written: ``.xdmf`` (``data``: hdf, with an ``.h5`` beside it, or xml), ``.vtu``, ``.pvd``."""
    p = Path(path)
    if p.suffix == ".vtu":
        if len(f.steps) != 1:
            raise ValueError(f"a .vtu file holds one step, there are {len(f.steps)}; take .pvd or .xdmf")
        return [_one_vtu(p, f, f.steps[0])]
    if p.suffix == ".pvd":
        root = ET.Element("VTKFile", {"type": "Collection", "version": "0.1", "byte_order": "LittleEndian"})
        list_ = ET.SubElement(root, "Collection")
        out = []
        for i, s in enumerate(f.steps):
            q = p.with_name(f"{p.stem}_{i:04d}.vtu")
            out.append(_one_vtu(q, f, s))
            ET.SubElement(list_, "DataSet", {"timestep": repr(float(s.time)), "part": "0", "file": q.name,
                                             "name": s.name})
        ET.ElementTree(root).write(p, encoding="utf-8", xml_declaration=True)
        return [p, *out]
    if p.suffix not in (".xdmf", ".xmf"):
        raise ValueError(f"{p.name}: .xdmf, .vtu or .pvd")
    if data not in ("hdf", "xml"):
        raise ValueError(f"data: hdf or xml, got {data!r}")
    return _xdmf(p, f, data)


def _one_vtu(p: Path, f: FieldSeries, s: FieldStep) -> Path:
    blocks = [_vtk(k, c) for k, c in f.cells.items()]
    point, cell = dict(s.point), {n: np.concatenate([d[k] for k in f.cells]) for n, d in s.cell.items()}
    if f.ids is not None:
        point["node"] = f.ids
    if f.cell_ids is not None:
        cell["element"] = np.concatenate([f.cell_ids[k] for k in f.cells])
    write_blocks_vtu(p, f.points, blocks, point, cell, {**f.meta, "step": s.name, "units of the fields": s.units})
    return p


def xdmf_cells(cells: Mapping[str, np.ndarray]) -> tuple[dict[str, str], np.ndarray]:
    """What the element Topology of XDMF says of these cells, and their nodes in the order of VTK: rows for one kind,
    all in one row behind the number of their kind for several."""
    if not set(cells) <= set(_XDMF):
        raise ValueError(f"cells of the kind {', '.join(sorted(set(cells) - set(_XDMF)))} are not known to XDMF")
    if len(cells) == 1:
        kind, own = next(iter(cells.items()))
        top = _vtk(kind, own)[1]
        line = {"NodesPerElement": str(top.shape[1])} if kind in ("V1", "L2") else {}
        return {"TopologyType": _XDMF_NAMES[kind], **line}, top
    return {"TopologyType": "Mixed"}, np.concatenate([np.column_stack([np.full(len(c), _XDMF[k]), *(
        [np.full(len(c), c.shape[1])] if k in ("V1", "L2") else []), _vtk(k, c)[1]]).ravel() for k, c in cells.items()])


def _xdmf(p: Path, f: FieldSeries, data: str) -> list[Path]:
    head, top = xdmf_cells(f.cells)
    store = p.with_suffix(".h5")
    file: Any = None
    if data == "hdf":
        try:
            import h5py
        except ImportError:
            raise ImportError("h5py is needed for .xdmf with .h5: pip install h5py, or write_fields(…, data=\"xml\")"
                              ) from None
        file = h5py.File(store, "w")
        file.attrs["made by"] = "toporlogy"
        file.attrs["meta"] = json.dumps(f.meta, ensure_ascii=False, sort_keys=True)

    def put(parent: ET.Element, name: str, a: np.ndarray, unit: str = "", meaning: str = "") -> None:
        whole = a.dtype.kind in "iu"
        a = a.astype(np.int64 if whole else np.float64)
        item = ET.SubElement(parent, "DataItem", {
            "NumberType": "Int" if whole else "Float", "Precision": "8", "Dimensions": " ".join(map(str, a.shape)),
            "Format": "HDF" if file is not None else "XML"})
        if file is None:
            item.text = " ".join(map(repr, a.ravel().tolist()))
            return
        if name not in file:
            d = file.create_dataset(name, data=a, **({"compression": "gzip", "shuffle": True} if a.size > 1000 else {}))
            d.attrs["unit"], d.attrs["meaning"] = unit, meaning
        item.text = f"{store.name}:/{name}"
    try:
        root = ET.Element("Xdmf", {"Version": "3.0"})
        home = ET.SubElement(root, "Domain")
        if len(f.steps) > 1:
            home = ET.SubElement(home, "Grid", {"Name": "steps", "GridType": "Collection",
                                                "CollectionType": "Temporal"})
        length = str(f.meta.get("units", {}).get("length", "")) if isinstance(f.meta.get("units"), dict) else ""
        for i, s in enumerate(f.steps):
            grid = ET.SubElement(home, "Grid", {"Name": s.name or f"step {i}", "GridType": "Uniform"})
            if len(f.steps) > 1:                                            # a grid alone has no time for some readers
                ET.SubElement(grid, "Time", {"Value": repr(float(s.time))})
            t = ET.SubElement(grid, "Topology", {**head, "NumberOfElements": str(f.n_cells)})
            put(t, "mesh/cells", top, "",
                "nodes of every cell in the order of VTK; in a mixed mesh behind the number of its "
                "kind in XDMF and, for points and lines, how many they are")
            put(ET.SubElement(grid, "Geometry", {"GeometryType": "XYZ"}), "mesh/points", f.points, length, "places")
            both = [("Node", n, np.asarray(v)) for n, v in s.point.items()] + [
                ("Cell", n, np.concatenate([d[k] for k in f.cells])) for n, d in s.cell.items()]
            both += [("Node", "node", f.ids)] if f.ids is not None else []
            if f.cell_ids is not None:
                both.append(("Cell", "element", np.concatenate([f.cell_ids[k] for k in f.cells])))
            for at, n, v in both:
                k = 1 if v.ndim == 1 else v.shape[1]
                kind = {1: "Scalar", 3: "Vector", 9: "Tensor"}.get(k, "Matrix")
                a = ET.SubElement(grid, "Attribute", {"Name": n, "AttributeType": kind, "Center": at})
                folder = f"steps/{i:05d}/{'point' if at == 'Node' else 'cell'}"
                place = f"mesh/{n}" if n in ("node", "element") else f"{folder}/{re.sub(r'[/.]', '_', n)}"
                put(a, place, v, s.units.get(n, ""), s.name)
        ET.indent(root)
        ET.ElementTree(root).write(p, encoding="utf-8", xml_declaration=True)
    finally:
        if file is not None:
            file.close()
    return [p] if data == "xml" else [p, store]


# ------------------------------------------------------------------------------------------------ Code_Aster
_ASTER = {"V1": "POI1", "L2": "SEG2", "L3": "SEG3", "T3": "TRIA3", "T6": "TRIA6", "Q4": "QUAD4", "Q8": "QUAD8",
          "Q9": "QUAD9",
          "T4": "TETRA4", "T10": "TETRA10", "W6": "PENTA6", "W15": "PENTA15", "H8": "HEXA8", "H20": "HEXA20",
          "P5": "PYRAM5",
          "P13": "PYRAM13"}


def write_mail(path: str | Path, m: EngineeringModel) -> dict[str, str]:
    """Mesh, sets and surfaces of a model for Code_Aster; {name in the model: name of its group}. Its materials,
    loads and steps belong into a command file, which is not written."""
    ids = {int(k): f"N{i}" for i, k in enumerate(m.nodes.ids.tolist(), 1)}
    names: dict[str, str] = {}

    def group(name: str) -> str:
        t = re.sub(r"[^A-Za-z0-9_]", "_", name)[:24] or "_"
        i = 2
        while t in names.values():
            t, i = f"{t[:24 - len(str(i)) - 1]}_{i}", i + 1
        names[name] = t
        return t

    def rows(head: str, words: Sequence[str]) -> list[str]:
        out, row = [], head
        for w in words:
            if len(row) + len(w) + 1 > 80:
                out.append(row)
                row = " "
            row += f" {w}"
        return [*out, row]
    out = ["TITRE", " " + (re.sub(r"[^\x20-\x7e]", "?", m.name).replace("%", " ") or "model")[:78], "FINSF", "COOR_3D"]
    out += [f" {ids[k]} {x!r} {y!r} {z!r}" for k, (x, y, z) in zip(m.nodes.ids.tolist(), m.nodes.points.tolist(),
                                                                  strict=True)]
    out.append("FINSF")
    cell: dict[int, str] = {}
    count = 0
    kinds: dict[int, tuple[str, list[int]]] = {}
    for b in m.blocks:
        if b.kind not in _ASTER:
            raise ValueError(f"cells of the kind {b.kind} are not written for Code_Aster")
        out.append(_ASTER[b.kind])
        turn = nastran_order(b.kind).tolist() if b.kind not in ("V1", "L2", "L3", "Q9") else range(b.nodes.shape[1])
        for e, n in zip(b.ids.tolist(), b.nodes.tolist(), strict=True):
            count += 1
            cell[e] = f"M{count}"
            kinds[e] = (b.kind, n)
            c = [0] * len(n)
            for own, there in enumerate(turn):
                c[there] = n[own]
            out += rows(f" M{count}", [ids[v] for v in c])
        out.append("FINSF")
    sets: list[tuple[str, str, list[str]]] = [("GROUP_MA", n, [cell[e] for e in v.tolist()])
                                             for n, v in m.element_sets.items() if len(v)]
    sets += [("GROUP_NO", n, [ids[k] for k in v.tolist()]) for n, v in m.node_sets.items() if len(v)]
    for name, s in m.surfaces.items():
        if len(s.nodes):
            sets.append(("GROUP_NO", name, [ids[k] for k in s.nodes.tolist()]))
        skin: dict[str, list[list[int]]] = {}
        for e, side in zip(s.elements.tolist(), s.sides.tolist(), strict=True):
            kind, nodes = kinds[e]
            if cell_kind(kind).dim != 3:
                raise ValueError(f"{name}: sides of shells and plane parts are not written")
            k, local = faces(kind)[side]
            skin.setdefault(k, []).append([nodes[j] for j in local])
        mine: list[str] = []
        for k, some in skin.items():
            out.append(_ASTER[k])
            for corners in some:
                count += 1
                mine.append(f"M{count}")
                out += rows(f" M{count}", [ids[v] for v in corners])
            out.append("FINSF")
        if mine:
            sets.append(("GROUP_MA", name, mine))
    for word, name, members in sets:
        out += [f"{word} NOM={group(name)}", *rows(" ", members), "FINSF"]
    if count >= 10 ** 7 or len(ids) >= 10 ** 7:
        raise ValueError("names of nodes and cells have eight characters: fewer than ten million are needed")
    Path(path).write_text("\n".join([*out, "FIN", ""]), encoding="ascii")
    return names
