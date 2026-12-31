"""Meshes from files and to files: gmsh ``.msh`` (ASCII 2.2 and 4.1), Abaqus / CalculiX ``.inp``, ``.vtu`` to look at.

What a file holds becomes a :class:`~toporlogy.fem.mesh.mesh.Mesh`:

* the cells of the highest dimension; they must be of one element type;
* **named regions** (physical groups, element sets) as ``cell_tags`` with ``mesh.regions[name] = tag``;
* **named parts of the boundary** (physical groups of lower dimension, surfaces) as facet sets: every line or triangle
  of the group is found again as a facet of a cell, so that a pressure knows its outward side. The nodes of the facets
  are a node set of the same name. A gmsh file without physical groups gives ``curve_3``, ``surface_7``;
* node sets as node sets.

A plane mesh has all nodes at one z, which is dropped. Nodes that no cell uses are left out; :class:`MeshFile` keeps
the numbers of the file, so that a result can be traced back. Cells that are numbered left-handed are turned, and the
number of them is noted. Refused with the reason, never repaired in silence: mixed cell types, elements that the
library does not have (8-node quadrilaterals, 20-node bricks, prisms, shells), binary files, a facet of a group that
belongs to no cell, a node that an element names and the file does not hold.

:func:`read_blocks` and :func:`write_blocks` do the same for a :class:`~toporlogy.fem.mesh.blocks.BlockMesh`, which
takes all of gmsh's cells of the first and second degree together, also lines and surfaces in space.

Coordinates are written with all digits: writing and reading gives the same numbers, bit for bit.
"""
from __future__ import annotations

import re
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.fem.mesh.blocks import BlockMesh, Facets
from toporlogy.fem.mesh.cells import cell_kind
from toporlogy.fem.mesh.mesh import Mesh, unbubbled
from toporlogy.fem.mesh.reference import ELEMENTS, get

__all__ = ["MeshFile", "MeshFileError", "read_blocks", "read_mesh", "read_mesh_file", "side_numbers", "vtk_block",
           "vtk_cells",
           "write_blocks", "inp_words", "write_mesh"]


class MeshFileError(ValueError):
    """The file cannot be read as one mesh of this library; the message says why and what to change."""

    code = "mesh_file"


@dataclass(frozen=True)
class MeshFile:
    """``mesh`` with the numbers that its nodes (n_nodes,) and cells (n_cells,) have in the file, and ``notes`` on what
    was changed or left out."""

    mesh: Mesh
    node_numbers: np.ndarray
    cell_numbers: np.ndarray
    notes: tuple[str, ...]


# gmsh type → (element, dimension, nodes, name)
_GMSH: dict[int, tuple[str, int, int, str]] = {
    1: ("L2", 1, 2, "2-node line"), 2: ("T3", 2, 3, "3-node triangle"), 3: ("Q4", 2, 4, "4-node quadrilateral"),
    4: ("T4", 3, 4, "4-node tetrahedron"), 5: ("H8", 3, 8, "8-node hexahedron"), 6: ("W6", 3, 6, "6-node prism"),
    7: ("P5", 3, 5, "5-node pyramid"), 8: ("L3", 1, 3, "3-node line"), 9: ("T6", 2, 6, "6-node triangle"),
    10: ("Q9", 2, 9, "9-node quadrilateral"), 11: ("T10", 3, 10, "10-node tetrahedron"),
    12: ("H27", 3, 27, "27-node hexahedron"), 13: ("W18", 3, 18, "18-node prism"),
    14: ("P14", 3, 14, "14-node pyramid"),
    15: ("point", 0, 1, "point"), 16: ("Q8", 2, 8, "8-node quadrilateral"), 17: ("H20", 3, 20, "20-node hexahedron"),
    18: ("W15", 3, 15, "15-node prism"), 19: ("P13", 3, 13, "13-node pyramid")}
_GMSH_CODE = {v[0]: k for k, v in _GMSH.items()}

_ABAQUS: dict[str, str] = {
    **dict.fromkeys(("CPS3", "CPE3", "CAX3", "DC2D3", "DCAX3"), "T3"),
    **dict.fromkeys(("CPS4", "CPS4R", "CPS4I", "CPE4", "CPE4R", "CPE4I", "CPE4H", "CAX4", "CAX4R", "DC2D4", "DCAX4"),
                    "Q4"),
    **dict.fromkeys(("CPS6", "CPS6M", "CPE6", "CPE6M", "CAX6", "CAX6M", "DC2D6", "DCAX6"), "T6"),
    **dict.fromkeys(("C3D4", "C3D4H", "DC3D4"), "T4"),
    **dict.fromkeys(("C3D8", "C3D8R", "C3D8I", "C3D8H", "DC3D8"), "H8"),
    **dict.fromkeys(("C3D10", "C3D10M", "C3D10H", "C3D10HS", "C3D10I", "DC3D10"), "T10")}
_ABAQUS_CODE = {"T3": "CPS3", "Q4": "CPS4", "T6": "CPS6", "T4": "C3D4", "H8": "C3D8", "T10": "C3D10"}
_SHELL = re.compile(r"^(S[34]R?5?|S8R5?|STRI|M3D|SC\d)")
# vertices of the sides S1, S2, … of an Abaqus element
_SIDES = {"tri": ((0, 1), (1, 2), (2, 0)), "quad": ((0, 1), (1, 2), (2, 3), (3, 0)),
          "tet": ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0)),
          "hex": ((0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0))}
_VTK = {"T3": 5, "Q4": 9, "T4": 10, "H8": 12, "T6": 22, "T10": 24, "Q9": 28, "L2": 3, "L3": 21, "Q8": 23, "W6": 13,
        "W15": 26, "W18": 32, "P5": 14, "P13": 27, "H20": 25, "H27": 29}
# order of VTK for the cells whose edges and faces it counts in another way than gmsh
_VTK_ORDER = {"H20": [*range(8), 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15],
              "H27": [*range(8), 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15, 22, 23, 21, 24, 20, 25, 26],
              "W15": [0, 1, 2, 3, 4, 5, 6, 9, 7, 12, 14, 13, 8, 10, 11],
              "W18": [0, 1, 2, 3, 4, 5, 6, 9, 7, 12, 14, 13, 8, 10, 11, 15, 17, 16],
              "P13": [0, 1, 2, 3, 4, 5, 8, 10, 6, 7, 9, 11, 12]}
_SWAP = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]            # T10: gmsh and this library against Abaqus and VTK
# exchange of two vertices turns a cell over; the other nodes follow
_TURN = {"T3": [0, 2, 1], "T6": [0, 2, 1, 5, 4, 3], "Q4": [0, 3, 2, 1], "Q9": [0, 3, 2, 1, 7, 6, 5, 4, 8],
         "T4": [0, 2, 1, 3], "T10": [0, 2, 1, 3, 6, 5, 4, 7, 9, 8], "H8": [0, 3, 2, 1, 4, 7, 6, 5]}


@dataclass
class _Raw:
    """What a file says, in its own numbers."""

    nodes: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))
    X: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    # (element, cell numbers (m,), connectivity (m, k), names of the groups)
    blocks: list[tuple[str, np.ndarray, np.ndarray, tuple[str, ...]]] = field(default_factory=list)
    node_sets: dict[str, np.ndarray] = field(default_factory=dict)
    sides: dict[str, list[tuple[np.ndarray, int]]] = field(default_factory=dict)          # name → (cells, side)
    notes: list[str] = field(default_factory=list)


def read_mesh(path: str | Path, scale: float = 1.0) -> Mesh:
    """The mesh of a ``.msh`` or ``.inp`` file, coordinates times ``scale`` (module notes)."""
    return read_mesh_file(path, scale).mesh


def read_mesh_file(path: str | Path, scale: float = 1.0) -> MeshFile:
    """As :func:`read_mesh`, with the numbers of the file and notes."""
    p = Path(path)
    readers: dict[str, Callable[[str], _Raw]] = {".msh": _read_msh, ".inp": _read_inp}
    if p.suffix.lower() not in readers:
        raise MeshFileError(f"{p.name}: only .msh (gmsh) and .inp (Abaqus, CalculiX) are read")
    if not (np.isfinite(scale) and scale > 0.0):
        raise ValueError(f"scale must be a positive number, got {scale!r}")
    data = p.read_bytes()
    if b"\x00" in data[:4096]:
        raise MeshFileError(f"{p.name} is a binary file; save it as ASCII (gmsh: Mesh.Binary = 0)")
    try:
        return _assemble(readers[p.suffix.lower()](data.decode("utf-8", errors="replace")), scale)
    except MeshFileError as e:
        raise MeshFileError(f"{p.name}: {e}") from None


# ------------------------------------------------------------------------------------------------ from raw to a mesh
def _assemble(raw: _Raw, scale: float) -> MeshFile:
    for kind, ids, _, _ in raw.blocks:
        if kind not in ELEMENTS and kind != "point":
            what = _GMSH[_GMSH_CODE[kind]][3]
            raise MeshFileError(f"{len(ids)} {what}(s): the library has no such element; it takes 3- and 6-node "
                                "triangles, 4- and 9-node quadrilaterals, 4- and 10-node tetrahedra and 8-node "
                                "hexahedra (a part on several kinds of cells: read_blocks)")
    dims = [0 if b[0] == "point" else get(b[0]).dim for b in raw.blocks]
    dim = max(dims, default=0)
    if dim < 2:
        raise MeshFileError("no triangle, quadrilateral, tetrahedron or hexahedron in the file")
    kinds: dict[str, int] = {}
    for b, d in zip(raw.blocks, dims, strict=True):
        if d == dim:
            kinds[b[0]] = kinds.get(b[0], 0) + len(b[2])
    if len(kinds) > 1:
        raise MeshFileError("cells of several types (" + ", ".join(f"{n} {k}" for k, n in sorted(kinds.items()))
                            + "); this library takes one type per mesh")
    element = next(iter(kinds))
    notes = list(raw.notes)
    order = np.argsort(raw.nodes, kind="stable")
    ordered = raw.nodes[order]
    if (np.diff(ordered) == 0).any():
        raise MeshFileError("a node number is used twice")

    def index(numbers: np.ndarray) -> np.ndarray:
        """Row of ``raw.X`` for node numbers of the file."""
        at = np.searchsorted(ordered, numbers)
        bad = (at >= len(order)) | (ordered[np.minimum(at, len(order) - 1)] != numbers)
        if bad.any():
            raise MeshFileError(f"an element or a set names node {int(np.asarray(numbers)[bad].flat[0])}, which the "
                                "file does not hold")
        return np.asarray(order[at])

    top = [b for b, d in zip(raw.blocks, dims, strict=True) if d == dim]
    conn = index(np.concatenate([b[2] for b in top]))
    numbers = np.concatenate([b[1] for b in top])
    used = np.unique(conn)
    X = raw.X[used] * scale
    if dim == 2:
        spread, size = np.ptp(X[:, 2]), float(np.ptp(X[:, :2], axis=0).max())
        if spread > 1e-9 * size:
            raise MeshFileError("a surface mesh in space (a shell); a plane mesh has all nodes at one z")
        X = X[:, :2]
    if len(used) < len(raw.nodes):
        notes.append(f"{len(raw.nodes) - len(used)} node(s) that no cell uses were left out")
    new = np.full(len(raw.nodes), -1, np.int64)
    new[used] = np.arange(len(used))
    cells = new[conn]
    turned = _left_handed(element, X, cells)
    if turned.any():
        cells[turned] = cells[turned][:, _TURN[element]]
        notes.append(f"{int(turned.sum())} cell(s) were numbered left-handed and turned")
    tags, regions = _regions(top, notes)
    mesh = Mesh(X, cells, element, cell_tags=tags, regions=regions)
    for name, facets in _facets(raw, mesh, dim, dims, index, new, numbers, turned).items():
        mesh.facet_sets[name] = facets
        mesh.node_sets[name] = np.unique(mesh.facet_nodes(facets))
    for name, nodes in raw.node_sets.items():
        rows = new[index(np.unique(nodes))]
        if (rows < 0).any():
            notes.append(f"node set {name!r}: {int((rows < 0).sum())} node(s) without a cell were left out")
        rows = rows[rows >= 0]
        if len(rows):
            mesh.node_sets[name] = np.union1d(mesh.node_sets.get(name, np.zeros(0, np.int64)), rows)
    return MeshFile(mesh, raw.nodes[used], numbers, tuple(notes))


def read_blocks(path: str | Path, scale: float = 1.0) -> tuple[BlockMesh, tuple[str, ...]]:
    """All cells of a ``.msh`` file, and notes. Lines and surfaces that are edges or faces of the solid cells become the
    facet sets of their groups; the others are cells of their own, with the group as region (beams and shells beside
    solids). Cells that are numbered left-handed are turned and counted in the notes."""
    p = Path(path)
    if p.suffix.lower() != ".msh":
        raise MeshFileError(f"{p.name}: only .msh files are read into blocks")
    data = p.read_bytes()
    if b"\x00" in data[:4096]:
        raise MeshFileError(f"{p.name} is a binary file; save it as ASCII (gmsh: Mesh.Binary = 0)")
    raw = _read_msh(data.decode("utf-8", errors="replace"))
    order = np.argsort(raw.nodes, kind="stable")
    if (np.diff(raw.nodes[order]) == 0).any():
        raise MeshFileError(f"{p.name}: a node number is used twice")

    def index(n: np.ndarray) -> np.ndarray:
        at = np.minimum(np.searchsorted(raw.nodes[order], n), len(order) - 1)
        if (raw.nodes[order[at]] != n).any():
            raise MeshFileError(f"{p.name}: an element names a node that the file does not hold")
        return np.asarray(order[at])
    blocks = [(k, index(c), g) for k, _, c, g in raw.blocks]
    X, notes = raw.X * scale, list(raw.notes)
    top: dict[str, list[tuple[np.ndarray, tuple[str, ...]]]] = {}
    rest = []
    for k, c, g in blocks:
        if cell_kind(k).dim == 3:
            e = cell_kind(k)
            v = X[c]
            m = e.nodes[:e.n_vertices].mean(axis=0)[None]
            bad = np.linalg.det(np.einsum("eni,qnj->eqij", v, e.grad(m)))[:, 0] < 0.0
            if bad.any():
                c = c.copy()
                c[bad] = c[bad][:, _turned(k)]
                notes.append(f"{int(bad.sum())} {k} cell(s) were numbered left-handed and turned")
            top.setdefault(k, []).append((c, g))
        else:
            rest.append((k, c, g))
    regions: dict[str, int] = {}
    facets: dict[str, Facets] = {}
    probe = BlockMesh(X, {k: np.concatenate([c for c, _ in v]) for k, v in top.items()}) if top else None
    for k, c, g in rest:
        if probe is not None and cell_kind(k).dim == 2 and g:
            found, missing = probe.facets_with(c[:, :cell_kind(k).n_vertices])
            if not missing.any():
                for name in g:
                    old = facets.setdefault(name, {})
                    for kind, f in found.items():
                        old[kind] = np.unique(np.concatenate([old[kind], f]), axis=0) if kind in old else f
                continue
            if not missing.all():
                notes.append(f"{int(missing.sum())} of {len(c)} cells of {', '.join(g)} are no faces of solid cells; "
                             "all of them are kept as cells")
        top.setdefault(k, []).append((c, g))
    cells, tags = {}, {}
    for k, parts in top.items():
        cells[k] = np.concatenate([c for c, _ in parts])
        for _, g in parts:
            if len(g) > 1:
                raise MeshFileError(f"{p.name}: cells in several regions at once: {', '.join(g)}")
        tags[k] = np.concatenate([np.full(len(c), regions.setdefault(g[0], len(regions) + 1) if g else 0)
                                  for c, g in parts])
    if not cells:
        raise MeshFileError(f"{p.name}: no cells")
    used = np.unique(np.concatenate([c.ravel() for c in cells.values()]))
    new = np.full(len(X), -1)
    new[used] = np.arange(len(used))
    if len(used) < len(X):
        notes.append(f"{len(X) - len(used)} node(s) that no cell uses were left out")
    sets = {n: new[index(np.unique(v))] for n, v in raw.node_sets.items()}
    return BlockMesh(X[used], {k: new[c] for k, c in cells.items()}, tags, regions, facets,
                     {n: v[v >= 0] for n, v in sets.items()}), tuple(notes)


def _turned(kind: str) -> list[int]:
    """Order of the nodes of a solid cell seen in a mirror."""
    e = cell_kind(kind)
    M = {"tet": [[0, 1, 0], [1, 0, 0], [0, 0, 1]], "wedge": [[0, 1, 0], [1, 0, 0], [0, 0, 1]]}.get(
        e.cell, [[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    Y = e.nodes @ np.array(M, float)
    return [int(np.linalg.norm(e.nodes - y, axis=1).argmin()) for y in Y]


def _left_handed(element: str, X: np.ndarray, cells: np.ndarray) -> np.ndarray:
    ref = get(element)
    v = X[cells[:, :ref.n_vertices]]
    if ref.cell in ("tri", "quad"):
        a, b = v[:, 1] - v[:, 0], v[:, -1] - v[:, 0]
        if ref.cell == "quad":
            a, b = v[:, 2] - v[:, 0], v[:, 3] - v[:, 1]                                       # diagonals
        return np.asarray(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] < 0.0)
    if ref.cell == "tet":
        return np.asarray(np.linalg.det(v[:, 1:] - v[:, :1]) < 0.0)
    bottom, top = v[:, :4].mean(axis=1), v[:, 4:].mean(axis=1)
    return np.asarray(np.einsum("ei,ei->e", np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 1]), top - bottom) < 0.0)


def _regions(top: list[tuple[str, np.ndarray, np.ndarray, tuple[str, ...]]], notes: list[str]
             ) -> tuple[np.ndarray, dict[str, int]]:
    regions: dict[str, int] = {}
    tags = []
    for _, _, conn, groups in top:
        if len(groups) > 1:
            raise MeshFileError(f"cells in several regions at once: {', '.join(groups)}")
        tag = 0
        if groups:
            tag = regions.setdefault(groups[0], len(regions) + 1)
        tags.append(np.full(len(conn), tag, np.int64))
    out = np.concatenate(tags)
    if regions and (out == 0).any():
        notes.append(f"{int((out == 0).sum())} cell(s) belong to no named region (tag 0)")
    return out, regions


def _facets(raw: _Raw, mesh: Mesh, dim: int, dims: list[int], index: Any, new: np.ndarray, numbers: np.ndarray,
            turned: np.ndarray) -> dict[str, np.ndarray]:
    """Facet sets from the elements one dimension lower and from the sides of cells."""
    out: dict[str, list[np.ndarray]] = {}
    pairs, keys = mesh._all_facets()
    nv = keys.shape[1]
    base = mesh.n_nodes + 1
    short = base ** nv < 2 ** 62                                                   # the nodes of a facet as one number
    code = keys @ base ** np.arange(nv) if short else np.zeros(0, np.int64)
    order = np.argsort(code, kind="stable") if short else np.arange(len(keys))
    ordered = code[order] if short else code
    table = {} if short else {tuple(r): i for i, r in reversed(list(enumerate(keys.tolist())))}

    def find(k: np.ndarray, name: str) -> np.ndarray:
        k = np.sort(k, axis=1)
        if short:
            want = k @ base ** np.arange(nv)
            at = np.minimum(np.searchsorted(ordered, want), len(code) - 1)
            hit = (ordered[at] == want) & (k >= 0).all(axis=1)
        else:
            at = np.array([table.get(tuple(r), -1) for r in k.tolist()])
            hit = at >= 0
        if not hit.all():
            raise MeshFileError(f"{int((~hit).sum())} facet(s) of the group {name!r} are not a facet of any cell")
        return np.asarray(pairs[order[at]])
    for (_, _, conn, groups), d in zip(raw.blocks, dims, strict=True):
        if d == dim - 1:
            for name in groups:
                out.setdefault(name, []).append(find(new[index(conn[:, :nv])], name))
    if raw.sides:
        cell_of = np.argsort(numbers, kind="stable")
        side_vertices = _SIDES[mesh.ref.cell]
        back = np.array(_TURN[mesh.element])[:mesh.ref.n_vertices]           # position of the file's vertex, if turned
        for name, entries in raw.sides.items():
            for which, side in entries:
                at = np.searchsorted(numbers[cell_of], which)
                if (at >= len(numbers)).any() or (numbers[cell_of[np.minimum(at, len(numbers) - 1)]] != which).any():
                    raise MeshFileError(f"the surface {name!r} names an element that is not a cell of the mesh")
                if not 1 <= side <= len(side_vertices):
                    raise MeshFileError(f"the surface {name!r} names side S{side}")
                c = cell_of[at]
                loc = np.array(side_vertices[side - 1])
                k = np.where(turned[c][:, None], mesh.cells[c][:, np.argsort(back)[loc]], mesh.cells[c][:, loc])
                out.setdefault(name, []).append(find(k, name))
    return {k: np.unique(np.concatenate(v), axis=0) for k, v in out.items()}


# ------------------------------------------------------------------------------------------------ gmsh
def _numbers(lines: list[str], kind: type = float) -> np.ndarray:
    return np.array(" ".join(lines).split(), dtype=kind)


def _read_msh(text: str) -> _Raw:
    lines = text.splitlines()
    at: dict[str, tuple[int, int]] = {}
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("$End"):
            name = s[4:]
            if name in at:
                at[name] = (at[name][0], i)
        elif s.startswith("$") and s[1:] not in at:
            at[s[1:]] = (i + 1, -1)
    if "MeshFormat" not in at:
        raise MeshFileError("no $MeshFormat: not a gmsh file of version 2 or 4")
    version, binary, _ = lines[at["MeshFormat"][0]].split()
    if binary != "0":
        raise MeshFileError("binary; save it as ASCII (gmsh: Mesh.Binary = 0)")
    if version not in ("2.2", "4.1"):
        raise MeshFileError(f"format {version}; 2.2 and 4.1 are read (gmsh: Mesh.MshFileVersion = 4.1)")
    for need in ("Nodes", "Elements"):
        if need not in at or at[need][1] < 0:
            raise MeshFileError(f"no complete ${need} section")
    names: dict[tuple[int, int], str] = {}
    if "PhysicalNames" in at:
        a, b = at["PhysicalNames"]
        for line in lines[a + 1:b]:
            d, tag, name = line.split(maxsplit=2)
            names[(int(d), int(tag))] = name.strip().strip('"')

    def group(d: int, tag: int) -> str:
        return names.get((d, abs(tag)), str(abs(tag)))
    return (_msh2 if version == "2.2" else _msh4)(lines, at, group)


_ENTITY = ("point", "curve", "surface", "volume")


def _add_block(raw: _Raw, kind: int, ids: np.ndarray, conn: np.ndarray, groups: tuple[str, ...]) -> None:
    element = _GMSH[kind][0]
    if element == "point":
        for name in groups:
            raw.node_sets[name] = np.union1d(raw.node_sets.get(name, np.zeros(0, np.int64)), conn.ravel())
        return
    raw.blocks.append((element, ids, conn, groups))


def _known(kind: int) -> tuple[str, int, int, str]:
    if kind not in _GMSH:
        raise MeshFileError(f"elements of gmsh type {kind}: the library has no such element")
    return _GMSH[kind]


def _msh2(lines: list[str], at: dict[str, tuple[int, int]], group: Callable[[int, int], str]) -> _Raw:
    raw = _Raw()
    a, b = at["Nodes"]
    N = _numbers(lines[a + 1:b]).reshape(-1, 4)
    raw.nodes, raw.X = N[:, 0].astype(np.int64), N[:, 1:]
    a, b = at["Elements"]
    rows: dict[tuple[int, int, int], list[list[int]]] = {}
    for line in lines[a + 1:b]:
        v = [int(x) for x in line.split()]
        nt = v[2]
        phys, entity = (v[3] if nt else 0), (v[4] if nt > 1 else 0)
        rows.setdefault((v[1], phys, entity), []).append([v[0], *v[3 + nt:]])
    any_group = any(p for _, p, _ in rows)
    for (kind, phys, entity), r in rows.items():
        dim = _known(kind)[1]
        R = np.array(r, np.int64)
        groups = (group(dim, phys),) if phys else () if any_group or not entity or dim == 0 else \
            (f"{_ENTITY[dim]}_{entity}",)
        _add_block(raw, kind, R[:, 0], R[:, 1:], groups)
    return raw


def _msh4(lines: list[str], at: dict[str, tuple[int, int]], group: Callable[[int, int], str]) -> _Raw:
    raw = _Raw()
    physical: dict[tuple[int, int], list[int]] = {}
    if "Entities" in at:
        i = at["Entities"][0]
        counts = [int(v) for v in lines[i].split()]
        i += 1
        for d, count in enumerate(counts):
            for _ in range(count):
                v = lines[i].split()
                skip = 4 if d == 0 else 7
                n = int(v[skip])
                physical[(d, int(v[0]))] = [int(x) for x in v[skip + 1:skip + 1 + n]]
                i += 1
    any_group = any(physical.values())
    i, stop = at["Nodes"]
    blocks = int(lines[i].split()[0])
    i += 1
    ids, X = [], []
    for _ in range(blocks):
        _, _, parametric, n = (int(v) for v in lines[i].split())
        ids.append(_numbers(lines[i + 1:i + 1 + n], int))
        P = _numbers(lines[i + 1 + n:i + 1 + 2 * n])
        X.append(P.reshape(n, -1)[:, :3] if n else np.zeros((0, 3)))
        del parametric
        i += 1 + 2 * n
    raw.nodes, raw.X = np.concatenate(ids).astype(np.int64), np.concatenate(X)
    i, stop = at["Elements"]
    blocks = int(lines[i].split()[0])
    i += 1
    for _ in range(blocks):
        d, entity, kind, n = (int(v) for v in lines[i].split())
        _known(kind)
        R = _numbers(lines[i + 1:i + 1 + n], int).reshape(n, -1).astype(np.int64)
        tags = physical.get((d, entity), [])
        groups = tuple(group(d, t) for t in tags) if any_group or d == 0 else (f"{_ENTITY[d]}_{entity}",)
        _add_block(raw, kind, R[:, 0], R[:, 1:], groups)
        i += 1 + n
    return raw


# ------------------------------------------------------------------------------------------------ Abaqus, CalculiX
def inp_words(text: str) -> Iterable[tuple[str, dict[str, str], list[str], int]]:
    """(keyword in capitals, its parameters, its data lines, number of its line) of an input file of Abaqus or CalculiX;
    comments removed, keyword lines that go on in the next line joined."""
    key: str | None = None
    params: dict[str, str] = {}
    data: list[str] = []
    joined: list[tuple[str, int]] = []
    for n, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("**"):
            continue
        if joined and joined[-1][0].startswith("*") and joined[-1][0].endswith(",") and not s.startswith("*"):
            joined[-1] = (joined[-1][0] + s, joined[-1][1])
        else:
            joined.append((s, n))
    at = 0
    for s, n in joined:
        if s.startswith("*"):
            if key is not None:
                yield key, params, data, at
            head, *rest = [v.strip() for v in s[1:].split(",")]
            key, data, params, at = " ".join(head.upper().split()), [], {}, n
            for r in rest:
                k, _, v = r.partition("=")
                if k:
                    params[" ".join(k.upper().split())] = v.strip().strip('"')
        else:
            data.append(s)
    if key is not None:
        yield key, params, data, at


def _set_members(data: list[str], params: dict[str, str], sets: Mapping[str, np.ndarray]) -> np.ndarray:
    out: list[np.ndarray] = []
    for line in data:
        v = [x.strip() for x in line.split(",") if x.strip()]
        if "GENERATE" in params:
            a, b, step = int(v[0]), int(v[1]), int(v[2]) if len(v) > 2 else 1
            out.append(np.arange(a, b + 1, step))
        else:
            for x in v:
                if re.fullmatch(r"\d+", x):
                    out.append(np.array([int(x)]))
                elif x.upper() in sets:
                    out.append(sets[x.upper()])
                else:
                    raise MeshFileError(f"a set names the set {x!r}, which is not defined before")
    return np.concatenate(out).astype(np.int64) if out else np.zeros(0, np.int64)


def _read_inp(text: str) -> _Raw:
    raw = _Raw()
    ids: list[np.ndarray] = []
    X: list[np.ndarray] = []
    nsets: dict[str, np.ndarray] = {}
    elsets: dict[str, np.ndarray] = {}
    label: dict[str, str] = {}
    instances = 0
    for key, params, data, _ in inp_words(text):
        if key == "INCLUDE":
            raise MeshFileError("*INCLUDE is not followed; put everything into one file")
        if key == "INSTANCE":
            instances += 1
            if instances > 1:
                raise MeshFileError("an assembly of several instances; export one part")
        elif key == "NODE":
            rows = [[float(x or 0) for x in line.rstrip(",").split(",")] for line in data]
            N = np.array([r + [0.0] * (4 - len(r)) for r in rows])[:, :4] if rows else np.zeros((0, 4))
            ids.append(N[:, 0].astype(np.int64))
            X.append(N[:, 1:])
            if "NSET" in params:
                nsets[params["NSET"].upper()] = ids[-1]
                label[params["NSET"].upper()] = params["NSET"]
        elif key == "ELEMENT":
            kind = params.get("TYPE", "").upper()
            if kind not in _ABAQUS:
                why = "a shell or membrane; this library takes solids and plane meshes" if _SHELL.match(kind) else \
                    "the library has no such element (3- and 6-node triangles, 4-node quadrilaterals, 4- and 10-node " \
                    "tetrahedra, 8-node bricks)"
                raise MeshFileError(f"{len(data)} element(s) of type {kind or '?'}: {why}")
            element = _ABAQUS[kind]
            n = get(element).n_nodes
            V = np.array(",".join(line.rstrip(",") for line in data).split(","), dtype=float).astype(np.int64)
            if V.size % (n + 1):
                raise MeshFileError(f"elements of type {kind} need {n} nodes")
            V = V.reshape(-1, n + 1)
            conn = V[:, 1:][:, _SWAP] if element == "T10" else V[:, 1:]
            name = params.get("ELSET")
            raw.blocks.append((element, V[:, 0], conn, (name,) if name else ()))
            if name:
                old = elsets.get(name.upper(), np.zeros(0, np.int64))
                elsets[name.upper()] = np.concatenate([old, V[:, 0]])
        elif key == "NSET":
            name = params.get("NSET", "")
            old = nsets.get(name.upper(), np.zeros(0, np.int64))
            nsets[name.upper()] = np.concatenate([old, _set_members(data, params, nsets)])
            label.setdefault(name.upper(), name)
        elif key == "ELSET":
            name = params.get("ELSET", "")
            old = elsets.get(name.upper(), np.zeros(0, np.int64))
            elsets[name.upper()] = np.concatenate([old, _set_members(data, params, elsets)])
            label.setdefault(name.upper(), name)
        elif key == "SURFACE":
            name = params.get("NAME", "surface")
            if params.get("TYPE", "ELEMENT").upper() != "ELEMENT":
                raise MeshFileError(f"the surface {name!r} is of type {params['TYPE']}; only element surfaces are read")
            for line in data:
                who, _, side = (x.strip() for x in line.rstrip(",").partition(","))
                m = re.fullmatch(r"S(\d)", side.upper())
                if not m:
                    raise MeshFileError(f"the surface {name!r} has the entry {line!r}; element or set, S1 … S6 is read")
                which = np.array([int(who)]) if who.isdigit() else elsets.get(who.upper())
                if which is None:
                    raise MeshFileError(f"the surface {name!r} names the element set {who!r}, which is not defined "
                                        "before")
                raw.sides.setdefault(name, []).append((np.asarray(which, np.int64), int(m[1])))
    if not ids:
        raise MeshFileError("no *NODE")
    raw.nodes, raw.X = np.concatenate(ids), np.concatenate(X)
    raw.node_sets = {label[k]: v for k, v in nsets.items() if v.size}
    _name_blocks(raw, elsets, label)
    return raw


def _name_blocks(raw: _Raw, elsets: dict[str, np.ndarray], label: dict[str, str]) -> None:
    """Regions of an .inp file: the sets named on the *ELEMENT lines; without any, the element sets if they do not
    overlap."""
    if any(b[3] for b in raw.blocks) or not elsets:
        return
    every = np.concatenate(list(elsets.values()))
    if len(np.unique(every)) < len(every):
        raw.notes.append("the element sets " + ", ".join(label[k] for k in elsets) + " overlap; they are no regions")
        return
    out: list[tuple[str, np.ndarray, np.ndarray, tuple[str, ...]]] = []
    for kind, ids, conn, _ in raw.blocks:
        left = np.ones(len(ids), bool)
        for k, members in elsets.items():
            on = np.isin(ids, members)
            left &= ~on
            if on.any():
                out.append((kind, ids[on], conn[on], (label[k],)))
        if left.any():
            out.append((kind, ids[left], conn[left], ()))
    raw.blocks = out


# ------------------------------------------------------------------------------------------------ writing
def vtk_cells(mesh: Mesh) -> tuple[np.ndarray, int]:
    """The cells with their nodes in the order of VTK, and VTK's number of their type. Points in the middle of a T7 or
    T11 cell stay in the mesh, for no cell."""
    m = unbubbled(mesh)
    if m.element not in _VTK:
        raise ValueError(f"{m.element} meshes are not written as .vtu")
    return m.cells[:, _SWAP] if m.element == "T10" else m.cells, _VTK[m.element]


def vtk_block(kind: str, cells: np.ndarray) -> tuple[int, np.ndarray]:
    """VTK's number of a kind of cell, and cells of that kind with their nodes in its order. VTK has no pyramid with a
    node in the middle of its base: P14 becomes P13."""
    k, c = ("P13", cells[:, :13]) if kind == "P14" else (kind, cells)
    if k not in _VTK:
        raise ValueError(f"cells of the kind {kind} are not known to VTK")
    return _VTK[k], c[:, _SWAP] if k == "T10" else c[:, _VTK_ORDER[k]] if k in _VTK_ORDER else c


def write_mesh(path: str | Path, mesh: Mesh, point_data: Mapping[str, Any] | None = None,
               cell_data: Mapping[str, Any] | None = None, meta: Mapping[str, Any] | None = None) -> Path:
    """Write ``mesh`` as ``.msh`` (gmsh, ASCII 2.2), ``.inp`` (Abaqus, CalculiX) or ``.vtu`` (ParaView). Regions, facet
    sets and node sets are kept in the first two; ``point_data``, ``cell_data`` and ``meta`` (what the reader of the
    file has to know, :func:`~toporlogy.core.vtu.read_vtu` gives it back) go to a ``.vtu`` only."""
    p = Path(path)
    kind = p.suffix.lower()
    if kind == ".vtu":
        from toporlogy.core.vtu import write_cells_vtu
        cells, code = vtk_cells(mesh)
        write_cells_vtu(p, mesh.points, cells, code, point_data, {"region": mesh.cell_tags, **(cell_data or {})}, meta)
        return p
    if point_data or cell_data or meta:
        raise ValueError("fields are written to .vtu files only")
    if kind not in (".msh", ".inp"):
        raise ValueError(f"{p.name}: .msh, .inp or .vtu")
    text = _msh_text(mesh) if kind == ".msh" else _inp_text(mesh)
    p.write_text(text, encoding="utf-8", newline="\n")
    return p


def write_blocks(path: str | Path, mesh: BlockMesh, point_data: Mapping[str, Any] | None = None,
                 cell_data: Mapping[str, Mapping[str, Any]] | None = None, meta: Mapping[str, Any] | None = None
                 ) -> Path:
    """Write a :class:`~toporlogy.fem.mesh.blocks.BlockMesh` as ``.msh`` (gmsh, ASCII 2.2, with regions, facet and node
    sets) or ``.vtu``. ``cell_data``: {name: {kind of cell: rows}}. VTK has no pyramid with a node in the middle of its
    base: P14 is written as P13, the node stays in the file for no cell."""
    p = Path(path)
    kind = p.suffix.lower()
    if kind == ".vtu":
        from toporlogy.core.vtu import write_blocks_vtu
        blocks = [vtk_block(k, c) for k, c in mesh.cells.items()]
        rows = {n: np.concatenate([np.asarray(d[k]) for k in mesh.cells]) for n, d in
                {"region": mesh.tags, **(cell_data or {})}.items()}
        write_blocks_vtu(p, mesh.points, blocks, point_data, rows, meta)
        return p
    if point_data or cell_data or meta:
        raise ValueError("fields are written to .vtu files only")
    if kind != ".msh":
        raise ValueError(f"{p.name}: .msh or .vtu")
    tags = {t for v in mesh.tags.values() for t in np.unique(v).tolist()}
    regions = _names_of(mesh.regions, tags)
    dims = {(cell_kind(k).dim, t) for k, v in mesh.tags.items() for t in np.unique(v).tolist() if t}
    phys = [(d, t, regions[t]) for d, t in sorted(dims)]
    high = max(regions, default=0)
    phys += [(2, high + i, n) for i, n in enumerate(mesh.facet_sets, 1)]
    phys += [(0, i, n) for i, n in enumerate(mesh.node_sets, 1)]
    out = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat"]
    if phys:
        out += ["$PhysicalNames", str(len(phys)), *(f'{d} {t} "{n}"' for d, t, n in phys), "$EndPhysicalNames"]
    out += ["$Nodes", str(mesh.n_nodes), *(f"{i} {x!r} {y!r} {z!r}" for i, (x, y, z) in
                                           enumerate(mesh.points.tolist(), 1)), "$EndNodes"]
    lines: list[str] = []

    def add(code: int, tag: int, conn: np.ndarray) -> None:
        for r in (np.asarray(conn) + 1).tolist():
            lines.append(f"{len(lines) + 1} {code} 2 {tag} {tag} " + " ".join(map(str, r)))
    for i, nodes in enumerate(mesh.node_sets.values(), 1):
        add(15, i, np.asarray(nodes)[:, None])
    for i, sides in enumerate(mesh.facet_sets.values(), 1):
        for k, f in sides.items():
            for name, _, nodes in mesh.facet_nodes(k, f):
                add(_GMSH_CODE[name], high + i, nodes)
    for k, c in mesh.cells.items():
        for t in np.unique(mesh.tags[k]).tolist():
            add(_GMSH_CODE[k], t, c[mesh.tags[k] == t])
    p.write_text("\n".join([*out, "$Elements", str(len(lines)), *lines, "$EndElements", ""]), encoding="utf-8",
                 newline="\n")
    return p


def _region_names(mesh: Mesh) -> dict[int, str]:
    return _names_of(mesh.regions, np.unique(mesh.cell_tags).tolist())


def _names_of(regions: Mapping[str, int], tags: Iterable[int]) -> dict[int, str]:
    names = {int(t): str(k) for k, t in regions.items()}
    for t in sorted(tags):
        if t:
            names.setdefault(int(t), f"region_{t}")
    return names


def _own_node_sets(mesh: Mesh) -> dict[str, np.ndarray]:
    """Node sets that are not the nodes of the facet set with their name."""
    out = {}
    for name, nodes in mesh.node_sets.items():
        f = mesh.facet_sets.get(name)
        if f is None or not np.array_equal(np.unique(nodes), np.unique(mesh.facet_nodes(f))):
            out[name] = np.asarray(nodes)
    return {k: v for k, v in out.items() if len(v)}


def _points(mesh: Mesh) -> list[str]:
    X = np.zeros((mesh.n_nodes, 3))
    X[:, :mesh.dim] = mesh.points
    return [f"{x!r} {y!r} {z!r}" for x, y, z in X.tolist()]


def _msh_text(mesh: Mesh) -> str:
    dim, regions = mesh.dim, _region_names(mesh)
    facets = {k: v for k, v in mesh.facet_sets.items() if len(v)}
    points = _own_node_sets(mesh)
    phys: list[tuple[int, int, str]] = [(dim, t, n) for t, n in sorted(regions.items())]
    phys += [(dim - 1, i, n) for i, n in enumerate(facets, 1)] + [(0, i, n) for i, n in enumerate(points, 1)]
    out = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat"]
    if phys:
        out += ["$PhysicalNames", str(len(phys)), *(f'{d} {t} "{n}"' for d, t, n in phys), "$EndPhysicalNames"]
    out += ["$Nodes", str(mesh.n_nodes), *(f"{i} {p}" for i, p in enumerate(_points(mesh), 1)), "$EndNodes"]
    rows: list[str] = []

    def add(kind: int, tag: int, conn: np.ndarray) -> None:
        for r in (np.asarray(conn) + 1).tolist():
            rows.append(f"{len(rows) + 1} {kind} 2 {tag} {tag} " + " ".join(map(str, r)))
    for i, nodes in enumerate(points.values(), 1):
        add(15, i, nodes[:, None])
    low = _GMSH_CODE[mesh.ref.facet_element or "point"]
    for i, f in enumerate(facets.values(), 1):
        add(low, i, mesh.facet_nodes(f))
    if mesh.element not in _GMSH_CODE:
        raise ValueError(f"gmsh has no element for {mesh.element}; toporlogy.fem.mesh.mesh.unbubbled leaves the middle "
                         "nodes out")
    code = _GMSH_CODE[mesh.element]
    for tag, r in zip(mesh.cell_tags.tolist(), (mesh.cells + 1).tolist(), strict=True):
        rows.append(f"{len(rows) + 1} {code} 2 {tag} {tag} " + " ".join(map(str, r)))
    return "\n".join([*out, "$Elements", str(len(rows)), *rows, "$EndElements", ""])


def _short(v: float) -> str:
    """All digits if they fit into the 20 characters that CalculiX reads of a number, else as many as do."""
    s = repr(v)
    return s if len(s) <= 20 else next(t for n in range(16, 0, -1) if len(t := f"{v:.{n}g}") <= 20)


def _inp_text(mesh: Mesh) -> str:
    if mesh.element not in _ABAQUS_CODE:
        raise ValueError(f"Abaqus has no element for {mesh.element}" + (
            "; toporlogy.fem.mesh.mesh.unbubbled leaves the middle nodes out" if mesh.ref.bubble else ""))
    out = ["*HEADING", "written by toporlogy", "*NODE"]
    out += [f"{i}, " + ", ".join(map(_short, x)) for i, x in enumerate(mesh.points.tolist(), 1)]
    cells = mesh.cells[:, _SWAP] if mesh.element == "T10" else mesh.cells
    names = _region_names(mesh)
    for tag in np.unique(mesh.cell_tags).tolist():
        on = np.flatnonzero(mesh.cell_tags == tag)
        out.append(f"*ELEMENT, TYPE={_ABAQUS_CODE[mesh.element]}" + (f", ELSET={names[tag]}" if tag in names else ""))
        rows = zip(on.tolist(), (cells[on] + 1).tolist(), strict=True)
        out += [f"{c + 1}, " + ", ".join(map(str, r)) for c, r in rows]
    on_facets = {k: np.unique(mesh.facet_nodes(f)) for k, f in mesh.facet_sets.items() if len(f)}
    for name, nodes in {**on_facets, **mesh.node_sets}.items():     # a surface holds no nodes: *BOUNDARY needs a set
        if not len(nodes):
            continue
        out.append(f"*NSET, NSET={name}")
        v = [str(i + 1) for i in np.asarray(nodes).tolist()]
        out += [", ".join(v[i:i + 12]) for i in range(0, len(v), 12)]
    side_of = side_numbers(mesh)
    for name, f in mesh.facet_sets.items():
        if len(f):
            out.append(f"*SURFACE, NAME={name}, TYPE=ELEMENT")
            out += [f"{c + 1}, S{side_of[k]}" for c, k in f.tolist()]
    return "\n".join([*out, ""])


def side_numbers(mesh: Mesh) -> list[int]:
    """The number of each facet of a cell in Abaqus and CalculiX (S1, S2, … or P1, P2, …)."""
    sides = [frozenset(s) for s in _SIDES[mesh.ref.cell]]
    nv = 1 if mesh.dim == 1 else get(mesh.ref.facet_element).n_vertices
    return [sides.index(frozenset(f[:nv])) + 1 for f in mesh.ref.facets]


def renamed(mesh: Mesh, names: Mapping[str, str]) -> Mesh:
    """The same mesh with other names of its sets and regions (old → new); a name that does not exist is an error."""
    known = set(mesh.facet_sets) | set(mesh.node_sets) | set(mesh.regions)
    missing = [k for k in names if k not in known]
    if missing:
        raise ValueError(f"no set or region {missing[0]!r}; the mesh has {', '.join(sorted(known)) or 'none'}")

    def turn(d: Mapping[str, Any]) -> dict[str, Any]:
        return {names.get(k, k): v for k, v in d.items()}
    return replace(mesh, facet_sets=turn(mesh.facet_sets), node_sets=turn(mesh.node_sets), regions=turn(mesh.regions))
