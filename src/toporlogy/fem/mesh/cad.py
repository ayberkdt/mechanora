"""Solids of CAD files, and solids built from shapes, in tetrahedra whose size may change from place to place: by gmsh
and its OpenCASCADE kernel, in a process of their own (``pip install "toporlogy[mesh]"``; nothing else needs it).

A STEP file has numbered faces: ``face1``, ``face2``, … are the names of the facet sets, and :func:`cad_solid` tells
which one is where. Its bodies are the regions of the mesh; where they touch they share their nodes. The file knows its
own unit; ``factor`` is the length of a millimetre in the unit of the caller.

**Sizes.** The size of a cell is at most ``size``. It is smaller near named faces (``near``, growing with ``growth``)
and on curved ones (no cell turns by more than ``arc`` degrees), and a refinement gives a size for every place.

**What is checked.** Every face has cells, the area of each and the volume of every body are those of the kernel within
2 % (T4: and what straight edges miss of a round face), no cell is turned inside out; a curved cell that is gets
straight edges. Otherwise there is no mesh but a :class:`~toporlogy.fem.mesh.planar.MeshingError` that says where.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.files import read_mesh
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.planar import MeshingError, TooManyCells
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.quality import sampled_detj
from toporlogy.fem.mesh.reference import get

__all__ = ["CadFace", "CadSolid", "FailedAt", "NoKernel", "SHAPES", "SheetMesh", "cad_mesh", "cad_sheet", "cad_solid",
           "straightened"]

SHAPES = ("box", "ball", "cylinder", "cone", "torus")
"""Shapes that the kernel builds."""
_WRONG = 0.02


class NoKernel(MeshingError):
    """gmsh is not there, or it does not run."""

    code = "no_kernel"


class FailedAt(MeshingError):
    """The mesh failed at a ``place`` (unit of the caller) or at a ``face`` (number of the mesh program): two surfaces
    that are closer to each other than the bow of an edge, or a face whose cells have another area. Smaller cells there
    often help, and :func:`toporlogy.workflow.meshing.mesh_part` tries them."""

    def __init__(self, said: str, place: np.ndarray | None = None, face: int | None = None) -> None:
        super().__init__(said)
        self.place, self.face = place, face


@dataclass(frozen=True)
class CadFace:
    """``kind``: plane, cylinder, cone, sphere, torus or another surface; ``radius`` of a cylinder or sphere;
    ``bodies``: numbers of the bodies on its sides."""

    number: int
    kind: str
    area: float
    centre: tuple[float, float, float]
    radius: float | None
    bodies: tuple[int, ...]

    @property
    def name(self) -> str:
        return f"face{self.number}"

    def __str__(self) -> str:
        r = "" if self.radius is None else f" of radius {self.radius:.6g}"
        at = ", ".join(f"{v:.6g}" for v in self.centre)
        return f"{self.name}: {self.kind}{r}, area {self.area:.6g}, centre ({at})"


@dataclass(frozen=True)
class CadSolid:
    """What the kernel says of a solid: its ``faces``, the volumes of its ``bodies`` by name, its box, the program."""

    faces: tuple[CadFace, ...]
    bodies: Mapping[str, float]
    lo: tuple[float, float, float]
    hi: tuple[float, float, float]
    by: str


def _ask(request: Mapping[str, Any], folder: Path, wait: float) -> dict[str, Any]:
    q, a = folder / "request.json", folder / "answer.json"
    q.write_text(json.dumps(request), encoding="utf-8")
    try:
        r = subprocess.run([sys.executable, str(Path(__file__).with_name("cad_worker.py")),  # noqa: S603 - ours
                            str(q), str(a)], capture_output=True, text=True, timeout=wait, cwd=folder)
    except subprocess.TimeoutExpired as e:
        raise MeshingError(f"gmsh did not finish within {wait:.0f} s; larger cells help") from e
    if r.returncode != 0:
        said = r.stderr.strip().splitlines()
        last = said[-1] if said else f"it ended with {r.returncode}"
        if last.startswith("import: "):
            raise NoKernel("this needs gmsh, which is not installed for this Python: pip install \"toporlogy[mesh]\" "
                           f"({last.removeprefix('import: ')})")
        crossed = re.search(r"(?:overlapping facets\).* near|intersect at point) \(([^()]+)\)", last)
        if crossed:
            raise FailedAt(f"gmsh: {last}", np.array([float(v) for v in crossed.group(1).split(",")]))
        raise MeshingError(f"gmsh: {last}")
    return dict(json.loads(a.read_text(encoding="utf-8")))


def _said(v: Mapping[str, Any], factor: float) -> CadSolid:
    f, box = float(factor), v["box"]
    faces = tuple(CadFace(q["number"], q["kind"], q["area"] * f * f, (q["centre"][0] * f, q["centre"][1] * f,
                                                                      q["centre"][2] * f),
                          None if q["radius"] is None else q["radius"] * f, tuple(q["solids"])) for q in v["faces"])
    bodies: dict[str, float] = {}
    for b in v["bodies"]:
        bodies[b["name"]] = bodies.get(b["name"], 0.0) + b["volume"] * f ** 3
    return CadSolid(faces, bodies, (box[0] * f, box[1] * f, box[2] * f), (box[3] * f, box[4] * f, box[5] * f), v["by"])


def _source(source: str | Path | Sequence[Mapping[str, Any]], factor: float) -> dict[str, Any]:
    if isinstance(source, str | Path):
        p = Path(source).resolve()
        if not p.is_file():
            raise MeshingError(f"there is no file {p}")
        return {"step": str(p), "shapes": None}
    odd = [s["kind"] for s in source if s["kind"] not in SHAPES]
    if odd:
        raise MeshingError(f"the kernel builds {', '.join(SHAPES)}, and not {odd[0]}")


    def smaller(values: Mapping[str, Any]) -> dict[str, Any]:
        return {k: list(v) if k == "axis" else (np.asarray(v, float) / factor).tolist() for k, v in values.items()}
    return {"step": None, "shapes": [{**s, "values": smaller(s["values"])} for s in source]}


def cad_solid(source: str | Path | Sequence[Mapping[str, Any]], factor: float = 1.0, wait: float = 300.0) -> CadSolid:
    """The faces and bodies of a STEP file, or of shapes ``[{kind, op, values}, …]``, without a mesh. Shapes are in
    the unit of the caller; the kernel works best when ``factor`` makes them about 100 long."""
    with tempfile.TemporaryDirectory() as d:
        return _said(_ask({**_source(source, factor), "mesh": None}, Path(d), wait), factor)


def cad_mesh(source: str | Path | Sequence[Mapping[str, Any]], size: float, element: str = "T10", *,
             factor: float = 1.0, near: Mapping[tuple[int, ...], float] | None = None, growth: float = 0.3,
             around: Sequence[tuple[np.ndarray, float]] = (), arc: float | None = 30.0,
             sizes: Callable[[np.ndarray], np.ndarray] | None = None,
             last: Mesh | None = None, most: float = 200_000, wait: float = 900.0,
             areas: Sequence[float] | None = None) -> tuple[Mesh, CadSolid]:
    """The mesh (module notes) and what it is a mesh of. ``areas`` of the faces, for a caller who has integrated them
    with a bound: gmsh's own are off by a per cent on some splines with a cut border.

    ``near``: {numbers of faces: size}. ``around``: places (n, 3) and the size there, for an edge or a point of
    interest that is no face. ``sizes`` with ``last``: the wanted size as a function of the place, taken at
    the corners of the ``last`` mesh of the same solid. Lengths are in the unit of the caller."""
    if element not in ("T4", "T10"):
        raise ValueError(f"element T4 or T10, got {element!r}")
    if not (np.isfinite(size) and size > 0.0 and factor > 0.0):
        raise ValueError(f"size and factor must be positive, got {size!r}, {factor!r}")
    with tempfile.TemporaryDirectory() as d:
        folder, background = Path(d), None
        if sizes is not None:
            if last is None:
                raise ValueError("sizes are taken at the nodes of the last mesh; there is none")
            background = str(folder / "sizes.pos")
            _write_sizes(Path(background), last, np.minimum(np.asarray(sizes(last.points), float), size), factor)
        ask = {**_source(source, factor), "mesh": str(folder / "part.msh"), "size": size / factor, "growth": growth,
               "near": [{"faces": [int(v) for v in k], "size": float(h) / factor} for k, h in (near or {}).items()],
               "around": [{"points": (np.asarray(x, float).reshape(-1, 3) / factor).tolist(), "size": float(h) / factor}
                          for x, h in around],
               "arc": arc, "order": 1 if element == "T4" else 2, "background": background, "most": most}
        try:
            got = _ask(ask, folder, wait)
        except FailedAt as e:
            raise FailedAt(str(e), None if e.place is None else e.place * factor, e.face) from None
        solid = _said(got, factor)
        if "too many" in got:
            raise TooManyCells(most, "larger cells help")
        mesh = read_mesh(folder / "part.msh", factor)
    if mesh.element != element:
        raise MeshingError(f"gmsh made {mesh.element} cells instead of {element}")
    mesh = straightened(mesh)
    if areas is not None and len(areas) == len(solid.faces):
        solid = replace(solid, faces=tuple(replace(f, area=float(a)) if abs(f.area - a) <= 0.1 * a else f
                                           for f, a in zip(solid.faces, areas, strict=True)))
    turn = np.radians(arc or 60.0)
    _complete(mesh, solid, _WRONG + (0.0 if element == "T10" else 1.0 - float(np.sin(turn) / turn)), size * size)
    return mesh, solid


@dataclass(frozen=True, eq=False)
class SheetMesh:
    """``points`` (n, 3), ``quads`` (m, 4) and ``face`` (m,): the number of the face each is on, as in the file;
    ``areas`` of the faces, which the file gives."""

    points: np.ndarray
    quads: np.ndarray
    face: np.ndarray
    areas: np.ndarray
    centres: np.ndarray
    by: str


def cad_sheet(source: str | Path, size: float, arc: float = 15.0, rows: bool = True, most: float = 200_000,
              wait: float = 600.0) -> SheetMesh:
    """Quadrilaterals on the faces of a BREP or STEP file, joined where faces share an edge. ``rows``: in rows and
    columns on faces with four sides; ``arc``: largest angle of an arc in one of them, degrees. Lengths are in mm."""
    if not (np.isfinite(size) and size > 0.0 and 0.0 < arc <= 90.0):
        raise ValueError(f"size > 0 and arc in (0, 90], got {size!r}, {arc!r}")
    p = Path(source).resolve()
    if not p.is_file():
        raise MeshingError(f"there is no file {p}")
    with tempfile.TemporaryDirectory() as d:
        got = _ask({"sheet": True, "step": str(p), "size": size, "arc": arc, "rows": rows, "most": most}, Path(d), wait)
    if "too many" in got:
        raise TooManyCells(most, "larger cells help")
    if got["odd"]:
        raise MeshingError(f"{got['odd']} cells on the faces are triangles; another size helps")
    X, q, f = np.array(got["points"]).reshape(-1, 3), np.array(got["cells"], np.int64), np.array(got["face"], np.int64)
    used, q = np.unique(q, return_inverse=True)
    out = SheetMesh(X[used], q.reshape(-1, 4), f, np.array([v["area"] for v in got["faces"]]),
                    np.array([v["centre"] for v in got["faces"]]), got["by"])
    a, b = X[used][out.quads[:, 2]] - X[used][out.quads[:, 0]], X[used][out.quads[:, 3]] - X[used][out.quads[:, 1]]
    area = 0.5 * np.linalg.norm(np.cross(a, b), axis=1)
    own = np.array([area[f == v["number"]].sum() for v in got["faces"]])
    turn = np.radians(arc)
    bad = np.flatnonzero(np.abs(own - out.areas) > (_WRONG + 1.0 - (np.sin(turn / 2) / (turn / 2)) ** 2) * out.areas)
    if len(bad):
        raise MeshingError(f"face {bad[0] + 1} has the area {out.areas[bad[0]]:.6g}, and {own[bad[0]]:.6g} in the mesh")
    return out


def _write_sizes(path: Path, last: Mesh, h: np.ndarray, factor: float) -> None:
    """Sizes at the corners of the tetrahedra of a mesh as a view of gmsh."""
    c = last.cells[:, :4]
    X, v = last.points[c] / factor, h[c] / factor
    row = np.concatenate([X.reshape(len(c), 12), v], axis=1)
    line = "SS(" + ",".join(["%.9g"] * 12) + "){" + ",".join(["%.6g"] * 4) + "};\n"
    with path.open("w", encoding="ascii") as f:
        f.write('View "sizes" {\n')
        f.writelines(line % tuple(r) for r in row.tolist())
        f.write("};\n")


def straightened(mesh: Mesh, rounds: int = 3) -> Mesh:
    """The mesh, with straight edges where curved ones turn a cell inside out; that may turn a neighbour, so this is
    done at most ``rounds`` times."""
    bad = np.flatnonzero(sampled_detj(mesh)[0].min(axis=1) <= 0.0)
    if len(bad) and mesh.element == "T10":
        X, ends = mesh.points.copy(), np.array(mesh.ref._edges)
        for _ in range(rounds):
            c = mesh.cells[bad]
            X[c[:, 4:]] = 0.5 * (X[c[:, ends[:, 0]]] + X[c[:, ends[:, 1]]])
            mesh = replace(mesh, points=X.copy())
            bad = np.flatnonzero(sampled_detj(mesh)[0].min(axis=1) <= 0.0)
            if not len(bad):
                break
    if len(bad):
        place = mesh.points[mesh.cells[bad[0]]].mean(axis=0)
        at = ", ".join(f"{v:.4g}" for v in place)
        raise FailedAt(f"{len(bad)} cell(s) are turned inside out, the first near ({at}); smaller cells help", place)
    return mesh


def _areas(mesh: Mesh, facets: np.ndarray) -> np.ndarray:
    ref = get(mesh.ref.facet_element)
    inside = mesh.points[mesh.cells[facets[:, 0], :mesh.ref.n_vertices]].mean(axis=1)
    g = kn.facet_geometry(ref, mesh.points[mesh.facet_nodes(facets)], inside, 2 * ref.degree + 2)
    return np.asarray(g.dS.sum(axis=1))


def _complete(mesh: Mesh, solid: CadSolid, wrong: float = _WRONG, cell: float = 0.0) -> None:
    """Every face and every body is there with its size, but for a part ``wrong`` of it. Of a face that is smaller than
    a ``cell`` (the area of one), but for this part of the cell: a splinter between large faces has one or two bent
    triangles, and its own area says little about them."""
    area = {k: float(_areas(mesh, v).sum()) for k, v in mesh.facet_sets.items()}
    for f in solid.faces:
        a = area.get(f.name, 0.0)
        if a == 0.0 or abs(a - f.area) > wrong * max(f.area, cell):
            raise FailedAt(f"{f}: {'it has no cells' if a == 0.0 else f'an area of {a:.6g}'} in the mesh",
                           face=f.number)
    volume = kn.geometry(mesh.ref, mesh.cell_points(), rule(mesh.ref.cell, 2 * mesh.ref.degree)).dV.sum(axis=1)
    for name, v in solid.bodies.items():
        own = float(volume[mesh.cell_tags == mesh.regions[name]].sum()) if name in mesh.regions else 0.0
        if abs(own - v) > wrong * v:
            raise MeshingError(f"the body {name} has the volume {v:.6g}, and {own:.6g} in the mesh; smaller cells help")
