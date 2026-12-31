"""Subprocess worker of :mod:`toporlogy.fem.mesh.cad`: reads or builds a solid with OpenCASCADE and meshes it by gmsh.

Run as ``python cad_worker.py request.json answer.json``. In a process of its own, so that a crash or an endless loop
of the kernel is a message for the caller, and so that gmsh's runtime never meets torch or MKL. Imports only gmsh and
the standard library.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any


def _solids(gmsh: Any, q: dict[str, Any]) -> list[tuple[int, str]]:
    """The solids of the request as (tag, name), cut where they touch, so that they share their faces."""
    occ = gmsh.model.occ
    if q["step"] is not None:
        gmsh.option.setNumber("Geometry.OCCImportLabels", 1)
        occ.importShapes(q["step"], highestDimOnly=True)
    else:
        _build(occ, q["shapes"])
    occ.synchronize()
    found = [t for d, t in gmsh.model.getEntities(3) if d == 3]
    if not found:
        raise ValueError("there is no solid body in it, only surfaces, curves or nothing")
    names = [gmsh.model.getEntityName(3, t).split("/")[-1].strip() for t in found]
    names = ["" if n.startswith("Open CASCADE") else n for n in names]                  # a name that nobody gave
    if len(found) == 1:
        return [(found[0], names[0] or "body1")]
    _, where = occ.fragment([(3, found[0])], [(3, t) for t in found[1:]])
    occ.synchronize()
    owner: dict[int, str] = {}
    good = len(set(names)) == len(names) and all(names)
    for i, pieces in enumerate(where):
        for d, t in pieces:
            if d == 3:
                owner.setdefault(t, names[i] if good else f"body{i + 1}")
    return sorted(owner.items())


def _build(occ: Any, shapes: list[dict[str, Any]]) -> None:
    """Shapes added, cut and intersected in their order."""
    body: list[tuple[int, int]] = []
    for s in shapes:
        kind, v = s["kind"], s["values"]
        if kind == "box":
            one = occ.addBox(*v["lo"], *(b - a for a, b in zip(v["lo"], v["hi"], strict=True)))
        elif kind == "ball":
            one = occ.addSphere(*v["center"], v["radius"])
        elif kind in ("cylinder", "cone"):
            axis = [b - a for a, b in zip(v["p0"], v["p1"], strict=True)]
            one = occ.addCylinder(*v["p0"], *axis, v["radius"]) if kind == "cylinder" else occ.addCone(
                *v["p0"], *axis, v["r0"], v["r1"])
        else:
            one = occ.addTorus(*v["center"], v["ring"], v["tube"], zAxis=v["axis"])
        tool = [(3, one)]
        if s["op"] == "add":
            body = occ.fuse(body, tool)[0] if body else tool
        else:
            body = (occ.cut if s["op"] == "cut" else occ.intersect)(body, tool)[0]
        if not body:
            raise ValueError(f"nothing is left after the {kind} ({s['op']})")


def _faces(gmsh: Any) -> list[dict[str, Any]]:
    out = []
    for _, t in gmsh.model.getEntities(2):
        lo, hi = gmsh.model.getParametrizationBounds(2, t)
        k = abs(float(gmsh.model.getCurvature(2, t, [0.5 * (a + b) for a, b in zip(lo, hi, strict=True)])[0]))
        kind = str(gmsh.model.getType(2, t))
        out.append({"number": int(t), "kind": kind.lower(), "area": float(gmsh.model.occ.getMass(2, t)),
                    "centre": [float(x) for x in gmsh.model.occ.getCenterOfMass(2, t)],
                    "radius": 1.0 / k if kind in ("Cylinder", "Sphere") and k > 0.0 else None,
                    "box": [float(x) for x in gmsh.model.getBoundingBox(2, t)],
                    "solids": [int(v) for v in gmsh.model.getAdjacencies(2, t)[0]]})
    return out


def _sizes(gmsh: Any, q: dict[str, Any], faces: list[dict[str, Any]]) -> None:
    """The size of the cells: the largest, finer near faces and on curved ones, and the wishes of a refinement."""
    f, all_, h = gmsh.model.mesh.field, [], q["size"]
    boxes = {v["number"]: v["box"] for v in faces}
    for near in q["near"]:
        span = max(b - a for t in near["faces"] for a, b in zip(boxes[t][:3], boxes[t][3:], strict=True))
        d, t = f.add("Distance"), f.add("Threshold")
        f.setNumbers(d, "SurfacesList", near["faces"])
        f.setNumber(d, "Sampling", min(200, max(20, math.ceil(2.0 * span / near["size"]))))
        for key, value in (("InField", d), ("SizeMin", near["size"]), ("SizeMax", h), ("DistMin", 0.25 * near["size"]),
                           ("DistMax", 0.25 * near["size"] + max(h - near["size"], 1e-9 * h) / q["growth"])):
            f.setNumber(t, key, value)
        all_.append(t)
    for a in q.get("around", ()):                              # helping points: no face knows them, and none is saved
        tags = [gmsh.model.occ.addPoint(*x) for x in a["points"]]
        gmsh.model.occ.synchronize()
        d, t = f.add("Distance"), f.add("Threshold")
        f.setNumbers(d, "PointsList", tags)
        for key, value in (("InField", d), ("SizeMin", a["size"]), ("SizeMax", h), ("DistMin", 0.5 * a["size"]),
                           ("DistMax", 0.5 * a["size"] + max(h - a["size"], 1e-9 * h) / q["growth"])):
            f.setNumber(t, key, value)
        all_.append(t)
    if q["background"] is not None:
        gmsh.merge(q["background"])
        v = f.add("PostView")
        f.setNumber(v, "ViewIndex", 0)
        f.setNumber(v, "UseClosest", 1)
        all_.append(v)
    if all_:
        m = f.add("Min")
        f.setNumbers(m, "FieldsList", all_)
        f.setAsBackgroundMesh(m)
    for key, value in (("MeshSizeMax", h), ("MeshSizeMin", 0.0), ("MeshSizeFromPoints", 0),
                       ("MeshSizeFromCurvature", 0 if q["arc"] is None else math.ceil(360.0 / q["arc"] - 1e-9)),
                       ("MeshSizeExtendFromBoundary", 1)):
        gmsh.option.setNumber(f"Mesh.{key}", value)


def run_sheet(q: dict[str, Any]) -> dict[str, Any]:
    """Quadrilaterals on faces that share their edges: rows and columns on a face with four sides, others free. Where
    triangles are left over, cells of twice the size are cut into quadrilaterals instead."""
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        for key, value in (("General.Terminal", 0), ("General.NumThreads", 1), ("Mesh.Algorithm", 8),
                           ("Mesh.RecombineAll", 1), ("Mesh.MeshSizeMin", 0.0), ("Mesh.MeshSizeFromPoints", 0),
                           ("Mesh.MeshSizeExtendFromBoundary", 1)):
            gmsh.option.setNumber(key, value)
        gmsh.model.add("sheet")
        gmsh.model.occ.importShapes(q["step"], highestDimOnly=False)
        gmsh.model.occ.synchronize()
        faces = _faces(gmsh)
        if not faces:
            raise ValueError("there is no face in it")
        around = math.ceil(360.0 / q["arc"] - 1e-9)
        for way, cut, wide in ((3, 0, 1), (1, 1, 2)):
            gmsh.model.mesh.clear()
            for key, value in (("RecombinationAlgorithm", way), ("SubdivisionAlgorithm", cut),
                               ("MeshSizeMax", wide * q["size"]), ("MeshSizeFromCurvature", math.ceil(around / wide))):
                gmsh.option.setNumber(f"Mesh.{key}", value)
            if q["rows"]:                                                      # counts the cells by the sizes just set
                gmsh.model.mesh.setTransfiniteAutomatic([(2, v["number"]) for v in faces], 2.35, True)
            gmsh.model.mesh.generate(2)
            got = _quads(gmsh, faces, q["most"])
            if "too many" in got or not got["odd"]:
                break
        return {"by": f"gmsh {gmsh.option.getString('General.Version')}", "faces": faces, **got}
    finally:
        gmsh.finalize()


def _quads(gmsh: Any, faces: list[dict[str, Any]], most: float) -> dict[str, Any]:
    tags, X, _ = gmsh.model.mesh.getNodes()
    number = {int(t): i for i, t in enumerate(tags)}
    cells: list[list[int]] = []
    face, odd = [], 0
    for v in faces:
        for kind, _, nodes in zip(*gmsh.model.mesh.getElements(2, v["number"]), strict=True):
            n = gmsh.model.mesh.getElementProperties(kind)[3]
            if n != 4:
                odd += len(nodes) // n
                continue
            for k in range(0, len(nodes), 4):
                cells.append([number[int(t)] for t in nodes[k:k + 4]])
                face.append(v["number"])
            if len(cells) > most:
                return {"too many": len(cells)}
    return {"odd": odd, "points": [float(x) for x in X], "cells": cells, "face": face}


def run(q: dict[str, Any]) -> dict[str, Any]:
    import gmsh
    t0 = time.perf_counter()
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        for key, value in (("General.Terminal", 0), ("General.NumThreads", 1), ("Mesh.Algorithm", 6),
                           ("Mesh.Algorithm3D", 1), ("Mesh.Optimize", 1), ("Mesh.MshFileVersion", 4.1),
                           ("Mesh.Binary", 0), ("Mesh.HighOrderOptimize", 0)):
            gmsh.option.setNumber(key, value)
        gmsh.model.add("part")
        solids = _solids(gmsh, q)
        faces = _faces(gmsh)
        out = {"by": f"gmsh {gmsh.option.getString('General.Version')}", "faces": faces,
               "bodies": [{"name": n, "volume": float(gmsh.model.occ.getMass(3, t)), "number": int(t)}
                          for t, n in solids], "box": [float(x) for x in gmsh.model.getBoundingBox(-1, -1)]}
        if q["mesh"] is None:
            return out
        _sizes(gmsh, q, faces)
        gmsh.model.mesh.generate(2)
        n = sum(len(e) for e in gmsh.model.mesh.getElements(2)[1])
        if n > 4 * q["most"]:
            return {**out, "too many": n}
        gmsh.model.mesh.generate(3)
        if q["order"] == 2:
            gmsh.model.mesh.setOrder(2)
        by: dict[str, list[int]] = {}
        for t, name in solids:
            by.setdefault(name, []).append(t)
        for name, tags in by.items():
            gmsh.model.addPhysicalGroup(3, tags, name=name)
        for v in faces:
            gmsh.model.addPhysicalGroup(2, [v["number"]], name=f"face{v['number']}")
        gmsh.write(q["mesh"])
        return {**out, "seconds": time.perf_counter() - t0}
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    request, answer = (Path(p) for p in sys.argv[1:3])
    try:
        wish = json.loads(request.read_text(encoding="utf-8"))
        got = run_sheet(wish) if wish.get("sheet") else run(wish)
    except ImportError as e:
        sys.exit(f"import: {e}")
    except Exception as e:  # noqa: BLE001 - every failure of the kernel is one sentence for the caller
        sys.exit(f"{type(e).__name__}: {e}")
    answer.write_text(json.dumps(got), encoding="utf-8")
