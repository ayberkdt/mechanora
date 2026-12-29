"""A part cut into pieces by planes.

    p = cut_into_pieces(part, [((80, 0, 0), (1, 0, 0)), ((160, 0, 0), (1, 0, 0))])
    p.pieces[1].volume, p.cuts                         # which two pieces share which faces
    p.images[4]                                        # where face 4 of the part has gone: (piece, face), ...

The pieces are solids of their own, in the order along the first normal. A face of the part keeps its name in every
piece in which it has one image. ``cuts`` tells for every pair of pieces that touch the faces at which they were one."""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part

__all__ = ["CutParts", "cut_into_pieces"]


@dataclass(frozen=True, eq=False)
class CutParts:
    """``images[face]``: the places (piece, face) of a face of the ``part``; ``cuts``: (piece, face, piece, face), the
    two sides of a cut."""

    part: CadPart
    pieces: tuple[CadPart, ...]
    images: tuple[tuple[tuple[int, int], ...], ...]
    cuts: tuple[tuple[int, int, int, int], ...]


def cut_into_pieces(part: CadPart, planes: Sequence[tuple[Any, Any]]) -> CutParts:
    """Cut by planes, each a point and a normal, through the whole part."""
    if not part.solids or not planes:
        raise ValueError(f"{part.name}: a solid and at least one plane are needed")
    K = occ()
    lo, hi = part.box
    size = float(np.linalg.norm(hi - lo))
    tools, way = [], None
    for o, n in planes:
        p, d = np.asarray(o, float), np.asarray(n, float)
        if d.shape != (3,) or not np.linalg.norm(d) > 0.0:
            raise ValueError(f"a normal of three numbers is needed, got {n!r}")
        d = d / np.linalg.norm(d)
        way = d if way is None else way
        c = 0.5 * (lo + hi)
        c = c - float((c - p) @ d) * d
        x = np.cross(d, np.eye(3)[np.abs(d).argmin()])
        plane = K.gp_Pln(K.gp_Ax3(K.gp_Pnt(*c.tolist()), K.gp_Dir(*d.tolist()), K.gp_Dir(*x.tolist())))
        tools.append(K.BRepBuilderAPI_MakeFace(plane, -size, size, -size, size).Face())
    assert way is not None
    s = K.BRepAlgoAPI_Splitter()
    s.SetArguments(K.shape_list([part.shape]))
    s.SetTools(K.shape_list(tools))
    s.Build()
    if not s.IsDone():
        raise RuntimeError(f"{part.name}: the kernel could not cut the part")
    solids = []
    walk = K.TopExp_Explorer(s.Shape(), K.TopAbs_ShapeEnum.TopAbs_SOLID)
    while walk.More():
        solids.append(cad_part(walk.Current(), part.name))
        walk.Next()
    solids.sort(key=lambda q: float(_centre(q) @ way))
    if abs(sum(q.volume for q in solids) / part.volume - 1.0) > 1e-9:
        raise RuntimeError(f"{part.name}: the pieces have another volume than the part")
    where: dict[int, list[tuple[int, int]]] = {}
    for i, q in enumerate(solids):
        for k, f in enumerate(q.parts_of_shape["faces"]):
            where.setdefault(hash(f), []).append((i, k))
    images = []
    for f in part.parts_of_shape["faces"]:
        got = list(s.Modified(f))
        shapes = got if got else [] if s.IsDeleted(f) else [f]
        images.append(tuple(sorted({q for g in shapes for q in where.get(hash(g), [])})))
    cuts = tuple((a[0], a[1], b[0], b[1]) for v in where.values() if len(v) == 2 for a, b in [sorted(v)])
    names: list[dict[int, str]] = [{} for _ in solids]
    for face, at in zip(part.faces, images, strict=True):
        if face.name is not None:
            for i in {i for i, _ in at}:
                own = [k for j, k in at if j == i]
                if len(own) == 1:
                    names[i][own[0]] = face.name
    pieces = tuple(replace(q.named(n) if n else q, name=f"{part.name} {i + 1}") for i, (q, n) in enumerate(
        zip(solids, names, strict=True)))
    return CutParts(part, pieces, tuple(images), cuts)


def _centre(p: CadPart) -> np.ndarray:
    lo, hi = p.box
    return np.asarray(0.5 * (lo + hi))
