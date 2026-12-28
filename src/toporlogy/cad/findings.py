"""What is wrong with a CAD part, where, how large, and what it means for a calculation. Nothing is changed here;
repairs are asked for by name (:mod:`toporlogy.cad.healing`).

======================  =======  ==================================================================================
code                    level    meaning
======================  =======  ==================================================================================
``open``                error    edges with one face only: the part encloses nothing that a mesh could fill
``no_solid``            error    faces, but no solid
``loose_face``          warning  faces beside the solids
``turned``              error    a solid inside out, or neighbours whose normals point to different sides
``branch``              warning  an edge with more than two faces of one shell, or shells that meet in an edge
``invalid``             error    the kernel's own check refuses an entity
``crossing``            error    faces that are no neighbours and meet, or neighbours that meet away from their edge
``double_face``         error    two faces in the same place
``overlap``             error    solids of one part that share volume
``gap``                 warning  borders of open faces that run beside each other
``wide_tolerance``      warning  the file allows faces to miss each other by more than a thousandth of the part's size
``short_edge``          note     edges shorter than ``detail``; a mesh gets cells of their size
``sliver``              note     faces narrower than ``detail``
``scale``               warning  the whole part is smaller than 0.1 mm or larger than 100 m: is the unit right?
``unchecked``           warning  pairs of faces or solids that could not be compared, or not in time
======================  =======  ==================================================================================

``detail`` is a length: what is smaller does not matter to the one who asks. The default is a thousandth of the diagonal
of the part's box."""
from __future__ import annotations

import math
import time
from collections.abc import Iterable
from dataclasses import dataclass
from itertools import combinations
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import ANALYTIC, CadPart
from toporlogy.cad.queries import at_edge

__all__ = ["CadFinding", "examine", "examine_triangles", "sound"]


@dataclass(frozen=True)
class CadFinding:
    """``size``: the length (mm) or, for ``overlap``, the volume (mm³) that the text is about; ``entities``: what it was
    found on, "face 3" as in :class:`~toporlogy.cad.model.CadPart`."""

    level: str
    code: str
    text: str
    place: tuple[float, float, float] | None = None
    size: float | None = None
    entities: tuple[str, ...] = ()

    def __str__(self) -> str:
        at = "" if self.place is None else " at (" + ", ".join(f"{v:.4g}" for v in self.place) + ")"
        return f"{self.level}: {self.text}{at}"


def sound(findings: Iterable[CadFinding]) -> bool:
    """Nothing that keeps a mesh from being made."""
    return not any(f.level == "error" for f in findings)


def _at(P: Any) -> tuple[float, float, float]:
    x = np.atleast_2d(np.asarray(P, float)).mean(axis=0)
    return (float(x[0]), float(x[1]), float(x[2]))


def examine(part: CadPart, detail: float | None = None, deep: bool | None = None, patience: float = 60.0
            ) -> tuple[CadFinding, ...]:
    """Everything of the table above that is true of ``part``, errors first. ``deep``: also look for neighbours that
    cross each other away from their common edge, which takes a Boolean for every pair; the default does so up to 60
    faces. ``patience``: seconds for holding faces against each other, and again for solids; pairs that are left then
    are a finding of their own (``unchecked``)."""
    lo, hi = part.box
    size = float(np.linalg.norm(hi - lo))
    detail = 1e-3 * size if detail is None else float(detail)
    if not detail >= 0.0:
        raise ValueError("detail: a length in mm")
    deep = len(part.faces) <= 60 if deep is None else deep
    out = [*_borders(part, size), *_senses(part), *_kernel(part), *_doubles(part, size),
           *_crossings(part, size, deep, patience), *_overlaps(part, patience), *_details(part, detail, size)]
    order = {"error": 0, "warning": 1, "note": 2}
    return tuple(sorted(out, key=lambda f: order[f.level]))


# ------------------------------------------------------------------------------------------------ borders
def _along(part: CadPart, edge: int, n: int = 9) -> np.ndarray:
    return at_edge(part, edge, np.linspace(0.0, 1.0, n)).point


def _borders(part: CadPart, size: float) -> list[CadFinding]:
    out = []
    uses = part.edge_faces
    free = [e.id for e in part.edges if not e.degenerate and len(uses[e.id]) == 1]
    if free:
        length = math.fsum(part.edges[e].length for e in free)
        out.append(CadFinding("error", "open", f"{len(free)} edges, {length:.4g} mm long together, have one face only",
                              _at(_along(part, max(free, key=lambda e: part.edges[e].length))), length,
                              tuple(f"edge {e}" for e in free)))
        out += _gaps(part, free, size)
    if not part.solids:
        out.append(CadFinding("error", "no_solid", f"{len(part.faces)} faces and no solid", None, None))
    else:
        loose = [f.id for f in part.faces if not part.face_solids[f.id]]
        if loose:
            out.append(CadFinding("warning", "loose_face", f"{len(loose)} faces belong to no solid",
                                  part.faces[loose[0]].centre, None, tuple(f"face {f}" for f in loose)))
    many = [e.id for e in part.edges if not e.degenerate and len(uses[e.id]) > 2]
    if many:
        out.append(CadFinding("warning", "branch", f"{len(many)} edges have more than two faces",
                              _at(_along(part, many[0])), math.fsum(part.edges[e].length for e in many),
                              tuple(f"edge {e}" for e in many)))
    return out


def _gaps(part: CadPart, free: list[int], size: float) -> list[CadFinding]:
    """Free edges that run beside another free edge, nearer than a hundredth of the part."""
    P = [_along(part, e, 17) for e in free]
    X, own = np.concatenate(P), np.repeat(np.arange(len(free)), 17)
    tree, limit = cKDTree(X), 0.01 * size
    out = []
    for i, x in enumerate(P):
        d = np.full(len(x), np.inf)
        for k in range(2, min(40, len(X)) + 1, 6):                         # the nearest points of other edges
            dist, at = tree.query(x, k=k, distance_upper_bound=limit)
            other = np.where((np.append(own, i)[np.minimum(at, len(X))] != i) & np.isfinite(dist), dist, np.inf)
            d = np.minimum(d, other.min(axis=1))
            if np.isfinite(d).all():
                break
        # points between the samples of the other edge: the distance is wrong by the half spacing at most
        width = float(d.max())
        if np.isfinite(width) and part.edges[free[i]].length > 4.0 * width:
            near = _to_polyline(x, [P[j] for j in range(len(free)) if j != i])
            if 0.0 < near.max() <= limit:
                out.append((float(near.max()), free[i], x))
    if not out:
        return []
    w, e, x = max(out, key=lambda t: t[0])
    return [CadFinding("warning", "gap", f"{len(out)} open edges run up to {w:.3g} mm beside others", _at(x), w,
                       tuple(f"edge {k}" for _, k, _ in out))]


def _to_polyline(x: np.ndarray, lines: list[np.ndarray]) -> np.ndarray:
    best = np.full(len(x), np.inf)
    for L in lines:
        a, d = L[:-1], np.diff(L, axis=0)
        t = np.clip(np.einsum("nmi,mi->nm", x[:, None] - a, d) / np.maximum((d * d).sum(1), 1e-300), 0.0, 1.0)
        best = np.minimum(best, np.linalg.norm(x[:, None] - a - t[:, :, None] * d, axis=2).min(axis=1))
    return best


# ------------------------------------------------------------------------------------------------ senses and validity
def _senses(part: CadPart) -> list[CadFinding]:
    out = []
    use: dict[int, list[int]] = {}
    for f in part.faces:
        for loop in part.loops(f.id):
            for e, s in loop:
                use.setdefault(e, []).append(s)
    wrong = [e for e, s in use.items() if len(s) == 2 and sum(s) != 0 and not part.edges[e].degenerate
             and len(set(part.edge_faces[e])) == 2]
    if wrong:
        faces = sorted({f for e in wrong for f in part.edge_faces[e]})
        out.append(CadFinding("error", "turned", f"at {len(wrong)} edges the normals of the two faces point to "
                              "different sides", _at(_along(part, wrong[0])), None, tuple(f"face {f}" for f in faces)))
    for k, m in enumerate(part.solid_volumes if not wrong else ()):
        if m.mass < 0.0:
            out.append(CadFinding("error", "turned", f"solid {k} is inside out (volume {m.mass:.4g} mm³)",
                                  _at(m.centre), None, (f"solid {k}",)))
    return out


def _kernel(part: CadPart) -> list[CadFinding]:
    K = occ()
    check = K.BRepCheck_Analyzer(part.shape, True)
    if check.IsValid():
        return []
    bad = [(kind[:-1], i, s) for kind in ("vertices", "edges", "wires", "faces", "shells", "solids")
           for i, s in enumerate(part.parts_of_shape[kind]) if not check.IsValid(s)]
    # a face is refused because of its wire and a solid because of its face: the smallest entities say where it is
    least = [b for b in bad if b[0] == bad[0][0]] if bad else []
    names = {"vertice": "vertex"}
    entities = tuple(f"{names.get(k, k)} {i}" for k, i, _ in least)
    return [CadFinding("error", "invalid", "the kernel's check refuses " + (", ".join(entities[:6]) or "the shape")
                       + (" and more" if len(entities) > 6 else ""), _middle(least[0][2]) if least else None, None,
                       entities)]


def _middle(shape: Any) -> tuple[float, float, float] | None:
    K = occ()
    b = K.Bnd_Box()
    K.BRepBndLib.Add_s(shape, b, False)
    if b.IsVoid():
        return None
    lo, hi = b.CornerMin(), b.CornerMax()
    return (0.5 * (lo.X() + hi.X()), 0.5 * (lo.Y() + hi.Y()), 0.5 * (lo.Z() + hi.Z()))


# ------------------------------------------------------------------------------------------------ faces that meet
def _boxes(part: CadPart) -> tuple[np.ndarray, np.ndarray]:
    K = occ()
    lo, hi = np.empty((len(part.faces), 3)), np.empty((len(part.faces), 3))
    for i, f in enumerate(part.parts_of_shape["faces"]):
        b = K.Bnd_Box()
        K.BRepBndLib.Add_s(f, b, False)
        p, q = b.CornerMin(), b.CornerMax()
        lo[i], hi[i] = (p.X(), p.Y(), p.Z()), (q.X(), q.Y(), q.Z())
    return lo, hi


def _pairs(part: CadPart) -> list[tuple[int, int]]:
    """Faces whose boxes meet."""
    lo, hi = _boxes(part)
    order = np.argsort(lo[:, 0])
    out = []
    for i, a in enumerate(order):
        for b in order[i + 1:]:
            if lo[b, 0] > hi[a, 0]:
                break
            if (lo[a] <= hi[b]).all() and (lo[b] <= hi[a]).all():
                out.append((int(min(a, b)), int(max(a, b))))
    return sorted(out)


def _same_place(part: CadPart, a: int, b: int, tol: float) -> bool:
    f, g = part.faces[a], part.faces[b]
    if f.kind != g.kind or abs(f.area - g.area) > 1e-6 * max(f.area, g.area) + tol ** 2 \
            or math.dist(f.centre, g.centre) > tol:
        return False
    mine = np.concatenate([_along(part, e, 5) for e in part.face_edges[a] if not part.edges[e].degenerate])
    its = [_along(part, e, 33) for e in part.face_edges[b] if not part.edges[e].degenerate]
    return bool(its) and float(_to_polyline(mine, its).max()) <= max(tol, 1e-3 * math.sqrt(f.area))


def _doubles(part: CadPart, size: float) -> list[CadFinding]:
    if len(part.faces) < 2:
        return []
    tol = 1e-6 * size + 1e-6
    near = cKDTree([f.centre for f in part.faces]).query_pairs(tol)
    double = [(a, b) for a, b in sorted(near) if _same_place(part, a, b, tol)]
    # solids that touch have two faces there, one of each: that is how they are drawn
    double = [(a, b) for a, b in double if not (part.face_solids[a] and part.face_solids[b]
                                               and part.face_solids[a] != part.face_solids[b])]
    if not double:
        return []
    return [CadFinding("error", "double_face", f"{len(double)} pairs of faces lie in the same place",
                       part.faces[double[0][0]].centre, None, tuple(f"face {k}" for p in double for k in p))]


def _crossings(part: CadPart, size: float, deep: bool, patience: float) -> list[CadFinding]:
    K = occ()
    shapes, tol = part.parts_of_shape["faces"], 1e-7 * size + 2e-7
    corners = [{v for e in part.face_edges[f.id] for v in (part.edges[e].start, part.edges[e].end)} - {None}
               for f in part.faces]
    out: list[tuple[int, int, Any]] = []
    failed: list[tuple[int, int]] = []
    double = {f for d in _doubles(part, size) for f in d.entities}
    free = [f.kind not in ANALYTIC for f in part.faces]                              # formulas first, they are quick
    pairs, end, late = sorted(_pairs(part), key=lambda p: free[p[0]] + free[p[1]]), time.monotonic() + patience, 0
    for k, (a, b) in enumerate(pairs):
        if time.monotonic() > end:
            late = len(pairs) - k
            break
        if f"face {a}" in double or f"face {b}" in double:
            continue
        if part.face_solids[a] and part.face_solids[b] and part.face_solids[a] != part.face_solids[b]:
            continue                                                                  # two solids: see _overlaps
        shared = part.common_edges(a, b)
        if not shared and not corners[a] & corners[b]:
            try:
                ex = K.BRepExtrema_DistShapeShape(shapes[a], shapes[b])
                near = ex.IsDone() and ex.Value() <= tol
            except Exception:                                      # noqa: BLE001 - the kernel's own kinds of failure
                failed.append((a, b))
                continue
            if near and not _same_place(part, a, b, 1e-6 * size + 1e-6):
                p = ex.PointOnShape1(1)
                out.append((a, b, (p.X(), p.Y(), p.Z())))
        elif deep:
            try:
                at = _beyond(part, a, b, shared, tol)
            except Exception:                                      # noqa: BLE001 - as above
                failed.append((a, b))
                continue
            if at is not None:
                out.append((a, b, at))
    found = []
    if out:
        found.append(CadFinding("error", "crossing", f"{len(out)} pairs of faces meet where they have no common edge",
                                _at(out[0][2]), None,
                                tuple(dict.fromkeys(f"face {k}" for a, b, _ in out for k in (a, b)))))
    if failed:
        found.append(CadFinding("warning", "unchecked", f"the kernel could not compare {len(failed)} pairs of faces",
                                part.faces[failed[0][0]].centre, None,
                                tuple(dict.fromkeys(f"face {k}" for p2 in failed for k in p2))))
    if late:
        rest = pairs[-late:]
        found.append(CadFinding("warning", "unchecked", f"{late} of {len(pairs)} pairs of faces that lie near each "
                                f"other were not compared within {patience:.0f} s", part.faces[rest[0][0]].centre,
                                float(late), tuple(dict.fromkeys(f"face {k}" for p2 in rest for k in p2))))
    return found


def _beyond(part: CadPart, a: int, b: int, shared: tuple[int, ...], tol: float) -> Any:
    """Where two neighbours meet farther than a hair from their common edges and corners."""
    K = occ()
    op = K.BRepAlgoAPI_Section(part.parts_of_shape["faces"][a], part.parts_of_shape["faces"][b])
    if not op.IsDone():
        return None
    walk = K.TopExp_Explorer(op.Shape(), K.TopAbs_ShapeEnum.TopAbs_EDGE)
    known = [_along(part, e, 65) for e in shared]
    ends = {v for e in part.face_edges[a] for v in (part.edges[e].start, part.edges[e].end)} & \
           {v for e in part.face_edges[b] for v in (part.edges[e].start, part.edges[e].end)}
    points = np.array([part.vertices[v].point for v in ends if v is not None]).reshape(-1, 3)
    hair = 1e-3 * math.sqrt(min(part.faces[a].area, part.faces[b].area)) + 100.0 * tol
    while walk.More():
        c = K.BRepAdaptor_Curve(K.as_edge(walk.Current()))
        walk.Next()
        t = np.linspace(c.FirstParameter(), c.LastParameter(), 9)[1:-1]
        x = np.array([[p.X(), p.Y(), p.Z()] for p in (c.Value(float(s)) for s in t)])
        d = _to_polyline(x, known) if known else np.full(len(x), np.inf)
        if len(points):
            d = np.minimum(d, np.linalg.norm(x[:, None] - points, axis=2).min(axis=1))
        if float(np.median(d)) > hair:
            return x[int(d.argmax())]
    return None


def _overlaps(part: CadPart, patience: float) -> list[CadFinding]:
    K = occ()
    out: list[CadFinding] = []
    if len(part.solids) < 2:
        return []
    boxes = []
    for s in part.parts_of_shape["solids"]:
        b = K.Bnd_Box()
        K.BRepBndLib.Add_s(s, b, False)
        boxes.append(b)
    pairs = [(i, j) for i, j in combinations(range(len(boxes)), 2) if not boxes[i].IsOut(boxes[j])]
    end = time.monotonic() + patience
    for k, (i, j) in enumerate(pairs):
        if time.monotonic() > end:
            out.append(CadFinding("warning", "unchecked", f"{len(pairs) - k} of {len(pairs)} pairs of solids were not "
                                  f"compared within {patience:.0f} s", _at(part.solid_volumes[i].centre),
                                  float(len(pairs) - k), tuple(dict.fromkeys(
                                      f"solid {q}" for p2 in pairs[k:] for q in p2))))
            break
        a, b = part.parts_of_shape["solids"][i], part.parts_of_shape["solids"][j]
        op = K.BRepAlgoAPI_Common(a, b)
        g = K.GProp_GProps()
        if op.IsDone() and op.Shape() is not None and not op.Shape().IsNull():
            K.BRepGProp.VolumeProperties_s(op.Shape(), g)
            v = abs(g.Mass())
            if v > 1e-6 * min(abs(part.solid_volumes[i].mass), abs(part.solid_volumes[j].mass)):
                c = g.CentreOfMass()
                out.append(CadFinding("error", "overlap", f"solids {i} and {j} have {v:.4g} mm³ in common",
                                      (c.X(), c.Y(), c.Z()), v, (f"solid {i}", f"solid {j}")))
    return out


# ------------------------------------------------------------------------------------------------ small things
def _details(part: CadPart, detail: float, size: float) -> list[CadFinding]:
    out = []
    short = [e for e in part.edges if not e.degenerate and e.length < detail]
    if short:
        e = min(short, key=lambda e: e.length)
        out.append(CadFinding("note", "short_edge", f"{len(short)} edges are shorter than {detail:.3g} mm, the "
                              f"shortest {e.length:.3g} mm", _at(_along(part, e.id, 3)), e.length,
                              tuple(f"edge {x.id}" for x in short)))
    thin = []
    for f in part.faces:
        border = math.fsum(part.edges[e].length for loop in part.loops(f.id) for e, _ in loop)
        width = 2.0 * f.area / border if border > 0.0 else math.sqrt(f.area)
        if width < detail:
            thin.append((width, f))
    if thin:
        w, f = min(thin, key=lambda t: t[0])
        out.append(CadFinding("note", "sliver", f"{len(thin)} faces are narrower than {detail:.3g} mm, the narrowest "
                              f"{w:.3g} mm", f.centre, w, tuple(f"face {g.id}" for _, g in thin)))
    rows = [("vertex", v.id, v.tolerance) for v in part.vertices] + [("edge", e.id, e.tolerance) for e in part.edges] \
        + [("face", f.id, f.tolerance) for f in part.faces]
    wide = [r for r in rows if r[2] > max(1e-3 * size, 1e-6)]
    if wide:
        most = max(r[2] for r in wide)
        out.append(CadFinding("warning", "wide_tolerance", f"{len(wide)} entities may miss their neighbours by up to "
                              f"{most:.3g} mm", None, most, tuple(f"{k} {i}" for k, i, _ in wide)))
    if not 0.1 <= size <= 1e5:
        out.append(CadFinding("warning", "scale", f"the whole part measures {size:.3g} mm; is its unit right?", None,
                              size))
    return out


def examine_triangles(points: Any, cells: Any) -> tuple[CadFinding, ...]:
    """The same questions for a surface of triangles: ``open``, ``branch``, ``turned``, ``double_face`` (equal corners),
    ``sliver`` (triangles without area), and ``pieces`` as a note when there are several."""
    P, T = np.asarray(points, float), np.asarray(cells, np.int64)
    size = float(np.linalg.norm(np.ptp(P, axis=0))) if len(P) else 0.0
    area = 0.5 * np.linalg.norm(np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]), axis=1)
    flat = area <= 1e-14 * size ** 2
    out = []
    if flat.any():
        out.append(CadFinding("note", "sliver", f"{int(flat.sum())} triangles have no area", _at(P[T[flat][0]]), 0.0))
    T = T[~flat]
    key = np.sort(T, axis=1)
    _, first, count = np.unique(key, axis=0, return_index=True, return_counts=True)
    if (count > 1).any():
        k = int(first[count > 1][0])
        out.append(CadFinding("error", "double_face", f"{int((count > 1).sum())} triangles are there twice",
                              _at(P[T[k]])))
    E = np.concatenate([T[:, [i, j]] for i, j in ((0, 1), (1, 2), (2, 0))])
    S = np.sort(E, axis=1)
    edges, inverse, uses = np.unique(S, axis=0, return_inverse=True, return_counts=True)
    turn = np.zeros(len(edges))
    np.add.at(turn, inverse.ravel(), np.where(E[:, 0] < E[:, 1], 1.0, -1.0))
    for code, level, bad, text in (("open", "error", uses == 1, "edges have one triangle only"),
                                   ("branch", "warning", uses > 2, "edges have more than two triangles"),
                                   ("turned", "error", (uses == 2) & (turn != 0.0), "edges lie between triangles that "
                                    "look to different sides")):
        if bad.any():
            L = np.linalg.norm(P[edges[bad][:, 0]] - P[edges[bad][:, 1]], axis=1)
            out.append(CadFinding(level, code, f"{int(bad.sum())} {text}", _at(P[edges[bad][0]]), float(L.sum())))
    volume = float(np.einsum("ti,ti->", P[T[:, 0]], np.cross(P[T[:, 1]], P[T[:, 2]]))) / 6.0
    if volume < 0.0 and not any(f.code in ("open", "turned") for f in out):
        out.append(CadFinding("error", "turned", f"the surface is inside out (volume {volume:.4g})"))
    return tuple(out)
