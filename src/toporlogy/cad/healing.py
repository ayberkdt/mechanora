"""Repairs of CAD parts: each one asked for by name, each one written down, none of them silent.

    r = repair(part, most=0.05, sew=0.03, turn=True)      # surfaces may move by 0.05 mm at most
    r.part, r.steps                                       # the repaired part; what each step touched and moved
    r.names                                               # which named faces are still known, and which are not

``part`` itself is never changed. Nothing is done that was not asked for, and a step that finds nothing to do says so.
After every step the new surfaces are held against the old ones: when some place moved farther than ``most``, or when
the part has an error that it did not have before, the repair is refused (:class:`NotRepaired`) and nothing is given
back. What a repair does to volume and area is always reported, because that is what a calculation will feel.

=================  =================================================================================================
wish               what it does
=================  =================================================================================================
``sew``            joins free borders that lie within this distance, and makes a solid of a surface that is closed
``lids``           closes flat openings: free borders that lie in one plane get a face there
``turn``           lets all normals point out of the material
``unify``          makes one face of neighbours on one surface, and one edge of pieces of one line; nothing moves
``doubles``        leaves out the second of two faces in one place
``fins``           leaves out faces with a free border, one after the other, until only closed surfaces are left
``loose``          leaves out faces that belong to no solid
``short_edges``    lets edges shorter than this shrink to a corner; the edge of a narrow face needs ``slivers``
``slivers``        lets faces narrower than this vanish; their neighbours are extended until they meet
``join``           makes one solid of solids that overlap or touch
=================  =================================================================================================

**What is not repaired.** Faces that cross each other: nothing in the file says which side is meant. A wide tolerance:
the file says that it does not know better. A wrong unit: say it when you read the file. Features are left out in
:mod:`toporlogy.cad.simplify`, which is no repair."""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.cad.findings import CadFinding, examine
from toporlogy.cad.identity import find_again, remember
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.queries import at_face, nearest_on

__all__ = ["CadChange", "NotRepaired", "Repaired", "RepairStep", "change_of", "repair"]


@dataclass(frozen=True)
class CadChange:
    """From one part to another. ``farthest``: the largest distance found between a place on one surface and the other
    surface (mm), looked for at ``places`` places on the faces that are not the same; ``volume`` (mm³), ``area`` (mm²):
    after less before."""

    farthest: float
    at: tuple[float, float, float] | None
    volume: float
    area: float
    places: int


@dataclass(frozen=True)
class RepairStep:
    """``wish``: its name and size; ``did``: a sentence; ``touched``: how many entities; ``counts``: faces and edges
    before and after."""

    wish: str
    did: str
    touched: int
    change: CadChange
    counts: tuple[int, int, int, int]

    def __str__(self) -> str:
        c = self.change
        return (f"{self.wish}: {self.did}; surfaces moved by {c.farthest:.3g} mm at most, volume {c.volume:+.4g} mm3, "
                f"area {c.area:+.4g} mm2")


@dataclass(frozen=True)
class Repaired:
    """``left``: findings that are still there; ``names``: state of every named face ("found" or why not)."""

    part: CadPart
    steps: tuple[RepairStep, ...]
    left: tuple[CadFinding, ...]
    names: Mapping[str, str] = field(default_factory=dict)

    def __str__(self) -> str:
        return "\n".join(map(str, self.steps))


class NotRepaired(ValueError):
    """A step moved more than was allowed or made something worse. ``steps``: what was done up to there."""

    def __init__(self, says: str, steps: Sequence[RepairStep]) -> None:
        super().__init__(says)
        self.steps = tuple(steps)


def change_of(old: CadPart, new: CadPart, places: int = 24) -> CadChange:
    """How far two parts are from each other. Faces that both have are left out."""
    A, B = (p.parts_of_shape["faces"] for p in (old, new))
    known = {hash(s): s for s in A}
    same = {hash(s) for s in B if hash(s) in known and known[hash(s)].IsSame(s)}
    best, at, n = 0.0, None, 0
    for one, other in ((old, new), (new, old)):
        faces = [f.id for f, s in zip(one.faces, one.parts_of_shape["faces"], strict=True) if hash(s) not in same]
        if not faces or not other.faces:
            continue
        P = _places_of(one, faces, places)
        got = nearest_on(other, P, signed=False)
        k = int(got.distance.argmax())
        n += len(P)
        if got.distance[k] > best:
            best, at = float(got.distance[k]), (float(P[k, 0]), float(P[k, 1]), float(P[k, 2]))
    volume = (new.volume if new.solids else 0.0) - (old.volume if old.solids else 0.0)
    return CadChange(best, at, volume, new.area - old.area, n)


def _places_of(part: CadPart, faces: Sequence[int], n: int) -> np.ndarray:
    """Places inside the faces and along their edges."""
    from toporlogy.cad.adjacency import _places
    from toporlogy.cad.queries import at_edge
    out = [np.array([part.faces[f].centre for f in faces if part.faces[f].kind == "plane"]).reshape(-1, 3)]
    for f in faces:
        P = _places(part, f, n)
        out.append(P if len(P) else np.empty((0, 3)))
    for e in sorted({e for f in faces for e in part.face_edges[f] if not part.edges[e].degenerate}):
        out.append(at_edge(part, e, np.linspace(0.0, 1.0, 5)).point)
    P = np.concatenate(out)
    # the centre of a face with an opening can lie beside it
    keep = nearest_on(part, P, signed=False).distance < 1e-6 * float(np.linalg.norm(part.box[1] - part.box[0])) + 1e-6
    return np.asarray(P[keep])


def repair(part: CadPart, most: float, *, sew: float | None = None, lids: bool = False, turn: bool = False,
           doubles: bool = False, fins: bool = False, loose: bool = False, unify: bool = False,
           short_edges: float | None = None, slivers: float | None = None, join: bool = False) -> Repaired:
    """The part after the wishes, in the order of the table. ``most``: no place of a surface may move farther (mm);
    where faces are left out or put in, the way to the next surface counts for ``lids`` and ``slivers`` only."""
    if not (most >= 0.0 and math.isfinite(most)):
        raise ValueError("most: how far a surface may move, in mm")
    todo: list[tuple[str, Callable[[CadPart], tuple[Any, int, str]], bool]] = []
    for name, size in (("sew", sew), ("short_edges", short_edges), ("slivers", slivers)):
        if size is not None and not (size > 0.0 and math.isfinite(size)):
            raise ValueError(f"{name}: a length in mm")
    if doubles:
        todo.append(("doubles", _doubles, False))
    if fins:
        todo.append(("fins", _fins, False))
    if loose:
        todo.append(("loose", _loose, False))
    if sew is not None:
        todo.append((f"sew {sew:g}", lambda p: _sew(p, sew), True))
    if lids:
        todo.append(("lids", _lids, False))
    if turn:
        todo.append(("turn", _turn, True))
    if unify:
        todo.append(("unify", _unify, True))
    if short_edges is not None:
        todo.append((f"short_edges {short_edges:g}", lambda p: _short(p, short_edges), True))
    if slivers is not None:
        todo.append((f"slivers {slivers:g}", lambda p: _slivers(p, slivers), True))
    if join:
        todo.append(("join", _join, False))
    if not todo:
        raise ValueError("no wish: nothing is repaired unless it is asked for")
    names = {f.name: f.id for f in part.faces if f.name is not None}
    before = {f.code for f in examine(part) if f.level == "error"}
    now = part
    steps: list[RepairStep] = []
    for wish, do, moves in todo:
        shape, touched, did = do(now)
        new = now if shape is None else cad_part(shape, part.name)
        change = change_of(now, new) if shape is not None else CadChange(0.0, None, 0.0, 0.0, 0)
        steps.append(RepairStep(wish, did, touched, change, (len(now.faces), len(new.faces), len(now.edges),
                                                             len(new.edges))))
        if moves and change.farthest > most:
            raise NotRepaired(f"{part.name}: {wish} would move a surface by {change.farthest:.4g} mm near {change.at}; "
                              f"{most:g} mm were allowed", steps)
        now = new
    left = examine(now)
    worse = {f.code for f in left if f.level == "error"} - before
    if worse:
        raise NotRepaired(f"{part.name}: the repair made a new error: " + "; ".join(
            f.text for f in left if f.code in worse), steps)
    states: dict[str, str] = {}
    if names:
        now, states = _carried(part, now, names)
    return Repaired(now, tuple(steps), left, states)


def _carried(old: CadPart, new: CadPart, names: Mapping[str, int]) -> tuple[CadPart, dict[str, str]]:
    """Names go to faces that are the same, or that are found again; the others are said to be lost."""
    A, B = old.parts_of_shape["faces"], new.parts_of_shape["faces"]
    at: dict[int, str] = {}
    states = {}
    for name, i in names.items():
        j = next((k for k, s in enumerate(B) if s.IsSame(A[i])), None)
        if j is not None:
            at[j], states[name] = name, "found"
    missing = {n: i for n, i in names.items() if n not in states}
    if missing:
        for n, f in find_again(remember(old, missing), new).items():
            states[n] = f.state if f.face is None or f.face not in at else "disputed"
            if states[n] == "found" and f.face is not None:
                at[f.face] = n
    return new.named(at), states


# ------------------------------------------------------------------------------------------------ steps
def _solid(shape: Any) -> Any:
    """Solids of the closed shells of a shape, the normals out of the material; other faces stay beside them."""
    K = occ()
    shells: list[Any] = []
    rest: list[Any] = []
    walk = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_SHELL)
    while walk.More():
        s = K.as_shell(walk.Current())
        (shells if K.BRep_Tool.IsClosed_s(s) else rest).append(s)
        walk.Next()
    single = K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_FACE, K.TopAbs_ShapeEnum.TopAbs_SHELL)
    while single.More():
        rest.append(single.Current())
        single.Next()
    solids = []
    for s in shells:
        fix = K.ShapeFix_Shell(s)
        fix.FixFaceOrientation(s, True, False)
        solids.append(K.ShapeFix_Solid().SolidFromShell(fix.Shell()))
    return _put_together([*solids, *rest])


def _put_together(shapes: Sequence[Any]) -> Any:
    K = occ()
    if len(shapes) == 1:
        return shapes[0]
    out, b = K.TopoDS_Compound(), K.TopoDS_Builder()
    b.MakeCompound(out)
    for s in shapes:
        b.Add(out, s)
    return out


def _sewn(faces: Sequence[Any], tol: float) -> tuple[Any, int]:
    K = occ()
    s = K.BRepBuilderAPI_Sewing(float(tol))
    for f in faces:
        s.Add(f)
    s.Perform()
    return s.SewedShape(), s.NbContigousEdges()


def _free(part: CadPart) -> list[int]:
    return [e.id for e in part.edges if not e.degenerate and len(part.edge_faces[e.id]) == 1]


def _sew(part: CadPart, gap: float) -> tuple[Any, int, str]:
    free = _free(part)
    if not free:
        return None, 0, "no free border"
    shape, _ = _sewn(part.parts_of_shape["faces"], gap)
    out = _solid(shape)
    left = len(_free(cad_part(out, part.name)))
    return out, len(free) - left, f"{len(free)} free borders before, {left} after"


def _lids(part: CadPart) -> tuple[Any, int, str]:
    """A plane face for every closed way of free edges that lies in one plane."""
    K = occ()
    free = set(_free(part))
    if not free:
        return None, 0, "no opening"
    lids = []
    while free:
        way = [min(free)]
        free.discard(way[0])
        end = part.edges[way[0]].end
        while end is not None:
            k = next((e for e in part.vertex_edges[end] if e in free), None)
            if k is None:
                break
            free.discard(k)
            way.append(k)
            end = part.edges[k].end if part.edges[k].start == end else part.edges[k].start
        wire = K.BRepBuilderAPI_MakeWire()
        for e in way:
            wire.Add(K.as_edge(part.parts_of_shape["edges"][e]))
        if not wire.IsDone() or not wire.Wire().Closed():
            continue
        face = K.BRepBuilderAPI_MakeFace(wire.Wire(), True)
        if face.IsDone():
            lids.append(face.Face())
    if not lids:
        return None, 0, "no opening that is closed and flat"
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    shape, _ = _sewn([*part.parts_of_shape["faces"], *lids], 1e-6 * size)
    return _solid(shape), len(lids), f"{len(lids)} flat openings closed"


def _turn(part: CadPart) -> tuple[Any, int, str]:
    from toporlogy.cad.findings import _senses
    if not _senses(part):
        return None, 0, "all normals point out of the material"
    # the solids give up their shells: the senses inside them are what is wrong
    shape, _ = _sewn([f for s in part.shells for f in (part.parts_of_shape["faces"][i] for i, _ in s.faces)] or
                     part.parts_of_shape["faces"], 1e-6 * float(np.linalg.norm(part.box[1] - part.box[0])))
    out = _solid(shape)
    new = cad_part(out, part.name)
    turned = 0
    for f in part.faces:                                              # the same face is the one with the same middle
        g = min(new.faces, key=lambda x, f=f: math.dist(x.centre, f.centre) + abs(x.area - f.area))  # type: ignore[misc]
        at = np.array([f.centre])
        turned += float(at_face(part, f.id, at).normal[0] @ at_face(new, g.id, at).normal[0]) < 0.0
    return out, turned, f"normals of {turned} faces turned"


def _unify(part: CadPart) -> tuple[Any, int, str]:
    K = occ()
    u = K.ShapeUpgrade_UnifySameDomain(part.shape, True, True, False)
    u.Build()
    new = cad_part(u.Shape(), part.name)
    f, e = len(part.faces) - len(new.faces), len(part.edges) - len(new.edges)
    return (u.Shape(), f + e, f"{f} faces and {e} edges fewer") if f + e else (None, 0, "nothing lies on one surface")


def _doubles(part: CadPart) -> tuple[Any, int, str]:
    from toporlogy.cad.findings import _doubles as found
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    pairs = [tuple(int(e.split()[1]) for e in f.entities) for f in found(part, size)]
    if not pairs:
        return None, 0, "no face twice"
    # of two, the one goes that belongs to no solid, or else the later one
    drop = {b if part.face_solids[a] or not part.face_solids[b] else a for a, b in pairs}
    return _without(part, drop), len(drop), f"{len(drop)} faces left out that were there twice"


def _loose(part: CadPart) -> tuple[Any, int, str]:
    drop = {f.id for f in part.faces if not part.face_solids[f.id]} if part.solids else set()
    if not drop:
        return None, 0, "no face beside the solids"
    return _without(part, drop), len(drop), f"{len(drop)} faces beside the solids left out"


def _fins(part: CadPart) -> tuple[Any, int, str]:
    free, drop = set(_free(part)), set()
    count = [len(f) for f in part.edge_faces]
    todo = [f.id for f in part.faces if any(e in free for e in part.face_edges[f.id])]
    while todo:
        f = todo.pop()
        if f in drop or part.face_solids[f]:
            continue
        drop.add(f)
        for e in part.face_edges[f]:
            count[e] -= 1
            if count[e] == 1:                                                             # its neighbour hangs free now
                todo += [g for g in part.edge_faces[e] if g not in drop]
    if not drop:
        return None, 0, "no face with a free border"
    if len(drop) == len(part.faces):
        return None, 0, "nothing here is closed: without the open faces nothing would be left"
    return _without(part, drop), len(drop), f"{len(drop)} faces with a free border left out"


def _without(part: CadPart, drop: set[int]) -> Any:
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    own = {f for s in part.solids for f in part.solid_faces(s.id)}
    if part.solids and not own & drop:                                                 # the solids stay as they are
        stay = [part.parts_of_shape["faces"][f.id] for f in part.faces if f.id not in own and f.id not in drop]
        return _put_together([*part.parts_of_shape["solids"], *stay])
    shape, _ = _sewn([s for i, s in enumerate(part.parts_of_shape["faces"]) if i not in drop], 1e-7 * size)
    return _solid(shape)


def _short(part: CadPart, length: float) -> tuple[Any, int, str]:
    K = occ()
    short = [e.id for e in part.edges if not e.degenerate and e.length < length]
    if not short:
        return None, 0, f"no edge shorter than {length:g} mm"
    w = K.ShapeFix_Wireframe(part.shape)
    w.SetPrecision(float(length))
    w.SetMaxTolerance(float(length))
    w.ModeDropSmallEdges = True
    w.FixSmallEdges()
    w.FixWireGaps()
    new = cad_part(w.Shape(), part.name)
    left = sum(not e.degenerate and e.length < length for e in new.edges)
    return w.Shape(), len(short) - left, f"{len(short)} edges shorter than {length:g} mm before, {left} after"


def _slivers(part: CadPart, width: float) -> tuple[Any, int, str]:
    from toporlogy.cad.findings import _details
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    drop = sorted({int(e.split()[1]) for f in _details(part, width, size) if f.code == "sliver" for e in f.entities})
    if not drop:
        return None, 0, f"no face narrower than {width:g} mm"
    shape = without_faces(part, drop)
    if shape is None:
        return None, 0, f"{len(drop)} faces narrower than {width:g} mm; their neighbours do not meet without them"
    return shape, len(drop), f"{len(drop)} faces narrower than {width:g} mm left out, their neighbours extended"


def _join(part: CadPart) -> tuple[Any, int, str]:
    K = occ()
    solids = part.parts_of_shape["solids"]
    if len(solids) < 2:
        return None, 0, "one solid already"
    a = solids[0]
    for b in solids[1:]:
        a = K.BRepAlgoAPI_Fuse(a, b).Shape()
    u = K.ShapeUpgrade_UnifySameDomain(a, True, True, False)
    u.Build()
    return u.Shape(), len(solids), f"{len(solids)} solids made one"


def without_faces(part: CadPart, faces: Sequence[int]) -> Any | None:
    """The shape without some faces of its solids, the faces around them extended until they meet; None when the kernel
    finds no way to do that. Where an edge between two faces of one surface ends at such a face (the seam of a half
    cylinder that a hole cuts), the kernel leaves everything as it is; the faces of one surface are joined first
    then."""
    K = occ()

    def without(shape: Any, drop: Sequence[Any]) -> Any | None:
        d = K.BRepAlgoAPI_Defeaturing()
        d.SetShape(shape)
        for f in drop:
            d.AddFaceToRemove(f)
        d.SetRunParallel(False)
        d.Build()
        if not d.IsDone() or d.Shape() is None or d.Shape().IsNull():
            return None
        left = cad_part(d.Shape(), part.name).parts_of_shape["faces"]
        return None if any(x.IsSame(f) for x in left for f in drop) else d.Shape()
    own = [part.parts_of_shape["faces"][f] for f in faces]
    got = without(part.shape, own)
    if got is not None:
        return got
    u = K.ShapeUpgrade_UnifySameDomain(part.shape, True, True, False)
    u.Build()
    after = [list(u.History().Modified(f)) or [f] for f in own]
    return without(u.Shape(), [K.as_face(f) for q in after for f in q])
