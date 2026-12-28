"""Faces that are found again after the drawing changed, or not.

"face 7" is a number of the kernel: after a change of a dimension it can be another face, and a load on it would move
without a word. :func:`remember` keeps what the faces with a role are and how the part looked around them;
:func:`find_again` looks for them in a changed part and answers for each one with a state:

=============  =====================================================================================================
``found``      one face, clearly nearer to the remembered one than any other, in the same surroundings
``ambiguous``  several faces come into question, or the face moved so far that it could be its twin
``divided``    the surface of the face is now in more pieces than before
``joined``     the surface of the face now carries fewer faces than before: it grew together with another one
``lost``       nothing resembles it
``disputed``   the names of the drawing program and the geometry point to different faces
=============  =====================================================================================================

Only ``found`` is ever bound. :meth:`FaceMemory.bind` raises :class:`FacesLost` with all the answers when one face is
not; the caller shows them to somebody or gives up.

**How.** Faces are compared by kind, side of the material, direction, size, radius, place in the part's box, number of
borders, and what they border on (:meth:`~toporlogy.cad.adjacency.FaceGraph.words`). The likeness of two faces is then
mixed with that of their neighbours, a few times over, so that surroundings count; the best assignment of all faces at
once follows from these numbers. A face is found when the assignment gives it one face, when any other is at least three
times less alike from both sides, when its surface carries as many faces as before, and when it moved less than 40 % of
the way to its nearest twin. Twins are faces that look the same but for their place; they are held apart by this last
condition alone.

**Names.** FreeCAD names faces by how they were made (since version 1.0) and keeps these names when a dimension changes.
Given for both parts they decide; the geometry only has to agree on the kind of face.

**What geometry cannot tell.** Two equal holes that change places. Nothing in the shape shows it."""
from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from toporlogy.cad.adjacency import FaceGraph, true_form
from toporlogy.cad.model import CadPart

__all__ = ["FaceFound", "FaceMemory", "FacesLost", "find_again", "remember"]

RATIO, LEAST, TWIN = 3.0, 1e-3, 0.4                     # second best, smallest likeness, way to the nearest twin
_AXIAL = ("cylinder", "cone", "torus")


class FacesLost(ValueError):
    """Some faces were not found. ``answers``: what was found for every role."""

    def __init__(self, answers: Mapping[str, FaceFound]) -> None:
        self.answers = dict(answers)
        bad = [f"{k}: {a.says}" for k, a in answers.items() if a.state != "found"]
        super().__init__("; ".join(bad))


@dataclass(frozen=True)
class FaceFound:
    """``face``: its number when the state is "found"; ``candidates``: faces that come into question with their
    likeness; ``confidence``: 0 to 1, one less the likeness of the second best over that of the best; ``how``: "name" or
    "geometry"; ``says``: a sentence."""

    role: str
    state: str
    face: int | None
    candidates: tuple[tuple[int, float], ...]
    confidence: float
    how: str
    says: str


@dataclass(frozen=True)
class _Look:
    """What is compared of a face; numbers relative to the part."""

    kind: str
    inside: bool | None
    way: tuple[float, float, float] | None
    place: tuple[float, float, float]
    size: float
    radius: float | None
    borders: int
    words: tuple[tuple[str, str, int], ...]
    beside: tuple[tuple[str, int], ...]
    sheet: int                                                       # how many faces lie on the same surface


@dataclass(frozen=True)
class FaceMemory:
    """``roles``: name of a role to the number of its face in the remembered part. :meth:`to_json` and :meth:`from_json`
    keep it beside a study."""

    roles: Mapping[str, int]
    looks: tuple[_Look, ...]
    fingerprint: str
    names: tuple[str, ...] | None = None
    notes: Mapping[str, str] = field(default_factory=dict)

    def find(self, part: CadPart, names: Sequence[str] | None = None) -> dict[str, FaceFound]:
        return find_again(self, part, names)

    def bind(self, part: CadPart, names: Sequence[str] | None = None) -> CadPart:
        """``part`` with the roles as names of its faces; :class:`FacesLost` unless every one was found."""
        got = find_again(self, part, names)
        if any(a.state != "found" for a in got.values()):
            raise FacesLost(got)
        return part.named({a.face: k for k, a in got.items() if a.face is not None})

    def to_json(self, path: str | Path) -> Path:
        rows = [{**vars(x), "words": [list(w) for w in x.words], "beside": [list(b) for b in x.beside]}
                for x in self.looks]
        Path(path).write_text(json.dumps({"roles": dict(self.roles), "fingerprint": self.fingerprint, "looks": rows,
                                          "names": self.names, "notes": dict(self.notes)}, indent=1), encoding="utf-8")
        return Path(path)

    @classmethod
    def from_json(cls, path: str | Path) -> FaceMemory:
        d = json.loads(Path(path).read_text(encoding="utf-8"))
        looks = tuple(_Look(**{**r, "way": None if r["way"] is None else tuple(r["way"]), "place": tuple(r["place"]),
                               "words": tuple(tuple(w) for w in r["words"]),
                               "beside": tuple(tuple(b) for b in r["beside"])}) for r in d["looks"])
        return cls(d["roles"], looks, d["fingerprint"], None if d["names"] is None else tuple(d["names"]), d["notes"])


def _looks(part: CadPart) -> tuple[_Look, ...]:
    g = FaceGraph(part)
    lo, hi = part.box
    size = float(np.linalg.norm(hi - lo))
    span = np.maximum(hi - lo, 1e-9 * size)
    forms = [true_form(part, f.id) for f in part.faces]
    sheets = _sheets(part, forms, 1e-6 * size)
    out = []
    for f, form in zip(part.faces, forms, strict=True):
        way = None
        if form.kind == "plane" and form.axis is not None:
            # a recognised spline has a normal of its own sense; the face knows which side is out
            from toporlogy.cad.queries import at_face
            n = at_face(part, f.id, np.array([f.centre])).normal[0]
            way = (float(n[0]), float(n[1]), float(n[2]))
        elif form.kind in _AXIAL and form.axis is not None:
            way = form.axis
        c = (np.asarray(f.centre) - lo) / span
        words = tuple(sorted((k[0], k[1], n) for k, n in g.words(f.id).items()))
        beside = tuple(sorted((e.kind, e.faces[0] if e.faces[1] == f.id else e.faces[1]) for e in g.at[f.id]))
        r = form.radius if form.kind in ("cylinder", "sphere") else form.minor
        out.append(_Look(form.kind, f.inside, way, (float(c[0]), float(c[1]), float(c[2])), math.sqrt(f.area) / size,
                         None if r is None else r / size, len(f.wires), words, beside, sheets[f.id]))
    return tuple(out)


def _sheets(part: CadPart, forms: Sequence[Any], tol: float) -> list[int]:
    """How many faces lie on the surface of each face, itself included."""
    out = []
    for f, a in zip(part.faces, forms, strict=True):
        n = 0
        for g, b in zip(part.faces, forms, strict=True):
            n += f.id == g.id or _same_surface(a, b, tol)
        out.append(n)
    return out


def _same_surface(a: Any, b: Any, tol: float) -> bool:
    if a.kind != b.kind or a.origin is None or b.origin is None:
        return False
    d = np.asarray(b.origin) - np.asarray(a.origin)
    if a.kind == "sphere":
        return bool(np.linalg.norm(d) < tol and abs(a.radius - b.radius) < tol)
    u, v = np.asarray(a.axis), np.asarray(b.axis)
    if np.linalg.norm(np.cross(u, v)) > 1e-6:
        return False
    if a.kind == "plane":
        return bool(abs(float(d @ u)) < tol)
    if a.kind == "cylinder":
        return bool(np.linalg.norm(np.cross(d, u)) < tol and abs(a.radius - b.radius) < tol)
    if a.kind == "cone":
        return bool(np.linalg.norm(d) < tol and abs(a.angle - b.angle) < 1e-6 and float(u @ v) > 0.0)
    return bool(np.linalg.norm(d) < tol and abs(a.radius - b.radius) < tol and abs(a.minor - b.minor) < tol)


def remember(part: CadPart, roles: Mapping[str, int | str], names: Sequence[str] | None = None) -> FaceMemory:
    """What :func:`find_again` needs. ``roles``: {role: number or name of a face}; ``names``: the drawing program's name
    of every face (:attr:`~toporlogy.cad.freecad.FreeCadDocument.faces`)."""
    numbers = {k: part.face(v).id for k, v in roles.items()}
    if names is not None and len(names) != len(part.faces):
        raise ValueError(f"{len(names)} names for {len(part.faces)} faces")
    return FaceMemory(numbers, _looks(part), part.fingerprint, None if names is None else tuple(names))


def _likeness(A: Sequence[_Look], B: Sequence[_Look]) -> np.ndarray:
    """0 to 1 for every pair, first by the faces alone and then with their neighbours."""
    n, m = len(A), len(B)
    S = np.zeros((n, m))
    wa, wb = ([dict(((k, q), c) for k, q, c in x.words) for x in side] for side in (A, B))
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            if a.kind != b.kind or a.inside is not b.inside:
                continue
            d = (math.dist(a.place, b.place) / 0.25) ** 2 + (math.log(a.size / b.size) / 1.0) ** 2
            if a.way is not None and b.way is not None:
                c = sum(x * y for x, y in zip(a.way, b.way, strict=True))
                c = abs(c) if a.kind in ("cylinder", "torus") else c
                d += (math.acos(max(-1.0, min(1.0, c))) / 0.35) ** 2
            if a.radius and b.radius:
                d += (math.log(a.radius / b.radius) / 0.8) ** 2
            keys = set(wa[i]) | set(wb[j])
            total = sum(wa[i].values()) + sum(wb[j].values())
            d += (2.0 * sum(abs(wa[i].get(k, 0) - wb[j].get(k, 0)) for k in keys) / max(total, 1)) ** 2
            d += float(a.borders - b.borders) ** 2
            S[i, j] = math.exp(-0.5 * d)
    first = S.copy()
    for _ in range(4):
        T = np.zeros_like(S)
        for i, a in enumerate(A):
            for j in np.flatnonzero(first[i] > 0.0).tolist():
                near = [max((S[p, q] for l, q in B[j].beside if l == k), default=0.0) for k, p in a.beside]
                back = [max((S[p, q] for k, p in a.beside if l == k), default=0.0) for l, q in B[j].beside]
                around = float(np.mean(near + back)) if near or back else 1.0
                T[i, j] = math.sqrt(first[i, j] * max(around, 1e-12))
        S = T
    return S


def _twins(A: Sequence[_Look], i: int) -> dict[int, float]:
    """Faces that look the same but for their place, and how far away they are."""
    a, out = A[i], {}
    for j, b in enumerate(A):
        if j == i or a.kind != b.kind or a.inside is not b.inside or a.words != b.words or a.borders != b.borders:
            continue
        if a.way is not None and b.way is not None:
            c = sum(x * y for x, y in zip(a.way, b.way, strict=True))
            if (abs(c) if a.kind in ("cylinder", "torus") else c) < 0.99:
                continue
        out[j] = math.dist(a.place, b.place)
    return out


def find_again(memory: FaceMemory, part: CadPart, names: Sequence[str] | None = None) -> dict[str, FaceFound]:
    """An answer for every role of ``memory`` in ``part`` (module notes)."""
    A, B = memory.looks, _looks(part)
    if names is not None and len(names) != len(part.faces):
        raise ValueError(f"{len(names)} names for {len(part.faces)} faces")
    S = _likeness(A, B)
    rows, columns = linear_sum_assignment(-np.log(np.maximum(S, 1e-300)))
    given = dict(zip(rows.tolist(), columns.tolist(), strict=True))
    out = {}
    for role, i in memory.roles.items():
        g = _by_geometry(role, i, A, B, S, given)
        out[role] = g if memory.names is None or names is None else _by_name(role, i, memory.names, names, A, B, g)
    return out


def _by_geometry(role: str, i: int, A: Sequence[_Look], B: Sequence[_Look], S: np.ndarray, given: Mapping[int, int]
                 ) -> FaceFound:
    order = np.argsort(-S[i])
    listed = tuple((int(j), float(S[i, j])) for j in order[:4] if S[i, j] > 0.0)

    def answer(state: str, says: str, face: int | None = None, confidence: float = 0.0) -> FaceFound:
        return FaceFound(role, state, face, listed, confidence, "geometry", says)
    j = given.get(i)
    if j is None or S[i, j] < LEAST:
        return answer("lost", f"no face resembles this {A[i].kind}")
    # twins differ by their place alone; for them the way that the face moved decides, for the others the likeness
    best, mine, its = float(S[i, j]), _twins(A, i), _twins(B, j)
    row = float(np.delete(S[i], [j, *its]).max(initial=0.0))
    column = float(np.delete(S[:, j], [i, *mine]).max(initial=0.0))
    if B[j].sheet > A[i].sheet:
        return answer("divided", f"its surface carries {B[j].sheet} faces now and {A[i].sheet} before")
    if B[j].sheet < A[i].sheet:
        return answer("joined", f"its surface carries {B[j].sheet} faces now and {A[i].sheet} before")
    if max(row, column) * RATIO > best:
        return answer("ambiguous", f"faces {', '.join(str(k) for k, _ in listed[:3])} come into question"
                      if row >= column else f"face {j} resembles another remembered face as much")
    moved, twin = math.dist(A[i].place, B[j].place), min([*mine.values(), *its.values()], default=math.inf)
    if moved > TWIN * twin:
        return answer("ambiguous", f"face {j} is {moved:.2f} of the part away from the old place, and a face that "
                      f"looks the same is {twin:.2f} away")
    return answer("found", f"face {j}", j, 1.0 - max(row, column) / best)


def _by_name(role: str, i: int, old: Sequence[str], new: Sequence[str], A: Sequence[_Look], B: Sequence[_Look],
             g: FaceFound) -> FaceFound:
    here = [j for j, n in enumerate(new) if n and n == old[i]]
    if len(here) != 1:
        says = f"its name is gone ({g.says})" if not here else f"its name is there {len(here)} times"
        # without the name the geometry may still be sure, but then something about the face's history changed
        return FaceFound(role, "ambiguous" if g.state == "found" else g.state, None, g.candidates, 0.0, "name", says)
    j = here[0]
    if A[i].kind != B[j].kind or A[i].inside is not B[j].inside:
        return FaceFound(role, "disputed", None, g.candidates, 0.0, "name",
                         f"the name belongs to a {B[j].kind} now, it was a {A[i].kind}")
    if B[j].sheet != A[i].sheet and g.state in ("divided", "joined"):
        return FaceFound(role, g.state, None, g.candidates, 0.0, "name", g.says)
    if g.state == "found" and g.face != j:
        return FaceFound(role, "disputed", None, ((j, 1.0), *g.candidates), 0.0, "name",
                         f"by name it is face {j}, by geometry face {g.face}")
    return FaceFound(role, "found", j, g.candidates, 1.0, "name", f"face {j}")
