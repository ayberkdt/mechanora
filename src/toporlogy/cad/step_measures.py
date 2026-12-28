"""Area, volume and centre of the solids of a STEP file from its text alone, without any CAD kernel.

A second opinion on what a kernel made of a file. Every number comes from the formulas that are written in the file: a
face is a plane, a cylinder, a cone, a ball or a ring, cut out by lines, circles, ellipses and splines. Faces on free
surfaces are not measured; a part with one of them has no volume here, and :attr:`TextMeasure.missing` says which kinds
were met.

**Method.** The integrals of :mod:`toporlogy.cad.measures`, with the theorem of Green the other way round:
∬ f du dv = -∮ G du with G(u, v) = ∫ f(u, s) ds. On a surface of revolution u is the angle; du along a border is the
turn of the point about the axis, which is known from the point and its tangent in space, so that no curve in the (u, v)
plane is needed (the file has them, but may leave them out). A border that goes once round the axis leaves open on which
side the face lies; its sense says so, and the pole or the tip on that side is added."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.cad.measures import _W, _X, _integrands
from toporlogy.cad.splines import SplineCurve
from toporlogy.cad.step_text import Ref, StepText

__all__ = ["TextMeasure", "text_measures"]

_SOLIDS = ("MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP")


class _Unknown(Exception):
    """A surface or a curve that has no formula here."""


@dataclass
class TextMeasure:
    """Sums over all solids of one product, in millimetres: ``volume``, ``area``, ``centre``, ``second`` (central second
    moment); ``faces``: how many there are; ``missing``: kinds of surfaces and curves that were not understood, with
    their number. With anything missing the sums are not numbers. ``turned``: shells whose sense in the file contradicts
    their place, an outer one that looks inwards or a cavity that adds to the volume (files of Autodesk Fusion have
    such cavities); they are counted with the sense that their place demands."""

    volume: float = 0.0
    area: float = 0.0
    centre: np.ndarray = field(default_factory=lambda: np.zeros(3))
    second: np.ndarray = field(default_factory=lambda: np.zeros((3, 3)))
    faces: int = 0
    solids: int = 0
    missing: dict[str, int] = field(default_factory=dict)
    turned: int = 0


def text_measures(text: StepText) -> dict[str, TextMeasure]:
    """The measures of every product of a STEP file that has solids."""
    mm = text.length_unit[1] * 1000.0
    out: dict[str, TextMeasure] = {}
    count: dict[str, int] = {}
    for definition, solids in _solids_of(text).items():
        name = text.products[definition]
        count[name] = count.get(name, 0) + 1
        key = name if count[name] == 1 else f"{name}({count[name]})"
        out[key] = _measure(text, solids, mm)
    return out


def _solids_of(text: StepText) -> dict[int, list[int]]:
    """Solids by product definition: over its representation and those that are said to be equal to it."""
    same: dict[int, set[int]] = {}
    for _, v in text.of("SHAPE_REPRESENTATION_RELATIONSHIP"):
        if isinstance(v, list) and len(v) >= 4:
            same.setdefault(v[2], set()).add(v[3])
            same.setdefault(v[3], set()).add(v[2])
    for i, s in text.raw.items():                          # relations with a place belong to assemblies, not to a part
        if "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" in s:
            pair = text[i].get("REPRESENTATION_RELATIONSHIP")
            if pair is not None:
                same.get(pair[2], set()).discard(pair[3])
                same.get(pair[3], set()).discard(pair[2])
    out: dict[int, list[int]] = {}
    for _, v in text.of("SHAPE_DEFINITION_REPRESENTATION"):
        owner = text[v[0]].get("PRODUCT_DEFINITION_SHAPE")
        if owner is None or owner[2] not in text.products:
            continue
        todo, seen = [v[1]], set()
        while todo:
            r = todo.pop()
            if r in seen or r not in text.raw:
                continue
            seen.add(r)
            todo += list(same.get(r, ()))
            for e in text[r].values():
                for item in e[1] if len(e) > 1 and isinstance(e[1], list) else []:
                    if isinstance(item, Ref) and any(k in text[item] for k in _SOLIDS):
                        out.setdefault(owner[2], []).append(item)
    return out


def _measure(text: StepText, solids: list[int], mm: float) -> TextMeasure:
    m = TextMeasure(solids=len(solids))
    origin = _some_point(text, solids[0]) * mm
    total = np.zeros(14)
    for s in solids:
        e = text[s]
        shells = [next(iter(e.get(k, e.get("MANIFOLD_SOLID_BREP", [None, None]))[1:2]), None)
                  for k in _SOLIDS if k in e][:1]
        if "BREP_WITH_VOIDS" in e:
            voids = e["BREP_WITH_VOIDS"]
            whole = e.get("MANIFOLD_SOLID_BREP", voids)
            shells = [whole[1] if len(whole) > 1 and isinstance(whole[1], Ref) else None, *voids[-1]]
        for n, shell in enumerate(shells):
            own, known = np.zeros(14), True
            for face, turn in _faces(text, shell, 1.0):
                m.faces += 1
                try:
                    own += _face(text, face, turn, origin, mm)
                except _Unknown as u:
                    m.missing[str(u)], known = m.missing.get(str(u), 0) + 1, False
            if known and (own[4] < 0.0) != (n > 0):
                m.turned += 1
                own[4:] *= -1.0
            total += own
    if m.missing:
        m.volume = m.area = float("nan")
        return m
    m.area, m.volume = float(total[0]), float(total[4])
    c = total[5:8] / m.volume
    m.centre = origin + c
    S = np.zeros((3, 3))
    for q, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
        S[i, j] = S[j, i] = total[8 + q]
    m.second = S - m.volume * np.outer(c, c)
    return m


def _some_point(text: StepText, i: int) -> np.ndarray:
    todo, seen = [i], set()
    while todo:
        k = todo.pop()
        if k in seen:
            continue
        seen.add(k)
        for kind, v in text[k].items():
            if kind == "CARTESIAN_POINT" and len(v[1]) == 3:
                return np.array(v[1], float)
            flat = [x for a in v for x in (a if isinstance(a, list) else [a])]
            todo += [x for x in flat if isinstance(x, Ref)]
    return np.zeros(3)


def _faces(text: StepText, shell: int | None, sign: float) -> list[tuple[int, float]]:
    if shell is None:
        raise _Unknown("a solid without a shell")
    e = text[shell]
    if "ORIENTED_CLOSED_SHELL" in e:
        v = e["ORIENTED_CLOSED_SHELL"]
        return _faces(text, v[2], sign * (1.0 if v[3] == "T" else -1.0))
    faces = next(v for k, v in e.items() if k in ("CLOSED_SHELL", "OPEN_SHELL", "CONNECTED_FACE_SET"))[1]
    return [(f, sign) for f in faces]


# ------------------------------------------------------------------------------------------------ surfaces
@dataclass(frozen=True)
class _Form:
    """A surface in its own frame ``T``. Points of a border give the angle ``du`` and the height ``v``."""

    kind: str
    T: np.ndarray
    size: tuple[float, ...]

    def local(self, X: np.ndarray) -> np.ndarray:
        return np.asarray((X - self.T[:3, 3]) @ self.T[:3, :3])

    def border(self, X: np.ndarray, D: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """u, v and du/dt of points and tangents in space; v of a ring between -π and π."""
        x, d = self.local(X), D @ self.T[:3, :3]
        if self.kind == "PLANE":
            return x[:, 0], x[:, 1], d[:, 0]
        r2 = x[:, 0] ** 2 + x[:, 1] ** 2
        on_axis = r2 < 1e-20 * max(1.0, float(np.abs(x).max()) ** 2)
        du = np.where(on_axis, 0.0, (x[:, 0] * d[:, 1] - x[:, 1] * d[:, 0]) / np.where(on_axis, 1.0, r2))
        u, rho = np.arctan2(x[:, 1], x[:, 0]), np.sqrt(r2)
        if self.kind == "CYLINDRICAL_SURFACE":
            v = x[:, 2]
        elif self.kind == "CONICAL_SURFACE":
            v = x[:, 2] / math.cos(self.size[1]) + self.size[0] / math.sin(self.size[1])          # way from the tip
        elif self.kind == "SPHERICAL_SURFACE":
            v = np.arctan2(x[:, 2], rho)
        else:
            v = np.arctan2(x[:, 2], rho - self.size[0])
        return u, v, du

    def at(self, u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Points and tangents in space."""
        X, Y, Z = self.T[:3, 0], self.T[:3, 1], self.T[:3, 2]
        o, u, v = self.T[:3, 3], u[:, None], v[:, None]
        n = (len(u), 3)
        if self.kind == "PLANE":
            return o + u * X + v * Y, np.broadcast_to(X, n), np.broadcast_to(Y, n)
        e, ring = np.cos(u) * X + np.sin(u) * Y, np.cos(u) * Y - np.sin(u) * X
        if self.kind == "CYLINDRICAL_SURFACE":
            return o + self.size[0] * e + v * Z, self.size[0] * ring, np.broadcast_to(Z, n)
        if self.kind == "CONICAL_SURFACE":
            (R, w) = self.size
            line = math.sin(w) * e + math.cos(w) * Z
            return o - R / math.tan(w) * Z + v * line, v * math.sin(w) * ring, line
        R, r = (0.0, self.size[0]) if self.kind == "SPHERICAL_SURFACE" else self.size
        c, s = np.cos(v), np.sin(v)
        return o + (R + r * c) * e + r * s * Z, (R + r * c) * ring, r * (c * Z - s * e)

    @property
    def floor(self) -> float:
        return {"SPHERICAL_SURFACE": -0.5 * math.pi, "TOROIDAL_SURFACE": 0.0}.get(self.kind, 0.0)

    def under(self, u: np.ndarray, v: np.ndarray, origin: np.ndarray) -> np.ndarray:
        """(n, 14): the integrands over s from the floor to v at the angle u."""
        pieces = 1 if self.kind in ("PLANE", "CYLINDRICAL_SURFACE", "CONICAL_SURFACE") else \
            max(1, math.ceil(float(np.abs(v - self.floor).max()) / (math.pi / 4.0)))
        h = (v - self.floor) / pieces
        s = self.floor + h[:, None, None] * (np.arange(pieces)[:, None] + _X)
        f = _integrands(*self.at(np.repeat(u, pieces * len(_X)), s.ravel()), origin)
        return np.asarray(np.einsum("npqk,q,n->nk", f.reshape(len(u), pieces, len(_X), 14), _W, h))


def _form(text: StepText, i: int, mm: float) -> _Form:
    kind, v = next(iter(text[i].items()))
    if len(text[i]) > 1 or kind not in ("PLANE", "CYLINDRICAL_SURFACE", "CONICAL_SURFACE", "SPHERICAL_SURFACE",
                                        "TOROIDAL_SURFACE"):
        raise _Unknown(next((k for k in text[i] if k.startswith("B_SPLINE_SURFACE")), kind))
    T = text.axes(v[1])
    T[:3, 3] *= mm
    if kind == "CONICAL_SURFACE":
        angle = float(v[3]) * _radians(text)
        return _Form(kind, T, (float(v[2]) * mm, angle))
    return _Form(kind, T, tuple(float(x) * mm for x in v[2:]))


def _radians(text: StepText) -> float:
    """The size of the file's unit of angle."""
    if text.count("CONVERSION_BASED_UNIT") and text.count("PLANE_ANGLE_UNIT"):
        for _, v in text.of("GLOBAL_UNIT_ASSIGNED_CONTEXT"):
            for u in v[0]:
                e = text[u]
                if "PLANE_ANGLE_UNIT" in e and "CONVERSION_BASED_UNIT" in e:
                    m = next(iter(text[e["CONVERSION_BASED_UNIT"][1]].values()))[0]
                    return float(m[1][0] if isinstance(m, tuple) else m)
    return 1.0


# ------------------------------------------------------------------------------------------------ borders
def _face(text: StepText, i: int, turn: float, origin: np.ndarray, mm: float) -> np.ndarray:
    """The fourteen integrals over a face with the normal out of the solid."""
    e = text[i]
    v = e.get("ADVANCED_FACE", e.get("FACE_SURFACE"))
    if v is None:
        raise _Unknown(next(iter(e)))
    form = _form(text, v[2], mm)
    side = 1.0 if v[3] == "T" else -1.0
    integral, winding = np.zeros(14), 0.0
    for b in v[1]:
        bound = next(iter(text[b].values()))
        loop, sense = text[bound[1]], 1.0 if bound[2] == "T" else -1.0
        if "VERTEX_LOOP" in loop:
            continue
        if "POLY_LOOP" in loop:
            P = np.array([text.point(q) for q in loop["POLY_LOOP"][1]]) * mm
            pieces = [(_line(a, c), 0.0, 1.0) for a, c in zip(P, np.roll(P, -1, axis=0), strict=True)]
        elif "EDGE_LOOP" in loop:
            pieces = [p for o in loop["EDGE_LOOP"][1] for p in _edge(text, o, mm)]
        else:
            raise _Unknown(next(iter(loop)))
        a, w = _along(form, pieces, origin)
        integral += sense * a
        winding += sense * w
    # borders run anticlockwise about the normal of the face; turned to the normal of the surface:
    integral, winding = side * integral, side * winding
    if form.kind == "SPHERICAL_SURFACE":
        if round(winding) == 1:
            integral += _ring(form, 0.5 * math.pi, origin)
        elif abs(integral[0]) < 1e-9 * form.size[0] ** 2:
            integral = _ring(form, 0.5 * math.pi, origin)
    elif form.kind == "TOROIDAL_SURFACE":
        if round(winding) != 0:
            raise _Unknown("a ring between two loose circles")
        if abs(integral[0]) < 1e-9 * form.size[0] * form.size[1]:
            integral = _ring(form, 2.0 * math.pi, origin)
    if integral[0] < 0.0:
        raise _Unknown(f"a face on {form.kind} that is turned round")
    out = integral * side * turn
    out[:4] = integral[:4]
    return out


def _ring(form: _Form, top: float, origin: np.ndarray) -> np.ndarray:
    """All round between the floor and ``top``."""
    u = np.concatenate([(k + _X) * math.pi / 4.0 for k in range(8)])
    w = np.tile(_W, 8) * math.pi / 4.0
    return np.asarray(w @ form.under(u, np.full(len(u), top), origin))


def _along(form: _Form, pieces: list[Any], origin: np.ndarray) -> tuple[np.ndarray, float]:
    """-∮ G du over the pieces of a border, and how often it goes round. A piece is halved until that changes nothing;
    the others are left alone, so that a spline of a thousand spans takes no more than it needs."""
    todo, v = [], None
    for curve, a, b in pieces:
        if v is None:
            v = float(form.border(*curve(np.array([a])))[1][0])
        todo.append((curve, a, b, v))
        v = float(_over(form, todo[-1:], origin, only_ends=True)[1][0])
    whole, _ = _over(form, todo, origin)
    scale = max(float(np.abs(whole[:, :5]).sum(axis=0).max()), 1e-300)
    total = np.zeros(15)
    for left in range(11, -1, -1):
        first = [(c, a, 0.5 * (a + b), v) for c, a, b, v in todo]
        one, middle = _over(form, first, origin)
        second = [(c, 0.5 * (a + b), b, float(m)) for (c, a, b, _), m in zip(todo, middle, strict=True)]
        two, _ = _over(form, second, origin)
        good = (np.abs(one + two - whole)[:, :5].max(axis=1) <= 1e-12 * scale) | (left == 0)
        total += (one + two)[good].sum(axis=0)
        bad = np.flatnonzero(~good)
        if not len(bad):
            break
        todo = [x for k in bad for x in (first[k], second[k])]
        whole = np.stack([one[bad], two[bad]], axis=1).reshape(-1, 15)
    return total[:14], total[14] / (2.0 * math.pi) if form.kind != "PLANE" else 0.0


def _over(form: _Form, todo: list[Any], origin: np.ndarray, only_ends: bool = False, most: int = 400
          ) -> tuple[np.ndarray, np.ndarray]:
    """-∫ G du and ∫ du over each piece (curve, from, to, v at its start), and v at its end, carried on from there."""
    out, ends = np.zeros((len(todo), 15)), np.empty(len(todo))
    t = np.append(_X, 1.0)
    for k in range(0, len(todo), most):
        part = todo[k:k + most]
        X, D = [], []
        for curve, a, b, _ in part:
            x, d = curve(a + (b - a) * t)
            X.append(x)
            D.append(d * (b - a))
        n = (len(part), len(t))
        u, v, du = (q.reshape(n) for q in form.border(np.concatenate(X), np.concatenate(D)))
        if form.kind == "TOROIDAL_SURFACE":
            v = np.unwrap(np.column_stack([[p[3] for p in part], v]), axis=1)[:, 1:]
        ends[k:k + len(part)] = v[:, -1]
        if only_ends:
            continue
        w = _W * du[:, :-1]
        G = np.zeros((*w.shape, 14))
        use = w != 0.0
        if use.any():
            G[use] = form.under(u[:, :-1][use], v[:, :-1][use], origin)
        out[k:k + len(part), :14] = -np.einsum("pq,pqk->pk", w, G)
        out[k:k + len(part), 14] = w.sum(axis=1)
    return out, ends


def _line(a: np.ndarray, b: np.ndarray) -> Any:
    return lambda t: (a + np.asarray(t)[:, None] * (b - a), np.broadcast_to(b - a, (len(t), 3)))


def _edge(text: StepText, i: int, mm: float) -> list[Any]:
    """Pieces (curve, from, to) of an oriented edge in the order in which the border runs."""
    o = text[i]["ORIENTED_EDGE"]
    v = text[o[3]]["EDGE_CURVE"]
    forward = o[4] == "T"
    a, b = (text.point(text[k]["VERTEX_POINT"][1]) * mm for k in v[1:3])
    same = v[4] == "T"
    curve = v[3]
    while any(k in text[curve] for k in ("SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE", "TRIMMED_CURVE")):
        curve = next(x for x in next(iter(text[curve].values())) if isinstance(x, Ref))
    e = text[curve]
    if "LINE" in e:
        pieces = [(_line(a, b), 0.0, 1.0)]
    elif "CIRCLE" in e or "ELLIPSE" in e:
        k = e.get("CIRCLE") or e["ELLIPSE"]
        T = text.axes(k[1])
        T[:3, 3] *= mm
        r = (float(k[2]) * mm, float(k[-1]) * mm)
        t0, t1 = (math.atan2(((p - T[:3, 3]) @ T[:3, 1]) / r[1], ((p - T[:3, 3]) @ T[:3, 0]) / r[0]) for p in (a, b))
        if not same:                                                        # the edge runs against the curve
            t1 = t1 - 2.0 * math.pi if t1 >= t0 - 1e-9 else t1
        else:
            t1 = t1 + 2.0 * math.pi if t1 <= t0 + 1e-9 else t1
        pieces = [(_oval(T, r), t0 + (t1 - t0) * q / 4, t0 + (t1 - t0) * (q + 1) / 4) for q in range(4)]
    elif "B_SPLINE_CURVE" in e or "B_SPLINE_CURVE_WITH_KNOTS" in e:
        s = _spline(text, e, mm)
        t0, t1 = _where(s, a), _where(s, b)
        if v[1] == v[2]:
            t0, t1 = float(s.knots[s.degree]), float(s.knots[-s.degree - 1])
        if (t1 < t0) == same and v[1] != v[2]:
            raise _Unknown("a closed spline that is cut elsewhere")
        if v[1] == v[2] and not same:
            t0, t1 = t1, t0
        inner = np.unique(s.knots[(s.knots > min(t0, t1)) & (s.knots < max(t0, t1))])
        cuts = [t0, *(inner if t1 > t0 else inner[::-1]).tolist(), t1]
        pieces = [(_by_spline(s), p, q) for p, q in zip(cuts, cuts[1:], strict=False)]
    else:
        raise _Unknown(next(iter(e)))
    return pieces if forward else [(c, q, p) for c, p, q in pieces[::-1]]


def _oval(T: np.ndarray, r: tuple[float, float]) -> Any:
    x, y, o = r[0] * T[:3, 0], r[1] * T[:3, 1], T[:3, 3]
    return lambda t: (o + np.cos(t)[:, None] * x + np.sin(t)[:, None] * y,
                      np.cos(t)[:, None] * y - np.sin(t)[:, None] * x)


def _by_spline(s: SplineCurve) -> Any:
    def f(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x, d = s.at(t, 1)
        return x, d
    return f


def _spline(text: StepText, e: dict[str, list[Any]], mm: float) -> SplineCurve:
    if "B_SPLINE_CURVE" in e:
        base, knots = e["B_SPLINE_CURVE"], e.get("B_SPLINE_CURVE_WITH_KNOTS")
        weights = e.get("RATIONAL_B_SPLINE_CURVE")
        degree, poles = int(base[0]), base[1]
    else:
        base = e["B_SPLINE_CURVE_WITH_KNOTS"]
        degree, poles, weights = int(base[1]), base[2], None
        knots = base[-3:]
    if knots is None:
        raise _Unknown("a spline without its knots")
    t = np.repeat(np.array(knots[1], float), np.array(knots[0], int))
    P = np.array([text.point(k) for k in poles]) * mm
    if len(t) != len(P) + degree + 1:
        raise _Unknown("a periodic spline")
    return SplineCurve(degree, t, P, None if weights is None else np.array(weights[0], float))


def _where(s: SplineCurve, p: np.ndarray) -> float:
    """The parameter of a point on a curve."""
    lo, hi = float(s.knots[s.degree]), float(s.knots[-s.degree - 1])
    for t, q in ((lo, s.at(lo)[0][0]), (hi, s.at(hi)[0][0])):
        if np.linalg.norm(q - p) < 1e-6:
            return t
    grid = np.linspace(lo, hi, 40 * len(s.poles) + 1)
    x = float(grid[np.linalg.norm(s.at(grid)[0] - p, axis=1).argmin()])
    for _ in range(30):
        q, d = (y[0] for y in s.at(x, 1))
        step = float((p - q) @ d / (d @ d))
        x = min(max(x + step, lo), hi)
        if abs(step) < 1e-14 * (hi - lo):
            break
    return x
