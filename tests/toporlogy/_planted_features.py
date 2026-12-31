"""Plates, turned parts and thin parts with features that are known because they were put there."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from _cad_samples import box, cut, edges_of, fuse, prism, rod, shifted

pi = math.pi
LONG, SINK = 3.0, 0.35                                             # as the module defines its words


@dataclass(frozen=True)
class Planted:
    """``measures``: every one of them must come back; ``place`` and ``way`` before the part is moved."""

    kind: str
    place: tuple[float, float, float]
    measures: dict[str, float]
    way: tuple[float, float, float] | None = None
    through: bool | None = None
    more: dict[str, Any] = field(default_factory=dict)


def _upright(K: Any, shape: Any, x: float | None = None, y: float | None = None) -> list[Any]:
    """Straight edges along z, all of them or the one through (x, y)."""
    out = []
    for e in edges_of(K, shape):
        c = K.BRepAdaptor_Curve(e)
        if c.GetType() != K.GeomAbs_CurveType.GeomAbs_Line:
            continue
        p, q = c.Value(c.FirstParameter()), c.Value(c.LastParameter())
        if max(abs(p.X() - q.X()), abs(p.Y() - q.Y())) < 1e-9 and (x is None or y is None or max(abs(p.X() - x), abs(p.Y() - y)) < 1e-9):
            out.append(e)
    return out


def _bar(K: Any, w: float, l: float, h: float, z: float, r: float = 0.0) -> Any:
    """A block about the z axis from z upwards, its upright edges rounded with r."""
    b = box(K, l, w, h, (-l / 2, -w / 2, z))
    if r <= 0.0:
        return b
    f = K.BRepFilletAPI_MakeFillet(b)
    for e in _upright(K, b):
        f.Add(r, e)
    return f.Shape()


def _obround(K: Any, w: float, l: float, h: float, z: float) -> Any:
    d = (l - w) / 2
    body = box(K, 2 * d, w, h, (-d, -w / 2, z))
    return fuse(K, fuse(K, body, rod(K, w / 2, h, (d, 0, z))), rod(K, w / 2, h, (-d, 0, z)))


def _cone(K: Any, r0: float, r1: float, h: float, z: float) -> Any:
    at = K.gp_Ax2(K.gp_Pnt(0, 0, z), K.gp_Dir(0, 0, 1))
    return K.BRepPrimAPI_MakeCone(at, r0, r1, h).Shape()


def _put(K: Any, shape: Any, x: float, y: float, angle: float) -> Any:
    t, s = K.gp_Trsf(), K.gp_Trsf()
    t.SetRotation(K.gp_Ax1(K.gp_Pnt(0, 0, 0), K.gp_Dir(0, 0, 1)), angle)
    s.SetTranslation(K.gp_Vec(x, y, 0))
    return K.BRepBuilderAPI_Transform(shape, s.Multiplied(t), True).Shape()


KINDS = ("through", "flat", "drilled", "sunk", "bored", "stepped", "eased", "slot", "blind slot", "pocket", "window", "hexagon", "boss", "filleted boss", "block", "rib", "nothing")


def tool(K: Any, rng: np.random.Generator, what: str, T: float, half: float) -> tuple[Any | None, Any | None, list[Planted]]:
    """What is cut away, what is put on, and what is to be found, for a feature about the z axis on a plate whose top is at
    z = T; ``half``: the room to the sides."""
    u = rng.uniform
    down, top = (0.0, 0.0, -1.0), (0.0, 0.0, T)
    far = 3 * T
    if what == "through":
        r = u(1.2, 0.6 * half)
        return rod(K, r, far, (0, 0, -T)), None, [Planted("through hole", top, {"diameter": 2 * r, "depth": T}, None, True)]
    if what == "flat":
        r, d = u(1.2, 0.6 * half), u(0.2, 0.85) * T
        return rod(K, r, far, (0, 0, T - d)), None, [Planted("blind hole", top, {"diameter": 2 * r, "depth": d}, down, False)]
    if what == "drilled":
        half_tip = math.radians(rng.choice([45.0, 59.0, 67.5]))
        r = u(1.0, 0.3 * T)
        h = r / math.tan(half_tip)
        d = u(0.15 * T, T - h - 0.1 * T)
        c = fuse(K, rod(K, r, far, (0, 0, T - d)), _cone(K, 0.0, r, h, T - d - h))
        return c, None, [Planted("blind hole", top, {"diameter": 2 * r, "depth": d, "tip_angle": 2 * half_tip}, down, False)]
    if what in ("sunk", "eased"):
        r, a = u(1.2, 0.4 * half), math.radians(rng.choice([82.0, 90.0, 120.0]) / 2)
        w = u(0.45, 1.2) if what == "sunk" else u(0.05, 0.28)
        h = r * w / math.tan(a)
        if h > 0.8 * T:
            w = 0.8 * T * math.tan(a) / r
            h = 0.8 * T
        c = fuse(K, rod(K, r, far, (0, 0, -T)), _cone(K, r, r * (1 + w), h, T - h))
        sizes = {"diameter": 2 * r, "depth": T}
        if w >= SINK:
            return c, None, [Planted("countersunk hole", top, {**sizes, "sink_diameter": 2 * r * (1 + w), "sink_angle": 2 * a}, down, True)]
        return c, None, [Planted("through hole", top, {**sizes, "chamfer": r * w, "chamfer_angle": 2 * a}, down, True)]
    if what in ("bored", "stepped"):
        r, d, through = u(1.0, 0.25 * half), u(0.2, 0.45) * T, bool(rng.integers(2))
        R, deep = r * u(1.3, 1.9), T if through else u(0.7, 0.9) * T
        c = fuse(K, rod(K, r, far, (0, 0, -T if through else T - deep)), rod(K, R, far, (0, 0, T - d)))
        if what == "bored":
            return c, None, [Planted("counterbored hole", top, {"diameter": 2 * r, "depth": deep, "bore_diameter": 2 * R, "bore_depth": d}, down, through)]
        c = fuse(K, c, rod(K, 1.2 * R, far, (0, 0, T - 0.4 * d)))
        return c, None, [Planted("stepped hole", top, {"diameter": 2 * r, "depth": deep, "largest_diameter": 2.4 * R, "steps": 3}, down, through)]
    if what in ("slot", "blind slot"):
        w = u(2.0, 0.6 * half)
        l, d = u(1.3 * w, 1.9 * half), T if what == "slot" else u(0.2, 0.85) * T
        c = _obround(K, w, l, far, -T if what == "slot" else T - d)
        return c, None, [Planted("slot", top, {"width": w, "length": l, "depth": d, "area": w * (l - w) + pi * w * w / 4}, down if what != "slot" else None, what == "slot")]
    if what in ("pocket", "window"):
        w = u(3.0, half)
        l, r, through = u(1.01 * w, 1.6 * half), float(rng.choice([0.0, u(0.5, 0.45 * w)])), what == "window"
        d = T if through else u(0.2, 0.85) * T
        c = _bar(K, w, l, far, -T if through else T - d, r)
        kind = "slot" if l / w >= LONG else what
        out = [Planted(kind, top, {"width": w, "length": l, "depth": d, "area": w * l - (4 - pi) * r * r, **({"corner_radius": r} if r else {})}, None if through else down, through)]
        if r:
            out += [Planted("fillet", (sx * (l / 2 - r * (1 - math.sqrt(0.5))), sy * (w / 2 - r * (1 - math.sqrt(0.5))), T - d / 2), {"radius": r, "length": d}, more={"near": 0.31 * r}) for sx in (-1, 1) for sy in (-1, 1)]
        return c, None, out
    if what == "hexagon":
        r, d = u(2.0, 0.7 * half), u(0.2, 0.85) * T
        P = [(r * math.cos(k * pi / 3), r * math.sin(k * pi / 3)) for k in range(6)]
        c = shifted(K, prism(K, P, far), 0.0, 0.0, T - d)
        return c, None, [Planted("pocket", top, {"depth": d, "area": 1.5 * math.sqrt(3) * r * r}, down, False)]
    up = (0.0, 0.0, 1.0)
    if what in ("boss", "filleted boss"):
        r, h = u(1.5, 0.6 * half), u(1.0, 2.0 * half)
        body = rod(K, r, h + 0.5 * T, (0, 0, 0.5 * T))
        out = [Planted("boss", top, {"diameter": 2 * r, "height": h}, up)]
        return None, body, out
    if what == "block":
        w = u(2.0, half)
        l, h = u(1.02 * w, min(2.9 * w, 1.7 * half)), u(0.3, 2.0) * w
        return None, box(K, l, w, h + 0.5 * T, (-l / 2, -w / 2, 0.5 * T)), [Planted("boss", top, {"width": w, "length": l, "height": h}, up)]
    if what == "rib":
        t = u(0.8, 0.45 * half)
        l, h = u(3.05 * t, 1.7 * half), u(1.05 * t, 2.0 * half)
        return None, box(K, l, t, h + 0.5 * T, (-l / 2, -t / 2, 0.5 * T)), [Planted("rib", top, {"thickness": t, "height": h, "length": l, "bases": 1}, up)]
    return None, None, []


def _shift(p: Planted, x: float, y: float, angle: float) -> Planted:
    c, s = math.cos(angle), math.sin(angle)
    X, Y, Z = p.place
    return Planted(p.kind, (c * X - s * Y + x, s * X + c * Y + y, Z), p.measures, p.way, p.through, p.more)


def random_plate(K: Any, rng: np.random.Generator, info: dict[str, float] | None = None) -> tuple[Any, list[Planted]]:
    """A plate of 2 to 4 by 2 to 3 fields with one feature or none in each, roundings and chamfers at its upright edges,
    and things that look like a feature and are none: a half hole at the border and a step. ``info`` gets the volume of
    the plate without its features ("bare")."""
    u, half = rng.uniform, 11.0
    nx, ny, T = int(rng.integers(2, 5)), int(rng.integers(2, 4)), rng.uniform(5.0, 16.0)
    a, b = 24.0 * nx + 10.0, 24.0 * ny + 10.0
    shape: Any = box(K, a, b, T)
    out: list[Planted] = []
    corner = {(0, 0): (0, 0), (0, 1): (0, b), (1, 0): (a, 0), (1, 1): (a, b)}
    for (i, j), (x, y) in corner.items():
        way = rng.integers(3)
        size = u(0.8, 4.0)
        here = _upright(K, shape, x, y)
        sx, sy = 1 - 2 * i, 1 - 2 * j
        if way == 1:
            f = K.BRepFilletAPI_MakeFillet(shape)
            f.Add(size, here[0])
            shape = f.Shape()
            e = size * (1 - math.sqrt(0.5))
            out.append(Planted("round", (x + sx * e, y + sy * e, T / 2), {"radius": size, "length": T}, more={"near": 0.31 * size}))
        elif way == 2:
            f = K.BRepFilletAPI_MakeChamfer(shape)
            f.Add(size, here[0])
            shape = f.Shape()
            out.append(Planted("chamfer", (x + sx * size / 2, y + sy * size / 2, T / 2), {"width": size * math.sqrt(2), "leg": size, "other_leg": size, "length": T}, more={"near": 1e-6}))
    bare = a * b * T
    if rng.integers(2):                                                            # looks like a hole, is open along its side
        half_hole = u(1.0, 3.0)
        shape = cut(K, shape, rod(K, half_hole, 3 * T, (a / 2, 0, -T)))
        bare -= pi * half_hole ** 2 / 2 * T
    side = rng.integers(3)
    if side == 1:                                                                  # a piece out of the far edge
        e, h = u(0.5, 3.0), u(0.2, 0.7) * T
        shape = cut(K, shape, box(K, 0.3 * a, 10.0, T, (0.3 * a, b - e, T - h)))
        out.append(Planted("notch", (0.45 * a, b - e, T - h), {"width": 0.3 * a, "leg": min(e, h), "other_leg": max(e, h)}))
    elif side == 2 and not any(p.place[1] > 0.5 * b for p in out):                  # a step along all of it is no feature
        e, h = u(0.5, 3.0), u(0.3, 0.8) * T
        shape = cut(K, shape, box(K, a + 2.0, 10.0, T, (-1.0, b - e, h)))
        bare -= a * e * (T - h)
    if info is not None:
        info["bare"] = bare
    for i in range(nx):
        for j in range(ny):
            what = str(rng.choice(KINDS))
            x, y, angle = 5.0 + 24.0 * (i + 0.5), 5.0 + 24.0 * (j + 0.5), float(rng.uniform(0, 2 * pi))
            away, on, planted = tool(K, rng, what, T, half * 0.72)
            if away is not None:
                shape = cut(K, shape, _put(K, away, x, y, angle))
            if on is not None:
                shape = fuse(K, shape, _put(K, on, x, y, angle))
            if what == "filleted boss":
                p = planted[0]
                r = p.measures["diameter"] / 2
                rf = u(0.1, 0.45) * min(r, p.measures["height"])
                at = [e for e in circles_of(K, shape) if abs(e[1] - r) < 1e-9 and np.linalg.norm(np.subtract(e[2], (x, y, T))) < 1e-6]
                f = K.BRepFilletAPI_MakeFillet(shape)
                f.Add(rf, at[0][0])
                shape = f.Shape()
                planted = [*planted, Planted("fillet", (0.0, 0.0, T + rf / 2), {"radius": rf, "length": pi * (2 * r + rf)}, more={"near": 1.1 * rf})]
            out += [_shift(p, x, y, angle) for p in planted]
    return shape, out


def circles_of(K: Any, shape: Any) -> list[tuple[Any, float, tuple[float, float, float]]]:
    """Edges that are circles, with their radius and centre."""
    out = []
    for e in edges_of(K, shape):
        c = K.BRepAdaptor_Curve(e)
        if c.GetType() == K.GeomAbs_CurveType.GeomAbs_Circle:
            o = c.Circle().Location()
            out.append((e, c.Circle().Radius(), (o.X(), o.Y(), o.Z())))
    return out


def random_placement(rng: np.random.Generator) -> np.ndarray:
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    T = np.eye(4)
    T[:3, :3] = Q * np.sign(np.linalg.det(Q))
    T[:3, 3] = rng.uniform(-300, 300, 3)
    return T


def compare(found: Any, planted: list[Planted], T: np.ndarray, size: float) -> tuple[list[str], list[str], float]:
    """What was planted and not found, what was found and not planted, and the largest error of a measure (over the size)."""
    left = dict(enumerate(found.items))
    missing, worst = [], 0.0
    for p in planted:
        at = T[:3, :3] @ np.asarray(p.place) + T[:3, 3]
        near = p.more.get("near", 1e-6)
        got = [(float(np.linalg.norm(np.asarray(f.place) - at)), k) for k, f in left.items() if f.kind == p.kind]
        # a hole that goes through may be named from either of its ends
        if p.through and p.way is None:
            low = T[:3, :3] @ (np.asarray(p.place) - (0, 0, p.measures["depth"])) + T[:3, 3]
            got += [(float(np.linalg.norm(np.asarray(left[k].place) - low)), k) for _, k in got]
        got = [g for g in got if g[0] <= near * (1 + 1e-9)]
        if not got:
            missing.append(f"{p.kind} {p.measures}")
            continue
        k = min(got)[1]
        f = left.pop(k)
        for name, v in p.measures.items():
            if name not in f.measures:
                missing.append(f"{p.kind}: no {name}")
                continue
            e = abs(f.measures[name] - v) / (1.0 if name.endswith(("angle", "steps", "bases")) else size * size if name == "area" else size)
            worst = max(worst, e)
            if e > 1e-3:
                missing.append(f"{p.kind}: {name} {f.measures[name]} for {v}")
        if p.way is not None and float(np.asarray(f.way) @ (T[:3, :3] @ np.asarray(p.way))) < 1 - 1e-9:
            missing.append(f"{p.kind}: direction")
        if p.through is not None and f.through is not p.through:
            missing.append(f"{p.kind}: through")
    return missing, [str(f) for f in left.values()], worst


# ------------------------------------------------------------------------------------------------ turned parts
def random_turned(K: Any, rng: np.random.Generator) -> tuple[Any, list[Planted]]:
    """A profile of one to five steps turned about z, with chamfers at its ends and a bore."""
    u, n = rng.uniform, int(rng.integers(1, 6))
    radii: list[float] = []
    while len(radii) < n:
        r = float(u(5.0, 25.0))
        if not radii or abs(r - radii[-1]) > 0.5:
            radii.append(r)
    lengths = [float(u(1.5, 30.0)) for _ in range(n)]
    at = np.concatenate([[0.0], np.cumsum(lengths)])
    total, most = float(at[-1]), max(radii)
    ends = [float(u(0.2, 0.25) * min(radii[k], lengths[k])) if rng.integers(2) else 0.0 for k in (0, -1)]
    bore = int(rng.integers(3))                                                          # none, through, blind
    b, deep = float(u(1.0, 0.75 * min(*radii, radii[0] - ends[0], radii[-1] - ends[1]))), float(u(0.2, 0.9) * total)
    inner = [(0.0, 0.0), (0.0, total)] if bore == 0 else [(b, 0.0), (b, total)] if bore == 1 else [(0.0, 0.0), (0.0, total - deep), (b, total - deep), (b, total)]
    outer = [(radii[0] - ends[0], 0.0)] + ([(radii[0], ends[0])] if ends[0] else [])
    for k in range(n - 1):
        outer += [(radii[k], float(at[k + 1])), (radii[k + 1], float(at[k + 1]))]
    outer += ([(radii[-1], total - ends[1])] if ends[1] else []) + [(radii[-1] - ends[1], total)]
    w = K.BRepBuilderAPI_MakePolygon()
    for r, z in [*outer, *inner[::-1]]:
        w.Add(K.gp_Pnt(r, 0.0, z))
    w.Close()
    face = K.BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
    shape = K.BRepPrimAPI_MakeRevol(face, K.gp_Ax1(K.gp_Pnt(0, 0, 0), K.gp_Dir(0, 0, 1)), 2 * pi).Shape()
    out = [Planted("shaft" if total >= 2 * most else "disc", (0.0, 0.0, 0.0), {"diameter": 2 * most, "length": total, **({"least_diameter": 2 * min(radii), "steps": n} if n > 1 else {})}, more={"near": total * (1 + 1e-9)})]
    own = list(lengths)                                                                  # without the chamfers
    own[0] -= ends[0]
    own[-1] -= ends[1]
    lo = list(at[:-1])
    lo[0] += ends[0]
    for k in range(n):
        near = [radii[j] for j in (k - 1, k + 1) if 0 <= j < n]
        mid = (0.0, 0.0, float(lo[k] + own[k] / 2))
        if near and radii[k] >= 1.3 * max(near) and own[k] <= radii[k]:
            out.append(Planted("flange", mid, {"diameter": 2 * radii[k], "thickness": own[k], "neck_diameter": 2 * max(near)}))
        if len(near) == 2 and radii[k] < min(near) and own[k] <= radii[k]:
            out.append(Planted("ring groove", mid, {"diameter": 2 * radii[k], "width": own[k], "depth": min(near) - radii[k]}))
    if bore == 1:
        out.append(Planted("through hole", (0.0, 0.0, total), {"diameter": 2 * b, "depth": total}, None, True))
        volume = sum(pi * r * r * l for r, l in zip(radii, lengths, strict=True)) - pi * b * b * total
        for r, c in ((radii[0], ends[0]), (radii[-1], ends[1])):
            volume -= pi * r * r * c - pi * c / 3 * (r * r + r * (r - c) + (r - c) ** 2)
        if total >= 1.5 * 2 * most and pi * b * b / (pi * b * b + volume / total) >= 0.25:
            out.append(Planted("hollow section", (0.0, 0.0, total), {"length": total, "width": 2 * most, "opening_area": pi * b * b, "wall_area": volume / total}, more={"near": total * (1 + 1e-9)}))
    elif bore == 2:
        out.append(Planted("blind hole", (0.0, 0.0, total), {"diameter": 2 * b, "depth": deep}, (0.0, 0.0, -1.0), False))
    return shape, out


# ------------------------------------------------------------------------------------------------ thin parts
THIN_KINDS = ("angle", "channel", "tee", "beam", "box tube", "tray", "tube")


def random_thin(K: Any, rng: np.random.Generator, what: str) -> tuple[Any, list[Planted], dict[float, int]]:
    """Rolled sections, a tray and tubes; also the thicknesses of its thin walls with how many walls have them."""
    u = rng.uniform
    t, s = float(u(1.0, 3.0)), float(u(1.0, 3.0))
    a, b, L = float(u(12.0, 20.0)) * max(t, s), float(u(6.5, 11.0)) * max(t, s), float(u(60.0, 200.0))
    right = pi / 2

    def raised(P: list[tuple[float, float]]) -> Any:
        return prism(K, P, L)
    if what == "angle":
        shape = raised([(0, 0), (a, 0), (a, t), (s, t), (s, b), (0, b)])
        out = [Planted("flange", (s, t, L / 2), {"thickness": s, "height": b - t, "length": L, "corner_angle": right}, (0, 1, 0))]
        return shape, out, {t: 1, s: 1} if t != s else {t: 2}
    if what == "channel":
        shape = raised([(0, 0), (a, 0), (a, b), (a - s, b), (a - s, t), (s, t), (s, b), (0, b)])
        out = [Planted("flange", (x, t, L / 2), {"thickness": s, "height": b - t, "length": L, "corner_angle": right}, (0, 1, 0)) for x in (s, a - s)]
        out.append(Planted("groove", (a / 2, b, L / 2), {"width": a - 2 * s, "length": L, "depth": b - t}, (0, -1, 0)))
        return shape, out, {t: 1, s: 2}
    if what == "tee":
        shape = raised([(0, 0), (a, 0), (a, t), (a / 2 + s / 2, t), (a / 2 + s / 2, b), (a / 2 - s / 2, b), (a / 2 - s / 2, t), (0, t)])
        return shape, [Planted("rib", (a / 2, t, L / 2), {"thickness": s, "height": b - t, "length": L, "bases": 1}, (0, 1, 0))], {t: 2, s: 1}
    if what == "beam":
        c = a / 2
        shape = raised([(0, 0), (a, 0), (a, t), (c + s / 2, t), (c + s / 2, b - t), (a, b - t), (a, b), (0, b), (0, b - t), (c - s / 2, b - t), (c - s / 2, t), (0, t)])
        out = [Planted("rib", (c, 0, L / 2), {"thickness": s, "height": b - 2 * t, "length": L, "bases": 2}, more={"near": b})]
        out += [Planted("groove", (x, b / 2, L / 2), {"width": b - 2 * t, "length": L, "depth": (a - s) / 2}, (d, 0, 0)) for x, d in ((0.0, 1.0), (a, -1.0))]
        return shape, out, {t: 4, s: 1}
    if what == "box tube":
        shape = cut(K, box(K, a, b, L), box(K, a - 2 * s, b - 2 * t, 3 * L, (s, t, -L)))
        w, l = sorted((a - 2 * s, b - 2 * t))
        out = [Planted("slot" if l / w >= LONG else "window", (a / 2, b / 2, L), {"width": w, "length": l, "depth": L, "area": w * l}, None, True)]
        if 1.5 * math.hypot(a, b) <= L and w * l / (a * b) >= 0.25:
            out.append(Planted("hollow section", (a / 2, b / 2, L), {"length": L, "width": math.hypot(a, b), "opening_area": w * l, "wall_area": a * b - w * l}, more={"near": L * (1 + 1e-9)}))
        return shape, out, {t: 2, s: 2}
    if what == "tray":
        shape = cut(K, box(K, 2 * a, a, b), box(K, 2 * a - 2 * s, a - 2 * s, 3 * b, (s, s, t)))
        w, l = a - 2 * s, 2 * a - 2 * s
        out = [Planted("pocket", (a, a / 2, b), {"width": w, "length": l, "depth": b - t, "area": w * l}, (0, 0, -1), False)]
        out += [Planted("flange", p, {"thickness": s, "height": b - t, "length": m, "corner_angle": right}, (0, 0, 1))
                for p, m in (((s, a / 2, t), w), ((2 * a - s, a / 2, t), w), ((a, s, t), l), ((a, a - s, t), l))]
        return shape, out, {t: 1, s: 4}
    r = float(u(5.5, 12.0)) * t
    shape = cut(K, rod(K, r, L), rod(K, r - t, 3 * L, (0, 0, -L)))
    long = 2 * r <= L
    out = [Planted("shaft" if long else "disc", (0, 0, 0), {"diameter": 2 * r, "length": L}, more={"near": L * (1 + 1e-9)}), Planted("through hole", (0, 0, L), {"diameter": 2 * (r - t), "depth": L}, None, True)]
    if 3 * r <= L:
        out.append(Planted("hollow section", (0, 0, L), {"length": L, "width": 2 * r, "opening_area": pi * (r - t) ** 2, "wall_area": pi * (2 * r - t) * t}, more={"near": L * (1 + 1e-9)}))
    return shape, out, {t: 1}


# ------------------------------------------------------------------------------------------------ repeated holes
def random_pattern(K: Any, rng: np.random.Generator) -> tuple[Any, dict[str, Any]]:
    """A round or square plate with equal holes in a circle, an arc, a grid or a row, and others of other sizes."""
    u = rng.uniform
    kind = str(rng.choice(["circle", "bolt circle", "arc", "grid", "row"]))
    T, d = float(u(4.0, 12.0)), float(u(1.5, 3.0))
    phase = float(u(0, 2 * pi))
    P: list[tuple[float, float]]
    want: dict[str, Any]
    if kind in ("circle", "bolt circle", "arc"):
        n = int(rng.integers(3, 13)) if kind != "arc" else int(rng.integers(3, 7))
        R = float(u(25.0, 55.0))
        step = 2 * pi / n if kind != "arc" else float(u(0.2, 0.6))
        if kind == "circle" and n == 4:                                   # without a middle that would be a square grid
            n, step = 5, 2 * pi / 5
        P = [(R * math.cos(phase + k * step), R * math.sin(phase + k * step)) for k in range(n)]
        want = {"kind": "circle", "number": n, "radius": R, "angle": step, "whole": kind != "arc", "centre": (0.0, 0.0)}
    else:
        n, m = int(rng.integers(3, 6)), int(rng.integers(2, 5)) if kind == "grid" else 1
        p, q = float(u(7.0, 11.0)), float(u(12.0, 17.0))
        c, s = math.cos(phase), math.sin(phase)
        P = [(c * x - s * y, s * x + c * y) for i in range(n) for j in range(m) for x, y in [((i - (n - 1) / 2) * p, (j - (m - 1) / 2) * q)]]
        want = {"kind": "grid" if m > 1 else "row", "number": n * m, "pitches": (p, q) if m > 1 else (p,), "counts": (n, m) if m > 1 else (n,)}
    shape: Any = rod(K, 75.0, T) if rng.integers(2) else box(K, 150, 150, T, (-75, -75, 0))
    tools = [rod(K, d, 3 * T, (x, y, -T)) for x, y in P]
    if kind in ("bolt circle", "arc"):
        tools.append(rod(K, float(u(4.0, 12.0)), 3 * T, (0, 0, -T)))
    for _ in range(int(rng.integers(0, 4))):                                               # others, of other sizes
        x, y = (float(v) for v in u(-48, 48, 2))
        e = d + float(u(0.3, 1.5))
        if all(math.hypot(x - p, y - q) > d + e + 0.5 for p, q in P) and math.hypot(x, y) > 12.0 + e + 0.5:
            tools.append(rod(K, e, 3 * T, (x, y, -T)))
            P.append((x, y))
    return cut(K, shape, *tools), {**want, "diameter": 2 * d, "level": (0.0, T)}
