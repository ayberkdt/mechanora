"""Drawings whose faces have a role that is known from the numbers, for any set of dimensions."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
from _cad_samples import box, cut, fuse, prism, rod


@dataclass(frozen=True)
class Drawing:
    """``draw(v)``: the shape for a set of dimensions; ``roles(v)``: name of a role to a test on a face; ``ranges``."""

    name: str
    draw: Callable[[Any, dict[str, float]], Any]
    roles: Callable[[dict[str, float]], dict[str, Callable[[Any], bool]]]
    ranges: dict[str, tuple[float, float]]

    def random(self, rng: np.random.Generator) -> dict[str, float]:
        return {k: float(rng.uniform(a, b)) for k, (a, b) in self.ranges.items()}


def plane(axis: int, at: float, sign: int, lo: Any = (None, None, None), hi: Any = (None, None, None)) -> Callable[[Any], bool]:
    """A plane across an axis at a height, looking along ``sign``; ``lo`` and ``hi`` bound the centre of the face."""
    def f(x: Any) -> bool:
        n, c = np.array(x.form.axis or (0, 0, 0)) * x.sense, x.centre
        return x.kind == "plane" and n[axis] * sign > 0.999999 and abs(c[axis] - at) < 1e-6 and \
            all((a is None or c[i] > a) and (b is None or c[i] < b) for i, (a, b) in enumerate(zip(lo, hi, strict=True)))
    return f


def hole(axis: int, x: float, y: float, inside: bool = False) -> Callable[[Any], bool]:
    o = [i for i in range(3) if i != axis]
    return lambda f: f.kind == "cylinder" and f.inside is inside and abs(f.form.origin[o[0]] - x) < 1e-6 and abs(f.form.origin[o[1]] - y) < 1e-6 and abs(f.form.axis[axis]) > 0.999999


def _plate(K: Any, v: dict[str, float]) -> Any:
    r = v["hole"] / 2
    return cut(K, box(K, v["w"], v["d"], v["t"]), *(rod(K, r, 3 * v["t"], (x, y, -v["t"])) for x in (v["m"], v["w"] - v["m"]) for y in (v["m"], v["d"] - v["m"])))


def _plate_roles(v: dict[str, float]) -> dict[str, Any]:
    m, w, d = v["m"], v["w"], v["d"]
    return {"bottom": plane(2, 0, -1), "top": plane(2, v["t"], 1), "left": plane(0, 0, -1), "right": plane(0, w, 1), "front": plane(1, 0, -1), "back": plane(1, d, 1),
            "hole 1": hole(2, m, m), "hole 2": hole(2, m, d - m), "hole 3": hole(2, w - m, m), "hole 4": hole(2, w - m, d - m)}


def _angle(K: Any, v: dict[str, float]) -> Any:
    """An L with a rounded inner corner, two holes in the foot and one in the wall."""
    t = v["t"]
    s = fuse(K, box(K, v["w"], v["d"], t), box(K, t, v["d"], v["h"]))
    f = K.BRepFilletAPI_MakeFillet(s)
    from _cad_samples import edges_of
    for e in edges_of(K, s):
        c = K.BRepAdaptor_Curve(e)
        p = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()))
        if abs(p.X() - t) < 1e-9 and abs(p.Z() - t) < 1e-9:
            f.Add(v["r"], e)
    s = f.Shape()
    x = v["w"] - v["e"]
    return cut(K, s, rod(K, v["hole"] / 2, 4 * t, (x, v["d"] / 4, -t)), rod(K, v["hole"] / 2, 4 * t, (x, 3 * v["d"] / 4, -t)),
               rod(K, v["bore"] / 2, 4 * t, (-t, v["d"] / 2, v["h"] - v["e"]), (1, 0, 0)))


def _angle_roles(v: dict[str, float]) -> dict[str, Any]:
    t, w, d, h, x = v["t"], v["w"], v["d"], v["h"], v["w"] - v["e"]
    return {"foot below": plane(2, 0, -1), "foot above": plane(2, t, 1), "wall behind": plane(0, 0, -1), "wall before": plane(0, t, 1), "tip of the foot": plane(0, w, 1),
            "tip of the wall": plane(2, h, 1), "side 0": plane(1, 0, -1), "side 1": plane(1, d, 1), "hole 1": hole(2, x, d / 4), "hole 2": hole(2, x, 3 * d / 4),
            "bore": hole(0, d / 2, h - v["e"]), "rounding": lambda f: f.kind == "cylinder" and abs(f.form.axis[1]) > 0.99}


def _shaft(K: Any, v: dict[str, float]) -> Any:
    a, b, c = v["a"], v["b"], v["c"]
    return cut(K, fuse(K, rod(K, v["r1"], a), rod(K, v["r2"], b, (0, 0, a)), rod(K, v["r3"], c, (0, 0, a + b))), rod(K, v["r0"], 2 * (a + b + c), (0, 0, -1)))


def _shaft_roles(v: dict[str, float]) -> dict[str, Any]:
    a, b, c = v["a"], v["b"], v["c"]
    at = lambda z, r: (lambda f: f.kind == "cylinder" and f.inside is True and abs(f.form.radius - r) < 1e-9 and abs(f.centre[2] - z) < 1e-6)          # noqa: E731
    return {"end 0": plane(2, 0, -1), "end 1": plane(2, a + b + c, 1), "step 0": plane(2, a, -1), "step 1": plane(2, a + b, 1),
            "seat 0": at(a / 2, v["r1"]), "collar": at(a + b / 2, v["r2"]), "seat 1": at(a + b + c / 2, v["r3"]), "bore": lambda f: f.kind == "cylinder" and f.inside is False}


def _channel(K: Any, v: dict[str, float]) -> Any:
    """A channel with unequal flanges and a rib."""
    t, w, h, g, L = v["t"], v["w"], v["h"], v["g"], v["L"]
    return fuse(K, box(K, w, L, t), box(K, t, L, h), box(K, t, L, g, (w - t, 0, 0)), box(K, w, v["s"], min(h, g) * 0.6, (0, v["y"], 0)))


def _channel_roles(v: dict[str, float]) -> dict[str, Any]:
    t, w, h, g, L, y, s = v["t"], v["w"], v["h"], v["g"], v["L"], v["y"], v["s"]
    return {"below": plane(2, 0, -1), "outside 0": plane(0, 0, -1), "outside 1": plane(0, w, 1), "tip 0": plane(2, h, 1), "tip 1": plane(2, g, 1), "end 0": plane(1, 0, -1),
            "end 1": plane(1, L, 1), "rib 0": plane(1, y, -1), "rib 1": plane(1, y + s, 1), "rib above": plane(2, min(h, g) * 0.6, 1),
            "floor 0": plane(2, t, 1, hi=(None, y, None)), "floor 1": plane(2, t, 1, lo=(None, y + s, None))}


def _housing(K: Any, v: dict[str, float]) -> Any:
    """A box with a pocket, a boss in it with a blind hole, and a window in one side."""
    a, b, h, t = v["a"], v["b"], v["h"], v["t"]
    s = cut(K, box(K, a, b, h), box(K, a - 2 * t, b - 2 * t, h, (t, t, v["f"])))
    s = fuse(K, s, rod(K, v["R"], v["f"] + v["k"], (v["x"], b / 2, 0)))
    return cut(K, s, rod(K, v["r"], h, (v["x"], b / 2, v["f"] + v["k"] - v["deep"])), box(K, 3 * t, v["u"], v["q"], (a - 2 * t, b / 2 - v["u"] / 2, h - v["q"] - t)))


def _housing_roles(v: dict[str, float]) -> dict[str, Any]:
    a, b, h, t, x = v["a"], v["b"], v["h"], v["t"], v["x"]
    return {"below": plane(2, 0, -1), "rim": plane(2, h, 1), "outside 0": plane(0, 0, -1), "outside 1": plane(0, a, 1), "outside 2": plane(1, 0, -1), "outside 3": plane(1, b, 1),
            "inside 0": plane(0, t, 1), "inside 1": plane(0, a - t, -1), "inside 2": plane(1, t, 1), "inside 3": plane(1, b - t, -1), "floor": plane(2, v["f"], 1),
            "boss": hole(2, x, b / 2, True), "thread": hole(2, x, b / 2, False), "boss above": plane(2, v["f"] + v["k"], 1), "bottom of the thread": plane(2, v["f"] + v["k"] - v["deep"], 1),
            "window below": plane(2, h - v["q"] - t, 1), "window above": plane(2, h - t, -1)}


def _wedge(K: Any, v: dict[str, float]) -> Any:
    """A five-sided outline whose angles change, with one hole across."""
    s = prism(K, [(0, 0), (v["a"], 0), (v["a"] + v["p"], v["b"]), (v["a"] / 2, v["b"] + v["q"]), (-v["n"], v["b"])], v["h"])
    return cut(K, s, rod(K, v["r"], 3 * v["h"], (v["a"] / 2, v["b"] / 2, -v["h"])))


def _wedge_roles(v: dict[str, float]) -> dict[str, Any]:
    mid = {"foot": (v["a"] / 2, 0.0), "right": (v["a"] + v["p"] / 2, v["b"] / 2), "right above": ((v["a"] * 1.5 + v["p"]) / 2, v["b"] + v["q"] / 2),
           "left above": ((v["a"] / 2 - v["n"]) / 2, v["b"] + v["q"] / 2), "left": (-v["n"] / 2, v["b"] / 2)}
    near = lambda p: (lambda f: f.kind == "plane" and np.hypot(f.centre[0] - p[0], f.centre[1] - p[1]) < 1e-6 and abs(f.centre[2] - v["h"] / 2) < 1e-6)      # noqa: E731
    return {**{k: near(p) for k, p in mid.items()}, "below": plane(2, 0, -1), "above": plane(2, v["h"], 1), "hole": hole(2, v["a"] / 2, v["b"] / 2)}


def _flange(K: Any, v: dict[str, float]) -> Any:
    """Drawn after the thresholds were fixed: a flange with a neck, a ring of six holes and a groove."""
    s = cut(K, fuse(K, rod(K, v["R"], v["t"]), rod(K, v["n"], v["t"] + v["k"])), rod(K, v["b"], 200, (0, 0, -50)))
    P = v["b"] + 0.5 * (v["R"] + v["n"]) - v["b"]
    s = cut(K, s, *(rod(K, v["h"], 60, (P * np.cos(a), P * np.sin(a), -20)) for a in np.arange(6) * np.pi / 3 + 0.2))
    return cut(K, s, cut(K, rod(K, v["b"] + 0.7 * (v["n"] - v["b"]), 1.0, (0, 0, v["t"] + v["k"] - 1.0)), rod(K, v["b"] + 0.3 * (v["n"] - v["b"]), 3.0, (0, 0, v["t"] + v["k"] - 2.0))))


def _flange_roles(v: dict[str, float]) -> dict[str, Any]:
    t, k = v["t"], v["k"]
    P = 0.5 * (v["R"] + v["n"])
    ring = lambda r, inside: (lambda f: f.kind == "cylinder" and f.inside is inside and abs(f.form.radius - r) < 1e-9 and np.hypot(*f.form.origin[:2]) < 1e-6)     # noqa: E731
    edge = lambda f, a, b: abs(f.area - np.pi * (b * b - a * a)) < 1e-6 * f.area                                                                              # noqa: E731
    g0, g1 = v["b"] + 0.3 * (v["n"] - v["b"]), v["b"] + 0.7 * (v["n"] - v["b"])
    return {"below": plane(2, 0, -1), "flange above": plane(2, t, 1), "rim": ring(v["R"], True), "neck": ring(v["n"], True), "bore": ring(v["b"], False),
            "groove floor": plane(2, t + k - 1.0, 1), "inner lip": lambda f: plane(2, t + k, 1)(f) and edge(f, v["b"], g0), "outer lip": lambda f: plane(2, t + k, 1)(f) and edge(f, g1, v["n"]),
            **{f"hole {i}": hole(2, P * np.cos(a), P * np.sin(a)) for i, a in enumerate(np.arange(6) * np.pi / 3 + 0.2)}}


def _tee(K: Any, v: dict[str, float]) -> Any:
    """Drawn after the thresholds were fixed: a tee with two different slots in its web and one bevelled corner."""
    s = fuse(K, box(K, v["w"], v["L"], v["t"], (-v["w"] / 2, 0, 0)), box(K, v["s"], v["L"], v["h"], (-v["s"] / 2, 0, 0)))
    s = cut(K, s, box(K, 60, v["p"], v["q"], (-30, v["L"] * 0.2, v["h"] * 0.5)), box(K, 60, v["p"] * 1.5, v["q"], (-30, v["L"] * 0.6, v["h"] * 0.5)))
    f = K.BRepFilletAPI_MakeChamfer(s)
    from _cad_samples import edges_of
    for e in edges_of(K, s):
        c = K.BRepAdaptor_Curve(e)
        p = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()))
        if abs(p.X() - v["w"] / 2) < 1e-9 and abs(p.Y()) < 1e-9 and abs(p.Z() - v["t"] / 2) < 1e-9:
            f.Add(v["c"], e)
    return f.Shape()


def _tee_roles(v: dict[str, float]) -> dict[str, Any]:
    w, L, t, h, s, p, q = (v[k] for k in ("w", "L", "t", "h", "s", "p", "q"))
    a, b, z = L * 0.2, L * 0.6, h * 0.5
    return {"below": plane(2, 0, -1), "crest": plane(2, h, 1), "web 0": plane(0, -s / 2, -1), "web 1": plane(0, s / 2, 1), "edge 0": plane(0, -w / 2, -1), "edge 1": plane(0, w / 2, 1),
            "flange 0": plane(2, t, 1, hi=(0, None, None)), "flange 1": plane(2, t, 1, lo=(0, None, None)), "back": plane(1, L, 1), "front": plane(1, 0, -1),
            "slot A floor": plane(2, z, 1, hi=(None, b, None)), "slot B floor": plane(2, z, 1, lo=(None, b, None)), "slot A roof": plane(2, z + q, -1, hi=(None, b, None)),
            "slot B roof": plane(2, z + q, -1, lo=(None, b, None)), "slot A end": plane(1, a, 1), "slot B end": plane(1, b + 1.5 * p, -1),
            "bevel": lambda f: f.kind == "plane" and abs(abs(f.form.axis[0]) - 0.5 ** 0.5) < 1e-6}


DRAWINGS = (
    Drawing("plate with four holes", _plate, _plate_roles, {"w": (60, 140), "d": (50, 100), "t": (4, 15), "hole": (4, 12), "m": (9, 20)}),
    Drawing("angle bracket", _angle, _angle_roles, {"w": (50, 110), "d": (40, 80), "h": (40, 110), "t": (4, 9), "r": (1, 6), "e": (12, 20), "hole": (4, 10), "bore": (6, 16)}),
    Drawing("stepped shaft", _shaft, _shaft_roles, {"a": (20, 60), "b": (8, 40), "c": (15, 50), "r1": (8, 14), "r2": (16, 26), "r3": (8, 14), "r0": (2, 6)}),
    Drawing("channel with a rib", _channel, _channel_roles, {"w": (40, 90), "h": (25, 60), "g": (25, 60), "t": (2, 5), "L": (80, 200), "y": (20, 50), "s": (2, 6)}),
    Drawing("housing", _housing, _housing_roles, {"a": (70, 130), "b": (50, 90), "h": (30, 60), "t": (3, 7), "f": (3, 8), "R": (6, 9), "r": (2, 4), "k": (6, 14), "deep": (3, 5), "x": (22, 40), "u": (10, 25), "q": (6, 12)}),
    Drawing("five sides", _wedge, _wedge_roles, {"a": (30, 60), "b": (25, 60), "p": (5, 20), "q": (8, 25), "n": (3, 20), "h": (5, 25), "r": (3, 8)}),
    Drawing("flange", _flange, _flange_roles, {"R": (45, 80), "n": (22, 32), "b": (8, 16), "t": (6, 16), "k": (10, 40), "h": (2, 5)}),
    Drawing("slotted tee", _tee, _tee_roles, {"w": (40, 90), "L": (100, 220), "t": (3, 8), "s": (3, 7), "h": (30, 70), "p": (10, 18), "q": (5, 9), "c": (4, 9)}),
)
