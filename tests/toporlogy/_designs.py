"""Five small designs by densities, with faces that must not change (GP_G10). ``python tests/toporlogy/_designs.py`` makes
them again (about two minutes) and stores the densities in ``data/designs.npz``. ``DUTY``: the same supports and loads
for a solid, by the names that :mod:`toporlogy.workflow.rebuild` gives to the sides of the roles."""
from __future__ import annotations

import sys
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy import OC, SIMP, BetaContinuation, Compliance, Constraint, Domain, Elasticity, Study, Volume, standard_chain
from toporlogy.post import finalize
from toporlogy.post.primitives import BoxPrimitive, Cut, CylinderPrimitive, Keep, Role

STORE = Path(__file__).parent / "data" / "designs.npz"
Select = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class Design:
    """``held``: places that are fixed; ``cases``: {name: [(places, total force)]}; ``roles``: exact faces; lengths in mm,
    a voxel is ``h``."""

    name: str
    shape: tuple[int, int, int]
    h: float
    held: Select
    cases: dict[str, list[tuple[Select, tuple[float, float, float]]]]
    roles: list[Role]
    volume: float = 0.3
    keep: Callable[[np.ndarray], np.ndarray] | None = None
    more: dict[str, Any] = field(default_factory=dict)

    def domain(self) -> Domain:
        c = (np.stack(np.meshgrid(*[np.arange(n) + 0.5 for n in self.shape], indexing="ij"), -1) * self.h).reshape(-1, 3)
        keep, void = np.zeros(len(c), bool), np.zeros(len(c), bool)
        for r in self.roles:
            inside = r.shape.sdf(c) < 0.0
            keep |= inside & isinstance(r, Keep)
            void |= inside & isinstance(r, Cut)
        return Domain(self.shape, h=self.h, keep=(keep & ~void).reshape(self.shape), void=void.reshape(self.shape))

    def densities(self, rounds: int = 45) -> np.ndarray:
        d = self.domain()
        X = d.node_coords() if callable(getattr(d, "node_coords", None)) else None
        assert X is not None
        fixed = d.dofs(np.flatnonzero(self.held(X)))
        F = d.load_vector(len(self.cases))
        for i, parts in enumerate(self.cases.values()):
            for where, force in parts:
                n = np.flatnonzero(where(X))
                assert len(n), self.name
                for c, f in enumerate(force):
                    F[d.dofs(n, c), i] += f / len(n)
        chain = standard_chain(d, 1.6 * self.h, projection=True)
        st = Study(d, Elasticity(d, fixed, nu=0.3), F, chain, SIMP(d), Compliance(),
                   [Constraint(Volume(), self.volume, scale=1.0)], OC(dv_scale=d.n_active),
                   BetaContinuation(chain, 1.0, 8.0, 15, 0.01))
        return np.asarray(st.run(max_iter=rounds, tol=0.005).xphys).reshape(self.shape)


def _box(lo: Any, hi: Any, name: str) -> Keep:
    return Keep(BoxPrimitive(lo, hi), name=name)


def _around(at: Any, axis: int, r: float, tol: float) -> Select:
    """Nodes near the wall of a bore."""
    o = [i for i in range(3) if i != axis]
    return lambda X: np.hypot(X[:, o[0]] - at[o[0]], X[:, o[1]] - at[o[1]]) < r + tol


def designs() -> list[Design]:
    e = 1e-6
    out = [
        Design("cantilever", (30, 10, 12), 2.0, lambda X: X[:, 0] < e,
               {"tip": [(lambda X: (X[:, 0] > 60 - e) & (X[:, 2] < 4 + e), (0.0, 0.0, -500.0))]},
               [_box((0, 0, 0), (3, 20, 24), "clamp plate"), _box((57, 0, 0), (60, 20, 4), "load pad")]),
        Design("bridge", (36, 10, 14), 2.0, lambda X: (X[:, 2] < e) & ((X[:, 0] < 6 + e) | (X[:, 0] > 66 - e)),
               {"deck": [(lambda X: X[:, 2] > 28 - e, (0.0, 0.0, -2000.0))],
                "side": [(lambda X: X[:, 2] > 28 - e, (300.0, 200.0, -500.0))]},
               [_box((0, 0, 0), (6, 20, 3), "foot left"), _box((66, 0, 0), (72, 20, 3), "foot right"),
                _box((0, 0, 25), (72, 20, 28), "deck")], 0.35),
        Design("bracket", (28, 16, 16), 2.0, lambda X: (X[:, 0] < 6 + e) & (
            _around((0, 8, 8), 0, 3, 1.5)(X) | _around((0, 24, 8), 0, 3, 1.5)(X) | _around((0, 16, 26), 0, 3, 1.5)(X)),
               {"pull": [(lambda X: _around((48, 0, 16), 1, 4, 1.5)(X) & (X[:, 0] > 40), (0.0, 0.0, -800.0))],
                "side": [(lambda X: _around((48, 0, 16), 1, 4, 1.5)(X) & (X[:, 0] > 40), (300.0, 400.0, 0.0))]},
               [Keep(CylinderPrimitive((3, y, z), (1, 0, 0), 6.0, 6.0), name=f"boss {i}")
                for i, (y, z) in enumerate(((8, 8), (24, 8), (16, 26)), 1)] + [
                    Keep(CylinderPrimitive((48, 16, 16), (0, 1, 0), 7.0, 12.0), name="lug")] + [
                        Cut(CylinderPrimitive((3, y, z), (1, 0, 0), 3.0), name=f"bolt {i}")
                        for i, (y, z) in enumerate(((8, 8), (24, 8), (16, 26)), 1)] + [
                            Cut(CylinderPrimitive((48, 16, 16), (0, 1, 0), 4.0), name="bore")], 0.28),
        Design("stool", (16, 16, 20), 2.0, lambda X: (X[:, 2] < e) & (
            np.minimum(X[:, 0], 32 - X[:, 0]) < 6 + e) & (np.minimum(X[:, 1], 32 - X[:, 1]) < 6 + e),
               {"down": [(lambda X: X[:, 2] > 40 - e, (0.0, 0.0, -3000.0))],
                "turn": [(lambda X: (X[:, 2] > 37) & (X[:, 0] < e), (0.0, 400.0, 0.0)),
                         (lambda X: (X[:, 2] > 37) & (X[:, 0] > 32 - e), (0.0, -400.0, 0.0))]},
               [_box((0, 0, 37), (32, 32, 40), "seat")] + [
                   _box((x, y, 0), (x + 6, y + 6, 3), f"foot {i}") for i, (x, y) in enumerate(((0, 0), (26, 0), (0, 26), (26, 26)), 1)],
               0.25),
        Design("crank", (32, 8, 18), 2.0, _around((10, 0, 10), 1, 5, 1.5),
               {"push": [(lambda X: (X[:, 2] > 36 - e) & (X[:, 0] < 6 + e), (900.0, 0.0, -200.0))],
                "lift": [(lambda X: (X[:, 0] > 64 - e) & (X[:, 2] < 4 + e), (0.0, 100.0, 300.0))]},
               [Keep(CylinderPrimitive((10, 8, 10), (0, 1, 0), 8.0, 16.0), name="hub"), _box((61, 0, 0), (64, 16, 4), "end"),
                _box((0, 0, 33), (6, 16, 36), "pad"), Cut(CylinderPrimitive((10, 8, 10), (0, 1, 0), 5.0), name="shaft")], 0.3)]
    return out


DUTY: dict[str, tuple[tuple[str, ...], dict[str, tuple[tuple[str, tuple[float, float, float]], ...]]]] = {
    "cantilever": (("clamp plate -x",), {"tip": (("load pad +x", (0.0, 0.0, -500.0)),)}),
    "bridge": (("foot left -z", "foot right -z"), {"deck": (("deck +z", (0.0, 0.0, -2000.0)),),
                                                   "side": (("deck +z", (300.0, 200.0, -500.0)),)}),
    "bracket": (("bolt 1", "bolt 2", "bolt 3"), {"pull": (("bore", (0.0, 0.0, -800.0)),),
                                                 "side": (("bore", (300.0, 400.0, 0.0)),)}),
    "stool": (tuple(f"foot {i} -z" for i in (1, 2, 3, 4)), {
        "down": (("seat +z", (0.0, 0.0, -3000.0)),),
        "turn": (("seat -x", (0.0, 400.0, 0.0)), ("seat +x", (0.0, -400.0, 0.0)))}),
    "crank": (("shaft",), {"push": (("pad +z", (900.0, 0.0, -200.0)),), "lift": (("end +x", (0.0, 100.0, 300.0)),)})}


BOSSES = "bracket in its bosses"


def bracket_in_its_bosses() -> Design:
    """The bracket once more, with the same densities. ``DUTY`` holds the walls of its holes as far as they go through the
    part, nearly to the lug; it was made for bolts that hold it in the bosses, x < 6 (found at D7 after the first run of
    GP_G10d). Here a hole is two roles, one behind the other, and only the first is held."""
    q = next(d for d in designs() if d.name == "bracket")
    roles = [r for r in q.roles if not (isinstance(r, Cut) and str(r.name).startswith("bolt"))]
    for i, (y, z) in enumerate(((8, 8), (24, 8), (16, 26)), 1):
        roles += [Cut(CylinderPrimitive((-2, y, z), (1, 0, 0), 3.0, 16.0), name=f"bolt {i}"),            # x from -10 to 6
                  Cut(CylinderPrimitive((44, y, z), (1, 0, 0), 3.0, 80.0), name=f"way {i}")]             # from 4 on
    return replace(q, name=BOSSES, roles=roles)


DUTY[BOSSES] = DUTY["bracket"]


def densities(name: str) -> np.ndarray:
    with np.load(STORE) as f:
        return f["bracket" if name == BOSSES else name].astype(float) / 255.0


NAMES = ("cantilever", "bridge", "bracket", "stool", "crank")


@lru_cache(maxsize=1)
def finished(name: str) -> Any:
    """The design after :func:`toporlogy.post.finalize`, with its exact roles."""
    q = next(d for d in [*designs(), bracket_in_its_bosses()] if d.name == name)
    d = q.domain()
    return finalize(d, densities(name).reshape(d.shape), preserve=q.roles)


if __name__ == "__main__":
    import time
    which = sys.argv[1:]
    got = dict(np.load(STORE)) if STORE.is_file() else {}
    for q in designs():
        if which and q.name not in which:
            continue
        t = time.time()
        x = q.densities()
        got[q.name] = np.rint(255.0 * np.clip(x, 0.0, 1.0)).astype(np.uint8)
        print(q.name, q.shape, f"mean {x.mean():.3f}, grey {(4 * x * (1 - x)).mean():.3f}, {time.time() - t:.0f} s")
    np.savez_compressed(STORE, **got)
    print(STORE, STORE.stat().st_size)
