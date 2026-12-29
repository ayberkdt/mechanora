"""D2: a composite half wing, a skin with a closed box under it, from a FreeCAD document to flutter and back.

    python examples/geometry_program/demos/d2_composite_wing.py --reduced

FreeCAD draws the wing (``d2_draw.py``) -> middle surfaces of skin and spars -> shells and a beam, held against solids
in metal -> plies for every wall -> vibration, divergence and flutter -> the thinnest plies that keep the speed -> walls
of the document, analysed again from the new drawing. Numbers and targets: ``d2_composite_wing.yaml``."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, main

from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.cad.model import CadPart
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.second_opinion import SecondOpinion
from toporlogy.fem.flexible_wing import LatticeAir
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.shell import ShellMesh
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.flutter import DesignedWing, SpeedRatio
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, laminate_study
from toporlogy.optimization.laminate_responses import DisplacementRatio, LaminateMass
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.workflow.slender import beam_of
from toporlogy.workflow.thin import ShellOfPart, shell_of

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "foundations"))
import tailored_wing as tw  # noqa: E402

WALLS = ("upper", "lower", "spar")
ANGLES = (0, 45)


def by_hand(D: dict[str, float]) -> tuple[float, float]:
    """(volume, area of the middle surfaces), mm"""
    wide = D["rear"] - D["front"]
    section = D["chord"] * D["upper"] + wide * D["lower"] + 2 * D["spar"] * (D["height"] - D["upper"] - D["lower"])
    middles = D["chord"] + (wide - D["spar"]) + 2 * (D["height"] - 0.5 * (D["upper"] + D["lower"]))
    return D["span"] * section, D["span"] * middles


def wall_of(s: ShellOfPart) -> np.ndarray:
    """0 upper skin, 1 lower skin, 2 spars, for every element."""
    c = s.mesh.nodes[s.mesh.facets].mean(axis=1)
    flat = np.abs(s.normal[:, 2]) > 0.9
    return np.where(flat, np.where(c[:, 2] > c[flat, 2].mean(), 0, 1), 2)


class Wing:
    """The shells of a part with plies, and the air on its upper skin. The design: half the thickness of the plies at 0,
    and that of those at 45 and at -45 degrees, for each of the walls, m."""

    def __init__(self, P: dict[str, Any], S: dict[str, Any], part: CadPart, size: float, panels: tuple[int, int]) -> None:
        D = P["drawing"]
        s = shell_of(part, Elastic(1.0, 0.3, rho=1.0), size)
        self.zone, self.middle = wall_of(s), s
        X = 1e-3 * s.mesh.nodes
        mesh = ShellMesh(X, s.mesh.facets, dict(s.mesh.node_sets))
        root = np.flatnonzero(X[:, 1] < 1e-9)
        ply = tw.ply()
        ups = [LayUp(tuple(DesignLayer(ply, float(a), f"{w} {abs(a)}") for a in (0, 45, -45)), symmetric=True) for w in WALLS]
        lo, hi = (1e-3 * v for v in P["plies"])
        self.model = LaminateModel(mesh, ups, [DesignVariable(f"{w} {a}", lo, hi) for w in WALLS for a in ANGLES], (6 * root[:, None] + np.arange(6)).ravel(),
                                   self.zone, axis=(0.0, 1.0, 0.0))
        c, b = 1e-3 * D["chord"], 1e-3 * D["span"]
        self.rho, self.span, self.chord = P["air"], b, c
        air = LatticeAir(LiftingSurface.wing([(0.0, 0.0, c), (b, 0.0, c)], *panels))
        self.air = DesignedWing(self.model, air, P["air"], np.linspace(0.25, 1.6, S["speeds"]) * P["required"], S["modes"], skin=np.flatnonzero(self.zone == 0),
                                loss=P["loss"])
        p = np.zeros(mesh.ne)
        p[self.zone == 0] = P["load"]
        a, b_, c_ = X[mesh.facets[self.zone == 0][0]][:3]
        up = math.copysign(1.0, float(np.cross(b_ - a, c_ - a)[2]))                                      # the side of the first element
        self.pressed = self.model.shell.pressure_load(up * p)
        self.tip = 6 * int(np.argmax(X[:, 1] * 1e3 - np.abs(X[:, 0] - 0.4 * c) + 1e-3 * X[:, 2])) + 2
        self.P = P

    @property
    def names(self) -> tuple[str, ...]:
        return self.model.names

    def study(self) -> Study:
        return laminate_study(self.model, self.pressed, LaminateMass(), [
            Constraint(SpeedRatio(self.air, self.P["required"]), 1.0), Constraint(DisplacementRatio([self.tip], self.P["tip"]), 1.0)], GCMMA())

    def told(self, q: np.ndarray) -> dict[str, float]:
        """Lowest speed, its kind, deflection of the tip, mass."""
        r = self.air.search(q)
        first = r.speeds[0]
        lo, hi = np.array(self.model.lower), np.array(self.model.upper)
        v = self.study().evaluate(np.clip((q - lo) / (hi - lo), 0.0, 1.0), gradients=False).values
        out = {"speed": float(first.speed), "is flutter": float(first.kind == "flutter"), "hertz": float(first.omega / (2 * math.pi)),
               "tip": float(v["displacement_ratio"]) * self.P["tip"], "mass": float(v["mass"])}
        f = [c for c in r.speeds if c.kind == "flutter"]
        return out | ({"flutter": float(f[0].speed)} if f else {})


def thickness(q: np.ndarray) -> dict[str, float]:
    """Of the walls, mm: twice the plies at 0 and four times those at 45."""
    return {w: 2e3 * float(q[2 * i] + 2 * q[2 * i + 1]) for i, w in enumerate(WALLS)}


def bending_by_hand(P: dict[str, Any], q: np.ndarray) -> float:
    """First bending frequency of the box beam: every wall with the modulus that its laminate has along the span."""
    D = {**P["drawing"], **thickness(q)}
    ply = tw.ply()
    C = np.asarray(ply.stiffness.C_material)
    S = np.linalg.inv(C)[np.ix_([0, 1, 5], [0, 1, 5])]                                                     # plane stress
    Q = np.linalg.inv(S)

    def along(t0: float, t45: float) -> float:
        """E of the laminate along the span, times its thickness."""
        A = np.zeros((3, 3))
        for angle, t in ((0.0, 2 * t0), (45.0, 2 * t45), (-45.0, 2 * t45)):
            c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
            T = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])        # strains in the plies
            A += t * T.T @ Q @ T
        return float(1.0 / np.linalg.inv(A)[0, 0])
    N = {w: along(q[2 * i], q[2 * i + 1]) for i, w in enumerate(WALLS)}
    m = {w: float(ply.rho or 0.0) * 1e-3 * D[w] for w in WALLS}
    z0, z1 = -0.5e-3 * D["upper"], -1e-3 * (D["height"] - 0.5 * D["lower"])
    wide, h, c = 1e-3 * (D["rear"] - D["front"] - D["spar"]), abs(z1 - z0), 1e-3 * D["chord"]
    parts = [(N["upper"] * c, z0, 0.0, m["upper"] * c), (N["lower"] * wide, z1, 0.0, m["lower"] * wide), (2 * N["spar"] * h, 0.5 * (z0 + z1), h * h / 12, 2 * m["spar"] * h)]
    EA = sum(e for e, _, _, _ in parts)
    z = sum(e * y for e, y, _, _ in parts) / EA
    EI = sum(e * ((y - z) ** 2 + own) for e, y, own, _ in parts)
    return 1.8751040687 ** 2 / (2 * math.pi) * math.sqrt(EI / (sum(v for *_, v in parts) * (1e-3 * D["span"]) ** 4))


def with_panelaero(w: Wing, q: np.ndarray, near: float, panels: tuple[int, int]) -> float:
    """Speed of the neutral motion next to the flutter speed ``near`` with the doublets of another team."""
    try:
        from panelaero import DLM
    except ImportError as e:
        raise NotInstalled("PanelAero is not installed") from e
    from scipy.optimize import brentq
    c, b, n = w.chord, w.span, w.air.modes
    f = next(v for v in w.air.search(q).speeds if v.kind == "flutter")
    wing = w.air.wing(q)
    whole = LiftingSurface.wing([(-b, 0.0, c), (0, 0, c), (b, 0.0, c)], panels[0], 2 * panels[1], mirror=0)
    lam, Phi = wing.modes(n)
    P = wing.air.surface.points(0.25)[:, :2]
    order = [int(np.argmin(np.abs(P - [x, abs(y)]).sum(axis=1))) for x, y in whole.points(0.25)[:, :2]]
    slope, act, up = (np.asarray(M @ Phi)[order] for M in (wing.R, wing.L, wing.lifts(wing.air.surface.points(0.75))))
    m, zero = len(whole), np.zeros(len(whole))
    grid = {"n": m, "A": whole.area, "l": whole.chord, "N": np.tile([0.0, 0.0, 1.0], (m, 1)),
            "offset_P1": np.column_stack([whole.x1 + 0.25 * whole.c1, whole.y1, zero]), "offset_P3": np.column_stack([whole.x2 + 0.25 * whole.c2, whole.y2, zero]),
            "offset_l": whole.points(0.25), "offset_j": whole.points(0.75), "offset_k": whole.points(0.5)}
    half, right = 0.5 * c, whole.y > 0

    def value(k: float) -> complex:
        Q = -DLM.calc_Qjj(grid, 0.0, k / half, method="quartic")
        A = act[right].T @ (whole.area[:, None] * (Q @ (slope + 1j * k / half * up)))[right]
        v = np.linalg.eigvals(np.linalg.solve(np.diag(lam * (1.0 + 1j * w.air.loss)), np.eye(n) + 0.5 * w.rho * (half / k) ** 2 * A))
        return complex(v[np.argmin(np.abs(v - 1.0 / f.omega ** 2))])
    k0 = f.omega * half / f.speed
    k = float(brentq(lambda x: value(x).imag, 0.8 * k0, 1.25 * k0, xtol=1e-10))
    return half / (k * math.sqrt(value(k).real))


def run(d: CadDemonstrator) -> None:
    P, S, D = d.part, d.size, d.part["drawing"]
    panels = (int(S["panels"][0]), int(S["panels"][1]))
    with d.stage("the document, drawn by FreeCAD"):
        by_freecad("d2_draw.py", d.folder, DEMO_SIZES=json.dumps(D))
        design = FreeCadDesign(d.file(d.folder / "wing.FCStd"), {w: (f"Sizes.{w}", 0.05, 2.0) for w in WALLS})
        part = design.make().part()
        d.keep(part, "first")
        volume, middles = by_hand(D)
        d.put("volume", part.volume, "mm3")
        d.put("volume by hand", volume, "mm3", by=CLOSED)
    with d.stage("skin and spars"):
        a = P["metal"]
        metal = Elastic(1e-6 * a["E"], a["nu"], rho=1e-12 * a["rho"])                                         # N, mm, s, t
        s = shell_of(part, metal, S["shell"])
        d.put("walls", len(s.middle.walls))
        d.put("middle area", sum(f.area for f in s.middle.surface.faces), "mm2")
        d.put("middle area by hand", middles, "mm2", by=CLOSED)
        d.kept["notes"] = list(s.middle.notes)
    with d.stage("shells and a beam in metal"):
        root = int(np.argmin([f.centre[1] for f in part.faces]))
        s.fix(root)
        f = s.modes(3)[0]
        line = beam_of(part, metal, S["members"])
        line.frame.fix(int(np.argmin(line.frame.X[:, 1])))
        g = line.frame.modes(3)[0]
        d.put("shell bending", f[0], "Hz")
        d.put("beam bending", g[0], "Hz")
        d.kept["metal, shells"], d.kept["metal, beam"] = f.tolist(), np.asarray(g).tolist()
        try:
            o = SecondOpinion(part, {"root": [root]}, metal, S["solid"], S["order"]).solve(("root",), {})
        except NotAvailable as e:
            raise NotInstalled(str(e)) from e
        h = o.frequencies(3)
        d.kept["metal, Netgen and NGSolve"] = h.tolist()
        d.put("unknowns of the others", o.unknowns, by=OTHER)
        d.put("metal apart", np.abs(f / h - 1).max(), by=OTHER)
    w = Wing(P, S, part, S["shell"], panels)
    even = np.full(6, 1e-3 * D["upper"] / 6)                                                        # 0, 45 and -45, all as thick
    with d.stage("plies, vibration, air"):
        lam, _ = w.air.wing(even).modes(3)
        d.put("ply bending", math.sqrt(lam[0]) / (2 * math.pi), "Hz")
        d.put("ply bending by hand", bending_by_hand(P, even), "Hz", by=CLOSED)
        first = w.told(even)
        d.put("first speed", first["speed"], "m/s")
        d.put("first mass", 1e3 * first["mass"], "g")
        d.put("first tip", first["tip"], "m")
    with d.stage("thicker by one factor, as by hand"):
        lo, hi = 1.0, 2.2
        for _ in range(6):
            k = 0.5 * (lo + hi)
            t = w.told(k * even)
            lo, hi = (k, hi) if t["speed"] < P["required"] or t["tip"] > P["tip"] else (lo, k)
        hand = hi * even
        t = w.told(hand)
        d.put("factor by hand", hi)
        d.put("mass by hand", 1e3 * t["mass"], "g")
        d.put("speed by hand", t["speed"], "m/s")
    with d.stage("the thinnest plies that keep the speed"):
        low, high = np.array(w.model.lower), np.array(w.model.upper)
        study = w.study()
        r = study.run(x0=np.clip((hand - low) / (high - low), 0.0, 1.0), max_iter=S["iterations"], tol=1e-3)
        q = low + r.x * (high - low)
        d.put("designs that were looked at", study.n_evaluations)
        d.put("feasible", float(r.feasible))
        d.put("mass", 1e3 * float(r.final.values["mass"]), "g")
        d.put("mass ratio", d["mass"] / d["mass by hand"])
        final = thickness(q)
        d.kept["plies, half, mm"] = dict(zip(w.names, (1e3 * q).tolist(), strict=True))
        d.kept["walls, mm"] = final
    with d.stage("back in FreeCAD, and analysed again from there"):
        out = d.folder / "wing_final.FCStd"
        out.unlink(missing_ok=True)
        last = design.make(final, save=out).part()
        d.file(out)
        d.keep(last, "final")
        d.put("saved volume", FreeCadDesign(out).start.shape.one().volume, "mm3", by=OTHER)                                # type: ignore[union-attr]
        d.put("final volume by hand", by_hand({**D, **final})[0], "mm3", by=CLOSED)
        fine = Wing(P, S, last, S["finer"], (panels[0] + 2, panels[1] + 2))
        want = np.array([final[k] for k in WALLS])
        d.put("thickness off", np.abs(fine.middle.thickness - want[fine.zone]).max(), "mm")
        t = fine.told(q)
        d.put("final speed", t["speed"], "m/s")
        d.put("final speed is flutter", t["is flutter"])
        d.put("speed used", t["speed"] / P["required"])
        d.put("tip used", t["tip"] / P["tip"])
        d.kept["final frequencies"] = (np.sqrt(fine.air.wing(q).modes(5)[0]) / (2 * math.pi)).tolist()
    with d.stage("another program for the air"):
        t = w.told(hand)
        if "flutter" in t:
            d.put("flutter", t["flutter"], "m/s")
            d.put("flutter by PanelAero", with_panelaero(w, hand, t["flutter"], panels), "m/s", by=OTHER)


if __name__ == "__main__":
    main("d2_composite_wing", run)
