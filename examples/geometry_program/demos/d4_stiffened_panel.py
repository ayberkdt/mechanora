"""D4: a stiffened panel between solid ends, from a FreeCAD document to thinner walls and back.

    python examples/geometry_program/demos/d4_stiffened_panel.py --reduced

FreeCAD draws the panel (``d4_draw.py``) -> middle surfaces of its thin walls, solids at its ends, one model of both ->
buckling -> what small deviations do to it, by the nonlinear shell -> the two thicknesses with the least mass -> document
with these thicknesses; Netgen and NGSolve on the final STEP file. Numbers and targets: ``d4_stiffened_panel.yaml``."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
import scipy.sparse as sp
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, main
from scipy.optimize import brentq, minimize_scalar

from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.cad.model import CadPart
from toporlogy.cad.pieces import cut_into_pieces
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.second_opinion import SecondOpinion
from toporlogy.fem.buckling import largest_inverse_factors
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.shell import ShellMesh
from toporlogy.fem.shell_nonlinear import NonlinearShell, imperfect
from toporlogy.workflow.mixed import MixedPart
from toporlogy.workflow.thin import ShellOfPart

X = (1.0, 0.0, 0.0)


def ends(part: CadPart) -> tuple[int, int]:
    at = [f.centre[0] for f in part.faces]
    return int(np.argmin(at)), int(np.argmax(at))


def joined(P: dict[str, Any], part: CadPart, shell: float, solid: float) -> MixedPart:
    """Solid ends and shells between them; the upper end is pressed with 1 N by a stiff plate that does not turn."""
    a = P["aluminium"]
    m = MixedPart(cut_into_pieces(part, [((x, 0, 0), X) for x in P["cuts"]]), Elastic(a["E"], a["nu"], rho=a["rho"]), ("solid", "shell", "solid"),
                  (solid, shell, solid))
    low, high = ends(part)
    m.fix(low)
    top = m.models[2]
    assert isinstance(top, ElasticModel)
    top.remote("plate", f"face {m._images(high)[0][1]}").fix_remote("plate", ("uy", "uz", "rx", "ry", "rz")).load_remote("plate", (-1.0, 0.0, 0.0))
    return m


class BetweenPlates:
    """The shells alone, their edges on two plates of which the upper one moves along x only: (nodes, motions, load)."""

    def __init__(self, s: ShellOfPart, mesh: ShellMesh | None = None) -> None:
        b = s.shell
        x = s.mesh.nodes[:, 0]
        self.low, self.high = (np.flatnonzero(np.abs(x - v) < 1e-6) for v in (x.min(), x.max()))
        held = np.concatenate([(6 * self.low[:, None] + np.arange(6)).ravel(), (6 * self.high[:, None] + np.arange(1, 6)).ravel()])
        self.shell = LaminatedShell(mesh or s.mesh, b.sections, held, b.section_of, b.axis, s.directors if mesh is None else "smooth", b.crease, b.shear,
                                    b.membrane, b.drill)
        n = self.shell.ndof
        self.lead, self.load = int(6 * self.high[0]), np.zeros(n)
        self.load[self.lead] = -1.0
        column = np.full(n, -1)
        free = np.setdiff1d(np.arange(n), np.concatenate([held, 6 * self.high[1:]]))
        column[free] = np.arange(len(free))
        column[6 * self.high] = column[self.lead]
        on = np.flatnonzero(column >= 0)
        self.T = sp.csr_matrix((np.ones(len(on)), (on, column[on])), shape=(n, len(free)))

    def linear(self, k: int = 1) -> tuple[np.ndarray, np.ndarray, float]:
        """(buckling loads, modes, shortening under 1 N)"""
        K = sp.csr_matrix(self.T.T @ self.shell.assemble(self.shell.KE) @ self.T)
        f = Factorization(sp.csr_matrix(0.5 * (K + K.T)), "spd")
        u = np.asarray(self.T @ f.solve(self.T.T @ self.load)).ravel()
        N = self.shell.resultants(u, at="gauss")[..., :3]
        mu, z = largest_inverse_factors(K, sp.csr_matrix(self.T.T @ self.shell.geometric_matrix(N) @ self.T), lambda b: f.solve(b).reshape(-1), k)
        return 1.0 / mu, np.asarray(self.T @ z), float(-u[self.lead])


def worst_stress(nl: NonlinearShell, u: np.ndarray, t: np.ndarray) -> float:
    """Von Mises stress on both sides of the walls."""
    r = nl.resultants(u)
    out = 0.0
    for sign in (-1.0, 1.0):
        s = r[..., :3] / t[:, None, None] + sign * 6.0 * r[..., 3:6] / t[:, None, None] ** 2
        out = max(out, float(np.sqrt(s[..., 0] ** 2 + s[..., 1] ** 2 - s[..., 0] * s[..., 1] + 3 * s[..., 2] ** 2).max()))
    return out


def pressed(s: ShellOfPart, mode: np.ndarray, size: float, critical: float, steps: int, limit: float) -> dict[str, Any]:
    """The panel with a deviation along ``mode``, shortened step by step until the first point yields."""
    p = BetweenPlates(s, imperfect(s.mesh, mode, size))
    nl = NonlinearShell(p.shell, p.load, motions=p.T)
    straight = BetweenPlates(s).linear()[2]
    out: dict[str, Any] = {"load": [], "short": [], "stress": [], "rotation": []}
    last = None
    for k in range(1, 4 * steps + 1):
        q = nl.along(p.lead, [-k / steps * 1.6 * critical * straight], start=last)[-1]
        out["load"].append(q.factor)
        out["short"].append(-float(q.u[p.lead]))
        out["stress"].append(worst_stress(nl, q.u, s.thickness))
        out["rotation"].append(q.rotation)
        last = q
        if out["stress"][-1] >= limit:
            break
    F, S = np.array(out["load"]), np.array(out["stress"])
    j = int(np.argmax(limit <= S)) if (limit <= S).any() else len(S) - 1
    out["yields"] = float(F[j]) if j == 0 or S[j] < limit else float(np.interp(limit, S[j - 1:j + 1], F[j - 1:j + 1]))
    out["capacity"] = float(max(out["yields"], F[:j].max(initial=0.0)))
    return out


def knee_of(way: dict[str, Any]) -> float:
    """Where the straight lines before and after the loss of stiffness meet."""
    x, F = np.r_[0.0, way["short"]], np.r_[0.0, way["load"]]
    slope = np.diff(F) / np.diff(x)
    k = int(np.argmax(slope < 0.8 * slope[0]))
    if k == 0:
        return math.nan
    a, b = np.polyfit(x[:k], F[:k], 1), np.polyfit(x[k + 1:k + 5], F[k + 1:k + 5], 1)
    return float(np.polyval(a, (b[1] - a[1]) / (a[0] - b[0])))


def run(d: CadDemonstrator) -> None:
    P, S, D = d.part, d.size, d.part["drawing"]
    walls = {"skin": D["skin"], "blade": D["blade"]}
    rho = P["aluminium"]["rho"]
    with d.stage("the document, drawn by FreeCAD"):
        by_freecad("d4_draw.py", d.folder, DEMO_SIZES=json.dumps(D))
        design = FreeCadDesign(d.file(d.folder / "panel.FCStd"), {k: (f"Sizes.{k}", *map(float, v)) for k, v in P["bounds"].items()})
        part = design.make().part()
        d.keep(part, "first")
        d.put("volume", part.volume, "mm3")

        def by_hand(skin: float, blade: float) -> float:
            """Between the ends."""
            return float(D["length"] * (D["width"] * skin + 3 * blade * (D["height"] - skin)))
        d.put("volume by hand", by_hand(**walls) + 2 * D["end"] * D["width"] * D["tall"], "mm3", by=CLOSED)
    with d.stage("walls, middles, one model"):
        q = joined(P, part, S["shell"], S["solid"])
        s = q.models[1]
        assert isinstance(s, ShellOfPart)
        found = sorted({round(float(t), 12) for t in s.thickness})
        d.put("walls", len(s.middle.walls))
        d.put("thickness off", max(min(abs(t - v) for v in walls.values()) for t in found) + (len(found) != 2), "mm")
        d.put("mass of the model", sum(m.mass if isinstance(m, ShellOfPart) else float(m.problem.geom.dV.sum()) * rho for m in q.models) * 1e6, "g")   # type: ignore[union-attr]
        d.put("mass of the part", part.volume * rho * 1e6, "g")
        d.put("unknowns", q.unknowns)
        d.kept["notes"] = list(q.notes)
    with d.stage("the first panel"):
        first = q.buckling(3)[0]
        d.put("buckling first", first[0], "N")
        d.put("second mode first", first[1], "N")
        d.put("buckling coarser", joined(P, part, S["coarser"] * S["shell"], S["coarser"] * S["solid"]).buckling(1)[0][0], "N")
        load, mode, _ = BetweenPlates(s).linear(2)
        d.put("buckling between plates", load[0], "N")
    with d.stage("small deviations from the drawing"):
        ways = {}
        for size in S["amplitudes"]:
            w = pressed(s, mode[:, 0], size, load[0], S["steps"], P["aluminium"]["yield"])
            ways[f"{size:g}"] = w
            d.put(f"first yield with a deviation of {size:g} mm", w["capacity"], "N")
        d.kept["ways"] = ways
        low, high = f"{S['amplitudes'][0]:g}", f"{S['amplitudes'][-1]:g}"
        d.put("knee", knee_of(ways[low]), "N")
        d.put("capacity ratio", ways[high]["capacity"] / ways[low]["capacity"])
        d.put("largest rotation", max(max(w["rotation"]) for w in ways.values()), "rad")
    asked: list[dict[str, float]] = []

    def buckles(t: dict[str, float]) -> float:
        """The study's model of a panel with these walls, drawn anew."""
        p = design.make(t).part()
        m = joined(P, p, S["study"], 1.4 * S["study"]).models[1]
        assert isinstance(m, ShellOfPart)
        f = float(BetweenPlates(m).linear()[0][0])
        asked.append({**t, "buckling": f, "mass": by_hand(**t) * rho * 1e6})
        return f
    with d.stage("thicker by one factor, as by hand"):
        lo, hi = 1.0, 1.4
        for _ in range(7):
            k = 0.5 * (lo + hi)
            lo, hi = (k, hi) if buckles({n: k * v for n, v in walls.items()}) < P["required"] else (lo, k)
        hand = {n: hi * v for n, v in walls.items()}
        d.put("factor by hand", hi)
        d.put("mass by hand", by_hand(**hand) * rho * 1e6, "g")
    with d.stage("two thicknesses with the least mass"):
        # Along the edge on which a panel just carries its load, for one blade after the other. A search by quadratic programming
        # zigzagged where two modes change places on it, and ended at its limit of steps (first run of the full size).
        B = P["bounds"]

        def lightest(blade: float) -> float:
            def over(skin: float) -> float:
                return buckles({"skin": skin, "blade": blade}) / P["required"] - 1.0
            low, top = B["skin"]
            if over(top) < 0.0:
                return 10.0 * by_hand(top, blade)
            return by_hand(float(brentq(over, low, top, xtol=5e-4)) if over(low) < 0.0 else low, blade)
        r = minimize_scalar(lightest, bounds=B["blade"], method="bounded", options={"maxiter": S["evaluations"] // 4, "xatol": 0.01})
        good = [q_ for q_ in asked if q_["buckling"] >= 0.999 * P["required"]]
        best = min(good, key=lambda q_: q_["mass"])
        final = {n: best[n] for n in walls}
        d.put("panels that were drawn", len(design.history))
        d.kept["thicknesses"], d.kept["why the search ended"], d.kept["asked"] = final, str(r.message), asked
        d.put("skin", final["skin"], "mm")
        d.put("blade", final["blade"], "mm")
        d.put("mass ratio", best["mass"] / d["mass by hand"])
    with d.stage("the final panel, back in FreeCAD"):
        out = d.folder / "panel_final.FCStd"
        out.unlink(missing_ok=True)
        last = design.make(final, save=out).part()
        d.file(out)
        d.keep(last, "final")
        d.put("final volume", last.volume, "mm3")
        d.put("saved volume", FreeCadDesign(out).start.shape.one().volume, "mm3", by=OTHER)                                # type: ignore[union-attr]
        q = joined(P, last, S["shell"], S["solid"])
        d.put("buckling final", q.buckling(1)[0][0], "N")
        d.put("buckling used", d["buckling final"] / P["required"])
        d.put("shortening", 2 * q.solve().energy() * P["service"], "mm")
        s = q.models[1]
        assert isinstance(s, ShellOfPart)
        load, mode, _ = BetweenPlates(s).linear(1)
        w = pressed(s, mode[:, 0], P["tolerance"], load[0], S["steps"], P["aluminium"]["yield"])
        d.put("service used", w["capacity"] / P["service"])
    with d.stage("Netgen and NGSolve on the final STEP file"):
        a = P["aluminium"]
        foot, top = ends(last)
        try:
            o = SecondOpinion(last, {"foot": [foot], "top": [top]}, Elastic(a["E"], a["nu"], rho=a["rho"]), S["netgen"], S["order"])
        except NotAvailable as e:
            raise NotInstalled(str(e)) from e
        way = 0.1
        o.solve(("foot", "top"), {}, moved={"press": {"top": (-way, 0.0, 0.0)}})
        force = -float(o.reaction["press"]["top"][0])
        d.put("unknowns of the others", o.unknowns, by=OTHER)
        d.put("shortening by others", way / force * P["service"], "mm", by=OTHER)
        d.put("buckling by others", force * o.buckling("press"), "N", by=OTHER)


if __name__ == "__main__":
    main("d4_stiffened_panel", run)
