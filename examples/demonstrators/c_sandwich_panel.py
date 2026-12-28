"""Demonstrator C: a strip of a sandwich panel. Its layers are drawn one by one, and beside every answer stands the one
of a single beam with the bending stiffness of the faces and the shear stiffness of the core.

    python examples/demonstrators/c_sandwich_panel.py --reduced

Numbers and targets: ``c_sandwich_panel.yaml``. How the stages work: ``common.py``.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from common import CLOSED, OTHER, Demonstrator, NotInstalled, main

from toporlogy.core.linear_elastic import ElasticTensor, isotropic_plane_stress
from toporlogy.core.sandwich import face_section, wrinkling_index
from toporlogy.execution.calculix import NotAvailable, run_calculix
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelSolution
from toporlogy.fem.mesh.stability import buckling, modes_under
from toporlogy.fem.mesh.vibroacoustics import WetStructure

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "foundations"))
import quiet_panel as qp  # noqa: E402


class Strip:
    """The panel by hand: faces that stretch, a core that shears."""

    def __init__(self, P: dict[str, Any], span: float) -> None:
        f, c = P["face"], P["core"]
        self.P, self.L, self.tf, self.tc = P, span, f["thickness"], c["thickness"]
        self.d = self.tf + self.tc
        self.face = Elastic(f["E"], f["nu"], rho=f["rho"], alpha=f["alpha"])
        self.core = Elastic(c["E"], c["nu"], rho=c["rho"])
        Ef, Ec = f["E"] / (1 - f["nu"] ** 2), c["E"] / (1 - c["nu"] ** 2)
        self.D = Ef * self.tf * self.d ** 2 / 2 + Ef * self.tf ** 3 / 6 + Ec * self.tc ** 3 / 12
        self.S = c["E"] / (2 * (1 + c["nu"])) * self.d ** 2 / self.tc
        self.m = 2 * f["rho"] * self.tf + c["rho"] * self.tc
        self.A = 2 * Ef * self.tf

    def deflection(self, p: float) -> float:
        return 5 * p * self.L ** 4 / (384 * self.D) + p * self.L ** 2 / (8 * self.S)

    def frequency(self, n: int) -> float:
        b = (n * math.pi / self.L) ** 2
        return b * math.sqrt(self.D / (self.m * (1 + b * self.D / self.S))) / (2 * math.pi)

    @property
    def buckles(self) -> float:
        P = math.pi ** 2 * self.D / self.L ** 2
        return P / (1 + P / self.S)

    def warm(self, dT: float) -> float:
        return self.P["face"]["alpha"] * (1 + self.P["face"]["nu"]) * dT / self.d * self.L ** 2 / 8

    # ------------------------------------------------------------------------------------------ layer by layer
    def mesh(self, along: int, across: int, element: str = "T6") -> Mesh:
        """x along the panel, y through it; one row of cells for a face, ``across`` rows for the core."""
        rows = across + 2
        m = rectangle(along, rows, self.L, float(rows), element)
        y = m.points[:, 1].copy()
        m.points[:, 1] = np.interp(y, [0.0, 1.0, rows - 1.0, rows],
                                   [0.0, self.tf, self.tf + self.tc, 2 * self.tf + self.tc])
        c = m.points[m.cells[:, :3]].mean(axis=1)[:, 1]
        inside = (c > self.tf) & (c < self.tf + self.tc)
        return Mesh(m.points, m.cells, element, cell_tags=inside.astype(int), facet_sets=m.facet_sets,
                    node_sets=m.node_sets, regions={"face": 0, "core": 1})

    def model(self, along: int, across: int) -> ElasticModel:
        e = ElasticModel(self.mesh(along, across), {"face": self.face, "core": self.core}, plane="strain")
        e.fix(lambda X: (X[:, 0] < 1e-9) | (X[:, 0] > self.L - 1e-9), "y")
        return e.fix(lambda X: (np.abs(X[:, 0] - 0.5 * self.L) < 1e-9) & (np.abs(X[:, 1]) < 1e-9), "x")

    def middle(self, s: ModelSolution, case: str) -> float:
        X = s.model.mesh.points
        i = int(np.argmin(np.abs(X[:, 0] - 0.5 * self.L) + np.abs(X[:, 1])))
        return abs(float(s.displacement(case)[i, 1]))


def pressed(e: ElasticModel, w: Strip, case: str = "pressed") -> ElasticModel:
    """1 N per metre of width in all, on the ends of the faces."""
    tf, tc = w.tf, w.tc

    def ends(X: np.ndarray, right: bool) -> np.ndarray:
        on = np.abs(X[:, 0] - (w.L if right else 0.0)) < 1e-9
        return np.asarray(on & ((X[:, 1] < tf + 1e-12) | (X[:, 1] > tf + tc - 1e-12)))
    q = 1.0 / (2.0 * tf)
    e.traction(lambda X: ends(X, False), [q, 0.0], case=case)
    return e.traction(lambda X: ends(X, True), [-q, 0.0], case=case)


def run(d: Demonstrator) -> None:
    P, S = d.part, d.size
    w = Strip(P, P["span"])
    with d.stage("bent"):
        out = {}
        for along, across in ((S["along"], S["across"]), (S["along"] // 2, S["across"] // 2)):
            e = w.model(along, across).pressure("top", P["pressure"], case="push")
            solved = e.solve()
            out[along] = (e, solved, w.middle(solved, "push"))
        e, solved, v = out[S["along"]]
        d.put("deflection", v, "m")
        d.put("deflection coarser", out[S["along"] // 2][2], "m")
        d.put("deflection by hand", w.deflection(P["pressure"]), "m", by=CLOSED)
        d.put("share of it by the shear of the core", w.L ** 2 / (8 * w.S) / w.deflection(1.0), by=CLOSED)
    with d.stage("another program"):
        try:
            u = run_calculix(e, d.folder / "calculix", "push").displacement
        except NotAvailable as q:
            raise NotInstalled(str(q)) from q
        own = solved.displacement("push")
        d.put("calculix difference", np.abs(np.asarray(u)[:, :2] - own).max() / np.abs(own).max(), by=OTHER)
    with d.stage("one warm face"):
        e = w.model(S["along"], S["across"])
        e.temperature(P["warm"] * np.clip((e.mesh.points[:, 1] - w.tf) / w.tc, 0.0, 1.0), case="warm")
        d.put("warm deflection", w.middle(e.solve(), "warm"), "m")
        d.put("warm deflection by hand", w.warm(P["warm"]), "m", by=CLOSED)
    with d.stage("modes"):
        f, _ = w.model(S["along"], S["across"]).modes(4)
        for n in (1, 2, 3):
            d.put(f"frequency {n}", f[n - 1], "Hz")
            d.put(f"frequency {n} by hand", w.frequency(n), "Hz", by=CLOSED)
    with d.stage("pressed"):
        q = pressed(w.model(S["along"], S["across"]), w).solve()
        N = float(buckling(q, "pressed", n=1).factors[0])
        d.put("buckling", N, "N/m")
        d.put("buckling by hand", w.buckles, "N/m", by=CLOSED)
        half = q.combined({"half": {"pressed": P["pressed"] * N}})
        d.put("softening", (modes_under(half, "half", 1)[0][0] / f[0]) ** 2)
    with d.stage("wrinkled"):
        short = Strip(P, P["short"])
        q = pressed(short.model(S["along"], 2 * S["across"]), short).solve()
        d.put("wrinkling", buckling(q, "pressed", n=1).factors[0], "N/m")
        F, C = P["face"], P["core"]
        G = F["E"] / (2 * (1 + F["nu"]))
        one = face_section(isotropic_plane_stress(F["E"], F["nu"])[None], G * np.eye(2)[None], np.array([w.tf]))
        n = np.array([[-0.5, -0.5 * F["nu"], 0.0]] * 2)                                  # held in the third direction
        index = wrinkling_index([one, one], n, ElasticTensor.isotropic(C["E"], C["nu"]), w.tc)
        d.put("wrinkling by formula", 1.0 / float(index.index), "N/m")
        d.put("wavelength by formula", index.wavelength, "m")
    with d.stage("heard"):
        gap = 0.5 * (2 * w.tf + w.tc)
        listed = np.linspace(*P["heard"])
        air, coming = qp.duct(S["air"], gap=gap)
        solid = w.mesh(S["along"], S["across"])
        turned = solid.points[:, ::-1] + [qp.MIDDLE - gap, 0.0]                              # upright between the air
        flip = [0, 2, 1, 5, 4, 3]
        side = {"front": solid.facet_sets["bottom"], "back": solid.facet_sets["top"]}
        turned_mesh = Mesh(turned, solid.cells[:, flip], "T6", cell_tags=solid.cell_tags, regions=solid.regions)
        for k, v in side.items():
            turned_mesh.facet_sets[k] = np.column_stack([v[:, 0], np.array([2, 1, 0])[v[:, 1]]])
        part = ElasticModel(turned_mesh, {"face": w.face, "core": w.core}, plane="strain")
        part.fix(lambda X: (X[:, 1] < 1e-9) | (X[:, 1] > w.L - 1e-9), "x").fix(lambda X: (X[:, 1] < 1e-9) & (
            X[:, 0] < qp.MIDDLE - gap + 1e-9), "y")
        layers = WetStructure(part, air, P["loss"])
        layers.join(qp.beside(qp.MIDDLE - gap), "front", "front", reach=0.2)
        layers.join(qp.beside(qp.MIDDLE + gap), "back", "back", reach=0.2)
        n = 2 * S["along"] // 2
        E = 1e9
        G = E / 2.6
        A = w.A / E
        X = np.column_stack([np.full(n + 1, qp.MIDDLE), np.linspace(0, w.L, n + 1)])
        beam = Frame(X, np.column_stack([np.arange(n), np.arange(1, n + 1)]), Section(
            A, w.D / E, w.D / E, 1e-12, ky=w.S / (G * A), kz=w.S / (G * A)), Elastic(E, 0.3, rho=w.m / A))
        beam.fix([0], "x").fix([n], "x").fix([0], "y")
        thin = 1e-4                                                          # the beam has no thickness for the air
        air2, coming2 = qp.duct(S["air"], gap=thin)
        single = WetStructure(beam, air2, P["loss"])
        single.join(qp.beside(qp.MIDDLE - thin), ("L2", beam.members), "front", reach=0.2)
        single.join(qp.beside(qp.MIDDLE + thin), ("L2", beam.members), "back", reach=0.2)
        a, b, left = [], [], 0.0
        for x in listed:
            p = layers.at(float(x))
            power = p.power()
            a.append(10 * math.log10(coming / -power["layer"]))
            b.append(10 * math.log10(coming2 / -single.at(float(x)).power()["layer"]))
            left = max(left, abs(power["rest"]) / coming)
        d.put("sound that the panel keeps back, least", min(a), "dB")
        d.put("sound that the panel keeps back, most", max(a), "dB")
        d.put("loss difference", np.abs(np.array(a) - b).max(), "dB")
        d.put("power balance", left)


if __name__ == "__main__":
    main("c_sandwich_panel", run)
