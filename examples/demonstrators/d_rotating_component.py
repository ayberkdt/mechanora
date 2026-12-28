"""Demonstrator D: a shaft on two bearings with a disc in its middle. Whirl and critical speed cold and warm, stresses
of the disc from its spin and its temperatures, and a hold at constant length in which the stress creeps away.

    python examples/demonstrators/d_rotating_component.py --reduced

Numbers and targets: ``d_rotating_component.yaml``. How the stages work: ``common.py``.
"""
from __future__ import annotations

import math
import re
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
from common import CLOSED, OTHER, Demonstrator, NotInstalled, main

from toporlogy.configuration.analysis import read_analysis
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.creep import NortonCreep
from toporlogy.execution.analyse import run_analysis
from toporlogy.execution.calculix import NotAvailable, calculix_program, run_calculix
from toporlogy.fem.elements import D_iso
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.fem.rotating import Bearing, RotatingStructure
from toporlogy.optimization.history_adjoint import HistoryStep, SolvedHistory
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity


def shaft(P: dict[str, Any], size: float, around: int) -> Mesh:
    """The body of revolution about z, filled with cells of ten nodes."""
    r, L, R, t = P["shaft"]["radius"], P["shaft"]["length"], P["disc"]["radius"], P["disc"]["thickness"]
    a, b = 0.5 * (L - t), 0.5 * (L + t)
    spec = {"name": "shaft", "units": {"length": "mm", "force": "N"},
            "part": {"type": "revolved", "n": around, "outline": {
                "type": "polygon", "points": [[0, 0], [r, 0], [r, a], [R, a], [R, b], [r, b], [r, L], [0, L]],
                "names": ["low", "journal", "under", "rim", "over", "neck", "high", "axis"]}},
            "mesh": {"size": size}, "material": {"E": 210e3, "nu": 0.3},
            "supports": [{"type": "fixed", "where": "low"}],
            "loads": [{"type": "pressure", "where": "high", "value": 1.0}]}
    return run_analysis(read_analysis(spec), lambda s: None).model.mesh


class Rotor:
    def __init__(self, P: dict[str, Any], mesh: Mesh) -> None:
        self.P, self.mesh, X = P, mesh, mesh.points
        self.modal = MeshModal(MeshElasticity(MeshDomain(mesh), D_iso(P["steel"]["nu"]), np.zeros(0, np.int64)),
                               sigma=-1.0)
        self.ends = [np.flatnonzero(np.abs(X[:, 2] - z) < 1e-6) for z in (0.0, P["shaft"]["length"])]

    def turning(self, E: Any) -> RotatingStructure:
        """``E``: MPa, one or one for every cell."""
        bearings = [Bearing(n, self.P["bearing"]) for n in self.ends]
        return RotatingStructure(self.modal, E, self.P["steel"]["rho"], bearings=bearings, point=(0.0, 0.0, 0.0))

    def temperature(self) -> Any:
        """K above the ends."""
        P = self.P
        R, L, t = P["disc"]["radius"], P["shaft"]["length"], P["disc"]["thickness"]
        h = HeatModel(self.mesh, P["steel"]["k"]).held(lambda x: (x[:, 2] < 1e-6) | (x[:, 2] > L - 1e-6), 0.0)
        return h.flux(lambda x: np.hypot(x[:, 0], x[:, 1]) > 0.98 * R, P["heat"] / (2 * math.pi * R * t)).solve()


class ByHand:
    """A rigid disc; each half of the shaft bends and shears between it and its bearing, which is a pin."""

    def __init__(self, P: dict[str, Any]) -> None:
        S, r, R, t = P["steel"], P["shaft"]["radius"], P["disc"]["radius"], P["disc"]["thickness"]
        self.a, self.t = 0.5 * (P["shaft"]["length"] - t), t
        I, self.A = math.pi * r ** 4 / 4, math.pi * r ** 2
        G = S["E"] / (2 * (1 + S["nu"]))
        self.k = 1.0 / (self.a ** 3 / (3 * S["E"] * I) + self.a / (0.9 * G * self.A))
        self.disc, self.line = S["rho"] * math.pi * R ** 2 * t, S["rho"] * self.A
        x = np.linspace(0.0, self.a, 401)                                       # from the disc to the bearing
        bent = (x / self.a) ** 2 * (3 - x / self.a) / 2
        moved, tilted = 1.0 - bent, 0.5 * t + x - (self.a + 0.5 * t) * bent

        def over(w: np.ndarray) -> float:
            q = w ** 2
            return float(2 * self.line * (0.5 * (q[1:] + q[:-1]) * np.diff(x)).sum())
        self.mass, self.across = self.disc + over(moved), self.disc * (3 * R ** 2 + t ** 2) / 12 + over(tilted)
        self.about = 0.5 * self.disc * R ** 2

    @property
    def critical(self) -> float:
        return math.sqrt(2 * self.k / self.mass)

    def tilting(self, rate: float) -> tuple[float, float]:
        """Backward and forward, rad/s seen from outside."""
        g, k = self.about * rate, 2 * self.k * (self.a + 0.5 * self.t) ** 2
        root = math.sqrt(g ** 2 + 4 * self.across * k)
        return (root - g) / (2 * self.across), (root + g) / (2 * self.across)


def whirls(rotor: RotatingStructure, rate: float) -> tuple[np.ndarray, np.ndarray]:
    """(as felt by the shaft, as seen from outside) of the four motions that run around, by the first."""
    m = rotor.modes(rate, 8)
    on = np.flatnonzero(np.abs(m.whirl) > 0.5)
    on = on[np.argsort(m.lam.imag[on])][:4]
    return m.lam.imag[on], 2 * math.pi * m.seen_from_outside[on]


def in_calculix(rotor: Rotor, rate: float, folder: Path) -> np.ndarray:
    """Imaginary parts (rad/s) of its motions with the turning, on the same mesh: a step for the spin, one for the modes
    under its stress, one with the Coriolis forces."""
    try:
        ccx = calculix_program()
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e
    folder.mkdir(parents=True, exist_ok=True)
    p, S, X = write_mesh(folder / "whirl.inp", rotor.mesh), rotor.P["steel"], rotor.mesh.points

    def equation(nodes: np.ndarray, terms: list[tuple[int, np.ndarray]]) -> str:
        q = [f"{n + 1}, {c}, {w:.12e}" for c, v in terms for n, w in zip(nodes, v, strict=True) if abs(w) > 1e-9]
        q.sort(key=lambda s: -abs(float(s.split(",")[2])))
        return f"*EQUATION\n{len(q)}\n" + "\n".join(q)
    held = [equation(n, [(c, np.ones(len(n)))]) for n in rotor.ends for c in (1, 2)]              # the two bearings
    low = rotor.ends[0]
    held += [equation(low, [(3, np.ones(len(low)))]), equation(low, [(2, X[low, 0]), (1, -X[low, 1])])]
    load = f"*DLOAD\nEVERY, CENTRIF, {rate ** 2:.12e}, 0., 0., 0., 0., 0., 1."
    p.write_text(p.read_text() + "\n".join([
        f"*ELSET, ELSET=EVERY, GENERATE\n1, {rotor.mesh.n_cells}", *held,
        f"*MATERIAL, NAME=M\n*ELASTIC\n{S['E']}, {S['nu']}\n*DENSITY\n{S['rho']}",
        "*SOLID SECTION, ELSET=EVERY, MATERIAL=M", "*STEP, NLGEOM\n*STATIC", load, "*END STEP",
        "*STEP, PERTURBATION\n*FREQUENCY, STORAGE=YES\n14", "*END STEP",
        "*STEP, PERTURBATION\n*COMPLEX FREQUENCY, CORIOLIS\n10", load, "*END STEP\n"]))
    r = subprocess.run([ccx, "-i", "whirl"], cwd=folder, capture_output=True, text=True, timeout=3000)  # noqa: S603
    dat = p.with_suffix(".dat")
    if r.returncode or not dat.exists():
        raise RuntimeError(f"CalculiX stopped: {r.stdout[-400:]}")
    last = re.split(r"E I G E N V A L U E\s+O U T P U T", dat.read_text())[-1]
    rows = [[float(v) for v in q.split()] for q in last.splitlines() if re.match(r"\s+\d+\s+[-\d.E+]+\s", q)]
    return np.sort(np.abs([q[1] for q in rows if len(q) >= 4]))


def relaxed(P: dict[str, Any], steps: int) -> float:
    """MPa left in a bar that is stretched at once and then held: a cube with the law of the creep."""
    h, E, nu = P["hold"], P["steel"]["E"], P["steel"]["nu"]
    law = NortonCreep(E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), h["A"], h["reference"], h["n"])
    m = rectangle(1, 1, 1.0, 1.0, "Q4")
    cube = Mesh(np.vstack([np.column_stack([m.points, np.full(4, z)]) for z in (0.0, 1.0)]),
                np.concatenate([m.cells, m.cells + 4], axis=1), "H8")
    X = cube.points
    sides = np.concatenate([3 * np.flatnonzero(X[:, k] < 1e-9) + k for k in range(3)])
    top = 3 * np.flatnonzero(X[:, 2] > 1 - 1e-9) + 2
    held = (np.concatenate([sides, top]), np.concatenate([np.zeros(len(sides)), np.full(len(top), h["stress"] / E)]))
    dt = h["hours"] / steps
    path = [HistoryStep(TimeStep(0.0, 1e-9), None, held),
            *(HistoryStep(TimeStep(1e-9 + n * dt, dt), None, held) for n in range(steps))]
    return float(np.sum(SolvedHistory(HistoryProblem(cube, law), path).reactions[-1][len(sides):]))


def run(d: Demonstrator) -> None:
    P, S = d.part, d.size
    steel, hand = P["steel"], ByHand(P)
    with d.stage("cold shaft"):
        rotor = Rotor(P, shaft(P, S["size"], S["around"]))
        d.put("cells", rotor.mesh.n_cells)
        cold = rotor.turning(steel["E"])
        speeds, shapes = cold.critical_speeds(1)
        top = d.put("critical speed", speeds[0], "rad/s")
        d.put("critical speed by hand", hand.critical, "rad/s", by=CLOSED)
        d.put("critical speed coarser", Rotor(P, shaft(P, *S["coarser"])).turning(steel["E"]).critical_speeds(1)[0][0],
              "rad/s")
    with d.stage("whirl"):
        near = {s: whirls(cold, s * top) for s in (0.9, 1.1)}
        g = [near[0.9][0][0], -near[1.1][0][0]]                        # what the forward whirl is ahead of the turning
        d.put("crossing of the diagram", top * (0.9 + 0.2 * g[0] / (g[0] - g[1])), "rad/s")
        seen = np.sort(near[0.9][1])
        back, ahead = hand.tilting(0.9 * top)
        d.put("tilting backward", seen[-2], "rad/s")
        d.put("tilting backward by hand", back, "rad/s", by=CLOSED)
        d.put("tilting forward", seen[-1], "rad/s")
        d.put("tilting forward by hand", ahead, "rad/s", by=CLOSED)
    with d.stage("whirl in another program"):
        theirs = in_calculix(rotor, 0.9 * top, d.folder / "calculix_whirl")
        ours = near[0.9][0]
        d.put("calculix whirl", max(float(np.abs(theirs / w - 1.0).min()) for w in ours), by=OTHER)
    with d.stage("warm shaft"):
        s = rotor.temperature()
        X, L = rotor.mesh.points, P["shaft"]["length"]
        d.put("hottest place above the ends", s.T.max(), "K")
        d.put("heat balance", s.balance)
        i = int(np.argmin(np.abs(X[:, 2] - 0.25 * (L - P["disc"]["thickness"])) + 1e-3 * np.hypot(X[:, 0], X[:, 1])))
        d.put("shaft temperature", s.T[i], "K")
        d.put("shaft temperature by hand", 0.5 * P["heat"] * X[i, 2] / (steel["k"] * hand.A), "K", by=CLOSED)
        soft = 1.0 - P["softer"] * s.T[rotor.mesh.cells].mean(axis=1)
        d.put("softest cell", soft.min())
        d.put("warm over cold", rotor.turning(steel["E"] * soft).critical_speeds(1)[0][0] / top)
        ue = shapes[:, 0][rotor.modal.edof]
        e = np.einsum("ea,eab,eb->e", ue, rotor.modal.elastic.ke, ue)
        d.put("warm over cold by energy", 1.0 + 0.5 * float(e @ (soft - 1.0)) / e.sum(), by=CLOSED)
    with d.stage("disc"):
        R, t, W, nu = P["disc"]["radius"], P["disc"]["thickness"], P["rate"], steel["nu"]
        metal = Elastic(steel["E"], nu, rho=steel["rho"], alpha=steel["alpha"])
        m = ElasticModel(rectangle(S["disc"], 4, R, 0.5 * t, "T6"), metal, plane="axisymmetric")
        m.fix(lambda x: np.abs(x[:, 1]) < 1e-9, "y").spin(W, case="spin")
        m.temperature(P["rim"] * (m.mesh.points[:, 0] / R) ** 2, case="warm")
        s = m.solve()
        far = np.hypot(m.mesh.points[:, 0], m.mesh.points[:, 1])
        middle, rim = int(np.argmin(far)), int(np.argmin(np.hypot(m.mesh.points[:, 0] - R, m.mesh.points[:, 1])))
        spin, warm = (recover_stress(s, c).nodal() for c in ("spin", "warm"))
        d.put("spin stress", spin[middle, 0], "MPa")
        d.put("spin stress by hand", (3 + nu) / 8 * steel["rho"] * W ** 2 * R ** 2, "MPa", by=CLOSED)
        d.put("warm stress", warm[rim, 2], "MPa")
        d.put("warm stress by hand", -steel["alpha"] * steel["E"] * P["rim"] / 2.0, "MPa", by=CLOSED)
    with d.stage("disc in another program"):
        off = 0.0
        for c in ("spin", "warm"):
            try:
                u = run_calculix(m, d.folder / f"calculix_{c}", c).displacement
            except NotAvailable as e:
                raise NotInstalled(str(e)) from e
            own = s.displacement(c)
            off = max(off, float(np.abs(np.asarray(u)[:, :2] - own).max() / np.abs(own).max()))
        d.put("calculix disc", off, by=OTHER)
    with d.stage("hold"):
        h, E = P["hold"], steel["E"]
        d.put("relaxed stress", relaxed(P, S["steps"]), "MPa")
        rate = (h["n"] - 1) * E * h["A"] * h["hours"] * h["stress"] ** (h["n"] - 1) / h["reference"] ** h["n"]
        d.put("relaxed stress by hand", h["stress"] * (1 + rate) ** (-1 / (h["n"] - 1)), "MPa", by=CLOSED)


if __name__ == "__main__":
    main("d_rotating_component", run)
