"""D6: a rotor from its STEP file to its critical speeds, cold and warm.

    python examples/geometry_program/demos/d6_shaft.py --reduced

CAD file -> axis and sections -> beams -> beams joined to a solid disc -> whirl -> heat -> spin and heat -> warm rotor.
Numbers and targets: ``d6_shaft.yaml``."""
from __future__ import annotations

import math
import re
import subprocess
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, main

from toporlogy.cad.files import read_cad
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.pieces import cut_into_pieces
from toporlogy.execution.calculix import NotAvailable, calculix_program
from toporlogy.fem.elements import D_iso
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.fem.rotating import Bearing, RotatingStructure
from toporlogy.fem.spinning_frame import SpinningFrame
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.workflow.meshing import mesh_part
from toporlogy.workflow.mixed import MixedPart
from toporlogy.workflow.slender import BeamOfPart, beam_of

JOURNALS = (1, 7)
"""Which of the steps run in bearings."""


def drawn(P: dict[str, Any]) -> CadPart:
    K = occ()

    def rod(a: float, b: float, d: float) -> Any:
        return K.BRepPrimAPI_MakeCylinder(K.gp_Ax2(K.gp_Pnt(0, 0, a), K.gp_Dir(0, 0, 1)), d / 2, b - a).Shape()
    s = rod(*P["steps"][0])
    for q in P["steps"][1:]:
        s = K.BRepAlgoAPI_Fuse(s, rod(*q)).Shape()
    top = P["steps"][-1][1]
    return cad_part(K.BRepAlgoAPI_Cut(s, rod(-1.0, top + 1.0, P["bore"])).Shape(), "rotor")


class Solid:
    """The rotor of tetrahedra with its journals."""

    def __init__(self, P: dict[str, Any], part: CadPart, size: float) -> None:
        self.P, self.pm = P, mesh_part(part, size, arc=60.0)                       # six quadratic cells around the bore: it hardly bends
        self.mesh: Mesh = self.pm.mesh
        d = P["steps"][1][2]
        faces = sorted((f for f in part.faces if f.kind == "cylinder" and abs(2 * (f.form.radius or 0) - d) < 1e-6),
                       key=lambda f: f.centre[2])
        self.journals = [np.unique(self.mesh.facet_nodes(self.pm.facets(f.id))) for f in faces]
        self.where = [self.pm.facets(f.id) for f in faces]
        self.rim = self.pm.facets(max((f for f in part.faces if f.kind == "cylinder"), key=lambda f: f.form.radius or 0).id)
        self.modal = MeshModal(MeshElasticity(MeshDomain(self.mesh), D_iso(P["steel"]["nu"]), np.zeros(0, np.int64)), sigma=-1.0)

    def turning(self, E: Any) -> RotatingStructure:
        return RotatingStructure(self.modal, E, self.P["steel"]["rho"], point=(0.0, 0.0, 0.0), bearings=[
            Bearing(n, self.P["bearing"], at=0.5 * sum(self.P["steps"][k][:2])) for n, k in zip(self.journals, JOURNALS, strict=True)])

    def temperature(self) -> Any:
        h = HeatModel(self.mesh, self.P["steel"]["k"])
        for f in self.where:
            h.held(f, 0.0)
        R, (a, b, _) = 0.5 * self.P["steps"][4][2], self.P["steps"][4]
        return h.flux(self.rim, self.P["heat"] / (2 * math.pi * R * (b - a))).solve()

    def stressed(self, T: np.ndarray) -> tuple[float, tuple[float, ...]]:
        S = self.P["steel"]
        m = ElasticModel(self.mesh, Elastic(S["E"], S["nu"], rho=S["rho"], alpha=S["alpha"]))
        X = self.mesh.points
        low = self.journals[0]
        m.fix(low, "z")
        near = low[np.argsort(X[low, 0])[[0, -1]]]                                       # two places that keep it on its axis
        m.fix(near, "y").fix(low[np.argsort(X[low, 1])[[0, -1]]], "x")
        m.spin(self.P["running"], case="load").temperature(T, case="load")
        top, at = recover_stress(m.solve(), "load").largest()
        return float(top) / S["yield"], tuple(float(v) for v in at)


def beams(P: dict[str, Any], part: CadPart, members: int) -> tuple[BeamOfPart, SpinningFrame]:
    S = P["steel"]
    b = beam_of(part, Elastic(S["E"], S["nu"], rho=S["rho"]), members)
    up = b.frame.X[-1, 2] > b.frame.X[0, 2]
    z = b.frame.X[:, 2]
    at = [int(np.argmin(np.abs(z - 0.5 * sum(P["steps"][k][:2])))) for k in JOURNALS]
    b.frame.fix(0 if up else b.end, ["z", "rz"]).spring(at, {"x": P["bearing"], "y": P["bearing"]})
    return b, SpinningFrame(b.frame, axis=(0.0, 0.0, 1.0))


def whirls(m: Any) -> np.ndarray:
    """The two lowest motions that run around, rad/s seen from outside."""
    on = np.abs(m.whirl) > 0.5
    w = m.lam.imag[on] if hasattr(m, "shapes") else 2 * math.pi * m.seen_from_outside[on]
    return np.sort(w)[:2]


def in_calculix(s: Solid, feels: Sequence[Any], rate: float, folder: Path) -> np.ndarray:
    """Frequencies (rad/s, as the shaft feels them) with the turning: spin, modes under its stress, Coriolis forces.
    Each bearing is a node that has the mean motion of its journal, by the weights ``feels``, and hangs on two springs."""
    try:
        ccx = calculix_program()
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e
    folder.mkdir(parents=True, exist_ok=True)
    p, S, X, n = write_mesh(folder / "whirl.inp", s.mesh), s.P["steel"], s.mesh.points, s.mesh.n_nodes
    cards, cells = [], s.mesh.n_cells

    def equation(terms: list[tuple[int, int, float]]) -> str:
        terms = sorted((t for t in terms if abs(t[2]) > 1e-12), key=lambda t: -abs(t[2]))
        return f"*EQUATION\n{len(terms)}\n" + "\n".join(f"{i}, {c}, {w:.12e}" for i, c, w in terms)
    for k, nodes in enumerate(s.journals):
        own, w = n + 1 + k, feels[k].toarray()[0].reshape(-1, 3)[nodes, 0]
        cards.append(f"*NODE\n{own}, 0., 0., {X[nodes, 2].mean():.9e}\n*BOUNDARY\n{own}, 3, 3")            # no spring holds it there
        for c in (1, 2):
            cards.append(equation([(int(i) + 1, c, float(v)) for i, v in zip(nodes, w, strict=True)] + [(own, c, -1.0)]))
            e = cells + 2 * k + c
            cards.append(f"*ELEMENT, TYPE=SPRING1, ELSET=B{k}{c}\n{e}, {own}\n*SPRING, ELSET=B{k}{c}\n{c}\n{s.P['bearing']:.9e}")
    low = s.journals[0]
    cards.append(equation([(int(i) + 1, 3, 1.0) for i in low]))
    cards.append(equation([(int(i) + 1, 2, X[i, 0]) for i in low] + [(int(i) + 1, 1, -X[i, 1]) for i in low]))
    load = f"*DLOAD\nEVERY, CENTRIF, {rate ** 2:.12e}, 0., 0., 0., 0., 0., 1."
    p.write_text(p.read_text() + "\n".join([
        f"*ELSET, ELSET=EVERY, GENERATE\n1, {cells}", *cards, f"*MATERIAL, NAME=M\n*ELASTIC\n{S['E']}, {S['nu']}\n*DENSITY\n{S['rho']}",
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


def run(d: CadDemonstrator) -> None:
    P, Z = d.part, d.size
    S = P["steel"]
    with d.stage("drawing"):
        part = read_cad(d.keep(drawn(P), "rotor")).one()
        d.put("faces", len(part.faces))
        d.put("mass", part.volume * S["rho"] * 1e3, "kg")
    with d.stage("axis and sections"):
        b, spin = beams(P, part, Z["members"])
        d.put("axis off", np.linalg.norm(b.axis.points[:, :2], axis=1).max(), "mm")
        off, r = 0.0, P["bore"] / 2
        for e, sec in enumerate(b.sections):
            z = 0.5 * (b.frame.X[e, 2] + b.frame.X[e + 1, 2])
            R = 0.5 * next(q[2] for q in P["steps"] if q[0] < z < q[1])
            A, I = math.pi * (R ** 2 - r ** 2), math.pi * (R ** 4 - r ** 4) / 4
            s = sec.section
            off = max(off, abs(s.A / A - 1), abs(s.Iy / I - 1), abs(s.Iz / I - 1), abs(s.J / (2 * I) - 1))
        d.put("sections off", off)
        d.put("volume of the beams", sum(s.section.A * L for s, L in zip(b.sections, b.frame.L, strict=True)) / part.volume)
    with d.stage("rotor of beams"):
        first = d.put("critical beams", spin.critical_speeds(1).speeds[0], "rad/s")
        slow = whirls(spin.modes(P["running"], 10))
        d.put("backward whirl, beams", slow[0], "rad/s")
        d.put("forward whirl, beams", slow[1], "rad/s")
    with d.stage("rotor of tetrahedra"):
        solid = Solid(P, part, Z["size"])
        cold = solid.turning(S["E"])
        speeds, shapes = cold.critical_speeds(1)
        top = d.put("critical solid", speeds[0], "rad/s")
        d.put("unknowns of the solid", 3 * solid.mesh.n_nodes)
        m = cold.modes(P["running"], 10)
        two = whirls(m)
        d.put("whirl off", np.abs(slow / two - 1).max())
        coarse = Solid(P, part, Z["coarser"])
        d.put("critical coarser", coarse.turning(S["E"]).critical_speeds(1)[0][0], "rad/s")
        d.put("margin cold", top / P["running"])
        d.put("beams over solid", first / top)
    with d.stage("whirl in CalculiX"):
        theirs = in_calculix(solid, cold.feels, P["running"], d.folder / "calculix")
        ours = np.sort(m.lam.imag[np.abs(m.whirl) > 0.5])[:2]
        d.put("calculix whirl", max(float(np.abs(theirs / w - 1.0).min()) for w in ours), by=OTHER)
    with d.stage("beams joined to a solid disc"):
        steel = Elastic(S["E"], S["nu"], rho=S["rho"])
        cut = cut_into_pieces(part, [((0, 0, z), (0, 0, 1)) for z in P["solid_between"]])
        mixed = MixedPart(cut, steel, ("beam", "solid", "beam"), (Z["beam"], Z["solid"], Z["beam"]), arc=60.0)
        f = mixed.modes(10)[0]
        d.put("free mixed", f[f > 1.0][0], "Hz")
        whole = ElasticModel(solid.mesh, steel).modes(10)[0]
        d.put("free solid", whole[whole > 1.0][0], "Hz")
        d.put("unknowns share", mixed.unknowns / (3 * solid.mesh.n_nodes))
    with d.stage("heat"):
        h = solid.temperature()
        X = solid.mesh.points
        on = (np.abs(X[:, 2] - P["steps"][3][0]) < 1.01 * Z["size"]) & (np.hypot(X[:, 0], X[:, 1]) < 18.1)
        d.put("hub temperature", h.T[on].mean(), "K")
        way = [(q[1] - q[0]) / (math.pi / 4 * (q[2] ** 2 - P["bore"] ** 2)) for q in (P["steps"][2], P["steps"][6])]
        d.put("hub temperature by hand", P["heat"] / S["k"] / sum(1 / w for w in way), "K", by=CLOSED)
        d.put("heat balance", abs(h.balance))
        d.put("hottest place", h.T.max(), "K")
    with d.stage("warm rotor"):
        soft = 1.0 - P["softer"] * h.T[solid.mesh.cells].mean(axis=1)
        warm = solid.turning(S["E"] * soft).critical_speeds(1)[0][0]
        d.put("warm over cold", warm / top)
        ue = shapes[:, 0][solid.modal.edof]
        e = np.einsum("ea,eab,eb->e", ue, solid.modal.elastic.ke, ue) * S["E"]
        u = shapes[:, 0].reshape(-1, 3)
        held = sum(P["bearing"] * float((u[n, :2].mean(axis=0) ** 2).sum()) for n in solid.journals)
        d.put("warm over cold by energy", 1.0 + 0.5 * float(e @ (soft - 1.0)) / (e.sum() + held), by=CLOSED)
        d.put("margin warm", warm / P["running"])
    with d.stage("spin and heat"):
        used, at = solid.stressed(h.T)
        d.put("stress used", used)
        d.put("stress used coarser", coarse.stressed(coarse.temperature().T)[0])
        d.kept["place of the largest stress"] = at


if __name__ == "__main__":
    main("d6_shaft", run)
