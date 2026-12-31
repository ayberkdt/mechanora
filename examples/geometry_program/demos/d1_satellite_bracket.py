"""D1: an equipment bracket from a FreeCAD document to a lighter FreeCAD document.

    python examples/geometry_program/demos/d1_satellite_bracket.py --reduced

FreeCAD draws the part (``d1_draw.py``) -> STEP -> features -> stress and frequency -> its own dimensions as variables,
FreeCAD drawing every trial -> document and STEP file with the final dimensions -> Netgen meshes it, CalculiX solves it.
Numbers and targets: ``d1_satellite_bracket.yaml``."""
from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, in_calculix, main, stress_at

from toporlogy.cad.assembly import CadAssembly
from toporlogy.cad.features import find_features
from toporlogy.cad.files import read_cad
from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.cad.model import CadPart
from toporlogy.cad.parameters import Made
from toporlogy.execution.calculix import cell_means, with_its_points
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.second_opinion import SecondOpinion
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.workflow.meshing import PartMesh
from toporlogy.workflow.part_study import PartStudy
from toporlogy.workflow.reshape import Duty

SCREWS = ("low left", "low right", "high left", "high right")


class Named:
    """The document with its holes found by form and place after every change, since FreeCAD hands on no names here."""

    name = "bracket"

    def __init__(self, design: FreeCadDesign) -> None:
        self.design, self.parameters, self.digest = design, design.parameters, design.digest

    def make(self, values: Mapping[str, float] | None = None, save: str | Path | None = None) -> Made:
        m = self.design.make(values, save)
        if m.shape is None:
            return m
        p = m.part()
        names: dict[int, str] = {}

        def bore(f: Any, k: int) -> bool:
            """A whole cylinder along an axis: its middle lies on its axis, that of a round root does not."""
            off = np.delete(np.asarray(f.centre) - np.asarray(f.form.origin), k) if f.kind == "cylinder" else np.ones(2)
            return f.kind == "cylinder" and f.inside is False and abs(f.form.axis[k]) > 0.99 and float(np.abs(off).max()) < 1e-6
        for f in p.faces:
            if bore(f, 2):
                names[f.id] = f"bolt ({len(names) + 1})"
        wall = [f for f in p.faces if bore(f, 0)]
        z = 0.5 * (min(f.centre[2] for f in wall) + max(f.centre[2] for f in wall))
        for f in wall:
            names[f.id] = f"{'low' if f.centre[2] < z else 'high'} {'left' if f.centre[1] < 0 else 'right'}"
        q = p.named(names)
        return replace(m, shape=CadAssembly({q.name: q}, replace(m.shape.root, part=q.name)
                                            if m.shape.root.part is not None else m.shape.root))


def duty(P: dict[str, Any], part: CadPart) -> Duty:
    """What the equipment does to its four screws: a rigid plate on springs of one stiffness."""
    a, q = P["aluminium"], P["equipment"]
    at = {k: np.asarray(part.faces[part.faces_called(k)[0]].centre) for k in SCREWS}
    X = np.array([at[k] for k in SCREWS])
    mid = X.mean(axis=0)
    cg = np.array([-q["arm"], 0.0, q["level"]])
    F0 = q["mass"] * P["acceleration"] * P["gravity"]
    cases = {}
    for name, way in (("x", (1, 0, 0)), ("y", (0, 1, 0)), ("z", (0, 0, -1))):
        F = F0 * np.array(way, float)
        M = np.cross(cg - mid, F)
        r = X - mid
        J = sum(np.eye(3) * (v @ v) - np.outer(v, v) for v in r)
        turn = np.linalg.solve(J, M)
        cases[name] = tuple((k, tuple((F / 4 + np.cross(turn, r[i])).tolist())) for i, k in enumerate(SCREWS))
    return Duty(("bolt",), cases, Elastic(a["E"], a["nu"], rho=a["rho"]))


def with_equipment(P: dict[str, Any], study: PartStudy, pm: PartMesh) -> float:
    """First frequency (Hz) with the equipment as a rigid body on the mean motion of its four screws."""
    q, m = P["equipment"], ElasticModel(pm.mesh, study.duty.material)
    m.fix(study._on(pm, "bolt"))
    on = np.concatenate([study._on(pm, k) for k in SCREWS])
    m.remote("equipment", on, (-q["arm"], 0.0, q["level"]), rigid=False)
    side = 60.0                                                                                     # of a cube of its mass
    m.mass_remote("equipment", q["mass"], q["mass"] * side ** 2 / 6)
    return float(m.modes(1)[0][0])


def netgen_model(part: CadPart, size: float, d: Duty) -> ElasticModel:
    """The mesh that Netgen makes of the STEP file, with the loads on its own faces."""
    try:
        mesh, where, _ = SecondOpinion(part, {k: [k] for k in d.regions}, d.material, size).as_mesh()
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e
    m = ElasticModel(mesh, d.material)
    for k in d.held:
        m.fix(where[k])
    for case, loads in d.cases.items():
        for k, F in loads:
            m.force(where[k], F, case=case)
    return m


def by_hand(D: dict[str, float]) -> float:
    r, tb, tw = D["corner"], D["base_t"], D["wall_t"]
    angle = D["width"] * (D["base"] * tb + (D["height"] - tb) * tw + r * r * (1 - math.pi / 4))
    # the rib beyond the angle: the triangle less what lies in base, wall and corner
    x0, z0, x1, z1 = tw / 2, tb / 2, D["rib_x"], D["rib_z"]
    k = (z1 - z0) / (x1 - x0)
    low, high = tw, x1 - (tb - z0) / k                                                 # above the base, beyond the wall
    rib = D["rib_t"] * (0.5 * k * (high - low) ** 2 - r * r * (1 - math.pi / 4))
    # its round roots on both sides, a square less a quarter of a circle pushed along base, corner and wall: area times the way of its centroid
    q = D["root"]
    c = q * (10 - 3 * math.pi) / (12 - 3 * math.pi)
    way = (x0 + (z1 - tb - c) / k - tw - r) + 0.5 * math.pi * (r - c) + (z1 - k * (tw + c - x0) - tb - r)
    rib += 2 * q * q * (1 - math.pi / 4) * way
    return angle + rib - math.pi / 4 * 4 * (D["bolt"] ** 2 * tb + D["screw"] ** 2 * tw)


def run(d: CadDemonstrator) -> None:
    P, S, a = d.part, d.size, d.part["aluminium"]
    with d.stage("the document, drawn by FreeCAD"):
        by_freecad("d1_draw.py", d.folder)
        source = d.file(d.folder / "bracket.FCStd")
        fixed = ("base", "width", "height", "root", "bolt", "screw", "x1", "x2", "y", "z1", "z2")
        design = Named(FreeCadDesign(source, {k: (f"Sizes.{k}", *map(float, v)) for k, v in P["bounds"].items()}))
        made = design.make()
        part = made.part()
        cells = {p.target.partition(".")[2]: p.value for p in design.design.start.parameters if p.target.startswith("Sizes.")}
        d.put("volume", part.volume, "mm3")
        d.put("volume by hand", by_hand(cells), "mm3", by=CLOSED)
        d.kept["first dimensions"] = {k: cells[k] for k in (*fixed, *P["bounds"])}
    with d.stage("STEP and features"):
        back = read_cad(d.keep(part, "first")).one()
        d.put("volume from STEP", back.volume, "mm3")
        found = find_features(back)
        d.put("holes", len(found.of("through hole")))
        d.put("ribs", len(found.of("rib")))
        d.kept["features"] = {k: int(v) for k, v in found.count.items()}
    own = duty(P, part)
    study = PartStudy(design, own, S["cells"], {"stress": a["yield"] / P["factor"], "compliance": P["compliance"]}, finer=S["finer"], solver="direct")
    with d.stage("the first part"):
        first = study.judge(part)
        d.put("first mass", first.mass * 1e6, "g")
        d.put("first stress used", first.used["stress"])
        d.put("first compliance used", first.used["compliance"])
        d.put("first frequency with equipment", with_equipment(P, study, study._mesh(part, S["cells"] * S["finer"], ())), "Hz")
    def thicker(k: float) -> CadPart:
        return design.make({t: min(k * cells[t], P["bounds"][t][1]) for t in ("base_t", "wall_t", "rib_t")}).part()
    with d.stage("thicker by one factor, as by hand"):
        lo, hi = 1.0, 2.0                                                                          # of the three thicknesses
        for _ in range(S["halvings"]):
            k = 0.5 * (lo + hi)
            q = study.judge(thicker(k), around=first.around)
            lo, hi = (k, hi) if q.worst > 1.0 else (lo, k)
        q = study.judge(thicker(hi), around=first.around)
        d.put("factor of the thicknesses", hi)
        d.put("mass by hand", q.mass * 1e6, "g")
    with d.stage("its dimensions as variables"):
        r = study.run(rounds=S["rounds"], inner=S["inner"])
        d.put("rounds", r.rounds)
        d.put("parts that FreeCAD drew", len(design.design.history))
        d.kept["final dimensions"], d.kept["why it ended"] = r.values, r.why
        d.put("share of the mass that the derivatives still promise", r.left)
    with d.stage("the final part on a finer mesh"):
        seen = study.judge(r.part, S["check"])
        d.put("final mass", seen.mass * 1e6, "g")
        d.put("mass ratio", seen.mass * 1e6 / d["mass by hand"])
        d.put("stress used", seen.used["stress"])
        d.put("compliance used", seen.used["compliance"])
        d.put("final volume", r.part.volume, "mm3")
        fine = study._mesh(r.part, S["check"], ())
        f = with_equipment(P, study, fine)
        d.put("frequency with equipment", f, "Hz")
        d.put("frequency margin", f / P["frequency"])
        d.put("our displacement", np.linalg.norm(seen.solution.displacement("z"), axis=1).max(), "mm")
        d.put("bare frequency", study.model_of(fine).modes(1)[0][0], "Hz")
    with d.stage("back to FreeCAD"):
        final = d.folder / "bracket_final.FCStd"
        final.unlink(missing_ok=True)
        design.make(r.values, save=final)
        d.file(final)
        d.keep(r.part, "final")
        d.put("saved volume", FreeCadDesign(final).start.shape.one().volume, "mm3", by=OTHER)                # type: ignore[union-attr]
    with d.stage("CalculiX on a mesh of Netgen"):
        m = netgen_model(r.part, S["netgen"], own)
        c, w = in_calculix(m, d.folder / "calculix", "z"), in_calculix(m, d.folder / "calculix_modes", "z", 2)
        d.put("cells of Netgen", m.mesh.n_cells, by=OTHER)
        d.put("calculix displacement", np.linalg.norm(c.displacement, axis=1).max(), "mm", by=OTHER)
        d.put("calculix frequency", w.frequencies[0], "Hz", by=OTHER)
        same = with_its_points(m).solve()
        ours = cell_means(same, "z")
        d.put("stress of the cells apart", np.abs(ours - c.cell_stress).max() / np.abs(ours).max())
        # both meshes at the same places: along the round corner between base and wall, 0.4 mm under its surface
        v, k = r.values, math.sqrt(0.5)
        far = np.linspace(v["rib_t"] / 2 + 8, cells["width"] / 2 - 5, 12)
        at = np.array([(v["wall_t"] + v["corner"] - k * (v["corner"] + 0.4), side * y, v["base_t"] + v["corner"] - k * (v["corner"] + 0.4))
                       for side in (-1, 1) for y in far])
        near = study._mesh(r.part, S["check"], ((at, v["corner"] / 4),))                               # four cells along its radius
        d.put("our stress there", stress_at(study.model_of(near).solve(method="direct"), at, "z").mean(), "MPa")
        d.put("calculix stress", stress_at(m.solve(), at, "z", c.displacement).mean(), "MPa", by=OTHER)


if __name__ == "__main__":
    main("d1_satellite_bracket", run)
