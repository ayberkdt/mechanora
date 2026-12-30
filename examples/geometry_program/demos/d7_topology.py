"""D7: topology optimization to a valid CAD part that others calculate.

    python examples/geometry_program/demos/d7_topology.py --reduced

Densities -> smooth field with exact faces -> patches -> one CAD solid -> corrected by its own mechanics -> STEP ->
FreeCAD measures it, Netgen meshes it, NGSolve solves it. Numbers and targets: ``d7_topology.yaml``."""
from __future__ import annotations

from typing import Any

import numpy as np
from cad_common import OTHER, CadDemonstrator, NotInstalled, main

from toporlogy import OC, SIMP, BetaContinuation, Compliance, Constraint, Domain, Elasticity, Study, Volume, standard_chain
from toporlogy.cad.findings import examine
from toporlogy.cad.kernel import occ
from toporlogy.cad.makeable import under_a_part
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.second_opinion import SecondOpinion
from toporlogy.fem.mesh.model import Elastic
from toporlogy.post import finalize
from toporlogy.post.primitives import Cut, CylinderPrimitive, Keep
from toporlogy.workflow.rebuild import Rebuilt
from toporlogy.workflow.reshape import Duty, corrected, mechanics_of, mechanics_of_field


def roles(P: dict[str, Any]) -> list[Any]:
    """Bosses with the holes of their bolts, the lug with its bore, and before every boss a round space for the head and
    the tool. The hole ends inside of that space, so that its wall is there in the boss only."""
    b, q = P["boss"], P["bore"]
    long, width = P["voxels"][0] * P["voxel"], P["voxels"][1] * P["voxel"]
    deep, room = 2 * b["depth"], long + 4.0 - 2 * b["depth"]
    at = list(enumerate(P["bolts"], 1))
    return [*(Keep(CylinderPrimitive((b["depth"], y, z), (1, 0, 0), b["radius"], deep), name=f"boss {i}") for i, (y, z) in at),
            Keep(CylinderPrimitive((q["at"][0], width / 2, q["at"][1]), (0, 1, 0), q["outer"], width - 8.0), name="lug"),
            *(Cut(CylinderPrimitive((b["depth"], y, z), (1, 0, 0), b["bolt"], deep + 8.0), name=f"bolt {i}") for i, (y, z) in at),
            *(Cut(CylinderPrimitive((deep + 0.5 * room, y, z), (1, 0, 0), b["head"], room), name=f"head {i}") for i, (y, z) in at),
            Cut(CylinderPrimitive((q["at"][0], width / 2, q["at"][1]), (0, 1, 0), q["inner"]), name="bore")]


def least_possible(P: dict[str, Any], volume: float) -> float:
    """No body of this volume that is held at x <= d only has a lower compliance (all cases together): for the motion
    u = (b, a, c) (x - d) beyond d and nothing before it, (F . u)^2 <= C . integral(strain : D : strain), with the
    best b, a and c. The loads lie evenly around the bore."""
    a = P["aluminium"]
    G, M = a["E"] / (2 * (1 + a["nu"])), a["E"] * (1 - a["nu"]) / ((1 + a["nu"]) * (1 - 2 * a["nu"]))
    far = P["bore"]["at"][0] - 2 * P["boss"]["depth"]
    return float(sum(far ** 2 * (f[0] ** 2 / M + (f[1] ** 2 + f[2] ** 2) / G) / volume for f in P["cases"].values()))


def densities(P: dict[str, Any], own: list[Any], rounds: int) -> tuple[Domain, np.ndarray]:
    h, shape = P["voxel"], tuple(P["voxels"])
    c = (np.stack(np.meshgrid(*[np.arange(n) + 0.5 for n in shape], indexing="ij"), -1) * h).reshape(-1, 3)
    keep, void = np.zeros(len(c), bool), np.zeros(len(c), bool)
    for r in own:
        inside = r.shape.sdf(c) < 0.0
        keep |= inside & isinstance(r, Keep)
        void |= inside & isinstance(r, Cut)
    d = Domain(shape, h=h, keep=(keep & ~void).reshape(shape), void=void.reshape(shape))
    X = d.node_coords()
    held = (X[:, 0] < 6.0 + 1e-6) & np.any([np.hypot(X[:, 1] - y, X[:, 2] - z) < P["boss"]["bolt"] + 1.5 for y, z in P["bolts"]], axis=0)
    at = np.flatnonzero((np.hypot(X[:, 0] - P["bore"]["at"][0], X[:, 2] - P["bore"]["at"][1]) < P["bore"]["inner"] + 1.5) &
                        (np.abs(X[:, 1] - 0.5 * shape[1] * h) < 0.5 * shape[1] * h - 3.0))
    F = d.load_vector(len(P["cases"]))
    for i, f in enumerate(P["cases"].values()):
        for k, v in enumerate(f):
            F[d.dofs(at, k), i] += v / len(at)
    chain = standard_chain(d, 1.6 * h, projection=True)
    st = Study(d, Elasticity(d, d.dofs(np.flatnonzero(held)), nu=P["aluminium"]["nu"]), F, chain, SIMP(d), Compliance(),
               [Constraint(Volume(), P["share"], scale=1.0)], OC(dv_scale=d.n_active), BetaContinuation(chain, 1.0, 8.0, max(rounds // 3, 4), 0.01))
    return d, np.asarray(st.run(max_iter=rounds, tol=0.005).xphys).reshape(shape)


def plain_arm(P: dict[str, Any], volume: float) -> CadPart:
    """What somebody would draw by hand: a wall plate with the three holes, a web to the lug and a flange across it, with
    a web as thick as the mass allows, and the same space for heads and tools."""
    K = occ()
    W, H = P["voxels"][1] * P["voxel"], P["voxels"][2] * P["voxel"]
    x, z = P["bore"]["at"]

    def box(a: Any, b: Any) -> Any:
        return K.BRepPrimAPI_MakeBox(K.gp_Pnt(*map(float, a)), K.gp_Pnt(*map(float, b))).Shape()

    def rod(at: Any, way: Any, r: float, long: float) -> Any:
        return K.BRepPrimAPI_MakeCylinder(K.gp_Ax2(K.gp_Pnt(*map(float, at)), K.gp_Dir(*map(float, way))), r, long).Shape()

    def arm(t: float) -> CadPart:
        web = K.BRepBuilderAPI_MakePolygon()
        for q in ((0, 1.0), (0, H - 1.0), (x, z + P["bore"]["outer"]), (x, z - P["bore"]["outer"])):
            web.Add(K.gp_Pnt(float(q[0]), W / 2 - t / 2, float(q[1])))
        web.Close()
        s = K.BRepPrimAPI_MakePrism(K.BRepBuilderAPI_MakeFace(web.Wire()).Face(), K.gp_Vec(0, t, 0)).Shape()
        for q in (box((0, 0, 0), (4, W, H)), box((0, W / 2 - 6, z - 1.5), (x, W / 2 + 6, z + 1.5)), rod((x, 4, z), (0, 1, 0), P["bore"]["outer"], W - 8)):
            s = K.BRepAlgoAPI_Fuse(s, q).Shape()
        for y, zz in P["bolts"]:
            s = K.BRepAlgoAPI_Cut(s, rod((-1, y, zz), (1, 0, 0), P["boss"]["bolt"], 8)).Shape()
            s = K.BRepAlgoAPI_Cut(s, rod((4, y, zz), (1, 0, 0), P["boss"]["head"], x + 10)).Shape()
        return cad_part(K.BRepAlgoAPI_Cut(s, rod((x, -1, z), (0, 1, 0), P["bore"]["inner"], W + 2)).Shape(), "plain arm")
    lo, hi = 0.5, W - 9.0
    for _ in range(25):
        t = 0.5 * (lo + hi)
        lo, hi = (t, hi) if arm(t).volume < volume else (lo, t)
    return arm(0.5 * (lo + hi))


def asked(P: dict[str, Any], made: Rebuilt, duty: Duty, size: float) -> SecondOpinion:
    a = P["aluminium"]
    try:
        return SecondOpinion(made.part, {q: list(made.regions[q].faces) for q in duty.regions}, Elastic(a["E"], a["nu"], rho=a["rho"]), size).solve(
            duty.held, duty.cases)
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e


def run(d: CadDemonstrator) -> None:
    P, S, a = d.part, d.size, d.part["aluminium"]
    metal = Elastic(a["E"], a["nu"], rho=a["rho"])
    duty = Duty(tuple(f"bolt {i}" for i in range(1, len(P["bolts"]) + 1)), {k: (("bore", tuple(map(float, f))),) for k, f in P["cases"].items()}, metal)
    with d.stage("densities"):
        own = roles(P)
        domain, x = densities(P, own, S["rounds"])
        d.put("share of the block", x.mean())
    with d.stage("smooth field"):
        done = finalize(domain, x, preserve=own)
        d.put("compliance of the density", mechanics_of_field(done, duty, 0.6 * S["cells"], ()).total, "N mm")
    with d.stage("CAD solid, corrected by its mechanics"):
        c = corrected(done, duty, S["patch"], S["cells"], rounds=S["corrections"], ask=(), name="arm")
        first, best = c.first, c.best
        d.put("cost of the CAD part", c.mechanics[0].total / d["compliance of the density"])
        d.put("gain", c.mechanics[1].total / c.mechanics[0].total)
        d.put("volume kept", best.part.volume / first.volume)
        del c, first                                                          # their solutions are not needed any more
        d.put("bodies", len(best.part.solids))
        d.put("errors", sum(f.level == "error" for f in examine(best.part)))
        d.put("faces", len(best.part.faces))
        there = [q for q in best.regions.values() if q.there]
        d.put("exact faces", len(there))
        d.put("exact faces off", max(max(q.turn, q.shift, q.radius) for q in there), "mm")
    with d.stage("mechanics of the final part"):
        m = mechanics_of(best, duty, S["cells"], ("stress", "frequency"))
        d.put("mass", best.part.volume * a["rho"] * 1e6, "g")
        d.put("compliance", m.total, "N mm")
        d.put("over the least possible", m.total / least_possible(P, best.part.volume))
        d.put("frequency", m.frequency or np.nan, "Hz")
        d.put("strength used", P["factor"] * max(m.stress.values()) / a["yield"])
        d.put("frequency margin", (m.frequency or np.nan) / P["lowest"])
        u = under_a_part(best.part, (0, 0, 1))
        d.put("surface that hangs over by more than 45 degrees", u.share)
    with d.stage("in FreeCAD"):
        d.keep(best.part, "arm")
        told = d.back_to_freecad(best.part, "arm", [("mass", d["mass"], "g", "of the final part")])
        d.put("volume in FreeCAD", told["volume"] / best.part.volume, by=OTHER)
    with d.stage("in Netgen and NGSolve"):
        o = asked(P, best, duty, S["netgen"])
        d.put("unknowns of NGSolve", o.unknowns, by=OTHER)
        d.put("other compliance", sum(o.compliance.values()), "N mm", by=OTHER)
        d.put("other compliance off", max(abs(o.compliance[k] / m.compliance[k] - 1) for k in duty.cases), by=OTHER)
        d.put("other frequency", o.frequencies(1)[0], "Hz", by=OTHER)
        del o
        d.put("other compliance fine", sum(asked(P, best, duty, S["finer"]).compliance.values()), "N mm", by=OTHER)
    with d.stage("a plain arm of the same mass"):
        q = plain_arm(P, best.part.volume)
        d.keep(q, "plain_arm")

        def bore(f: Any) -> bool:
            return f.kind == "cylinder" and abs((f.form.radius or 0) - P["bore"]["inner"]) < 1e-6 and abs(f.form.axis[1]) > 0.9
        held = [f.id for f in q.faces if f.kind == "cylinder" and abs((f.form.radius or 0) - P["boss"]["bolt"]) < 1e-6]
        try:
            w = SecondOpinion(q, {"bolts": held, "bore": [f.id for f in q.faces if bore(f)]}, metal, S["netgen"]).solve(("bolts",), duty.cases)
        except NotAvailable as e:
            raise NotInstalled(str(e)) from e
        d.put("mass of the plain arm", q.volume * a["rho"] * 1e6, "g")
        d.put("plain over final", sum(w.compliance.values()) / d["other compliance"], by=OTHER)


if __name__ == "__main__":
    main("d7_topology", run)
