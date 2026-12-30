"""D3: an angle on a base with two bolts, from an assembly of FreeCAD to its fatigue life.

    python examples/geometry_program/demos/d3_bolted_assembly.py --reduced

FreeCAD draws and exports the assembly (``d3_draw.py``) -> faces that may touch, bolts through holes -> contact with
friction and tightened bolts -> pulled in four steps -> lives of the angle and of the thread; the same meshes in
CalculiX with its own contact. Numbers and targets: ``d3_bolted_assembly.yaml``."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, in_calculix, main

from toporlogy.cad.assembly import CadAssembly
from toporlogy.cad.contacts import ContactCandidate, PinCandidate, contact_candidates, pin_candidates
from toporlogy.cad.files import read_cad
from toporlogy.cad.model import CadPart
from toporlogy.core.fatigue import LifeCurve
from toporlogy.execution.calculix import read_tables
from toporlogy.fem.mesh.files import side_numbers
from toporlogy.fem.mesh.life import LoadProgramme, part_life
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.workflow.meshing import SizeRule
from toporlogy.workflow.touching_parts import TouchingParts, touching_parts


def by_hand(D: dict[str, Any], P: dict[str, Any]) -> tuple[float, float]:
    """(mass, area of the seam)"""
    b, a, s, W = D["base"], D["angle"], D["bolt"], D["base"]["width"]
    hole = math.pi * s["hole"] ** 2 / 4
    base = b["length"] * W * b["thick"] - 2 * hole * b["thick"]
    section = a["foot"] * a["foot_t"] + (a["height"] - a["foot_t"]) * a["wall_t"] + a["corner"] ** 2 * (1 - math.pi / 4)
    angle = section * W - 2 * hole * a["foot_t"]
    bolt = math.pi / 4 * (s["shank"] ** 2 * (b["thick"] + a["foot_t"]) + s["head"] ** 2 * (s["head_t"] + s["nut_t"]))
    return P["aluminium"]["rho"] * base + P["steel"]["rho"] * (angle + 2 * bolt), a["foot"] * W - 2 * hole


def named(found: tuple[ContactCandidate, ...]) -> dict[str, ContactCandidate]:
    """The planes that touch, by what they are."""
    out = {}
    for c in found:
        if c.kind == "plane on plane":
            p = [q.rpartition("/")[2] for q in c.parts]
            bolt = next((q for q in p if q in ("bolt", "second")), None)
            out["seam" if bolt is None else f"{'head' if 'angle' in p else 'nut'} {bolt}"] = c
    return out


def model_of(P: dict[str, Any], a: CadAssembly, found: tuple[ContactCandidate, ...], pins: tuple[PinCandidate, ...],
             sizes: dict[str, float]) -> TouchingParts:
    mats = {k: Elastic(P[m]["E"], P[m]["nu"], rho=P[m]["rho"]) for k, m in (("base", "aluminium"), ("angle", "steel"), ("bolt", "steel"))}
    base, angle, D = a.parts["base"], a.parts["angle"], P["drawing"]

    def round_(part: CadPart, r: float) -> tuple[int, ...]:
        return tuple(f.id for f in part.faces if f.kind == "cylinder" and abs((f.form.radius or 0.0) - r) < 1e-6)
    rims = {k: (SizeRule(round_(q, D["bolt"]["hole"] / 2), sizes["rim"], "holes of the bolts"),) for k, q in (("base", base), ("angle", angle))}
    corner = SizeRule(round_(angle, D["angle"]["corner"]), sizes["corner"], "the round corner, where the angle can crack")
    t = touching_parts(a, mats, {k: sizes[k] for k in mats}, named(found), {f"screw {p.pin.rpartition('/')[2]}": p for p in pins}, P["friction"],
                       found=found, plans={"base": rims["base"], "angle": (*rims["angle"], corner)})
    x = [f.centre[0] for f in base.faces]
    for i in (int(np.argmin(x)), int(np.argmax(x))):
        t.model.fix(t.face("joint/base", i))
    for b in t.bolts:
        t.tighten(b, P["preload"])
    top = int(np.argmax([f.centre[2] for f in angle.faces]))
    t.model.force(t.face("joint/angle", top), (P["pull"], 0.0, 0.0), case="pull")
    return t


def moment_left(t: TouchingParts, s: Any, state: str, P: dict[str, Any], height: float) -> float:
    """What is left of the moments about y on the angle: the pull, the seam, the two heads."""
    M, scale = 0.0, 0.0
    for name, c in s.touch[state].items():
        if name == "seam" or name.startswith("head"):
            f = c.friction - c.press[:, None] * c.normals                                                # on the finer face
            sign = 1.0 if t.model.contacts[[q.name for q in t.model.contacts].index(name)].nodes[0] in _nodes(t, "joint/angle") else -1.0
            m = sign * float((c.places[:, 2] * f[:, 0] - c.places[:, 0] * f[:, 2]).sum())
            M, scale = M + m, max(scale, abs(m))
    pull = float(state.split()[-1]) if state != "tighten" else 0.0
    return abs(M + pull * P["pull"] * height) / scale


def _nodes(t: TouchingParts, path: str) -> set[int]:
    return set(np.unique(t.mesh.cells[t.mesh.region(path)]).tolist())


def beside(d: CadDemonstrator, t: TouchingParts, s: Any, P: dict[str, Any], state: str) -> dict[str, Any]:
    """Tightened and pulled in CalculiX on the same cells: contact between surfaces, the cuts of the shanks closed by
    the shortening that ours have."""
    m, mu = t.model, P["friction"]
    regions = {k: m.mesh.regions[k] for k in m.mesh.regions}
    bare = Mesh(m.mesh.points, m.mesh.cells, m.mesh.element, m.mesh.cell_tags, dict(m.mesh.facet_sets), {}, regions)
    mats = {k: m.materials[int(np.unique(m.material_of[m.mesh.region(k)])[0])] for k in regions}
    plain = ElasticModel(bare, mats)
    base, angle = t.assembly.parts["base"], t.assembly.parts["angle"]
    x = [f.centre[0] for f in base.faces]
    for i in (int(np.argmin(x)), int(np.argmax(x))):
        plain.fix(t.face("joint/base", i))
    plain.force(t.face("joint/angle", int(np.argmax([f.centre[2] for f in angle.faces]))), (P["pull"], 0.0, 0.0), case="load")
    X, side, first = m.mesh.points, side_numbers(m.mesh), m.mesh.n_nodes + 1
    cards, shorts = [], []
    for k, b in enumerate(t.bolts):
        new = first + k
        cards.append(f"*NODE, NSET=EXTRA{k}\n{new}, 0., 0., {-50 - k}.")
        i, j = m.nodes(f"{b}_a"), m.nodes(f"{b}_b")
        j = j[np.linalg.norm(X[i][:, None] - X[j][None], axis=2).argmin(axis=1)]
        fg, _ = m.problem.facet_geometry(m.facets(f"{b}_a"))
        n = np.einsum("fqi,fq->i", fg.normal, fg.dS)
        n /= np.linalg.norm(n)
        for p, q in zip(i + 1, j + 1, strict=True):
            cards += [f"*EQUATION\n2\n{p}, {c}, 1., {q}, {c}, -1." for c in (1, 2)]
            cards.append(f"*EQUATION\n3\n{p}, 3, 1., {q}, 3, -1., {new}, 1, {-n[2]:.12f}")
        shorts.append((new, float(s.bolt(b, "tighten")["shortening"])))
    for k, (name, c) in enumerate(t.contacts.items()):
        one, other = ((f"{p}.face {f}") for p, f in zip(c.parts, c.faces, strict=True))
        pair = m.contacts[[q.name for q in m.contacts].index(name)]
        if not set(pair.nodes.tolist()) <= set(m.nodes(one).tolist()):
            one, other = other, one
        for w, f in (("S", m.facets(one)), ("M", m.facets(other))):
            cards.append(f"*SURFACE, NAME={w}{k}\n" + "\n".join(f"{e + 1}, S{side[q]}" for e, q in f.tolist()))
        cards.append(f"*SURFACE INTERACTION, NAME=I{k}\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n5.e6\n*FRICTION\n{mu}, 1.e5\n"
                     f"*CONTACT PAIR, INTERACTION=I{k}, TYPE=SURFACE TO SURFACE\nS{k}, M{k}")
    told = "*NODE PRINT, NSET=NALL\nU, RF\n"

    def edit(text: str) -> str:
        head, step = text.split("*STEP\n*STATIC\n", 1)
        load = [q for q in step.split("*NODE PRINT", 1)[0].splitlines() if q[:1].isdigit()]
        begin = "*STEP, INC=1000\n*STATIC\n0.25, 1.\n"
        tight = "*BOUNDARY\n" + "".join(f"{n}, 1, 1, {v:.12e}\n" for n, v in shorts) + "".join(f"{n}, 2, 3, 0.\n" for n, _ in shorts)
        return head + "\n".join(cards) + f"\n{begin}{tight}{told}*END STEP\n{begin}*CLOAD\n" + "\n".join(load) \
            + f"\n{told}*EL PRINT, ELSET=EVERY\nS\n*END STEP\n"
    in_calculix(plain, d.folder / "calculix", "load", edit=edit)
    parts = [read_tables(q) for q in (d.folder / "calculix" / "job.dat").read_text().split("S T E P")[1:]]
    out: dict[str, Any] = {"off": [], "tension": []}
    for case, q in zip(("tighten", state), parts, strict=True):
        got = {}
        for what in ("displacements", "forces"):
            v = next(w for k, w in q.items() if k.startswith(what))
            got[what] = np.zeros((first + len(shorts), 3))
            got[what][v[:, 0].astype(int) - 1] = v[:, 1:4]
        own = s.displacement(case)
        out["off"].append(float(np.abs(own - got["displacements"][:m.mesh.n_nodes]).max() / np.abs(own).max()))
        out["tension"].append([abs(float(got["forces"][m.nodes(f"{b}_a"), 2].sum())) for b in t.bolts])
    return out


def angle_life(t: TouchingParts, s: Any, last: str, P: dict[str, Any], S: dict[str, Any]) -> tuple[Any, np.ndarray, np.ndarray]:
    """(life of the angle that is pulled and let go, its stresses tightened and pulled (2, places, 6), the places). The edges
    under the heads and in the holes are left out: one and a half cells of the holes beyond the heads."""
    f, u, D = P["fatigue"], P["fatigue"]["uniform_material_law"], P["drawing"]
    curve = LifeCurve.line(u["strength"] * f["ultimate"], 0.5, 1.0 / u["exponent"], (1e3, 1e9), mean="goodman", ultimate=f["ultimate"], source="estimated")
    cells = t.mesh.region("joint/angle")
    X = t.mesh.points[t.mesh.cells[cells]].mean(axis=1)
    far = X[:, 2] > D["angle"]["foot_t"] / 2
    for p in (-D["bolt"]["y"], D["bolt"]["y"]):
        far &= np.hypot(X[:, 0] - D["bolt"]["x"], X[:, 1] - p) > D["bolt"]["head"] / 2 + 1.5 * S["rim"]
    at = t.mesh.cells[cells[far]]
    nodes, both = np.unique(at), []
    for q in ("tighten", last):
        full, count = np.zeros((t.mesh.n_nodes, 6)), np.zeros(t.mesh.n_nodes)
        np.add.at(full, at.ravel(), recover_stress(s, q).cells[cells[far]].reshape(-1, 6))
        np.add.at(count, at.ravel(), 1.0)
        both.append(full[nodes] / count[nodes][:, None])
    stress = np.stack(both)
    return part_life(stress, LoadProgramme(("tight", "pulled"), ((1.0, np.eye(2)),)), curve), stress, t.mesh.points[nodes]


def run(d: CadDemonstrator) -> None:
    P, S, D = d.part, d.size, d.part["drawing"]
    d.put("preload", P["preload"], "N", by="given")
    with d.stage("assembly, drawn by FreeCAD"):
        by_freecad("d3_draw.py", d.folder, DEMO_SIZES=json.dumps(D))
        d.file(d.folder / "joint.FCStd")
        a = read_cad(d.file(d.folder / "joint.step"))
        mass, seam = by_hand(D, P)
        d.put("mass", a.mass({"base": P["aluminium"]["rho"], "angle": P["steel"]["rho"], "bolt": P["steel"]["rho"]}).mass * 1e6, "g")
        d.put("mass by hand", mass * 1e6, "g", by=CLOSED)
        d.put("instances", len(a.instances))
    with d.stage("faces that touch, and bolts"):
        found = contact_candidates(a, within=0.6)
        pins = pin_candidates(a, found)
        touch = named(found)
        d.put("planes that touch", sum(c.kind == "plane on plane" for c in found))
        d.put("bolts", sum(len(p.head) == 2 and len(p.holes) == 2 for p in pins))
        d.put("seam", touch["seam"].area, "mm2")
        d.put("seam by hand", seam, "mm2", by=CLOSED)
        d.kept["candidates"] = [str(c) for c in found]
    combos = {f"pull {v:g}": {"tighten": 1.0, "pull": v} for v in P["shares"]}
    last, height = f"pull {P['shares'][-1]:g}", D["angle"]["height"]
    with d.stage("tightened and pulled"):
        sizes = {k: S[k] for k in ("base", "angle", "bolt", "rim", "corner")}
        t = model_of(P, a, found, pins, sizes)
        s = t.model.solve().combined(combos)
        one = next(iter(t.bolts))
        d.put("cells", t.mesh.n_cells)
        d.put("conditions of contact", s.info["contact conditions"])
        d.kept["left out"] = list(t.notes)
        states = ["tighten", *combos]
        d.put("tension tightened", s.bolt(one, "tighten")["tension"], "N")
        d.put("balance error", max(max(q["force error"], q["moment error"]) for q in map(s.balance, states)))
        d.put("deepest", max(-float(c.gap.min()) / float(np.abs(s.displacement(q)).max()) for q in states for c in s.touch[q].values()))
        d.put("force between the plates", float(s.touch["tighten"]["seam"].press.sum()), "N")
        d.put("both preloads", 2 * P["preload"], "N", by=CLOSED)
        d.put("moment left over", max(moment_left(t, s, q, P, height) for q in states))
        for q in combos:
            b = s.bolt(one, q)
            d.put(f"tension at {q}", b["tension"], "N")
            d.put(f"bending of the shank at {q}", b["bending"], "N mm")
            d.put(f"plates touch at {q}", s.touch[q]["seam"].closed)
        d.put("tension pulled", s.bolt(one, last)["tension"], "N")
        d.put("rise of the tension", d["tension pulled"] - d["tension tightened"], "N")
        d.put("largest pressure of the seam, tightened", s.touch["tighten"]["seam"].pressure.max(), "MPa")
        d.put("displacement of the upper end", float(np.abs(s.displacement(last)[:, 0]).max()), "mm")
    with d.stage("coarser"):
        q = model_of(P, a, found, pins, {k: v * S["coarser"] for k, v in sizes.items()})
        r = q.model.solve().combined({last: combos[last]})
        d.put("cells, coarser", q.mesh.n_cells)
        d.put("rise coarser", r.bolt(one, last)["tension"] - r.bolt(one, "tighten")["tension"], "N")
        d.put("amplitude that counts, coarser", angle_life(q, r, last, P, S)[0].cycles[0].equivalent, "MPa")
    with d.stage("tightened by feel"):
        w = model_of({**P, "preload": P["loose"]}, a, found, pins, {k: v * S["coarser"] for k, v in sizes.items()})
        w_ = w.model.solve().combined({last: combos[last]})
        d.put("rise of the tension, loose", w_.bolt(one, last)["tension"] - P["loose"], "N")
        d.put("plates touch, loose", w_.touch[last]["seam"].closed)
    with d.stage("CalculiX"):
        if not S["calculix"]:
            raise NotInstalled("not asked for in the reduced size")
        c = beside(d, t, s, P, last)
        d.put("calculix displacement", max(c["off"]), by=OTHER)
        d.put("tension tightened in CalculiX", c["tension"][0][0], "N", by=OTHER)
        d.put("tension pulled in CalculiX", c["tension"][1][0], "N", by=OTHER)
    with d.stage("fatigue"):
        f = P["fatigue"]
        life, both, places = angle_life(t, s, last, P, S)
        d.put("life of the angle", life.life, "cycles")
        d.put("damage of the angle", float(life.damage[1]))
        d.kept["place in the angle"] = places[life.place].tolist()
        T = [np.array([[v[0], v[5], v[4]], [v[5], v[1], v[3]], [v[4], v[3], v[2]]]) for v in both[:, life.place]]             # xx, yy, zz, yz, xz, xy
        w, Q = np.linalg.eigh(T[1] - T[0])
        n = Q[:, np.abs(w).argmax()]
        a_, b_ = (float(n @ v @ n) for v in T)
        amp, mean = abs(b_ - a_) / 2, (a_ + b_) / 2
        d.put("amplitude in the angle", amp, "MPa")
        d.put("mean stress in the angle", mean, "MPa")
        d.put("amplitude that counts", life.cycles[0].equivalent, "MPa")
        d.put("amplitude by hand", amp / (1 - max(mean, 0.0) / f["ultimate"]), "MPa", by=CLOSED)
        b = f["bolt"]

        def thread(q: Any) -> float:
            """Stress range of the thread between tightened and pulled."""
            low, high = q.bolt(one, "tighten"), q.bolt(one, last)
            return float(abs(high["tension"] - low["tension"]) / b["area"]
                         + abs(high["bending"] - low["bending"]) * 32 / (math.pi * b["minor"] ** 3))
        rise = d.put("stress range in the thread", thread(s), "MPa")
        d.put("life of the bolt", 2e6 * (b["detail"] / rise) ** 3, "cycles")
        loose = d.put("stress range in the thread, loose", thread(w_), "MPa")
        d.put("life of the bolt, loose", 2e6 * (b["detail"] / loose) ** 3, "cycles")
        d.put("range loose over tight", loose / rise)


if __name__ == "__main__":
    main("d3_bolted_assembly", run)
