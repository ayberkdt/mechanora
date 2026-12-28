"""Demonstrator E: two round plates on one bolt. It is tightened, pulled apart at the rims until the plates part, let
go, and the upper plate is pushed aside until everything slides and the shank touches the holes.

    python examples/demonstrators/e_bolted_connection.py --reduced

Numbers and targets: ``e_bolted_connection.yaml``. How the stages work: ``common.py``.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from common import CLOSED, OTHER, Demonstrator, NotInstalled, main

from toporlogy.configuration.analysis import read_analysis
from toporlogy.core.bolted_joint import frustum_stiffness
from toporlogy.execution.analyse import run_analysis
from toporlogy.execution.calculix import NotAvailable, read_tables, run_calculix
from toporlogy.fem.mesh.files import side_numbers
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel


def joint(P: dict[str, Any], size: float, around: int = 0, friction: float | None = None,
          aside: tuple[float, ...] = ()) -> dict[str, Any]:
    """The file of the analysis: a body of revolution, or with ``around`` cells on the half circle one half in space,
    whose upper plate is moved ``aside`` by so many mm."""
    r, h, c, t = P["shank"], P["hole"], P["head"], P["plates"]["thickness"]
    R, k, mu = c["radius"], c["height"], P["friction"] if friction is None else friction

    def turned(points: list[list[float]], names: list[str], **more: Any) -> dict[str, Any]:
        kind: dict[str, Any] = {"type": "revolved", "n": around, "angle": 180} if around else {"type": "drawing"}
        return {**kind, "outline": {"type": "polygon", "points": points, "names": names}, **more}

    def plate(z: float, names: list[str]) -> dict[str, Any]:
        return turned([[h, z], [P["plates"]["radius"], z], [P["plates"]["radius"], z + t], [h, z + t]], names)

    def faces(name: str, one: str, other: str, **more: Any) -> dict[str, Any]:
        return {"type": "contact", "name": name, "from": one, "to": other, **more}
    F = P["preload"] * (0.5 if around else 1.0)
    out: dict[str, Any] = {
        "name": "joint", "units": {"length": "mm", "force": "N"}, "mesh": {"size": size}, "material": P["steel"],
        "parts": {"bolt": turned([[0, -k], [R, -k], [R, 0], [r, 0], [r, 2 * t], [R, 2 * t], [R, 2 * t + k],
                                  [0, 2 * t + k]], ["tail", "low", "nut", "shank", "head", "high", "top", "axis"],
                                 lines={"middle": [[0, t], [r, t]]}),
                  "under": plate(0, ["out", "rim", "joint", "hole"]),
                  "over": plate(t, ["joint", "rim", "out", "hole"])},
        "supports": [{"type": "fixed", "where": "under.rim", "components": "y"}],
        "connections": [faces("plates", "over.joint", "under.joint", friction=mu),
                        faces("head", "bolt.head", "over.out", friction=mu),
                        faces("nut", "bolt.nut", "under.out", friction=mu),
                        {"type": "bolt", "name": "screw", "cut": "bolt.middle", "force": F, "case": "tighten"}]}
    if around:
        out["supports"] = [{"type": "fixed", "where": "under.rim"}, *(
            {"type": "fixed", "where": f"{p}.{s}", "components": "y"} for p in ("bolt", "under", "over")
            for s in ("start", "end"))]
        out["connections"] += [faces(f"shank {p}", "bolt.shank", f"{p}.hole", within=2.5 * (h - r))
                               for p in ("over", "under")]
        out["loads"] = {"aside": [{"type": "displacement", "where": "over.rim", "components": "x", "value": [1.0],
                                   "name": "push"}]}
        out["combinations"] = {f"aside {v:g}": {"tighten": 1, "aside": v} for v in aside}
    else:
        out["plane"] = "axisymmetric"
        pull = [{"type": "force", "where": "over.rim", "force": [0, F]}]
        last = P["pulls"][-1]
        out["loads"] = {"pull": pull, "let go": [{**pull[0], "force": [0, -F]}]}
        out["combinations"] = {f"pull {v:g}": {"tighten": 1, "pull": v} for v in P["pulls"]} | {
            "back": {"tighten": 1, "pull": last, "let go": last}}
    return out


def calculated(spec: dict[str, Any]) -> Any:
    return run_analysis(read_analysis(spec), lambda s: None).solution


def by_springs(P: dict[str, Any]) -> float:
    """N/mm that the tightening feels: shank with 0.4 diameters of each end, and two cones of 30 degrees, in series."""
    d, t, E = 2 * P["shank"], P["plates"]["thickness"], P["steel"]["E"]
    bolt = E * math.pi * d ** 2 / 4 / (2 * t + 0.8 * d)
    return 1.0 / (1.0 / bolt + 2.0 / frustum_stiffness(E, 2 * P["hole"], 2 * P["head"]["radius"], t, 30.0))


def in_calculix(s: Any, P: dict[str, Any], share: float, d: Demonstrator, mu: float) -> tuple[list[float], list[float]]:
    """(largest difference of the displacements over the largest, tension of the bolt), each tightened, pulled, pulled
    until the plates part and let go, on the same mesh. The cut of the shank is closed by the shortening that ours has,
    which then stays, and the rims are pulled. With friction the program (version 2.21) stops with its contact between
    surfaces and gets through with the older one of nodes on surfaces; without friction the better one is taken."""
    m = s.model
    names = {"plates": ("over.joint", "under.joint"), "head": ("bolt.head", "over.out"),
             "nut": ("bolt.nut", "under.out")}
    bare = Mesh(m.mesh.points, m.mesh.cells, m.mesh.element, np.zeros(m.mesh.n_cells, np.int64),
                dict(m.mesh.facet_sets), {}, {})
    plain = ElasticModel(bare, Elastic(P["steel"]["E"], P["steel"]["nu"]), plane="axisymmetric").fix("under.rim", "y")
    area = 2 * math.pi * P["plates"]["radius"] * P["plates"]["thickness"]
    plain.traction("over.rim", [0.0, share * P["preload"] / area], case="load")
    new, side, X = m.mesh.n_nodes + 1, side_numbers(m.mesh), m.mesh.points
    a, b = m.nodes("screw_a"), m.nodes("screw_b")
    b = b[np.argmin(np.abs(X[a][:, None, 0] - X[b][None, :, 0]), axis=1)]
    up = 1.0 if s.displacement("tighten")[a, 1].mean() > s.displacement("tighten")[b, 1].mean() else -1.0
    cards = [f"*NODE, NSET=EXTRA\n{new}, 0., 0."]
    for i, j in zip(a + 1, b + 1, strict=True):
        cards.append(f"*EQUATION\n3\n{i}, 2, 1., {j}, 2, -1., {new}, 1, {-up}")
        if X[i - 1, 0] > 1e-9:
            cards.append(f"*EQUATION\n2\n{i}, 1, 1., {j}, 1, -1.")
    for k, (one, other) in names.items():
        for w, f in (("S", m.facets(one)), ("M", m.facets(other))):
            cards.append(f"*SURFACE, NAME={w}{k}\n" + "\n".join(f"{c + 1}, S{side[q]}" for c, q in f.tolist()))
        rubs = f"*FRICTION\n{mu}, 1.e5\n*CONTACT PAIR, INTERACTION=I{k}, TYPE=NODE TO SURFACE"
        cards.append(f"*SURFACE INTERACTION, NAME=I{k}\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n1.e7, 0.\n"
                     + (rubs if mu else f"*CONTACT PAIR, INTERACTION=I{k}, TYPE=SURFACE TO SURFACE") + f"\nS{k}, M{k}")
    short = abs(s.bolt("screw", "tighten")["shortening"])
    told = "*NODE PRINT, NSET=NALL\nU, RF\n"

    def edit(text: str) -> str:
        head, step = text.split("*STEP\n*STATIC\n", 1)
        load = [q.split(", ") for q in step.split("*NODE PRINT", 1)[0].splitlines() if q[:1].isdigit()]
        begin = "*STEP, INC=1000\n*STATIC\n0.05, 1.\n"
        steps = [f"*BOUNDARY\n{new}, 1, 1, {short:.12e}\n", *("*CLOAD\n" + "".join(
            f"{n}, {c}, {float(v) * f:.12e}\n" for n, c, v in load) for f in (1.0, P["pulls"][-1] / share, 0.0))]
        return head + "\n".join(cards) + "\n" + "".join(f"{begin}{q}{told}*END STEP\n" for q in steps[:-1]) \
            + f"{begin}{steps[-1]}{told}*EL PRINT, ELSET=EVERY\nS\n*END STEP\n"
    where = d.folder / ("calculix" if mu else "calculix_without_friction")
    try:
        run_calculix(plain, where, edit=edit, timeout=1500.0)
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e
    text = (where / "job.dat").read_text().split("S T E P")
    parts = [read_tables(q) for q in text[1:]]
    off, tension = [], []
    for case, t in zip(("tighten", f"pull {share:g}", f"pull {P['pulls'][-1]:g}", "back"), parts, strict=True):
        got = {}
        for what in ("displacements", "forces"):
            q = next(v for k, v in t.items() if k.startswith(what))
            got[what] = np.zeros((new, 2))
            got[what][q[:, 0].astype(int) - 1] = q[:, 1:3]
        own = s.displacement(case)
        off.append(float(np.abs(own - got["displacements"][:new - 1]).max() / np.abs(own).max()))
        tension.append(180.0 * abs(float(got["forces"][a, 1].sum())))                       # its wedge has 2 degrees
    return off, tension


def run(d: Demonstrator) -> None:
    P, S, F = d.part, d.size, d.part["preload"]
    d.put("preload", F, "N", by="given")
    with d.stage("tightened, pulled, let go"):
        s = calculated(joint(P, S["size"]))
        d.put("cells", s.model.mesh.n_cells)
        d.put("tension tightened", s.bolt("screw", "tighten")["tension"], "N")
        d.put("shortening", abs(s.bolt("screw", "tighten")["shortening"]), "mm")
        states = ["tighten", *(f"pull {v:g}" for v in P["pulls"]), "back"]
        d.put("balance error", max(max(q["force error"], q["moment error"]) for q in map(s.balance, states)))
        deep = across = 0.0
        for c in states:
            size = float(np.abs(s.displacement(c)).max())
            for t in s.touch[c].values():
                deep = max(deep, -float(t.gap.min()) / size)
                across = max(across, float(np.abs(t.press * t.gap).max()) / (float(t.press.max()) * size + 1e-300))
        d.put("deepest", deep)
        d.put("force across a gap", across)
        d.put("stiffness", F / d["shortening"], "N/mm")
        d.put("stiffness by hand", by_springs(P), "N/mm", by=CLOSED)
        for v in P["pulls"]:
            d.put(f"tension at {v:g} of the preload", s.bolt("screw", f"pull {v:g}")["tension"], "N")
            d.put(f"plates touch at {v:g} of the preload", s.touch[f"pull {v:g}"]["plates"].closed)
        low, last = P["pulls"][0], P["pulls"][-1]
        d.put("tension apart", s.bolt("screw", f"pull {last:g}")["tension"], "N")
        d.put("pull apart", last * F, "N", by=CLOSED)
        d.put("tension let go", s.bolt("screw", "back")["tension"], "N")
        d.put("largest pressure under the head", s.touch["tighten"]["head"].pressure.max(), "MPa")
        d.put("share felt", (d[f"tension at {low:g} of the preload"] - F) / (low * F))
    with d.stage("coarser"):
        q = calculated(joint(P, S["coarser"]))
        d.put("share felt coarser", (q.bolt("screw", f"pull {low:g}")["tension"] - F) / (low * F))
    with d.stage("another program"):
        share = P["pulls"][1]
        d.put("tension pulled", s.bolt("screw", f"pull {share:g}")["tension"], "N")
        off, tension = in_calculix(s, P, share, d, P["friction"])
        d.put("calculix displacement", max(off[:2]), by=OTHER)
        d.put("tension tightened in CalculiX", tension[0], "N", by=OTHER)
        d.put("tension pulled in CalculiX", tension[1], "N", by=OTHER)
        d.put("tension let go in CalculiX", tension[3], "N", by=OTHER)
    with d.stage("without friction"):
        q = calculated(joint(P, S["size"], friction=0.0))
        d.put("tension let go without friction", q.bolt("screw", "back")["tension"], "N")
        d.put("calculix displacement without friction", max(in_calculix(q, P, share, d, 0.0)[0]), by=OTHER)
    with d.stage("pushed aside"):
        aside = tuple(S["aside"])
        lap = calculated(joint(P, S["lap"], S["around"], aside=aside))
        d.put("cells in space", lap.model.mesh.n_cells)
        d.put("shortening in space", abs(lap.bolt("screw", "tighten")["shortening"]), "mm")
        same = calculated(joint(P, S["lap"]))
        d.put("shortening, body of revolution on such cells", abs(same.bolt("screw", "tighten")["shortening"]), "mm")
        left = 0.0
        for v in aside:                                                        # twice, for the half that is not there
            c = f"aside {v:g}"
            t, b = lap.touch[c], lap.bolt("screw", c)
            pushed = d.put(f"side force at {v:g} mm", 2 * abs(lap.reaction("push", c)[0][0]), "N")
            d.put(f"tension at {v:g} mm", 2 * b["tension"], "N")
            d.put(f"shank on the hole at {v:g} mm", 2 * abs(float(t["shank over"].force[0])), "N")
            on = lap.reaction("push", c)[0][0] + float((t["plates"].force - t["head"].force - t["shank over"].force)[0])
            left = max(left, 2 * abs(on) / pushed)
        d.put("side force left over", left)
        d.put("side force sliding", d["side force at 0.2 mm"], "N")
        d.put("side force sliding by hand", 2 * P["friction"] * F, "N", by=CLOSED)
    with d.stage("other friction"):
        for mu in S["frictions"]:
            q = calculated(joint(P, S["lap"], S["around"], friction=mu, aside=(0.2,)))
            d.put(f"side force at 0.2 mm with friction {mu:g}", 2 * abs(q.reaction("push", "aside 0.2")[0][0]), "N")


if __name__ == "__main__":
    main("e_bolted_connection", run)
