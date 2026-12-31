"""R6: the error of an assembly from the errors of its parts, each calculated alone.

    python examples/geometry_program/research/error_of_a_frame.py docs/geometry_program/research_r6.json 10
    python examples/geometry_program/research/error_of_a_frame.py docs/geometry_program/research_r6_second.json 10 10   # from frame 10 on

Frames by lot: two or three members with sections of thin walls, a solid block at every corner, each member along another
axis. One end is held; of every second frame the last block is held as well, and the load acts on the first block.
Truth: solids throughout, T10. Cheap: the blocks solid, the members beams (``workflow.mixed``).

A part alone: a member held at one cut and loaded at the other by the section forces that it has in the cheap model,
once as a solid and once as a beam; e is the work of the beam over that of the solid less one. The error of the frame is
predicted as the sum s of e over the members, each weighted with its share of the elastic energy in the cheap model: for
the work of three loads s itself, for the squares of two natural frequencies 1/(1 + s) - 1, since they go with the
stiffness. The assembly is never calculated with solids for this.

Hypothesis H1 (as it stands in the registry): this sum and the true error are within a factor of two. Answers whose true
error is below 1 percent are left out, since the solids are not known better. Falsified if more than one in twenty of
the others lies outside. Set down before frame 0 was calculated; frame 108 was looked at while this was written.

Hypothesis H2, set down after frames 0 to 9 and before frames 10 to 19: H1 fails because it takes the shares of the cheap
model, where a member that is much too soft has taken nearly all of the energy. The section forces are what the cheap
model knows; under given forces the flexibilities add up. With q the sum of share times e/(1 + e), which is the part of
the flexibility that the beams have made up, the error of the works is q/(1 - q) and that of the squares of the
frequencies -q. Measured and falsified in the same way.

Hypothesis H3, set down before frames 11 to 19 (frame 10 had been calculated for H1 and H2; none of its errors reaches 1
percent, so that it does not count): in frames 1 and 3 a member moves by itself between two blocks that stand. The section
forces at its ends are opposite there and their mean is nothing. For a frequency the member alone has to be loaded by the
force at its end and by its own inertia, as they are in the cheap model; otherwise as H2."""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests" / "toporlogy"), str(ROOT / "examples" / "geometry_program")]
KINDS = ("channel", "box", "I section", "angle", "zed", "bar")
CELL, WAY = 4.0, 3.0
"""Edge of the solid cells and distance of a cut from its block, mm."""


class Small:
    """The sections of ``idealizations.section``, smaller and with thicker walls, so that the solids stay affordable."""

    def __init__(self, rng: np.random.Generator) -> None:
        self.rng = rng

    def uniform(self, a: float, b: float) -> float:
        return float(self.rng.uniform(*{(1.5, 4.0): (2.5, 4.0), (20, 60): (20, 36), (6, 14): (8, 14)}[a, b]))


def frame(number: int) -> dict[str, Any]:
    """Shape, places and what is held, by lot."""
    from _cad_templates import box, cut, joined, prism
    from idealizations import section

    from toporlogy.cad.kernel import occ
    K, rng = occ(), np.random.default_rng([6, number])
    n, both = int(rng.integers(2, 4)), bool(number % 2)
    ways = [0, *(int(k) for k in rng.permutation([1, 2]))][:n]
    kinds = [str(k) for k in rng.choice(KINDS, n)]
    loops = [section(k, Small(rng)) for k in kinds]
    size = [float(np.ptp(np.array(p[0]), axis=0).max()) for p, _ in loops]
    s = 1.25 * max(size)
    at, bodies, members, blocks, planes = np.zeros(3), [], [], [], []
    for i, (d, (p, t)) in enumerate(zip(ways, loops, strict=True)):
        L = size[i] * float(rng.uniform(3.0, 12.0))
        e, one, two = np.eye(3)[d], np.eye(3)[(d + 1) % 3], np.eye(3)[(d + 2) % 3]
        mid = 0.5 * (np.array(p[0]).max(axis=0) + np.array(p[0]).min(axis=0))
        body = [prism(K, [at + (x - mid[0]) * one + (y - mid[1]) * two for x, y in q], L * e) for q in p]
        bodies.append(cut(K, body[0], *body[1:]) if len(body) > 1 else body[0])
        members.append({"kind": kinds[i], "length": L, "size": size[i], "thickness": t, "from": at.tolist(), "to": (at + L * e).tolist()})
        planes += [(at + WAY * e, e)] if i else []
        planes.append((at + (L - WAY) * e, e))
        c = at + (L + s / 2) * e
        blocks.append(c)
        bodies.append(box(K, c - s / 2, c + s / 2))
        if i + 1 < n:
            at = c + s / 2 * np.eye(3)[ways[i + 1]]
    return {"shape": joined(K, *bodies), "members": members, "blocks": blocks, "block": s, "planes": planes, "both": both, "last": ways[-1]}


def named_part(f: dict[str, Any]) -> Any:
    from _cad_templates import flat, named

    from toporlogy.cad.model import cad_part
    d, s = f["last"], f["block"]
    first, end = f["blocks"][0], f["blocks"][-1]
    side = next(k for k in (1, 2) if k != (d if len(f["members"]) == 2 else -1))                       # a free side of the first block
    lo = -np.eye(3)[side] * s / 2
    rules = {"root": flat(0, 0.0), "tip": lambda q: flat(d, end[d] + s / 2)(q) and np.linalg.norm(q.centre - end) < s}
    if f["both"]:
        rules["load"] = lambda q: flat(side, (first + lo)[side])(q) and np.linalg.norm(q.centre - first) < s
    return named(cad_part(f["shape"], "frame"), rules)


def solids_of(part: Any, f: dict[str, Any]) -> Any:
    """T10 cells of ``CELL``; a block of more than 60 mm gets larger ones away from the members. Two frames of the second
    sample (11 and 14, blocks of 84 mm) did not fit into 8 GB otherwise."""
    from toporlogy.workflow.meshing import SizeRule, mesh_part
    if f["block"] <= 60.0:
        return mesh_part(part, CELL).mesh
    own = tuple(q.id for q in part.faces if not any(np.abs(q.centre - b).max() <= f["block"] / 2 + 1e-6 for b in f["blocks"]))
    return mesh_part(part, f["block"] / 10, plan=(SizeRule(own, CELL, "members"),)).mesh


def alone(piece: Any, a: int, b: int, w: np.ndarray, X: np.ndarray, motions: list[tuple[np.ndarray, np.ndarray, float]], steel: Any
          ) -> tuple[np.ndarray, np.ndarray]:
    """A solid member that is held at the face ``a``. First the work of end forces ``w`` (cases, 6) at the face ``b``; then
    that of end forces together with the inertia of a motion (nodes of the beam, 6) with the square of its frequency."""
    from toporlogy.fem.mesh.linear import Factorization
    from toporlogy.fem.mesh.model import ElasticModel
    from toporlogy.workflow.meshing import mesh_part
    m = ElasticModel(mesh_part(piece, CELL).mesh, steel)
    m.fix(f"face {a}")
    m.remote("end", f"face {b}", at=X[-1], rigid=True)
    K, M, red = m.stiffness(), m.mass(), m.reduce(["load"])
    x, first, n = m.mesh.points, m.points["end"].first, len(w)
    F = np.zeros((K.shape[0], n + len(motions)))
    F[first:first + 6, :n] = w.T
    t = (X[-1] - X[0]) / np.linalg.norm(X[-1] - X[0])
    s, at = (x - X[0]) @ t, (X - X[0]) @ t
    for k, (end, u, w2) in enumerate(motions):
        v = np.column_stack([np.interp(s, at, c) for c in u.T])
        moved = v[:, :3] + np.cross(v[:, 3:], x - X[0] - s[:, None] * t)
        F[:, n + k] = w2 * (M[:, :x.size] @ moved.ravel())
        F[first:first + 6, n + k] += end
    z = Factorization(red.reduce_matrix(K).tocsr(), "spd").solve(red.reduce_load(K, F))
    work = np.einsum("ij,ij->j", F, red.expand(z))
    return work[:n], work[n:]


def one(number: int) -> dict[str, Any]:
    from idealizations import STEEL

    from toporlogy.cad.pieces import cut_into_pieces
    from toporlogy.fem.mesh.model import ElasticModel
    from toporlogy.workflow.mixed import MixedPart
    f = frame(number)
    part = named_part(f)
    load = "load" if f["both"] else "tip"
    held = ("root", "tip") if f["both"] else ("root",)
    clock = time.time()
    solid = ElasticModel(solids_of(part, f), STEEL)
    face = {q.name: q.id for q in part.faces if q.name}
    for h in held:
        solid.fix(f"face {face[h]}")
    for k, e in enumerate(np.eye(3)):
        solid.force(f"face {face[load]}", 100.0 * e, case=str(k))
    # iterations come to no end on walls as thin as these; the usual shift lies far above the lowest squares of a slender frame
    hz = np.sort(np.asarray(solid.modes(2, shift=1e3, method="direct")[0]))[:2]
    s = solid.solve("direct")
    truth = np.array([float(s.F[:, s._c(str(k))] @ s.U[:, s._c(str(k))]) for k in range(3)])
    seconds, unknowns = {"solids": time.time() - clock}, {"solids": int(solid.n)}
    solid.forget()

    clock = time.time()
    cut = cut_into_pieces(part, f["planes"])
    middle = [0.5 * (np.array(m["from"]) + np.array(m["to"])) for m in f["members"]]
    which: list[int | None] = []
    for p in cut.pieces:
        c = np.mean(p.box, axis=0)
        near = [float(np.linalg.norm(c - q)) for q in [*middle, *f["blocks"]]]
        k = int(np.argmin(near))
        which.append(k if k < len(middle) else None)
    assert sorted(k for k in which if k is not None) == list(range(len(middle)))
    m = MixedPart(cut, STEEL, ["solid" if k is None else "beam" for k in which], [(CELL + 1 if f["block"] <= 60.0 else f["block"] / 10) if k is None else f["members"][k]["length"] / 8 for k in which])
    m.fix(*held)
    for k, e in enumerate(np.eye(3)):
        m.push(load, 100.0 * e, str(k))
    base = m.solve()
    cheap = np.array([float(base.F[:, base.cases.index(str(k))] @ base.U[:, base.cases.index(str(k))]) for k in range(3)])
    fz, shapes = m.modes(2)
    seconds["cheap"], unknowns["cheap"] = time.time() - clock, m.unknowns
    U = np.column_stack([*(base.U[:, base.cases.index(str(k))] for k in range(3)), shapes[:, 0], shapes[:, 1]])
    M = m.structure.mass()
    K = m.structure.stiffness()
    whole = np.array([*(2 * cheap[k] / 2 for k in range(3)), *(float(shapes[:, k] @ (K @ shapes[:, k])) for k in range(2))])
    clock, share, wrong, within = time.time(), np.zeros((len(middle), 5)), np.zeros((len(middle), 5)), np.zeros((len(middle), 2))
    for i, k in enumerate(which):
        if k is None:
            continue
        beam, first = m.models[i], m.structure.first[f"piece {i + 1}"]
        own = slice(first, first + beam.frame.unknowns()[0].first + 6 * len(beam.frame.X))
        u, Kb, Mb = U[own], beam.frame.stiffness(), beam.frame.mass()
        share[k] = np.einsum("ij,ij->j", u, Kb @ u) / whole
        w2 = np.array([0.0, 0.0, 0.0, *(2 * np.pi * np.asarray(fz[:2])) ** 2])
        r = Kb @ u - (Mb @ u) * w2                                                      # what the joints do to the member
        X, e = beam.frame.X, 6 * beam.end
        near, far = r[:6].T, r[e:e + 6].T
        carried = np.column_stack([-near[:, :3], -near[:, 3:] - np.cross(X[0] - X[-1], near[:, :3])])
        load6 = 0.5 * (far + carried)                                                   # equal but for the inertia of the member
        a, b = beam.axis.caps
        rigid, moving = alone(cut.pieces[i], a, b, load6, X, [(far[q], u[:, q].reshape(-1, 6), w2[q]) for q in (3, 4)], STEEL)
        free = np.arange(6, Kb.shape[0])                                               # the same as a beam
        F = np.zeros((Kb.shape[0], 7))
        F[e:e + 6] = np.column_stack([load6.T, far[3:].T])
        F[:, 5:] += (Mb @ u[:, 3:]) * w2[3:]
        soft = np.einsum("ij,ij->j", F[free], splu(Kb[free][:, free].tocsc()).solve(F[free]))
        wrong[k], within[k] = soft[:5] / rigid - 1.0, soft[5:] / moving - 1.0
    seconds["parts alone"] = time.time() - clock
    del M
    said = (share * wrong).sum(axis=0)
    said[3:] = 1.0 / (1.0 + said[3:]) - 1.0
    q = (share * wrong / (1.0 + wrong)).sum(axis=0)
    forces = np.array([*(q[:3] / (1.0 - q[:3])), *(-q[3:])])
    inertia = np.array([*forces[:3], *(-(share[:, 3:] * within / (1.0 + within)).sum(axis=0))])
    real = np.array([*(cheap / truth - 1.0), *((np.asarray(fz[:2]) / hz) ** 2 - 1.0)])
    return {"number": number, "both ends": f["both"], "members": [{q: v for q, v in x.items() if q not in ("from", "to")} for x in f["members"]],
            "answers": ["work x", "work y", "work z", "f1 squared", "f2 squared"], "true error": real.tolist(), "predicted": said.tolist(), "predicted from the forces": forces.tolist(),
            "predicted with their inertia": inertia.tolist(), "error alone with inertia": within.tolist(),
            "share": share.tolist(), "error alone": wrong.tolist(), "hertz": hz.tolist(), "seconds": {k: round(v, 1) for k, v in seconds.items()}, "unknowns": unknowns}


def judge(rows: list[dict[str, Any]], by: str) -> dict[str, Any]:
    e, p = (np.concatenate([r[k] for r in rows]) for k in ("true error", by))
    slim = np.concatenate([[min(m["length"] / m["size"] for m in r["members"])] * 5 for r in rows])
    big = np.abs(e) >= 0.01
    q = p[big] / e[big]
    out = {"answers": len(e), "with an error of 1 percent or more": int(big.sum()), "outside of a factor of two": int(((q < 0.5) | (q > 2.0)).sum()),
           "quotient": np.quantile(q, [0, 0.1, 0.5, 0.9, 1]).tolist(), "left after the prediction is taken off": {"largest": float(np.abs(e - p).max()), "median": float(np.median(np.abs(e - p)))},
           "true error": {"largest": float(np.abs(e).max()), "median": float(np.median(np.abs(e)))}}
    for limit in (0.02, 0.05, 0.1):
        may = np.abs(e) <= limit
        out[f"beams for {100 * limit:g} percent"] = {"may be": int(may.sum()), "wrong by the prediction": int(((np.abs(p) <= limit) != may).sum()),
                                                      "wrong by a slenderness of 10": int(((slim >= 10) != may).sum()), "wrong by a slenderness of 5": int(((slim >= 5) != may).sum())}
    return out


if __name__ == "__main__":
    if sys.argv[1] == "--one":
        print("@@" + json.dumps(one(int(sys.argv[2]))))
        sys.exit()
    target = Path(sys.argv[1])
    rows = json.loads(target.read_text(encoding="utf-8"))["rows"] if target.is_file() else []                # a run that was stopped goes on
    start = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    asked = list(range(start, start + int(sys.argv[2])))
    now = [int(v) for v in sys.argv[4].split(",")] if len(sys.argv) > 4 else asked                           # some of them only, in this order
    for i in [k for k in now if k not in {r["number"] for r in rows}]:
        r = subprocess.run([sys.executable, __file__, "--one", str(i)], capture_output=True, text=True, timeout=6000)
        line = next((x for x in r.stdout.splitlines() if x.startswith("@@")), None)
        if line is None:
            raise SystemExit(f"frame {i} ended with {r.returncode}: {r.stderr[-1500:]}")
        rows = sorted([*rows, json.loads(line[2:])], key=lambda r: r["number"])
        target.write_text(json.dumps({"what": __doc__.splitlines()[0], "rows": rows}, indent=1) + "\n", encoding="utf-8")
        q = next(r for r in rows if r["number"] == i)
        print(i, [round(100 * v, 1) for v in q["true error"]], [round(100 * v, 1) for v in q["predicted"]], q["seconds"], flush=True)
    if [r["number"] for r in rows] != asked:
        raise SystemExit(f"frames {sorted(set(asked) - {r['number'] for r in rows})} are still to be calculated")
    result = {"what": __doc__.splitlines()[0], "by the shares of the cheap model (H1)": judge(rows, "predicted"),
              "from the forces of the cheap model (H2)": judge(rows, "predicted from the forces"),
              "from its forces and the inertia of the members (H3)": judge(rows, "predicted with their inertia"), "rows": rows}
    target.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "rows"}, indent=1))
