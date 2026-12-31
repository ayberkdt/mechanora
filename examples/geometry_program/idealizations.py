"""How far beams and shells are off, against solids (record GP_G6d).

    python examples/geometry_program/idealizations.py OUT.json SEED NUMBER [--both-ends]
    python examples/geometry_program/idealizations.py OUT.json SEED NUMBER --again      # beams and shells anew, solids kept
    python examples/geometry_program/idealizations.py OUT.json --fit                    # weights of the doubt

A part that failed (no memory, no time) is tried again when the command is given once more; the others stay. ``--again``
is for a change in the beams or shells: the solids do not know of it.

Parts are drawn by lot from ten families: bars, angles, channels, Z and I sections, hats, boxes, round tubes, plates
with ribs, conical tubes; with a seed from 1000 on from four others: T and cross sections, channels with lips, boxes of
two cells. One end is held, the other takes a force of 100 N along each axis; the work of the three loads and four
natural frequencies are compared. With ``--both-ends`` both ends are held and only the frequencies are compared: supports
that the weights of the doubt have never seen (research direction R1).

**The solids.** Parts with straight walls are sections in T6 cells that are pushed along the part to prisms with 15
nodes, and once more with a quarter more rows and prisms of 18 nodes. Tubes are solids of
revolution, each harmonic cos nθ of the displacement solved for itself on a section of 9-node cells (:func:`tube`):
curved walls one cell thick are much too stiff in the first modes across the tube, also in cells of the second degree
(T10: 8 % in one of the first parts). "change" is what the finer solution changed; the finer one counts."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh, splu

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import cad_part
from toporlogy.core.drawing import Outline, polygon
from toporlogy.fem.joined import JoinedStructure
from toporlogy.fem.mesh.blocks import BlockModel, swept
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.structure import static_solution
from toporlogy.workflow.idealize import Question, answer_by

STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
FAMILIES = ("bar", "angle", "channel", "zed", "I section", "hat", "box", "round tube", "ribbed plate", "conical tube")
OTHERS = ("tee", "cross", "lipped channel", "two cells")
"""Families for seeds from 1000 on: the weights of the doubt have never seen them."""


def section(kind: str, rng: Any) -> tuple[list[list[tuple[float, float]]], float]:
    """Loops of a section (the outer one first) and its thickness."""
    t = float(rng.uniform(1.5, 4.0))
    b, h = float(rng.uniform(20, 60)), float(rng.uniform(20, 60))
    if kind == "bar":
        t = float(rng.uniform(6, 14))
        return [[(0, 0), (t, 0), (t, b / 2), (0, b / 2)]], t
    if kind == "angle":
        return [[(0, 0), (b, 0), (b, t), (t, t), (t, h), (0, h)]], t
    if kind == "channel":
        return [[(0, 0), (b, 0), (b, t), (t, t), (t, h - t), (b, h - t), (b, h), (0, h)]], t
    if kind == "zed":
        return [[(0, 0), (b, 0), (b, t), (t, t), (t, h), (t - b, h), (t - b, h - t), (0, h - t)]], t
    if kind == "I section":
        m = b / 2
        return [[(0, 0), (b, 0), (b, t), (m + t / 2, t), (m + t / 2, h - t), (b, h - t), (b, h), (0, h), (0, h - t), (m - t / 2, h - t), (m - t / 2, t), (0, t)]], t
    if kind == "hat":
        f = 0.6 * b
        return [[(0, 0), (f, 0), (f, h - t), (f + b, h - t), (f + b, 0), (2 * f + b, 0), (2 * f + b, t), (f + b + t, t), (f + b + t, h), (f - t, h), (f - t, t), (0, t)]], t
    if kind == "tee":
        m = b / 2
        return [[(0, 0), (b, 0), (b, t), (m + t / 2, t), (m + t / 2, h), (m - t / 2, h), (m - t / 2, t), (0, t)]], t
    if kind == "cross":
        m, n = b / 2, h / 2
        return [[(m - t / 2, 0), (m + t / 2, 0), (m + t / 2, n - t / 2), (b, n - t / 2), (b, n + t / 2), (m + t / 2, n + t / 2), (m + t / 2, h), (m - t / 2, h),
                 (m - t / 2, n + t / 2), (0, n + t / 2), (0, n - t / 2), (m - t / 2, n - t / 2)]], t
    if kind == "lipped channel":
        c = 0.35 * h
        return [[(0, 0), (b, 0), (b, c), (b - t, c), (b - t, t), (t, t), (t, h - t), (b - t, h - t), (b - t, h - c), (b, h - c), (b, h), (0, h)]], t
    if kind == "two cells":
        m = 0.45 * b
        return [[(0, 0), (b, 0), (b, h), (0, h)], [(t, t), (m, t), (m, h - t), (t, h - t)], [(m + t, t), (b - t, t), (b - t, h - t), (m + t, h - t)]], t
    if kind == "box":
        return [[(0, 0), (b, 0), (b, h), (0, h)], [(t, t), (b - t, t), (b - t, h - t), (t, h - t)]], t
    n = int(rng.integers(1, 4))                                                                       # a plate with ribs
    w, r = 3.0 * b, float(rng.uniform(8, 30))
    at = [(k + 0.5) * w / n for k in range(n)]
    P = [(0.0, 0.0), (w, 0.0), (w, t)]
    for x in at[::-1]:
        P += [(x + t / 2, t), (x + t / 2, t + r), (x - t / 2, t + r), (x - t / 2, t)]
    return [[*P, (0.0, t)]], t


def drawn(K: Any, loops: list[list[tuple[float, float]]], L: float) -> Any:
    faces = []
    for p in loops:
        w = K.BRepBuilderAPI_MakePolygon()
        for x, y in p:
            w.Add(K.gp_Pnt(float(x), float(y), 0.0))
        w.Close()
        faces.append(w.Wire())
    f = K.BRepBuilderAPI_MakeFace(faces[0])
    for inner in faces[1:]:
        inner.Reverse()
        f.Add(inner)
    return K.BRepPrimAPI_MakePrism(f.Face(), K.gp_Vec(0.0, 0.0, L)).Shape()


def family(seed: int, number: int) -> str:
    names = OTHERS if seed >= 1000 else FAMILIES
    return names[number % len(names)]


def tube(R: float, R2: float, t: float, L: float, m: Elastic, across: int, along: int, modes: int = 4, both: bool = False) -> tuple[dict[str, float], int]:
    """A tube of outer radius R at the held end and R2 at the other, wall t (across the axis), as a solid of revolution:
    u_r, u_z ~ cos nθ and u_θ ~ sin nθ, Q9 in the section, the strains of cylindrical coordinates. Works of 100 N across
    ("x", "y": n = 1) and along ("z": n = 0), frequencies of n = 0 … 9, from n = 1 on twice each."""
    q = rectangle(across, along, 1.0, 1.0, "Q9")
    s, z = q.points.T
    X = np.column_stack([R - t + (R2 - R) * z + t * s, L * z])
    c, ref = q.cells, q.ref
    g = rule("quad", 5)
    N, dN = ref.shape(g.points), ref.grad(g.points)
    J = np.einsum("eni,qnj->eqij", X[c], dN)
    G = np.einsum("qnj,eqji->eqni", dN, np.linalg.inv(J))
    r = np.einsum("qn,en->eq", N, X[c][..., 0])
    w = np.linalg.det(J) * g.weights * r
    lam, mu = m.E * m.nu / (1 + m.nu) / (1 - 2 * m.nu), m.E / 2 / (1 + m.nu)
    D = np.diag([2 * mu] * 3 + [mu] * 3) + np.pad(np.full((3, 3), lam), (0, 3))
    dofs = (3 * c[:, :, None] + np.arange(3)).reshape(len(c), -1)
    n_all = 3 * q.n_nodes
    free = np.setdiff1d(np.arange(n_all), (3 * np.flatnonzero((z < 1e-9) | (both & (z > 1 - 1e-9)))[:, None] + np.arange(3)).ravel())
    rows, cols = np.repeat(dofs, 27, axis=1).ravel(), np.tile(dofs, (1, 27)).ravel()
    out: dict[str, float] = {}
    hz: list[float] = []
    for n in range(10):
        B = np.zeros((*r.shape, 6, 27))
        Nr = N[None] / r[..., None]
        B[..., 0, 0::3], B[..., 1, 1::3] = G[..., 0], G[..., 1]
        B[..., 2, 0::3], B[..., 2, 2::3] = Nr, n * Nr
        B[..., 3, 0::3], B[..., 3, 1::3] = G[..., 1], G[..., 0]
        B[..., 4, 0::3], B[..., 4, 2::3] = -n * Nr, G[..., 0] - Nr
        B[..., 5, 1::3], B[..., 5, 2::3] = -n * Nr, G[..., 1]
        turn = 2 * np.pi if n == 0 else np.pi
        Ke = turn * np.einsum("eqai,ab,eqbj,eq->eij", B, D, B, w, optimize=True)
        me = turn * m.rho * np.einsum("qi,qj,eq->eij", N, N, w)
        K = sp.csc_matrix((Ke.ravel(), (rows, cols)), (n_all, n_all))[free][:, free]
        M = sp.csc_matrix((np.einsum("eij,kl->eikjl", me, np.eye(3)).reshape(len(c), 27, 27).ravel(), (rows, cols)), (n_all, n_all))[free][:, free]
        lu = splu(K)
        k = min(modes + 2, 12)
        v = eigsh(K, k, M, sigma=0.0, which="LM", OPinv=LinearOperator(K.shape, lu.solve))[0]
        hz += np.repeat(np.sqrt(v) / 2 / np.pi, 1 if n == 0 else 2).tolist()
        if n < 2 and not both:                                        # 100 N spread over the ring at the end
            e = rule("line", 7)
            x = 0.5 * t * (e.points[:, 0] + 1) + R2 - t
            side = np.array([[u * (u - 1) / 2, (1 - u) * (1 + u), u * (u + 1) / 2] for u in e.points[:, 0]])
            f = np.zeros(n_all)
            top = np.flatnonzero(z > 1 - 1e-9)
            top = top[np.argsort(X[top, 0])]
            p = 100.0 / (np.pi * (R2 ** 2 - (R2 - t) ** 2))
            for i in range(across):
                a = X[top[2 * i], 0], X[top[2 * i + 2], 0]
                x = a[0] + (a[1] - a[0]) * 0.5 * (e.points[:, 0] + 1)
                load = turn * p * (side * (e.weights * 0.5 * (a[1] - a[0]) * x)[:, None]).sum(axis=0)
                at = 3 * top[2 * i:2 * i + 3]
                if n == 0:
                    f[at + 1] += load
                else:                                                  # e_x = cos θ e_r − sin θ e_θ
                    f[at] += load
                    f[at + 2] -= load
            work = float(f[free] @ lu.solve(f[free]))
            out |= {"z": work} if n == 0 else {"x": work, "y": work}
    out |= {f"f{i + 1}": v for i, v in enumerate(sorted(hz)[:modes])}
    return {k: out[k] for k in (*(() if both else ("x", "y", "z")), *(f"f{i + 1}" for i in range(modes)))}, n_all


def fit(rows: list[dict], kind: str) -> tuple[float, ...]:
    """Weights for which 97.5 % of the answers lie in their range: what a range misses counts 39 times as much as what it has too much, up to
    100 %. "always" is not below 0.01; the weights of "curved axis" and "volume" are no fit (notes of the module)."""
    from scipy.optimize import minimize

    from toporlogy.workflow.idealize import BEAM, SHELL, WEIGHTS, expected
    fixed = (BEAM if kind == "beam" else SHELL).index("curved axis" if kind == "beam" else "volume")
    cases = [(x["answers"][kind], x["solid"]) for x in rows if "values" in x.get("answers", {}).get(kind, {})]

    def weights(z: Any) -> tuple[float, ...]:
        w = np.insert(np.exp(z), fixed, 1.0)
        return (max(float(w[0]), 0.01), *(float(v) for v in w[1:]))

    def loss(z: Any) -> float:
        out = 0.0
        for a, truth in cases:
            r = expected(kind, {**a["values"], **a["more"]}, a["reasons"], weights(z))
            for g, v in a["values"].items():
                low, high = r[g][0] / v, r[g][1] / v
                s = truth[g] / v
                out += 39.0 * max(low - s, s - high, 0.0) + max(min(max(high - 1, 1 - low), 1.0) - abs(s - 1), 0.0)
        return out
    best = None
    for start in (np.delete(np.log(np.maximum(WEIGHTS[kind], 1e-3)), fixed), *(np.full(len(WEIGHTS[kind]) - 1, np.log(v)) for v in (0.03, 0.3))):
        z, last = start, np.inf
        for _ in range(12):                                                   # the simplex shrinks early; begin anew where it ended
            r = minimize(loss, z, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-3, "fatol": 1e-4})
            z = np.maximum(r.x, -12.0)
            if last - r.fun < 1e-3:
                break
            last = r.fun
        if best is None or r.fun < best[0]:
            best = (r.fun, z)
        print(kind, "loss", round(r.fun, 3), [f"{v:.3g}" for v in weights(z)])
    return weights(best[1])


def one(seed: int, number: int, both: bool = False, known: dict | None = None) -> dict:
    """``known``: a part of before, whose solids are taken over."""
    rng = np.random.default_rng([seed, number])
    kind = family(seed, number)
    K = occ()
    if kind in ("round tube", "conical tube"):
        t, R = float(rng.uniform(1.2, 5.0)), float(rng.uniform(12, 35))
        L = R * float(rng.uniform(2.5, 16))
        R2 = R if kind == "round tube" else R * float(rng.uniform(0.6, 0.85))

        def body(a: float, b: float) -> Any:
            return K.BRepPrimAPI_MakeCylinder(a, L).Shape() if a == b else K.BRepPrimAPI_MakeCone(a, b, L).Shape()
        shape = K.BRepAlgoAPI_Cut(body(R, R2), body(R - t, R2 - t)).Shape()

        def truth(h: float) -> tuple[dict[str, float], int]:
            return tube(R, R2, t, L, STEEL, round(2 / h), round(60 / h), both=both)
        d = 2 * R
    else:
        loops, t = section(kind, rng)
        P = np.array(loops[0])
        d = float(np.linalg.norm(np.ptp(P, axis=0)))
        L = d * float(rng.uniform(1.0, 2.5) if kind == "ribbed plate" else rng.uniform(1.8, 12))
        shape = drawn(K, loops, L)
        o = Outline(polygon(loops[0]))
        for q in loops[1:]:
            o.hole(polygon(q))
        size = 2.5 * t if kind != "bar" else t / 2

        def truth(h: float) -> tuple[dict[str, float], int]:
            rows = round(max(18, min(28, L / (2.5 * size))) / h)
            m = swept(mesh_outline(o, size, "T6", layers=1.0), np.linspace(0, L, rows + 1), full=h < 1.0)
            e = BlockModel(m, STEEL).fix(m.facet_sets["start"])
            if both:
                e.fix(m.facet_sets["end"])
                return {f"f{i + 1}": float(x) for i, x in enumerate(JoinedStructure({"solid": e}).modes(4)[0])}, e.n
            A = sum(m.measure().values()) / L
            for i, c in enumerate("xyz"):
                e.traction(m.facet_sets["end"], 100.0 / A * np.eye(3)[i], c)
            s = static_solution(e, "direct")
            v = {c: float(s.F[:, s.cases.index(c)] @ s.U[:, s.cases.index(c)]) for c in "xyz"}
            return v | {f"f{i + 1}": float(x) for i, x in enumerate(JoinedStructure({"solid": e}).modes(4)[0])}, e.n
    p = cad_part(shape, kind)
    ends = {at: next(f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[2]) - 1) < 1e-9 and abs(f.centre[2] - at) < 1e-6) for at in (0.0, L)}
    p = p.named({ends[0.0]: "root", ends[L]: "tip"})
    q = Question(("root", "tip"), {}, 4) if both else Question(("root",), {c: [("tip", 100.0 * np.eye(3)[i])] for i, c in enumerate("xyz")}, 4)
    out: dict = {"family": kind, "length": L, "size": d, "thickness": t, "answers": {}}

    if known is not None:
        if abs(known["length"] - L) > 1e-9 * L or known["family"] != kind:
            raise ValueError("another part")
        out |= {k: known[k] for k in ("solid", "unknowns", "change")} | {"seconds": {"solid": known["seconds"]["solid"]}}
    else:
        clock = time.time()
        coarse, _ = truth(1.0)
        out["solid"], out["unknowns"] = truth(0.8)
        out["change"] = {k: v / coarse[k] - 1 for k, v in out["solid"].items()}
        out["seconds"] = {"solid": round(time.time() - clock, 1)}
    for k in ("beam", "shell"):
        clock = time.time()
        try:
            a = answer_by(k, p, STEEL, q)
        except (ValueError, RuntimeError) as err:
            out["answers"][k] = {"refused": str(err)[:200]}
            continue
        out["answers"][k] = {"values": a.values, "reasons": a.reasons, "more": a.more, "unknowns": a.unknowns, "notes": len(a.notes)}
        out["seconds"][k] = round(time.time() - clock, 1)
    return out


if __name__ == "__main__":
    both = ["--both-ends"] * ("--both-ends" in sys.argv)
    if sys.argv[1] == "--one":
        file = [a for a in sys.argv[4:] if not a.startswith("--")]
        old = json.loads(Path(file[0]).read_text(encoding="utf-8"))[int(sys.argv[3])] if file else None
        print("@@" + json.dumps(one(int(sys.argv[2]), int(sys.argv[3]), bool(both), old)))
        sys.exit()
    if "--fit" in sys.argv:
        print({k: tuple(float(f"{v:.2g}") for v in fit(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")), k)) for k in ("beam", "shell")})
        sys.exit()
    target, seed, n = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rows = json.loads(target.read_text(encoding="utf-8")) if target.exists() else []
    again = "--again" in sys.argv
    for i in range(n):
        if i < len(rows) and "failed" not in rows[i] and not again:
            continue
        try:
            r = subprocess.run([sys.executable, __file__, "--one", str(seed), str(i), *([str(target)] if again else []), *both], capture_output=True, text=True, timeout=400, env={**os.environ, "OMP_NUM_THREADS": "1"})
            line = next((x for x in r.stdout.splitlines() if x.startswith("@@")), None)
            new = json.loads(line[2:]) if line else {"failed": (r.stderr.strip().splitlines() or [str(r.returncode)])[-1][:300], "family": family(seed, i)}
        except subprocess.TimeoutExpired:
            new = {"failed": "400 s", "family": family(seed, i)}
        rows[i:i + 1] = [new]
        target.write_text("[\n" + ",\n".join(map(json.dumps, rows)) + "\n]\n", encoding="utf-8")
