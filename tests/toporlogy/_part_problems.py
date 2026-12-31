"""The five problems of GP_G11c (about 20 minutes): ``python tests/toporlogy/_part_problems.py [names]`` writes
``docs/olcumler/GP_G11c_parcalar.json``."""
from __future__ import annotations

import json
import sys
import tempfile
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from _cad_templates import DESIGNS, P, flat, patch_pair
from toporlogy.cad.files import write_cad
from toporlogy.cad.model import CadPart
from toporlogy.cad.parameters import TemplateDesign
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.workflow.part_study import PartResult, PartStudy
from toporlogy.workflow.reshape import Duty

STORE = Path(__file__).resolve().parents[2] / "docs" / "olcumler" / "GP_G11c_parcalar.json"
ALU, STEEL = Elastic(E=70e3, nu=0.33, rho=2.7e-9), Elastic(E=210e3, nu=0.3, rho=7.85e-9)


def covered(length: float, thick: float, cover: float, overlap: float) -> CadPart:
    p = patch_pair(length, thick, cover, overlap)
    names: dict[int, str] = {}
    for f in p.faces:
        if f.kind == "plane" and abs(f.centre[0]) < 1e-9:
            names[f.id] = f"root ({len(names) + 1})"
        if f.kind == "plane" and abs(f.centre[0] - length) < 1e-9:
            names[f.id] = "end"
        if flat(0, overlap)(f):
            names[f.id] = "lip"                                          # ends in a sharp corner between two materials
    return p.named(names)


@dataclass(frozen=True)
class Problem:
    design: TemplateDesign
    duty: Duty
    size: float
    limits: dict[str, float]
    rounds: int = 10
    quiet: tuple[str, ...] = ()
    start: dict[str, float] = field(default_factory=dict)

    def study(self) -> PartStudy:
        return PartStudy(self.design, self.duty, self.size, self.limits, quiet=self.quiet)


LIFE = 900.0 * 1e7 ** -0.085                                                       # S-N line made up for this test, MPa
PROBLEMS = {
    "A": Problem(DESIGNS["hanger"], Duty(("root",), {"pull": (("bore", (9000.0, 0.0, 0.0)),), "side": (("bore", (0.0, 900.0, 0.0)),)}, ALU),
                 6.0, {"stress": 110.0}),
    "B": Problem(DESIGNS["bracket"], Duty(("foot",), {"load": (("bore", (0.0, 300.0, -900.0)),)}, ALU), 6.0,
                 {"stress": 90.0, "frequency": 900.0}),
    "C": Problem(DESIGNS["column"], Duty(("foot",), {"weight": (("head", (0.0, 0.0, -60e3)),)}, STEEL), 9.0,
                 {"stress": 235.0, "buckling": 3.0}),
    "D": Problem(DESIGNS["journal"], Duty(("root",), {"bending": (("end", (2500.0, 0.0, 0.0)),)}, STEEL), 6.0, {"stress": LIFE}),
    "E": Problem(TemplateDesign(covered, [P("length", 100.0, "mm", 100.0, 100.0), P("thick", 8.0, "mm", 3.0, 12.0),
                                          P("cover", 2.0, "mm", 0.8, 4.0), P("overlap", 50.0, "mm", 15.0, 90.0)], pieces=2),
                 Duty(("root",), {"tip": (("end", (0.0, 0.0, -150.0)),)}, {"body1": ALU, "body2": STEEL}), 5.0,
                 {"stress": 100.0, "compliance": 260.0}, rounds=25, quiet=("lip",))}       # ten were too few (PS9): it ends by itself


def by_ngsolve(name: str, part: CadPart, order: int = 3, size: float | None = None) -> dict[str, float]:
    """The limits of a problem by Netgen and NGSolve: how much of each is used."""
    import ngsolve as ng
    from netgen import occ
    from netgen.meshing import MeshingParameters as netgen_sizes
    from scipy.spatial import cKDTree
    q = PROBLEMS[name]
    with tempfile.TemporaryDirectory() as t:
        shape = occ.OCCGeometry(str(write_cad(part, Path(t) / "part.step"))).shape
    if len(part.solids) > 1:
        shape = occ.Glue(list(shape.solids))
    word = {r: f"r{i}" for i, r in enumerate(q.duty.regions)}
    faces = list(shape.faces)
    centre, area = np.array([[f.center[i] for i in range(3)] for f in faces]), np.array([f.mass for f in faces])
    for f in faces:
        f.name = "free"
    for r in q.duty.regions:
        for k in part.faces_called(r):
            g = part.faces[k]
            i = int((np.linalg.norm(centre - np.asarray(g.centre), axis=1) + np.abs(area - g.area) / 100).argmin())
            assert np.linalg.norm(centre[i] - np.asarray(g.centre)) < 1e-3 and abs(area[i] / g.area - 1) < 1e-4
            faces[i].name = word[r]
    solids = list(shape.solids)
    mats = [q.duty.material] if not isinstance(q.duty.material, dict) else list(q.duty.material.values())
    own = [part.solid_volumes[i].centre for i in range(len(part.solids))]
    for s in solids:
        s.name = f"m{int(np.linalg.norm(np.array(own) - np.array([s.center[i] for i in range(3)]), axis=1).argmin())}"
    study = q.study()
    seen = study.judge(part)
    fine = netgen_sizes(maxh=size or q.size, grading=0.35)
    for places, h in seen.around:                                       # cubic cells there, twice as large as our last ones
        for X in places:
            fine.RestrictH(x=float(X[0]), y=float(X[1]), z=float(X[2]), h=float(h))
    mesh = ng.Mesh(occ.OCCGeometry(shape).GenerateMesh(fine))
    mesh.Curve(order)
    V = ng.VectorH1(mesh, order=order, dirichlet="|".join(word[r] for r in q.duty.held))
    u, v = V.TnT()

    def of(value: Any) -> Any:
        return mesh.MaterialCF({f"m{i}": float(value(m)) for i, m in enumerate(mats)})
    lam = of(lambda m: m.E * m.nu / ((1 + m.nu) * (1 - 2 * m.nu)))
    mu, rho = of(lambda m: m.E / (2 * (1 + m.nu))), of(lambda m: m.rho)

    def eps(w: Any) -> Any:
        return 0.5 * (ng.Grad(w) + ng.Grad(w).trans)

    def sigma(w: Any) -> Any:
        return 2 * mu * eps(w) + lam * ng.Trace(eps(w)) * ng.Id(3)
    a = ng.BilinearForm(V, symmetric=True)
    a += ng.InnerProduct(sigma(u), eps(v)) * ng.dx
    a.Assemble()
    inv = a.mat.Inverse(V.FreeDofs(), inverse="sparsecholesky")
    out: dict[str, float] = {"unknowns": V.ndof, "mass": float(ng.Integrate(rho, mesh))}
    states = []
    for loads in q.duty.cases.values():
        f = ng.LinearForm(V)
        for r, force in loads:
            A = ng.Integrate(ng.CoefficientFunction(1.0), mesh, definedon=mesh.Boundaries(word[r]))
            f += ng.InnerProduct(ng.CoefficientFunction(tuple(float(x) / A for x in force)), v) * ng.ds(word[r])
        f.Assemble()
        x = ng.GridFunction(V)
        x.vec.data = inv * f.vec
        states.append((x, float(ng.InnerProduct(f.vec, x.vec))))
    if "stress" in q.limits:                          # where this library finds the largest stresses, and anywhere else
        pm = study._mesh(part, q.size * study.finer, seen.around)
        s = study.model_of(pm).solve()
        cells = study.cells_of_interest(pm, q.size)
        still = np.unique(np.concatenate([pm.mesh.facet_nodes(study._on(pm, r)).ravel() for r in study.quiet]))
        inner = pm.mesh.points[pm.mesh.cells[cells]].mean(axis=1)
        points = mesh.MapToAllElements(ng.IntegrationRule(ng.TET, 4), ng.VOL)
        away = cKDTree(pm.mesh.points[still]).query(ng.CoefficientFunction((ng.x, ng.y, ng.z))(points))[0] > (1.5 + 0.5 * study.finer) * q.size
        there = anywhere = 0.0
        for c, (x, _) in zip(q.duty.cases, states, strict=True):
            vm = recover_stress(s, c).von_mises()
            nodes = pm.mesh.cells[cells].ravel()
            top = np.unique(nodes[np.argsort(-vm[cells].ravel())[:800]])
            t = sigma(x)
            d = t - ng.Trace(t) / 3 * ng.Id(3)
            f = ng.sqrt(1.5 * ng.InnerProduct(d, d))
            anywhere = max(anywhere, float(np.asarray(f(points)).ravel()[away].max()))
            for X in pm.mesh.points[top]:
                near = X + 1e-4 * (inner[np.linalg.norm(inner - X, axis=1).argmin()] - X)          # a little inside
                try:
                    there = max(there, float(f(mesh(*near))))
                except Exception:                                      # noqa: BLE001, S112 - a point outside of the other mesh
                    continue
        out["stress"], out["stress there"], out["stress anywhere"] = (v / q.limits["stress"] for v in (max(there, anywhere), there, anywhere))
    if "compliance" in q.limits:
        out["compliance"] = sum(c for _, c in states) / q.limits["compliance"]
    if "frequency" in q.limits:
        b = ng.BilinearForm(V, symmetric=True)
        b += rho * ng.InnerProduct(u, v) * ng.dx
        b.Assemble()
        ev, _ = ng.solvers.PINVIT(a.mat, b.mat, inv, num=3, maxit=20, printrates=False)
        out["frequency"] = (q.limits["frequency"] / (float(np.sqrt(ev[0])) / (2 * np.pi))) ** 2
    if "buckling" in q.limits:
        S = sigma(states[0][0])
        g = ng.BilinearForm(V, symmetric=True)
        g += -ng.InnerProduct(ng.Grad(u) * S, ng.Grad(v)) * ng.dx
        g.Assemble()
        # the largest mu of G x = mu A x, by iteration with A's inverse on a few vectors
        rng = np.random.default_rng(1)
        X = [x.vec.CreateVector() for x, _ in states[:1] for _ in range(6)]
        for w in X:
            w.FV().NumPy()[:] = rng.normal(size=V.ndof)
        mu_ = np.zeros(1)
        for _ in range(60):
            Y = []
            for w in X:
                r, z = w.CreateVector(), w.CreateVector()
                r.data = g.mat * w
                z.data = inv * r
                Y.append(z)
            n = len(Y)
            Ay = [y.CreateVector() for y in Y]
            Gy = [y.CreateVector() for y in Y]
            for y, p, r in zip(Y, Ay, Gy, strict=True):
                p.data = a.mat * y
                r.data = g.mat * y
            KA = np.array([[ng.InnerProduct(Y[i], Ay[j]) for j in range(n)] for i in range(n)])
            KG = np.array([[ng.InnerProduct(Y[i], Gy[j]) for j in range(n)] for i in range(n)])
            import scipy.linalg as sla
            mu_, C = sla.eigh(KG, KA)
            for i in range(n):
                X[i][:] = 0.0
                for j in range(n):
                    X[i].data += float(C[j, i]) * Y[j]
        out["buckling"] = q.limits["buckling"] * float(mu_.max())
    return out


def one(name: str) -> dict[str, Any]:
    q, t = PROBLEMS[name], time.time()
    s = q.study()

    def tell(h: dict[str, Any]) -> None:
        print(name, {k: (float(f"{v:.5g}") if isinstance(v, float) else v) for k, v in {**h["values"], **h["results"]}.items()},
              round(time.time() - t), "s", flush=True)
    r: PartResult = s.run(q.start, rounds=q.rounds, inner=8, tell=tell)
    out: dict[str, Any] = {"values": r.values, "mass": r.checked.mass, "used": r.checked.used, "numbers": r.checked.numbers, "why": r.why, "left": r.left,
                           "notes": list(r.checked.notes), "rounds": r.rounds, "start": s.history.rows[0]["results"], "seconds": round(time.time() - t),
                           "history": [{"values": h["values"], "ok": h["ok"], "why": h["why"], **h["results"]} for h in s.history.rows]}
    out["others"] = by_ngsolve(name, r.part)
    print(name, "Netgen and NGSolve", out["others"], round(time.time() - t), "s", flush=True)
    if name in ("A", "C"):
        rng, best, tried = np.random.default_rng(11), None, 0
        free = [p for p in q.design.parameters if p.lower < p.upper]
        while tried < 40:
            v = {p.name: float(rng.uniform(p.lower, p.upper)) for p in free}
            made = q.design.make(v)
            if not made.ok:
                continue
            tried += 1
            if made.part().volume * (STEEL if name == "C" else ALU).rho >= (best or (1e9,))[0]:
                continue                                                                       # heavier than what is known
            seen = s.judge(made.part())
            if seen.worst <= 1.001:
                best = seen.mass, v
        out["lottery"] = {"tried": tried, "lightest": None if best is None else best[0], "values": None if best is None else best[1]}
        print(name, "lottery", out["lottery"], round(time.time() - t), "s", flush=True)
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    for n in sys.argv[1:] or PROBLEMS:
        found = one(n)
        got = json.loads(STORE.read_text()) if STORE.is_file() else {}                             # others may have written since
        STORE.write_text(json.dumps({**got, n: found}, indent=1, sort_keys=True) + "\n")
