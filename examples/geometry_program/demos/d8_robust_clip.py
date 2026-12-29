"""D8: a spring clip whose force has to stay in a window although its sizes scatter.

    python examples/geometry_program/demos/d8_robust_clip.py --reduced

FreeCAD draws the clip (``d8_draw.py``) and every other one -> large deflections of each -> force and stress as fitted
functions of the sizes -> the lightest clip with and without its tolerances, probability of missing a limit -> parts
drawn from the tolerances and calculated one by one, faces that are not flat -> document with the robust sizes, NGSolve
on its STEP file. Numbers and targets: ``d8_robust_clip.yaml``."""
from __future__ import annotations

import json
import math
from collections.abc import Mapping
from typing import Any

import numpy as np
import torch
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, main
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.cad.model import CadPart
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.recovery import von_mises_of
from toporlogy.optimization.reliability import failure_probability
from toporlogy.optimization.uq import Parameter, ParameterSpace
from toporlogy.workflow.meshing import mesh_part
from toporlogy.workflow.surface_fields import surface_field

SIZES = ("thick", "width", "length")
ALL = (*SIZES, "install")


def places(p: CadPart, under: float) -> tuple[int, int, tuple[int, ...]]:
    """Lower face of the pad, end of the leaf, both sides of the leaf."""
    pad = next(f.id for f in p.faces if f.kind == "plane" and abs(f.centre[2] + under) < 1e-6)
    tip = int(np.argmax([f.centre[0] for f in p.faces]))
    leaf = tuple(f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[2]) - 1) < 1e-9 and f.id != pad)
    return pad, tip, leaf


class Bent:
    """Force and stress of a clip over the way of its tip, by large deflections."""

    def __init__(self, P: dict[str, Any], S: dict[str, Any], mesh: Mesh, pad: np.ndarray, tip: np.ndarray, sizes: Mapping[str, float], size: float) -> None:
        a = P["alloy"]
        beam = a["E"] * sizes["width"] * sizes["thick"] ** 3 / (4 * sizes["length"] ** 3)
        top = S["top"] * beam * P["install"]
        m = ElasticModel(mesh, Elastic(a["E"], a["nu"], rho=a["rho"]))
        m.fix(pad).force(tip, (0.0, 0.0, -top), case="hook")
        at = {f"{k}": k / S["steps"] for k in range(1, S["steps"] + 1)}
        s = PartHistory(m, {}, large=True).run({"hook": Course([0, 1], [0, 1])}, 1.0 / S["steps"], at)
        if s.stopped:
            raise RuntimeError(f"the clip could not be bent: {s.stopped}")
        n, V = m.nodes(tip), m.problem.geom.dV.ravel()
        way, stress = [0.0], [0.0]
        for k in at:
            way.append(-float(s.displacement(k)[n, 2].mean()))
            v = von_mises_of(s.full_stress(k)).ravel()
            order = np.argsort(v)[::-1]
            stress.append(float(v[order[np.searchsorted(np.cumsum(V[order]), 1e-3 * V.sum())]]))
        load = top * np.array([0.0, *at.values()])
        self.way, self.F, self.S = np.array(way), CubicSpline(way, load), CubicSpline(way, stress)
        self.reached = way[-1]
        self.linear = 1.0 / float(-m.solve().displacement("hook")[n, 2].mean() / top)

    def at(self, install: float) -> tuple[float, float]:
        if install > self.reached:
            raise ValueError(f"the clip was bent to {self.reached:.3g} only")
        return float(self.F(install)), float(self.S(install))


class Fitted:
    """log F and log S as polynomials of degree two in the logarithms of the sizes."""

    def __init__(self, X: np.ndarray, Y: np.ndarray, part: np.ndarray) -> None:
        self.middle = np.log(X).mean(axis=0)
        A = self._row(np.log(X))
        self.c = np.linalg.lstsq(A, np.log(Y), rcond=None)[0]
        off = []
        for k in np.unique(part):                                                          # every part without itself
            c = np.linalg.lstsq(A[part != k], np.log(Y[part != k]), rcond=None)[0]
            off.append(np.exp(A[part == k] @ c - np.log(Y[part == k])) - 1.0)
        self.error = float(np.abs(np.concatenate(off)).max())

    def _row(self, L: Any) -> Any:
        x = L - (self.middle if isinstance(L, np.ndarray) else torch.from_numpy(self.middle))
        n = x.shape[-1]
        one = np.ones_like(x[..., :1]) if isinstance(L, np.ndarray) else torch.ones_like(x[..., :1])
        rows = [one, x, *(x[..., i:i + 1] * x[..., i:] for i in range(n))]
        return np.concatenate(rows, axis=-1) if isinstance(L, np.ndarray) else torch.cat(rows, dim=-1)

    def __call__(self, X: Any) -> Any:
        """(…, 2) of sizes (…, 4), arrays or tensors."""
        return np.exp(self._row(np.log(X)) @ self.c) if isinstance(X, np.ndarray) else torch.exp(self._row(torch.log(X)) @ torch.from_numpy(self.c))


def used(P: dict[str, Any], FS: Any) -> Any:
    """Over the three limits, less one: too weak, too strong, too much stress; positive is missed."""
    lo, hi = P["force"]
    parts = [lo / FS[..., 0] - 1.0, FS[..., 0] / hi - 1.0, FS[..., 1] / P["stress"] - 1.0]
    return np.stack(parts, axis=-1) if isinstance(FS, np.ndarray) else torch.stack(parts, dim=-1)


def scatter(P: dict[str, Any], sizes: Mapping[str, float]) -> ParameterSpace:
    out = []
    for k in ALL:
        m, t = float(sizes[k]) if k in sizes else float(P["install"]), float(P["tolerances"][k])
        out.append(Parameter.normal(k, m, t / 3.0, (m - t, m + t), m, source="tolerance"))
    return ParameterSpace(tuple(out))


def run(d: CadDemonstrator) -> None:
    P, S, D = d.part, d.size, d.part["drawing"]
    install, a = float(P["install"]), P["alloy"]
    with d.stage("the document, drawn by FreeCAD"):
        by_freecad("d8_draw.py", d.folder, DEMO_SIZES=json.dumps(D))
        design = FreeCadDesign(d.file(d.folder / "clip.FCStd"), {k: (f"Sizes.{k}", float(v[0]) - 0.5, float(v[1]) + 0.5) for k, v in P["explored"].items()})
        first = design.make().part()
        d.keep(first, "first")

        def by_hand(q: Mapping[str, float]) -> float:
            g = {**D, **q}
            return float(g["pad"] * g["seat"] * (g["under"] + g["thick"]) - math.pi / 2 * g["hole"] ** 2 * (g["under"] + g["thick"])
                         + g["length"] * g["width"] * g["thick"] + g["corner"] ** 2 * (1 - math.pi / 4) * g["width"])
        d.put("volume", first.volume, "mm3")
        d.put("volume by hand", by_hand({}), "mm3", by=CLOSED)

    def bent(p: CadPart, sizes: Mapping[str, float], size: float) -> Bent:
        pad, tip, _ = places(p, D["under"])
        pm = mesh_part(p, size)
        return Bent(P, S, pm.mesh, pm.facets(pad), pm.facets(tip), sizes, size)
    start = {k: float(D[k]) for k in SIZES}
    with d.stage("the drawn clip is mounted"):
        b = bent(first, start, S["size"])
        F, s = b.at(install)
        d.put("force", F, "N")
        d.put("stress", s, "MPa")
        d.put("force of the linear theory", b.linear * install, "N")
        d.put("force finer", bent(first, start, S["finer"]).at(install)[0], "N")
    with d.stage("clips all over the range"):
        lo, hi = (np.array([P["explored"][k][i] for k in SIZES]) for i in (0, 1))
        box = ParameterSpace(tuple(Parameter.uniform(k, float(u), float(v), nominal=float(0.5 * (u + v)), source="range") for k, u, v in zip(SIZES, lo, hi, strict=True)))
        X, Y, part = [], [], []
        for i, x in enumerate(box.sample(S["parts"], "sobol", 7).values):
            q = dict(zip(SIZES, map(float, x), strict=True))
            b = bent(design.make(q).part(), q, S["size"])
            for w in (install - 2 * P["tolerances"]["install"], install, install + 2 * P["tolerances"]["install"]):
                X.append([*x, w])
                Y.append(b.at(w))
                part.append(i)
        fit = Fitted(np.array(X), np.array(Y), np.array(part))
        d.put("surface error", fit.error)
    names = list(P["bounds"])
    low, high = (np.array([P["bounds"][k][i] for k in names]) for i in (0, 1))

    def sizes_of(x: Any) -> dict[str, float]:
        return {**start, **dict(zip(names, map(float, x), strict=True))}

    def row(q: Mapping[str, float]) -> np.ndarray:
        return np.array([*(q[k] for k in SIZES), install])
    sigma = np.array([P["tolerances"][k] / 3.0 for k in ALL])

    def margins(x: Any, beta: float) -> np.ndarray:
        """The three limits at ``beta`` standard deviations, by the slopes at the middle."""
        r = torch.tensor(row(sizes_of(x)), dtype=torch.float64, requires_grad=True)
        g = used(P, fit(r))
        J = torch.stack([torch.autograd.grad(v, r, retain_graph=True)[0] for v in g]).numpy()
        return np.asarray(-(g.detach().numpy() + beta * np.linalg.norm(J * sigma, axis=1)))
    with d.stage("the lightest clip, without and with tolerances"):
        best = {}
        for name, beta in (("nominal", 0.0), ("robust", float(P["beta"]))):
            r = minimize(lambda x: by_hand(sizes_of(x)) / first.volume, 0.5 * (low + high), method="SLSQP", bounds=list(zip(low, high, strict=True)),
                         constraints=[{"type": "ineq", "fun": margins, "args": (beta,)}], options={"ftol": 1e-10, "maxiter": 200})
            if not r.success or margins(r.x, beta).min() < -1e-6:
                raise RuntimeError(f"no {name} clip: {r.message}")
            best[name] = sizes_of(r.x)
            for k in names:
                d.put(f"{k}, {name}", best[name][k], "mm")
        d.put("price", by_hand(best["robust"]) / by_hand(best["nominal"]))
        for name, q in best.items():
            rep = failure_probability(lambda v: used(P, fit(v)).max(), lambda V: used(P, fit(np.asarray(V))).max(axis=-1), scatter(P, q), draws=200_000, seed=11)
            d.put(f"{name} probability", rep.plain.ci_high)
            d.kept[f"{name} probability, interval"] = [rep.plain.ci_low, rep.plain.value, rep.plain.ci_high]
    with d.stage("parts drawn from the tolerances, one by one"):
        for name, q in best.items():
            draws = scatter(P, q).sample(S["drawn"], "mc", 2027).values
            got = np.array([bent(design.make(dict(zip(SIZES, map(float, v[:3]), strict=True))).part(), dict(zip(SIZES, map(float, v[:3]), strict=True)),
                                 S["size"]).at(float(v[3])) for v in draws])
            d.put(f"{name} missed", float((used(P, got).max(axis=1) > 0.0).mean()))
            d.kept[f"{name} drawn"] = {"sizes": draws.tolist(), "force and stress": got.tolist()}
            if name == "robust":
                d.put("spread drawn", got[:, 0].std(ddof=1), "N")
                d.put("spread fitted", fit(scatter(P, q).sample(20_000, "mc", 5).values)[:, 0].std(ddof=1), "N")
    with d.stage("the robust clip, back in FreeCAD"):
        out = d.folder / "clip_robust.FCStd"
        out.unlink(missing_ok=True)
        q = {k: float(v) for k, v in best["robust"].items()}
        last = design.make(q, save=out).part()
        d.file(out)
        d.keep(last, "robust")
        d.put("final volume", last.volume, "mm3")
        d.put("saved volume", FreeCadDesign(out).start.shape.one().volume, "mm3", by=OTHER)                                # type: ignore[union-attr]
        d.put("mass", last.volume * a["rho"] * 1e6, "g")
        b = bent(last, q, S["size"])
        d.put("force of the robust clip", b.at(install)[0], "N")
        d.put("stress of the robust clip", b.at(install)[1], "MPa")
    with d.stage("faces that are not flat"):
        pad, tip, leaf = places(last, D["under"])
        pm = mesh_part(last, S["size"])
        on = np.concatenate([pm.facets(k) for k in leaf])
        field = surface_field(pm.mesh, on, P["form"]["length"], P["form"]["deviation"])
        got = []
        for k in range(S["faces"]):
            moved = field.moved(field.sample(100 + k), still=[np.unique(pm.mesh.facet_nodes(pm.facets(q_))) for q_ in (pad, tip)])
            got.append(Bent(P, S, moved, pm.facets(pad), pm.facets(tip), q, S["size"]).at(install)[0])
        d.put("spread from the form", float(np.std(got, ddof=1)), "N")
        d.put("form over sizes", d["spread from the form"] / d["spread fitted"])
    with d.stage("Netgen and NGSolve on the robust STEP file"):
        d.put("force by others", in_ngsolve(P, S, last, q), "N", by=OTHER)


def in_ngsolve(P: dict[str, Any], S: dict[str, Any], part: CadPart, q: Mapping[str, float]) -> float:
    """Force at the tip when it is bent as far as it is mounted: energy of Saint Venant and Kirchhoff, Newton's method."""
    from toporlogy.execution.independent_codes import NotAvailable
    from toporlogy.execution.second_opinion import SecondOpinion
    a = P["alloy"]
    pad, tip, _ = places(part, P["drawing"]["under"])
    try:
        o = SecondOpinion(part, {"pad": [pad], "tip": [tip]}, Elastic(a["E"], a["nu"]), S["netgen"])
    except NotAvailable as e:
        raise NotInstalled(str(e)) from e
    ng = o.ng
    V = ng.VectorH1(o.mesh, order=2, dirichlet=o.word["pad"])
    u = V.TrialFunction()
    F = ng.Id(3) + ng.Grad(u)
    G = 0.5 * (F.trans * F - ng.Id(3))
    lam, mu = a["E"] * a["nu"] / ((1 + a["nu"]) * (1 - 2 * a["nu"])), a["E"] / (2 * (1 + a["nu"]))
    A = ng.Integrate(ng.CoefficientFunction(1.0), o.mesh, definedon=o.mesh.Boundaries(o.word["tip"]))
    load = ng.Parameter(0.0)
    e = ng.BilinearForm(V, symmetric=True)
    e += ng.Variation((mu * ng.InnerProduct(G, G) + 0.5 * lam * ng.Trace(G) ** 2) * ng.dx)
    e += ng.Variation(load / A * u[2] * ng.ds(o.word["tip"]))
    w = ng.GridFunction(V)
    top = S["top"] * a["E"] * q["width"] * q["thick"] ** 3 / (4 * q["length"] ** 3) * P["install"]
    way, force = [0.0], [0.0]
    for k in range(1, S["steps"] + 1):
        load.Set(top * k / S["steps"])
        bad, _ = ng.solvers.Newton(e, w, inverse="sparsecholesky", maxerr=1e-9 * top, maxit=30, printing=False)
        if bad:
            raise RuntimeError("Newton's method did not converge in NGSolve")
        way.append(-float(ng.Integrate(w[2], o.mesh, definedon=o.mesh.Boundaries(o.word["tip"])) / A))
        force.append(top * k / S["steps"])
    return float(CubicSpline(way, force)(P["install"]))


if __name__ == "__main__":
    main("d8_robust_clip", run)
