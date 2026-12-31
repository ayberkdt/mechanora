"""D5: a sandwich panel in the way of sound, from its layers in an assembly to better thicknesses and back to FreeCAD.

    python examples/geometry_program/demos/d5_quiet_sandwich.py --reduced

FreeCAD draws three plates (``d5_draw.py``) -> layers, their order and thickness from the assembly -> sound through the
panel, as a beam and with every layer drawn -> three thicknesses that keep more of it back, not heavier and not softer
-> document with these thicknesses; NGSolve on the layers of the final STEP file. Numbers: ``d5_quiet_sandwich.yaml``."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import torch
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, main

from toporlogy.cad.assembly import CadAssembly
from toporlogy.cad.contacts import contact_candidates, stack_candidates
from toporlogy.cad.files import read_cad
from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.vibroacoustics import WetStructure
from toporlogy.optimization.compose import Displacement
from toporlogy.optimization.sizing import Family, FrameMass, SizedFrame, SizedGroup, sizing_study
from toporlogy.optimization.sound import BandSound, SoundingFrame
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "foundations"))
import quiet_panel as qp  # noqa: E402

NAMES = ("front", "core", "back")


class Sandwich:
    """Three layers as one beam in plane strain: bending of all, shear of the core. ``E``, ``rho``: of the material that
    the frame believes in; their quotient gives the first panel its rotary inertia."""

    def __init__(self, P: dict[str, Any], first: dict[str, float]) -> None:
        f, c = P["face"], P["core"]
        self.Ef, self.Ec = f["E"] / (1 - f["nu"] ** 2), c["E"] / (1 - c["nu"] ** 2)
        self.G, self.rf, self.rc = c["E"] / (2 * (1 + c["nu"])), f["rho"], c["rho"]
        self.rho, self.E, self.nu = 1.0, 1.0, 0.3
        EA, _, _, m = (float(v) for v in self.numbers(torch.tensor([first[k] for k in NAMES], dtype=torch.float64)))
        self.E = EA / m
        self.family = Family(NAMES, self.values, self.section)

    def numbers(self, t: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Stretching, bending and shear stiffness and the mass, per width."""
        a, h, b = t
        E = torch.stack([self.Ef * a, self.Ec * h, self.Ef * b])
        z = torch.stack([0.5 * a, a + 0.5 * h, a + h + 0.5 * b])
        z0 = (E * z).sum() / E.sum()
        D = (E * (t * t / 12.0 + (z - z0) ** 2)).sum()
        d = h + 0.5 * (a + b)
        return E.sum(), D, self.G * d * d / h, self.rf * (a + b) + self.rc * h

    def values(self, t: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        _, D, S, m = self.numbers(t)
        A, I = m / self.rho, D / self.E
        k = S / (self.E / (2 * (1 + self.nu)) * A)
        return torch.stack([A, I, I, 2 * I, k, k]), torch.zeros((4, 2), dtype=torch.float64)

    def section(self, front: float, core: float, back: float) -> Section:
        A, I, _, J, k, _ = (float(q) for q in self.values(torch.tensor([front, core, back], dtype=torch.float64))[0])
        return Section(A, I, I, J, ky=k, kz=k)


def layers_of(a: CadAssembly) -> tuple[list[str], list[float]]:
    """Names and thickness (m) of the one stack in an assembly, from the front."""
    found = stack_candidates(a, contact_candidates(a, 1e-3))
    if len(found) != 1:
        raise ValueError(f"{len(found)} stacks instead of one")
    s = found[0]
    names = [p.rpartition("/")[2] for p in s.parts]
    way = 1 if names[0] == "front" else -1
    return names[::way], [1e-3 * t for t in s.thickness[::way]]


def sounding(P: dict[str, Any], S: dict[str, Any], w: Sandwich, frequencies: np.ndarray) -> tuple[SoundingFrame, float]:
    """The panel as one beam between the air of a duct, and the power that arrives."""
    n, L = S["beams"], 1e-3 * P["drawing"]["span"]
    X = np.column_stack([np.full(n + 1, qp.MIDDLE), np.linspace(0.0, L, n + 1)])
    f = Frame(X, np.column_stack([np.arange(n), np.arange(1, n + 1)]), Section.rectangle(1.0, 0.01), Elastic(w.E, w.nu, rho=w.rho))
    f.fix([0], "x").fix([n], "x").fix([0], "y").line_load(np.arange(n), [1.0, 0.0], case="pressure")
    model = SizedFrame(f, [SizedGroup("panel", w.family, list(range(n)), {k: (1e-3 * a, 1e-3 * b) for k, (a, b) in P["bounds"].items()})])
    thin = 1e-4                                                                      # the beam has no thickness for the air
    air, coming = qp.duct(S["air"], gap=thin)
    wet = WetStructure(f, air, P["loss"])
    for side, name in ((-1, "front"), (1, "back")):
        wet.join(qp.beside(qp.MIDDLE + side * thin), ("L2", f.members), name, reach=0.2)
    return SoundingFrame(model, wet, frequencies), coming


def drawn(P: dict[str, Any], S: dict[str, Any], t: list[float], frequencies: np.ndarray) -> tuple[np.ndarray, float]:
    """(loss at every frequency, largest error of the power balance) with all three layers as solids."""
    L, rows, z = 1e-3 * P["drawing"]["span"], S["across"] + 2, np.cumsum([0.0, *t])
    m = rectangle(S["along"], rows, L, float(rows), "T6")
    m.points[:, 1] = np.interp(m.points[:, 1], [0.0, 1.0, rows - 1.0, rows], z)
    c = m.points[m.cells[:, :3]].mean(axis=1)[:, 1]
    tag = np.digitize(c, z[1:3])
    points = m.points[:, ::-1] + [qp.MIDDLE - 0.5 * z[-1], 0.0]                                       # upright between the air
    up = Mesh(points, m.cells[:, [0, 2, 1, 5, 4, 3]], "T6", cell_tags=tag, regions={"front": 0, "core": 1, "back": 2})
    for name, edge in (("wet front", "bottom"), ("wet back", "top")):
        v = m.facet_sets[edge]
        up.facet_sets[name] = np.column_stack([v[:, 0], np.array([2, 1, 0])[v[:, 1]]])
    f, k = (Elastic(P[q]["E"], P[q]["nu"], rho=P[q]["rho"]) for q in ("face", "core"))
    part = ElasticModel(up, {"front": f, "core": k, "back": f}, plane="strain")
    part.fix(lambda X: (X[:, 1] < 1e-9) | (X[:, 1] > L - 1e-9), "x").fix(lambda X: (X[:, 1] < 1e-9) & (X[:, 0] < points[:, 0].min() + 1e-9), "y")
    air, coming = qp.duct(S["air"], gap=0.5 * float(z[-1]))
    wet = WetStructure(part, air, P["loss"])
    wet.join(qp.beside(qp.MIDDLE - 0.5 * z[-1]), "wet front", "front", reach=0.2)
    wet.join(qp.beside(qp.MIDDLE + 0.5 * z[-1]), "wet back", "back", reach=0.2)
    loss, left = [], 0.0
    for x in frequencies:
        power = wet.at(float(x)).power()
        loss.append(10 * math.log10(coming / -power["layer"]))
        left = max(left, abs(power["rest"]) / coming)
    return np.array(loss), left


def in_ngsolve(P: dict[str, Any], S: dict[str, Any], t: list[float], frequencies: np.ndarray) -> np.ndarray:
    """The same duct and panel, written out a second time in NGSolve: layers of solids between air, a plane wave from the
    left, plane waves that leave at both ends."""
    try:
        import netgen.occ as occ
        import ngsolve as ngs
    except ImportError as e:
        raise NotInstalled("ngsolve and netgen are not installed") from e
    L, z = 1e-3 * P["drawing"]["span"], qp.MIDDLE + np.cumsum([0.0, *t]) - 0.5 * sum(t)
    rho, c = qp.AIR.rho, qp.AIR.c
    faces = []
    for a, b, name in ((0.0, z[0], "air1"), *zip(z, z[1:], NAMES, strict=False), (z[-1], 1.0, "air2")):
        q = occ.WorkPlane().MoveTo(float(a), 0.0).Rectangle(float(b - a), L).Face()
        q.faces.name = name
        q.faces.maxh = 0.05 if name.startswith("air") else max(0.5 * float(b - a), 4e-3)
        faces.append(q)
    whole = occ.Glue(faces)
    for e in whole.edges:
        q = e.center
        for name, hit in (("in", abs(q.x) < 1e-9), ("out", abs(q.x - 1.0) < 1e-9), ("wet1", abs(q.x - z[0]) < 1e-9), ("wet2", abs(q.x - z[-1]) < 1e-9),
                          ("held", z[0] + 1e-9 < q.x < z[-1] - 1e-9 and min(q.y, L - q.y) < 1e-9)):
            if hit:
                e.name = name
    mesh = ngs.Mesh(occ.OCCGeometry(whole, dim=2).GenerateMesh(maxh=0.05))
    solid, air = "|".join(NAMES), "air1|air2"

    def of(name: str) -> Any:
        return mesh.MaterialCF({"front": P["face"][name], "back": P["face"][name], "core": P["core"][name]})
    E, nu = of("E") * (1 + 1j * P["loss"]), of("nu")
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    V = ngs.VectorH1(mesh, order=S["order"], definedon=solid, dirichletx="held", complex=True)
    X = V * ngs.H1(mesh, order=S["order"], definedon=air, complex=True)
    (u, p), (s, q) = X.TnT()

    def eps(a: Any) -> Any:
        return 0.5 * (ngs.Grad(a) + ngs.Grad(a).trans)
    out = []
    for f in frequencies:
        om = 2 * math.pi * float(f)
        A = ngs.BilinearForm(X)
        A += (2 * mu * ngs.InnerProduct(eps(u), eps(s)) + lam * ngs.Trace(eps(u)) * ngs.Trace(eps(s)) - om ** 2 * of("rho") * u * s) * ngs.dx(solid)
        A += 1e-6 * P["core"]["E"] * u[1] * s[1] * ngs.dx(solid)                                    # stops the slide along the duct's wall
        A += (ngs.grad(p) * ngs.grad(q) / (rho * om ** 2) - p * q / (rho * c ** 2)) * ngs.dx(air)
        A += 1j / (om * rho * c) * p * q * ngs.ds("in|out")
        A += -(p * s[0] + u[0] * q) * ngs.ds("wet1") + (p * s[0] + u[0] * q) * ngs.ds("wet2")
        A.Assemble()
        B = ngs.LinearForm(1j / om * 2.0 / (rho * c) * q * ngs.ds("in")).Assemble()
        g = ngs.GridFunction(X)
        g.vec.data = A.mat.Inverse(X.FreeDofs()) * B.vec
        behind = ngs.Integrate(ngs.Norm(g.components[1]) ** 2 * ngs.ds("out"), mesh)
        out.append(10.0 * math.log10(L / abs(behind)))
    return np.array(out)


def run(d: CadDemonstrator) -> None:
    P, S, D = d.part, d.size, d.part["drawing"]
    lo, hi = P["band"]
    listed = np.arange(lo, hi + 0.5 * S["step"], S["step"])
    with d.stage("layers of the drawing"):
        by_freecad("d5_draw.py", d.folder, DEMO_SIZES=json.dumps(D))
        design = FreeCadDesign(d.file(d.folder / "sandwich.FCStd"), {k: (f"Sizes.{k}", *map(float, v)) for k, v in P["bounds"].items()})
        a = design.make().shape
        assert a is not None
        names, t = layers_of(read_cad(d.keep(a, "first")))
        d.put("layers in order", len(names) if tuple(names) == NAMES else 0)
        d.put("thickness off", max(abs(1e3 * v - D[k]) for k, v in zip(names, t, strict=True)), "mm")
    first = dict(zip(names, t, strict=True))
    w = Sandwich(P, first)

    def hand(q: dict[str, float]) -> tuple[float, float]:
        """(mass per area, deflection in the middle under 1 Pa)"""
        _, B, G, m = (float(v) for v in w.numbers(torch.tensor([q[k] for k in NAMES], dtype=torch.float64)))
        L = 1e-3 * D["span"]
        return m, 5 * L ** 4 / (384 * B) + L ** 2 / (8 * G)
    x1 = np.array([first[k] for k in NAMES])
    with d.stage("the first panel is heard"):
        sound, coming = sounding(P, S, w, listed)
        aim = BandSound.transmission(sound, "layer", coming)
        beam = 10 * np.log10(coming / -sound.value(x1, "layer"))
        few = np.arange(lo, hi + 1e-9, S["check"])
        layers, left = drawn(P, S, t, few)
        d.put("band loss first", qp.loss_of(aim, x1), "dB")
        d.put("band loss first by layers", qp.band_loss(few, layers), "dB")
        d.put("first apart", abs(d["band loss first by layers"] - qp.band_loss(few, beam[::round(S["check"] / S["step"])])), "dB")
        d.put("least loss first", beam.min(), "dB")
        d.put("power balance", left)
    with d.stage("three thicknesses"):
        model, rng = sound.model, np.random.default_rng(2)
        mass, soft = hand(first)
        low, high = np.array(model.lower), np.array(model.upper)
        best, looked, found = None, 0, []
        middle = int(3 * (S["beams"] // 2))
        study = None
        for k in range(S["starts"]):
            x0 = (x1 - low) / (high - low) if k == 0 else rng.uniform(0.1, 0.9, 3)
            study = sizing_study(model, aim, [Constraint(FrameMass(), mass * 1e-3 * D["span"]),
                                              Constraint(Displacement([middle]), P["softer"] * soft)], GCMMA())
            r = study.run(x0=x0, max_iter=S["iterations"], tol=1e-4)
            looked += study.n_evaluations
            found.append(-r.final.values[aim.name] if r.feasible else -math.inf)
            if r.feasible and (best is None or found[-1] > best[0]):
                best = found[-1], qp.sizes(model, r.x)
        assert best is not None
        final = {k: float(v) for k, v in zip(NAMES, best[1], strict=True)}
        d.put("designs that were looked at", looked)
        d.kept["loss of every start"], d.kept["thicknesses"] = found, {k: 1e3 * v for k, v in final.items()}
        x2 = np.array([final[k] for k in NAMES])
        for k in NAMES:
            d.put(k, 1e3 * final[k], "mm")
        d.put("band loss", qp.loss_of(aim, x2), "dB")
        d.put("gain", d["band loss"] - d["band loss first"], "dB")
        m2, s2 = hand(final)
        d.put("mass ratio", m2 / mass)
        d.put("deflection used", s2 / soft / P["softer"])
        d.put("least loss", (10 * np.log10(coming / -sound.value(x2, "layer"))).min(), "dB")
        dense = sound.at(np.linspace(lo, hi, (len(listed) - 1) * S["fine"] + 1))
        d.put("band loss finer", qp.band_loss(np.linspace(lo, hi, (len(listed) - 1) * S["fine"] + 1), 10 * np.log10(coming / -dense.value(x2, "layer"))), "dB")
        d.put("finer apart", abs(d["band loss finer"] - d["band loss"]), "dB")
    with d.stage("back in FreeCAD"):
        out = d.folder / "sandwich_final.FCStd"
        out.unlink(missing_ok=True)
        made = design.make({k: 1e3 * v for k, v in final.items()}, save=out).shape
        assert made is not None
        d.file(out)
        names, t2 = layers_of(read_cad(d.keep(made, "final")))
        again = FreeCadDesign(out).start.shape
        assert again is not None
        d.put("saved volume", again.mass().mass, "mm3", by=OTHER)
        d.put("final volume by hand", 1e3 * sum(final.values()) * D["span"] * D["width"], "mm3", by=CLOSED)
    with d.stage("the final panel, layer by layer"):
        layers2, left = drawn(P, S, t2, few)
        d.put("band loss by layers", qp.band_loss(few, layers2), "dB")
        d.put("gain by layers", d["band loss by layers"] - d["band loss first by layers"], "dB")
        d.put("gains apart", abs(d["gain by layers"] - d["gain"]), "dB")
        d.put("power balance", max(d["power balance"], left))
        d.kept["frequencies"], d.kept["loss first"], d.kept["loss final"] = few.tolist(), layers.tolist(), layers2.tolist()
    with d.stage("NGSolve"):
        others = in_ngsolve(P, S, t2, few)
        d.kept["loss final by NGSolve"] = others.tolist()
        d.put("others apart", np.abs(others - layers2).max(), "dB", by=OTHER)


if __name__ == "__main__":
    main("d5_quiet_sandwich", run)
