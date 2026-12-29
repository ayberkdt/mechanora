"""D2: a composite half wing, a skin with a closed box under it, from a FreeCAD document to flutter and back.

    python examples/geometry_program/demos/d2_composite_wing.py --reduced

FreeCAD draws the wing (``d2_draw.py``) -> middle surfaces of skin and spars -> shells and a beam, held against solids
in metal -> plies for every wall -> vibration, divergence and flutter -> the thinnest plies that keep the speed -> walls
of the document, analysed again from the new drawing, with a scan for the flutter of the skin itself. Numbers and
targets: ``d2_composite_wing.yaml``."""
from __future__ import annotations

import json
import math
import sys
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
from cad_common import CLOSED, OTHER, CadDemonstrator, NotInstalled, by_freecad, main
from scipy.interpolate import CubicSpline

from toporlogy.cad.files import write_cad
from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.cad.model import CadPart
from toporlogy.cad.queries import inside_part
from toporlogy.fem.flexible_wing import LatticeAir
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.shell import ShellMesh
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.flutter import DesignedWing, SpeedRatio
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, laminate_study
from toporlogy.optimization.laminate_responses import DisplacementRatio, LaminateMass
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.workflow.slender import beam_of
from toporlogy.workflow.thin import ShellOfPart, shell_of

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "foundations"))
import tailored_wing as tw  # noqa: E402

WALLS = ("upper", "lower", "spar")
ANGLES = (0, 45)


def by_hand(D: dict[str, float]) -> tuple[float, float]:
    """(volume, area of the middle surfaces), mm"""
    wide = D["rear"] - D["front"]
    section = D["chord"] * D["upper"] + wide * D["lower"] + 2 * D["spar"] * (D["height"] - D["upper"] - D["lower"])
    middles = D["chord"] + (wide - D["spar"]) + 2 * (D["height"] - 0.5 * (D["upper"] + D["lower"]))
    return D["span"] * section, D["span"] * middles


def wall_of(s: ShellOfPart) -> np.ndarray:
    """0 upper skin, 1 lower skin, 2 spars, for every element."""
    c = s.mesh.nodes[s.mesh.facets].mean(axis=1)
    flat = np.abs(s.normal[:, 2]) > 0.9
    return np.where(flat, np.where(c[:, 2] > c[flat, 2].mean(), 0, 1), 2)


class Wing:
    """The shells of a part with plies, and the air on its upper skin. The design: half the thickness of the plies at 0,
    and that of those at 45 and at -45 degrees, for each of the walls, m. ``least``: the thinnest for some of them."""

    def __init__(self, P: dict[str, Any], S: dict[str, Any], part: CadPart, size: float, panels: Sequence[int], least: Mapping[str, float] | None = None) -> None:
        D = P["drawing"]
        s = shell_of(part, Elastic(1.0, 0.3, rho=1.0), size)
        self.zone, self.middle = wall_of(s), s
        X = 1e-3 * s.mesh.nodes
        mesh = ShellMesh(X, s.mesh.facets, dict(s.mesh.node_sets))
        root = np.flatnonzero(X[:, 1] < 1e-9)
        ply = tw.ply()
        ups = [LayUp(tuple(DesignLayer(ply, float(a), f"{w} {abs(a)}") for a in (0, 45, -45)), symmetric=True) for w in WALLS]
        lo, hi = (1e-3 * v for v in P["plies"])
        self.model = LaminateModel(mesh, ups, [DesignVariable(k, max(lo, (least or {}).get(k, lo)), hi) for k in (f"{w} {a}" for w in WALLS for a in ANGLES)],
                                   (6 * root[:, None] + np.arange(6)).ravel(), self.zone, axis=(0.0, 1.0, 0.0))
        c, b = 1e-3 * D["chord"], 1e-3 * D["span"]
        self.rho, self.span, self.chord = P["air"], b, c
        air = LatticeAir(LiftingSurface.wing([(0.0, 0.0, c), (b, 0.0, c)], int(panels[0]), int(panels[1])))
        self.air = DesignedWing(self.model, air, P["air"], np.linspace(0.25, 1.6, S["speeds"]) * P["required"], S["modes"], skin=np.flatnonzero(self.zone == 0),
                                loss=P["loss"])
        p = np.zeros(mesh.ne)
        p[self.zone == 0] = P["load"]
        a, b_, c_ = X[mesh.facets[self.zone == 0][0]][:3]
        up = math.copysign(1.0, float(np.cross(b_ - a, c_ - a)[2]))                                      # the side of the first element
        self.pressed = self.model.shell.pressure_load(up * p)
        self.tip = 6 * int(np.argmax(X[:, 1] * 1e3 - np.abs(X[:, 0] - 0.4 * c) + 1e-3 * X[:, 2])) + 2
        self.P, self.many = P, int(S["many"])
        self.limits = {"speed": float(P["required"]), "tip": float(P["tip"])}                       # may be set apart for the error of the mesh

    @property
    def names(self) -> tuple[str, ...]:
        return self.model.names

    def study(self) -> Study:
        return laminate_study(self.model, self.pressed, LaminateMass(), [
            Constraint(SpeedRatio(self.air, self.limits["speed"]), 1.0), Constraint(DisplacementRatio([self.tip], self.limits["tip"]), 1.0)], GCMMA())

    def told(self, q: np.ndarray) -> dict[str, float]:
        """Lowest speed, its kind, deflection of the tip, mass."""
        r = self.air.search(q)
        first = r.speeds[0]
        lo, hi = np.array(self.model.lower), np.array(self.model.upper)
        v = self.study().evaluate(np.clip((q - lo) / (hi - lo), 0.0, 1.0), gradients=False).values
        out = {"speed": float(first.speed), "is flutter": float(first.kind == "flutter"), "hertz": float(first.omega / (2 * math.pi)),
               "tip": float(v["displacement_ratio"]) * self.limits["tip"], "mass": float(v["mass"])}
        return out

    def keeps(self, q: np.ndarray) -> bool:
        t = self.told(q)
        return t["speed"] >= self.limits["speed"] and t["tip"] <= self.limits["tip"]

    def scan(self, q: np.ndarray) -> tuple[float, float, float, np.ndarray]:
        """:func:`lowest_in_scan` of many motions of the wing, and their frequencies in Hz."""
        ks, half, wing = np.array(self.P["frequencies"], float), 0.5 * self.chord, self.air.wing(q)
        lam, Phi = wing.modes(self.many)
        return *lowest_in_scan(wing.forces(Phi, ks / half), ks, lam, self.rho, half, self.P["loss"]), np.sqrt(lam) / (2 * math.pi)


def thickness(q: np.ndarray) -> dict[str, float]:
    """Of the walls, mm: twice the plies at 0 and four times those at 45."""
    return {w: 2e3 * float(q[2 * i] + 2 * q[2 * i + 1]) for i, w in enumerate(WALLS)}


def bending_by_hand(P: dict[str, Any], q: np.ndarray) -> float:
    """First bending frequency of the box beam: every wall with the modulus that its laminate has along the span."""
    D = {**P["drawing"], **thickness(q)}
    ply = tw.ply()
    C = np.asarray(ply.stiffness.C_material)
    S = np.linalg.inv(C)[np.ix_([0, 1, 5], [0, 1, 5])]                                                     # plane stress
    Q = np.linalg.inv(S)

    def along(t0: float, t45: float) -> float:
        """E of the laminate along the span, times its thickness."""
        A = np.zeros((3, 3))
        for angle, t in ((0.0, 2 * t0), (45.0, 2 * t45), (-45.0, 2 * t45)):
            c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
            T = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])        # strains in the plies
            A += t * T.T @ Q @ T
        return float(1.0 / np.linalg.inv(A)[0, 0])
    N = {w: along(q[2 * i], q[2 * i + 1]) for i, w in enumerate(WALLS)}
    m = {w: float(ply.rho or 0.0) * 1e-3 * D[w] for w in WALLS}
    z0, z1 = -0.5e-3 * D["upper"], -1e-3 * (D["height"] - 0.5 * D["lower"])
    wide, h, c = 1e-3 * (D["rear"] - D["front"] - D["spar"]), abs(z1 - z0), 1e-3 * D["chord"]
    parts = [(N["upper"] * c, z0, 0.0, m["upper"] * c), (N["lower"] * wide, z1, 0.0, m["lower"] * wide), (2 * N["spar"] * h, 0.5 * (z0 + z1), h * h / 12, 2 * m["spar"] * h)]
    EA = sum(e for e, _, _, _ in parts)
    z = sum(e * y for e, y, _, _ in parts) / EA
    EI = sum(e * ((y - z) ** 2 + own) for e, y, own, _ in parts)
    return 1.8751040687 ** 2 / (2 * math.pi) * math.sqrt(EI / (sum(v for *_, v in parts) * (1e-3 * D["span"]) ** 4))


def in_bricks(part: CadPart, a: Elastic, size: float, order: int, n: int = 3) -> tuple[np.ndarray, int]:
    """The first frequencies of the wing held at y = 0, and the number of unknowns: NGSolve on hexahedra between the
    corners that the STEP file has. Tetrahedra as wide as 50 thicknesses of the skin are far too stiff."""
    try:
        import netgen.occ as occ
        import ngsolve as ng
        from netgen.meshing import Element2D, Element3D, FaceDescriptor, MeshPoint, Pnt
        from netgen.meshing import Mesh as NetgenMesh
    except ImportError as e:
        raise NotInstalled("ngsolve and netgen are not installed") from e
    with tempfile.TemporaryDirectory() as t:
        shape = occ.OCCGeometry(str(write_cad(part, Path(t) / "wing.step"))).shape
    corners = np.array([[v.p[i] for i in range(3)] for v in shape.vertices])
    lines = []
    for k in range(3):
        c = np.unique(np.round(corners[:, k], 7))
        lines.append(np.concatenate([c[:1], *(np.linspace(u, w, math.ceil((w - u) / size - 1e-9) + 1)[1:] for u, w in zip(c[:-1], c[1:], strict=True))]))
    middle = np.stack(np.meshgrid(*(0.5 * (c[1:] + c[:-1]) for c in lines), indexing="ij"), -1)
    there = inside_part(part, middle.reshape(-1, 3)).reshape(middle.shape[:3]) == 1
    m = NetgenMesh()
    m.dim = 3
    m.SetMaterial(1, "wing")
    m.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    m.SetBCName(0, "root")
    number: dict[tuple[int, int, int], Any] = {}

    def at(i: int, j: int, k: int) -> Any:
        if (i, j, k) not in number:
            number[i, j, k] = m.Add(MeshPoint(Pnt(lines[0][i], lines[1][j], lines[2][k])))
        return number[i, j, k]
    for i, j, k in zip(*(v.tolist() for v in np.nonzero(there)), strict=True):
        m.Add(Element3D(1, [at(i + u, j + v, k + w) for w in (0, 1) for u, v in ((0, 0), (1, 0), (1, 1), (0, 1))]))
        if j == 0:
            m.Add(Element2D(1, [at(i, 0, k), at(i + 1, 0, k), at(i + 1, 0, k + 1), at(i, 0, k + 1)]))
    m.Compress()
    mesh = ng.Mesh(m)
    if abs(ng.Integrate(ng.CoefficientFunction(1.0), mesh) / shape.mass - 1) > 1e-9:
        raise RuntimeError("the hexahedra do not fill the wing")
    V = ng.VectorH1(mesh, order=order, dirichlet="root")
    u, v = V.TnT()
    lam, mu = a.E * a.nu / ((1 + a.nu) * (1 - 2 * a.nu)), a.E / (2 * (1 + a.nu))

    def e(w: Any) -> Any:
        return 0.5 * (ng.Grad(w) + ng.Grad(w).trans)
    K, M = ng.BilinearForm(V, symmetric=True), ng.BilinearForm(V, symmetric=True)
    K += (2 * mu * ng.InnerProduct(e(u), e(v)) + lam * ng.div(u) * ng.div(v)) * ng.dx
    M += a.rho * ng.InnerProduct(u, v) * ng.dx
    K.Assemble()
    M.Assemble()
    found, _ = ng.solvers.PINVIT(K.mat, M.mat, K.mat.Inverse(V.FreeDofs(), inverse="sparsecholesky"), num=n + 3, maxit=30, printrates=False)
    return np.sqrt(np.array([float(x) for x in found])[:n]) / (2 * math.pi), int(V.ndof)


def by_panelaero(w: Wing, wing: Any, Phi: np.ndarray, ks: np.ndarray, panels: tuple[int, int]) -> np.ndarray:
    """(len(ks), modes, modes): the forces of the air on the motions ``Phi`` per dynamic pressure, with the doublets of
    another team on the whole wing."""
    try:
        from panelaero import DLM
    except ImportError as e:
        raise NotInstalled("PanelAero is not installed") from e
    c, b = w.chord, w.span
    whole = LiftingSurface.wing([(-b, 0.0, c), (0, 0, c), (b, 0.0, c)], panels[0], 2 * panels[1], mirror=0)
    P = wing.air.surface.points(0.25)[:, :2]
    order = [int(np.argmin(np.abs(P - [x, abs(y)]).sum(axis=1))) for x, y in whole.points(0.25)[:, :2]]
    slope, act, up = (np.asarray(M @ Phi)[order] for M in (wing.R, wing.L, wing.lifts(wing.air.surface.points(0.75))))
    m, zero = len(whole), np.zeros(len(whole))
    grid = {"n": m, "A": whole.area, "l": whole.chord, "N": np.tile([0.0, 0.0, 1.0], (m, 1)),
            "offset_P1": np.column_stack([whole.x1 + 0.25 * whole.c1, whole.y1, zero]), "offset_P3": np.column_stack([whole.x2 + 0.25 * whole.c2, whole.y2, zero]),
            "offset_l": whole.points(0.25), "offset_j": whole.points(0.75), "offset_k": whole.points(0.5)}
    half, right = 0.5 * c, whole.y > 0
    return np.array([act[right].T @ (whole.area[:, None] * (-DLM.calc_Qjj(grid, 0.0, k / half, method="quartic") @ (slope + 1j * k / half * up)))[right]
                     for k in ks])


def lowest_in_scan(forces: np.ndarray, ks: np.ndarray, lam: np.ndarray, rho: float, b: float, loss: float, n: int = 900) -> tuple[float, float, float]:
    """The V-g method: for every reduced frequency the loss factor that keeps each motion neutral, (K (1 + ig) - w^2 M - q A) x = 0 with w = kU/b.
    The lowest speed at which that is more than ``loss``, its frequency in Hz and its reduced frequency; inf when there is none."""
    air = CubicSpline(ks, forces, axis=0)
    best, before = (math.inf, 0.0, 0.0), None
    for k in np.geomspace(ks[1], ks[-1], n):
        v = np.linalg.eigvals((np.eye(len(lam)) + 0.5 * rho * (b / k) ** 2 * air(k)) / lam[:, None])
        v = v[v.real > 0.0]
        g, w = v.imag / v.real, 1.0 / np.sqrt(v.real)
        U = w * b / k
        for i in np.flatnonzero(g > loss):
            speed = U[i]
            if before is not None:                                                         # where it went through the loss factor since the last one
                j = int(np.argmin(np.abs(before[0] / v[i] - 1.0)))
                if before[1][j] <= loss:
                    t = (loss - before[1][j]) / (g[i] - before[1][j])
                    speed = before[2][j] + t * (U[i] - before[2][j])
            if speed < best[0]:
                best = (float(speed), float(w[i] / (2 * math.pi)), float(k))
        before = v, g, U
    return best


def run(d: CadDemonstrator) -> None:
    P, S, D = d.part, d.size, d.part["drawing"]
    panels = (int(S["panels"][0]), int(S["panels"][1]))
    with d.stage("the document, drawn by FreeCAD"):
        by_freecad("d2_draw.py", d.folder, DEMO_SIZES=json.dumps(D))
        design = FreeCadDesign(d.file(d.folder / "wing.FCStd"), {w: (f"Sizes.{w}", 0.05, 2.0) for w in WALLS})
        part = design.make().part()
        d.keep(part, "first")
        volume, middles = by_hand(D)
        d.put("volume", part.volume, "mm3")
        d.put("volume by hand", volume, "mm3", by=CLOSED)
    with d.stage("skin and spars"):
        a = P["metal"]
        metal = Elastic(1e-6 * a["E"], a["nu"], rho=1e-12 * a["rho"])                                         # N, mm, s, t
        s = shell_of(part, metal, S["shell"])
        d.put("walls", len(s.middle.walls))
        d.put("middle area", sum(f.area for f in s.middle.surface.faces), "mm2")
        d.put("middle area by hand", middles, "mm2", by=CLOSED)
        d.kept["notes"] = list(s.middle.notes)
    with d.stage("shells and a beam in metal"):
        s = shell_of(part, metal, S["metal"])
        s.fix(int(np.argmin([f.centre[1] for f in part.faces])))
        f = s.modes(3)[0]
        line = beam_of(part, metal, S["members"])
        line.frame.fix(int(np.argmin(line.frame.X[:, 1])))
        g = line.frame.modes(3)[0]
        d.put("shell bending", f[0], "Hz")
        d.put("beam bending", g[0], "Hz")
        d.kept["metal, shells"], d.kept["metal, beam"] = f.tolist(), np.asarray(g).tolist()
        h, unknowns = in_bricks(part, metal, S["bricks"], S["order"])
        d.kept["metal, NGSolve"] = h.tolist()
        d.put("unknowns of the others", unknowns, by=OTHER)
        d.put("metal apart", np.abs(f / h - 1).max(), by=OTHER)
    finer = (panels[0] + 2, panels[1] + 2)

    def models(p: CadPart) -> tuple[Wing, Wing, Wing]:
        """For the design, to judge it on a finer mesh, and with finer strips for the motions of the skin itself."""
        return Wing(P, S, p, S["shell"], panels), Wing(P, S, p, S["finer"], finer), Wing(P, S, p, S["shell"], S["strips"])
    w, fine, dense = models(part)
    even = np.full(6, 1e-3 * D["upper"] / 6)                                                        # 0, 45 and -45, all as thick
    with d.stage("plies, vibration, air"):
        lam, _ = Wing(P, S, part, S["metal"], panels).air.wing(even).modes(3)                    # the mesh that was held against solids
        d.put("ply bending", math.sqrt(lam[0]) / (2 * math.pi), "Hz")
        d.kept["ply bending on the mesh of the design"] = math.sqrt(w.air.wing(even).modes(3)[0][0]) / (2 * math.pi)
        d.put("ply bending by hand", bending_by_hand(P, even), "Hz", by=CLOSED)

        def moved_limits(q: np.ndarray) -> tuple[dict[str, float], bool]:
            """The limits on the mesh of the design, moved by what the finer one says of the wing ``q``, and whether that wing keeps them there."""
            a, b = w.told(q), fine.told(q)
            return ({"speed": P["required"] * a["speed"] / b["speed"], "tip": P["tip"] * a["tip"] / b["tip"]},
                    b["speed"] >= 0.995 * P["required"] and b["tip"] <= 1.005 * P["tip"])
        first = w.told(even)
        d.put("first speed", first["speed"], "m/s")
        d.put("first mass", 1e3 * first["mass"], "g")
        d.put("first tip", first["tip"], "m")
        w.limits, _ = moved_limits(even)
    enough = 1.03 * P["required"]
    with d.stage("thicker by one factor, as by hand"):
        lo, hi = 0.7, 2.2
        for _ in range(7):
            k = 0.5 * (lo + hi)
            lo, hi = (lo, k) if dense.scan(k * even)[0] >= enough and w.keeps(k * even) else (k, hi)
        hand = hi * even
        d.put("factor by hand", hi)
        d.put("mass by hand", 1e3 * w.told(hand)["mass"], "g")
        d.put("speed by hand", w.told(hand)["speed"], "m/s")
        d.put("lowest flutter of many motions by hand", dense.scan(hand)[0], "m/s")
    with d.stage("the thinnest plies that keep the speed"):
        least: dict[str, float] = {}
        start, tries, now, d.kept["turns"] = hand, 0, part, []
        for _ in range(S["turns"]):
            q_ = Wing(P, S, now, S["shell"], panels, least)
            q_.limits = w.limits
            low, high = np.array(q_.model.lower), np.array(q_.model.upper)
            study = q_.study()
            r = study.run(x0=np.clip((start - low) / (high - low), 0.0, 1.0), max_iter=S["iterations"], tol=1e-3)
            q, tries = low + r.x * (high - low), tries + study.n_evaluations
            now = design.make(thickness(q)).part()                                                  # other walls have other middles
            w, fine, dense = models(now)
            w.limits = dict(q_.limits)
            speed, hz, _, _ = dense.scan(q)
            limits, good = moved_limits(q)
            d.kept["turns"].append({"plies, half, mm": (1e3 * q).tolist(), "mass, g": 1e3 * float(r.final.values["mass"]), "lowest flutter of many motions, m/s": speed, "Hz": hz,
                                    "limits on the mesh of the design": dict(w.limits), "kept on the finer mesh": good})
            if speed >= enough and good:
                break
            w.limits, start = limits, q
            if speed < enough:
                # plates of one form flutter at a speed that goes with the square of their thickness: the upper skin gets a lower bound
                more = math.sqrt(1.01 * enough / speed)
                least = {k: float(more * v) for k, v in zip(q_.names, q, strict=True) if k.startswith("upper")}
                start = np.array([least.get(k, v) for k, v in zip(q_.names, q, strict=True)])
        d.put("designs that were looked at", tries)
        d.put("turns", len(d.kept["turns"]))
        d.put("feasible", float(r.feasible and speed >= enough and good))
        d.put("mass", 1e3 * float(r.final.values["mass"]), "g")
        d.put("mass ratio", d["mass"] / d["mass by hand"])
        final = thickness(q)
        d.kept["plies, half, mm"] = dict(zip(w.names, (1e3 * q).tolist(), strict=True))
        d.kept["walls, mm"] = final
    with d.stage("back in FreeCAD, and analysed again from there"):
        out = d.folder / "wing_final.FCStd"
        out.unlink(missing_ok=True)
        last = design.make(final, save=out).part()
        d.file(out)
        d.keep(last, "final")
        d.put("saved volume", FreeCadDesign(out).start.shape.one().volume, "mm3", by=OTHER)                                # type: ignore[union-attr]
        d.put("final volume by hand", by_hand({**D, **final})[0], "mm3", by=CLOSED)
        again = Wing(P, S, last, S["finer"], finer)
        want = np.array([final[k] for k in WALLS])
        d.put("thickness off", np.abs(again.middle.thickness - want[again.zone]).max(), "mm")
        t = again.told(q)
        d.put("final speed", t["speed"], "m/s")
        d.put("final speed is flutter", t["is flutter"])
        d.put("speed used", t["speed"] / P["required"])
        d.put("tip used", t["tip"] / P["tip"])
        d.kept["final frequencies"] = (np.sqrt(again.air.wing(q).modes(5)[0]) / (2 * math.pi)).tolist()
    with d.stage("every motion of the final wing"):
        speed, hz, k, f = Wing(P, S, last, S["finer"], S["strips"]).scan(q)
        d.put("lowest flutter of many motions", speed, "m/s")
        d.put("many motions used", speed / P["required"])
        d.kept["lowest flutter of many motions: Hz, reduced frequency"], d.kept["frequencies of many motions, Hz"] = [hz, k], f.tolist()
    with d.stage("another program for the air"):
        w = Wing(P, S, part, S["shell"], panels)
        ks, half, wing = np.array(P["frequencies"], float), 0.5 * w.chord, w.air.wing(hand)
        lam, Phi = wing.modes(S["modes"])
        slow = ks[ks <= 1.0]
        ours = lowest_in_scan(wing.forces(Phi, slow / half), slow, lam, P["air"], half, P["loss"])
        d.put("flutter", ours[0], "m/s")
        theirs = lowest_in_scan(by_panelaero(w, wing, Phi, slow, panels), slow, lam, P["air"], half, P["loss"])
        d.put("flutter by PanelAero", theirs[0], "m/s", by=OTHER)
        d.kept["flutter, Hz"] = [ours[1], theirs[1]]


if __name__ == "__main__":
    main("d2_composite_wing", run)
