"""What the benchmarks of ``science/benchmarks`` calculate (``docs/foundations/prereg/FD_V02_benchmarks.md``).

A case is a function of the numbers of geometry, material and loads in SI units, the numbers of one level (how fine),
its options in words and a generator of random numbers. It gives back what it calculated, in SI units. It never sees the
reference, the metric or the limit: those stay in the manifest (:mod:`toporlogy.configuration.benchmarks`), and
:mod:`toporlogy.execution.benchmark_runs` compares.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg  # noqa: F401 - sp.linalg

from toporlogy.core.constitutive import StateStore, drive_material_point
from toporlogy.core.digest import digest
from toporlogy.core.drawing import Outline, path
from toporlogy.core.linear_elastic import isotropic_moduli
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.execution.independent_codes import scikit_fem_elasticity
from toporlogy.fem.element_checks import check_element, mesh_element
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.stability import buckling
from toporlogy.fem.modal_analysis import StructuralModel
from toporlogy.fem.resonance import band_peak
from toporlogy.solvers.dynamic_stiffness import SingularDynamicStiffness

__all__ = ["CASES", "Calculated", "Case"]


@dataclass(frozen=True)
class Calculated:
    """``values`` in SI units by the names of the manifest; number of ``unknowns`` and digest of the ``model``."""

    values: dict[str, float]
    unknowns: int = 0
    model: str = ""
    notes: tuple[str, ...] = ()


Numbers = Mapping[str, float]
Case = Callable[[Numbers, Numbers, Mapping[str, str], np.random.Generator], Calculated]


def bar_in_tension(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """A bar of square section that is held at x = 0 along its axis and pulled at the other end. ``length_unit``: the
    calculation is made in this unit of length (in metres) and newtons, and turned back into SI units."""
    u = level.get("length_unit", 1.0)
    L, a, E = p["L"] / u, math.sqrt(p["A"]) / u, p["E"] * u * u
    mesh = box(int(level["cells"]), 1, 1, L, a, a, element=words.get("element", "H8"))
    m = ElasticModel(mesh, Elastic(E, p["nu"]))
    m.fix("left", "x").fix("bottom", "y").fix("back", "z").force("right", [p["F"], 0.0, 0.0])
    s = m.solve()
    end, sigma = m.facets("right"), s.stress()
    mean = m.problem.traction(end, np.array([1.0, 0.0, 0.0])) / a ** 2
    force, _ = s.reaction("left")
    return Calculated({"elongation": float(mean @ s.vector()) * u,
                       "stress": float((sigma[..., 0] * m.problem.geom.dV).sum()) / (L * a * a) / u ** 2,
                       "stress_deviation": float(np.abs(sigma - [p["F"] / a ** 2, 0, 0, 0, 0, 0]).max()) / u ** 2,
                       "energy": s.energy() * u, "reaction": float(force[0])}, m.n, m.fingerprint())


def hole_in_a_plate(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """A quarter of a square plate with a round hole, pulled at two sides; ``width``: half width over the radius;
    ``cells``: along the quarter of the hole. Plane stress."""
    a, W = p["a"], level["width"] * p["a"]
    o = Outline(path((a, 0.0), {"to": (W, 0.0), "name": "low"}, {"to": (W, W), "name": "right"},
                     {"to": (0.0, W), "name": "top"}, {"to": (0.0, a), "name": "side"},
                     {"to": "start", "centre": (0.0, 0.0), "clockwise": True, "name": "hole"}))
    mesh = mesh_outline(o, W / 8.0, words.get("element", "T6"), near={"hole": 0.5 * math.pi * a / level["cells"]},
                        growth=0.2)
    m = ElasticModel(mesh, Elastic(p["E"], p["nu"])).fix("low", "y").fix("side", "x")
    s = recover_stress(m.traction("right", [p["pull"], 0.0]).solve()).nodal()

    def at(x: float, y: float) -> np.ndarray:
        return np.asarray(s[int(np.argmin(np.hypot(mesh.points[:, 0] - x, mesh.points[:, 1] - y)))])
    return Calculated({"peak": float(at(0.0, a)[0]), "opposite": float(at(a, 0.0)[1]),
                       "at_the_free_edge": float(np.abs(at(0.0, a)[1:]).max())}, m.n, m.fingerprint())


def slab_and_held_bar(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """Heat through a slab with two given temperatures, and a bar that is warmed while its ends are held (its sides are
    free), or while it is free."""
    n, L, H = int(level["cells"]), p["L"], p["H"]
    plane = rectangle(2 * n, n, L, H, element=words.get("plane", "Q4"))
    heat = HeatModel(plane, p["k"], H).held("left", p["T_left"]).held("right", p["T_right"]).solve()
    q = heat.flux()
    middle = np.isclose(plane.points[:, 0], 0.5 * L)
    solid = box(2 * n, n, n, L, H, H, element=words.get("solid", "H8"))

    def warmed(held: bool) -> tuple[ElasticModel, np.ndarray, np.ndarray]:
        m = ElasticModel(solid, Elastic(p["E"], p["nu"], alpha=p["alpha"])).fix("left", "x")
        m.fix("bottom", "y").fix("back", "z").temperature(p["warming"])
        s = (m.fix("right", "x") if held else m).solve()
        return m, s.stress(), s.displacement()
    m, sigma, _ = warmed(True)
    _, free, moved = warmed(False)
    end = np.isclose(solid.points[:, 0], L)
    mean = float(q[..., 0].mean())
    return Calculated({"flux": mean, "flux_deviation": float(np.abs(q - [mean, 0.0]).max()),
                       "middle": float(heat.T[middle].mean()), "heat_balance": heat.balance,
                       "held_stress": float(sigma[..., 0].mean()),
                       "held_across": float(np.abs(sigma[..., 1:]).max()), "free_stress": float(np.abs(free).max()),
                       "free_expansion": float(moved[end, 0].mean())}, plane.n_nodes + m.n, m.fingerprint())


def metal_pulled_and_released(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator
                              ) -> Calculated:
    """A point of an elastic, perfectly plastic metal (von Mises) without stress across: half the strain at yield, then
    ``steps`` steps to ``times`` the strain at yield, one step back by half the strain at yield, and from there to zero
    stress."""
    el = isotropic_moduli(E=p["E"], nu=p["nu"])
    law = PhysicalJ2(el.K, el.G, p["yield_stress"])
    store = StateStore(law, 1)
    n, first = int(level["steps"]), p["yield_stress"] / p["E"]
    top, tol = p["times"] * first, 1e-10 * p["yield_stress"]
    strain, none = np.zeros((n + 2, 6)), np.zeros((n + 2, 6))
    strain[:, 0] = [0.5 * first, *np.linspace(0.5 * first, top, n + 1)[1:], top - 0.5 * first]
    go = drive_material_point(law, strain, none, [True, *[False] * 5], tol=tol, store=store)
    back = drive_material_point(law, none[:1], none[:1], np.zeros(6, bool), tol=tol, store=store, strain0=go.strain[-1])
    s, e = go.stress[:, 0], go.strain[:, 0]
    return Calculated({"slope": float(s[0] / e[0]), "plateau": float(s[n]),
                       "unloading_slope": float((s[n] - s[n + 1]) / (e[n] - e[n + 1])),
                       "strain_left": float(back.strain[0, 0]), "plastic_strain": float(go.states[n]["alpha"][0]),
                       "dissipation": float(np.sum(go.dissipation)),
                       "across": float(np.abs(go.stress[:, 1:]).max())}, 0, digest(law.name, el.K, el.G, law.sy))


def oscillator(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """A mass on a spring and a damper along x, driven by a harmonic force; it is held by stiffer springs across, which
    take no part. ``omega``: the circular frequency at which amplitude and phase are given."""
    K, M = sp.diags([p["k"], 9.0 * p["k"], 16.0 * p["k"]], format="csr"), sp.identity(3, format="csr") * p["m"]
    s = StructuralModel(K, sp.csr_matrix(M), sp.csr_matrix(M), np.arange(3), np.zeros((1, 3)), 3)
    free, damped = FrequencyResponse(s), FrequencyResponse(s, viscous=p["c"] * sp.identity(3, format="csr"))
    w = level["omega"]
    H = complex(damped.direct(w, 0, 0).value[0, 0, 0]) * p["F"]
    natural = math.sqrt(float(free.modes(1).lam[0]))
    x, a = (band_peak(damped, 0, 0, 0.2 * natural, 3.0 * natural, kind, rtol=1e-9) for kind in ("displacement",
                                                                                              "acceleration"))
    try:
        free.direct(natural, 0, 0)
        refused = 0.0
    except SingularDynamicStiffness:
        refused = 1.0
    return Calculated({"natural": natural, "frequency": natural / (2.0 * math.pi), "amplitude": abs(H),
                       "phase": math.atan2(H.imag, H.real), "peak": x.value * p["F"], "peak_at": x.at,
                       "acceleration_peak_at": a.at, "refused_without_damping": refused}, 3, digest(K, M, p["c"]))


def cantilever(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """A clamped bar with a rectangular section, b along the global y and h along z, and a small force at its end, once
    along z (bending across h) and once along y. ``members`` along it. Without deformation by shear for the values of
    the elementary theory, with it for ``shear_part``; the lowest frequency is that of bending across h."""
    n, L, F = int(level["members"]), p["L"], p["F"]
    X = np.column_stack([np.linspace(0.0, L, n + 1), np.zeros((n + 1, 2))])
    members = np.column_stack([np.arange(n), np.arange(1, n + 1)])

    def frame(shear: bool) -> Frame:
        f = Frame(X, members, Section.rectangle(p["b"], p["h"]), Elastic(p["E"], p["nu"], rho=p["rho"]), up=(0, 0, 1),
                  shear=shear).fix(0)
        return f.force(n, [0.0, 0.0, F], case="across h").force(n, [0.0, F, 0.0], case="across b")
    thin, thick = frame(False), frame(True)
    s, t = thin.solve(), thick.solve()
    force, moment = s.reaction(0, "across h")
    tip = float(s.displacement("across h")[-1, 2])
    return Calculated({"deflection": tip, "deflection_across_b": float(s.displacement("across b")[-1, 1]),
                       "slope": -float(s.rotation("across h")[-1, 1]), "reaction": float(force[2]),
                       "moment": float(moment[1]), "stress": s.largest_stress("across h")[0],
                       "shear_part": float(t.displacement("across h")[-1, 2]) - tip,
                       "frequency": float(thin.modes(1)[0][0])}, thin.n, thin.fingerprint())


def pinned_column(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """A solid bar, b along y and h along z, between two ends that can turn about every axis across it, pressed with one
    newton: the factors at which it buckles are forces. ``cells`` along the bar. The ends move as rigid faces with a
    point in their middle."""
    n, L = int(level["cells"]), p["L"]
    mesh = box(n, 1, 1, L, p["b"], p["h"], element=words.get("element", "T10"))
    m = ElasticModel(mesh, Elastic(p["E"], p["nu"])).remote("foot", "left").remote("head", "right")
    m.fix_remote("foot", ["ux", "uy", "uz", "rx"]).fix_remote("head", ["uy", "uz"])
    m.load_remote("head", [-1.0, 0.0, 0.0], case="push").load_remote("head", [1.0, 0.0, 0.0], case="pull")
    s = m.solve()
    b, t = buckling(s, "push", 3), buckling(s, "pull", 1)
    way = np.abs(b.shapes).max(axis=0)                                                       # (direction, shape)
    return Calculated({"weak": float(b.factors[0]), "strong_and_weak": float(b.factors[1]),
                       "third": float(b.factors[2]), "bends_across_h": float(way[2, 0] > 100.0 * way[1, 0]),
                       "none_missed": float(b.counted is True), "pulled": float(len(t.factors)),
                       "turned_around": float(t.reverse or 0.0)}, m.n_total, m.fingerprint())


CELLS = ("Q4", "Q9", "T3", "T6", "H8", "T4", "T10")


def patch_of_every_cell(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """Distorted patches whose outside follows a constant strain (for quadratic cells also a pure bending): the largest
    error inside, and the largest error of the energy, over plane stress and plane strain or in space."""
    values: dict[str, float] = {}
    unknowns = 0
    for name in CELLS:
        for physics in ("plane stress", "plane strain") if get(name).dim == 2 else ("solid",):
            case = replace(mesh_element(name, physics), errors=None)
            found = check_element(case)
            for key, check in (("patch", "exact states"), ("energy", "energy"), ("motions", "no other motion")):
                v = found[check].value
                values[f"{key}_{name}"] = max(values.get(f"{key}_{name}", 0.0), math.inf if v is None else v)
            unknowns += get(name).dim * len(case.points)
    return Calculated(values, unknowns, digest(*CELLS))


def orders_of_every_cell(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator) -> Calculated:
    """Errors of a smooth problem on distorted cells; ``plane``, ``brick``, ``tet4``, ``tet10``: cells along a side."""
    values = {}
    for name in CELLS:
        key = {"H8": "brick", "T4": "tet4", "T10": "tet10"}.get(name, "plane")
        case = mesh_element(name, "plane strain" if get(name).dim == 2 else "solid")
        assert case.errors is not None
        for norm, e in case.errors(int(level[key])).items():
            values[f"{norm}_{name}"] = e
    return Calculated(values, 0, digest(*CELLS))


def every_cell_in_scikit_fem(p: Numbers, level: Numbers, words: Mapping[str, str], rng: np.random.Generator
                             ) -> Calculated:
    """The same distorted meshes under their weight, held at one side, here and in scikit-fem: largest difference of the
    displacements over the largest displacement, and of the stiffness matrices in the norm of Frobenius."""
    values: dict[str, float] = {}
    version, unknowns = "", 0
    for name in CELLS:
        dim = get(name).dim
        m = rectangle(4, 3, 1.2, 0.9, element=name) if dim == 2 else box(3, 2, 2, 1.0, 0.8, 0.7, element=name)
        m = perturb(m, 0.06, seed=int(level["seed"]))
        D = Elastic(p["E"], p["nu"]).matrix(dim, "strain")
        body = np.array([p["b1"], p["b2"], p["b3"]])[:dim]
        held = m.nodes_where(lambda X: X[:, 0] < 1e-9)
        there, K, version = scikit_fem_elasticity(m, D, body, held)
        mine = ElasticProblem(m, D)
        here = mine.solve(mine.body_force(body), Dirichlet.fixed(m.dofs(held))).u[:, 0].reshape(-1, dim)
        values[f"motion_{name}"] = float(np.abs(here - there).max() / np.abs(there).max())
        values[f"stiffness_{name}"] = float(sp.linalg.norm(mine.K - K) / sp.linalg.norm(K))
        unknowns += mine.ndof
    return Calculated(values, unknowns, digest(*CELLS), (version,))


CASES: dict[str, Case] = {f.__name__: f for f in (
    bar_in_tension, cantilever, pinned_column, hole_in_a_plate, slab_and_held_bar, metal_pulled_and_released,
    oscillator, patch_of_every_cell, orders_of_every_cell, every_cell_in_scikit_fem)}
"""The cases by their names, as ``run.case`` of a manifest calls them."""
