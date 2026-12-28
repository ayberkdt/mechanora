"""Demonstrator A: an angle of sheet that carries an instrument box. The same part and the same load cases go from the
static stress over modes, a reduced model, random vibration and shock to fatigue and to a lighter design.

    python examples/demonstrators/a_equipment_support.py --reduced

Numbers and targets: ``a_equipment_support.yaml``. How the stages work: ``common.py``.
"""
from __future__ import annotations

import copy
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from common import CLOSED, OTHER, Demonstrator, in_calculix, main
from scipy.optimize import brentq, minimize

from toporlogy.configuration.analysis import read_analysis
from toporlogy.core.damping import StructuralLoss
from toporlogy.core.material_data import engineering_material
from toporlogy.core.random_vibration import PSD, dirlik_damage_rate, miles_rms, von_mises_form
from toporlogy.core.shock import half_sine
from toporlogy.execution.analyse import Outcome, run_analysis
from toporlogy.fem.base_motion import BaseMotion, base_motion
from toporlogy.fem.component_modes import join_parts, reduce_part
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.mesh.swing import at_instant
from toporlogy.fem.modal_analysis import ModalReport, modal_analysis, structural_model

G = 9806.65                                                                                           # mm/s²


class Support:
    """The analysis of the file with another thickness, height or cell size, and what the dynamics need of it."""

    def __init__(self, d: Demonstrator, size: float, thickness: float | None = None, height: float | None = None
                 ) -> None:
        spec = copy.deepcopy(d.part["analysis"])
        spec["mesh"]["size"] = size
        if thickness is not None:
            spec["part"]["thickness"] = float(thickness)
        if height is not None:
            spec["part"]["height"], spec["points"]["box"]["at"][2] = float(height), 0.5 * float(height)
        self.spec, self.d = spec, d
        self.outcome: Outcome = run_analysis(read_analysis(spec), lambda s: None)
        self.model = self.outcome.model
        self.yields = 1e-6 * engineering_material(spec["material"]["catalog"]).at("Fty")                         # MPa

    @property
    def mass(self) -> float:
        """Grams of sheet."""
        return float(1e6 * self.model.materials[0].rho * self.model.problem.geom.dV.sum())

    def static(self) -> tuple[float, float]:
        """Largest stress of the three cases and what the mesh misses of it, MPa."""
        c = self.outcome.summary["cases"]
        k = max(c, key=lambda q: c[q]["largest von Mises stress"])
        return float(c[k]["largest von Mises stress"]), float(c[k]["largest von Mises stress"] * c[k]["stress spread"])

    def modes(self, k: int = 14) -> ModalReport:
        return modal_analysis(structural_model(self.model), k)

    def shaken(self, axis: int, r: ModalReport, up_to: float = 1e4) -> BaseMotion:
        """Base acceleration along one axis; modes up to ``up_to`` Hz, the others with their static answer."""
        s = structural_model(self.model)
        use, lu = r.frequency < up_to, spla.splu(sp.csc_matrix(s.K))
        return base_motion(lambda b: np.asarray(lu.solve(b)), s.whole, s.rigid()[:, axis], s.free, r.eigenvalue[use],
                           r.modes[s.free][:, use], self.d.part["damping"], s.follow)

    def damage(self, r: ModalReport, psd: PSD) -> float:
        """Damage of the random load along the three axes, at the worst place, by Dirlik's formula for the stress that
        has the size of von Mises' one."""
        sn, total = self.d.part["sn"], 0.0
        C = (2.0 * sn["stress"]) ** sn["slope"] * sn["cycles"]                                     # ranges of stress
        V = von_mises_form(6)
        for axis in range(3):
            b = self.shaken(axis, r)
            states = at_instant(self.model, b.displacement, [f"q{i}" for i in range(b.displacement.shape[1])])
            S = np.stack([states.full_stress(c) for c in states.names], axis=-1)                 # (cells, points, 6, q)
            f = b.frequency[(b.frequency > 20.0) & (b.frequency < 2000.0)]
            f = np.unique(np.concatenate([np.geomspace(20.0, 2000.0, 1500), f]))
            q = b.coordinates(f)[0] * G
            w = np.zeros(len(f))
            w[1:] += 0.5 * np.diff(f)
            w[:-1] += 0.5 * np.diff(f)
            L = np.linalg.cholesky(V + 1e-12 * np.eye(6)).T
            T = np.einsum("ab,epbq->epaq", L, S).reshape(-1, 6, S.shape[-1])
            moments = []
            for order in (0, 1, 2, 4):
                Q = np.real((q * (w * psd(f) * f ** order)) @ q.conj().T)
                moments.append(np.einsum("nai,ij,naj->n", T, Q, T, optimize=True))
            m = np.stack(moments)
            i = int(np.argmax(m[0]))
            total += float(dirlik_damage_rate(m[:, i], C, sn["slope"])) * self.d.part["random_seconds"]
        return total


def run(d: Demonstrator) -> None:
    size, P = float(d.size["size"]), d.part
    psd = PSD(*np.array(P["random"], float).T)
    with d.stage("static"):
        a = Support(d, size)
        top, off = a.static()
        d.put("largest static stress", top, "MPa", error=off)
        d.put("static index", P["safety"] * top / a.yields, error=P["safety"] * off / a.yields)
        d.put("mass of the sheet", a.mass, "g")
        worst = 0.0
        for k, axis in (("x", 0), ("y", 1), ("z", 2)):
            assert a.outcome.solution is not None
            R = a.outcome.solution.reaction("seat", k)[0]
            W = (1e-6 * a.mass + 1.5e-3) * 147100.0
            worst = max(worst, abs(abs(R[axis]) / W - 1.0))
        d.put("reaction error", worst)
    with d.stage("another program"):
        sheet = {k: v for k, v in a.spec.items() if k != "points"}                    # it takes no body at a point
        told = in_calculix(sheet, d.folder)
        d.put("agrees in CalculiX", 1.0 if told["verdict"] == "AGREES" else 0.0, by=OTHER)
    with d.stage("modes"):
        r = a.modes()
        d.put("first frequency", r.frequency[0], "Hz")
        for i in range(1, 4):
            d.put(f"frequency {i + 1}", r.frequency[i], "Hz")
        on = r.frequency < 1e4
        free = np.maximum(r.total - r.held, 1e-300)[:3]
        d.put("carried mass", float(((r.participation[on, :3] ** 2).sum(axis=0) / free).min()))
        d.put("first frequency coarser", Support(d, 1.5 * size).modes(4).frequency[0], "Hz")
    with d.stage("reduced model"):
        s, p = structural_model(a.model), a.model.points["box"]
        face = (3 * a.model.nodes("web.left")[:, None] + np.arange(3)).ravel()
        dofs = np.intersect1d(face, s.free)                      # the six motions of the face that moves with the box
        small = join_parts([reduce_part(s, dofs, modes=6)], [])
        F = np.zeros((s.ndof, 1))
        F[p.first] = 1.0
        f = np.unique(np.concatenate([np.geomspace(20, 2000, 300), r.frequency[r.frequency < 2000]]))
        w = 2 * np.pi * f
        loss = StructuralLoss(2 * P["damping"])
        big = FrequencyResponse(s, loss).direct(w, F, F).value[0, 0]
        few = FrequencyResponse(small.model, loss).direct(w, F, F).value[0, 0]
        d.put("unknowns of all", s.free.size)
        d.put("unknowns of the reduced one", small.model.free.size)
        d.put("reduced difference", np.abs(big - few).max() / np.abs(big).max())
    with d.stage("shaken"):
        rows = [p.first + i for i in range(3)]
        for axis, name in enumerate("xyz"):
            b = a.shaken(axis, r)
            d.put(f"acceleration of the box along {name}, rms", b.rms(psd)[1][rows[axis]], "g")
        axis = int(np.argmax(r.participation[0, :3] ** 2))
        b = a.shaken(axis, r)
        one = BaseMotion(b.eigenvalue[:1], b.zeta[:1], b.effective_mass[:1], b.total_mass,
                         b.displacement[:, [0, 0]] * [1, 0], b.acceleration[:, [0, 0]] * [1, 0])
        gain = abs(one.acceleration[rows[axis], 0])
        d.put("first mode rms", one.rms(psd)[1][rows[axis]], "g")
        d.put("miles rms", gain * miles_rms(b.frequency[0], b.quality[0], psd(b.frequency[:1])[0]), "g", by=CLOSED)
        dt = 2e-5
        pulse = np.concatenate([half_sine(P["shock"]["peak"], 1e-3 * P["shock"]["milliseconds"], dt), np.zeros(4000)])
        d.put("shock in time", np.abs(b.history(pulse, dt, [rows[axis]])).max(), "g")
        d.put("shock by the sum of spectra", b.shock(pulse, dt, "abs")[1][rows[axis]], "g")
        d.put("random damage", a.damage(r, psd))
    with d.stage("lighter"):
        lim, coarse = P["lighter"], 6.0
        seen: dict[tuple[float, ...], tuple[float, float, float]] = {}

        def at(x: np.ndarray) -> tuple[float, float, float]:
            """mass over the first one, first frequency over the wanted one, static index."""
            key = tuple(np.round(x, 9))
            if key not in seen:
                q = Support(d, coarse, x[0], x[1])
                t, e = q.static()
                seen[key] = (q.mass / a.mass, float(q.outcome.frequencies[0]) / lim["f1"],
                             P["safety"] * (t + e) / q.yields)
            return seen[key]
        box: Any = [lim["thickness"], lim["height"]]
        res = minimize(lambda x: at(x)[0], [8.0, 80.0], method="SLSQP", bounds=box,
                       options={"eps": 0.02, "ftol": 1e-6, "maxiter": 20}, constraints=[
                           {"type": "ineq", "fun": lambda x: at(x)[1] - 1.0},
                           {"type": "ineq", "fun": lambda x: 1.0 - at(x)[2]}])
        d.put("designs looked at", len(seen))
        d.put("thickness", res.x[0], "mm")
        d.put("height", res.x[1], "mm")
        best = Support(d, size, *res.x)
        t, e = best.static()
        d.put("lighter mass", best.mass / a.mass)
        d.put("lighter frequency", best.outcome.frequencies[0] / lim["f1"])
        d.put("lighter index", max(P["safety"] * (t + e) / best.yields, best.damage(best.modes(), psd)))
        same = brentq(lambda x: at(np.array([x, 90.0]))[1] - 1.0, *lim["thickness"], xtol=1e-3)
        d.put("baseline mass", at(np.array([same, 90.0]))[0] / at(res.x)[0])


if __name__ == "__main__":
    main("a_equipment_support", run)
