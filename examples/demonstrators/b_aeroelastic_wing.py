"""Demonstrator B: the plate wing of ``examples/foundations/tailored_wing.py`` from its plies over steady air to
divergence, flutter and a gust, with the lay-ups that the design found.

    python examples/demonstrators/b_aeroelastic_wing.py --reduced

Numbers and targets: ``b_aeroelastic_wing.yaml``. How the stages work: ``common.py``.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from common import CLOSED, OTHER, Demonstrator, NotInstalled, main

from toporlogy.fem.aeroelastic import TypicalSection
from toporlogy.fem.flexible_wing import StripAir
from toporlogy.fem.lifting_surface import LiftingSurface
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.flutter import DesignedWing
from toporlogy.optimization.laminate_design import DesignVariable, LaminateModel, LayUp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "foundations"))
import tailored_wing as tw  # noqa: E402

RHO = tw.AIR


def numbers(d: Demonstrator, kind: str) -> dict[str, Any]:
    """A frozen design in the form that the example has."""
    given = d.part["designs"][kind]
    names = tw.wing(kind)[0].names
    return {"kind": kind, "p": np.array([given[n] * (1.0 if n.startswith("angle") else 1e-3) for n in names])}


def without_sweep(p: np.ndarray, mesh: tuple[int, int], strips: int) -> tuple[Any, Any, float]:
    """The same plies on a wing that stands across the wind, with strips of air: all of them meet a gust at once. Its
    mesh, the wing, and its lowest critical speed, which is lower than that of the wing it was designed for."""
    m = flat_rectangle(tw.CHORD, tw.SPAN, mesh[1], mesh[0])
    held = (6 * m.node_sets["bottom"][:, None] + np.arange(6)).ravel()
    middle = m.nodes[m.facets].mean(axis=1)[:, 1]
    ups = [LayUp(tw.layers("tailored", h), symmetric=True) for h in (1, 2)]
    v = [DesignVariable(n, *((-90.0, 90.0) if n.startswith("angle") else (tw.THINNEST, tw.THICKEST)))
         for n in sorted({n for y in ups for n in y.names})]
    model = LaminateModel(m, ups, v, held, np.where(middle < 0.5 * tw.SPAN, 0, 1), axis=(0.0, 1.0, 0.0))
    air = StripAir(np.linspace(0.0, tw.SPAN, strips + 1), 0.0, tw.CHORD)
    d = DesignedWing(model, air, RHO, np.linspace(8.0, 60.0, 10), 8)
    return m, d.wing(p), float(d.search(p).speeds[0].speed)


def flutter_with_panelaero(wing: Any, near: Any) -> tuple[float, float]:
    """(speed, frequency) of the neutral motion next to ``near`` with the kernel of another team (PanelAero)."""
    try:
        from panelaero import DLM
    except ImportError as e:
        raise NotInstalled("PanelAero is not installed") from e
    from scipy.optimize import brentq
    t = math.tan(math.radians(tw.SWEEP))
    whole = LiftingSurface.wing([(-tw.SPAN, tw.SPAN * t, tw.CHORD), (0, 0, tw.CHORD), (tw.SPAN, tw.SPAN * t, tw.CHORD)],
                                4, 16, mirror=0)
    half = wing.air.surface
    lam, Phi = wing.modes(6)
    P = half.points(0.25)[:, :2]
    order = [int(np.argmin(np.abs(P - [x, abs(y)]).sum(axis=1))) for x, y in whole.points(0.25)[:, :2]]
    slope, act = (wing.R @ Phi)[order], (wing.L @ Phi)[order]
    up = (wing.lifts(half.points(0.75)) @ Phi)[order]
    n, zero = len(whole), np.zeros(len(whole))
    grid = {"n": n, "A": whole.area, "l": whole.chord, "N": np.tile([0.0, 0.0, 1.0], (n, 1)),
            "offset_P1": np.column_stack([whole.x1 + 0.25 * whole.c1, whole.y1, zero]),
            "offset_P3": np.column_stack([whole.x2 + 0.25 * whole.c2, whole.y2, zero]),
            "offset_l": whole.points(0.25), "offset_j": whole.points(0.75), "offset_k": whole.points(0.5)}
    b, right = 0.5 * tw.CHORD, whole.y > 0

    def value(k: float) -> complex:
        """1/ω² of the motion next to the one looked for, at the reduced frequency k."""
        x = k / b
        Q = -DLM.calc_Qjj(grid, 0.0, x, method="quartic")
        A = act[right].T @ (whole.area[:, None] * (Q @ (slope + 1j * x * up)))[right]
        v = np.linalg.eigvals(np.linalg.solve(np.diag(lam), np.eye(6) + 0.5 * RHO * (b / k) ** 2 * A))
        return complex(v[np.argmin(np.abs(v - 1.0 / near.omega ** 2))])
    k0 = near.omega * b / near.speed
    k = float(brentq(lambda q: value(q).imag, 0.85 * k0, 1.15 * k0, xtol=1e-10))
    w = 1.0 / math.sqrt(value(k).real)
    return w * b / k, w


def run(d: Demonstrator) -> None:
    P, S = d.part, d.size
    with d.stage("airfoil on two springs"):
        s = P["section"]
        c = TypicalSection.of(s["m"], s["S"], s["I"], s["a"], s["wh"], s["wt"], b=s["b"], rho=RHO).in_stream().flutter(
            RHO, np.linspace(20.0, 200.0, 10)).first
        d.put("section speed", c.speed, "m/s")
        d.put("section reference", P["section_speed"], "m/s", by=CLOSED)
    with d.stage("plies"):
        coupling = {}
        for kind in ("balanced", "tailored"):
            q = numbers(d, kind)
            D = np.asarray(tw.wing(kind)[0].sections(q["p"])[0].D)
            coupling[kind] = abs(D[0, 2]) / D[0, 0]
            d.put(f"D16 over D11, {kind}", coupling[kind])
        d.put("coupling ratio", coupling["balanced"] / coupling["tailored"])
    q = numbers(d, "tailored")
    speed = P["flown"] * P["required"]
    model, air = tw.wing("tailored", tuple(S["mesh"]), tuple(S["panels"]), S["modes"])
    wing = air.wing(q["p"])
    with d.stage("steady air"):
        w = wing.deflected(0.5 * RHO * speed ** 2, math.radians(P["alpha"]))
        free = wing.s.on_free(w.u)
        d.put("lift", w.total, "N")
        d.put("work of the air", float(w.lift @ (wing.L @ free)), "J")
        d.put("twice the energy", float(free @ (wing.s.K @ free)), "J")
        d.put("tip of the wing in steady air", float(np.abs(w.u[2::6]).max()), "m")
    with d.stage("critical speeds"):
        fine = {}
        for kind in P["designs"]:
            fine[kind] = tw.again(numbers(d, kind), tuple(S["mesh"]), tuple(S["panels"]), S["modes"])
            d.put(f"mass, {kind}", 1e3 * fine[kind]["mass"], "g")
            d.put(f"lowest speed, {kind}", fine[kind]["speeds"][0][1], "m/s")
        half = tuple(max(int(v) // 2, 3) for v in S["mesh"]), (max(S["panels"][0] // 2, 3), S["panels"][1] // 2)
        d.put("tailored speed", fine["tailored"]["speeds"][0][1] / P["required"])
        d.put("tailored speed coarser", tw.again(q, *half, max(S["modes"] // 2, 3))["speeds"][0][1] / P["required"])
        d.put("tailored tip", fine["tailored"]["tip"] / P["tip"])
        d.put("mass ratio", fine["tailored"]["mass"] / fine["balanced"]["mass"])
        found = air.search(q["p"])
        f = next(c for c in found.speeds if c.kind == "flutter")
        d.put("tailored flutter", f.speed, "m/s")
        d.put("flutter frequency", f.omega / (2 * math.pi), "Hz")
    with d.stage("motions one by one"):
        a = wing.in_stream(6)
        U = np.linspace(8.0, 0.995 * min(P["required"], found.speeds[0].speed), 12)
        d.put("doubtful counts", sum(not a.roots(float(u), RHO).certain for u in U))
        d.put("largest growth", np.nanmax(a.follow(RHO, U).p.real), "1/s")
    with d.stage("after a push"):
        T, tip = 2 * math.pi / f.omega, int(np.argmax(model.shell.mesh.nodes[:, 1]))
        push = 1e-3 * wing.s.on_all(wing.modes(6)[1])[6 * tip + 2]                         # 1 mNs across the tip
        t = np.linspace(0.0, 40 * T, 1601)
        for part, name in ((0.95, "push below"), (1.05, "push above")):
            r = np.abs(a.response(part * f.speed, RHO, t, start=(np.zeros(6), push)).q)
            d.put(name, r[1067:].max() / r[400:800].max())
    with d.stage("gust"):
        g = P["gust"]
        flat, straight, first = without_sweep(q["p"], tuple(S["mesh"]), S["panels"][1])
        slow = P["flown"] * d.put("lowest speed without sweep", first, "m/s")
        tip = int(np.argmax(flat.nodes[:, 1]))
        H = g["chords"] * tw.CHORD / slow
        t = np.linspace(0.0, 6 * H, 2401)

        def shape(x: Any) -> np.ndarray:
            return np.where(x < H, 0.5 * g["speed"] * (1 - np.cos(2 * math.pi * np.asarray(x) / H)), 0.0)
        for k, name in ((8, "gust tip"), (16, "gust tip more modes")):
            r = straight.in_stream(k).response(slow, RHO, t, gust=shape)
            Phi = straight.s.on_all(straight.modes(k)[1])[6 * tip + 2]
            d.put(name, np.abs(r.q @ Phi).max(), "m")
            if k == 8:
                E, work, lost = r.energy.T
                d.put("gust energy", np.abs(E - work + lost).max() / np.abs(work).max())
    with d.stage("another program"):
        small = tw.wing("tailored")[1]
        own = next(c for c in small.search(q["p"]).speeds if c.kind == "flutter")
        d.put("tailored flutter", own.speed, "m/s")
        U1, w1 = flutter_with_panelaero(small.wing(q["p"]), own)
        d.put("panelaero flutter", U1, "m/s", by=OTHER)
        d.put("panelaero frequency", w1 / (2 * math.pi), "Hz", by=OTHER)
    if S["optimize"]:
        with d.stage("designs found again"):
            for kind in ("balanced", "tailored"):
                e = tw.lightest(kind)
                d.put(f"mass found, {kind}", 1e3 * e["mass"], "g")
                d.put(f"lowest speed of it, {kind}", tw.again(e)["speeds"][0][1], "m/s")


if __name__ == "__main__":
    main("b_aeroelastic_wing", run)
