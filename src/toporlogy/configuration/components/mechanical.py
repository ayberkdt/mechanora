"""Component constructors: mechanical design: fail-safe compliance and the damage check of a finished design, harmonic
response, and the random-vibration check of a finished design."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration import units
from toporlogy.configuration.helpers import _case_weights, _density, _vector, checked_selector
from toporlogy.configuration.registry import BuildContext, ConfigError, register

PROTECT = ("loads", "supports")
STANDARD_GRAVITY = 9.80665              # m/s², exact by definition (CGPM 1901)


def _patches(ctx: BuildContext, size: Any, stride: Any, protect: Any) -> Any:
    """Damage patches of the config: loaded nodes (and supported nodes, on request) keep at least one element."""
    from toporlogy.fem.elastic import Elasticity
    from toporlogy.optimization.fail_safe import damage_patches
    if type(ctx.physics) is not Elasticity:
        raise ValueError("fail-safe analysis needs physics elasticity")
    names = [protect] if isinstance(protect, str) else list(protect or ())
    if unknown := set(names) - set(PROTECT):
        raise ValueError(f"protect: {sorted(unknown)} unknown; choose from {PROTECT}")
    dim, F = ctx.domain.dim, ctx.bc.F("all")
    nodes = np.flatnonzero(np.any(F != 0, axis=1)) // dim if "loads" in names else np.empty(0, int)
    if "supports" in names:
        nodes = np.concatenate([nodes, np.asarray(ctx.fixed, int) // dim])
    return damage_patches(ctx.domain, size, stride, nodes)


def _gravity(ctx: BuildContext, given: float | None) -> float:
    """g in the model's units: the given value, else the standard value converted by the ``units`` section."""
    if given is not None:
        return float(given)
    spec = ctx.config.get("units")
    if spec is None:
        raise ValueError("a spectrum in g²/Hz needs the units section, or gravity (g in the model's units; 1 for a "
                         "spectrum in the model's own acceleration units)")
    try:
        return units.UnitSystem.from_config(spec).from_si(STANDARD_GRAVITY, (1, 0, -2, 0))
    except units.UnitError as e:
        raise ConfigError(str(e), "units") from None


def _binary(study: Any, res: Any, volume: Any, threshold: float) -> tuple[np.ndarray, str]:
    """0/1 design as in ``discrete_check``: at the bound of the volume constraint, a given volume or a threshold."""
    from toporlogy.optimization.benchmark import binarize
    from toporlogy.optimization.responses import Volume
    vol = next((float(c.upper) for c in study.constraints if type(c.response) is Volume
                and not c.response.weighted), None) if volume == "constraint" else volume
    x = binarize(res.xphys, study.domain, None if vol is None else float(vol), float(threshold))
    return x, f"0/1 at threshold {float(threshold):g}" if vol is None else f"0/1 at volume {float(vol):g}"


def _mass_law(ctx: BuildContext, mass: str) -> Any:
    from toporlogy.optimization.dynamics import LinearMass, TwoRangeMass
    if mass not in ("linear", "two_range"):
        raise ValueError(f'mass: linear | two_range, got "{mass}"')
    return (LinearMass if mass == "linear" else TwoRangeMass)(ctx.domain, rho0=_density(ctx, "vibration"))


def _load_mass(ctx: BuildContext, model: Any, added_mass: float, added_mass_at: Any) -> Any:
    """Spread the carried (non-structural) mass over the selected nodes of a modal model."""
    if added_mass:
        if added_mass_at is None:
            raise ValueError("added_mass needs added_mass_at (a selector)")
        nodes = np.asarray(checked_selector(ctx, added_mass_at, "added_mass_at").select(ctx.domain), np.int64)
        model.add_point_mass(nodes.tolist(), float(added_mass) / len(nodes))
    return model


def _harmonic_model(ctx: BuildContext, mass: str, loss_factor: float, alpha: float, beta: float,
                    added_mass: float = 0.0, added_mass_at: Any = None) -> Any:
    from toporlogy.fem.elastic import Elasticity
    from toporlogy.fem.harmonic import Damping, HarmonicElasticity
    if type(ctx.physics) is not Elasticity:
        raise ValueError("harmonic response needs physics elasticity")
    model = HarmonicElasticity(ctx.domain, ctx.physics.fixed, nu=float(ctx.material["nu"]),
                               damping=Damping(float(loss_factor), float(alpha), float(beta)),
                               mass=_mass_law(ctx, mass), element=ctx.physics.element)
    _load_mass(ctx, model.modal, added_mass, added_mass_at)
    return model


def _millimetre(ctx: BuildContext) -> float:
    """One millimetre in the model's length unit (named threads need the ``units`` section)."""
    spec = ctx.config.get("units")
    if spec is None:
        raise ValueError("a named thread (M6) needs the units section; without it give thread: [diameter, pitch]")
    return 1e-3 / units.UnitSystem.from_config(spec).length


def support_reaction(study: Any, E: np.ndarray, nodes: np.ndarray, centre: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(forces, moments), each (n_cases, 3): what the part puts on the supports at ``nodes`` for moduli ``E`` of the
    active elements, moments about ``centre``. Elements in the thickness direction are included (2-D: per part)."""
    ph, d = study.physics, study.domain
    F = np.asarray(study.F, float)
    U = ph.solve_numpy(E, F)
    fe = (ph.geom * np.asarray(E))[:, None, None] * np.einsum("ab,ebc->eac", ph.KE, U[ph.edof])
    R = np.stack([np.bincount(ph.edof.ravel(), weights=fe[:, :, c].ravel(), minlength=d.ndof)
                  for c in range(F.shape[1])], axis=1) - F                        # force of the support on the part
    X, dim = np.zeros((len(nodes), 3)), d.dim
    X[:, :dim] = np.asarray(d.node_coords(), float)[nodes]
    f = np.zeros((F.shape[1], len(nodes), 3))
    for k in range(dim):
        f[:, :, k] = -R[dim * nodes + k].T
    return f.sum(axis=1), np.cross(X - centre, f).sum(axis=1)


def register_mechanical() -> None:
    """Register the mechanical-design components."""

    def fail_safe_compliance(ctx: BuildContext, size: Any, stride: Any = None, protect: Any = ("loads",),
                             loss: float = 1.0, floor: float = 1e-9, aggregate: str = "pnorm",
                             parameter: float | None = 12.0, weights: list | None = None, scale: float = 1.0) -> Any:
        """Worst compliance after the loss of any one patch of size elements per axis (every stride elements; null =
        no overlap): fail-safe design, local damage model. loss: share of the stiffness lost in the patch; floor:
        modulus left at loss 1, relative to material.E0; protect: loads, supports (nodes that keep an element);
        aggregate: pnorm | ks | max | … over the damage cases. One factorisation per damage case and evaluation
        (optimization.fail_safe)."""
        from toporlogy.optimization.fail_safe import FailSafeCompliance
        return FailSafeCompliance(_patches(ctx, size, stride, protect), float(loss),
                                  float(floor) * float(ctx.material["E0"]), aggregate, parameter,
                                  _case_weights(ctx, weights), scale)

    def damage_check(ctx: BuildContext, size: Any, stride: Any = None, protect: Any = ("loads",), loss: float = 1.0,
                     floor: float = 1e-9, volume: Any = "constraint", threshold: float = 0.5,
                     max_ratio: float | None = None) -> Any:
        """Damage tolerance of the finished 0/1 design: compliance after the loss of each patch over the intact one.
        volume, threshold: how the design is made 0/1, as in discrete_check. Writes damage_check.json (corner cell and
        ratio of every patch). Fails when the worst ratio is above max_ratio (null = information only)."""
        import torch

        from toporlogy.optimization.fail_safe import damage_scan
        patches = _patches(ctx, size, stride, protect)
        E0 = float(ctx.material["E0"])

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            E = study.interp(torch.as_tensor(np.asarray(x, float))).detach().numpy().ravel()[d.active_elements]
            r = damage_scan(study.physics, E, np.asarray(study.F), patches, loss=float(loss), E_floor=float(floor) * E0)
            ratio = r["compliance"] / float(r["intact"])
            worst = int(np.argmax(ratio))
            rows = [{"corner": [int(v) for v in c], "ratio": float(q)}
                    for c, q in zip(patches.corners, ratio, strict=True)]
            out: dict[str, Any] = {
                "design": label,
                "intact_compliance": float(r["intact"]), "patches": len(patches), "skipped": patches.skipped,
                "worst_ratio": float(ratio[worst]), "worst_corner": rows[worst]["corner"],
                "median_ratio": float(np.median(ratio)), "size": list(patches.size), "stride": list(patches.stride),
                "loss": float(loss)}
            if max_ratio is not None:
                out["passed"] = bool(ratio[worst] <= float(max_ratio))
            if folder is not None:
                Path(folder, "damage_check.json").write_text(json.dumps({**out, "cases": rows}, indent=1) + "\n",
                                                             encoding="utf-8", newline="\n")
            out["summary"] = (f"worst loss of one {'x'.join(map(str, patches.size))} patch: compliance x "
                              f"{ratio[worst]:.4g} at cell {rows[worst]['corner']} ({len(patches)} cases, "
                              f"{patches.skipped} skipped)")
            return out
        return step

    def harmonic_compliance(ctx: BuildContext, frequency: Any, loss_factor: float = 0.02, alpha: float = 0.0,
                            beta: float = 0.0, mass: str = "two_range", added_mass: float = 0.0,
                            added_mass_at: Any = None, aggregate: str = "sum", parameter: float | None = None,
                            weights: list | None = None) -> Any:
        """Dynamic compliance |F.u| under the load cases vibrating at frequency (Hz; one or a list): complex amplitudes,
        loss_factor (structural damping, 1/Q) and Rayleigh alpha, beta. aggregate over the frequencies: sum | max |
        pnorm | ks | rms, with weights. Mass from material.rho with the law mass (two_range | linear), plus the
        carried added_mass (total) on the nodes of added_mass_at. Physics elasticity (optimization.harmonic)."""
        from toporlogy.optimization.harmonic import HarmonicResponse
        model = _harmonic_model(ctx, mass, loss_factor, alpha, beta, added_mass, added_mass_at)
        return HarmonicResponse(model, np.atleast_1d(frequency), kind=aggregate, parameter=parameter, weights=weights,
                                case_weights=_case_weights(ctx, None))

    def harmonic_displacement(ctx: BuildContext, where: Any, direction: Any, frequency: Any, base: Any = None,
                              loss_factor: float = 0.02, alpha: float = 0.0, beta: float = 0.0,
                              mass: str = "two_range", added_mass: float = 0.0, added_mass_at: Any = None,
                              aggregate: str = "sum", parameter: float | None = None,
                              weights: list | None = None) -> Any:
        """Amplitude of the mean displacement of the selected nodes along direction, at frequency (Hz; one or a list),
        under the vibrating load cases, or with base (axis or vector) under a unit acceleration of the supports
        (displacement relative to the base). Other parameters as harmonic_compliance; aggregate rms with weights
        S(f) df gives the RMS value under a random excitation."""
        from toporlogy.optimization.harmonic import HarmonicResponse
        d = ctx.domain
        nodes = np.asarray(checked_selector(ctx, where).select(d), np.int64)
        e = _vector(direction, d.dim)
        dofs = np.concatenate([d.dim * nodes + k for k in range(d.dim)])
        r = None if base is None else np.asarray(_vector(base, d.dim), float)
        model = _harmonic_model(ctx, mass, loss_factor, alpha, beta, added_mass, added_mass_at)
        return HarmonicResponse(model, np.atleast_1d(frequency), dofs,
                                np.repeat(np.asarray(e, float) / nodes.size, nodes.size), r, aggregate, parameter,
                                weights, None if r is not None else _case_weights(ctx, None), "harmonic_displacement")

    def random_vibration(ctx: BuildContext, axis: Any, psd: list, Q: float = 25.0, n_modes: int = 12,
                         added_mass: float = 0.0, added_mass_at: Any = None, gravity: float | None = None,
                         sigma: float = 3.0, allowable: float | None = None,
                         safety: float = 1.0, sn_C: float | None = None, sn_k: float | None = None,
                         duration: float = 60.0, volume: Any = "constraint", threshold: float = 0.5) -> Any:
        """Does the finished 0/1 design survive a random-vibration test? Base spectrum psd = [[Hz, g²/Hz], ...] along
        axis (or vector), Q = 1/(2 zeta), n_modes modes plus their static rest, carried added_mass (total) on the
        nodes of added_mass_at. Reports natural frequencies, effective
        mass, RMS acceleration (g) and the sigma-times RMS von Mises stress; with allowable the margin allowable /
        (safety sigma s_rms) - 1 and passed; with sn_C, sn_k (N = C range^-k) Dirlik fatigue damage in duration
        seconds. Supports move together. Writes random_vibration.json (fem.random_response)."""
        import torch

        from toporlogy.core.random_vibration import PSD, dirlik_damage_rate, spectral_moments
        from toporlogy.fem.elastic import Elasticity
        from toporlogy.fem.modal import Modal
        from toporlogy.fem.random_response import random_response
        if not isinstance(ctx.physics, Elasticity | Modal):
            raise ValueError("random_vibration needs physics elasticity or modal")
        spectrum, g, law = PSD.from_table(psd), _gravity(ctx, gravity), _mass_law(ctx, "linear")
        if (sn_C is None) != (sn_k is None):
            raise ValueError("fatigue needs both sn_C and sn_k")
        if not Q > 0.5:
            raise ValueError("Q > 0.5 is required (Q = 1 / (2 zeta))")
        r = np.asarray(_vector(axis, ctx.domain.dim), float)
        nu, E0, fixed = float(ctx.material["nu"]), float(ctx.material["E0"]), ctx.physics.fixed
        _load_mass(ctx, Modal(ctx.domain, [int(i) for i in fixed], nu=nu), added_mass, added_mass_at)      # checks

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            xt, act = torch.as_tensor(np.asarray(x, float)), d.active_elements
            E, rho = (f(xt).detach().numpy().ravel()[act] for f in (study.interp, law))
            solid = np.flatnonzero(np.asarray(x).ravel()[act] > 0.5)
            model = _load_mass(ctx, Modal(d, [int(i) for i in fixed], nu=nu, element=ctx.physics.element), added_mass,
                               added_mass_at)
            out = random_response(model, E, rho, spectrum, r,
                                  zeta=0.5 / float(Q), n_modes=int(n_modes), gravity=g, E_solid=E0, elements=solid)
            nodes = np.unique(d.edof[act[solid]] // d.dim)
            arms = np.linalg.norm(out.acceleration_rms.reshape(-1, d.dim)[nodes], axis=1) / g
            s = float(out.von_mises_rms[out.hottest])
            rec: dict[str, Any] = {
                "design": label, "input_grms": spectrum.rms(), "Q": float(Q),
                "frequencies_hz": out.frequencies.tolist(),
                "effective_mass": out.effective_mass.tolist(), "effective_mass_sum": float(out.effective_mass.sum()),
                "peak_grms": float(arms.max()), "stress_rms": s, "sigma": float(sigma), "stress_peak": float(sigma) * s,
                "hottest_cell": [int(v) for v in np.unravel_index(int(act[out.hottest]), d.shape)]}
            text = (f"{spectrum.rms():.3g} g rms in, {rec['peak_grms']:.3g} g rms at the liveliest point, f1 "
                    f"{out.frequencies[0]:.4g} Hz, {float(sigma):g} sigma von Mises {rec['stress_peak']:.4g}")
            if allowable is not None:
                rec["margin"] = float(allowable) / (float(safety) * rec["stress_peak"]) - 1.0
                rec["passed"] = bool(rec["margin"] >= 0.0)
                text += f", margin {rec['margin']:+.2f}"
            if sn_C is not None and sn_k is not None:
                m = spectral_moments(out.grid, out.von_mises_psd)
                rec["fatigue_damage"] = dirlik_damage_rate(m, float(sn_C), float(sn_k)) * float(duration)
                rec["duration"] = float(duration)
                text += f", damage {rec['fatigue_damage']:.3g} in {float(duration):g} s"
            if folder is not None:
                Path(folder, "random_vibration.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                                 newline="\n")
            rec["summary"] = text
            return rec
        return step

    def bolt_check(ctx: BuildContext, positions: list, axis: Any, thread: Any, bolt_E: float, bolt_Ftu: float,
                   bolt_Fty: float, bolt_Fsu: float, grip_thickness: list, grip_E: list, bearing: float, hole: float,
                   fs_ultimate: float, fs_yield: float, fs_separation: float, fs_slip: float = 1.0,
                   fitting: float = 1.15, torque: float | None = None, nut_factor: float | None = None,
                   preload: float | None = None, scatter: float = 0.35, relaxation: float = 0.05, count: int = 1,
                   load_plane: float = 1.0, friction: float | None = None, threads_in_shear: bool = True,
                   where: Any = None, volume: Any = "constraint", threshold: float = 0.5) -> Any:
        """Do the bolts that hold the part survive? The support reaction of the finished 0/1 design (nodes of where,
        null = every fixed node) is spread over the bolts at positions (count bolts per position, in 2-D through the
        thickness) as a rigid pattern; axis points from the wall into the part. Preload from torque and nut_factor, or
        preload (nominal), with the torque-tension scatter. Margins after NASA-STD-5020B for every load case: ultimate,
        yield, separation, and slip (friction given) or shear and combined loading. grip_thickness, grip_E: the clamped
        layers. passed: every margin >= 0. Writes bolt_check.json (core.bolted_joint)."""
        import torch

        from toporlogy.core.bolted_joint import (
            Bolt, BoltedJoint, Factors, Layer, Preload, Thread, bolt_margins, pattern_loads, torque_preload,
        )
        from toporlogy.fem.elastic import Elasticity
        if type(ctx.physics) is not Elasticity:
            raise ValueError("bolt_check needs physics elasticity")
        t = Thread.metric(thread, _millimetre(ctx)) if isinstance(thread, str) else Thread(*(float(v) for v in thread))
        if len(grip_thickness) != len(grip_E):
            raise ValueError("grip_thickness and grip_E need one entry per clamped layer")
        joint = BoltedJoint(Bolt(t, bolt_E, bolt_Ftu, bolt_Fty, bolt_Fsu),
                            tuple(Layer(float(a), float(e)) for a, e in zip(grip_thickness, grip_E, strict=True)),
                            float(bearing), float(hole))
        if (preload is None) == (torque is None or nut_factor is None):
            raise ValueError("give either preload, or torque and nut_factor")
        nominal = float(preload) if preload is not None else torque_preload(float(torque or 0), t.diameter,
                                                                            float(nut_factor or 0))
        dim = ctx.domain.dim
        X = np.zeros((len(positions), 3))
        X[:, :dim] = np.asarray([[float(v) for v in p] for p in positions], float)
        a3 = np.zeros(3)
        a3[:dim] = np.asarray(_vector(axis, dim), float)
        if int(count) < 1:
            raise ValueError("count >= 1")
        pre = Preload.from_nominal(nominal, float(scatter), relaxation=float(relaxation), fasteners=len(X) * int(count))
        fac = Factors(float(fs_ultimate), float(fs_yield), float(fs_separation), float(fs_slip), float(fitting))
        kw: dict[str, Any] = {"load_plane": float(load_plane), "friction": friction,
                              "threads_in_shear": bool(threads_in_shear)}
        bolt_margins(joint, pre, 0.0, 0.0, fac, **kw)                                   # refuse bad input at build time
        fixed = np.unique(np.asarray(ctx.fixed, np.int64) // dim)
        nodes = fixed if where is None else np.intersect1d(fixed, checked_selector(ctx, where).select(ctx.domain))
        if not nodes.size:
            raise ValueError("where: no fixed node is selected")
        names = [str(n) for n in ctx.bc.names]

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            E = study.interp(torch.as_tensor(np.asarray(x, float))).detach().numpy().ravel()[d.active_elements]
            c = X.mean(axis=0)
            force, moment = support_reaction(study, E, nodes, c)
            rows = []
            for i, case in enumerate(names):
                p = pattern_loads(X, a3, force[i] / int(count), moment[i] / int(count))
                for j in range(len(X)):
                    m = bolt_margins(joint, pre, float(p["tension"][j]), float(p["shear"][j]), fac, **kw)
                    rows.append({"case": case, "position": X[j, :dim].tolist(), "tension_load": float(p["tension"][j]),
                                 "shear_load": float(p["shear"][j]), **m})
            worst = min((r for r in rows if r["worst"] is not None), key=lambda r: r["worst"], default=None)
            out: dict[str, Any] = {
                "design": label, "preload_min": pre.minimum, "preload_max": pre.maximum,
                "load_factor": joint.load_factor, "reaction_force": force.tolist(), "reaction_moment": moment.tolist(),
                "worst": worst, "passed": worst is None or worst["worst"] >= 0.0}
            if folder is not None:
                Path(folder, "bolt_check.json").write_text(json.dumps({**out, "bolts": rows}, indent=1) + "\n",
                                                           encoding="utf-8", newline="\n")
            if worst is None:
                out["summary"] = "no load on the bolts"
                return out
            kinds = [k for k in ("ultimate", "yield", "separation", "slip", "shear", "combined")
                     if worst.get(k) is not None]
            name = min(kinds, key=lambda k: float(worst[k]))
            out["summary"] = (f"{len(X) * int(count)} bolts, worst margin {worst['worst']:+.2f} ({name}, case "
                              f"{worst['case']}, tension {worst['tension_load']:.4g}, shear {worst['shear_load']:.4g})")
            return out
        return step

    press = "force/length^2"
    register("post", "bolt_check", bolt_check, nested={"where": "selector"},
             types={"axis": None, "thread": None, "volume": None},
             units={"positions": "length", "bolt_E": press, "bolt_Ftu": press, "bolt_Fty": press, "bolt_Fsu": press,
                    "grip_thickness": "length", "grip_E": press, "bearing": "length", "hole": "length",
                    "torque": "force*length", "preload": "force"})
    register("response", "harmonic_compliance", harmonic_compliance, nested={"added_mass_at": "selector"},
             types={"frequency": None}, units={"added_mass": "mass"})
    register("response", "harmonic_displacement", harmonic_displacement,
             nested={"where": "selector", "added_mass_at": "selector"},
             types={"direction": None, "base": None, "frequency": None}, units={"added_mass": "mass"})
    register("post", "random_vibration", random_vibration, nested={"added_mass_at": "selector"},
             types={"axis": None, "volume": None}, units={"allowable": "force/length^2", "added_mass": "mass"})
    register("response", "fail_safe_compliance", fail_safe_compliance, types={"size": None, "stride": None,
                                                                             "protect": None})
    register("post", "damage_check", damage_check, types={"size": None, "stride": None, "protect": None,
                                                          "volume": None})
