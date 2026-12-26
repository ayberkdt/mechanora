"""Component constructors: mechanical design: fail-safe compliance and the damage check of a finished design, harmonic
response, the random-vibration check and the mass properties of a finished design."""
from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration import units
from toporlogy.configuration.helpers import (_case_weights, _density, _design, _post_state, _vector,
                                            checked_selector)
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


def _pixel_part(ctx: BuildContext, d: Any, x: np.ndarray, E: np.ndarray, rho: np.ndarray) -> Any:
    """The part made of the solid pixels of a 0/1 design with the supports of the study, not its mesh; ``E``, ``rho`` of
    the active elements."""
    from toporlogy.fem.elements import D_iso, D_plane_stress
    from toporlogy.fem.pixel_structure import PixelStructure
    every = np.zeros((2, d.ne))
    every[:, d.active_elements] = E, rho
    nu = float(ctx.material["nu"])
    law = D_iso(nu) if d.dim == 3 else D_plane_stress(nu)
    return PixelStructure.from_grid(d, np.asarray(x).ravel() > 0.5, every[0], every[1], law,
                                    [int(i) for i in ctx.physics.fixed])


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

    def lattice(ctx: BuildContext, cell: str = "gyroid_sheet", rho_min: float = 0.1, q: float = 3.0,
                emin_ratio: float = 1e-6, anisotropic: bool = False) -> Any:
        """The physical density is the relative density of a periodic lattice: E from its homogenised law (nu 0.3,
        isotropic average) down to rho_min, power q below. cell: gyroid_sheet and the other names of core.lattice;
        those far from isotropic need anisotropic: true. E0 from material.E0. No projection in the chain: grey is
        meant. Export the part with the post step lattice_infill."""
        from toporlogy.design.interp import LatticeInterpolation
        if ctx.material.get("orthotropic") is not None:
            raise ValueError("lattice: isotropic solid only")
        return LatticeInterpolation(ctx.domain, cell, ctx.material["E0"], rho_min, q, emin_ratio, anisotropic)

    def lattice_infill(ctx: BuildContext, cell_size: float, cell: str | None = None, rho_min: float | None = None,
                       solid_above: float = 0.9, void_below: float | None = None, skin: float = 0.0,
                       points_per_cell: int | None = None, formats: Any = ("stl",)) -> Any:
        """The optimised density as a graded lattice, ready to print: lattice.stl (formats: stl, ply, obj) and
        lattice.json. cell_size: edge of the unit cell; cell, rho_min: null = those of the interpolation; densities
        above solid_above become solid, below void_below (null = rho_min / 2) empty; skin: thickness of a closed outer
        wall; points_per_cell: sampling, null = two points across the thinnest wall. The report compares the density
        reached per cell with the design. passed: watertight and walls resolved (1.5 points). 3-D, needs vtk and
        pyvista (post extra)."""
        from toporlogy.core.lattice import LATTICES
        from toporlogy.design.interp import LatticeInterpolation
        if ctx.domain.dim != 3:
            raise ValueError("lattice_infill needs a 3-D domain")
        ip = ctx.interp if isinstance(getattr(ctx, "interp", None), LatticeInterpolation) else None
        name = cell or (ip.law.name if ip else None)
        lo = rho_min if rho_min is not None else (ip.rho_min if ip else None)
        if name is None or lo is None:
            raise ValueError("give cell and rho_min, or use interpolation: {type: lattice, ...}")
        if name not in LATTICES:
            raise ValueError(f"lattice {name!r}: one of {', '.join(LATTICES)}")
        if not float(cell_size) >= 2.0 * ctx.domain.h:
            raise ValueError(f"cell_size {float(cell_size):g} is smaller than two elements ({2 * ctx.domain.h:g})")
        if bad := set(formats) - {"stl", "ply", "obj"}:
            raise ValueError(f"formats: stl, ply, obj; got {sorted(bad)}")

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            from toporlogy.post import export as writers
            from toporlogy.post.lattice import graded_lattice
            from toporlogy.post.mesh import is_watertight, mesh_topology
            g = graded_lattice(study.domain, np.asarray(res.xphys, float), name, float(cell_size), float(lo),
                               float(solid_above), void_below, float(skin), points_per_cell)
            topo, closed = mesh_topology(g.V, g.F), is_watertight(g.F, len(g.V))
            out: dict[str, Any] = {
                "cell": name, "cell_size": float(cell_size), "rho_min": float(lo), "solid_fraction": g.fraction,
                "design_fraction": g.design, "block_error_max": g.block_error[0], "block_error_mean": g.block_error[1],
                "loose_share_removed": g.removed, "triangles": int(len(g.F)), "watertight": bool(closed),
                "bodies": topo["bodies"], "closed_cavities": topo["cavities"], "sampling": g.h,
                "points_per_wall": g.wall_samples}
            if folder is not None:
                write = {"stl": writers._stl, "ply": writers.write_ply, "obj": writers.write_obj}
                out["files"] = [Path(write[f](Path(folder, f"lattice.{f}"), g.V, g.F)).name for f in formats]
                Path(folder, "lattice.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8",
                                                        newline="\n")
            out["passed"] = bool(closed and g.wall_samples >= 1.5)
            out["summary"] = (f"{name}, cells of {float(cell_size):g}: solid fraction {g.fraction:.3f} (design "
                              f"{g.design:.3f}), {len(g.F)} triangles, {'watertight' if closed else 'OPEN'}, "
                              f"{topo['cavities']} closed cavities, {g.wall_samples:.1f} points across a wall")
            return out
        return step

    def michell_reference(ctx: BuildContext, max_nodes: int = 400, max_ratio: float | None = None,
                          volume: Any = "constraint", threshold: float = 0.5) -> Any:
        """How far is the finished 0/1 design from the least compliance that theory allows? W = Σ l|q| of the best truss
        for the same load and supports (linear programming over at most max_nodes nodes) gives the reference c E0 V /
        W², about 1 for an excellent design at a small volume fraction; not a strict bound at a large one. One load
        case, physics elasticity. Writes michell_reference.json with the bars. passed: ratio <= max_ratio (null =
        information only) (optimization.truss_layout)."""
        import torch

        from toporlogy.fem.elastic import Elasticity
        if type(ctx.physics) is not Elasticity:
            raise ValueError("michell_reference needs physics elasticity")
        if ctx.n_cases != 1:
            raise ValueError("michell_reference needs one load case")
        if int(max_nodes) < 10:
            raise ValueError("max_nodes >= 10")
        E0 = float(ctx.material["E0"])

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            from toporlogy.optimization.truss_layout import michell_number
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            F = np.asarray(study.F, float)
            W, lay, stride = michell_number(d, study.physics.fixed, F[:, 0], int(max_nodes))
            E = study.interp(torch.as_tensor(np.asarray(x, float))).detach().numpy().ravel()[d.active_elements]
            c = float((F * study.physics.solve_numpy(E, F)).sum())
            V = float((np.asarray(x) * d.frac).sum()) * (d.h ** 3 if d.dim == 3 else d.h ** 2 * d.thickness)
            out: dict[str, Any] = {
                "design": label, "michell_number": W, "compliance": c, "solid_volume": V, "ratio": c * E0 * V / W ** 2,
                "nodes": len(lay.nodes), "stride": stride, "bars": len(lay.members), "potential_bars": lay.n_potential,
                "optimality_gap": lay.gap}
            if max_ratio is not None:
                out["passed"] = bool(out["ratio"] <= float(max_ratio))
            if folder is not None:
                bars = [{"from": lay.nodes[a].tolist(), "to": lay.nodes[b].tolist(), "area": float(s),
                         "force": float(q)}
                        for (a, b), s, q in zip(lay.members, lay.areas, lay.forces[:, 0], strict=True)]
                Path(folder, "michell_reference.json").write_text(json.dumps({**out, "truss": bars}, indent=1) + "\n",
                                                                  encoding="utf-8", newline="\n")
            out["summary"] = (f"c E V / W² = {out['ratio']:.3f} (1 = best truss of the same volume; {len(lay.members)} "
                              f"bars on {len(lay.nodes)} nodes)")
            return out
        return step

    register("post", "michell_reference", michell_reference, types={"volume": None})
    register("interpolation", "lattice", lattice)
    register("post", "lattice_infill", lattice_infill, units={"cell_size": "length", "skin": "length"},
             types={"formats": list})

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

    def _band_model(ctx: BuildContext, where: Any, direction: Any, base: Any, damping: tuple[float, float, float],
                    mass: str, added_mass: float, added_mass_at: Any) -> tuple[Any, dict[str, Any]]:
        d, e, a, b = ctx.domain, *damping
        out: dict[str, Any] = {"base": None if base is None else np.asarray(_vector(base, d.dim), float),
                               "case_weights": None if base is not None else _case_weights(ctx, None)}
        if (where is None) != (direction is None):
            raise ValueError("give where together with direction, or neither (dynamic compliance)")
        if where is not None:
            nodes = np.asarray(checked_selector(ctx, where).select(d), np.int64)
            out["dofs"] = np.concatenate([d.dim * nodes + k for k in range(d.dim)])
            out["coefficients"] = np.repeat(np.asarray(_vector(direction, d.dim), float) / nodes.size, nodes.size)
        return _harmonic_model(ctx, mass, e, a, b, added_mass, added_mass_at), out

    def band_peak(ctx: BuildContext, band: Any, where: Any = None, direction: Any = None, base: Any = None,
                  kind: str = "displacement", loss_factor: float = 0.02, alpha: float = 0.0, beta: float = 0.0,
                  mass: str = "two_range", added_mass: float = 0.0, added_mass_at: Any = None, p: float = 12.0) -> Any:
        """Largest vibration in a whole band of frequencies: band [f1, f2] in Hz, or a list of bands. Of the dynamic
        compliance |F.u| of the load cases, or with where and direction of the mean motion of these nodes, as
        displacement | velocity | acceleration; with base (axis or vector) for a unit acceleration of the supports
        (acceleration: the transmissibility). Peaks are found between frequencies too, and put together with a p-norm.
        Damping loss_factor, alpha, beta; mass and added mass as harmonic_compliance (optimization.band)."""
        from toporlogy.optimization.band import BandPeak
        model, kw = _band_model(ctx, where, direction, base, (loss_factor, alpha, beta), mass, added_mass,
                                added_mass_at)
        return BandPeak(model, band, float(p), kind=kind, **kw)

    def band_rms(ctx: BuildContext, band: Any, where: Any = None, direction: Any = None, base: Any = None,
                 kind: str = "displacement", loss_factor: float = 0.02, alpha: float = 0.0, beta: float = 0.0,
                 mass: str = "two_range", added_mass: float = 0.0, added_mass_at: Any = None,
                 spectrum: list | None = None) -> Any:
        """Root of the integral of S(f) |response|^2 over the band [f1, f2] in Hz (or bands), resolved at every
        resonance; spectrum [[Hz, density], ...] (null: 1): the RMS value under that random excitation. Other
        parameters as band_peak (optimization.band)."""
        from toporlogy.core.random_vibration import PSD
        from toporlogy.optimization.band import BandMeanSquare
        model, kw = _band_model(ctx, where, direction, base, (loss_factor, alpha, beta), mass, added_mass,
                                added_mass_at)
        return BandMeanSquare(model, band, None if spectrum is None else PSD.from_table(spectrum), kind=kind, **kw)

    def band_stress(ctx: BuildContext, band: Any, base: Any = None, loss_factor: float = 0.02, alpha: float = 0.0,
                    beta: float = 0.0, mass: str = "two_range", added_mass: float = 0.0, added_mass_at: Any = None,
                    P: float = 8.0, relax: float = 0.5, most: int = 3) -> Any:
        """Largest von Mises stress of the solid over a cycle and over the elements (P-norm, density relaxed with the
        power relax) at the worst frequencies of the band [f1, f2] in Hz (or bands), at most `most` of them, under
        the load cases or a unit base acceleration. Damping and mass as band_peak (optimization.band)."""
        from toporlogy.optimization.band import BandStress
        model, kw = _band_model(ctx, None, None, None, (loss_factor, alpha, beta), mass, added_mass, added_mass_at)
        return BandStress(model, band, float(ctx.material["E0"]), float(P), float(relax), int(most),
                          None if base is None else np.asarray(_vector(base, ctx.domain.dim), float))

    def excluded_band(ctx: BuildContext, band: list, n_modes: int = 6, rho: float = 30.0, E_unit: float = 1.0,
                      rho_unit: float = 1.0, length_unit: float = 1.0) -> Any:
        """Constraint: no natural frequency in the band [f1, f2] in Hz, as 1 - min_i |lambda_i - middle|/half width
        <= 0 with a smooth lower bound over the modes up to beyond the band (upper 0, scale 1 by default). Begin with a
        design whose frequencies lie where they shall stay. Physics modal; units as frequency (optimization.band)."""
        from toporlogy.fem.modal import Modal
        from toporlogy.optimization.band import ExcludedBand
        from toporlogy.optimization.dynamics import omega_squared_factor
        if not isinstance(ctx.physics, Modal):
            raise ValueError("excluded_band needs physics modal")
        r = ExcludedBand(band, int(n_modes), float(rho), omega_squared_factor(E_unit, rho_unit, length_unit))
        r.config_upper = 0.0
        r.config_scale = 1.0
        return r

    def modal_report(ctx: BuildContext, n_modes: int = 10, share: float = 0.9, preload: float = 0.0,
                     volume: Any = "constraint", threshold: float = 0.5, part: bool = False) -> Any:
        """Natural frequencies of the finished 0/1 design with their proof: counted, with bounds, effective masses in
        all directions about the centre of mass, share of the structure that takes part, number of modes for the share
        of the mass. preload: this factor times the first load case acts as a steady load that stiffens or softens the
        structure (0: none). part: bounds of the same frequencies for the part made of the solid pixels, not for its
        mesh (fem.pixel_structure); its supports have to be whole sides of pixels on the box. Writes modal_report.json
        (fem.modal_analysis)."""
        import torch

        from toporlogy.fem.buckling import LinearBuckling
        from toporlogy.fem.elastic import Elasticity
        from toporlogy.fem.modal import Modal
        from toporlogy.fem.modal_analysis import modal_analysis, structural_model
        if type(ctx.physics) not in (Elasticity, Modal):
            raise ValueError("modal_report needs physics elasticity or modal")
        law = _mass_law(ctx, "linear")

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            xt, act = torch.as_tensor(np.asarray(x, float)), d.active_elements
            E, rho = (f(xt).detach().numpy().ravel()[act] for f in (study.interp, law))
            fixed = [int(i) for i in ctx.physics.fixed]
            model = Modal(d, fixed, nu=float(ctx.material["nu"]), element=ctx.physics.element,
                          sigma=0.0 if fixed else -1.0)
            if isinstance(ctx.physics, Modal):
                model.point_mass[:] = ctx.physics.point_mass
            s = structural_model(model, E, rho)
            if preload:
                static = Elasticity(d, fixed, nu=float(ctx.material["nu"]), element=ctx.physics.element)
                u = float(preload) * static.solve_numpy(E, np.asarray(study.F, float)[:, 0])[:, 0]
                s = replace(s, K=(s.K + LinearBuckling(static).geometric_matrix(E, u)).tocsr())
            if part and (preload or np.any(model.point_mass)):
                raise ValueError("part: neither a preload nor point masses")
            r = modal_analysis(s, int(n_modes))
            names = ["x", "y", "z", "rx", "ry", "rz"] if d.dim == 3 else ["x", "y", "rz"]
            rec: dict[str, Any] = {
                "design": label, "modes": r.table(), "directions": names, "complete_below_hz":
                    float(np.sqrt(max(r.below, 0.0)) / (2 * np.pi)) if np.isfinite(r.below) else None,
                "buckled_modes": r.negative, "total": r.total.tolist(), "on_the_supports": r.held.tolist(),
                "modes_for_share": dict(zip(names, r.modes_for(float(share)).tolist(), strict=True))}
            rec["summary"] = (f"f1 {r.frequency[0]:.5g} Hz, {len(r.frequency)} modes and no other below "
                              f"{rec['complete_below_hz'] or 0:.5g} Hz; modes for {float(share):.0%} of the mass "
                              f"{rec['modes_for_share']}"
                              + (f"; {r.negative} modes have buckled" if r.negative else ""))
            if part:
                low, up = _pixel_part(ctx, d, x, E, rho).frequencies(int(n_modes))
                rec["part_hz"] = (np.stack([low, up], axis=1) / (2 * np.pi)).tolist()
                rec["summary"] += (f"; f1 of the part itself between {rec['part_hz'][0][0]:.5g} and "
                                   f"{rec['part_hz'][0][1]:.5g} Hz")
            if folder is not None:
                Path(folder, "modal_report.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                             newline="\n")
            return rec
        return step

    def frequency_response(ctx: BuildContext, band: list, watch_at: Any, watch: Any, force_at: Any = None,
                           force: Any = None, base: Any = None, kind: str = "acceleration", loss_factor: float = 0.02,
                           alpha: float = 0.0, beta: float = 0.0, added_mass: float = 0.0, added_mass_at: Any = None,
                           limit: float | None = None, volume: Any = "constraint", threshold: float = 0.5,
                           part: bool = False) -> Any:
        """Vibration of the finished 0/1 design between band [f1, f2] in Hz: mean motion of the nodes watch_at along
        watch (displacement | velocity | acceleration) for a unit force spread over force_at along force, or for a
        unit acceleration of the supports along base (acceleration: absolute, the transmissibility). Largest value
        over the band with a lower and an upper bound that no sampling can miss, resonances with natural, damped and
        peak frequency, damping ratio and half-power width, antiresonances (for a force), and the curve with the bound
        of the modes left out. part: the largest value also for the part made of the solid pixels, not for its mesh,
        with the force and the motion spread over the pixel sides whose nodes are selected (fem.pixel_response; loss
        factor only). With limit: passed when the upper bound, with part that of the part, is below it. Writes
        frequency_response.json and frequency_response.csv (fem.resonance)."""
        import torch

        from toporlogy.core.damping import KelvinVoigt, StructuralLoss, Together
        from toporlogy.fem.elastic import Elasticity
        from toporlogy.fem.frequency_response import FrequencyResponse
        from toporlogy.fem.modal import Modal
        from toporlogy.fem.modal_analysis import structural_model
        from toporlogy.fem.resonance import ORDERS, resonances
        from toporlogy.fem.resonance import band_peak as largest
        if type(ctx.physics) not in (Elasticity, Modal):
            raise ValueError("frequency_response needs physics elasticity or modal")
        if (force_at is None) != (force is None) or (force is None) == (base is None):
            raise ValueError("give force_at together with force, or base")
        if part and (alpha or beta or added_mass):
            raise ValueError("part: a loss factor only, without alpha, beta and added_mass")
        lo, hi = (2.0 * np.pi * float(v) for v in band)
        law, d = _mass_law(ctx, "linear"), ctx.domain

        def pattern(at: Any, along: Any) -> np.ndarray:
            nodes = np.asarray(checked_selector(ctx, at).select(d), np.int64)
            out = np.zeros(d.ndof)
            for k, c in enumerate(np.asarray(_vector(along, d.dim), float)):
                out[d.dim * nodes + k] = c / nodes.size
            return out
        see = pattern(watch_at, watch)
        push = None if force is None else pattern(force_at, force)
        lead = None if base is None else np.asarray(_vector(base, d.dim), float)

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            x, label = _binary(study, res, volume, threshold)
            xt, act = torch.as_tensor(np.asarray(x, float)), d.active_elements
            E, rho = (f(xt).detach().numpy().ravel()[act] for f in (study.interp, law))
            fixed = [int(i) for i in ctx.physics.fixed]
            model = Modal(d, fixed, nu=float(ctx.material["nu"]), element=ctx.physics.element,
                          sigma=0.0 if fixed else -1.0)
            _load_mass(ctx, model, added_mass, added_mass_at)
            r = FrequencyResponse(structural_model(model, E, rho),
                                  Together((StructuralLoss(float(loss_factor)), KelvinVoigt(float(beta)))),
                                  alpha=float(alpha))
            w = np.linspace(lo, hi, 400)
            rec: dict[str, Any] = {"design": label, "kind": kind, "band_hz": [float(v) for v in band]}
            if push is not None:
                q = resonances(r, push, see, lo, hi, kind)
                top = q.maximum
                rec["resonances"] = q.table()
                rec["antiresonances_hz"] = [float(z.imag / (2 * np.pi)) for z in q.zeros]
                t = r.modal(w, push, see, r.modes(1).lam.size, 2)
                curve = np.abs(t.value[0, 0]) * w ** ORDERS[kind]
            else:
                top = largest(r, None, see, lo, hi, kind, base=lead)
                load, rigid = r.moving_base(lead, see)
                t = r.modal(w, load, see, r.modes(1).lam.size, 2)
                rest = float(rigid[0, 0]) if kind == "acceleration" else 0.0
                curve = np.abs(rest + t.value[0, 0] * (1j * w) ** ORDERS[kind])
            bound = (np.zeros((1, 1, w.size)) if t.bound is None else t.bound)[0, 0] * w ** ORDERS[kind]
            rec |= {"largest": top.value, "largest_at_hz": top.at / (2 * np.pi), "lower": top.lower, "upper": top.upper,
                    "evaluations": top.evaluations, "largest_of_400_frequencies": float(curve.max())}
            most = top.upper
            if part:
                from toporlogy.fem.pixel_response import PixelLoad, part_peak
                on = np.asarray(x).ravel() > 0.5

                def spread(at: Any, along: Any) -> PixelLoad:
                    return PixelLoad.patch(d, on, checked_selector(ctx, at).select(d), _vector(along, d.dim))
                p = part_peak(_pixel_part(ctx, d, x, E, rho), PixelLoad(base=lead) if lead is not None else
                              spread(force_at, force), lo, hi, float(loss_factor), None, kind, spread(watch_at, watch))
                most = p.upper
                rec["part"] = {"lower": p.lower, "upper": p.upper, "piece_hz": [v / (2 * np.pi) for v in p.piece],
                               "frequencies_hz": [[float(v) / (2 * np.pi) if np.isfinite(v) else None for v in q]
                                                  for q in p.frequencies]}
            if limit is not None:
                rec["passed"] = bool(most <= float(limit))
            rec["summary"] = (f"largest {kind} {top.value:.5g} at {rec['largest_at_hz']:.5g} Hz, between "
                              f"{top.lower:.5g} and {top.upper:.5g} (400 frequencies show {curve.max():.5g})"
                              + (f"; of the part itself between {rec['part']['lower']:.5g} and {most:.5g}" if part else
                                 ""))
            if folder is not None:
                Path(folder, "frequency_response.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                                   newline="\n")
                rows = ["frequency_hz,response,bound"] + [f"{a:.9g},{b:.9g},{c:.3g}" for a, b, c in zip(
                    w / (2 * np.pi), curve, bound, strict=True)]
                Path(folder, "frequency_response.csv").write_text("\n".join(rows) + "\n", encoding="utf-8",
                                                                  newline="\n")
            return rec
        return step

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

    def multi_axis_random(ctx: BuildContext, inputs: list, coherence: list | None = None, Q: float = 25.0,
                          duration: float = 60.0, probability: float = 0.5, n_modes: int | None = None,
                          added_mass: float = 0.0, added_mass_at: Any = None, gravity: float | None = None,
                          allowable: float | None = None, safety: float = 1.0, sn_C: float | None = None,
                          sn_k: float | None = None, sn_on: str = "normal", volume: Any = "constraint",
                          threshold: float = 0.5) -> Any:
        """Random vibration of the finished 0/1 design with all inputs = [{axis, psd: [[Hz, g²/Hz], ...], about: null |
        point}, ...] at once: supports that move together along axis, or turn about the point (rad/s² in place of g)
        with axis as vector of the turn. coherence: null (independent) or the matrix of their coherences, refused when
        no process can have it. Q = 1/(2 zeta); n_modes null: all that the spectra reach. Reports RMS values, the von
        Mises stress that is not passed in duration seconds with the given probability (exact crossing rate, no
        "three sigma") with its margin allowable / (safety stress) - 1, and what each input does alone. sn_C, sn_k:
        damage in duration on the worst plane for the S-N line N = C range^-k, counted from the normal stress or the
        shear stress of the plane (sn_on normal | shear). Writes multi_axis_random.json (fem.multi_axis_random)."""
        import torch

        from toporlogy.core.cross_spectra import CrossSpectra
        from toporlogy.core.random_vibration import PSD
        from toporlogy.fem.body_motion import rigid_motions
        from toporlogy.fem.elastic import Elasticity
        from toporlogy.fem.frequency_response import FrequencyResponse
        from toporlogy.fem.modal import Modal
        from toporlogy.fem.modal_analysis import structural_model
        from toporlogy.fem.multi_axis_random import MultiAxisRandom
        from toporlogy.optimization.stress import centroid_stress
        if type(ctx.physics) not in (Elasticity, Modal):
            raise ValueError("multi_axis_random needs physics elasticity or modal")
        if not inputs or any(set(v) - {"axis", "psd", "about"} or not {"axis", "psd"} <= set(v) for v in inputs):
            raise ValueError("inputs: a list of {axis, psd} with an optional about")
        if not Q > 0.5:
            raise ValueError("Q > 0.5 is required (Q = 1 / (2 zeta))")
        if (sn_C is None) != (sn_k is None) or sn_on not in ("normal", "shear"):
            raise ValueError("fatigue needs both sn_C and sn_k, and sn_on normal | shear")
        d, g, law = ctx.domain, _gravity(ctx, gravity), _mass_law(ctx, "linear")
        X, dim = np.asarray(d.node_coords(), float), d.dim
        shapes, spectra = [], []
        for v in inputs:
            table = np.asarray(v["psd"], float)
            if v.get("about") is None:
                along, size = np.asarray(_vector(v["axis"], dim), float), g
                shapes.append(np.tile(along / np.linalg.norm(along), d.nn))
            else:
                turn = rigid_motions(X, np.asarray(v["about"], float))[:, dim:]
                along, size = np.array([1.0]) if dim == 2 else np.asarray(_vector(v["axis"], 3), float), 1.0
                shapes.append(turn @ (along / np.linalg.norm(along)))
            spectra.append(PSD(tuple(table[:, 0]), tuple(table[:, 1] * size ** 2)))
        cross = CrossSpectra(spectra, None if coherence is None else np.asarray(coherence, float))
        _load_mass(ctx, Modal(d, [int(i) for i in ctx.physics.fixed], nu=float(ctx.material["nu"])), added_mass,
                   added_mass_at)                                                                             # checks

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            x, label = _binary(study, res, volume, threshold)
            xt, act = torch.as_tensor(np.asarray(x, float)), d.active_elements
            E, rho = (f(xt).detach().numpy().ravel()[act] for f in (study.interp, law))
            solid = np.asarray(x).ravel()[act] > 0.5
            nu = float(ctx.material["nu"])
            model = _load_mass(ctx, Modal(d, [int(i) for i in ctx.physics.fixed], nu=nu, element=ctx.physics.element),
                               added_mass, added_mass_at)
            fr = FrequencyResponse(structural_model(model, E, rho), ratios=0.5 / float(Q))

            def field(u: np.ndarray) -> np.ndarray:
                s = centroid_stress(d, torch.as_tensor(u)[:, None], nu, float(ctx.material["E0"]))[:, :, 0].numpy()
                return np.asarray(s * solid[:, None])
            every = MultiAxisRandom(fr, cross, motion=np.stack(shapes, axis=1), k=n_modes)
            stress = every.stress(field)
            nodes = np.unique(d.edof[act[solid]] // dim)

            def lively(a: Any) -> float:
                return float(np.linalg.norm(a.rms("acceleration").reshape(-1, dim)[nodes], axis=1).max()) / g
            hot, top = 0, 0.0
            for e in np.argsort(-stress.rms)[:20]:
                s = stress.process(int(e)).largest(float(duration), float(probability))
                hot, top = (int(e), s) if s > top else (hot, top)
            alone = [MultiAxisRandom(fr, CrossSpectra([p]), motion=r, k=every.k) for p, r in zip(
                spectra, shapes, strict=True)]
            unit = float(stress.rms[hot])
            rec: dict[str, Any] = {
                "design": label, "Q": float(Q), "modes": every.k, "frequencies_hz": every.resonances[:, 0].tolist(),
                "input_rms": [p.rms() / (g if v.get("about") is None else 1.0) for p, v in zip(
                    spectra, inputs, strict=True)],
                "peak_grms": lively(every), "peak_grms_alone": [lively(a) for a in alone],
                "stress_rms": unit, "stress_rms_alone": [float(a.stress(field).rms.max()) for a in alone],
                "stress_largest": top, "duration": float(duration), "probability": float(probability),
                "largest_over_rms": top / unit, "above_three_rms": float(stress.process(hot).exceedance(3.0 * unit)),
                "hottest_cell": [int(v) for v in np.unravel_index(int(act[hot]), d.shape)]}
            text = (f"{rec['peak_grms']:.3g} g rms at the liveliest point, von Mises {unit:.4g} rms and "
                    f"{top:.4g} not passed in {float(duration):g} s with probability {float(probability):g} "
                    f"({top / unit:.3g} times rms); each input alone {max(rec['stress_rms_alone']):.4g} rms at most")
            if allowable is not None:
                rec["margin"] = float(allowable) / (float(safety) * top) - 1.0
                rec["passed"] = bool(rec["margin"] >= 0.0)
                text += f", margin {rec['margin']:+.2f}"
            if sn_C is not None and sn_k is not None:
                on = np.flatnonzero(solid)
                worst = stress.damage(float(sn_C), float(sn_k), sn_on, elements=on)
                i = int(np.argmax(worst.rate))
                rec["fatigue_damage"] = float(worst.rate[i]) * float(duration)
                rec["fatigue_plane"] = worst.normal[i].tolist()
                rec["fatigue_cell"] = [int(v) for v in np.unravel_index(int(act[on[i]]), d.shape)]
                text += f", damage {rec['fatigue_damage']:.3g} in {float(duration):g} s"
            if folder is not None:
                Path(folder, "multi_axis_random.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                                  newline="\n")
            rec["summary"] = text
            return rec
        return step

    def fatigue_check(ctx: BuildContext, blocks: list, strength: float, k: float, life: float,
                      torsion_ratio: float = 0.5773502691896258, repeats: float = 1.0, exclude: Any = None,
                      volume: Any = "constraint", threshold: float = 0.5) -> Any:
        """How long does the finished 0/1 design live under the programme of blocks of the response fatigue (same
        arguments)? Damage of one programme at the worst solid element, number of programmes until the damage is one,
        and with repeats whether that many are borne. Element centres only: a notch that the mesh does not show is not
        in it. Writes fatigue_check.json (optimization.fatigue)."""
        import torch

        from toporlogy.configuration.helpers import _region_mask
        from toporlogy.fem.elastic import Elasticity
        from toporlogy.optimization.fatigue import FatigueIndex
        from toporlogy.optimization.responses import EvalContext
        if type(ctx.physics) is not Elasticity:
            raise ValueError("fatigue_check needs physics elasticity")
        field = FatigueIndex(ctx.domain, blocks, strength, k, life, torsion_ratio, ctx.material["nu"],
                             ctx.material["E0"], 0.0, None if not exclude else _region_mask(exclude, ctx.domain))

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            xt = torch.as_tensor(np.asarray(x, float))
            E = study.interp(xt).detach()
            U = ctx.physics.solve_numpy(E.numpy().ravel()[d.active_elements], np.asarray(study.F, float))
            index = field.solid_ratio(EvalContext(d, xt, E, torch.as_tensor(U), interp=study.interp)).numpy()[:, 0]
            index = np.where(np.asarray(x).ravel()[field.elements] > 0.5, index, 0.0)
            hot = int(np.argmax(index))
            times = float(field.programmes(float(index[hot])))
            rec: dict[str, Any] = {
                "design": label, "damage": float(index[hot]) ** field.k, "programmes": times,
                "index": float(index[hot]), "repeats": float(repeats), "passed": bool(times >= float(repeats)),
                "hottest_cell": [int(v) for v in np.unravel_index(int(field.elements[hot]), d.shape)]}
            rec["summary"] = (f"damage {rec['damage']:.3g} in one programme, {times:.4g} programmes until failure at "
                              f"cell {rec['hottest_cell']} ({'enough' if rec['passed'] else 'NOT enough'} for "
                              f"{float(repeats):g})")
            if folder is not None:
                Path(folder, "fatigue_check.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                              newline="\n")
            return rec
        return step

    def campbell(ctx: BuildContext, rates: list, axis: Any = "z", point: list | None = None, n_modes: int = 6,
                 critical: int = 2, internal: float = 0.0, added_mass: float = 0.0, added_mass_at: Any = None,
                 allowable: float | None = None, safety: float = 1.0, volume: Any = "constraint",
                 threshold: float = 0.5) -> Any:
        """The finished 0/1 design turns with its supports about axis (vector; in the plane always normal to it) through
        point (null: centre of mass) at the rates (rad/s, growing): n_modes lowest motions with Coriolis terms, stress
        stiffening and spin softening, their frequency on the rotor and as seen from outside, sense of whirl and growth
        (internal: beta of the losses C = beta K of the material), critical speeds, and the von Mises stress of the
        spin at the last rate with its margin allowable / (safety stress) - 1. Writes campbell.json and campbell.csv
        (fem.rotating)."""
        import torch

        from toporlogy.core.random_vibration import von_mises_form
        from toporlogy.fem.elastic import Elasticity
        from toporlogy.fem.modal import Modal
        from toporlogy.fem.rotating import RotatingStructure
        from toporlogy.optimization.stress import centroid_stress
        if type(ctx.physics) not in (Elasticity, Modal):
            raise ValueError("campbell needs physics elasticity or modal")
        w = np.asarray(rates, float).reshape(-1)
        if not w.size or not np.isfinite(w).all() or w[0] < 0.0 or (np.diff(w) <= 0.0).any():
            raise ValueError("rates must be numbers >= 0 (rad/s) that grow")
        d, law = ctx.domain, _mass_law(ctx, "linear")
        along = (0.0, 0.0, 1.0) if d.dim == 2 else tuple(np.asarray(_vector(axis, 3), float))
        nu, fixed = float(ctx.material["nu"]), [int(i) for i in ctx.physics.fixed]
        _load_mass(ctx, Modal(d, fixed, nu=nu), added_mass, added_mass_at)                                   # checks

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            x, label = _binary(study, res, volume, threshold)
            xt, act = torch.as_tensor(np.asarray(x, float)), d.active_elements
            E, rho = (f(xt).detach().numpy().ravel()[act] for f in (study.interp, law))
            model = _load_mass(ctx, Modal(d, fixed, nu=nu, element=ctx.physics.element, sigma=0.0 if fixed else -1.0),
                               added_mass, added_mass_at)
            s = RotatingStructure(model, E, rho, along, point, internal=float(internal))
            c = s.campbell(w, int(n_modes), int(critical) if fixed else 0)
            sig = centroid_stress(d, torch.as_tensor(w[-1] ** 2 * s.steady)[:, None], nu, float(ctx.material["E0"]))
            v = sig[:, :, 0].numpy()[np.asarray(x).ravel()[act] > 0.5]
            top = float(np.sqrt(np.einsum("ea,ab,eb->e", v, von_mises_form(v.shape[1]), v).max()))
            seen = np.abs(c.rates[:, None] + np.sign(c.whirl) * c.lam.imag) / (2.0 * np.pi)
            rec: dict[str, Any] = {
                "design": label, "rates": w.tolist(), "frequencies_hz": (c.lam.imag / (2.0 * np.pi)).tolist(),
                "seen_from_outside_hz": seen.tolist(), "whirl": c.whirl.tolist(), "growth": c.lam.real.tolist(),
                "stable": bool(c.stable.all()), "critical_speeds": c.critical.tolist(), "stress_at_top_rate": top}
            first, last = rec["frequencies_hz"][0][0], rec["frequencies_hz"][-1][0]
            text = (f"f1 {first:.5g} Hz at {w[0]:.4g} rad/s, {last:.5g} Hz at {w[-1]:.4g}; "
                    f"{'stable' if rec['stable'] else 'A MOTION GROWS'}; stress of the spin {top:.4g}")
            if c.critical.size:
                text += f"; first critical speed {c.critical[0]:.5g} rad/s"
            if allowable is not None:
                rec["margin"] = float(allowable) / (float(safety) * max(top, 1e-300)) - 1.0
                rec["passed"] = bool(rec["margin"] >= 0.0 and rec["stable"])
                text += f", margin {rec['margin']:+.2f}"
            rec["summary"] = text
            if folder is not None:
                Path(folder, "campbell.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                         newline="\n")
                rows = ["rate,frequency_hz,seen_from_outside_hz,whirl,growth"] + [
                    f"{a:.9g},{z.imag / (2.0 * np.pi):.9g},{o:.9g},{h:.4g},{z.real:.6g}" for a, line, out, turn in zip(
                        w, c.lam, seen, c.whirl, strict=True) for z, o, h in zip(line, out, turn, strict=True)]
                Path(folder, "campbell.csv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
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

    def mass_report(ctx: BuildContext, axis: Any = None, point: list | None = None, masses: list | None = None,
                    positions: list | None = None, threshold: float = 0.5) -> Any:
        """Mass, centre, principal moments and axes of the design (densities as they are, and cut at threshold) and,
        after a finalize step, of the finished surface; with point masses it carries. axis (x | y | z or a vector)
        through point (default: the centre of mass): static and couple unbalance, tilt of the nearest principal axis and
        whether a spin about it stays when energy is lost. Writes mass_properties.json."""
        from toporlogy.core.mass_properties import MassDistribution, grid_moments, point_masses, polyhedron_mass
        if len(masses or []) != len(positions or []):
            raise ValueError(f"{len(masses or [])} masses for {len(positions or [])} positions")
        gear = point_masses(masses, positions) if masses else None
        rho = _density(ctx, "mass_properties")
        a = None if axis is None else _vector(axis, 3, "axis")
        state = _post_state(ctx)

        def describe(body: MassDistribution) -> dict[str, Any]:
            whole = body if gear is None else body + gear
            p = whole.principal
            out = {"mass": whole.mass, "structure": body.mass, "centre": whole.centre.tolist(),
                   "inertia": whole.inertia.tolist(), "principal_moments": p.moments.tolist(),
                   "principal_axes": p.axes.T.tolist(), "kind": p.kind}
            if a is not None:
                u = whole.unbalance(whole.centre if point is None else point, a)
                largest = whole.moment(a) >= p.moments[2] * (1.0 - 1e-6) and p.kind != "spherical"
                out |= {"static_unbalance": float(np.linalg.norm(u.static)),
                        "couple_unbalance": float(np.linalg.norm(u.couple)), "tilt_deg": float(np.degrees(p.tilt(a))),
                        "spin": "stays" if largest else "does not stay"}
            return out

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            xp, label = _design(state, res)
            cells = grid_moments(study.domain)

            def of(density: np.ndarray) -> MassDistribution:
                q = cells.properties(rho * density.reshape(-1))
                return MassDistribution.from_inertia(q.mass, q.centre, q.inertia)
            table = {"density": describe(of(xp)), "cut": describe(of((xp > threshold).astype(float)))}
            if state.get("result") is not None and study.domain.dim == 3:
                table["surface"] = describe(polyhedron_mass(state["result"].V, state["result"].F, rho))
            out: dict[str, Any] = {"design": label, **table}
            if folder is not None:
                Path(folder, "mass_properties.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8",
                                                                newline="\n")
            last, first = table[list(table)[-1]], table["density"]
            shift = float(np.linalg.norm(np.subtract(last["centre"], first["centre"])))
            text = f"mass {last['mass']:.4g} ({list(table)[-1]}), centre {np.round(last['centre'], 4).tolist()}, " \
                   f"{shift:.3g} from the design's"
            if a is not None:
                text += f"; tilt {last['tilt_deg']:.3g} deg, spin {last['spin']}"
            out["summary"] = text
            return out
        return step

    press = "force/length^2"
    register("post", "mass_properties", mass_report, types={"axis": None},
             units={"point": "length", "masses": "mass", "positions": "length"})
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
    register("response", "band_peak", band_peak, nested={"where": "selector", "added_mass_at": "selector"},
             types={"direction": None, "base": None, "band": None}, units={"added_mass": "mass"})
    register("response", "band_rms", band_rms, nested={"where": "selector", "added_mass_at": "selector"},
             types={"direction": None, "base": None, "band": None}, units={"added_mass": "mass"})
    register("response", "band_stress", band_stress, nested={"added_mass_at": "selector"},
             types={"base": None, "band": None}, units={"added_mass": "mass"})
    register("response", "excluded_band", excluded_band)
    register("post", "modal_report", modal_report)
    register("post", "frequency_response", frequency_response,
             nested={"watch_at": "selector", "force_at": "selector", "added_mass_at": "selector"},
             types={"watch": None, "force": None, "base": None}, units={"added_mass": "mass"})
    register("post", "random_vibration", random_vibration, nested={"added_mass_at": "selector"},
             types={"axis": None, "volume": None}, units={"allowable": "force/length^2", "added_mass": "mass"})
    register("post", "multi_axis_random", multi_axis_random, nested={"added_mass_at": "selector"},
             types={"volume": None}, units={"allowable": "force/length^2", "added_mass": "mass"})
    register("post", "fatigue_check", fatigue_check, nested={"exclude": "shape[]"}, types={"volume": None},
             units={"strength": "force/length^2"})
    register("post", "campbell", campbell, nested={"added_mass_at": "selector"}, types={"axis": None, "volume": None},
             units={"point": "length", "allowable": "force/length^2", "added_mass": "mass"})
    register("response", "fail_safe_compliance", fail_safe_compliance, types={"size": None, "stride": None,
                                                                             "protect": None})
    register("post", "damage_check", damage_check, types={"size": None, "stride": None, "protect": None,
                                                          "volume": None})
