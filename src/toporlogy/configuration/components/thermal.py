"""Component constructors: steady heat conduction with cooled surfaces and its responses
(:mod:`toporlogy.fem.steady_heat`, :mod:`toporlogy.optimization.thermal`).
"""
from __future__ import annotations

from typing import Any

import numpy as np

from toporlogy.configuration import units
from toporlogy.configuration.helpers import checked_selector
from toporlogy.configuration.registry import REGISTRY, BuildContext, ConfigError, Param, join, register

_FILM_KEYS = {"h": 0.0, "T_inf": 0.0, "emissivity": 0.0, "T_env": 0.0}
_FILM_UNITS = {"h": "power/length^2/temperature", "T_inf": "temperature", "emissivity": "", "T_env": "temperature"}
_STEFAN_BOLTZMANN_DIM = (0, 1, -3, -4)                     # W/(m² K⁴) = kg/(s³ K⁴)


def film_from(ctx: BuildContext, spec: Any, extra: dict[str, Any], path: str) -> tuple[Any, dict[str, Any]]:
    """(Film, the other keys with their defaults) of a mapping {h, T_inf, emissivity, T_env, ...}; values with units
    ("12 W/m^2/K") are converted by the config's ``units`` section."""
    from toporlogy.fem.steady_heat import Film
    if not isinstance(spec, dict):
        raise ConfigError(f"expected a mapping with {', '.join([*_FILM_KEYS, *extra])}, got {type(spec).__name__}",
                          path)
    unknown = set(spec) - set(_FILM_KEYS) - set(extra)
    if unknown:
        raise ConfigError(f"unknown key(s) {sorted(unknown)}; expected {', '.join([*_FILM_KEYS, *extra])}", path)
    system = None if ctx.config.get("units") is None else units.UnitSystem.from_config(ctx.config["units"])
    with units.use(system):
        v = {k: Param(k, d, float, unit=_FILM_UNITS[k]).coerce(spec.get(k, d), join(path, k))
             for k, d in _FILM_KEYS.items()}
    if v["h"] > 0 and "T_inf" not in spec:
        raise ConfigError("convection (h > 0) needs T_inf", path)
    if v["emissivity"] > 0 and "T_env" not in spec:
        raise ConfigError("radiation (emissivity > 0) needs T_env (0 for deep space without background)", path)
    try:
        film = Film(**v)
    except (TypeError, ValueError) as e:
        raise ConfigError(str(e), path) from None
    return film, {k: spec.get(k, v) for k, v in extra.items()}


def stefan_boltzmann_of(ctx: BuildContext, given: float | None) -> float:
    """σ in the model's units: the given value, else the SI value converted by the config's ``units`` section."""
    from toporlogy.fem.steady_heat import STEFAN_BOLTZMANN
    if given is not None:
        return float(given)
    spec = ctx.config.get("units")
    if spec is None:
        return STEFAN_BOLTZMANN
    try:
        system = units.UnitSystem.from_config(spec)
    except units.UnitError as e:                            # reported by the resolver; not reached in a normal build
        raise ConfigError(str(e), "units") from None
    if system.temperature_offset:
        raise ValueError("radiation needs absolute temperatures: use units.temperature: K")
    return system.from_si(STEFAN_BOLTZMANN, _STEFAN_BOLTZMANN_DIM)


def cooled_surfaces(ctx: BuildContext, surfaces: Any, interface: Any, sides: Any) -> list[Any]:
    """The :class:`~toporlogy.fem.steady_heat.FaceSet` list of the three config blocks."""
    from toporlogy.fem.steady_heat import exposed_faces, interface_faces, plate_sides
    d, out = ctx.domain, []
    for i, spec in enumerate(surfaces or []):
        path = join(join(ctx.path, "surfaces"), i)
        film, rest = film_from(ctx, spec, {"where": None, "weight": "density"}, path)
        nodes = None
        if rest["where"] is not None:
            errors: list[tuple[str, str]] = []
            where = REGISTRY.resolve("selector", rest["where"], join(path, "where"), errors)
            if errors or where is None:
                raise ConfigError(errors)
            sel = REGISTRY.build("selector", where, ctx, join(path, "where"))
            nodes = np.asarray(checked_selector(ctx, sel, f"surfaces.{i}.where").select(d), np.int64)
        if rest["weight"] not in ("density", "fixed"):
            raise ConfigError(f"weight: density | fixed, got {rest['weight']!r}", path)
        out.append(exposed_faces(d, film, nodes, rest["weight"], name=f"surface_{i}"))
    if interface is not None:
        film, rest = film_from(ctx, interface, {"rule": "difference", "outer": False}, join(ctx.path, "interface"))
        out.append(interface_faces(d, film, str(rest["rule"]), bool(rest["outer"])))
    if sides is not None:
        film, rest = film_from(ctx, sides, {"faces": 2}, join(ctx.path, "sides"))
        out.append(plate_sides(d, film, faces=int(rest["faces"])))
    return out


def _selected(ctx: BuildContext, where: Any, key: str) -> np.ndarray:
    return np.asarray(checked_selector(ctx, where, key).select(ctx.domain), np.int64)


def heat_sinks(ctx: BuildContext, who: str) -> np.ndarray:
    """Nodes of the supports (type fixed on every component) read as heat sinks; empty without supports."""
    cs = ctx.bc.constraints(0)
    if cs.needs_extension:
        raise ValueError(f"{who}: the supports are heat sinks; use support type fixed (no oblique rollers, pinned "
                         "bores or springs)")
    nodes, count = np.unique(np.asarray(cs.fixed, np.int64) // ctx.domain.dim, return_counts=True)
    if np.any(count != ctx.domain.dim):
        raise ValueError(f"{who}: the supports are heat sinks (temperature fixed on their nodes); use support type "
                         "fixed on every component (a node with only some components fixed is no sink)")
    return nodes


def _needs_heat(ctx: BuildContext, who: str) -> None:
    if getattr(ctx.physics, "name", "") not in ("heat_conduction", "conjugate_heat", "thermomechanical"):
        raise ValueError(f"{who} needs physics heat_conduction, conjugate_heat or thermomechanical")


def _heat_problem(ctx: BuildContext, who: str, sinks: list[tuple[np.ndarray, float]], conductivity: float,
                  source_density: float, power: float, source: np.ndarray | None, surfaces: Any, interface: Any,
                  sides: Any, stefan_boltzmann: float | None, rtol: float, max_iter: int) -> Any:
    """The :class:`~toporlogy.fem.steady_heat.SteadyHeatPhysics` of the config values."""
    from toporlogy.fem.steady_heat import SteadyHeat, SteadyHeatPhysics
    from toporlogy.fem.transient_heat import nodal_source
    d = ctx.domain
    q = nodal_source(d, source_density) if source_density else np.zeros(d.nn)
    if power:
        if source is None:
            raise ValueError(f"{who}: power needs source (a selector)")
        np.add.at(q, source, float(power) / source.size)
    elif source is not None:
        raise ValueError(f"{who}: source needs power (the total heat input)")
    faces = cooled_surfaces(ctx, surfaces, interface, sides)
    radiates = any(f.film.emissivity > 0 for f in faces)
    sigma = stefan_boltzmann_of(ctx, stefan_boltzmann) if radiates else 1.0
    model = SteadyHeat(d, sinks, faces, stefan_boltzmann=sigma, rtol=rtol, max_iter=max_iter)
    return SteadyHeatPhysics(model, q, conductivity=conductivity, E0=float(ctx.material["E0"]))


_HEAT_BLOCK = {"conductivity": Param("conductivity", 1.0, float, unit="power/length/temperature"),
               "source_density": Param("source_density", 0.0, float, unit="power/length^3"),
               "power": Param("power", 0.0, float, unit="power"), "source": Param("source"),
               "sinks": Param("sinks", None),
               "surfaces": Param("surfaces", None), "interface": Param("interface", None),
               "sides": Param("sides", None), "stefan_boltzmann": Param("stefan_boltzmann", None, float, nullable=True),
               "time": Param("time", None)}
_TIME_BLOCK = {"dt": Param("dt", type=float, unit="time"), "steps": Param("steps", type=int),
               "at": Param("at", None, list, nullable=True), "start": Param("start", 0.0, float, unit="temperature"),
               "capacity": Param("capacity", type=float, unit="energy/length^3/temperature"),
               "capacity_min_ratio": Param("capacity_min_ratio", 1e-3, float), "theta": Param("theta", 1.0, float)}


def _where(ctx: BuildContext, spec: Any, path: str) -> np.ndarray:
    """Nodes of a selector given inside a nested block."""
    errors: list[tuple[str, str]] = []
    where = REGISTRY.resolve("selector", spec, path, errors)
    if errors or where is None:
        raise ConfigError(errors or "a selector is required", path)
    sel = REGISTRY.build("selector", where, ctx, path)
    return np.asarray(checked_selector(ctx, sel, path).select(ctx.domain), np.int64)


def _heat_block(ctx: BuildContext, spec: Any) -> Any:
    """The heat problem of physics thermomechanical from its ``heat`` mapping."""
    path = join(ctx.path, "heat")
    if not isinstance(spec, dict):
        raise ConfigError(f"expected a mapping with {', '.join(_HEAT_BLOCK)}", path)
    unknown = set(spec) - set(_HEAT_BLOCK)
    if unknown:
        raise ConfigError(f"unknown key(s) {sorted(unknown)}; expected {', '.join(_HEAT_BLOCK)}", path)
    system = None if ctx.config.get("units") is None else units.UnitSystem.from_config(ctx.config["units"])
    with units.use(system):
        v: dict[str, Any] = {k: p.coerce(spec[k], join(path, k)) if k in spec and p.type is float else
                             spec.get(k, None if p.required else p.default) for k, p in _HEAT_BLOCK.items()}
        sinks = []
        for i, s in enumerate(v["sinks"] or []):
            sp = join(join(path, "sinks"), i)
            if not isinstance(s, dict) or set(s) != {"where", "value"}:
                raise ConfigError("expected {where: selector, value: temperature}", sp)
            value = Param("value", type=float, unit="temperature").coerce(s["value"], join(sp, "value"))
            sinks.append((_where(ctx, s["where"], join(sp, "where")), float(value)))
    source = None if v["source"] is None else _where(ctx, v["source"], join(path, "source"))
    if v["time"] is not None:
        return _warming(ctx, v, sinks, source, join(path, "time"))
    return _heat_problem(ctx, "thermomechanical.heat", sinks, v["conductivity"], v["source_density"], v["power"],
                         source, v["surfaces"], v["interface"], v["sides"], v["stefan_boltzmann"], 1e-11, 60)


def _warming(ctx: BuildContext, v: dict[str, Any], sinks: list[tuple[np.ndarray, float]], source: Any, path: str
             ) -> Any:
    """(transient heat problem, numbers of the chosen steps) of ``heat.time``."""
    from toporlogy.fem.transient_heat import TransientHeat, TransientHeatPhysics, nodal_source
    spec, d = v["time"], ctx.domain
    if not isinstance(spec, dict) or set(spec) - set(_TIME_BLOCK):
        raise ConfigError(f"expected a mapping with {', '.join(_TIME_BLOCK)}", path)
    for k in ("surfaces", "interface", "sides"):
        if v[k] is not None:
            raise ConfigError(f"{k}: a cooled surface is there for steady heat only, not with time", path)
    system = None if ctx.config.get("units") is None else units.UnitSystem.from_config(ctx.config["units"])
    with units.use(system):
        t = {k: p.default if k not in spec and not p.required else p.coerce(spec.get(k), join(path, k))
             for k, p in _TIME_BLOCK.items() if k != "at"}
        asked = [Param("at", type=float, unit="time").coerce(q, join(path, "at")) for q in spec.get("at") or []]
    dt, n = float(t["dt"]), int(t["steps"])
    steps = [round(q / dt) for q in asked] if asked else [n]
    if any(abs(q - s * dt) > 1e-6 * dt or not 1 <= s <= n for q, s in zip(asked, steps, strict=False)):
        raise ConfigError(f"times must be whole steps of {dt:g} up to {n * dt:g}", join(path, "at"))
    q = nodal_source(d, v["source_density"]) if v["source_density"] else np.zeros(d.nn)
    if v["power"]:
        if source is None:
            raise ConfigError("power needs source (a selector)", path)
        np.add.at(q, source, float(v["power"]) / source.size)
    nodes = np.concatenate([np.zeros(0, np.int64), *(s for s, _ in sinks)])
    values = np.concatenate([np.zeros(0), *(np.full(len(s), T) for s, T in sinks)])
    heat = TransientHeat(d, nodes, values, theta=t["theta"])
    return TransientHeatPhysics(heat, q, dt, n, T0=t["start"], conductivity=v["conductivity"],
                                E0=float(ctx.material["E0"]), capacity=t["capacity"],
                                capacity_min_ratio=t["capacity_min_ratio"]), steps


def register_thermal() -> None:
    """Register the physics ``heat_conduction``, ``thermomechanical`` and the temperature responses."""

    def heat_conduction(ctx: BuildContext, conductivity: float = 1.0, source_density: float = 0.0,
                        power: float = 0.0, source: Any = None, sink_temperature: float = 0.0,
                        surfaces: Any = None, interface: Any = None, sides: Any = None,
                        stefan_boltzmann: float | None = None, rtol: float = 1e-11, max_iter: int = 60,
                        element: str | None = None) -> Any:
        """Steady heat conduction with film convection and radiation (fem.steady_heat, docs/foundations/prereg/
        TMD_T1_steady_heat.md): conductivity k = conductivity x E / E0. The state is the nodal temperature; the
        supports (type fixed) are the heat sinks at sink_temperature (optional when a surface cools the part); no
        load_cases: the heat input is source_density (per volume, every active element) and / or power (total) spread
        over the nodes of source. surfaces: list of {where: selector, h, T_inf, emissivity, T_env, weight: density |
        fixed} on exposed faces; interface: {h, T_inf, emissivity, T_env, rule: difference | product, outer: false}
        on the solid / void interface of the design; sides: {h, T_inf, emissivity, T_env, faces: 2} on the broad
        sides of a 2-D plate of the domain's thickness. Radiation needs absolute temperatures and
        stefan_boltzmann in the model's units (null: SI, or converted by the units section). Responses
        thermal_compliance, mean_temperature, peak_temperature. Q4 / H8."""
        d = ctx.domain
        want = "Q4" if d.dim == 2 else "H8"
        if element is not None and element != want:
            raise ValueError(f"heat_conduction supports Q4 (2-D) and H8 (3-D) only, got {element!r} in {d.dim}-D")
        if ctx.config.get("load_cases"):
            raise ValueError("heat_conduction takes no load_cases: the heat input is physics.source_density and / or "
                             "physics.power at physics.source")
        sinks = heat_sinks(ctx, "heat_conduction")
        return _heat_problem(ctx, "heat_conduction", [(sinks, float(sink_temperature))] if sinks.size else [],
                             conductivity, source_density, power, None if source is None else
                             _selected(ctx, source, "source"), surfaces, interface, sides, stefan_boltzmann, rtol,
                             max_iter)

    register("physics", "heat_conduction", heat_conduction, nested={"source": "selector"},
             units={"sink_temperature": "temperature", "conductivity": "power/length/temperature",
                    "source_density": "power/length^3", "power": "power"})

    def thermomechanical(ctx: BuildContext, alpha: Any = None, heat: Any = None, T_ref: float = 0.0,
                         element: str | None = None) -> Any:
        """Elasticity with the thermal load of a temperature field that the design changes (fem.thermomechanical,
        docs/foundations/prereg/TMD_T4_thermomechanical.md): first the steady heat problem of heat: {conductivity,
        source_density, power, source, sinks: [{where, value}], surfaces, interface, sides, stefan_boltzmann, time}
        (keys as in physics heat_conduction; the supports hold the part mechanically, so sinks are listed here), then
        K(E) u = F + F_th(E, T - T_ref). time: {dt, steps, at: [times], start, capacity, theta: 1} follows the warming
        from the temperature start on, without cooled surfaces; the load cases of the responses are the times then, and
        the file has one load case, which acts at all of them. alpha: thermal expansion (number or symmetric tensor);
        T_ref: stress-free temperature. Load cases are mechanical (they may be zero). Responses: compliance (F_tot.U),
        displacement, stress (with the thermal strain removed), and the temperature responses. Q4 / H8, one support
        set."""
        from toporlogy.configuration.helpers import material_model
        from toporlogy.fem.thermoelastic import ThermoElastic
        from toporlogy.fem.thermomechanical import ThermoMechanicalInTime, ThermoMechanicalPhysics
        bcs, d = ctx.bc, ctx.domain
        if alpha is None or heat is None:
            raise ValueError("thermomechanical needs alpha (thermal expansion coefficient) and heat (the heat problem)")
        if len({id(bcs.constraints(i)) for i in range(len(bcs.cases))}) > 1:
            raise ValueError("thermomechanical needs one support set (no per-case supports)")
        cs = bcs.constraints(0)
        if cs.needs_extension:
            raise ValueError("thermomechanical supports zero displacements along x / y / z only (no oblique rollers, "
                             "pinned bores or springs)")
        mm = material_model(ctx)
        D = None if mm.elasticity is None else np.asarray(mm.elasticity, float)
        if D is not None and D.ndim != 2:
            raise ValueError("thermomechanical needs one material D (no per-element material field)")
        plane = str(ctx.material.get("plane", "stress")) if d.dim == 2 else "stress"
        if d.dim == 2 and plane == "strain" and mm.orthotropic:
            raise ValueError("thermomechanical in plane strain is isotropic only (the thermal stress uses the 3-D "
                             "isotropic C)")
        te = ThermoElastic(d, cs.fixed, alpha, nu=float(ctx.material["nu"]), T_ref=float(T_ref), element=element,
                           plane=plane, D=D)
        problem = _heat_block(ctx, heat)
        return ThermoMechanicalInTime(te, *problem) if isinstance(problem, tuple) else ThermoMechanicalPhysics(
            te, problem)

    register("physics", "thermomechanical", thermomechanical, types={"alpha": None},
             units={"alpha": "temperature^-1", "T_ref": "temperature"})

    def thermal_compliance(ctx: BuildContext, reference: float | None = None) -> Any:
        """Heat input times temperature rise, sum Q_i (T_i - T_ref) (physics heat_conduction); reference: T_ref,
        null = the coldest sink or ambient temperature."""
        from toporlogy.optimization.thermal import ThermalCompliance
        _needs_heat(ctx, "thermal_compliance")
        return ThermalCompliance(reference)

    def mean_temperature(ctx: BuildContext, where: Any = None) -> Any:
        """Mean nodal temperature of the selected nodes (null: every node of the part); physics heat_conduction."""
        from toporlogy.fem.heat import element_nodes
        from toporlogy.optimization.thermal import MeanTemperature
        _needs_heat(ctx, "mean_temperature")
        d = ctx.domain
        return MeanTemperature(np.unique(element_nodes(d, d.active_elements)) if where is None else
                               _selected(ctx, where, "where"))

    def peak_temperature(ctx: BuildContext, T_max: float, where: Any = None, reference: float | None = None,
                         aggregate: str = "pnorm", parameter: float = 8.0, adaptive: float | None = 0.5,
                         q: float = 0.0) -> Any:
        """Largest temperature ratio (T - T_ref) / (T_max - T_ref) of the selected nodes (null: every node of the
        part), aggregated as for stress (max | pnorm | pmean | ks | ks_lower | induced_exponential | induced_power;
        adaptive ties the aggregate to the true maximum); the constraint T <= T_max is this response <= 1 (default
        upper). reference: T_ref, null = the coldest sink or ambient. q: relaxation by the nodal density."""
        from toporlogy.optimization.local import Aggregated
        from toporlogy.optimization.thermal import TemperatureRatio
        _needs_heat(ctx, "peak_temperature")
        r = Aggregated(TemperatureRatio(ctx.domain, T_max, None if where is None else
                                        _selected(ctx, where, "where"), reference, q),
                       aggregate, parameter, adaptive, name="peak_temperature")
        r.config_upper = 1.0
        r.config_scale = 1.0
        return r

    register("response", "thermal_compliance", thermal_compliance, units={"reference": "temperature"})
    register("response", "mean_temperature", mean_temperature, nested={"where": "selector"})
    register("response", "peak_temperature", peak_temperature, nested={"where": "selector"},
             units={"T_max": "temperature", "reference": "temperature"})
