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
    if getattr(ctx.physics, "name", "") not in ("heat_conduction", "conjugate_heat"):
        raise ValueError(f"{who} needs physics heat_conduction or conjugate_heat")


def register_thermal() -> None:
    """Register the physics ``heat_conduction`` and its responses."""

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
        from toporlogy.fem.steady_heat import SteadyHeat, SteadyHeatPhysics
        from toporlogy.fem.transient_heat import nodal_source
        d = ctx.domain
        want = "Q4" if d.dim == 2 else "H8"
        if element is not None and element != want:
            raise ValueError(f"heat_conduction supports Q4 (2-D) and H8 (3-D) only, got {element!r} in {d.dim}-D")
        if ctx.config.get("load_cases"):
            raise ValueError("heat_conduction takes no load_cases: the heat input is physics.source_density and / or "
                             "physics.power at physics.source")
        q = nodal_source(d, source_density) if source_density else np.zeros(d.nn)
        if power:
            if source is None:
                raise ValueError("heat_conduction: power needs source (a selector)")
            at = _selected(ctx, source, "source")
            np.add.at(q, at, float(power) / at.size)
        elif source is not None:
            raise ValueError("heat_conduction: source needs power (the total heat input)")
        faces = cooled_surfaces(ctx, surfaces, interface, sides)
        sinks = heat_sinks(ctx, "heat_conduction")
        radiates = any(f.film.emissivity > 0 for f in faces)
        model = SteadyHeat(d, [(sinks, float(sink_temperature))] if sinks.size else [], faces,
                           stefan_boltzmann=stefan_boltzmann_of(ctx, stefan_boltzmann) if radiates else 1.0,
                           rtol=rtol, max_iter=max_iter)
        return SteadyHeatPhysics(model, q, conductivity=conductivity, E0=float(ctx.material["E0"]))

    register("physics", "heat_conduction", heat_conduction, nested={"source": "selector"},
             units={"sink_temperature": "temperature", "conductivity": "power/length/temperature",
                    "source_density": "power/length^3", "power": "power"})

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
