"""Component constructors: steady flow, conjugate heat transfer and their responses (:mod:`toporlogy.fem.flow`,
:mod:`toporlogy.optimization.flow`)."""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from toporlogy.configuration import units
from toporlogy.configuration.helpers import checked_selector
from toporlogy.configuration.registry import REGISTRY, BuildContext, ConfigError, Param, join, register

_SPEED = "length/time"


def _nodes(ctx: BuildContext, spec: Any, path: str) -> np.ndarray:
    """Boundary nodes of a selector given inside a list of the physics block."""
    errors: list[tuple[str, str]] = []
    where = REGISTRY.resolve("selector", spec, path, errors)
    if errors or where is None:
        raise ConfigError(errors or f"{path}: a selector is required", "" if errors else path)
    sel = REGISTRY.build("selector", where, ctx, path)
    return np.asarray(checked_selector(ctx, sel, path).select(ctx.domain), np.int64)


def _entries(ctx: BuildContext, value: Any, key: str, spec: dict[str, Param]) -> list[dict[str, Any]]:
    """The mappings of list ``key`` with their parameters checked, converted and filled in; ``where`` as given."""
    out = []
    items = value if isinstance(value, list) else [value]
    system = None if ctx.config.get("units") is None else units.UnitSystem.from_config(ctx.config["units"])
    for i, item in enumerate(items):
        path = join(join(ctx.path, key), i)
        if not isinstance(item, dict) or "where" not in item:
            raise ConfigError(f"expected a mapping with where, {', '.join(spec)}", path)
        unknown = set(item) - set(spec) - {"where"}
        if unknown:
            raise ConfigError(f"unknown key(s) {sorted(unknown)}; expected where, {', '.join(spec)}", path)
        row: dict[str, Any] = {"nodes": _nodes(ctx, item["where"], join(path, "where")), "path": path}
        with units.use(system):
            for k, p in spec.items():
                if k not in item and p.required:
                    raise ConfigError(f"{k} is required", path)
                row[k] = p.coerce(item[k], join(path, k)) if k in item else p.default
        out.append(row)
    return out


def _flow(ctx: BuildContext, who: str, viscosity: float, density: float, inlets: Any, outlets: Any, symmetry: Any,
          rtol: float, max_iter: int) -> Any:
    """The :class:`~toporlogy.fem.flow.Flow` of the config: no-slip walls, then symmetry planes, outlets, inlets."""
    from toporlogy.fem.flow import Flow, PressureCondition, VelocityCondition, boundary_nodes, parabolic_inlet
    from toporlogy.fem.steady_heat import Film, exposed_faces
    d = ctx.domain
    if ctx.config.get("supports"):
        raise ValueError(f"{who} takes no supports: the walls are no-slip by themselves; give inlets, outlets and "
                         "symmetry")
    if ctx.config.get("load_cases"):
        raise ValueError(f"{who} takes no load_cases: the flow is driven by inlets and outlets")
    ins = _entries(ctx, inlets or [], "inlets", {"velocity": Param("velocity", type=list, unit=_SPEED),
                                                 "profile": Param("profile", "parabolic", str)})
    outs = _entries(ctx, outlets or [], "outlets", {"pressure": Param("pressure", 0.0, float, unit="force/length^2"),
                                                    "tangential": Param("tangential", "fixed", str),
                                                    "strong": Param("strong", False, bool)})
    sym = _entries(ctx, symmetry or [], "symmetry", {})
    if not ins and len(outs) < 2:
        raise ValueError(f"{who} needs inlets (a velocity), or at least two outlets with different pressures")
    rim, dim = boundary_nodes(d), d.dim
    for e in [*ins, *outs, *sym]:
        if not np.isin(e["nodes"], rim).all():
            raise ConfigError("the nodes must lie on the boundary of the part", join(e["path"], "where"))
    # walls: every boundary face that is not entirely inside one inlet, outlet or symmetry plane
    faces = exposed_faces(d, Film(1.0, 0.0, 0.0, 0.0), None, "fixed", name="walls").nodes
    open_face = np.zeros(len(faces), bool)
    for e in [*ins, *outs, *sym]:
        open_face |= np.isin(faces, e["nodes"]).all(axis=1)
    wall = np.unique(faces[~open_face])
    X = np.asarray(d.node_coords(), float)
    vel: list[Any] = []
    pre: list[Any] = []

    def normal_axis(e: dict[str, Any]) -> int:
        flat = np.flatnonzero(np.ptp(X[e["nodes"]], axis=0) < 1e-9 * d.h)
        if flat.size != 1:
            raise ConfigError("the nodes must lie in one plane x, y or z = const", join(e["path"], "where"))
        return int(flat[0])
    for e in sym:
        vel.append(VelocityCondition(e["nodes"], (normal_axis(e),), np.zeros((len(e["nodes"]), 1))))
    for e in outs:
        if e["tangential"] not in ("fixed", "free"):
            raise ConfigError(f"tangential: fixed | free, got {e['tangential']!r}", e["path"])
        if e["tangential"] == "fixed":
            comps = tuple(a for a in range(dim) if a != normal_axis(e))
            vel.append(VelocityCondition(e["nodes"], comps, np.zeros((len(e["nodes"]), len(comps)))))
        pre.append(PressureCondition(e["nodes"], e["pressure"], e["strong"]))
    for e in ins:
        v = np.asarray(e["velocity"], float)
        if v.shape != (dim,):
            raise ConfigError(f"velocity must have {dim} components", join(e["path"], "velocity"))
        if e["profile"] == "parabolic":
            vel.append(parabolic_inlet(d, e["nodes"], v))
        elif e["profile"] == "uniform":
            vel.append(VelocityCondition(e["nodes"], tuple(range(dim)), np.tile(v, (len(e["nodes"]), 1))))
        else:
            raise ConfigError(f"profile: parabolic | uniform, got {e['profile']!r}", e["path"])
    walls = VelocityCondition(wall, tuple(range(dim)), np.zeros((len(wall), dim)))
    uniform = [e["nodes"] for e in ins if e["profile"] == "uniform"]
    if uniform:                                            # a uniform inlet keeps its speed up to the edge of the wall
        keep = np.setdiff1d(wall, np.concatenate(uniform))
        walls = VelocityCondition(keep, tuple(range(dim)), np.zeros((len(keep), dim)))
    # the wall comes last, so a node shared with an outlet or a symmetry plane does not slip
    return Flow(d, viscosity, density, [*vel, walls], pre, rtol=rtol, max_iter=max_iter)


def _selected(ctx: BuildContext, where: Any, key: str) -> np.ndarray:
    return np.asarray(checked_selector(ctx, where, key).select(ctx.domain), np.int64)


def register_flow() -> None:
    """Register the physics ``flow`` and ``conjugate_heat`` and the flow responses."""

    def flow(ctx: BuildContext, viscosity: float, alpha_max: float, density: float = 0.0, inlets: Any = None,
             outlets: Any = None, symmetry: Any = None, warm_start: bool = True, rtol: float = 1e-10,
             max_iter: int = 30, element: str | None = None) -> Any:
        """Steady incompressible flow with a Brinkman resistance (fem.flow, docs/foundations/prereg/TMD_T3_flow.md):
        Navier-Stokes, density 0 = Stokes flow. A full element (x = 1) is solid: resistance alpha_max x E / E0, with
        interpolation ramp as the usual choice (emin_ratio = alpha_min / alpha_max). inlets: list of {where: selector,
        velocity: [u, v(, w)] (peak value), profile: parabolic | uniform}; outlets: {where, pressure: 0, tangential:
        fixed | free, strong: false} (strong fixes the nodal pressures and loses some mass on a coarse mesh);
        symmetry: {where} (no normal velocity); every other boundary face is a no-slip wall. No supports, no
        load_cases. Responses flow_dissipation, pressure_drop, fluid_volume. Q4 / H8, equal-order velocity and
        pressure with SUPG / PSPG, laminar and steady only."""
        from toporlogy.fem.flow import FlowPhysics
        _element(ctx, "flow", element)
        f = _flow(ctx, "flow", viscosity, density, inlets, outlets, symmetry, rtol, max_iter)
        return FlowPhysics(f, alpha_max, float(ctx.material["E0"]), warm_start)

    def conjugate_heat(ctx: BuildContext, viscosity: float, alpha_max: float, k_fluid: float, k_solid: float,
                       heat_capacity: float, density: float = 0.0, inlets: Any = None, outlets: Any = None,
                       symmetry: Any = None, inlet_temperature: float = 0.0, temperatures: Any = None,
                       source_density: float = 0.0, power: float = 0.0, source: Any = None, q_conductivity: float = 0.0,
                       warm_start: bool = True, rtol: float = 1e-10, max_iter: int = 30,
                       element: str | None = None) -> Any:
        """Physics flow and the energy equation in fluid and solid (forced convection: the flow does not depend on
        the temperature). Conductivity k_fluid + (k_solid - k_fluid) x / (1 + q_conductivity (1 - x)); heat_capacity =
        density x specific heat of the fluid, per volume. The inlets are at inlet_temperature; temperatures: list of
        {where, value} fixes more nodes; heat enters as source_density (per volume, every active element) and / or
        power (total) over the nodes of source. Other boundaries are adiabatic. Responses of physics flow and of
        heat_conduction."""
        from toporlogy.fem.flow import AdvectionHeat, ConjugateHeatPhysics
        from toporlogy.fem.transient_heat import nodal_source
        _element(ctx, "conjugate_heat", element)
        d = ctx.domain
        f = _flow(ctx, "conjugate_heat", viscosity, density, inlets, outlets, symmetry, rtol, max_iter)
        fixed = [(e["nodes"], float(inlet_temperature)) for e in _entries(ctx, inlets or [], "inlets", {
            "velocity": Param("velocity", type=list, unit=_SPEED), "profile": Param("profile", "parabolic", str)})]
        fixed += [(e["nodes"], float(e["value"])) for e in _entries(
            ctx, temperatures or [], "temperatures", {"value": Param("value", type=float, unit="temperature")})]
        if not fixed:
            raise ValueError("conjugate_heat needs an inlet or temperatures (a fixed temperature somewhere)")
        nodes = np.concatenate([n for n, _ in fixed])
        value = np.concatenate([np.full(len(n), v) for n, v in fixed])
        q = nodal_source(d, source_density) if source_density else np.zeros(d.nn)
        if power:
            if source is None:
                raise ValueError("conjugate_heat: power needs source (a selector)")
            at = _selected(ctx, source, "source")
            np.add.at(q, at, float(power) / at.size)
        elif source is not None:
            raise ValueError("conjugate_heat: source needs power (the total heat input)")
        heat = AdvectionHeat(f, heat_capacity, nodes, value)
        return ConjugateHeatPhysics(f, heat, q, alpha_max, k_fluid, k_solid, q_conductivity,
                                    float(ctx.material["E0"]), warm_start)

    def _element(ctx: BuildContext, who: str, element: str | None) -> None:
        want = "Q4" if ctx.domain.dim == 2 else "H8"
        if element is not None and element != want:
            raise ValueError(f"{who} supports Q4 (2-D) and H8 (3-D) only, got {element!r} in {ctx.domain.dim}-D")

    fluid = {"viscosity": "force*time/length^2", "density": "mass/length^3", "alpha_max": "force*time/length^4"}
    register("physics", "flow", flow, units=fluid)
    register("physics", "conjugate_heat", conjugate_heat, nested={"source": "selector"}, units={
        **fluid, "k_fluid": "power/length/temperature", "k_solid": "power/length/temperature",
        "heat_capacity": "energy/length^3/temperature", "inlet_temperature": "temperature",
        "source_density": "power/length^3", "power": "power"})

    def _needs_flow(ctx: BuildContext, who: str) -> None:
        if getattr(ctx.physics, "name", "") not in ("flow", "conjugate_heat"):
            raise ValueError(f"{who} needs physics flow or conjugate_heat")

    def flow_dissipation(ctx: BuildContext) -> Any:
        """Integral of (alpha u.u + mu grad u : (grad u + grad u^T)) / 2, half of the power lost by the flow (physics
        flow, conjugate_heat)."""
        from toporlogy.optimization.flow import FlowDissipation
        _needs_flow(ctx, "flow_dissipation")
        return FlowDissipation()

    def pressure_drop(ctx: BuildContext, inlet: Any, outlet: Any) -> Any:
        """Mean nodal pressure over inlet minus the mean over outlet (selectors); physics flow, conjugate_heat."""
        from toporlogy.optimization.flow import PressureDrop
        _needs_flow(ctx, "pressure_drop")
        return PressureDrop(_selected(ctx, inlet, "inlet"), _selected(ctx, outlet, "outlet"))

    def fluid_volume(ctx: BuildContext, weighted: Sequence[Any] | bool = False) -> Any:
        """1 - mean physical density: the empty (fluid) share of the part; no state solve."""
        from toporlogy.optimization.flow import FluidVolume
        return FluidVolume(bool(weighted))

    register("response", "flow_dissipation", flow_dissipation)
    register("response", "pressure_drop", pressure_drop, nested={"inlet": "selector", "outlet": "selector"})
    register("response", "fluid_volume", fluid_volume, types={"weighted": bool})
