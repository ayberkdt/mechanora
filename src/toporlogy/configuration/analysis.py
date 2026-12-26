"""A stress analysis from one file: ``python -m toporlogy analyse FILE``.

The file says what the part is, how it is meshed, what holds it, what loads it and what the user wants to know::

    name: lug
    units: {length: mm, force: N}             # then values may have units: 210 GPa, 5 kN, 7850 kg/m^3
    part:
      type: extruded                          # rectangle, box, drawing, extruded, revolved, solid, file
      outline: {type: rectangle, lo: [0, 0], hi: [80, 40], names: [bottom, right, top, left], radii: 5}
      holes: [{type: circle, centre: [60, 20], radius: 8, name: bore}]
      height: 10
      n: 3
    mesh: {size: 6, element: T10, near: {bore: 2}}
    material: {E: 210 GPa, nu: 0.3, yield: 355 MPa}
    supports: [{type: fixed, where: left}]
    loads:
      pull: [{type: bearing, where: bore, force: [5 kN, 0, 0]}]
      up: [{type: bearing, where: bore, force: [0, 2 kN, 0]}]
    combinations: {ultimate: {pull: 1.5, up: 1.5}}
    solve: {error: 0.05, peak: 0.03}          # refine the mesh until the estimated errors are this small
    limits: [{stress: von_mises, upper: 355 MPa, safety: 1.5}]

**Fields.** Pressure, traction, temperature and heat flux take ``field: "0.2 * (30 - z)"`` instead of a number: a
formula of the place (:mod:`toporlogy.configuration.formulas`) in the units of the file.

**Heat.** Steady conduction, alone or as a load. Faces that are not named are insulated::

    material: {E: 210 GPa, nu: 0.3, alpha: 1.2e-5, k: 45 W/m/K}
    heat:
      boundaries:
        - {type: temperature, where: left, value: 400 K}
        - {type: convection, where: [top, right], h: 80 W/m^2/K, ambient: 293 K}
        - {type: flux, where: bore, value: 2e4 W/m^2}
      reference: 293 K                        # the temperature at which the part has no stress
    loads: {hot: [{type: temperature, from: heat}]}

**Places.** ``where`` is the name of a side, face or set, a list of names, or a mapping: ``{x: min}``, ``{y: 12.5}``,
``{z: [0, 5]}``, ``{set: bore, z: 5}`` (all given conditions together) or ``{shape: {type: cylinder, …}}`` for the
faces on the surface of a shape. Several parts: ``parts: {plate: {…}, pin: {…}}``; their sets are ``plate.left``,
``pin.bore`` and so on, their regions ``plate``, ``pin``; what touches needs a ``tie``.

This module reads and checks the file (every error with its place) and builds meshes and models;
:mod:`toporlogy.execution.analyse` runs them and writes the results.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration import units as units_module
from toporlogy.configuration.drawings import SIDES, lengths, read_mapping, read_outline, typed
from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.formulas import Formula
from toporlogy.configuration.registry import REGISTRY, BuildContext, ConfigError, Param, join, suggest
from toporlogy.core import drawing as dr
from toporlogy.fem.mesh.files import read_mesh, renamed
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError, OnMesh, cut_open, interface_facets
from toporlogy.fem.mesh.planar import SizeField, mesh_outline
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined, revolve
from toporlogy.fem.mesh.stuffing import tetrahedra

__all__ = ["Analysis", "ANALYSIS_KEYS", "LIMITS", "RESULTS", "SECTIONS", "TABLES", "place_text", "read_analysis",
           "select", "support_name"]

_L, _P = "length", "force/length^2"

ANALYSIS_KEYS = ("name", "schema_version", "units", "part", "parts", "plane", "thickness", "mesh", "material",
                 "materials", "points", "supports", "connections", "heat", "loads", "combinations", "solve", "modes",
                 "results", "limits", "output")


TABLES: dict[str, dict[str, dict[str, Param]]] = {
    "part": {
        "rectangle": _table(_p("size", ..., list, _L), _p("cells", ..., list), _p("origin", None, list, _L)),
        "box": _table(_p("size", ..., list, _L), _p("cells", ..., list), _p("origin", None, list, _L)),
        "drawing": SIDES,
        "extruded": {**SIDES, **_table(_p("height", None, float, _L), _p("n", 1, int), _p("layers", None, list),
                                        _p("start", 0.0, float, _L))},
        "revolved": {**SIDES, **_table(_p("angle", 360.0, float), _p("n", 24, int))},
        "solid": _table(_p("shapes"), _p("faces", None), _p("bounds", None, list, _L), _p("sharp", 40.0, float)),
        "file": _table(_p("path", ..., str), _p("scale", 1.0, float), _p("names", None)),
    },
    "support": {
        "fixed": _table(_p("where"), _p("components", "all"), _p("name", None, str)),
        "roller": _table(_p("where"), _p("name", None, str)),
        "springs": _table(_p("where"), _p("normal", 0.0, float, "force/length^3"),
                          _p("tangential", 0.0, float, "force/length^3")),
        "point": _table(_p("point", ..., str), _p("components", "all"), _p("stiffness", None), _p("name", None, str)),
    },
    "connection": {
        "tie": _table(_p("from"), _p("to"), _p("tol", None, float, _L), _p("method", "mortar", str)),
        "cyclic": _table(_p("low"), _p("high"), _p("degrees", ..., float), _p("axis", "z")),
        "bolt": _table(_p("name", ..., str), _p("between", ..., list), _p("force", None, float, "force"),
                       _p("shortening", None, float, _L), _p("case", None, str)),
    },
    "load": {
        "pressure": _table(_p("where"), _p("value", None, float, _P), _p("field", None, str)),
        "traction": _table(_p("where"), _p("value", None, list, _P), _p("field", None, list)),
        "force": _table(_p("where"), _p("force", None, list, "force"), _p("moment", None, list, "force*length"),
                        _p("about", None, list, _L)),
        "hydrostatic": _table(_p("where"), _p("density", ..., float, "mass/length^3"), _p("level", ..., float, _L),
                              _p("g", ..., float, "length/time^2"), _p("up", None, list)),
        "bearing": _table(_p("where"), _p("force", ..., list, "force")),
        "gravity": _table(_p("acceleration", ..., list, "length/time^2")),
        "spin": _table(_p("rate", ..., float, "1/time"), _p("axis", "z"), _p("point", None, list, _L)),
        "temperature": _table(_p("change", None, float, "temperature difference"), _p("field", None, str),
                              _p("from", None, str)),
        "displacement": _table(_p("where"), _p("components", "all"), _p("value", ..., list, _L), _p("name", None, str)),
        "point": _table(_p("point", ..., str), _p("force", None, list, "force"),
                        _p("moment", None, list, "force*length")),
    },
    "boundary": {
        "temperature": _table(_p("where"), _p("value", None, float, "temperature"), _p("field", None, str),
                              _p("name", None, str)),
        "convection": _table(_p("where"), _p("h", ..., float, "power/length^2/temperature"),
                             _p("ambient", ..., float, "temperature"), _p("name", None, str)),
        "flux": _table(_p("where"), _p("value", None, float, "power/length^2"), _p("field", None, str),
                       _p("name", None, str)),
    },
}
ONE_OF = {"pressure": ("value", "field"), "traction": ("value", "field"), "temperature": ("change", "field", "from"),
          "boundary temperature": ("value", "field"), "boundary flux": ("value", "field")}
"""Entries that need exactly one of these keys."""
_HEAT = _table(_p("boundaries", [], list), _p("source", None), _p("reference", None, float, "temperature"))
_SOURCE = _table(_p("value", None, float, "power/length^3"), _p("field", None, str), _p("region", None, str))

_MESH = _table(_p("size", None, float, _L), _p("element", None, str), _p("near", None), _p("growth", 0.3, float),
               _p("arc", None, float), _p("layers", 2.0, float), _p("min_angle", 28.0, float))
_MATERIAL = _table(_p("E", None, float, _P), _p("nu", None, float), _p("rho", 0.0, float, "mass/length^3"),
                   _p("alpha", 0.0, float, "1/temperature"), _p("yield", None, float, _P),
                   _p("k", None, float, "power/length/temperature"))
_POINT = _table(_p("where"), _p("at", None, list, _L), _p("rigid", True, bool))
_SOLVE = _table(_p("method", "auto", str), _p("error", None, float), _p("peak", None, float), _p("rounds", 12, int),
                _p("max_cells", 200_000, int))
_OUTPUT = _table(_p("folder", "runs", str), _p("vtu", True, bool), _p("report", True, bool))
_LAYER = _table(_p("height", ..., float, _L), _p("n", 1, int), _p("regions", None, list))
LIMITS = {
    "stress": _table(_p("stress", ..., str), _p("upper", ..., float, _P), _p("safety", 1.0, float), _p("where", None),
                     _p("region", None, str), _p("cases", None, list)),
    "displacement": _table(_p("displacement", ..., str), _p("upper", ..., float, _L), _p("safety", 1.0, float),
                           _p("where", None), _p("cases", None, list)),
    "frequency": _table(_p("frequency", ..., int), _p("lower", ..., float, "1/time")),
    "temperature": _table(_p("temperature", ..., str), _p("upper", None, float, "temperature"),
                          _p("lower", None, float, "temperature"), _p("where", None)),
}
RESULTS = {
    "displacement": _table(_p("displacement", ..., str), _p("where", None), _p("at", None, list, _L),
                           _p("take", "max", str), _p("name", None, str)),
    "stress": _table(_p("stress", ..., str), _p("where", None), _p("at", None, list, _L), _p("region", None, str),
                     _p("take", "max", str), _p("name", None, str)),
    "reaction": _table(_p("reaction", ..., str), _p("about", None, list, _L), _p("name", None, str)),
    "point": _table(_p("point", ..., str), _p("name", None, str)),
    "temperature": _table(_p("temperature", ..., str), _p("where", None), _p("at", None, list, _L),
                          _p("name", None, str)),
}
SECTIONS = {"mesh": _MESH, "material": _MATERIAL, "points": _POINT, "heat": _HEAT, "source": _SOURCE,
            "layers": _LAYER, "solve": _SOLVE, "output": _OUTPUT}
"""Entries without a type."""
STRESSES = ("von_mises", "max_principal", "min_principal", "xx", "yy", "zz", "yz", "xz", "xy")
COMPONENTS = ("size", "x", "y", "z")
TAKES = ("max", "min", "mean")


# ------------------------------------------------------------------------------------------------ reading
def _by_key(spec: Any, tables: Mapping[str, dict[str, Param]], path: str, errors: list[tuple[str, str]]
            ) -> dict[str, Any]:
    """An entry that is named by its first key, ``{stress: von_mises, …}``."""
    hit = [k for k in tables if isinstance(spec, Mapping) and k in spec]
    if len(hit) != 1:
        errors.append((path, f"expected one of the keys {', '.join(tables)}"))
        return {}
    return {"kind": hit[0], **read_mapping(spec, tables[hit[0]], path, errors)}


@dataclass
class _Part:
    """One part: how it is made for an element size."""

    name: str                                                              # "" for the only part of a file
    spec: dict[str, Any]
    mesh: dict[str, Any]
    outline: dr.Outline | None = None
    shape: Any = None
    faces: dict[str, Any] = field(default_factory=dict)
    file: Mesh | None = None

    @property
    def fixed(self) -> bool:
        """The mesh cannot be made anew."""
        return self.spec["type"] in ("rectangle", "box", "file")

    @property
    def free(self) -> bool:
        """Cells of one size only."""
        return self.spec["type"] == "solid"

    def make(self, size: Any) -> Mesh:
        s, m = self.spec, self.mesh
        kind, element = s["type"], m["element"]
        if kind == "file":
            assert self.file is not None
            return self.file
        if kind == "rectangle":
            nx, ny = s["cells"]
            lx, ly = s["size"]
            return rectangle(nx, ny, lx, ly, element, s["origin"])
        if kind == "box":
            (i, j, k), (a, b, c) = s["cells"], s["size"]
            return box(i, j, k, a, b, c, element, s["origin"])
        own = m["size"]
        if isinstance(size, SizeField):
            if self.free:
                raise TypeError("tetrahedra of free shapes have one size")
            h: Any = lambda X: np.minimum(size(X), own)
        else:
            h = min(float(size), own)
        if kind == "solid":
            return tetrahedra(self.shape, h, element, named=self.faces or None, sharp=s["sharp"],
                              bounds=None if s["bounds"] is None else tuple(s["bounds"]))
        assert self.outline is not None
        plane = {"T10": "T6", "T4": "T3", "H8": "Q4"}.get(element, element)
        flat = mesh_outline(self.outline, h, plane, near=m["near"], growth=m["growth"], arc=m["arc"],
                            layers=m["layers"], min_angle=m["min_angle"])
        if kind == "drawing":
            return flat
        if kind == "revolved":
            return revolve(flat, s["angle"], s["n"])
        if s["layers"]:
            return extrude(flat, [SweepLayer(v["height"], v["n"], None if v["regions"] is None else
                                             tuple(v["regions"])) for v in s["layers"]], start=s["start"])
        return extrude(flat, s["height"], s["n"], s["start"])


@dataclass
class Analysis:
    """A checked file. ``mesher`` and ``setup`` are what :func:`toporlogy.fem.mesh.recovery.adapt` needs."""

    name: str
    folder: Path
    spec: dict[str, Any]
    parts: list[_Part]
    units: units_module.UnitSystem | None

    @property
    def dim(self) -> int:
        return 2 if self.parts[0].spec["type"] in ("rectangle", "drawing") else \
            self.parts[0].file.dim if self.parts[0].file is not None else 3

    @property
    def size(self) -> float:
        return max(float(p.mesh["size"] or 0.0) for p in self.parts)

    @property
    def can_refine(self) -> bool:
        return not any(p.fixed for p in self.parts)

    def mesher(self, size: Any = None) -> Mesh:
        """The mesh of all parts, bolts cut open."""
        size = self.size if size is None else size
        whole: Mesh | None = None
        for p in self.parts:
            m = p.make(size)
            if p.name:
                own = {k: (p.name if len(m.regions) <= 1 else f"{p.name}.{k}") for k in m.regions}
                m = replace(m, facet_sets={f"{p.name}.{k}": v for k, v in m.facet_sets.items()},
                            node_sets={f"{p.name}.{k}": v for k, v in m.node_sets.items()},
                            regions={own[k]: v for k, v in m.regions.items()} or {p.name: 0})
            whole = m if whole is None else joined(whole, m, tol=0.0)
        assert whole is not None
        for c in self.spec["connections"]:
            if c["type"] == "bolt":
                a, b = c["between"]
                whole = cut_open(whole, interface_facets(whole, a, b), c["name"])
        return whole

    def setup(self, mesh: Mesh) -> ElasticModel:
        """The model on a mesh: materials, supports, connections, loads."""
        s = self.spec
        only_heat = not self.is_elastic
        mats = {k: Elastic(E=1.0, nu=0.0) if only_heat else
                Elastic(E=v["E"], nu=v["nu"], rho=v["rho"], alpha=v["alpha"]) for k, v in s["materials"].items()}
        one = len(mats) == 1 and "" in mats
        m = ElasticModel(mesh, mats[""] if one else mats, plane=s["plane"], thickness=s["thickness"])
        step = "points"
        if s["heat"] is not None:
            m.heat = self.heat_model(mesh).solve()
        try:
            for name, p in s["points"].items():
                step = f"points.{name}"
                m.remote(name, select(m, p["where"], True), at=p["at"], rigid=p["rigid"])
            for i, c in enumerate(s["supports"]):
                step = f"supports.{i}"
                self._support(m, c, i)
            for i, c in enumerate(s["connections"]):
                step = f"connections.{i}"
                if c["type"] == "tie":
                    m.tie(select(m, c["from"], True), select(m, c["to"], True), tol=c["tol"], method=c["method"])
                elif c["type"] == "cyclic":
                    m.cyclic(select(m, c["low"], True), select(m, c["high"], True), c["degrees"], c["axis"])
                else:
                    m.pretension(c["name"], c["force"], c["shortening"],
                                 case=c["case"] or next(iter(s["loads"]), "load"))
            for case, loads in s["loads"].items():
                for i, q in enumerate(loads):
                    step = f"loads.{case}.{i}"
                    self._load(m, q, case)
        except (ModelError, ValueError) as e:
            raise ConfigError(str(e), step) from e
        return m

    @property
    def is_elastic(self) -> bool:
        """There is something to solve for displacements."""
        s = self.spec
        return bool(s["loads"] or s["modes"]) or any(c["type"] == "bolt" for c in s["connections"])

    def heat_model(self, mesh: Mesh) -> HeatModel:
        """Conduction on a mesh, from the section ``heat``."""
        s, step = self.spec, "heat"
        k = {name: v["k"] for name, v in s["materials"].items()}
        try:
            m = HeatModel(mesh, k[""] if len(k) == 1 and "" in k else k, s["thickness"])
            for i, b in enumerate(s["heat"]["boundaries"]):
                step = f"heat.boundaries.{i}"
                name = b["name"] or place_text(b["where"])
                given = b.get("value") if b.get("field") is None else b["field"]
                if b["type"] == "temperature":
                    m.held(select(m, b["where"], False), given, name)
                elif b["type"] == "convection":
                    m.convection(select(m, b["where"], True), b["h"], b["ambient"], name)
                else:
                    m.flux(select(m, b["where"], True), given, name)
            for i, q in enumerate(s["heat"]["source"]):
                step = f"heat.source.{i}"
                m.source(q["value"] if q["field"] is None else q["field"], q["region"],
                         "source" if q["region"] is None else f"source in {q['region']}")
        except (ModelError, ValueError) as e:
            raise ConfigError(str(e), step) from e
        return m

    def _support(self, m: ElasticModel, c: dict[str, Any], i: int) -> None:
        kind = c["type"]
        if kind == "point":
            if c["stiffness"] is not None:
                m.spring_remote(c["point"], c["stiffness"])
                return
            m.fix_remote(c["point"], c["components"])
        elif kind == "springs":
            m.springs(select(m, c["where"], True), c["normal"], c["tangential"])
            return
        elif kind == "fixed":
            m.fix(select(m, c["where"], False), c["components"])
        else:
            m.roller(select(m, c["where"], True))
        m.rows[-1].label = support_name(c, i)

    def _load(self, m: ElasticModel, q: dict[str, Any], case: str) -> None:
        kind = q["type"]
        if kind == "gravity":
            m.gravity(q["acceleration"], case=case)
        elif kind == "spin":
            m.spin(q["rate"], q["axis"], q["point"], case=case)
        elif kind == "temperature":
            m.temperature(m.heat.T - self.spec["heat"]["reference"] if q["from"] is not None else
                          q["change"] if q["field"] is None else q["field"], case=case)
        elif kind == "point":
            m.load_remote(q["point"], q["force"], q["moment"], case=case)
        elif kind == "displacement":
            v = q["value"]
            m.fix(select(m, q["where"], False), q["components"], v[0] if len(v) == 1 else v, case=case)
            m.rows[-1].label = q["name"] or f"displacement {place_text(q['where'])}"
        else:
            f = select(m, q["where"], True)
            if kind == "pressure":
                m.pressure(f, q["value"] if q["field"] is None else q["field"], case=case)
            elif kind == "traction":
                parts = q["field"]
                m.traction(f, np.asarray(q["value"], float) if parts is None else
                           lambda x: np.stack([p(x) for p in parts], axis=1), case=case)
            elif kind == "force":
                m.force(f, q["force"], q["moment"], q["about"], case=case)
            elif kind == "hydrostatic":
                m.hydrostatic(f, q["density"], q["g"], q["level"], up=q["up"], case=case)
            else:
                m.bearing(f, q["force"], case=case)


def support_name(c: Mapping[str, Any], i: int) -> str:
    """Name of a support in the results."""
    if c.get("name"):
        return str(c["name"])
    return f"point {c['point']}" if c["type"] == "point" else place_text(c["where"]) or f"support {i}"


def place_text(on: Any) -> str:
    """A place in words."""
    if isinstance(on, str):
        return on
    if isinstance(on, list):
        return " + ".join(place_text(v) for v in on)
    return ", ".join(f"{k}: {v}" for k, v in on.items() if k != "tol") if isinstance(on, Mapping) else ""


def select(model: OnMesh, on: Any, faces: bool) -> Any:
    """Facets (nf, 2) or, with ``faces`` False, nodes of a place (module notes)."""
    mesh = model.mesh
    if isinstance(on, str):
        return model.facets(on) if faces else model.nodes(on)
    if isinstance(on, list | tuple):
        got = [select(model, v, faces) for v in on]
        return np.unique(np.concatenate(got), axis=0)
    size = float(np.ptp(mesh.points, axis=0).max())
    tol = float(on.get("tol", 1e-6 * size))
    used = mesh.points[mesh.used_nodes()]

    def inside(X: np.ndarray) -> np.ndarray:
        ok = np.ones(len(X), bool)
        for key, v in on.items():
            if key in ("tol", "set"):
                continue
            if key == "shape":
                ok &= np.abs(v.sdf(X)) < max(tol, 1e-4 * size)
                continue
            i = "xyz".index(key)
            if isinstance(v, list | tuple):
                ok &= (X[:, i] >= v[0] - tol) & (X[:, i] <= v[1] + tol)
            else:
                c = used[:, i].min() if v == "min" else used[:, i].max() if v == "max" else float(v)
                ok &= np.abs(X[:, i] - c) <= tol
        return ok
    if "set" not in on:
        return model.facets(inside) if faces else model.nodes(inside)
    if faces:
        f = model.facets(on["set"])
        f = f[np.array([inside(x).all() for x in mesh.points[mesh.facet_nodes(f)]], bool)]
    else:
        f = model.nodes(on["set"])
        f = f[inside(mesh.points[f])]
    if not len(f):
        raise ModelError(f"nothing of {on['set']!r} is at {place_text({k: v for k, v in on.items() if k != 'set'})}")
    return f


def _place(on: Any, dim: int, path: str, errors: list[tuple[str, str]], context: BuildContext) -> Any:
    """``on`` with numbers instead of values with units, shapes built."""
    if isinstance(on, str):
        return on
    if isinstance(on, list) and on:
        return [_place(v, dim, f"{path}.{i}", errors, context) for i, v in enumerate(on)]
    if not isinstance(on, Mapping) or not on:
        errors.append((path, "expected a name, a list of names, or {x: min | max | number | [from, to], set: name, "
                       "shape: {…}}"))
        return ""
    out: dict[str, Any] = {}
    for k, v in on.items():
        if k == "shape":
            before = len(errors)
            spec = REGISTRY.resolve("shape", v, join(path, "shape"), errors)
            if spec is not None and len(errors) == before:
                out[k] = REGISTRY.build("shape", spec, context, join(path, "shape"))
        elif k == "set":
            out[k] = str(v)
        elif k in ("x", "y", "z", "tol")[:dim] or k == "tol":
            out[k] = v if v in ("min", "max") else lengths(v, join(path, k), errors)
        else:
            errors.append((join(path, str(k)), f'unknown key "{k}"; there are {", ".join("xyz"[:dim])}, set, shape, '
                           "tol"))
    return out


def _parts(raw: Mapping[str, Any], folder: Path, errors: list[tuple[str, str]], context: BuildContext) -> list[_Part]:
    if ("part" in raw) == ("parts" in raw):
        errors.append(("part", "one of part and parts is needed"))
        return []
    many = raw.get("parts") if "parts" in raw else {"": raw["part"]}
    if not isinstance(many, Mapping) or not many:
        errors.append(("parts", "expected a mapping name → part"))
        return []
    out = []
    for name, spec in many.items():
        path = f"parts.{name}" if name else "part"
        own = dict(spec) if isinstance(spec, Mapping) else spec
        mesh_spec = own.pop("mesh", None) if isinstance(own, dict) else None
        s = typed(own, TABLES["part"], "part", path, errors)
        if not s:
            continue
        given = {**(raw.get("mesh") or {}), **(mesh_spec or {})}
        m = read_mapping(given, _MESH, "mesh" if mesh_spec is None else join(path, "mesh"), errors)
        if not m:
            continue
        part = _Part(str(name), s, m)
        if not any(p == path or p.startswith(path + ".") for p, _ in errors):
            _prepare(part, path, folder, errors, context)
        out.append(part)
    return out


def _prepare(p: _Part, path: str, folder: Path, errors: list[tuple[str, str]], context: BuildContext) -> None:
    """Drawings, shapes and files of a part; the element that goes with it."""
    s, m = p.spec, p.mesh
    kind = s["type"]
    flat = kind in ("rectangle", "drawing")
    allowed = ("T3", "T6", "Q4", "Q9") if flat else ("T4", "T10") if kind == "solid" else ("T4", "T10", "H8")
    if kind == "file":
        where = Path(s["path"])
        where = where if where.is_absolute() else folder / where
        try:
            p.file = read_mesh(where, s["scale"])
            if s["names"]:
                p.file = renamed(p.file, {str(k): str(v) for k, v in s["names"].items()})
        except (OSError, ValueError) as e:
            errors.append((join(path, "path"), str(e)))
        return
    m["element"] = m["element"] or ("T6" if flat else "T10")
    if m["element"] not in allowed:
        errors.append(("mesh.element", f"{m['element']} is not possible for {kind}; there are {', '.join(allowed)}"))
    if kind in ("rectangle", "box"):
        d = 2 if flat else 3
        for key in ("size", "cells"):
            if len(s[key]) != d:
                errors.append((join(path, key), f"needs {d} numbers"))
        s["cells"] = [int(v) for v in s["cells"]]
        return
    if m["size"] is None:
        errors.append(("mesh.size", "is missing: the length of the cells"))
    near = m["near"]
    if near is not None:
        m["near"] = {str(k): lengths(v, f"mesh.near.{k}", errors) for k, v in near.items()}
    if kind == "solid":
        before = len(errors)
        shapes = _shapes(s["shapes"], join(path, "shapes"), errors)
        if len(errors) > before:
            return
        from toporlogy.configuration.helpers import _combine
        p.shape = _combine([REGISTRY.build("shape", v, context, f"{path}.shapes.{i}") for i, v in enumerate(shapes)])
        for name, v in (s["faces"] or {}).items():
            before = len(errors)
            got = _shapes([v], f"{path}.faces.{name}", errors)
            if got and len(errors) == before:
                p.faces[str(name)] = REGISTRY.build("shape", got[0], context, f"{path}.faces.{name}")
        return
    p.outline = read_outline(s, path, errors)
    if kind == "extruded":
        if (s["height"] is None) == (s["layers"] is None):
            errors.append((join(path, "height"), "one of height and layers is needed"))
        elif s["layers"] is not None:
            s["layers"] = [read_mapping(v, _LAYER, f"{path}.layers.{i}", errors) for i, v in enumerate(s["layers"])]


def _shapes(specs: Any, path: str, errors: list[tuple[str, str]]) -> list[dict[str, Any]]:
    specs = specs if isinstance(specs, list) else [specs]
    out = [REGISTRY.resolve("shape", v, f"{path}.{i}", errors) for i, v in enumerate(specs)]
    return [v for v in out if v is not None]


def read_analysis(source: str | Path | Mapping[str, Any], folder: str | Path | None = None) -> Analysis:
    """Read and check a file (or its content as a mapping, with the ``folder`` for relative paths). Raises
    :class:`~toporlogy.configuration.registry.ConfigError` with all problems and their places."""
    from toporlogy.configuration.components import register_all
    register_all()
    if isinstance(source, Mapping):
        raw, base, stem = dict(source), Path(folder or "."), "analysis"
    else:
        import yaml
        path = Path(source)
        try:
            raw = yaml.safe_load(path.read_text(encoding="utf-8"))
        except OSError as e:
            raise ConfigError(str(e)) from e
        except yaml.YAMLError as e:
            raise ConfigError(f"no valid YAML: {e}") from e
        base, stem = Path(folder) if folder is not None else path.parent, path.stem
    if not isinstance(raw, dict):
        raise ConfigError("the file must be a mapping with part, mesh, material, supports, loads …")
    errors: list[tuple[str, str]] = []
    for k in raw:
        if k not in ANALYSIS_KEYS:
            errors.append((str(k), f'unknown key "{k}"{suggest(str(k), ANALYSIS_KEYS)}'))
    try:
        units_module.check_schema_version(raw.get("schema_version"))
        system = None if raw.get("units") is None else units_module.UnitSystem.from_config(raw["units"])
    except units_module.UnitError as e:
        raise ConfigError(str(e), "units") from e
    context = BuildContext(extra={"folder": base})
    with units_module.use(system):
        a = Analysis(str(raw.get("name") or stem), base, {}, _parts(raw, base, errors, context), system)
        a.spec = _rest(raw, a, errors, context)
    if errors:
        raise ConfigError(errors)
    return a


def _rest(raw: Mapping[str, Any], a: Analysis, errors: list[tuple[str, str]], context: BuildContext) -> dict[str, Any]:
    """Everything but the parts. Problems of the parts are in ``errors`` already; all of them are told at once."""
    known = bool(a.parts) and all(p.spec["type"] != "file" or p.file is not None for p in a.parts)
    dim = a.dim if known else 3
    dims = {2 if p.spec["type"] in ("rectangle", "drawing") else p.file.dim if p.file is not None else 3
            for p in a.parts}
    if known and len(dims) > 1:
        errors.append(("parts", "plane and solid parts do not go into one model"))
    out: dict[str, Any] = {"plane": str(raw.get("plane", "stress")), "thickness": 1.0}
    if out["plane"] not in ("stress", "strain"):
        errors.append(("plane", f"stress or strain, got {out['plane']!r}"))
    if "thickness" in raw:
        one = _table(_p("thickness", 1.0, float, _L))
        out.update(read_mapping({"thickness": raw["thickness"]}, one, "", errors))
        if known and dim == 3:
            errors.append(("thickness", "is for plane parts only"))
    if ("material" in raw) == ("materials" in raw):
        errors.append(("material", "one of material and materials (region → material) is needed"))
        out["materials"] = {}
    elif "material" in raw:
        out["materials"] = {"": read_mapping(raw["material"], _MATERIAL, "material", errors)}
    else:
        given = raw["materials"] if isinstance(raw["materials"], Mapping) else {}
        out["materials"] = {str(k): read_mapping(v, _MATERIAL, f"materials.{k}", errors) for k, v in given.items()}
        if not given:
            errors.append(("materials", "expected a mapping region → {E, nu, …}"))

    def entries(key: str) -> list[Any]:
        v = raw.get(key) or []
        return v if isinstance(v, list) else [v]

    def entry(spec: Any, kind: str, path: str) -> dict[str, Any]:
        out = typed(spec, TABLES[kind], kind, path, errors)
        if not out or kind not in ("load", "boundary"):
            return out
        return formulas(out, ONE_OF.get(("boundary " if kind == "boundary" else "") + out["type"], ()), path)

    def formulas(spec: dict[str, Any], keys: tuple[str, ...], path: str) -> dict[str, Any]:
        given = [k for k in keys if spec.get(k) is not None]
        if keys and len(given) != 1 and all(k in spec for k in keys):
            errors.append((path, f"needs one of {', '.join(keys)}" + (f", got {' and '.join(given)}" if given else "")))
        elif spec.get("field") is not None:
            many = isinstance(spec["field"], list)
            texts = spec["field"] if many else [spec["field"]]
            try:
                if many and len(texts) != dim:
                    raise ConfigError(f"needs {dim} formulas, one for each direction", join(path, "field"))
                f = [Formula(str(t), dim, join(path, "field")) for t in texts]
                spec["field"] = f if many else f[0]
            except ConfigError as e:
                errors.extend(e.errors)
        return spec

    def places(spec: dict[str, Any], path: str) -> dict[str, Any]:
        for k in ("where", "from", "to", "low", "high"):
            if spec.get(k) is not None:
                spec[k] = _place(spec[k], dim, join(path, k), errors, context)
        return spec
    pts = raw.get("points") or {}
    out["points"] = {str(k): places(read_mapping(v, _POINT, f"points.{k}", errors), f"points.{k}")
                     for k, v in pts.items()}
    out["supports"] = [places(entry(v, "support", f"supports.{i}"), f"supports.{i}")
                       for i, v in enumerate(entries("supports"))]
    out["connections"] = [places(entry(v, "connection", f"connections.{i}"), f"connections.{i}")
                          for i, v in enumerate(entries("connections"))]
    loads = raw.get("loads") or {}
    loads = loads if isinstance(loads, Mapping) else {"load": loads}
    out["loads"] = {}
    for case, items in loads.items():
        items = items if isinstance(items, list) else [items]
        out["loads"][str(case)] = [places(entry(v, "load", f"loads.{case}.{i}"), f"loads.{case}.{i}")
                                   for i, v in enumerate(items)]
    bolts = [c for c in out["connections"] if c.get("type") == "bolt"]
    for c in bolts:
        if c.get("case") and c["case"] not in out["loads"]:
            out["loads"][c["case"]] = []
    if not out["loads"] and not bolts and not (raw.get("modes") or 0) and "heat" not in raw:
        errors.append(("loads", "are missing (or modes: the number of natural frequencies, or heat)"))
    out["heat"] = _heat(raw, out, entry, places, formulas, errors)
    cases = list(out["loads"]) or (["load"] if bolts else [])
    out["combinations"] = {}
    for name, f in (raw.get("combinations") or {}).items():
        if not isinstance(f, Mapping) or not f or any(not isinstance(v, int | float) for v in f.values()):
            errors.append((f"combinations.{name}", "expected a mapping case → factor"))
            continue
        for k in f:
            if str(k) not in cases:
                errors.append((f"combinations.{name}.{k}", f'no load case "{k}"{suggest(str(k), cases)}'))
        if str(name) in cases:
            errors.append((f"combinations.{name}", "is the name of a load case already"))
        out["combinations"][str(name)] = {str(k): float(v) for k, v in f.items()}
    names = [*cases, *out["combinations"]]
    out["solve"] = read_mapping(raw.get("solve") or {}, _SOLVE, "solve", errors)
    if out["solve"].get("error") is not None and a.parts and not a.can_refine:
        errors.append(("solve.error", "a mesh from a file, a rectangle or a box cannot be refined; without this key "
                       "the error is estimated only"))
    if out["solve"].get("error") is not None and not out["loads"] and not bolts:
        errors.append(("solve.error", "refines for stresses and needs loads"))
    if out["solve"].get("peak") is not None and out["solve"].get("error") is None:
        errors.append(("solve.peak", "needs solve.error as well"))
    n = raw.get("modes") or 0
    out["modes"] = n if isinstance(n, int) and n >= 0 else 0
    if out["modes"] != n:
        errors.append(("modes", f"expected a number of natural frequencies, got {n!r}"))
    if out["modes"] and any(not m.get("rho") for m in out["materials"].values()):
        errors.append(("modes", "every material needs a density (rho)"))
    if out["loads"] or bolts or out["modes"]:
        for name, m in out["materials"].items():
            at = f"materials.{name}" if name else "material"
            errors += [(join(at, key), "is missing") for key in ("E", "nu") if key in m and m[key] is None]
    out["results"] = [places(_by_key(v, RESULTS, f"results.{i}", errors), f"results.{i}")
                      for i, v in enumerate(entries("results"))]
    out["limits"] = [places(_by_key(v, LIMITS, f"limits.{i}", errors), f"limits.{i}")
                     for i, v in enumerate(entries("limits"))]
    for key in ("results", "limits"):
        for i, v in enumerate(out[key]):
            path = f"{key}.{i}"
            kind = v.get("kind")
            if kind == "temperature" and out["heat"] is None:
                errors.append((path, "there is no section heat"))
            if kind == "temperature" and key == "limits" and (v.get("upper") is None) == (v.get("lower") is None):
                errors.append((path, "needs one of upper and lower"))
            if kind in ("stress", "displacement", "reaction", "point") and not out["loads"] and not bolts:
                errors.append((path, "there are no loads"))
            for word, options in (("stress", STRESSES), ("displacement", COMPONENTS), ("take", TAKES),
                                  ("temperature", TAKES)):
                if word in v and v[word] not in options:
                    errors.append((join(path, word), f'"{v[word]}"{suggest(str(v[word]), options)}; there are '
                                   f"{', '.join(options)}"))
            for k in v.get("cases") or []:
                if k not in names:
                    errors.append((join(path, "cases"), f'no load case "{k}"{suggest(str(k), names)}'))
            if v.get("kind") == "frequency" and not 1 <= v.get("frequency", 0) <= out["modes"]:
                errors.append((join(path, "frequency"), f"the number of a mode, 1 to modes ({out['modes']})"))
            if v.get("kind") == "point" and v.get("point") not in out["points"]:
                errors.append((join(path, "point"), f'no point "{v.get("point")}"'))
            if v.get("where") is not None and v.get("at") is not None:
                errors.append((path, "one of where and at"))
    for i, c in enumerate(out["supports"]):
        if c.get("type") == "point" and c.get("point") not in out["points"]:
            errors.append((f"supports.{i}.point", f'no point "{c.get("point")}"'
                           + suggest(str(c.get("point")), list(out["points"]))))
    for case, items in out["loads"].items():
        for i, q in enumerate(items):
            if q.get("type") == "point" and q.get("point") not in out["points"]:
                errors.append((f"loads.{case}.{i}.point", f'no point "{q.get("point")}"'))
    out["output"] = read_mapping(raw.get("output") or {}, _OUTPUT, "output", errors)
    return out


def _heat(raw: Mapping[str, Any], out: dict[str, Any], entry: Any, places: Any, formulas: Any,
          errors: list[tuple[str, str]]) -> dict[str, Any] | None:
    """The section ``heat``, and the loads that need it."""
    wants = [f"loads.{case}.{i}.from" for case, items in out["loads"].items() for i, q in enumerate(items)
             if q.get("from") is not None]
    for case, items in out["loads"].items():
        for i, q in enumerate(items):
            if q.get("from") not in (None, "heat"):
                errors.append((f"loads.{case}.{i}.from", f'expected heat, got "{q["from"]}"'))
    if raw.get("heat") is None:
        errors += [(p, "there is no section heat") for p in wants]
        return None
    h = read_mapping(raw["heat"], _HEAT, "heat", errors)
    if not h:
        return None
    h["boundaries"] = [places(entry(v, "boundary", f"heat.boundaries.{i}"), f"heat.boundaries.{i}")
                       for i, v in enumerate(h["boundaries"])]
    given = h["source"]
    given = [] if given is None else given if isinstance(given, list) else [given]
    h["source"] = [formulas(read_mapping(v if isinstance(v, Mapping) else {"value": v}, _SOURCE, f"heat.source.{i}",
                                         errors), ("value", "field"), f"heat.source.{i}") for i, v in enumerate(given)]
    if not any(b.get("type") in ("temperature", "convection") for b in h["boundaries"]):
        errors.append(("heat.boundaries", "need a temperature or a convection, else no temperature is defined"))
    if wants and h.get("reference") is None:
        errors.append(("heat.reference", "is missing: the temperature at which the part has no stress"))
    if out["connections"]:
        errors.append(("heat", "does not cross ties, bolts and cyclic faces yet; draw the parts as regions of one"))
    for name, m in out["materials"].items():
        if "k" in m and m["k"] is None:
            errors.append((join(f"materials.{name}" if name else "material", "k"), "is missing: the conductivity"))
    return h
