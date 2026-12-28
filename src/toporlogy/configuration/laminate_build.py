"""A config with ``domain: {type: laminate}``: thicknesses and angles of a laminated or sandwich shell, resolved and
built by its own path into a :class:`~toporlogy.configuration.build.Setup` around
:func:`~toporlogy.optimization.laminate_design.laminate_study`. Checks:
``docs/foundations/prereg/SD8_laminate_yaml.md``.

One consistent set of units chosen by the user (N, mm, t, s, for example); angles in degrees. Defaults in brackets:

.. code-block:: yaml

    name: sandwich_panel
    domain: {type: laminate, surface: rectangle, size: [800, 500], n: [24, 16]}      # or the cylinder of type shell
    materials:                            # E: [E1, E2, E3], G: [G12, G13, G23], nu: [nu12, nu13, nu23]; or E and nu
      ply: {E: [171420, 9080, 9080], G: [5290, 5290, 3130], nu: [0.32, 0.32, 0.45], rho: 1.57e-9,
            alpha: [-5.0e-7, 2.6e-5], strength: {Xt: 2323, Xc: 1200, Yt: 62.3, Yc: 199.8, S12: 92.3, S23: 80}}
      honeycomb: {E: [1, 1, 1000], G: [1, 310, 150], nu: [0, 0, 0], rho: 5.0e-11, alpha: 2.3e-5,
                  core: {S13: 1.5, S23: 0.85, cell: 4.8}}                         # core: {} marks a core without data
    variables: {t45: [0.05, 0.8], t0: [0.05, 0.8, 0.3], c: [6, 40]}               # lower, upper [, start: the middle]
    layup:                                # layers from the bottom to the top
      symmetric: true                     # the layers end in the middle and are mirrored                   [false]
      layers: [[ply, 45, t45], [ply, -45, t45], [ply, 0, t0]]       # material, angle, thickness; numbers or
      middle: [honeycomb, 0, c]                                     # variables, an angle also as -name    [no middle]
    zones: [{box: [[0, 0, -1], [100, 500, 1]], layup: {...}}]       # lay-ups of parts of the surface, the last wins []
    masses: [{box: [[320, 170, -1], [480, 330, 1]], mass: 0.012}]   # spread evenly over the nodes in the box        []
    supports: [{set: left, fix: [w]}, {box: [[0, 0, 0], [0, 0, 0]], fix: u}]         # set, fix: as domain type shell
    load_cases:                           # each with at least one of loads, gravity, temperature
      - name: launch
        loads: [{set: top, force: [0, -120000, 0], distribute: traction}]   # as domain type shell, or {box, force}
        gravity: [0, 0, -196133]          # force per mass on the plies of the present design and on the masses
      - {name: cold, temperature: {uniform: -70, gradient: 0.5}}                     # ΔT = uniform + z gradient
    objective: mass                       # or one of the responses below without a list of layers              [mass]
    constraints:                          # all but mass are ratios to what is required, with the limit 1
      - {type: mass, upper: 2.0}
      - {type: frequency, f_min: 60, n_modes: 6}                    # under: [cold]: while these load cases act
      - {type: buckling, load_factor: 1.5, n_modes: 4, cases: [launch]}
      - {type: strength, criterion: hashin, factor: 1.5}            # one constraint for every zone, layer and mode
      - {type: interlaminar, factor: 1.5, part: all}                # part: all | core | faces
      - {type: sandwich, factor: 1.5, knockdown: {wrinkling: 0.5, dimpling: 0.5}}
      - {type: delamination, G: 0.277, factor: 1.5}
      - {type: displacement, box: [[390, 240, -1], [410, 260, 1]], component: w, limit: 3.0}
    optimizer: gcmma                      # or mma                                                            [gcmma]
    run: {max_iter: 60, tol: 1.0e-5}      # these are the defaults here
    post:                                 #                                                                    [design]
      - {type: design, name: design}
      - {type: vtu, name: result}
      - {type: plies, name: plies, thickness: 0.131, core_step: 1, angles: [0, 45, -45, 90], per_half: [1, 16],
         balanced: true, min_share: 0.1, max_run: 2, max_turn: 90, outer: [45, -45], refine: 2, limit: 60}
      - {type: imperfect, name: imperfect, case: launch, amplitude: 0.5, of: plies, refine: 1, steps: 30, upto: 2.25}
    output: {folder: runs}

``factor`` divides the limit of an index, so all loads and temperatures of the case could grow by it. The post step
``design`` writes the values of the variables, the plies of every zone and the requirements; ``vtu`` displacements and
the largest indices.

``plies`` looks for the lightest lay-up of whole plies of one ``thickness`` and core sheets in steps of ``core_step``
that meets the same constraints (:mod:`~toporlogy.optimization.whole_plies`; the objective must be the mass, the lay-up
symmetric and the same everywhere). ``angles`` [those of the layup]; ``per_half``: fewest and most plies in a half
[1, 16]; ``core_range`` [the limits of its variable]; rules ``balanced`` [true], ``min_share`` [0], ``max_run``,
``max_turn``, ``outer`` [none]; ``refine``: what passes is computed again on a mesh so many times finer and has to pass
there too [2; 1: not];
``limit``: most sequences computed for one combination [60]. The step fails when nothing is found.

``imperfect`` is the answer that a buckling factor does not give (:mod:`~toporlogy.optimization.imperfect_panel`): the
surface deviates by ``amplitude`` (no default: measure or assume it) along the buckling mode of the load case ``case``
[the first], the load grows in ``steps`` [30] up to ``upto`` [1.5 times the largest required factor], and the strengths
and local instabilities of the study are taken from the bent shell. ``of``: the ``design`` [default] or the name of a
step ``plies`` before it. The step fails when a limit is reached before its required factor. On a cylinder the design
factor of NASA SP-8007 stands beside the result when the package ``uncertis`` is installed.

Steered fibres are Python only.
"""
from __future__ import annotations

import json
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.build import Setup, _resultant
from toporlogy.configuration.history_build import _mapping, _num
from toporlogy.configuration.mesh_build import (_SHELL_FIX, _check_loads, _domain_type, _loaded_fixed, _number_list,
                                                _resolve_shell_domain, _resolve_shell_loads, _resolve_shell_supports,
                                                _shell_components, _shell_forces, _shell_rank, _shell_sets,
                                                _shell_surface)
from toporlogy.configuration.registry import REGISTRY, BuildContext, ConfigError, Param, join, normalise_name, suggest
from toporlogy.configuration.resolve import _list, _section
from toporlogy.configuration.schema import _OUTPUT, _RUN

__all__ = ["LAMINATE_KEYS", "is_laminate_config", "resolve_laminate", "build_laminate", "laid_study"]

LAMINATE_KEYS = ("name", "domain", "materials", "variables", "layup", "zones", "masses", "supports", "load_cases",
                 "objective", "constraints", "optimizer", "run", "output", "post", "provenance", "schema_version")
_HERE = "domain type laminate"
_LIMITS = {**_RUN, "max_iter": Param("max_iter", 60, int), "tol": Param("tol", 1e-5, float)}
_STRENGTH = ("Xt", "Xc", "Yt", "Yc", "S12", "S13", "S23", "f12", "safety_factor")
# type -> parameters with their defaults; ... marks a required one
_RESPONSES: dict[str, dict[str, Any]] = {
    "mass": {}, "frequency": {"f_min": ..., "n_modes": 6, "under": None},
    "buckling": {"load_factor": 1.0, "n_modes": 4, "cases": None},
    "strength": {"criterion": "hashin", "alpha": 1.0, "factor": 1.0, "cases": None},
    "interlaminar": {"S13": None, "S23": None, "part": "all", "factor": 1.0, "cases": None},
    "sandwich": {"knockdown": {}, "factor": 1.0, "cases": None},
    "delamination": {"G": ..., "G_core": None, "factor": 1.0, "cases": None},
    "displacement": {"box": ..., "component": ..., "limit": ..., "cases": None}}
_OBJECTIVES = ("mass", "frequency", "buckling", "displacement")
_CHOICES = {"criterion": ("hashin", "tsai_wu"), "part": ("all", "core", "faces"), "component": _SHELL_FIX}
_Errors = list[tuple[str, str]]


def is_laminate_config(raw: Any) -> bool:
    """True when the ``domain`` of ``raw`` has ``type: laminate``."""
    return _domain_type(raw) == "laminate"


# ============================================================================================== resolve
def _numbers(raw: Any, path: str, n: int, errors: _Errors, positive: bool = False) -> list[float]:
    if not isinstance(raw, (list, tuple)) or len(raw) != n:
        errors.append((path, f"expected a list of {n} numbers, got {raw!r}"))
        return []
    out = [_num(v, join(path, i), errors, positive=positive) for i, v in enumerate(raw)]
    return [] if None in out else [float(v) for v in out if v is not None]


def _box(raw: Any, path: str, errors: _Errors) -> list[list[float]]:
    if not isinstance(raw, list) or len(raw) != 2:
        errors.append((path, f"expected two corners [[x, y, z], [x, y, z]], got {raw!r}"))
        return []
    out = [_number_list(v, join(path, i), 3, errors) for i, v in enumerate(raw)]
    if all(out) and any(a > b for a, b in zip(*out, strict=True)):
        errors.append((path, f"the first corner must hold the smaller coordinates, got {raw!r}"))
    return out


def _material(raw: Any, path: str, errors: _Errors) -> dict[str, Any]:
    m = _mapping(raw, path, ("E", "G", "nu", "rho", "alpha", "strength", "core"), errors, "a material of the layers")
    out: dict[str, Any] = {}
    if "E" not in m or "nu" not in m:
        errors.append((path, "E and nu are required"))
        return out
    if isinstance(m["E"], (list, tuple)):
        out["E"] = _numbers(m["E"], join(path, "E"), 3, errors, True)
        out["nu"] = _numbers(m["nu"], join(path, "nu"), 3, errors)
        if "G" not in m:
            errors.append((join(path, "G"), "three stiffnesses E need [G12, G13, G23]"))
        else:
            out["G"] = _numbers(m["G"], join(path, "G"), 3, errors, True)
    else:
        out["E"] = _num(m["E"], join(path, "E"), errors, positive=True)
        out["nu"] = _num(m["nu"], join(path, "nu"), errors)
        if "G" in m:
            errors.append((join(path, "G"), "an isotropic material (one E, one nu) has no G of its own"))
    if m.get("rho") is not None:
        out["rho"] = _num(m["rho"], join(path, "rho"), errors, positive=True)
    if m.get("alpha") is not None:
        a = m["alpha"]
        out["alpha"] = _numbers(a if isinstance(a, (list, tuple)) else [a, a], join(path, "alpha"), 2, errors)
    if m.get("strength") is not None:
        s = _mapping(m["strength"], join(path, "strength"), _STRENGTH, errors, "strengths of the ply")
        for k in ("Xt", "Xc", "Yt", "Yc", "S12"):
            if k not in s:
                errors.append((join(join(path, "strength"), k), "required strength is missing"))
        out["strength"] = {k: _num(v, join(join(path, "strength"), k), errors) for k, v in s.items()}
    if "core" in m:
        c = _mapping(m["core"], join(path, "core"), ("S13", "S23", "cell"), errors, "data of a core")
        out["core"] = {k: _num(v, join(join(path, "core"), k), errors, positive=True) for k, v in c.items()}
    return out


def _variables(raw: Any, errors: _Errors) -> dict[str, list[float]]:
    out: dict[str, list[float]] = {}
    if not isinstance(raw, dict) or not raw:
        errors.append(("variables", "expected a mapping name -> [lower, upper] or [lower, upper, start]"))
        return out
    for k, v in raw.items():
        p, name = join("variables", str(k)), str(k)
        if not name.isidentifier():
            errors.append((p, "the name of a variable has letters, digits and underscores, the first is no digit"))
        r = _numbers(v, p, 3 if isinstance(v, (list, tuple)) and len(v) == 3 else 2, errors)
        if r and not r[0] < r[1]:
            errors.append((p, f"lower < upper is required, got {r[:2]}"))
        elif len(r) == 3 and not r[0] <= r[2] <= r[1]:
            errors.append((p, f"the start must lie between {r[0]:g} and {r[1]:g}, got {r[2]:g}"))
        out[name] = r if len(r) != 2 else [*r, 0.5 * (r[0] + r[1])]
    return out


def _layer(raw: Any, path: str, materials: dict[str, Any], names: dict[str, Any], errors: _Errors) -> list[Any]:
    if isinstance(raw, dict):
        m = _mapping(raw, path, ("material", "angle", "thickness"), errors, "a layer")
        raw = [m.get("material"), m.get("angle", 0.0), m.get("thickness")]
    if not isinstance(raw, list) or len(raw) != 3:
        errors.append((path, "a layer is [material, angle, thickness]"))
        return []
    if raw[0] not in materials:
        errors.append((path, f"unknown material {raw[0]!r}{suggest(str(raw[0]), list(materials)) or ''} (materials: "
                             f"{', '.join(materials)})"))
    for what, v in (("angle", raw[1]), ("thickness", raw[2])):
        if isinstance(v, str):
            name = v.removeprefix("-") if what == "angle" else v
            if name not in names:
                errors.append((path, f"{what}: unknown variable {v!r}{suggest(name, list(names)) or ''} (variables: "
                                     f"{', '.join(names)})"))
        else:
            _num(v, f"{path} {what}", errors, positive=what == "thickness")
    return list(raw)


def _layup(raw: Any, path: str, materials: dict[str, Any], names: dict[str, Any], errors: _Errors) -> dict[str, Any]:
    m = _mapping({"layers": raw} if isinstance(raw, list) else raw, path, ("layers", "symmetric", "middle"), errors,
                 "a lay-up")
    sym = m.get("symmetric", False)
    if not isinstance(sym, bool):
        errors.append((join(path, "symmetric"), f"true or false, got {sym!r}"))
    out: dict[str, Any] = {"layers": [_layer(v, join(join(path, "layers"), i), materials, names, errors)
                                      for i, v in enumerate(_list(m.get("layers"), join(path, "layers"), errors, 1))],
                           "symmetric": bool(sym), "middle": None}
    if m.get("middle") is not None:
        out["middle"] = _layer(m["middle"], join(path, "middle"), materials, names, errors)
    return out


def _supports(raw: Any, sets: tuple[str, ...], errors: _Errors) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for i, s in enumerate(_list(raw, "supports", errors, 1)):
        p = join("supports", i)
        if isinstance(s, dict) and "box" in s:
            m = _mapping(s, p, ("box", "fix"), errors, "a support {box, fix}")
            out.append({"box": _box(m["box"], join(p, "box"), errors),
                        "fix": _shell_components(m.get("fix", "all"), join(p, "fix"), errors)})
        else:
            found: _Errors = []
            out += _resolve_shell_supports([s], sets, found, "")
            errors += [(p + e[0].removeprefix("0"), e[1]) for e in found]
    return out


def _cases_of(raw: Any, sets: tuple[str, ...], errors: _Errors) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for i, c in enumerate(_list(raw, "load_cases", errors, 1)):
        p = join("load_cases", i)
        m = _mapping(c, p, ("name", "loads", "gravity", "temperature"), errors, "a load case")
        if not any(m.get(k) for k in ("loads", "gravity", "temperature")):
            errors.append((p, "a load case needs loads, gravity or a temperature"))
        t = _mapping(m.get("temperature"), join(p, "temperature"), ("uniform", "gradient"), errors,
                     "a temperature change")
        name = str(m.get("name") or f"case{i + 1}")
        if name in [v["name"] for v in out]:
            errors.append((join(p, "name"), f'load case name "{name}" is used twice'))
        loads = []
        for j, ld in enumerate(_list(m.get("loads"), join(p, "loads"), errors)):
            q = join(join(p, "loads"), j)
            if isinstance(ld, dict) and "box" in ld:
                b = _mapping(ld, q, ("box", "force"), errors, "a load {box, force}")
                loads.append({"box": _box(b["box"], join(q, "box"), errors),
                              "force": _numbers(b.get("force"), join(q, "force"), 3, errors)})
            else:                                                    # one at a time: the messages carry the right index
                found: _Errors = []
                loads += _resolve_shell_loads([ld], "", sets, found)
                errors += [(q + e[0].removeprefix("0"), e[1]) for e in found]
        g = _numbers(m["gravity"], join(p, "gravity"), 3, errors) if m.get("gravity") else [0.0, 0.0, 0.0]
        out.append({"name": name, "loads": loads, "gravity": g, "temperature": {
            k: _num(t.get(k, 0.0), join(join(p, "temperature"), k), errors) for k in ("uniform", "gradient")}})
    return out


def _response(raw: Any, path: str, allowed: tuple[str, ...], cases: list[str], errors: _Errors,
              extra: tuple[str, ...] = ()) -> dict[str, Any] | None:
    spec = raw if isinstance(raw, dict) else {"type": raw}
    t = normalise_name(str(spec.get("type", "")))
    if t not in allowed:
        errors.append((path, f"response {spec.get('type')!r} is not supported here ({_HERE}: {' | '.join(allowed)})"))
        return None
    known = _RESPONSES[t]
    m = _mapping({k: v for k, v in spec.items() if k not in ("type", *extra)}, path, tuple(known), errors,
                 f"response {t}")
    out: dict[str, Any] = {"type": t}
    for k, default in known.items():
        p, v = join(path, k), m.get(k, default)
        if v is ...:
            errors.append((p, f"required key of the response {t} is missing"))
        elif k in ("cases", "under"):
            names = [v] if isinstance(v, str) else v
            if names is not None and (not isinstance(names, list) or not names or any(n not in cases for n in names)):
                errors.append((p, f"names of load cases ({', '.join(cases)}), got {v!r}"))
            out[k] = names
        elif k in _CHOICES:
            if v not in _CHOICES[k]:
                errors.append((p, f"{' | '.join(_CHOICES[k])}, got {v!r}"))
            out[k] = v
        elif k == "knockdown":
            s = _mapping(v, p, ("wrinkling", "dimpling", "crimping"), errors, "share of the theoretical load by mode")
            out[k] = {n: _num(x, join(p, n), errors, positive=True) for n, x in s.items()}
        elif k == "box":
            out[k] = _box(v, p, errors)
        elif k == "n_modes":
            if isinstance(v, bool) or not isinstance(v, int) or v < 1:
                errors.append((p, f"an integer >= 1, got {v!r}"))
            out[k] = v
        else:
            out[k] = None if v is None else _num(v, p, errors, positive=True)
    return out


def _post(raw: Any, r: dict[str, Any], errors: _Errors) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for i, s in enumerate(_list(raw, "post", errors)):
        p, spec = join("post", i), {"type": s} if isinstance(s, str) else s
        t = normalise_name(str(spec.get("type", ""))) if isinstance(spec, dict) else ""
        m = _mapping(spec, p, ("type", "name", *_OPTIONS.get(t, ())), errors, "a post step")
        if t not in _STEPS:
            errors.append((p, f"post step {m.get('type')!r} is not supported here ({_HERE}: {' | '.join(_STEPS)})"))
            continue
        name = m.get("name", "result" if t == "vtu" else t)
        if not isinstance(name, str) or not name or any(c in name for c in "/\\:") or name == "summary":
            errors.append((join(p, "name"), f"a file name without a folder, not summary, got {name!r}"))
        more = _plies_options(m, p, r, errors) if t == "plies" else \
            _imperfect_options(m, p, r, [s["name"] for s in out if s["type"] == "plies"], errors) if t == "imperfect" \
            else {}
        out.append({"type": t, "name": name, **more})
    return out


def _imperfect_options(m: dict[str, Any], path: str, r: dict[str, Any], before: list[str], errors: _Errors
                       ) -> dict[str, Any]:
    """Options of the post step ``imperfect``; ``before``: names of the steps ``plies`` that come first."""
    cases = [c["name"] for c in r.get("load_cases") or []]
    if m.get("amplitude") is None:
        errors.append((join(path, "amplitude"), "required: the largest deviation of the surface, measured or assumed"))
    case = m.get("case", cases[0] if cases else None)
    if case not in cases:
        errors.append((join(path, "case"), f"name of a load case ({', '.join(cases)}), got {case!r}"))
    of = m.get("of", "design")
    if of != "design" and of not in before:
        errors.append((join(path, "of"), f"design, or the name of a step plies before this one ({', '.join(before)}), "
                                         f"got {of!r}"))
    if not {c["type"] for c in r.get("constraints") or []} & {"strength", "interlaminar", "sandwich", "delamination"}:
        errors.append((path, "imperfect: no local limit in the constraints (strength, interlaminar, sandwich, "
                             "delamination)"))
    return {"case": case, "amplitude": None if m.get("amplitude") is None else _num(
                m["amplitude"], join(path, "amplitude"), errors, positive=True), "of": of,
            "refine": _whole(m.get("refine", 1), join(path, "refine"), errors),
            "steps": _whole(m.get("steps", 30), join(path, "steps"), errors),
            "upto": None if m.get("upto") is None else _num(m["upto"], join(path, "upto"), errors, positive=True)}


def _whole(v: Any, path: str, errors: _Errors) -> int:
    if isinstance(v, bool) or not isinstance(v, int) or v < 1:
        errors.append((path, f"an integer >= 1, got {v!r}"))
        return 1
    return v


def _plies_options(m: dict[str, Any], path: str, r: dict[str, Any], errors: _Errors) -> dict[str, Any]:
    """Options of the post step ``plies`` with their defaults; refuses a study that has no such step."""
    y, own = r.get("layup") or {}, len(errors)
    layers, mid = y.get("layers") or [], y.get("middle")
    if r.get("zones"):
        errors.append((path, "plies: one layup for the whole surface is required, this file has zones"))
    if not y.get("symmetric"):
        errors.append((path, "plies: the layup must be symmetric"))
    if len({v[0] for v in layers if v}) > 1:
        errors.append((path, "plies: all layers of the layup must have the same material"))
    if (r.get("objective") or {}).get("type") != "mass":
        errors.append((path, "plies: the objective must be mass, the step looks for the lightest lay-up"))
    if mid and isinstance(mid[1], str):
        errors.append((path, "plies: the angle of the middle layer must be a number"))
    angles = m.get("angles")
    if angles is None:
        angles = [v[1] for v in layers if v]
        if any(isinstance(a, str) for a in angles):
            errors.append((join(path, "angles"), "required, because angles of the layup are variables"))
            angles = []
        angles = list(dict.fromkeys(angles))
    elif not isinstance(angles, list) or not angles:
        errors.append((join(path, "angles"), f"expected a list of angles, got {angles!r}"))
        angles = []
    per = m.get("per_half", [1, 16])
    if not isinstance(per, list) or len(per) != 2 or any(isinstance(v, bool) or not isinstance(v, int) for v in per) \
            or not 1 <= per[0] <= per[1]:
        errors.append((join(path, "per_half"), f"expected [fewest, most] plies in a half, got {per!r}"))
    if not isinstance(m.get("balanced", True), bool):
        errors.append((join(path, "balanced"), f"true or false, got {m['balanced']!r}"))
    out: dict[str, Any] = {
        "thickness": None if "thickness" not in m else _num(m["thickness"], join(path, "thickness"), errors,
                                                             positive=True),
        "angles": [_num(a, join(join(path, "angles"), i), errors) for i, a in enumerate(angles)], "per_half": per,
        "balanced": m.get("balanced", True),
        "min_share": _num(m.get("min_share", 0.0), join(path, "min_share"), errors),
        "max_run": None if m.get("max_run") is None else _whole(m["max_run"], join(path, "max_run"), errors),
        "max_turn": None if m.get("max_turn") is None else _num(m["max_turn"], join(path, "max_turn"), errors,
                                                                positive=True),
        "outer": None if m.get("outer") is None else [_num(a, join(path, "outer"), errors) for a in _list(
            m["outer"], join(path, "outer"), errors, 1)],
        "refine": _whole(m.get("refine", 2), join(path, "refine"), errors),
        "limit": _whole(m.get("limit", 60), join(path, "limit"), errors), "core_step": None, "core_range": None}
    if out["thickness"] is None and len(errors) == own:
        errors.append((join(path, "thickness"), "required key is missing: the thickness of one ply"))
    if mid is None or not isinstance(mid[2], str):
        for k in ("core_step", "core_range"):
            if m.get(k) is not None:
                errors.append((join(path, k), "the layup has no middle layer whose thickness is a variable"))
        return out
    if m.get("core_step") is None:
        errors.append((join(path, "core_step"), "required, because the thickness of the core is a variable"))
        return out
    out["core_step"] = _num(m["core_step"], join(path, "core_step"), errors, positive=True)
    span = m.get("core_range") or (r["variables"].get(mid[2]) or [0.0, 0.0])[:2]
    out["core_range"] = _numbers(span, join(path, "core_range"), 2, errors, True)
    if out["core_step"] and out["core_range"] and not _sheets(out):
        errors.append((join(path, "core_range"), f"no multiple of {out['core_step']:g} lies in {out['core_range']}"))
    return out


def _sheets(p: dict[str, Any]) -> list[float]:
    """The multiples of ``core_step`` in ``core_range``."""
    s, (lo, hi) = p["core_step"], p["core_range"]
    return [k * s for k in range(int(np.ceil(lo / s - 1e-9)), int(np.floor(hi / s + 1e-9)) + 1) if k > 0]


def resolve_laminate(raw: dict[str, Any]) -> dict[str, Any]:
    """Validate a config of this path and fill every default; every problem is listed in one :class:`ConfigError`. The
    result is itself a valid input."""
    errors: _Errors = []
    from toporlogy.configuration.schema import SCHEMA_KEYS
    for k in raw:
        if k in LAMINATE_KEYS or raw[k] is None:
            continue
        errors.append((str(k), f"{k} is not supported by this path ({_HERE}) yet" if k in SCHEMA_KEYS else
                       f"unknown top-level key{suggest(str(k), LAMINATE_KEYS) or ''}"))
    for k in ("materials", "variables", "layup", "supports", "load_cases"):
        if k not in raw:
            errors.append((k, "required key is missing"))
    d = raw["domain"]
    if "thickness" in d:
        errors.append(("domain.thickness", "the thickness follows from the layup"))
    dom = _resolve_shell_domain({**{k: v for k, v in d.items() if k != "thickness"}, "thickness": 1.0}, errors)
    dom.pop("thickness")
    dom["type"], sets = "laminate", _shell_sets(dom)
    r: dict[str, Any] = {"name": str(raw.get("name") or "study"), "domain": dom}
    mats = raw.get("materials", {})
    if not isinstance(mats, dict):
        errors.append(("materials", "expected a mapping name -> material"))
        mats = {}
    r["materials"] = {str(k): _material(v, join("materials", str(k)), errors) for k, v in mats.items()}
    r["variables"] = names = _variables(raw["variables"], errors) if "variables" in raw else {}
    r["layup"] = _layup(raw["layup"], "layup", r["materials"], names, errors) if "layup" in raw else None
    r["zones"] = []
    for i, z in enumerate(_list(raw.get("zones"), "zones", errors)):
        p = join("zones", i)
        m = _mapping(z, p, ("box", "layup"), errors, "a zone {box, layup}")
        r["zones"].append({"box": _box(m.get("box"), join(p, "box"), errors),
                           "layup": _layup(m.get("layup"), join(p, "layup"), r["materials"], names, errors)})
    r["masses"] = []
    for i, z in enumerate(_list(raw.get("masses"), "masses", errors)):
        p = join("masses", i)
        m = _mapping(z, p, ("box", "mass"), errors, "a mass {box, mass}")
        r["masses"].append({"box": _box(m.get("box"), join(p, "box"), errors),
                            "mass": _num(m.get("mass"), join(p, "mass"), errors, positive=True)})
    r["supports"] = _supports(raw["supports"], sets, errors) if "supports" in raw else []
    r["load_cases"] = _cases_of(raw["load_cases"], sets, errors) if "load_cases" in raw else []
    cases = [c["name"] for c in r["load_cases"]]
    r["objective"] = _response(raw.get("objective", "mass"), "objective", _OBJECTIVES, cases, errors)
    r["constraints"] = []
    for i, c in enumerate(_list(raw.get("constraints"), "constraints", errors)):
        p = join("constraints", i)
        c = {"type": c["response"], **{k: v for k, v in c.items() if k != "response"}} \
            if isinstance(c, dict) and isinstance(c.get("response"), str) else c
        s = _response(c, p, tuple(_RESPONSES), cases, errors, ("upper",))
        if s is None:
            continue
        up = c.get("upper") if isinstance(c, dict) else None
        if s["type"] == "mass":
            s["upper"] = _num(up, join(p, "upper"), errors, positive=True)
        elif up is not None:
            errors.append((join(p, "upper"), f"{s['type']} is a ratio to what is required, with the limit 1; the "
                                             f"requirement is a parameter ({', '.join(_RESPONSES[s['type']])})"))
        r["constraints"].append(s)
    if not r["constraints"]:
        errors.append(("constraints", "at least one constraint is required"))
    opt = raw.get("optimizer", "gcmma")
    kind = normalise_name(str(opt.get("type", "") if isinstance(opt, dict) else opt))
    if kind in ("mma", "gcmma"):
        r["optimizer"] = REGISTRY.resolve("optimizer", opt, "optimizer", errors)
    else:
        errors.append(("optimizer", f"mma | gcmma ({_HERE}), got {kind!r}"))
    run = r["run"] = _section(raw.get("run"), _LIMITS, "run", errors, "run")
    for k in ("start", "move_beta_ref"):
        if run.get(k) is not None:
            errors.append((join("run", k), f"run.{k} is not supported by this path ({_HERE}); a start value is the "
                                           "third number of a variable"))
    if run.get("max_iter", 1) < 1 or run.get("tol", 1) < 0:
        errors.append(("run", "max_iter >= 1 and tol >= 0 are required"))
    r["output"] = _section(raw.get("output"), _OUTPUT, "output", errors, "output")
    r["post"] = _post(raw.get("post", ["design"]), r, errors)
    r["schedule"] = None                                 # what the CLI reads of a grid config, here always none
    if "provenance" in raw:
        r["provenance"] = raw["provenance"]
    if errors:
        raise ConfigError(_tagged(errors))
    return r


def _tagged(errors: _Errors) -> _Errors:
    """Every message names the path it comes from; those of the shared shell functions are renamed."""
    out = []
    for p, m in errors:
        m = m.replace("domain type shell", _HERE).replace("shell path", "laminate path")
        out.append((p, m if _HERE in m else f"{m} ({_HERE})"))
    return out


# ============================================================================================== build
def _inside(points: np.ndarray, box: list[list[float]]) -> np.ndarray:
    lo, hi = (np.asarray(v, float) for v in box)
    slack = 1e-9 * max(1.0, float(np.abs(points).max()))
    return np.asarray(((points >= lo - slack) & (points <= hi + slack)).all(axis=1))


def _ply_material(name: str, m: dict[str, Any]) -> Any:
    from toporlogy.core.linear_elastic import ElasticTensor
    from toporlogy.core.material import OrthotropicStrength
    from toporlogy.core.sandwich import CoreData
    from toporlogy.optimization.laminate_design import PlyMaterial
    try:
        C = ElasticTensor.orthotropic(*m["E"], *m["G"], *m["nu"]) if isinstance(m["E"], list) else \
            ElasticTensor.isotropic(m["E"], m["nu"])
        return PlyMaterial(C, m.get("rho"), None if "alpha" not in m else (m["alpha"][0], m["alpha"][1]),
                           OrthotropicStrength(**m["strength"]) if "strength" in m else None, name,
                           CoreData(**m["core"]) if "core" in m else None)
    except ValueError as e:
        raise ConfigError(str(e), join("materials", name)) from None


def _responses(spec: dict[str, Any], path: str, model: Any, cases: list[str]) -> list[Any]:
    """Constraints ``response ≤ upper`` of one entry."""
    from toporlogy.optimization import laminate_responses as lr
    from toporlogy.optimization.local import Aggregated
    from toporlogy.optimization.sandwich_responses import sandwich_constraints
    from toporlogy.optimization.study import Constraint
    t = spec["type"]
    on = None if spec.get("cases") is None else [cases.index(n) for n in spec["cases"]]
    upper = 1.0 / spec["factor"] if "factor" in spec else spec.get("upper", 1.0)
    cored = [z for z, y in enumerate(model.layups) if y.core is not None]
    of_core = t == "sandwich" or spec.get("part", "all") != "all"
    if of_core and not cored:
        raise ConfigError("no layup has a core: give its material an entry core", path)
    if t == "mass":
        return [Constraint(lr.LaminateMass(), upper)]
    if t == "frequency":
        if spec.get("under") is None:
            return [Constraint(lr.FrequencyRatio(spec["f_min"], spec["n_modes"]), 1.0)]
        r = lr.FrequencyRatio(spec["f_min"], spec["n_modes"], under=[cases.index(n) for n in spec["under"]])
        r.name = "_".join(["frequency_ratio_under", *spec["under"]])                  # beside the one without a load
        return [Constraint(r, 1.0)]
    if t == "buckling":
        return [Constraint(lr.BucklingRatio(spec["load_factor"], spec["n_modes"], cases=on), 1.0)]
    if t == "strength":
        return lr.ply_constraints(model, spec["criterion"], upper, alpha=spec["alpha"], cases=on)
    if t == "sandwich":
        return sandwich_constraints(model, spec["knockdown"], upper, cases=on)
    if t == "displacement":
        nodes = np.flatnonzero(_inside(model.shell.mesh.nodes, spec["box"]))
        if not nodes.size:
            raise ConfigError("no node lies in the box", join(path, "box"))
        dofs = 6 * nodes + _SHELL_FIX.index(spec["component"])
        return [Constraint(lr.DisplacementRatio(dofs, spec["limit"], cases=on), 1.0)]
    field: Any = lr.InterlaminarIndex(spec["S13"], spec["S23"], on, cored if of_core else None, part=spec["part"]) \
        if t == "interlaminar" else lr.DelaminationIndex(spec["G"], spec["G_core"], on)
    return [Constraint(Aggregated(field, "pmean", 20.0, adaptive=0.5, name=f"{t}_index"), upper)]


def build_laminate(r: dict[str, Any]) -> Setup:
    """Construct a resolved config of this path (:func:`resolve_laminate`)."""
    try:
        return _build(r)
    except ConfigError as e:
        raise ConfigError(_tagged(e.errors)) from e.__cause__


def _build(r: dict[str, Any]) -> Setup:
    from toporlogy.optimization.design_space import DesignVariable
    from toporlogy.optimization.laminate_design import LaminateModel, DesignLayer, LayUp, laminate_study

    mesh, desc = _shell_surface(r["domain"])
    mats = {k: _ply_material(k, v) for k, v in r["materials"].items()}

    def layup(spec: dict[str, Any], path: str) -> LayUp:
        def one(row: Any) -> DesignLayer:
            return DesignLayer(mats[row[0]], *(v if isinstance(v, str) else float(v) for v in row[1:]))
        try:
            return LayUp(tuple(map(one, spec["layers"])), spec["symmetric"],
                         None if spec["middle"] is None else one(spec["middle"]))
        except ValueError as e:
            raise ConfigError(str(e), path) from None
    layups = [layup(r["layup"], "layup")]
    zone, centres = np.zeros(mesh.ne, np.int64), mesh.nodes[mesh.facets].mean(axis=1)
    for i, z in enumerate(r["zones"]):
        on = _inside(centres, z["box"])
        if not on.any():
            raise ConfigError("no facet has its centre in the box", join(join("zones", i), "box"))
        layups.append(layup(z["layup"], join(join("zones", i), "layup")))
        zone[on] = i + 1
    if not (zone == 0).any():
        raise ConfigError("the zones cover the whole surface; the layup is used nowhere", "zones")

    def nodes_of(spec: dict[str, Any], path: str) -> np.ndarray:
        nodes = mesh.node_sets[spec["set"]] if "set" in spec else np.flatnonzero(_inside(mesh.nodes, spec["box"]))
        if not nodes.size:
            raise ConfigError("no node lies in the box", join(path, "box"))
        return np.asarray(nodes)
    fixed = np.unique(np.concatenate([
        (6 * nodes_of(s, join("supports", i))[:, None] + [_SHELL_FIX.index(c) for c in s["fix"]]).ravel()
        for i, s in enumerate(r["supports"])]))
    _shell_rank(mesh)(fixed, "supports")
    names = list(r["variables"])
    start = np.array([r["variables"][k][2] for k in names])
    try:
        model = LaminateModel(mesh, layups, [DesignVariable(k, *r["variables"][k][:2]) for k in names], fixed, zone,
                              start=start)
    except ValueError as e:
        raise ConfigError(str(e), "variables" if "variable" in str(e) else "layup") from None
    for i, m in enumerate(r["masses"]):
        model.shell.add_point_mass(nodes_of(m, join("masses", i)), m["mass"])

    cases, notes = r["load_cases"], [f"shell: {desc}, {mesh.ne} facets, {mesh.nn} nodes"]
    shared = [{**c, "loads": [ld for ld in c["loads"] if "box" not in ld]} for c in cases]
    F = _shell_forces(mesh, model.shell, shared, notes)
    for c, case in enumerate(cases):
        for j, ld in enumerate(case["loads"]):
            if "box" in ld:
                nodes = nodes_of(ld, join(join(join("load_cases", c), "loads"), j))
                F[:, c].reshape(-1, 6)[nodes, :3] += np.asarray(ld["force"]) / nodes.size
    T = np.array([[c["temperature"][k] for k in ("uniform", "gradient")] for c in cases])
    g, hot = np.array([c["gravity"] for c in cases]), T.any(axis=1)
    if hot.any() and any(m.alpha is None for m in mats.values()):
        raise ConfigError("a temperature change needs the expansion alpha of every material: "
                          f"{', '.join(k for k, m in mats.items() if m.alpha is None)}", "materials")
    _check_loads(np.where((hot | g.any(axis=1))[None], 1.0, F))
    ids = [c["name"] for c in cases]
    needs_mass = [s["type"] for s in (r["objective"], *r["constraints"]) if s["type"] in ("mass", "frequency")] + \
        ["gravity"] * bool(g.any())
    if needs_mass and any(m.rho is None for m in mats.values()):
        raise ConfigError(f"{needs_mass[0]} needs the density rho of every material: "
                          f"{', '.join(k for k, m in mats.items() if m.rho is None)}", "materials")
    objective = _responses(r["objective"], "objective", model, ids)[0].response
    constraints: list[Any] = []
    for i, s in enumerate(r["constraints"]):
        p = join("constraints", i)
        try:
            constraints += _responses(s, p, model, ids)
        except ValueError as e:
            raise e if isinstance(e, ConfigError) else ConfigError(str(e), p) from None
    cnames = [c.response.name for c in constraints]
    twice = sorted({n for n in [objective.name, *cnames] if [objective.name, *cnames].count(n) > 1})
    if twice:
        raise ConfigError(f"used twice: {', '.join(twice)}; put all of it into one entry", "constraints")
    ctx = BuildContext(config=r, material={}, run=dict(r["run"]), n_cases=len(cases), case_weights=[1.0] * len(cases))
    optimizer = REGISTRY.build("optimizer", r["optimizer"], ctx, "optimizer")
    study = laminate_study(model, F, objective, constraints, optimizer, T[:, 0] if hot.any() else None,
                           T[:, 1] if hot.any() else None, g if g.any() else None)
    study.config = r
    table = []
    for c, case in enumerate(cases):
        f = F[:, c].reshape(-1, 6)
        table.append({"name": case["name"], "weight": 1.0, "resultant": _resultant(f[:, :3].ravel(), 3),
                      "n_nodes": int(np.any(f != 0, axis=1).sum()), "combination": False})
        if g[c].any():
            notes.append(f"{case['name']}: gravity ({', '.join(f'{v:g}' for v in g[c])}) on plies and masses")
        if hot[c]:
            notes.append(f"{case['name']}: temperature change {T[c, 0]:g} + {T[c, 1]:g} z")
    lower, upper = (np.array([r["variables"][k][i] for k in names]) for i in (0, 1))
    post = [(p["type"], _STEPS[p["type"]](p)) for p in r["post"]]
    info = {"notes": notes, "start_design": (start - lower) / (upper - lower), "variables": names}
    warnings = _loaded_fixed(F, [fixed], [0] * len(cases))
    return Setup(study, r, fixed, table, cnames, post, warnings, None, None, {}, info)


# ============================================================================================== post steps
def _state(res: Any, study: Any) -> tuple[Any, Any]:
    """Values of the variables and the state of the returned design."""
    import torch

    from toporlogy.optimization.responses import EvalContext
    x = torch.as_tensor(np.asarray(res.xphys, float).reshape(-1))
    q = study.interp(x)
    return q, EvalContext(study.domain, x, q, study.physics.solve(q, study.F), physics=study.physics)


def _design_step(spec: dict[str, Any]) -> Callable[..., dict[str, Any]]:
    """``<name>.json``: variables, plies of every zone from the bottom to the top, mass, and every requirement with its
    value and limit."""
    def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
        from toporlogy.optimization.laminate_responses import LaminateMass
        q, ctx = _state(res, study)
        model, values = study.physics.model, [float(v) for v in q]
        zones: list[dict[str, Any]] = []
        for z, lam in enumerate(model.laminates(np.array(values))):
            mats = [x.material.name for x in model.layups[z].plies]
            zones.append({"area": float(model.areas[z]), "thickness": lam.thickness,
                          "layers": [[m, p.angle, p.thickness] for m, p in zip(mats, lam.plies, strict=True)]})
        have = all(x.material.rho is not None for y in model.layups for x in y.plies)
        variables = dict(zip(model.names, values, strict=True))
        data = {"variables": variables, "zones": zones,
                "mass": float(LaminateMass()(ctx)) if have else None, "feasible": bool(res.feasible),
                "requirements": {c.key: {"value": float(res.constraint_values[c.key]), "limit": float(c.upper)}
                                 for c in study.constraints}}
        path = Path(folder) / f"{spec['name']}.json"
        path.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
        return {"file": path.name, "path": str(path), "variables": variables, "mass": data["mass"],
                "summary": ", ".join(f"{k} {v:.4g}" for k, v in variables.items())}
    return step


def _vtu_step(spec: dict[str, Any]) -> Callable[..., dict[str, Any]]:
    """``<name>.vtu``: displacements and rotations of every load case; for every facet the zone, the thickness and,
    where the plies have strengths, the largest index over the plies and load cases."""
    name = spec["name"]

    def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
        from toporlogy.core.vtu import VTK_QUAD, write_cells_vtu
        from toporlogy.optimization.laminate_responses import PlyIndex
        q, ctx = _state(res, study)
        model = study.physics.model
        mesh, U = model.shell.mesh, ctx.U.numpy()
        t = np.array([s.thickness for s in model.laminates(q.numpy())])
        cell: dict[str, Any] = {"zone": model.zone_of.astype(float), "thickness": t[model.zone_of]}
        strong = [x.material.strength for y in model.layups for x in y.plies if x.material.strength is not None]
        if strong and all(s.S23 is not None for s in strong):
            index = np.zeros(mesh.ne)
            for z, v in PlyIndex("hashin").per_zone(ctx).items():
                index[model.zone_of == z] = v.numpy().max(axis=(0, 2, 3))
            cell["ply_index"] = index
        point = {f"{what}_{c}": U[:, c].reshape(-1, 6)[:, on].copy() for c in range(U.shape[1])
                 for what, on in (("displacement", slice(0, 3)), ("rotation", slice(3, 6)))}
        path = write_cells_vtu(f"{folder}/{name}.vtu", mesh.nodes, mesh.facets, VTK_QUAD, point, cell,
                               meta={"design": "optimized", "element": "laminated shell quad"})
        return {"file": f"{name}.vtu", "path": path, "cell_arrays": sorted(cell), "point_arrays": sorted(point),
                "summary": f"{name}.vtu: {len(cell)} cell and {len(point)} point arrays"}
    return step


def laid_study(r: dict[str, Any], thickness: float, half: tuple[float, ...], core: float | None, refine: int = 1
               ) -> tuple[Any, np.ndarray]:
    """(study, values of its variables) of the resolved config ``r`` with a finished lay-up in place of its own: plies
    of one thickness at the angles ``half`` from the outside to the middle, a core of the thickness ``core``."""
    ply, mid = r["layup"]["layers"][0][0], r["layup"]["middle"]
    layers, middle = [[ply, float(a), float(thickness)] for a in half], None
    if mid is None or core is None:                                   # a study has a variable: here the outer ply
        t, layers[0][2], middle = float(thickness), "laid", mid
    else:
        t, middle = float(core), [mid[0], mid[1], "laid"]
    c = {**r, "domain": {**r["domain"], "n": [refine * v for v in r["domain"]["n"]]}, "post": [],
         "layup": {"symmetric": True, "layers": layers, "middle": middle}, "variables": {"laid": [0.5 * t, 1.5 * t, t]}}
    return _build(c).study, np.array([t])


def _plies_step(spec: dict[str, Any]) -> Callable[..., dict[str, Any]]:
    """``<name>.json``: the lightest lay-up of whole plies, its margins, and every combination that was looked at."""
    def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
        from functools import partial

        from toporlogy.core.laminate import Ply
        from toporlogy.optimization.laminate_responses import LaminateMass
        from toporlogy.optimization.stacking import Catalogue, StackingRules
        from toporlogy.optimization.whole_plies import PlyStock, whole_plies
        r, t, y = study.config, spec["thickness"], study.physics.model.layups[0]
        m, mid = y.layers[0].material, r["layup"]["middle"]
        sheets: list[float] = [] if mid is None else _sheets(spec) if spec["core_step"] else [float(mid[2])]
        inner = None if y.middle is None else y.middle.material
        cores = () if inner is None else tuple(
            Ply(inner.stiffness, float(mid[1]), c, inner.alpha, inner.rho) for c in sheets)
        rules = StackingRules(spec["balanced"], spec["min_share"], spec["max_run"], spec["max_turn"],
                              None if spec["outer"] is None else tuple(spec["outer"]))
        plies = Catalogue(Ply(m.stiffness, 0.0, t, m.alpha, m.rho), tuple((a,) for a in spec["angles"]))
        stock = PlyStock(plies, rules, tuple(range(spec["per_half"][0], spec["per_half"][1] + 1)), cores)

        def build(refine: int, half: tuple[float, ...], core: float | None) -> tuple[Any, np.ndarray]:
            return laid_study(r, t, half, core, refine)
        w = whole_plies(partial(build, 1), stock, partial(build, spec["refine"]) if spec["refine"] > 1 else None,
                        spec["limit"])
        smooth = float(LaminateMass()(_state(res, study)[1]))
        data: dict[str, Any] = {"found": w.found, "proven": w.proven, "mass_before": smooth, "sequences": w.checked}
        open_ = sum(v["result"] == "open" for v in w.rows)
        path = Path(folder) / f"{spec['name']}.json"
        text = f"no lay-up of the stock meets the constraints ({len(w.rows)} combinations, {open_} left open)"
        if w.half is not None:
            worst = min(w.margins, key=w.margins.__getitem__)
            names = [r["layup"]["layers"][0][0], *([] if mid is None else [mid[0]])]
            data.update(mass=w.mass, price=w.mass / smooth - 1.0, half=list(w.half), core=w.core, margins=w.margins,
                        governing=worst, layup={"symmetric": True, "layers": [[names[0], a, t] for a in w.half],
                                                "middle": None if mid is None else [names[1], mid[1], w.core]})
            text = (f"[{'/'.join(f'{a:g}' for a in w.half)}]{'' if w.core is None else f', core {w.core:g}'}: mass "
                    f"{w.mass:.4g} ({data['price']:+.1%}), smallest capacity {w.margins[worst]:.3f} ({worst})"
                    f"{'' if w.proven else f'; {open_} lighter combinations left open'}")
        path.write_text(json.dumps({**data, "combinations": w.rows}, indent=1) + "\n", encoding="utf-8")
        return {"passed": w.found, "file": path.name, "path": str(path), "proven": w.proven, "summary": text,
                **{k: data[k] for k in ("mass", "half", "core", "governing") if k in data}}
    return step


def _imperfect_step(spec: dict[str, Any]) -> Callable[..., dict[str, Any]]:
    """``<name>.json``: the path of the imperfect shell, every limit with the factor at which it is reached."""
    def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
        from toporlogy.optimization.imperfect_panel import imperfect_panel, sp8007_knockdown
        r, values = study.config, _state(res, study)[0].numpy()
        if spec["of"] != "design":
            d = json.loads((Path(folder) / f"{spec['of']}.json").read_text(encoding="utf-8"))
            if not d["found"]:
                raise ValueError(f"the step {spec['of']} found no lay-up")
            study, values = laid_study(r, d["layup"]["layers"][0][2], tuple(d["half"]), d["core"], spec["refine"])
        elif spec["refine"] > 1:
            study = _build({**r, "post": [], "domain": {**r["domain"], "n": [spec["refine"] * v for v in
                                                                              r["domain"]["n"]]}}).study
        case = [c["name"] for c in r["load_cases"]].index(spec["case"])
        w = imperfect_panel(study, values, case, spec["amplitude"], spec["upto"], spec["steps"])
        need, ok = max(w.required.values()), w.capacity >= 1.0
        ends = f"{w.first} at {w.factor:.2f} times the load" if w.first is not None else \
            f"no equilibrium beyond {w.factor:.2f} times the load" if w.ended == "equilibrium" else \
            f"nothing up to {w.factor:.2f} times the load"
        path, more, tail = Path(folder) / f"{spec['name']}.json", {}, ""
        if r["domain"]["surface"] == "cylinder":                       # beside the result, never in it
            t = study.physics.model.laminates(values)[0].thickness
            rule = sp8007_knockdown(r["domain"]["radius"], t)
            more = {"share_of_bifurcation": w.factor / w.bifurcation, "sp8007": rule}
            tail = f"; that is {w.factor / w.bifurcation:.2f} of it, NASA SP-8007 for isotropic cylinders in axial " \
                   f"compression: {'not known (package uncertis)' if rule is None else f'{rule:.2f}'}"
        path.write_text(json.dumps({
            "case": spec["case"], "amplitude": w.amplitude, "of": spec["of"], "bifurcation": w.bifurcation, **more,
            "first": w.first, "factor": w.factor, "required_factor": need, "capacity": w.capacity, "ended": w.ended,
            "reached": w.reached, "required": w.required, "indices": w.indices,
            "path": [dict(zip(("factor", "deflection", "rotation"), p, strict=True)) for p in w.points]}, indent=1)
            + "\n", encoding="utf-8")
        return {"passed": ok, "file": path.name, "path": str(path), "first": w.first, "factor": w.factor,
                "capacity": w.capacity, "bifurcation": w.bifurcation,
                "summary": f"{spec['case']}, {w.amplitude:g} out of flat: {ends}, {need:g} required; bifurcation of "
                           f"the perfect shell {w.bifurcation:.2f}{tail}"}
    return step


_STEPS: dict[str, Callable[[dict[str, Any]], Callable[..., dict[str, Any]]]] = {
    "design": _design_step, "vtu": _vtu_step, "plies": _plies_step, "imperfect": _imperfect_step}
_OPTIONS = {"plies": ("thickness", "angles", "per_half", "core_step", "core_range", "balanced", "min_share", "max_run",
                      "max_turn", "outer", "refine", "limit"),
            "imperfect": ("case", "amplitude", "of", "refine", "steps", "upto")}
