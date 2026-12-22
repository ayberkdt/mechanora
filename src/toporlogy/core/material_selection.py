"""Material selection by performance indices (Ashby's method) over the records of
:mod:`toporlogy.core.material_data`.

A design task with an objective, a constraint and one free variable gives, after the free variable is eliminated, a
performance f(load, geometry) · M(material); the material index M is a product of powers of properties. Largest M is
best. Derivations (b: free square section side, t: free plate thickness, L, loads and stiffness S fixed):

* light and stiff: tie m = ρ L² S/E, beam (I = b⁴/12) m ∝ ρ/E^(1/2), plate (I ∝ t³) m ∝ ρ/E^(1/3);
* light and strong: tie m = ρ L F/σ_y, beam (Z ∝ b³) m ∝ ρ/σ_y^(2/3), plate (Z ∝ t²) m ∝ ρ/σ_y^(1/2);
* spring energy per volume σ_y²/(2E), per mass σ_y²/(2Eρ); elastic hinge radius σ_y/E;
* heat: strap of fixed conductance m ∝ ρ/k; steady gradient distortion α/k; constrained quench σ_y/(E α);
* cryogenic strut that carries a load (or gives a stiffness) with the least heat leak: Q ∝ k/σ_y (k/E).

The method and the first three groups are the standard ones of M. F. Ashby, *Materials Selection in Mechanical Design*;
the book was not read for this module, the formulas are derived here and checked against sizing problems (test MS2).
A ranking compares only the materials whose sources give every property needed; the others are listed as skipped."""
from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

from toporlogy.core.material_data import (ENGINEERING_MATERIALS, PROPERTY_UNITS, EngineeringMaterial,
                                          engineering_material)

__all__ = ["SelectionIndex", "SELECTION_INDICES", "selection_index", "RankedMaterial", "MaterialRanking",
           "rank_materials"]


@dataclass(frozen=True)
class SelectionIndex:
    """M = Π property^power (larger is better) for the ``goal``; property keys of the material records."""

    id: str
    goal: str
    powers: Mapping[str, float]

    def __post_init__(self) -> None:
        unknown = sorted(set(self.powers) - set(PROPERTY_UNITS))
        if unknown or not self.powers:
            raise ValueError(f"index {self.id}: unknown or no properties {unknown}")

    def formula(self) -> str:
        def part(k: str, p: float) -> str:
            return k if p == 1 else f"{k}^{p:.4g}"
        up = " ".join(part(k, p) for k, p in self.powers.items() if p > 0) or "1"
        down = " ".join(part(k, -p) for k, p in self.powers.items() if p < 0)
        return up if not down else f"{up} / ({down})" if " " in down else f"{up} / {down}"

    def value(self, m: EngineeringMaterial, T: float | None = None) -> float:
        """The index in SI units. With ``T`` every property that has a law is taken at ``T``; a property known at room
        temperature only (a strength, the density) is refused unless it is the density."""
        out = 1.0
        for k, p in self.powers.items():
            v = m.at(k, None if k == "rho" else T)
            if not v > 0:
                raise ValueError(f"{m.id}: {k} = {v:g} is not positive; the index {self.id} is not defined")
            out *= v ** p
        return out


def _ix(id: str, goal: str, **powers: float) -> SelectionIndex:
    return SelectionIndex(id, goal, MappingProxyType(powers))


SELECTION_INDICES: Mapping[str, SelectionIndex] = MappingProxyType({i.id: i for i in (
    _ix("light_stiff_tie", "lightest tie of given stiffness (free area)", E=1.0, rho=-1.0),
    _ix("light_stiff_beam", "lightest beam of given bending stiffness (free square section)", E=0.5, rho=-1.0),
    _ix("light_stiff_plate", "lightest plate of given bending stiffness (free thickness)", E=1 / 3, rho=-1.0),
    _ix("light_strong_tie", "lightest tie that does not yield (free area)", Fty=1.0, rho=-1.0),
    _ix("light_strong_beam", "lightest beam that does not yield (free square section)", Fty=2 / 3, rho=-1.0),
    _ix("light_strong_plate", "lightest plate in bending that does not yield (free thickness)", Fty=0.5, rho=-1.0),
    _ix("spring_volume", "smallest spring for a stored energy", Fty=2.0, E=-1.0),
    _ix("spring_mass", "lightest spring for a stored energy", Fty=2.0, E=-1.0, rho=-1.0),
    _ix("flexure_hinge", "tightest elastic bend of a given thickness", Fty=1.0, E=-1.0),
    _ix("light_heat_strap", "lightest conductor of given thermal conductance", k=1.0, rho=-1.0),
    _ix("thermal_distortion", "least distortion by a steady heat flux", k=1.0, alpha=-1.0),
    _ix("thermal_strain_strength", "largest temperature step of a fully constrained part before yield", Fty=1.0, E=-1.0,
        alpha=-1.0),
    _ix("cold_strut_strength", "least heat leak through a strut of given load", Fty=1.0, k=-1.0),
    _ix("cold_strut_stiffness", "least heat leak through a strut of given stiffness", E=1.0, k=-1.0),
    _ix("thermal_diffusivity", "fastest temperature equalisation", k=1.0, rho=-1.0, cp=-1.0),
    _ix("heat_storage_mass", "lightest sensible heat store", cp=1.0))})


def selection_index(spec: str | Mapping[str, float]) -> SelectionIndex:
    """A named index, or one built from powers: a mapping {"E": 0.5, "rho": -1} or the text "E^0.5/rho" (factors
    joined by ``*`` or ``/``)."""
    if isinstance(spec, Mapping):
        return SelectionIndex("custom", "custom index", MappingProxyType({k: float(v) for k, v in spec.items()}))
    if spec in SELECTION_INDICES:
        return SELECTION_INDICES[spec]
    if not any(c in spec for c in "*/^") and spec not in PROPERTY_UNITS:
        raise KeyError(f'no selection index "{spec}" (one of {", ".join(SELECTION_INDICES)}, or powers as in '
                       '"E^0.5/rho")')
    powers: dict[str, float] = {}
    for op, factor in re.findall(r"([*/]?)([^*/]+)", spec.replace(" ", "")):
        if factor == "1":
            continue
        name, _, p = factor.partition("^")
        try:
            powers[name] = powers.get(name, 0.0) + (-1.0 if op == "/" else 1.0) * (float(p) if p else 1.0)
        except ValueError:
            raise KeyError(f'index "{spec}": cannot read the power in "{factor}"') from None
    unknown = [k for k in powers if k not in PROPERTY_UNITS]
    if unknown:
        raise KeyError(f'index "{spec}": unknown properties {unknown} (known: {", ".join(PROPERTY_UNITS)})')
    return SelectionIndex("custom", spec, MappingProxyType(powers))


@dataclass(frozen=True)
class RankedMaterial:
    material: EngineeringMaterial
    value: float
    relative: float                    # value / best value


@dataclass(frozen=True)
class MaterialRanking:
    """``ranked`` best first; ``skipped`` material id -> why it could not be compared or was excluded."""

    index: SelectionIndex
    T: float | None
    ranked: tuple[RankedMaterial, ...]
    skipped: Mapping[str, str]


def rank_materials(index: str | Mapping[str, float] | SelectionIndex, T: float | None = None,
                   limits: Mapping[str, tuple[float | None, float | None]] | None = None,
                   materials: Sequence[str] | None = None) -> MaterialRanking:
    """Rank the records by an index (SI) at temperature ``T`` (K, None: room temperature). ``limits``: property →
    (lower, upper) in SI, either None; a material outside a limit, or without the property, is skipped with the
    reason."""
    ix = index if isinstance(index, SelectionIndex) else selection_index(index)
    pool = [engineering_material(m) for m in (ENGINEERING_MATERIALS if materials is None else materials)]
    limits = limits or {}
    unknown = sorted(set(limits) - set(PROPERTY_UNITS))
    if unknown:
        raise KeyError(f"limits on unknown properties {unknown} (known: {', '.join(PROPERTY_UNITS)})")
    found: list[tuple[float, EngineeringMaterial]] = []
    skipped: dict[str, str] = {}
    for m in pool:
        lacking = m.missing([*ix.powers, *limits])
        if lacking:
            skipped[m.id] = f"no {', '.join(lacking)} in the sources read"
            continue
        try:
            broken = []
            for k, (lo, hi) in limits.items():
                v = m.at(k, None if k == "rho" else T)
                if (lo is not None and v < lo) or (hi is not None and v > hi):
                    broken.append(f"{k} = {v:.4g} outside [{lo}, {hi}]")
            if broken:
                skipped[m.id] = "; ".join(broken)
                continue
            found.append((ix.value(m, T), m))
        except ValueError as e:                                   # no law at T, or T outside the validity interval
            skipped[m.id] = str(e)
    found.sort(key=lambda f: (-f[0], f[1].id))
    best = found[0][0] if found else math.nan
    return MaterialRanking(ix, T, tuple(RankedMaterial(m, v, v / best) for v, m in found), MappingProxyType(skipped))
