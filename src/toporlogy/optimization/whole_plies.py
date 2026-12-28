"""From the continuous thicknesses of a laminate study to whole plies and sheets of core that can be laid.

A continuous optimum has plies of 0.108 mm and a core of 19.79 mm, and its shares say nothing about the order of the
plies. :func:`whole_plies` finds the lightest symmetric lay-up of a :class:`PlyStock` that meets the same requirements.

**Order.** The combinations of a number of plies and a core sheet are taken lightest first. For each one
:class:`~toporlogy.optimization.stacking.StackingSearch` looks for a sequence that meets every constraint of the study.
Limits of frequencies and buckling factors are eigenvalues and give cuts: when the bound falls below 1, no sequence of
this combination can do it and the next one follows. The other limits (strength, faces and core, delamination,
displacement) have no cuts. A combination that they stop is excluded only when all its sequences were computed. After
``limit`` sequences it is left ``open``, and a heavier design that is found later is not proven to be the lightest.

**Finer mesh.** A sequence that passes is computed again on the mesh of ``finer``. Its modes there are cuts too, so the
bound knows both meshes. What fails on the coarse mesh is not looked at on the finer one: a coarse mesh that is too
soft costs mass.

**Exact values** (:func:`exact_margins`). The optimisation sees smooth aggregates. Here every limit is compared with
the largest entry of its field and with the lowest eigenvalue.

**What the bound does not know.** The membrane forces are those of the sequence that gave the cut; they change a little
with the sequence when the supports are statically indeterminate. The same holds for the transverse shear stiffness.
A bound far below 1 is not touched by either.

Checks: ``docs/foundations/prereg/SD10_whole_plies.md``.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import torch

from toporlogy.core.laminate import Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.optimization.laminate_responses import BucklingRatio, DisplacementRatio, FrequencyRatio
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.stacking import BoundCut, Catalogue, StackingRules, StackingSearch, shell_check

__all__ = ["PlyStock", "WholePlies", "exact_margins", "whole_plies"]

Build = Callable[[tuple[float, ...], float | None], tuple[Any, Any]]


@dataclass(frozen=True)
class PlyStock:
    """What can be laid: the plies of ``catalogue`` under ``rules``, ``slots`` of them in each half, and one of the
    sheets ``cores`` (plies with a thickness and a density) between the halves, or none for a solid laminate."""

    catalogue: Catalogue
    rules: StackingRules
    slots: tuple[int, ...]
    cores: tuple[Ply, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "slots", tuple(sorted({int(n) for n in self.slots})))
        object.__setattr__(self, "cores", tuple(self.cores))
        if not self.slots or self.slots[0] < 1:
            raise ValueError("a stock needs numbers of slots >= 1")
        if self.catalogue.ply.rho is None or any(c.rho is None for c in self.cores):
            raise ValueError("the lightest lay-up needs the density rho of the ply and of every core")

    def combinations(self) -> list[tuple[float, int, Ply | None]]:
        """(mass per area, slots, core), lightest first."""
        ply, out = self.catalogue.ply, []
        for n in self.slots:
            for c in self.cores or (None,):
                m = 2.0 * n * self.catalogue.size * ply.thickness * float(ply.rho or 0.0)
                out.append((m + (0.0 if c is None else c.thickness * float(c.rho or 0.0)), n, c))
        return sorted(out, key=lambda v: (v[0], v[1]))


@dataclass
class WholePlies:
    """``half``: angles from the outside to the middle, None when nothing was found; ``core``: thickness of the sheet;
    ``mass``; ``margins``: capacity over requirement of every limit, on the finer mesh where there is one; ``rows``:
    every combination that was looked at, with its result ``taken``, ``excluded``, ``open`` or ``rules`` (no sequence
    satisfies them), the ``margin`` of its best sequence and the ``bound`` for all of them (None: no limit gives a cut);
    ``checked``: number of sequences that were computed."""

    half: tuple[float, ...] | None = None
    core: float | None = None
    mass: float = float("nan")
    margins: dict[str, float] = field(default_factory=dict)
    rows: list[dict[str, Any]] = field(default_factory=list)
    checked: int = 0

    @property
    def found(self) -> bool:
        return self.half is not None

    @property
    def proven(self) -> bool:
        """No lighter combination of the stock was left open."""
        return self.found and not any(r["result"] == "open" for r in self.rows)


def _state(study: Any, values: Any) -> EvalContext:
    q = torch.as_tensor(np.atleast_1d(np.asarray(values, float)))
    return EvalContext(study.domain, q, q, study.physics.solve(q, study.F), physics=study.physics)


def _largest(r: Any, ctx: EvalContext) -> float:
    """The value of a response without smoothing (module notes)."""
    if isinstance(r, Aggregated):
        return float(r.field(ctx).max())
    v = float(r(ctx))
    if isinstance(r, FrequencyRatio):
        f = float(r.last[0])
        return float((r.f_min / f) ** 2) if r.under is None else float(r.ratio(torch.tensor(
            np.sign(f) * (2.0 * np.pi * f) ** 2)))
    if isinstance(r, BucklingRatio):
        return r.factor / min((float(x[0]) for x in r.last if x.size), default=np.inf)
    if isinstance(r, DisplacementRatio):
        assert ctx.U is not None
        on = range(ctx.U.shape[1]) if r.cases is None else r.cases
        return float(ctx.U[torch.from_numpy(r.dofs)][:, list(on)].abs().max()) / r.limit
    return v


def exact_margins(study: Any, values: Any) -> dict[str, float]:
    """Capacity over requirement (>= 1: met) of every constraint of a laminate study for the ``values`` of its
    variables, inf where nothing is used. The entry of a frequency is the square of its ratio."""
    with torch.no_grad():
        return _margins(study, _state(study, values), study.constraints)


def _margins(study: Any, ctx: EvalContext, constraints: Sequence[Any]) -> dict[str, float]:
    out = {}
    for c in constraints:
        v = _largest(c.response, ctx)
        out[c.key] = float(c.upper / v) if v > 0.0 else float("inf")
    return out


def _checked(study: Any, values: Any, section: LaminateSection) -> tuple[dict[str, float], list[BoundCut]]:
    """Exact margins of a finished lay-up, and the cuts of its modes."""
    with torch.no_grad():
        ctx = _state(study, values)
        model, pairs, names, lowest, modes = study.physics.model, [], [], None, 1
        state = model.state(ctx.E)
        for c in study.constraints:
            r = c.response
            if isinstance(r, BucklingRatio):
                for _, N in r.membrane_forces(ctx, state):
                    pairs.append((N.numpy(), r.factor / c.upper))
                    names.append((f"buckling {len(pairs) - 1}", c.key))
            elif isinstance(r, FrequencyRatio) and r.under is None:
                f = r.f_min / c.upper ** 0.5
                lowest = f if lowest is None else max(lowest, f)
            else:
                continue
            modes = max(modes, r.n_modes)
        margins: dict[str, float] = {}
        cuts: list[BoundCut] = []
        if pairs or lowest is not None:
            found, cuts = shell_check(model.shell, pairs, lowest, modes, strict=False)(section)
            for name, key in names:
                margins[key] = min(margins.get(key, np.inf), found[name])
            for c in study.constraints:
                if isinstance(c.response, FrequencyRatio) and c.response.under is None:
                    assert lowest is not None
                    margins[c.key] = found["frequency"] * (lowest * c.upper ** 0.5 / c.response.f_min) ** 2
        margins.update(_margins(study, ctx, [c for c in study.constraints if c.key not in margins]))
    return margins, cuts


def whole_plies(build: Build, stock: PlyStock, finer: Build | None = None, limit: int = 60,
                say: Callable[[str], None] | None = None) -> WholePlies:
    """The lightest lay-up of ``stock`` that meets every constraint of the study (module notes).

    ``build(half, core)`` → (study, values): the study of the finished lay-up with the angles ``half`` from the outside
    to the middle and the core thickness ``core`` (None: solid), and the values of its variables. ``finer``: the same
    on a finer mesh. ``limit``: most sequences that are computed for one combination. ``say`` gets a line for each."""
    if limit < 1:
        raise ValueError("limit >= 1 is required")
    out, per = WholePlies(), stock.catalogue.size
    for area_mass, n, core in stock.combinations():
        thick = None if core is None else core.thickness

        def check(section: LaminateSection, n: int = n, thick: float | None = thick
                  ) -> tuple[dict[str, float], list[BoundCut]]:
            half = tuple(float(p.angle) for p in section.laminate.plies[:n * per])
            margins, cuts = _checked(*build(half, thick), section)
            if finer is not None and min(margins.values()) >= 1.0:
                second, more = _checked(*finer(half, thick), section)
                margins, cuts = {**margins, **{f"{k} (finer mesh)": v for k, v in second.items()}}, cuts + more
            return margins, cuts
        search = StackingSearch(stock.catalogue, n, stock.rules, check, core)
        row: dict[str, Any] = {"plies_per_half": n * per, "core": thick, "mass_per_area": area_mass}
        try:
            r = search.run(rounds=limit, enough=1.0)
        except ValueError as e:
            if "satisfies the rules" not in str(e):
                raise
            out.rows.append({**row, "result": "rules", "checked": 0})
            continue
        out.checked += r.checked
        result = "taken" if r.margin >= 1.0 else "excluded" if r.bound < 1.0 else "open"
        worst = min(r.margins, key=r.margins.__getitem__)
        bound: float | None = r.bound if search.cuts else None
        if r.margin == r.bound:                                           # every sequence was computed
            bound = r.margin
        out.rows.append({**row, "result": result, "checked": r.checked, "margin": r.margin, "bound": bound,
                         "fails_by": None if result == "taken" else worst, "half": list(r.half)})
        if say is not None:
            say(f"  {n * per} plies per half{'' if thick is None else f', core {thick:g}'}: {result} (margin "
                f"{r.margin:.3f} by {worst}, {'no bound' if bound is None else f'bound {bound:.3f}'}, {r.checked} "
                "checked)")
        if result == "taken":
            study, values = (build if finer is None else finer)(r.half, thick)
            tag = "" if finer is None else " (finer mesh)"
            own = {k: v for k, v in r.margins.items() if k.endswith(tag)} if tag else dict(r.margins)
            out.half, out.core = r.half, thick
            out.mass = area_mass * float(study.physics.model.areas.sum())
            out.margins = {k.removesuffix(tag): v for k, v in own.items()}
            break
    return out
