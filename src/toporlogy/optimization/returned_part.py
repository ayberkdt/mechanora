"""The part that a design by densities stands for: its outline, its measures, its numbers.

A design is a list of densities. A part has an outline. :func:`returned_part` draws it where the filtered field of the
design has the value of the projection's threshold, cuts the mesh along it (:mod:`toporlogy.fem.mesh.cutting`) and
returns a mesh of the part alone, on whose faces the names of the old mesh are found again. What was promised for the
densities is then calculated for the part: volume, stiffness, stresses, with cells of second degree and no made-up
stiffness anywhere.

It works for general meshes and for the regular grid, whose cells are triangles or tetrahedra then, too. (For grids
there is also the surface from voxels, :mod:`toporlogy.post.pipeline`, with fillets and exact holes.)

* The filtered field is smooth, because it is a mean over the radius of the filter, and it has a value at every point
  (:meth:`~toporlogy.optimization.mesh_topology.MeshDensityFilter.at`). So the outline is no staircase of cells.
* ``level``: the threshold, or ``"volume"`` for the value at which the part has the volume of the densities.
* Cells to keep belong to the part, cells to leave empty do not.
* A part in several pieces that only touch in points is refused, or its small pieces are dropped and told
  (``pieces``).

**Limits that hold on the part** (:func:`hold_on_the_part`). The stress of the part differs from the one of its
densities: its outline is sharp, notches show on it, and grey cells are gone. So a design at its limit gives a part
beside it, on one side or the other. What the part misses is therefore asked for again. A limit on the whole (a
frequency, a buckling load) is divided by what the part has over what the densities had. A stress is corrected where it
is: every value of the field gets the factor by which the part exceeds it next to that cell (:func:`local_factors`), so
that the design changes at the notch and not everywhere. From round to round such a factor may rise and never falls: if
it fell, the notch that it had closed would come back. Factors that only rise, up to a bound, come to rest. The price is
a little weight at places that would no longer need their factor. Then the design goes on from where it was, and a new
part is drawn, until one holds what was asked for. That one holds after a given number of rounds is not certain, because
another design has other notches. The result says whether a part was found.

:func:`measured_sizes` measures the thinnest wall and the narrowest gap of the part itself, by balls that fit in
(:func:`~toporlogy.optimization.lengthscale.measure_lengthscale` on a fine picture of it). The formulation with an
eroded and a dilated design (:mod:`toporlogy.optimization.robust`) aims at such sizes; whether it reached them is
measured here.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import torch

from toporlogy.core.domain import is_grid
from toporlogy.design.chain import DensityFilter
from toporlogy.fem.mesh.cutting import CutPart, cut_mesh, simplices
from toporlogy.fem.mesh.locate import locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.optimization.lengthscale import LengthScaleReport, measure_lengthscale
from toporlogy.optimization.mesh_study import MeshDomain, MeshFilterLink
from toporlogy.optimization.mesh_topology import MeshDensityFilter
from toporlogy.optimizers.schedule import Schedule

__all__ = ["HeldOnPart", "PartRound", "ReturnedPart", "grey_share", "hold_on_the_part", "local_factors",
           "measured_sizes", "returned_part"]


@dataclass(frozen=True, eq=False)
class ReturnedPart:
    """``cut``: the mesh of the part and where its cells come from; ``level``: value of the filtered field on the
    outline. ``share``: part of the design space that it fills, ``design_share`` the same of the densities.
    ``grey``: part of the space with densities between 0.1 and 0.9, ``grey_inside`` without the cells beside the
    outline."""

    cut: CutPart
    level: float
    share: float
    design_share: float
    grey: float
    grey_inside: float

    @property
    def mesh(self) -> Mesh:
        return self.cut.mesh


@dataclass(frozen=True, eq=False)
class _Space:
    """The cells of a design space as a mesh, with the filter that made the design."""

    mesh: Mesh
    volume: np.ndarray
    keep: np.ndarray
    empty: np.ndarray
    filter: MeshDensityFilter
    raw: np.ndarray                                                                        # the field before the filter
    densities: np.ndarray


def _space(study: Any, x: np.ndarray) -> _Space:
    links, d = list(study.chain.links), study.domain
    at = [i for i, q in enumerate(links) if isinstance(q, MeshFilterLink | DensityFilter)]
    if not at or not (isinstance(d, MeshDomain) or is_grid(d)):
        raise ValueError("returned_part needs a design on a grid or a general mesh with a density filter")
    f = torch.as_tensor(np.asarray(x, float).ravel())
    before = f
    with torch.no_grad():
        for i, q in enumerate(links):
            if i == at[-1]:
                before = f
            f = q(f)
    raw, dens, link = before.numpy().ravel(), f.numpy().ravel(), links[at[-1]]
    if getattr(link, "periodic", False):
        raise ValueError("returned_part: the outline of a periodic cell is not drawn")
    if isinstance(d, MeshDomain):
        return _Space(d.mesh, d.cell_volume, d.keep, d.void, link.filter, raw, dens)
    on = d.active_elements
    mesh = Mesh.from_domain(d)
    return _Space(mesh, np.asarray(d.frac, float).ravel()[on] * d.h ** d.dim, np.asarray(d.keep).ravel()[on],
                  np.asarray(d.void).ravel()[on], MeshDensityFilter(mesh, link.rmin * d.h), raw[on], dens[on])


def grey_share(volume: np.ndarray, densities: np.ndarray, beside: np.ndarray | None = None) -> float:
    """Part of the design space whose cells are neither empty (below 0.1) nor full (above 0.9). ``volume``: sizes of
    the cells, ``beside``: cells that do not count, neither above nor below."""
    v, x = np.asarray(volume, float).ravel(), np.asarray(densities, float).ravel()
    use = np.ones(len(v), bool) if beside is None else ~np.asarray(beside, bool)
    return float(v[use & (x > 0.1) & (x < 0.9)].sum() / max(v[use].sum(), 1e-300))


def returned_part(study: Any, x: np.ndarray, level: float | str | None = None, degree: int = 2, snap: float = 0.25,
                  pieces: str = "largest", name: str = "outline") -> ReturnedPart:
    """The part of the design ``x`` of a study on a :class:`~toporlogy.optimization.mesh_study.MeshDomain` or on a grid.

    ``level``: value of the filtered field on the outline (default the threshold η of the projection, else 1/2), or
    ``"volume"``. ``degree`` 2: cells T6 or T10 with curved faces, 1: T3 or T4. ``pieces``: "largest", "all" or "one"
    (refuse others). ``name``: the new faces."""
    from toporlogy.design.chain import HeavisideProjection
    d = _space(study, x)
    raw, dim = d.raw, d.mesh.dim
    if degree not in (1, 2):
        raise ValueError(f"degree 1 or 2, got {degree!r}")
    mesh, own = simplices(d.mesh)
    keep, empty = (np.asarray(q)[own] for q in (d.keep, d.empty))
    keep, empty = (q if q.any() else None for q in (keep, empty))
    at = d.filter.at(mesh.points) @ raw
    kinds = ("T3", "T6") if dim == 2 else ("T4", "T10")
    total = float(d.volume.sum())
    design = float(d.volume @ d.densities) / total

    def cut(c: float, element: str, sweeps: int) -> CutPart:
        return cut_mesh(mesh, at - c, lambda P: d.filter.at(P) @ raw - c, element, snap, keep, empty, name, pieces,
                        sweeps)
    if level == "volume":
        lo, hi = 0.02, 0.98                                                         # the part gets smaller with it
        for _ in range(18):
            c = 0.5 * (lo + hi)
            try:
                big = cut_mesh(mesh, at - c, None, kinds[0], 0.0, keep, empty, name, pieces, 0).measure > design * total
            except ValueError:
                big = False
            lo, hi = (c, hi) if big else (lo, c)
        c = 0.5 * (lo + hi)
    elif level is None:
        p = study.chain.find(HeavisideProjection)
        c = float(p.eta) if p is not None else 0.5
    else:
        c = float(level)
        if not 0.0 < c < 1.0:
            raise ValueError(f"level: between 0 and 1, or 'volume', got {level!r}")
    part = cut(c, kinds[degree - 1], 4)
    # beside the outline: cells that it crosses and those that share a vertex with one of them
    v = d.mesh.cells[:, :d.mesh.ref.n_vertices]
    above = (d.filter.at(d.mesh.points) @ raw)[v] > c
    crossed = above.any(axis=1) & ~above.all(axis=1)
    near = np.isin(v, np.unique(v[crossed])).any(axis=1)
    return ReturnedPart(part, c, part.measure / total, design, grey_share(d.volume, d.densities),
                        grey_share(d.volume, d.densities, near))


@dataclass(frozen=True)
class PartRound:
    """One round of :func:`hold_on_the_part`: the ``limits`` that the design was given, what the densities have
    (``design``) and what the ``part`` has, by the names of the constraints; the ``objective`` of the design and the
    ``share`` of the space that the part fills; ``over``: largest excess of the part over what was asked for, relative
    (< 0: all limits hold)."""

    limits: dict[str, float]
    design: dict[str, float]
    part: dict[str, float]
    objective: float
    share: float
    over: float


@dataclass(frozen=True, eq=False)
class HeldOnPart:
    """The ``result`` and the ``part`` of the best round: the lightest that ``holds``, else the one nearest to it; what
    was ``asked`` for, and all ``rounds``. The study keeps the limits and the local factors of this round, to which the
    result belongs."""

    result: Any
    part: ReturnedPart
    asked: dict[str, float]
    rounds: list[PartRound]
    best: int

    @property
    def holds(self) -> bool:
        return self.rounds[self.best].over <= 0.0


class _AtItsEnd(Schedule):
    """A continuation that has been gone through and does not begin again."""

    def __init__(self, own: Schedule) -> None:
        self.own = own

    def state(self) -> dict[str, float]:
        return self.own.state()


def local_factors(field: Any, own: np.ndarray, density: np.ndarray, places: np.ndarray, values: np.ndarray,
                  reach: float | None = None, between: tuple[float, float] = (0.7, 3.0)) -> np.ndarray:
    """Factors (n_values,) for a local ``field`` of a design (a :class:`~toporlogy.optimization.stress.RelaxedIndex` on
    a general mesh) from the same field on the part: ``values`` (m,) at ``places`` (m, dim).

    A cell of the design that is part of it (``density`` (cells,) above 1/2) gets the largest value of the part within
    ``reach`` of its centre (default one and a half cells) over the largest one of the design there (``own``
    (n_values,), taken without factors), ``between`` two bounds. The two largest values need not lie at one place: a
    notch of the outline lies beside the cell that carries it. Other cells keep 1."""
    from scipy.spatial import cKDTree
    d = field.domain
    cell = np.asarray(field.elements)
    solid = np.flatnonzero(np.asarray(density, float).ravel()[cell] > 0.5)
    out = np.ones(len(cell))
    if not len(solid) or not len(places):
        return out
    r = 1.5 * float(np.median(d.cell_volume)) ** (1.0 / d.dim) if reach is None else float(reach)
    C, v, q = d.centroids[cell[solid]], np.asarray(values, float), np.asarray(own, float)[solid]
    there, here = cKDTree(places).query_ball_point(C, r), cKDTree(C).query_ball_point(C, r)
    for i, (a, b) in enumerate(zip(there, here, strict=True)):
        if a:
            out[solid[i]] = float(np.clip(v[a].max() / max(q[b].max(), 1e-300), *between))
    return out


def hold_on_the_part(study: Any, measure: Callable[[ReturnedPart], Mapping[str, float]], x0: Any = None,
                     rounds: int = 4, within: float = 0.01, first: Any = None,
                     draw: Callable[[Any, np.ndarray], ReturnedPart] = returned_part,
                     factors: Callable[[Any, ReturnedPart], Mapping[str, np.ndarray]] | None = None,
                     later: Mapping[str, Any] | None = None, shrink: float = 0.5, **run: Any) -> HeldOnPart:
    """Runs ``study`` until its limits hold on the part that the design stands for (module notes).

    ``measure(part)``: the values of the constraints on the part, by their names in the study; constraints that it does
    not name keep their limits. ``rounds``: how many runs at most, ``within``: how far a limit may be missed, relative;
    the first part that holds ends the search. ``factors(result, part)``: by the names of constraints on an aggregated
    local field, the factors for that field (:func:`local_factors`), of which each place keeps the largest one that it
    had; those limits stay as they are and the others are tightened. ``first``: a result of the study from which to go
    on instead of the first run, ``draw``: how the part is made of a design. ``run`` goes to ``Study.run``; the second
    and later runs start from the design before, with the continuation at its end, and ``later`` holds what is different
    in them, such as fewer iterations."""
    if rounds < 1 or not within > 0.0 or not 0.0 < shrink <= 1.0:
        raise ValueError("rounds >= 1, within > 0 and 0 < shrink <= 1 are required")
    by_name = {c.key: c for c in study.constraints}
    asked = {k: float(study.schedule.limit_of(c)) for k, c in by_name.items()}
    fields = {n: c.response.field for n, c in by_name.items() if hasattr(c.response, "field")}
    move = getattr(study.optimizer, "move", None)
    own, seen, all_rounds, used = study.schedule, [], [], []
    try:
        for k in range(rounds):
            r = first if k == 0 and first is not None else study.run(x0, **run)
            part = draw(study, r.x)
            got = {n: float(v) for n, v in measure(part).items()}
            unknown = sorted(set(got) - set(asked))
            if unknown:
                raise ValueError(f"measure names {', '.join(unknown)}; the study has {', '.join(asked)}")
            if any(asked[n] <= 0.0 for n in got):
                raise ValueError("limits are divided by a ratio here: only limits > 0 can be measured on the part")
            had = {n: float(r.final.values[n]) for n in asked}
            over = max((v / asked[n] - 1.0 for n, v in got.items()), default=0.0)
            all_rounds.append(PartRound({n: float(c.upper) for n, c in by_name.items()}, had, got, float(r.final.f0),
                                        part.share, over if over > within else min(over, 0.0)))
            seen.append((r, part))
            used.append({n: getattr(f, "factor", None) for n, f in fields.items()})
            if over <= within or k == rounds - 1:
                break
            local = {} if factors is None else dict(factors(r, part))
            for n, v in got.items():
                if n in local:
                    want, before = local[n] * (1.0 + within), getattr(fields[n], "factor", None)  # mid of allowed
                    fields[n].factor = want if before is None else np.maximum(want, before)
                    by_name[n].response.reset_scale()
                else:
                    by_name[n].upper = asked[n] * (float(np.clip(had[n] / v, 0.5, 1.0)) if v > 0.0 else 1.0)
            x0, study.schedule, run = r.x, _AtItsEnd(own), {**run, **(later or {})}
            if move is not None:
                study.optimizer.move = float(move) * shrink ** (k + 1)
        good = [i for i, q in enumerate(all_rounds) if q.over <= 0.0]
        best = min(good, key=lambda i: all_rounds[i].objective) if good else min(
            range(len(all_rounds)), key=lambda i: all_rounds[i].over)
        for n, c in by_name.items():
            c.upper = all_rounds[best].limits[n]
            if n in fields and used[best][n] is not getattr(fields[n], "factor", None):
                fields[n].factor = used[best][n]
                c.response.reset_scale()
    finally:
        study.schedule = own
        if move is not None:
            study.optimizer.move = move
    return HeldOnPart(*seen[best], asked, all_rounds, best)


def measured_sizes(mesh: Mesh, pitch: float, outside: Any = "void", margin: float = 0.0,
                   radii: Sequence[float] = (), box: tuple[Any, Any] | None = None) -> LengthScaleReport:
    """Thinnest wall and narrowest gap of a mesh, measured on a picture of it with cells of the size ``pitch``.

    ``outside``: what lies beyond the box of the part, for every face "void", "solid" or "reflect"
    (:func:`~toporlogy.optimization.lengthscale.measure_lengthscale`), ``margin``: distance to it within which nothing
    is measured. ``box``: corners of the picture, default those of the mesh."""
    P = mesh.points[mesh.used_nodes()]
    lo, hi = (P.min(axis=0), P.max(axis=0)) if box is None else (np.asarray(q, float) for q in box)
    n = np.maximum(np.round((hi - lo) / float(pitch)).astype(int), 1)
    if n.prod() > 30_000_000:
        raise ValueError(f"a picture of {n.tolist()} cells is too large; take a larger pitch")
    h = (hi - lo) / n
    X = np.stack(np.meshgrid(*[lo[i] + (np.arange(n[i]) + 0.5) * h[i] for i in range(len(n))], indexing="ij"),
                 axis=-1).reshape(-1, len(n))
    inside = np.concatenate([locate(mesh, q).cell >= 0 for q in np.array_split(X, max(len(X) // 200_000, 1))])
    return measure_lengthscale(inside.reshape(n).astype(float), float(h.mean()), outside=outside, upsample=1,
                               margin=margin, radii=radii)
