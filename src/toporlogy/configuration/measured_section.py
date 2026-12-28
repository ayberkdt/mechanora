"""Tables of measured quantities beside an analysis file: how a part deviates from its drawing, and the stresses in it
before any load comes.

``imperfection: [{file: scan.csv, where: outside}]``. The table has a line of names. ``x``, ``y`` and ``z`` are places
on the part as it is drawn, in its unit of length. The deviation is in

* ``dx``, ``dy``, ``dz``: a way (a missing one is zero), or
* ``n``: a way along the outward normal of the face ``where``, or
* nothing else: the places are points of the real face ``where``, from a scan that lies on the drawing. Each deviates by
  its distance from the drawn face.

``residual: [{file: weld.csv}]``. ``xx``, ``yy``, ``zz``, ``yz``, ``xz``, ``xy`` are stresses in the axes of the part
and in the unit of pressure of the file (the same units that its loads have); a missing one is zero.

Where a coordinate is missing, the quantity does not depend on it: a table with ``y`` and ``xx`` is a profile across a
long weld, one with ``x`` and ``dz`` the bow of a column. :mod:`toporlogy.fem.mesh.measured` says what is between the
points and beside them.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.fatigue_section import read_columns
from toporlogy.configuration.registry import join, suggest
from toporlogy.fem.mesh.measured import Measured, beside
from toporlogy.fem.mesh.mesh import Mesh

__all__ = ["STRESS_NAMES", "Deviation", "Stresses", "read_deviation", "read_stresses"]

STRESS_NAMES = ("xx", "yy", "zz", "yz", "xz", "xy")
_AXES = "xyz"
_FAR = 0.1                                           # a deviation over the size of the part that nobody has measured


@dataclass(frozen=True)
class Deviation:
    """Measured deviations of a part (module notes): ``places`` (n, coordinates) along the ``axes``, and either the ways
    ``by`` (n, dim) or those ``along`` the normal (n,), or neither: a scan. All of them count ``factor`` times."""

    name: str
    axes: tuple[int, ...]
    places: np.ndarray
    by: np.ndarray | None
    along: np.ndarray | None
    factor: float

    def of(self, mesh: Mesh, facets: np.ndarray | None) -> tuple[np.ndarray, dict[str, Any]]:
        """The ways (n_nodes, dim) of the nodes of ``mesh``, and what was done. ``facets``: the face they belong to."""
        places, by, told = self.places, self.by, {}
        if by is None:
            assert facets is not None
            foot, normal, gap = beside(mesh, facets, places)
            size = float(np.ptp(mesh.points[mesh.used_nodes()], axis=0).max())
            off = np.linalg.norm(places - foot, axis=1)
            if off.max() > _FAR * size:
                raise ValueError(f"{self.name}: a point is {off.max():.4g} away from the face, more than a tenth of "
                                 "the size of the part; the table has to have the axes and the unit of the drawing")
            along = gap if self.along is None else self.along
            places, by = foot, along[:, None] * normal
        by = self.factor * by
        at = Measured(places, by, surface=len(self.axes) == mesh.dim).at(mesh.points[:, list(self.axes)])
        used = mesh.used_nodes()
        told = {"file": self.name, "points": len(places), "factor": self.factor,
                "size": float(np.linalg.norm(at.values[used], axis=1).max()),
                "mean": float(np.sqrt((by ** 2).sum(axis=1).mean())), "beyond": int(at.beyond[used].sum()),
                "nodes": len(used)}
        return at.values, told


@dataclass
class Stresses:
    """Stresses before the loads: entries (:func:`read_stresses`), added up. ``beyond``: how many of the points that
    were asked for have no measured one near them, and how many were asked for, by the table."""

    entries: list[dict[str, Any]]
    beyond: dict[str, tuple[int, int]] = field(default_factory=dict)

    def at(self, x: np.ndarray, region: Mapping[str, np.ndarray]) -> np.ndarray:
        """(n, 6) at the points ``x``; ``region``: name → which of the points are in it."""
        out = np.zeros((len(x), 6))
        for q in self.entries:
            here = slice(None) if q["region"] is None else region[q["region"]]
            if q["file"] is None:
                out[here] += q["factor"] * np.asarray(q["stress"])
                continue
            got = Measured(q["places"], q["values"]).at(x[here][:, list(q["axes"])])
            out[here] += q["factor"] * got.values
            self.beyond.setdefault(q["file"], (int(got.beyond.sum()), len(got.beyond)))         # the points of the laws
        return out


def _table(q: Mapping[str, Any], path: str, folder: Path, dim: int, may: tuple[str, ...], errors: list[tuple[str, str]]
           ) -> tuple[tuple[int, ...], np.ndarray, dict[str, np.ndarray]] | None:
    """The coordinates that a table has, its places, and its other columns, which are among ``may``."""
    at = join(path, "file")
    try:
        got = read_columns(folder / q["file"])
    except (OSError, ValueError) as e:
        errors.append((at, f"{q['file']}: {e}"))
        return None
    axes = tuple(k for k in range(dim) if _AXES[k] in got)
    known = (*_AXES[:dim], *may)
    wrong = [k for k in got if k not in known]
    if wrong:
        errors.append((at, f"{q['file']}: no column {wrong[0]!r} here{suggest(wrong[0], list(known))}; there are "
                       + ", ".join(known)))
        return None
    if not axes:
        errors.append((at, f"{q['file']}: needs the places, one or more of {', '.join(_AXES[:dim])}"))
        return None
    return axes, np.column_stack([got[_AXES[k]] for k in axes]), {k: v for k, v in got.items() if k not in _AXES}


def read_deviation(q: Mapping[str, Any], path: str, folder: Path, dim: int, errors: list[tuple[str, str]]
                   ) -> Deviation | None:
    """An entry of ``imperfection`` with a ``file``."""
    ways = tuple(f"d{k}" for k in _AXES[:dim])
    got = _table(q, path, folder, dim, (*ways, "n"), errors)
    if got is None:
        return None
    axes, places, more = got
    if "n" in more and len(more) > 1:
        errors.append((join(path, "file"), f"{q['file']}: a deviation is n or {', '.join(ways)}, not both"))
        return None
    by = None if not more or "n" in more else np.column_stack([more.get(k, np.zeros(len(places))) for k in ways])
    if by is None and len(axes) < dim:
        errors.append((join(path, "file"), f"{q['file']}: points of a face need all of {', '.join(_AXES[:dim])}"))
    if by is None and q.get("where") is None:
        errors.append((join(path, "where"), "is missing: the face to which these points belong"))
    if by is not None and q.get("where") is not None:
        errors.append((join(path, "where"), f"belongs to a scan or to deviations n along the normal of a face; this "
                       f"table has {', '.join(k for k in ways if k in more)}"))
    return Deviation(str(q["file"]), axes, places, by, more.get("n"), float(q["factor"]))


def read_stresses(q: dict[str, Any], path: str, folder: Path, dim: int, plane: str, errors: list[tuple[str, str]]
                  ) -> dict[str, Any] | None:
    """An entry of ``residual``: a table or numbers for a region."""
    given = [k for k in STRESS_NAMES if q.get(k) is not None]
    if (q.get("file") is None) == (not given):
        errors.append((path, f"needs a file or stresses ({', '.join(STRESS_NAMES)}), one of the two"))
        return None
    names = given
    if q.get("file") is not None:
        got = _table(q, path, folder, dim, STRESS_NAMES, errors)
        if got is None:
            return None
        axes, places, more = got
        names = list(more)
        if not names:
            errors.append((join(path, "file"), f"{q['file']}: needs stresses, one or more of "
                           + ", ".join(STRESS_NAMES)))
            return None
        zero = np.zeros(len(places))
        q.update(axes=axes, places=places, values=np.column_stack([more.get(k, zero) for k in STRESS_NAMES]))
    else:
        q["stress"] = [float(q.get(k) or 0.0) for k in STRESS_NAMES]
    none = ("yz", "xz") if dim == 2 else ()
    none = (*none, "zz") if plane == "stress" and dim == 2 else none
    wrong = [k for k in names if k in none]
    if wrong:
        errors.append((path, f"a plane part{' in plane stress' if 'zz' in wrong else ''} has no stress {wrong[0]}"))
        return None
    return q
