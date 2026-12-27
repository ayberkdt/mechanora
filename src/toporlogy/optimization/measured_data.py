"""Test data kept as files (``docs/foundations/prereg/SB5_measured_data.md``).

A data set is a folder with two files:

* ``values.csv``: the numbers as printed in the source, one test or one row of a table per line. A column header gives
  the name and the unit, ``diameter [mm]``; a column without a unit holds text. In a table of mixed quantities the
  column ``unit`` gives the unit of ``value`` and ``sd`` in that row. The column ``role`` is required: every row is
  ``calibration`` (may be used to fit), ``validation`` (is kept for a comparison) or ``input`` (goes into a model as it
  is, a lamina modulus for example).
* ``source.yaml``: ``name``, ``title``, ``link``, ``licence``, ``read`` (what of the source was read), ``acquisition``
  (how the numbers got here), ``sha256`` of ``values.csv``, ``split`` (why the rows have their roles), and any further
  text on the tests: material, lay-up, specimen, method, scatter.

:func:`read_measured` refuses a set whose file does not have its checksum, so nobody changes a number without a trace.
The checksum is taken with line ends of one character, because Git may write two on Windows. Units become SI when a set
is read. :meth:`MeasuredData.column` with a role returns only the rows of that role; a fit that asks for ``calibration``
cannot see the others.
"""
from __future__ import annotations

import csv
import hashlib
import io
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.core.material_data import DataSource
from toporlogy.optimization.card_data import PROPERTY_FACTORS

__all__ = ["MEASURED_ROLES", "MeasuredData", "data_checksum", "read_measured"]

MEASURED_ROLES = ("calibration", "validation", "input")
_REQUIRED = ("name", "title", "link", "licence", "read", "acquisition", "sha256", "split")
_FACTORS = {**{u: f for table in PROPERTY_FACTORS.values() for u, f in table.items()}, "deg": 1.0}
_HEADER = re.compile(r"^\s*([\w ]+?)\s*(?:\[([^\]]+)\])?\s*$")


def data_checksum(path: Path | str) -> str:
    """SHA-256 of a text file with line ends of one character."""
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


@dataclass(frozen=True, eq=False)
class MeasuredData:
    """A data set (module notes): ``source``, ``units`` as printed by column, ``roles`` per row, ``notes``: the further
    entries of ``source.yaml``."""

    name: str
    source: DataSource
    units: Mapping[str, str]
    roles: tuple[str, ...]
    notes: Mapping[str, str]
    sha256: str
    _numbers: Mapping[str, np.ndarray] = field(repr=False, default_factory=dict)
    _texts: Mapping[str, tuple[str, ...]] = field(repr=False, default_factory=dict)

    def __len__(self) -> int:
        return len(self.roles)

    @property
    def names(self) -> tuple[tuple[str, ...], tuple[str, ...]]:
        """The columns of numbers and those of text."""
        return tuple(self._numbers), tuple(self._texts)

    def rows(self, role: str | None = None) -> np.ndarray:
        """Numbers of the rows with this role (all rows without one)."""
        if role is not None and role not in MEASURED_ROLES:
            raise ValueError(f"role: {' | '.join(MEASURED_ROLES)}, got {role!r}")
        return np.flatnonzero([role is None or r == role for r in self.roles])

    def column(self, name: str, role: str | None = None) -> np.ndarray:
        """A column in SI units (angles in degrees); an empty cell is NaN."""
        if name not in self._numbers:
            raise KeyError(f"{self.name} has no column of numbers {name!r} (has {', '.join(self._numbers)})")
        return np.array(self._numbers[name][self.rows(role)])

    def text(self, name: str, role: str | None = None) -> tuple[str, ...]:
        """A column of text."""
        if name not in self._texts:
            raise KeyError(f"{self.name} has no column of text {name!r} (has {', '.join(self._texts)})")
        return tuple(self._texts[name][i] for i in self.rows(role))

    def value(self, key: str, by: str = "quantity", column: str = "value") -> float:
        """The number of ``column`` in the only row whose text ``by`` is ``key``."""
        hits = [i for i, t in enumerate(self._texts[by]) if t == key]
        if len(hits) != 1:
            raise KeyError(f"{self.name}: {len(hits)} rows with {by} = {key!r}")
        return float(self._numbers[column][hits[0]])


def read_measured(folder: Path | str) -> MeasuredData:
    """Read and check a data set; every problem is a ValueError that names the file."""
    import yaml
    d = Path(folder)
    meta_path, path = d / "source.yaml", d / "values.csv"
    for p in (meta_path, path):
        if not p.is_file():
            raise ValueError(f"{p}: no such file")
    meta: Any = yaml.safe_load(meta_path.read_text(encoding="utf-8"))
    if not isinstance(meta, Mapping):
        raise ValueError(f"{meta_path}: must hold a mapping")
    for k in _REQUIRED:
        if not (isinstance(meta.get(k), str) and str(meta[k]).strip()):
            raise ValueError(f"{meta_path}: {k}: a text is required")
    found = data_checksum(path)
    if found != meta["sha256"]:
        raise ValueError(f"{path}: the file has the checksum {found}, source.yaml says {meta['sha256']}: a number was "
                         "changed, or the entry was not renewed")
    table = [row for row in csv.reader(io.StringIO(path.read_text(encoding="utf-8"))) if row]
    if len(table) < 2:
        raise ValueError(f"{path}: a header and at least one row are required")
    names, units = [], {}
    for text in table[0]:
        m = _HEADER.match(text)
        if m is None:
            raise ValueError(f"{path}: cannot read the header {text!r} (name [unit])")
        names.append(m.group(1))
        if m.group(2) is not None:
            if m.group(2) not in _FACTORS:
                raise ValueError(f"{path}: {text!r}: unknown unit (known: {', '.join(sorted(_FACTORS))})")
            units[m.group(1)] = m.group(2)
    if len(set(names)) != len(names) or "role" not in names:
        raise ValueError(f"{path}: the header needs different names and a column 'role', got {names}")
    for i, row in enumerate(table[1:], start=2):
        if len(row) != len(names):
            raise ValueError(f"{path}, line {i}: {len(row)} cells for {len(names)} columns")
    cells = {name: tuple(row[j].strip() for row in table[1:]) for j, name in enumerate(names)}
    roles = cells.pop("role")
    for i, role in enumerate(roles, start=2):
        if role not in MEASURED_ROLES:
            raise ValueError(f"{path}, line {i}: role {role!r} is not one of {', '.join(MEASURED_ROLES)}")
    by_row = [k for k in ("value", "sd") if "unit" in cells and k in cells and k not in units]
    if by_row:
        for i, u in enumerate(cells["unit"], start=2):
            if u not in _FACTORS:
                raise ValueError(f"{path}, line {i}: unknown unit {u!r} (known: {', '.join(sorted(_FACTORS))})")
    numbers: dict[str, np.ndarray] = {}
    for name in (*units, *by_row):
        f = np.array([_FACTORS[u] for u in cells["unit"]]) if name in by_row else _FACTORS[units[name]]
        try:
            numbers[name] = np.array([float(c) if c else np.nan for c in cells[name]]) * f
        except ValueError as e:
            raise ValueError(f"{path}: column {name!r}: {e}") from None
    texts = {k: v for k, v in cells.items() if k not in numbers}
    notes = {str(k): str(v) for k, v in meta.items() if k not in ("name", "title", "link", "licence", "read", "sha256")}
    return MeasuredData(meta["name"].strip(), DataSource(meta["title"].strip(), meta["link"].strip(),
                                                         meta["licence"].strip(), meta["read"].strip()),
                        units, roles, notes, found, numbers, texts)
