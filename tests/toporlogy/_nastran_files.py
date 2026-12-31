"""Files of MSC and NX Nastran for the tests of bulk data (GP_G9c): the models and results that come with pyNastran."""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pytest


def models() -> Path:
    """The folder with the models of pyNastran, or a skipped test."""
    folder = os.environ.get("TOPORLOGY_NASTRAN_MODELS", "")
    if not folder or not Path(folder).is_dir():
        pytest.skip("no files of Nastran: TOPORLOGY_NASTRAN_MODELS is not set")
    return Path(folder)


def old_names() -> None:
    """pyNastran 1.4.1 asks for two names that NumPy 2.5 has not any more."""
    if not hasattr(np, "in1d"):
        np.in1d = np.isin                                                                       # type: ignore[attr-defined]
    if not hasattr(np, "chararray"):
        np.chararray = lambda shape, unicode=True: np.empty(shape, "U1")                        # type: ignore[attr-defined]


def decks() -> list[Path]:
    root = models()
    return sorted(p for p in root.rglob("*") if p.suffix in (".bdf", ".dat", ".nas"))


@dataclass
class Results:
    """What a file of results says for each subcase: {number: (nodes, (n, 6))} and frequencies in Hz."""

    moved: dict[int, tuple[np.ndarray, np.ndarray]] = field(default_factory=dict)
    held: dict[int, tuple[np.ndarray, np.ndarray]] = field(default_factory=dict)
    frequencies: dict[int, np.ndarray] = field(default_factory=dict)
    factors: dict[int, np.ndarray] = field(default_factory=dict)


def results(path: Path) -> Results:
    """By pyNastran."""
    old_names()

    op2 = pytest.importorskip("pyNastran.op2.op2")
    r = op2.read_op2(str(path), debug=None, load_geometry=False, build_dataframe=False, mode=None)
    out = Results()

    def case(key: object) -> int:
        return int(key[0]) if isinstance(key, tuple) else int(key)                                 # type: ignore[call-overload]
    for into, table in ((out.moved, r.displacements), (out.held, r.spc_forces)):
        for key, v in table.items():
            on = v.node_gridtype[:, 1] == 1                                                              # nodes, no points
            into[case(key)] = (v.node_gridtype[on, 0].astype(np.int64), np.asarray(v.data[0][on], float))
    for key, v in r.eigenvectors.items():
        if getattr(v, "mode_cycles", None) is not None:
            out.frequencies[case(key)] = np.asarray(v.mode_cycles, float)
        if getattr(v, "eigns", None) is not None:
            out.factors[case(key)] = np.asarray(v.eigns, float)
    return out
